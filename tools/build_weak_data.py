#!/usr/bin/env python3
"""Export the weak-rate catalog and prepare channel parameters for NSE nuclide tables."""

import argparse
from contextlib import closing, contextmanager
import csv
from functools import cache
import hashlib
import json
import math
import os
from pathlib import Path
import sqlite3
from tempfile import NamedTemporaryFile

from build_nuclear_data import ELEMENTS, FILES, read_ame, read_theory
from weak_transition import (
    ME, BetaInput, beta_transition, measured_beta_decays, theory_beta_minus,
)

CHANNELS = {"ec": 1, "beta_plus": 2, "pc": 3, "beta_minus": 4}
CLOSED = "closed_ground_state"
# Same Langanke et al. (2003) normalization and effective excitation as task 2.
LANGANKE_SCALE = math.log(2) * 4.6 / 6146
LANGANKE_EXCITATION = 2.5


@contextmanager
def output_file(path):
    with NamedTemporaryFile(mode="w", dir=path.parent, delete=False, newline="") as temp:
        temporary_path = Path(temp.name)
        try:
            yield temp
            temp.close()
            temporary_path.replace(path)
        finally:
            temporary_path.unlink(missing_ok=True)


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as src:
        for block in iter(lambda: src.read(1024 * 1024), b""):
            sha.update(block)
    return sha.hexdigest()


def export_tables(database, output):
    with closing(sqlite3.connect(database.resolve().as_uri() + "?mode=ro", uri=True)) as db:
        # Reverse the priority order for each parent so NSE can prepend in O(1).
        series = db.execute("""
            SELECT id, a, parent_z, daughter_z, channel, source_id, floor
            FROM rate_options ORDER BY priority DESC, source_id DESC
        """).fetchall()
        with output_file(output) as target:
            target.write(f"NSE_WEAK_TABLES_V1\n{len(series)}\n")
            for sid, a, z, daughter, channel, source, floor in series:
                if daughter != z + (-1 if CHANNELS[channel] <= 2 else 1):
                    raise ValueError(f"Inconsistent daughter for catalog series {sid}")
                points = db.execute("""
                    SELECT t9, log10_rhoye, log10_rate, upstream_id
                    FROM point WHERE series_id=?
                """, (sid,)).fetchall()
                ts = sorted({row[0] for row in points})
                ds = sorted({row[1] for row in points})
                # -1 represents a dedicated source without an upstream ID.
                #  0 represents unavailable data, including catalog ID 0.
                valid = {
                    (t, d): (-1 if upstream is None else upstream, rate)
                    for t, d, rate, upstream in points if rate > floor and upstream != 0
                }
                target.write(f"{a} {z} {CHANNELS[channel]} {source} {len(ts)} {len(ds)}\n")
                target.write(" ".join(format(math.log10(t), ".17g") for t in ts) + "\n")
                target.write(" ".join(format(d, ".17g") for d in ds) + "\n")
                for d in ds:
                    grid = (valid.get((t, d), (0, 0.0)) for t in ts)
                    target.write(" ".join(f"{upstream} {rate + 0.0:.17g}" for upstream, rate in grid) + "\n")
    return len(series)


def chart_rows(chart):
    with chart.open() as source:
        ntemps = int(next(source))
        for _ in range((ntemps + 11) // 12):
            next(source)
        count = int(next(source))
        for _ in range(count):
            name, a, z, n, _, mass = next(source).split()
            yield name, int(a), int(z), int(n), float(mass)
            for _ in range((ntemps + 7) // 8):
                next(source)


def export_chart(chart, output, masses, model, transition, source_hashes):
    with Path(str(chart) + ".csv").open(newline="") as handle:
        provenance = {(int(row["Z"]), int(row["N"])): row for row in csv.DictReader(handle)}
    rate_path = output / f"{chart.name}.weak"
    entries = list(chart_rows(chart))
    if len(entries) != len(provenance):
        raise ValueError(f"Nuclide and provenance counts differ for {chart}")
    with output_file(rate_path) as target, output_file(output / f"{chart.name}.weak.csv") as audit:
        writer = csv.writer(audit, lineterminator="\n")
        writer.writerow(["parent", "A", "Z", "selection", "channel", "daughter_Z", "daughter_in_chart",
                         "parent_mass_source", "daughter_mass_source", "q_nuclear_MeV", "q_effective_MeV",
                         "scale_s_1", "model_or_gap", "spectrum"])
        target.write(f"NSE_WEAK_CHART_V1\n{len(entries)}\n")
        for name, a, z, n, mass in entries:
            parent = provenance[z, n]
            if n + z != a or abs(mass - float(parent["mass_excess_MeV"])) > 2e-9:
                raise ValueError(f"Mass mismatch between {chart} and its provenance for {name}")
            ec_daughter, _ = masses.get((z - 1, n + 1), (None, ""))
            ec_threshold = 0 if ec_daughter is None else ec_daughter-mass+ME
            target.write(f"{a} {z} {mass:.17g} {int(ec_daughter is not None)} {ec_threshold:.17g}\n")
            unbound = parent["selection"] == "neutron_unbound_sensitivity"
            for channel, index in CHANNELS.items():
                zd = z + (-1 if index <= 2 else 1)
                daughter_mass, daughter_source = masses.get((zd, a - zd), (None, ""))
                q = None if daughter_mass is None else mass - daughter_mass - (z - zd) * ME
                qeff, scale, method, spectrum = fallback(channel, a, z, q, unbound, transition, model)
                target.write(f"{method} {qeff:.17g} {scale:.17g}\n")
                writer.writerow([name, a, z, parent["selection"], channel, zd, int((zd, a-zd) in provenance),
                                 parent["mass_source"], daughter_source, q, qeff if scale > 0 else None,
                                 scale if scale > 0 else None, method, spectrum])
    manifest = {
        "chart": os.path.relpath(chart, output), "weak_tables_sha256": digest(output / "weak_tables.dat"), "chart_sha256": digest(chart), "mass_model": model,
        "nuclei": len(entries), "weak_file_sha256": digest(rate_path), "inputs_sha256": source_hashes,
    }
    with output_file(output / f"{chart.name}.weak.json") as target:
        json.dump(manifest, target, indent=2)
        target.write("\n")
    print(f"{chart.name}: {len(entries)} matched parents")


def fallback(channel, a, z, q, unbound, transition, model):
    zd = z + (-1 if channel in ("ec", "beta_plus") else 1)
    gaps = (0.0, 0.0)
    if unbound:
        return *gaps, "unbound_parent", ""
    if not 0 <= zd <= a:
        return *gaps, "closed_charge", ""
    if q is None:
        return *gaps, "missing_mass", ""
    if channel.startswith("beta_") and q <= ME:
        return *gaps, CLOSED, ""
    if a == 1:
        # Use the same free neutron strength for all three open channels only as a fallback.
        effective = transition(model, "beta_minus", 1, 0, abs(q))
        return q, math.log(2) / effective.ft, "free_nucleon", effective.spectrum
    if channel == "ec":
        if a < 65:
            return *gaps, "light_parent", ""
        return q - LANGANKE_EXCITATION, LANGANKE_SCALE, "Langanke2003", ""
    decay = "beta_minus" if channel == "pc" else channel
    effective = transition(model, decay, a, z, q) if q > ME else None
    if effective is None:
        return *gaps, "missing_transition_strength", ""
    source = "FFN_IV+" + effective.source if channel == "pc" else effective.source
    return effective.q_effective, math.log(2) / effective.ft, source, effective.spectrum


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--catalog", type=Path, required=True)
    cli.add_argument("--sources", type=Path, required=True)
    cli.add_argument("--winnet-data", type=Path, required=True)
    cli.add_argument("--output", type=Path, required=True)
    cli.add_argument("charts", type=Path, nargs="+")
    args = cli.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    nubase = args.sources / FILES["nubase"]
    marketin = args.winnet_data / "beta_decay_marketin.dat"
    moeller = args.winnet_data / "beta_decay_moeller.dat"
    elements = {element.lower(): z for z, element in enumerate(ELEMENTS)}
    decays = measured_beta_decays(nubase)
    decays["beta_minus"] = (
        theory_beta_minus(moeller, "Moeller2019", elements)
        | theory_beta_minus(marketin, "Marketin2016", elements)
        | decays["beta_minus"]
    )
    if (1, 0) not in decays["beta_minus"]:
        raise ValueError("Missing measured free neutron lifetime and branch")
    measured = read_ame(args.sources / FILES["ame"])
    models = {}

    @cache
    def transition(model, decay, a, z, q):
        inputs = decays[decay].get((a, z))
        if inputs is None:
            return None
        charge = z + 1 if decay == "beta_minus" else -(z - 1)
        try:
            return beta_transition(q, a, charge, inputs)
        except (ArithmeticError, ValueError) as error:
            raise ValueError(f"Invalid {decay} normalization for {model} A={a}, Z={z}") from error

    count = export_tables(args.catalog, args.output / "weak_tables.dat")
    print(f"Exported {count} prioritized series")
    hashes = {path.name: digest(path) for path in (args.catalog, nubase, marketin, moeller,
                                                   args.sources / FILES["ame"])}
    for chart in args.charts:
        metadata = json.loads(Path(str(chart) + ".json").read_text())
        model = metadata["mass_model"]
        if model not in models:
            theory_path = args.sources / FILES[model]
            models[model] = (
                {key: (value, model) for key, value in read_theory(theory_path, model).items()}
                | {key: (value, "AME2020") for key, value in measured.items()}
            )
        theory_path = args.sources / FILES[model]
        export_chart(chart, args.output, models[model], model, transition,
                     hashes | {theory_path.name: digest(theory_path)})


if __name__ == "__main__":
    main()
