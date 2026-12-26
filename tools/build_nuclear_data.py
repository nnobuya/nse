#!/usr/bin/env python3
"""Build an NSE nuclear chart from the published AME, NUBASE and theory tables."""

import argparse
from bisect import bisect_left
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import re


FILES = {
    "ame": "mass_1.mas20.txt",
    "nubase": "nubase_4.mas20.txt",
    "rauscher": "partitionfunctiontable.asc",
    "frdm2012": "frdm2012.csv",
    "bskg4": "2025-BSkG4.txt",
}
KB_MEV_PER_GK = 0.08617333262145
NEUTRON, HYDROGEN = (0, 1), (1, 0)  # Chart keys are (Z, N).
ELEMENTS = (
    "n H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As "
    "Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd "
    "Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am "
    "Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og"
).split()


def read_ame(path):
    measured = {}
    with path.open() as source:
        for line in source:
            n, z, a = (line[start:end].strip() for start, end in [(4, 9), (9, 14), (14, 19)])
            if not (n.isdecimal() and z.isdecimal() and a.isdecimal()):
                continue
            if int(n) + int(z) != int(a):
                raise ValueError(f"inconsistent mass number in {path}: {line.rstrip()}")
            excess = line[28:42].strip()
            if "#" not in excess and "*" not in excess:
                measured[int(z), int(n)] = float(excess) / 1000
    return measured


def read_theory(path, model):
    with path.open() as source:
        if model == "frdm2012":
            return {(int(row["z"]), int(row["n"])): float(row["frdm_me"]) / 1000
                    for row in csv.DictReader(source)}
        masses = {}
        for line in source:
            if line.strip() and not line.startswith("#"):
                z, n, _, calculated, *_ = line.split()
                masses[int(z), int(n)] = float(calculated)
        return masses


def read_nubase(path):
    assignments = {}
    with path.open() as source:
        for line in source:
            if not line or line.startswith("#") or line[7:8] != "0":
                continue
            a, z = int(line[:3]), int(line[4:7])
            jpi = line[88:102].strip()
            assignment = re.fullmatch(r"(\d+)(/2)?([+-])\*?(?:\s*T=.*)?", jpi)
            spin = None
            if assignment:
                spin = int(assignment[1]) / (2 if assignment[2] else 1)
            assignments[z, a-z] = spin, jpi
    return assignments


def read_nse_partition(path):
    with path.open() as source:
        count = int(next(source))
        grid = tuple(float(t) for _ in range(0, count, 12) for t in next(source).split())
        table = {}
        for _ in range(int(next(source))):
            name, a, z, n, j, _ = next(source).split()
            g = tuple(float(x) for _ in range(0, count, 8) for x in next(source).split())
            if len(g) != count or not all(math.isfinite(x) and x > 0 for x in g):
                raise ValueError(f"invalid NSE partition values for {name} in {path}")
            key = int(z), int(n)
            if key in table or int(a) != sum(key):
                raise ValueError(f"invalid or duplicate nuclide {name} in {path}")
            table[key] = name, float(j), g
    if len(grid) != count or not all(0 < lo < hi for lo, hi in zip(grid, grid[1:])):
        raise ValueError(f"invalid temperature grid in {path}")
    return grid, table


def read_rauscher(path, expected_grid):
    with path.open() as source:
        header = [next(source) for _ in range(23)]
        grid_line = next(line for line in header if "T9 =" in line)
        grid = tuple(float(value) for value in grid_line.split("T9 =")[1].split(","))
        if grid != expected_grid:
            raise ValueError(f"temperature grid differs between {path} and the legacy chart")
        table = {}
        for line in source:
            z, a, j = int(line[:3]), int(line[3:7]), float(line[7:12])
            values = tuple(map(float, line[12:].split()))
            if len(values) != len(grid):
                raise ValueError(f"wrong number of partition values for Z={z} A={a} in {path}")
            if j >= 0 and all(math.isfinite(value) and value > 0 for value in values):
                table[z, a-z] = "", j, values
    return table


def read_tendl(path, model):
    """Read a TENDL-2021 concatenated G(T) tabulation."""
    table = {}
    key, model_column = None, None
    with gzip.open(path, "rt") as source:
        for line in source:
            if match := re.match(r"# File for ([A-Z][a-z]?)(\d+),", line):
                z, a = ELEMENTS.index(match[1]), int(match[2])
                key = z, a-z
                if key in table:
                    raise ValueError(f"duplicate TALYS partition for {match[1]}-{a}")
                table[key] = []
                model_column = None
            elif line.startswith("# temperature"):
                models = re.findall(r"(\w{7})\s*\(\s*\d+\)", line)
                if not models:
                    continue  # The published block has no tabulated models.
                if model not in models:
                    raise ValueError(f"missing TALYS model {model} in {path}")
                model_column = 7 + models.index(model)  # Skip T and the six summary columns.
            elif line.strip() and not line.startswith("#"):
                fields = line.split()
                if key is None:
                    raise ValueError(f"unexpected data row in {path}")
                if model_column is not None:
                    table[key].append((float(fields[0]), float(fields[model_column])))
    table = {key: data for key, data in table.items() if data}
    if not table or any(
        len(points) < 2
        or any(not (math.isfinite(t) and math.isfinite(g) and t > 0 and g > 0) for t, g in points)
        or any(lo[0] >= hi[0] for lo, hi in zip(points, points[1:]))
        for points in table.values()
    ):
        raise ValueError(f"invalid TALYS partition tabulation in {path}")
    return table


def sample_tendl(points, grid):
    temperatures, values = zip(*points)
    sampled = []
    for t9 in grid:
        target = t9 * KB_MEV_PER_GK
        index = bisect_left(temperatures, target)
        lo, hi = temperatures[index-1], temperatures[index]
        fraction = (target-lo) / (hi-lo)
        sampled.append(math.exp((1-fraction)*math.log(values[index-1]) + fraction*math.log(values[index])))
    return sampled


def separation_energies(key, masses):
    """One- and two-nucleon thresholds, using atomic mass excesses in MeV."""
    z, n = key
    limits = []
    for dz, dn in ((0, 1), (0, 2), (1, 0), (2, 0)):
        daughter = z-dz, n-dn
        if min(daughter) < 0 or sum(daughter) == 0:
            limits.append(None)
            continue
        remainder = masses.get(daughter)
        if daughter[0] == 0 or daughter[1] == 0:
            remainder = daughter[0] * masses[HYDROGEN] + daughter[1] * masses[NEUTRON]
        limits.append(None if remainder is None else
                      remainder + dz * masses[HYDROGEN] + dn * masses[NEUTRON] - masses[key])
    return limits


def chart_selection(masses, beyond):
    thresholds = {key: separation_energies(key, masses) for key in masses}
    selected = {}
    for key, energies in thresholds.items():
        if key in (NEUTRON, HYDROGEN):
            selected[key] = "free_nucleon"
            continue
        sn, s2n, sp, s2p = energies
        # Use the known one- and two-particle channels. Require at least one
        # threshold per species when that species can be emitted.
        z, n = key
        if (n and sn is None and s2n is None) or (z and sp is None and s2p is None):
            continue
        if all(value is None or value > 0 for value in energies):
            selected[key] = "bound"
    last_bound = {}
    for (z, n), kind in selected.items():
        if kind == "bound":
            last_bound[z] = max(n, last_bound.get(z, n))
    for (z, n), (sn, s2n, sp, s2p) in thresholds.items():
        if (z in last_bound and 0 < n-last_bound[z] <= beyond
                and any(value is not None and value <= 0 for value in (sn, s2n))
                and any(value is not None for value in (sp, s2p))
                and all(value is None or value > 0 for value in (sp, s2p))):
            selected[z, n] = "neutron_unbound_sensitivity"
    return selected, thresholds


def structure(key, grid, nubase, partitions, force_ground_state):
    z, n = key
    j0, jpi = nubase.get(key, (None, ""))
    spin_source = "NUBASE2020"
    partition_source = "ground_state_only"
    source_spin = None
    values = (1.0,) * len(grid)
    for label, table in partitions:
        if key in table:
            _, source_spin, values = table[key]
            partition_source = label
            break
    if j0 is None:
        if source_spin is not None:
            j0, spin_source = source_spin, partition_source
        else:
            # A minimal representative degeneracy when level information is absent.
            j0 = 0.5 if (z+n) % 2 else 0.0
            spin_source = "assumed"
    if force_ground_state:
        partition_source = "ground_state_only"
        values = (1.0,) * len(grid)
    elif source_spin is not None and j0 != source_spin:
        # Preserve the modeled excited-state weight. When G < 1, the source
        # includes a high-T suppression; retain that multiplicative factor.
        ratio = (2*source_spin+1)/(2*j0+1)
        values = tuple(min(g, 1.0) + ratio*max(g-1.0, 0.0) for g in values)
    return j0, spin_source, jpi, values, partition_source


def write_values(stream, values, width, fmt):
    for first in range(0, len(values), width):
        stream.write(" ".join(format(x, fmt) for x in values[first:first+width]) + "\n")


def build(args):
    inputs = {key: args.sources / FILES[key] for key in ("ame", "nubase", "rauscher", args.mass)}
    inputs["legacy"] = args.legacy
    measured = read_ame(inputs["ame"])
    theoretical = read_theory(inputs[args.mass], args.mass)
    masses = theoretical | measured
    nubase = read_nubase(inputs["nubase"])
    grid, legacy = read_nse_partition(args.legacy)
    rauscher = read_rauscher(inputs["rauscher"], grid)
    partitions = [("Rauscher", rauscher), ("legacy", legacy)]
    if args.partition == "legacy":
        partitions.reverse()
    if args.alternate_partition:
        inputs["alternate_partition"] = args.alternate_partition
        alternate_grid, table = read_nse_partition(args.alternate_partition)
        if grid != alternate_grid:
            raise ValueError("the alternate partition table must use the same T9 grid")
        partitions.insert(0, ("alternate", table))
    selected, thresholds = chart_selection(masses, args.beyond_neutrons)
    if args.common_with:
        inputs[args.common_with] = args.sources / FILES[args.common_with]
        alternate_masses = read_theory(inputs[args.common_with], args.common_with) | measured
        common, _ = chart_selection(alternate_masses, args.beyond_neutrons)
        selected = {key: kind for key, kind in selected.items() if common.get(key) == kind}
    tendl = {}
    if args.tendl:
        for index, path in enumerate(args.tendl, 1):
            inputs[f"tendl_{index}"] = path
            for key, values in read_tendl(path, args.tendl_model).items():
                tendl.setdefault(key, values)
        tendl = {key: points for key, points in tendl.items() if selected.get(key) == "bound"}
        if not tendl:
            raise ValueError("TENDL tables do not cover any selected bound nuclides")
        min_t = max(points[0][0] for points in tendl.values())
        max_t = min(points[-1][0] for points in tendl.values())
        retained_points = [i for i, t in enumerate(grid) if min_t < KB_MEV_PER_GK*t <= max_t]
        if len(retained_points) < 2:
            raise ValueError("TENDL tables do not cover the required temperature grid")
        grid = tuple(grid[i] for i in retained_points)
        partitions = [
            (label, {key: (name, spin, tuple(g[i] for i in retained_points))
                     for key, (name, spin, g) in table.items()})
            for label, table in partitions
        ]
    ordered = sorted(selected, key=lambda key: (sum(key), key[0]))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    provenance = args.output.with_suffix(args.output.suffix + ".csv")
    counts = Counter(selected.values())
    spin_counts, partition_counts, mass_counts = Counter(), Counter(), Counter()

    with args.output.open("w") as out, provenance.open("w", newline="") as details:
        writer = csv.writer(details, lineterminator="\n")
        writer.writerow(("Z", "N", "A", "name", "selection", "mass_excess_MeV", "mass_source",
                         "Sn_MeV", "S2n_MeV", "Sp_MeV", "S2p_MeV", "J0",
                         "spin_source", "nubase_Jpi", "partition_source"))
        out.write(f"{len(grid)}\n")
        write_values(out, grid, 12, ".2f")
        out.write(f"{len(ordered)}\n")
        for key in ordered:
            z, n = key
            a = z+n
            classification = selected[key]
            spin, spin_source, jpi, g, pf_source = structure(
                key, grid, nubase, partitions, classification == "neutron_unbound_sensitivity")
            if key in tendl:
                # These tables supply normalized G without J0. Use the same
                # ground-state weight as in the corresponding baseline chart.
                g = sample_tendl(tendl[key], grid)
                pf_source = f"TENDL2021:{args.tendl_model}"
            if key in legacy:
                name = legacy[key][0]
            else:
                element = ELEMENTS[z].lower() if z < len(ELEMENTS) else f"z{z}"
                name = f"{element}{a}"
            mass_source = "AME2020" if key in measured else args.mass
            mass_counts[mass_source] += 1
            spin_counts[spin_source] += 1
            partition_counts[pf_source] += 1
            out.write(f"{name:>14} {a:4d} {z:4d} {n:4d} {spin:7.1f} {masses[key]:16.9f}\n")
            write_values(out, g, 8, ".7e")
            energy_fields = ["" if e is None else f"{e:.9f}" for e in thresholds[key]]
            writer.writerow((z, n, a, name, classification, f"{masses[key]:.9f}", mass_source,
                             *energy_fields, spin, spin_source, jpi, pf_source))

    manifest = {
        "mass_model": args.mass,
        "common_with": args.common_with,
        "partition_priority": [name for name, _ in partitions],
        "beyond_neutrons": args.beyond_neutrons,
        "temperature_grid_GK": [grid[0], grid[-1]],
        "nuclides": len(ordered),
        "selection_counts": dict(counts),
        "mass_counts": dict(mass_counts),
        "spin_counts": dict(spin_counts),
        "partition_counts": dict(partition_counts),
        "inputs": {name: {"file": path.name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
                   for name, path in inputs.items()},
    }
    args.output.with_suffix(args.output.suffix + ".json").write_text(
        json.dumps(manifest, indent=2) + "\n")
    print(f"{args.output}: {len(ordered)} nuclides, "
          f"{counts['neutron_unbound_sensitivity']} beyond neutron drip")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", required=True, type=Path)
    parser.add_argument("--legacy", required=True, type=Path)
    parser.add_argument("--mass", required=True, choices=("frdm2012", "bskg4"))
    parser.add_argument("--common-with", choices=("frdm2012", "bskg4"))
    parser.add_argument("--partition", choices=("rauscher", "legacy"), default="rauscher")
    parser.add_argument("--alternate-partition", type=Path,
                        help="optional NSE-format partition table on the same T9 grid")
    parser.add_argument("--tendl", action="append", type=Path,
                        help="optional concatenated TENDL-2021 G(T) gzip file; repeat in priority order")
    parser.add_argument("--tendl-model", default="95n3n12",
                        help="TALYS model column for --tendl (default: %(default)s)")
    parser.add_argument("--beyond-neutrons", type=int, default=0)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if args.beyond_neutrons < 0:
        parser.error("--beyond-neutrons must be nonnegative")
    if args.tendl and args.alternate_partition:
        parser.error("choose --tendl or --alternate-partition")
    if args.common_with == args.mass:
        parser.error("--common-with must name the other mass model")
    build(args)


if __name__ == "__main__":
    main()
