#!/usr/bin/env python3
"""Normalize the archived weak rates and match them to saved NSE abundances."""

import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
from contextlib import closing
import csv
from dataclasses import dataclass
import gzip
import hashlib
from itertools import groupby
import json
import math
from pathlib import Path
import re
import sqlite3
import tempfile

OUTPUT = Path.cwd()
SOURCES = OUTPUT / "sources"
FRIB = "https://groups.frib.msu.edu/charge_exchange/weakrate_tables/"
PUBLIC_TABLES = (
    "https://github.com/pynucastro/pynucastro/tree/"
    "d0b329ba9a21da7062dfe487e2827aeeacdb3142/pynucastro/data/tabular/"
)
RAVLIC = "https://people.frib.msu.edu/~zegers/"
CHANNEL_DZ = {"ec": -1, "beta_plus": -1, "pc": 1, "beta_minus": 1}
ELEMENTS = "n H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn".lower().split()
PAIR_HEADER = re.compile(r"^\s*pos(?:itive|\.)\s+daughter.*?\bz=\s*(\d+).*?\ba=\s*(\d+)", re.I)
SUZUKI_HEADER = re.compile(r"^!\s*(\d+)([a-z]+).*?->\s*(\d+)([a-z]+)\b(.*)", re.I)
PF_TRANSITION = re.compile(r"Z=(\d+),N=(\d+)-->Z=(\d+),N=(\d+)")
SUZUKI_CHANNEL = re.compile(r"e-capture|beta-decay|p\s*\(e\+\)-capture|e\+-capture|betap(?:\(e\+\))?-decay|e\+-decay", re.I)
HEADER_CORRECTIONS = {
    # The transition names and the adjacent isobar headers resolve these typos.
    "lmp_supplement": {
        "daughter Mn57 z=26 n=31": "daughter Mn57 z=25 n=32",
        "daughter Ga65 z=32 n=33": "daughter Ga65 z=31 n=34",
    },
    "ffn": {
        "daughter ni58 z=28 n=30 a=57": "daughter ni58 z=28 n=30 a=58",
        "daughter co59 z=27 n=32 a=56": "daughter co59 z=27 n=32 a=59",
        "daughter fe59 z=26 n=33 a=56": "daughter fe59 z=26 n=33 a=59",
    },
}


@dataclass(frozen=True)
class Source:
    name: str
    file: str
    doi: str
    url: str
    priority: int | None
    floor: float
    format: str = "pair"
    archive_url: str = ""


def frib(name, file, doi, priority, floor, archived):
    return Source(
        name, file, doi, FRIB + file, priority, floor,
        archive_url=f"https://web.archive.org/web/{archived}id_/{FRIB}{file}",
    )


def source_list():
    integrated = "rate_table_Ravlic_others.txt"
    shell_model = "rate_table_SM_Ravlic_others.txt"
    sources = [
        Source("frib_v13", integrated, "10.1103/5r9z-ygmx", FRIB + integrated, 5, -60, "integrated",
               f"https://web.archive.org/web/20241203045937id_/{FRIB}{integrated}"),
        Source("frib_v13_sm", shell_model, "10.1103/5r9z-ygmx", FRIB + shell_model, None, -60, "integrated",
               f"https://web.archive.org/web/20241203045948id_/{FRIB}{shell_model}"),
        Source("ravlic_gtff", "ravlicrates_GTFF_formatNuLib.dat", "10.1103/5r9z-ygmx",
               RAVLIC + "ravlicrates_GTFF_formatNuLib.dat", 10, -60, "ravlic"),
        Source("ravlic_gt", "ravlicrates_GT_formatNuLib.dat", "10.1103/5r9z-ygmx",
               RAVLIC + "ravlicrates_GT_formatNuLib.dat", None, -60, "ravlic"),
        frib("suzuki_honma_pf", "suzuki_honma_gxpf1j.dat", "", 25, -500, "20250828115439"),
        frib("lmp_frib", "lmprates.dat", "10.1016/S0375-9474(00)00131-7", 30, -99.999, "20250819065736"),
        Source("lmp_supplement", "1-s2.0-S0092640X01908654-mmc01.txt", "10.1006/adnd.2001.0865",
               PUBLIC_TABLES + "langanke", 35, -99.999),
        frib("oda", "odarates.dat", "10.1006/adnd.1994.1007", 40, -100, "20250819181333"),
        Source("pruet_fuller", "pruet_fuller_datafile2.txt", "10.1086/376753",
               PUBLIC_TABLES + "pruet_fuller", 45, -100, "pruet"),
        frib("ffn", "ffnrates.dat", "10.1086/159597", 50, -99.999, "20250819054342"),
    ]
    for path in sorted(SOURCES.glob("A*_ScrExp.odat.gz")):
        filename = path.name.removesuffix(".gz")
        mass = filename.split("_")[0].lower()
        sources.append(Source(
            "suzuki_sd_" + mass, filename, "10.3847/0004-637X/817/2/163",
            PUBLIC_TABLES + "suzuki", 20, -500, "suzuki",
        ))
    if sum(source.format == "suzuki" for source in sources) != 12:
        raise ValueError("Expected all 12 original Suzuki sd-shell files for A=17–28")
    return sources


def pair_series(lines, ec_only):
    pending = None
    rows = []
    for line_number, line in enumerate(lines, 1):
        match = PAIR_HEADER.match(line)
        if match:
            if pending is not None:
                yield from pair_channels(pending, rows, ec_only)
            daughter_z, mass = map(int, match.groups())
            pending = mass, daughter_z, line_number
            rows = []
        elif pending is not None and line.lstrip()[:1].isdigit():
            fields = tuple(map(float, line.split()))
            if len(fields) != 9:
                raise ValueError(f"Expected 9 columns at line {line_number}")
            rows.append(fields)
    if pending is not None:
        yield from pair_channels(pending, rows, ec_only)


def pair_channels(block, rows, ec_only):
    mass, lower_z, line_number = block
    columns = [("ec", lower_z + 1, 4)]
    if not ec_only:
        columns.extend([
            ("beta_plus", lower_z + 1, 3),
            ("pc", lower_z, 7),
            ("beta_minus", lower_z, 6),
        ])
    for channel, parent_z, index in columns:
        yield (mass, parent_z, channel, line_number), [(r[0], r[1], r[index]) for r in rows]


def suzuki_series(lines):
    pending = None
    rows = []
    for line_number, line in enumerate(lines, 1):
        match = SUZUKI_HEADER.match(line)
        if match:
            if pending is not None:
                yield pending, rows
            mass, parent, daughter_mass, daughter, label = match.groups()
            process = SUZUKI_CHANNEL.search(label)
            if process is None:
                raise ValueError(f"Unknown Suzuki channel at line {line_number}: {line}")
            process = process.group().lower()
            if process == "e-capture":
                channel = "ec"
            elif process == "beta-decay":
                channel = "beta_minus"
            elif process.endswith("capture"):
                channel = "pc"
            else:
                channel = "beta_plus"
            parent_z = ELEMENTS.index(parent.lower())
            daughter_z = ELEMENTS.index(daughter.lower())
            if mass != daughter_mass or daughter_z - parent_z != CHANNEL_DZ[channel]:
                raise ValueError(f"Inconsistent Suzuki transition at line {line_number}: {line}")
            pending = int(mass), parent_z, channel, line_number
            rows = []
        elif pending is not None and line.lstrip()[:1].isdigit():
            density, log_temperature, _, _, _, rate, _, _ = map(float, line.split())
            rows.append((10 ** (log_temperature - 9), density, rate))
    if pending is not None:
        yield pending, rows


def pruet_series(lines):
    blocks = {}
    for line_number, line in enumerate(lines, 1):
        if not PF_TRANSITION.match(line[23:48]):
            if blocks and line.strip():
                raise ValueError(f"Invalid Pruet–Fuller data at line {line_number}")
            continue
        temperature, density = float(line[:6]), float(line[7:11])
        for reaction, columns in [(line[23:48], (49, 60)), (line[80:105], (106, 117))]:
            match = PF_TRANSITION.match(reaction)
            if match is None:
                if reaction.strip():
                    raise ValueError(f"Invalid Pruet–Fuller reaction at line {line_number}: {reaction}")
                continue
            zp, np, zd, nd = map(int, match.groups())
            if zp + np != zd + nd or abs(zd - zp) != 1:
                raise ValueError(f"Invalid Pruet–Fuller transition at line {line_number}")
            channels = ("beta_plus", "ec") if zp > zd else ("beta_minus", "pc")
            for channel, start in zip(channels, columns):
                value = line[start:start + 8].strip()
                if value:
                    _, rows = blocks.setdefault((zp + np, zp, channel), (line_number, []))
                    rows.append((temperature, density, float(value)))
    for (mass, parent_z, channel), (line_number, rows) in sorted(blocks.items()):
        yield (mass, parent_z, channel, line_number), rows


def integrated_series(lines):
    header = lines[0].split()
    if header != ["A", "Z", "t9", "lrhoYe", "mu_e", "beta+", "e", "nue", "beta-", "e+", "nubar", "ID"]:
        raise ValueError("Unexpected FRIB v1.3 header")
    samples = ((i, line.split()) for i, line in enumerate(lines[1:], 2) if line.strip())
    for (mass, higher_z), block in groupby(samples, key=lambda row: tuple(map(int, row[1][:2]))):
        block = list(block)
        if len(block) != 120 or any(len(fields) != 12 for _, fields in block):
            raise ValueError(f"Invalid FRIB v1.3 grid for A={mass}, Z={higher_z}")
        identifiers = [int(fields[11]) for _, fields in block]
        if not any(identifiers):
            continue
        for channel, z, index in [
            ("ec", higher_z, 6), ("beta_plus", higher_z, 5),
            ("pc", higher_z - 1, 9), ("beta_minus", higher_z - 1, 8),
        ]:
            rows = [
                (float(fields[2]), float(fields[3]), float(fields[index]), upstream_id)
                for (_, fields), upstream_id in zip(block, identifiers)
            ]
            yield (mass, z, channel, block[0][0]), rows


SCHEMA = """
PRAGMA foreign_keys = ON;
CREATE TABLE source (
    id TEXT PRIMARY KEY, filename TEXT NOT NULL, doi TEXT NOT NULL,
    url TEXT NOT NULL, archive_url TEXT NOT NULL, priority INTEGER,
    floor REAL NOT NULL, format TEXT NOT NULL, sha256 TEXT NOT NULL
);
CREATE TABLE series (
    id INTEGER PRIMARY KEY, source_id TEXT NOT NULL REFERENCES source(id),
    a INTEGER NOT NULL, parent_z INTEGER NOT NULL, daughter_z INTEGER NOT NULL,
    channel TEXT NOT NULL, source_line INTEGER NOT NULL,
    t9_min REAL NOT NULL, t9_max REAL NOT NULL,
    log10_rhoye_min REAL NOT NULL, log10_rhoye_max REAL NOT NULL,
    n_t9 INTEGER NOT NULL, n_rhoye INTEGER NOT NULL,
    n_points INTEGER NOT NULL, n_above_floor INTEGER NOT NULL,
    UNIQUE (source_id, a, parent_z, channel)
);
CREATE INDEX find_rates ON series(a, parent_z, channel);
CREATE TABLE point (
    series_id INTEGER NOT NULL REFERENCES series(id),
    t9 REAL NOT NULL, log10_rhoye REAL NOT NULL, log10_rate REAL NOT NULL,
    upstream_id INTEGER,
    PRIMARY KEY (series_id, t9, log10_rhoye)
) WITHOUT ROWID;
CREATE VIEW rate_options AS
SELECT series.*, source.priority, source.floor, source.doi
FROM series JOIN source ON source.id = series.source_id
WHERE source.priority IS NOT NULL AND series.n_above_floor > 0;
CREATE VIEW tabulated_point AS
SELECT point.* FROM point JOIN rate_options ON rate_options.id = point.series_id
WHERE point.log10_rate > rate_options.floor
AND (point.upstream_id IS NULL OR point.upstream_id <> 0);
"""


def create_catalog(connection):
    connection.executescript(SCHEMA)
    summaries = {}
    for source in source_list():
        path = SOURCES / (source.file + ".gz")
        raw = gzip.decompress(path.read_bytes())
        sha256 = hashlib.sha256(raw).hexdigest()
        lines = raw.decode("ascii").splitlines()
        for original, corrected in HEADER_CORRECTIONS.get(source.name, {}).items():
            lines = [line.replace(original, corrected) for line in lines]
        connection.execute("INSERT INTO source VALUES (?,?,?,?,?,?,?,?,?)", (
            source.name, path.name, source.doi, source.url, source.archive_url,
            source.priority, source.floor, source.format, sha256,
        ))
        if source.format == "suzuki":
            series = suzuki_series(lines)
        elif source.format == "pruet":
            series = pruet_series(lines)
        elif source.format == "integrated":
            series = integrated_series(lines)
        else:
            series = pair_series(lines, source.format == "ravlic")
        counts = Counter()
        for identity, rows in series:
            mass, parent_z, channel, line = identity
            daughter_z = parent_z + CHANNEL_DZ[channel]
            if not (0 <= parent_z <= mass and 0 <= daughter_z <= mass):
                raise ValueError(f"{source.name}:{line}: invalid A/Z")
            if source.format != "integrated":
                rows = [(*row, None) for row in rows]
            if not rows or not all(t > 0 and all(map(math.isfinite, (t, d, r))) for t, d, r, _ in rows):
                raise ValueError(f"{source.name}:{line}: empty or non-finite grid")
            coordinates = {(t, d) for t, d, _, _ in rows}
            if len(coordinates) != len(rows):
                raise ValueError(f"{source.name}:{line}: duplicate grid coordinates")
            t9 = {t for t, _, _, _ in rows}
            density = {d for _, d, _, _ in rows}
            if len(rows) != len(t9) * len(density):
                raise ValueError(f"{source.name}:{line}: incomplete rectangular grid")
            above_floor = sum(rate > source.floor and upstream_id != 0 for _, _, rate, upstream_id in rows)
            if any(rate < source.floor for _, _, rate, _ in rows):
                raise ValueError(f"{source.name}:{line}: rate below declared floor")
            cursor = connection.execute("INSERT INTO series VALUES (NULL,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", (
                source.name, mass, parent_z, daughter_z, channel, line, min(t9), max(t9),
                min(density), max(density), len(t9), len(density), len(rows), above_floor,
            ))
            connection.executemany("INSERT INTO point VALUES (?,?,?,?,?)", (
                (cursor.lastrowid, *row) for row in rows
            ))
            counts[channel] += bool(above_floor)
        if not counts:
            raise ValueError(f"{source.name}: no rate series read")
        summaries[source.name] = dict(counts)
    connection.commit()
    if connection.execute("PRAGMA integrity_check").fetchall() != [("ok",)]:
        raise RuntimeError("SQLite integrity check failed")
    return summaries


def write_csv(path, columns, rows):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


def export_index(connection):
    for table, filename, order in [
        ("source", "sources.csv", "priority IS NULL,priority,id"),
        ("series", "rate_index.csv", "a,parent_z,channel,source_id"),
    ]:
        cursor = connection.execute(f"SELECT * FROM {table} ORDER BY {order}")
        write_csv(OUTPUT / filename, [column[0] for column in cursor.description], cursor)


def bracket(axis, x):
    pos = bisect_left(axis, x)
    if pos < len(axis) and axis[pos] == x:
        return axis[pos:pos + 1]
    return axis[pos - 1:pos + 1] if 0 < pos < len(axis) else []


def export_coverage(connection, isotopes, state):
    with state.open(newline="") as file:
        point = next(row for row in csv.DictReader(file) if row["case"] == "sumiyoshi_log")
    temperature = float(point["T9"])
    density = math.log10(float(point["rho_g_cm3"]) * float(point["Ye"]))

    options = defaultdict(list)
    for sid, source, mass, parent_z, channel, floor in connection.execute("""
        SELECT id,source_id,a,parent_z,channel,floor FROM rate_options
        ORDER BY priority,source_id
    """):
        options[mass, parent_z, channel].append((sid, source, floor))

    matched = {}
    for key, choices in options.items():
        for sid, source, floor in choices:
            grid = {(t, d): (rate, upstream_id) for t, d, rate, upstream_id in connection.execute(
                "SELECT t9,log10_rhoye,log10_rate,upstream_id FROM point WHERE series_id=?", (sid,)
            )}
            ts = bracket(sorted({t for t, _ in grid}), temperature)
            ds = bracket(sorted({d for _, d in grid}), density)
            corners = [grid[t, d] for t in ts for d in ds]
            if (corners and all(rate > floor and upstream_id != 0 for rate, upstream_id in corners)
                    and len({upstream_id for _, upstream_id in corners}) == 1):
                matched[key] = source
                break

    with isotopes.open(newline="") as file:
        records = list(csv.DictReader(file))
    cases = defaultdict(list)
    for row in records:
        if int(row["A"]) > 1:
            cases[row["case"]].append(row)

    rows = []
    for case, group in cases.items():
        total_x = math.fsum(float(row["X"]) for row in group)
        unbound = [row for row in group if row["added_neutron_unbound"] == "1"]
        unbound_x = math.fsum(float(row["X"]) for row in unbound)
        for channel in CHANNEL_DZ:
            listed = [row for row in group if (int(row["A"]), int(row["Z"]), channel) in options]
            covered = [row for row in listed if (int(row["A"]), int(row["Z"]), channel) in matched]
            mass_x = math.fsum(float(row["X"]) for row in covered)
            unbound_listed = [row for row in listed if row["added_neutron_unbound"] == "1"]
            unbound_covered = [row for row in covered if row["added_neutron_unbound"] == "1"]
            covered_unbound_x = math.fsum(float(row["X"]) for row in unbound_covered)
            rows.append((case, channel, len(group), len(listed), len(covered),
                         mass_x, total_x, mass_x / total_x if total_x else 0,
                         len(unbound), len(unbound_listed), len(unbound_covered),
                         covered_unbound_x, unbound_x))
    write_csv(OUTPUT / "coverage_zone099_170s.csv", (
        "case", "channel", "composite_parents", "parents_listed", "parents_at_state",
        "X_at_state", "X_composite_total", "fraction_of_composite_X_at_state",
        "unbound_parents", "unbound_parents_listed", "unbound_parents_at_state",
        "X_unbound_at_state", "X_unbound_total",
    ), rows)
    abundant = []
    for case, group in cases.items():
        for row in sorted(group, key=lambda r: float(r["X"]), reverse=True)[:15]:
            mass, parent_z = int(row["A"]), int(row["Z"])
            abundant.append((case, row["nuclide"], mass, parent_z, row["X"], *(
                matched.get((mass, parent_z, channel), "") for channel in CHANNEL_DZ
            )))
    write_csv(OUTPUT / "abundant_zone099_170s.csv", (
        "case", "parent", "A", "Z", "X", *CHANNEL_DZ,
    ), abundant)


def main():
    global OUTPUT, SOURCES
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--isotopes", type=Path)
    parser.add_argument("--state", type=Path)
    args = parser.parse_args()
    OUTPUT, SOURCES = args.output, args.sources
    OUTPUT.mkdir(parents=True, exist_ok=True)
    if bool(args.isotopes) != bool(args.state):
        parser.error("--isotopes and --state must be used together")
    with tempfile.TemporaryDirectory(dir=OUTPUT) as temp:
        staged = Path(temp) / "weak_rates.sqlite"
        with closing(sqlite3.connect(staged)) as connection:
            summaries = create_catalog(connection)
            export_index(connection)
            if args.isotopes:
                export_coverage(connection, args.isotopes, args.state)
        staged.replace(OUTPUT / "weak_rates.sqlite")
    print(json.dumps(summaries, indent=2))


if __name__ == "__main__":
    main()
