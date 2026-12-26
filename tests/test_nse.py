"""Integration regressions for the gfortran build (make -C src)."""

import csv
from pathlib import Path
import math
import struct
import subprocess
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]


class NSETest(unittest.TestCase):
    def setUp(self):
        scratch = TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.case = Path(scratch.name)
        self.inputs = self.case / "in"
        self.outputs = self.case / "res"
        self.inputs.mkdir()
        self.outputs.mkdir()
        for name in ("dat", "ntwk"):
            (self.inputs / name).symlink_to(ROOT / "in" / name)

    def run_nse(self, *, table=None, trajectory=None, radiation=None, min_time=0, start=0,
                max_step=0.001, weak_model=0, ye=0.5, nucleon_statistics=None, beta_equilibrium=False,
                nuclear_data=None, weak_data=None):
        mode = 2 if beta_equilibrium else int(trajectory is None)
        settings = [weak_model, int(radiation is not None), mode, "1 1", 6e9,
                    min_time, ye, start, 1e-4]
        if max_step is not None:
            settings.append(max_step)
        if nucleon_statistics is not None:
            settings.append(nucleon_statistics)
        if nuclear_data is not None:
            settings.append(f"nuclear_data={nuclear_data}")
        if weak_data is not None:
            settings.append(f"weak_data={weak_data}")
        (self.inputs / "nse.in").write_text("\n".join(map(str, settings)) + "\n")
        if trajectory is not None:
            (self.inputs / "hydro.in").write_text(trajectory)
        if radiation is not None:
            (self.inputs / "pns.neu.dat").write_text(radiation)
        if table is not None:
            (self.inputs / "table.in").write_text(table)
        return subprocess.run([ROOT / "nse"], cwd=self.case, capture_output=True, text=True, timeout=20)

    def rows(self, filename):
        return [line.split() for line in (self.outputs / filename).read_text().splitlines()
                if line.strip() and not line.startswith("#")]

    def compositions(self):
        with (self.outputs / "nse.dat").open("rb") as source:
            def read_record():
                marker = source.read(4)
                if not marker:
                    return None
                length, = struct.unpack("=i", marker)
                payload = source.read(length)
                self.assertEqual(source.read(4), marker)
                return payload

            count, = struct.unpack("=i", read_record())
            metadata = read_record()
            mass_numbers = struct.unpack_from(f"={count}i", metadata)
            charges = struct.unpack_from(f"={count}i", metadata, count * 4)
            while (row := read_record()) is not None:
                state = struct.unpack(f"={count + 7}d", row)
                yield mass_numbers, charges, state[:7], state[7:]

    def test_table_processes_every_row_and_checks_conservation(self):
        result = self.run_nse(table=("# Ye T9 log10(rho)\n.50 5 8\n\n.40 5.2 9\n.03 87 13\n"
                                     ".03 87 15\n.5 .05 8\n.1 39 14.3\n"))
        self.assertEqual(result.returncode, 0, result.stderr)
        table = self.rows("nse.tbl")
        self.assertEqual(len(table), 6)
        self.assertTrue(all(len(row) == 29 and all(math.isfinite(float(x)) for x in row) for row in table))
        self.assertEqual([int(row[20]) for row in table[:3]], [0, 0, 0])
        self.assertTrue(int(table[3][20]) & 2)
        self.assertTrue(int(table[4][20]) & 4)
        self.assertTrue(int(table[5][20]) & 8)
        self.assertEqual([int(row[21]) for row in table], [0, 0, 2, 2, 0, 2])
        flags = [["0", "0"], ["0", "0"], ["0", "1"], ["1", "1"], ["1", "0"], ["1", "1"]]
        self.assertEqual([row[-2:] for row in table], flags)
        self.assertEqual([row[-2:] for row in self.rows("nse.log")], flags)
        self.assertIn("NSE flagged: 3, weak outside grid: 3", result.stdout)
        self.assertLess(float(table[0][12]), 0.0)
        self.assertGreater(float(table[0][14]), 0.0)
        self.assertEqual(float(table[2][25]), 11.0)
        self.assertAlmostEqual(float(table[4][22]), 1e8)
        self.assertAlmostEqual(float(table[3][23]), math.log10(0.16 * 1e39 * 1.660538782e-24), places=7)

        solutions = list(self.compositions())
        self.assertEqual(len(solutions), len(table))
        for a, z, state, x in solutions:
            self.assertTrue(all(math.isfinite(xi) and xi >= 0 for xi in x))
            self.assertAlmostEqual(math.fsum(x), 1.0, delta=1e-11)
            self.assertAlmostEqual(math.fsum(zi/ai*xi for ai, zi, xi in zip(a, z, x)), state[4], delta=1e-11)
        self.assertEqual(solutions[3][2][5], 1e15)
        self.assertLess(solutions[3][2][2], solutions[3][2][5])

    def test_extended_weak_lookup_falls_through_and_keeps_exact_grid_nodes(self):
        (self.inputs / "chart").write_text(
            "2\n1 100\n3\nn 1 0 1 .5 8.0713\n1 1\n"
            "p 1 1 0 .5 7.28897\n1 1\nNi65 65 28 37 .5 -65\n1 1\n"
        )
        closed = "closed_charge 0 0\n"
        (self.inputs / "rates").write_text(
            "NSE_WEAK_CHART_V1\n3\n1 0 8.0713 0 0\n" + closed * 4
            + "1 1 7.28897 0 0\n" + closed * 4 + "65 28 -65 1 17\n"
            + "Langanke2003 -17 0.0005\n" + closed * 2 + "Marketin2016 18 0.002\n"
        )
        (self.inputs / "weak_tables.dat").write_text(
            "NSE_WEAK_TABLES_V1\n3\n"
            "65 28 1 original 2 2\n1 1.5\n10 12\n-1 1 -1 1\n-1 1 -1 1\n"
            "65 28 1 hole 2 2\n1 1.5\n10 12\n1 2 1 2\n1 2 0 0\n"
            "65 28 1 mixed 2 2\n1 1.5\n10 12\n2 2 3 3\n2 2 2 2\n"
        )
        result = self.run_nse(table=".1 10 11\n.1 20 12\n.1 20 13.5\n",
                              nucleon_statistics="fermi_dirac", nuclear_data="chart", weak_data="rates")
        self.assertEqual(result.returncode, 0, result.stderr)
        with (self.outputs / "weak_rates.csv").open() as source:
            rows = [row for row in csv.DictReader(source) if row["parent"] == "Ni65"]
        ec = [row for row in rows if row["channel"] == "ec"]
        self.assertEqual([row["source"] for row in ec], ["mixed", "original", "Langanke2003"])
        self.assertAlmostEqual(float(ec[0]["rate_s_1"]), 100.0)
        self.assertAlmostEqual(float(ec[1]["rate_s_1"]), 10.0)
        self.assertGreater(float(ec[2]["rate_s_1"]), 0.0)
        self.assertTrue(all(int(row[21]) == 0 for row in self.rows("nse.tbl")))
        self.assertGreater(float(self.rows("nse.tbl")[1][15]), 0.0)
        # A mismatched parent mass must be rejected before the outputs are touched.
        chart = self.inputs / "chart"
        chart.write_text(chart.read_text().replace("-65", "-64"))
        result = self.run_nse(table=".1 10 11\n", nucleon_statistics="fermi_dirac",
                              nuclear_data="chart", weak_data="rates")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("NSE chart masses disagree", result.stderr)
        self.assertEqual(len(self.rows("nse.tbl")), 3)

    def test_bundled_nuclear_charts(self):
        for model, counts in ("frdm2012", (7297, 7458, 7519)), ("bskg4", (6928, 7033, 7050)):
            for variant, count in zip(("n0", "n2", "n3", "talys.n0"), (*counts, counts[0])):
                chart = f"{model}.{variant}"
                with self.subTest(chart=chart):
                    result = self.run_nse(table=".0359438357 18.4946094670337 12.16641101\n",
                                          nucleon_statistics="fermi_dirac",
                                          nuclear_data=f"dat/nuclear/{chart}")
                    self.assertEqual(result.returncode, 0, result.stderr)
                    a, z, _, x = next(self.compositions())
                    self.assertEqual(len(x), count)
                    self.assertAlmostEqual(math.fsum(x), 1.0, delta=1e-10)
                    self.assertAlmostEqual(math.fsum(zi/ai*xi for ai, zi, xi in zip(a, z, x)),
                                           0.0359438357, delta=1e-10)

    def test_bundled_weak_rates(self):
        import hashlib
        import json

        directory = ROOT / "in/dat/weak"
        shared = hashlib.sha256((directory / "weak_tables.dat").read_bytes()).hexdigest()
        for model in ("frdm2012", "bskg4"):
            for width in ("n0", "n2", "n3"):
                chart = f"{model}.{width}"
                rate = directory / f"{chart}.weak"
                with self.subTest(chart=chart):
                    manifest = json.loads(rate.with_suffix(".weak.json").read_text())
                    self.assertEqual(manifest["weak_tables_sha256"], shared)
                    self.assertEqual(manifest["weak_file_sha256"], hashlib.sha256(rate.read_bytes()).hexdigest())
                    chart_path = directory / manifest["chart"]
                    self.assertEqual(manifest["chart_sha256"], hashlib.sha256(chart_path.read_bytes()).hexdigest())
                    result = self.run_nse(table=".0359438357 18.4946094670337 12.166641101\n",
                                          nucleon_statistics="fermi_dirac", nuclear_data=f"dat/nuclear/{chart}",
                                          weak_data=f"dat/weak/{rate.name}")
                    self.assertEqual(result.returncode, 0, result.stderr)
                    with (self.outputs / "weak_summary.csv").open() as source:
                        budget, = csv.DictReader(source)
                    self.assertLess(float(budget["dYe_ec"]), 0)
                    self.assertGreater(float(budget["dYe_beta_minus"]), 0)
                    self.assertEqual(int(self.rows("nse.tbl")[0][21]), 0)

    def test_clamped_points_reuse_the_same_boundary_values(self):
        result = self.run_nse(table=".03 300 15\n.03 400 16\n.5 .005 0\n")
        self.assertEqual(result.returncode, 0, result.stderr)
        first, second, low = self.rows("nse.tbl")
        self.assertEqual(first[3:], second[3:])
        self.assertEqual(int(first[20]) & 6, 6)
        self.assertEqual(int(first[21]), 3)
        self.assertEqual(float(first[22]), 275e9)
        self.assertEqual(float(first[24]), 100e9)
        self.assertEqual(float(first[25]), 11.0)
        self.assertEqual(int(low[21]), 3)
        self.assertEqual(float(low[24]), 0.01e9)
        self.assertEqual(float(low[25]), 1.0)
        self.assertTrue(all(float(low[index]) == 0 for index in (9, 11, 13, 15)))

    def test_fermi_dirac_table_solves_degenerate_point(self):
        table = ".5 87 3\n.0359438357 9 12.320505356\n.5 .05 8\n"
        result = self.run_nse(table=table)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual([int(row[20]) for row in self.rows("nse.tbl")], [0, 8, 4])
        dilute_classical = next(self.compositions())[3]

        result = self.run_nse(table=table, max_step=None, nucleon_statistics="  fermi_dirac # free nucleons")
        self.assertEqual(result.returncode, 0, result.stderr)
        header = (self.outputs / "nse.log").read_text().splitlines()[0]
        self.assertIn("nucleon_statistics=fermi_dirac", header)
        rows = self.rows("nse.tbl")
        self.assertEqual([int(row[20]) for row in rows], [0, 0, 4])
        self.assertAlmostEqual(float(rows[1][16]), 0.877490747, delta=1e-8)
        compositions = list(self.compositions())
        self.assertLess(math.fsum(abs(x-y) for x,y in zip(dilute_classical, compositions[0][3])), 1e-9)
        for a, z, state, x in compositions:
            self.assertTrue(all(math.isfinite(xi) and xi >= 0 for xi in x))
            self.assertAlmostEqual(math.fsum(x), 1.0, delta=1e-11)
            self.assertAlmostEqual(math.fsum(zi/ai*xi for ai, zi, xi in zip(a,z,x)), state[4], delta=1e-11)

    def test_fermi_dirac_trajectory_reaches_end(self):
        trajectory = "0 1.9e12 9.5e9 1e7\n0.002 1.9e12 9e9 1e7\n"
        result = self.run_nse(trajectory=trajectory, ye=0.035)
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(self.rows("nse.log")[0][5:7], ["8", "4"])

        result = self.run_nse(trajectory=trajectory, ye=0.035, nucleon_statistics="fermi_dirac")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue(all(row[5:7] == ["0", "0"] for row in self.rows("nse.log")))
        self.assertEqual(float(self.rows("hydro.out")[-1][0]), 0.002)

    def test_beta_nse_conserves_baryons_and_charge_without_weak_tables(self):
        (self.inputs / "ntwk").unlink()
        result = self.run_nse(table=f"9 {math.log10(2091728734648.7078):.17g}\n",
                              nucleon_statistics="fermi_dirac", beta_equilibrium=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        data, = self.rows("beta.tbl")
        self.assertEqual(data[-1], "0")
        _, _, _, ye, _, _, mu_n, mu_p, mu_e, mu_e_coul, residual, mass, charge, electrons, _ = map(float, data)
        self.assertAlmostEqual(ye, 0.10744921, delta=1e-7)
        self.assertAlmostEqual(residual, mu_n-mu_p-mu_e-mu_e_coul, delta=1e-12)
        self.assertLess(abs(residual), 1e-8)
        self.assertTrue(all(abs(error) < 1e-11 for error in (mass, charge, electrons)))

        (a, z, state, x), = self.compositions()
        self.assertTrue(all(math.isfinite(xi) and xi >= 0 for xi in x))
        self.assertAlmostEqual(math.fsum(x), 1.0, delta=1e-11)
        self.assertAlmostEqual(math.fsum(zi/ai*xi for ai, zi, xi in zip(a, z, x)), ye, delta=1e-11)
        self.assertEqual(state[4], ye)

    def test_beta_nse_rejects_unsupported_rows_without_a_placeholder_composition(self):
        result = self.run_nse(table="9 12.32\n9 15\n0.05 12\n",
                              nucleon_statistics="fermi_dirac", beta_equilibrium=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual([row[-1] for row in self.rows("beta.tbl")], ["0", "2", "4"])
        self.assertEqual(len(list(self.compositions())), 1)
        self.assertIn("step 1 nse_status 0", (self.outputs / "x_end.dat").read_text().splitlines()[0])

    def test_trajectory_does_not_clamp_weak_rates(self):
        trajectory = "0 1e13 8.7e10 1e7\n0.002 1e13 8.7e10 1e7\n"
        result = self.run_nse(trajectory=trajectory)
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(self.rows("nse.log")[0][5:], ["0", "2", "0", "1"])
        self.assertEqual(float(self.rows("hydro.out")[0][5]), 0.0)
        self.assertTrue(math.isnan(float(self.rows("hydro.out")[0][4])))

    def test_trajectory_leaves_weak_flag_clear_when_nse_is_rejected(self):
        trajectory = "0 1e15 8.7e10 1e7\n0.002 1e15 8.7e10 1e7\n"
        result = self.run_nse(trajectory=trajectory)
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(self.rows("nse.log")[0][5:], ["2", "4", "1", "0"])
        self.assertIn("NSE flagged: 1, weak outside grid: 0", result.stdout)

    def test_trajectory_stops_at_last_time_and_uses_first_step(self):
        trajectory = "0 1e8 1e10 1e7\n0.0003 1e8 1e10 1e7\n0.002 1.2e8 1.02e10 1e7\n"
        result = self.run_nse(trajectory=trajectory)
        self.assertEqual(result.returncode, 0, result.stderr)
        steps = [[float(token) for token in row] for row in self.rows("hydro.out")]
        self.assertEqual(steps[0][5], 1e-4)
        self.assertEqual(steps[-1][0], .002)
        self.assertEqual(steps[-1][5], 0.0)
        self.assertTrue(all(a[0] < b[0] for a, b in zip(steps, steps[1:])))

        result = self.run_nse(trajectory=trajectory, start=.002)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(len(self.rows("hydro.out")), 1)

    def test_antineutrino_uses_time_and_decreases_ye(self):
        trajectory = "0 1e8 1e10 1e7\n0.0003 1e8 1e10 1e7\n0.002 1.2e8 1.02e10 1e7\n"
        radiation = ("0 0 0 0 0 10 10\n0.00015 0 0 0 1e51 10 10\n"
                     "0.001 0 0 0 1e51 10 10\n0.002 0 0 0 1e51 10 10\n")
        result = self.run_nse(trajectory=trajectory, radiation=radiation)
        self.assertEqual(result.returncode, 0, result.stderr)
        steps = [[float(token) for token in row] for row in self.rows("hydro.out")]
        self.assertEqual(steps[0][7], 0.0)
        self.assertLess(steps[1][7], 0.0)
        self.assertTrue(any(row[0] == .00015 for row in steps))
        self.assertTrue(any(row[0] == .001 for row in steps))

        fine = self.run_nse(trajectory=trajectory, radiation=radiation, max_step=1e-5)
        self.assertEqual(fine.returncode, 0, fine.stderr)
        self.assertAlmostEqual(steps[-1][3], float(self.rows("hydro.out")[-1][3]), delta=1e-5)

    def test_unsupported_inputs_fail_before_overwriting_results(self):
        old = self.outputs / "nse.tbl"
        old.write_text("existing results")
        result = self.run_nse(table="# no points\n\n")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("input is empty", result.stderr)
        self.assertEqual(old.read_text(), "existing results")
        result = self.run_nse(table=".50 5 8\n", weak_model=1)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Only nbet=0", result.stderr)


if __name__ == "__main__":
    unittest.main()
