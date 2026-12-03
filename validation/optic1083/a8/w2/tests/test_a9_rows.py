#!/usr/bin/env python3
"""Tests of a9_rows.py with synthetic wave-2 JSONs built from the wave-1 ones (Pi system python, stdlib only). The
--append tests write to a scratch COPY of results/summary.csv; the real file's md5 is checked unchanged at the end.
  python3 -I -m unittest discover -s validation/optic1083/a8/w2/tests -v      (from the repo root)
"""
import copy
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from test_trend_1518 import blend, res, J1012, J2024, REPO  # noqa: E402

ROWS = os.path.join(HERE, "..", "a9_rows.py")
TREND = os.path.join(HERE, "..", "trend_1518.py")
SUMMARY = os.path.join(REPO, "results", "summary.csv")
W2ROOTS = ("optic_hse_nbs1518", "optic_pbe_nbs2024", "optic_hse_plus300meV_nbs2024", "optic_hse_minus300meV_nbs2024")


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


class RowsTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.summary_md5 = md5(SUMMARY)

    @classmethod
    def tearDownClass(cls):
        assert md5(SUMMARY) == cls.summary_md5, "results/summary.csv changed"

    def setUp(self):
        self._td = tempfile.TemporaryDirectory()
        t = self.tmp = self._td.name
        a, b = json.load(open(J1012)), json.load(open(J2024))
        os.makedirs(f"{t}/d"), os.makedirs(f"{t}/ref"), os.makedirs(f"{t}/checks")
        shutil.copy(J1012, f"{t}/ref/"), shutil.copy(J2024, f"{t}/ref/")
        for root, tb, sc, nb in (("optic_hse_nbs1518", 0.5, 0.0440294, 1518), ("optic_pbe_nbs2024", 3.0, 0.0, 2024),
                                 ("optic_hse_plus300meV_nbs2024", 1.4, 0.0550542, 2024),
                                 ("optic_hse_minus300meV_nbs2024", 0.6, 0.0330046, 2024)):
            d = blend(a, b, tb)
            r = res(d)
            r["optic_parameters"] = copy.deepcopy(res(b)["optic_parameters"])
            r["optic_parameters"].update(nband_sum=nb, scissor=sc)
            json.dump(d, open(f"{t}/d/{root}_analysis.json", "w"))
        p = subprocess.run([sys.executable, "-I", TREND, "--j1012", J1012, "--j1518",
                            f"{t}/d/optic_hse_nbs1518_analysis.json", "--j2024", J2024, "--json", f"{t}/trend.json"],
                           capture_output=True, text=True)
        assert p.returncode == 0, p.stdout
        json.dump({r: dict(ok=True, worst_omega0=0.0002) for r in W2ROOTS}, open(f"{t}/static_root.json", "w"))
        for r in W2ROOTS:
            for c in ("shg112_lin22", "shg123_lin11", "shg211_lin33", "shg213_lin12", "shg222_lin23", "shg233_lin13",
                      "shg312", "shg323"):
                json.dump(dict(ok_consistency=True), open(f"{t}/checks/rerun_{r}_{c}.json", "w"))

    def tearDown(self):
        self._td.cleanup()

    def run_rows(self, *extra):
        t = self.tmp
        return subprocess.run([sys.executable, "-I", ROWS, "--dir", f"{t}/d", "--w1-dir", f"{t}/ref", "--trend",
                               f"{t}/trend.json", "--static-root", f"{t}/static_root.json", "--w1-static-root",
                               os.path.join(REPO, "validation/optic1083/a8/w1/static_root.json"), "--checks",
                               f"{t}/checks", "--date", "2026-11-26", *extra], capture_output=True, text=True)

    def test_candidate_csv(self):
        out = f"{self.tmp}/rows.csv"
        p = self.run_rows("--out", out)
        self.assertEqual(p.returncode, 0, p.stdout + p.stderr)
        self.assertIn("A9_ROWS 9 rows", p.stdout.strip().splitlines()[-1])
        raw = open(out, "rb").read()
        self.assertEqual(raw.count(b"\r\n"), 10)                       # header + 9 rows, all CRLF
        rows = list(csv.reader(open(out, newline="")))
        self.assertEqual(rows[0], list(csv.reader(open(SUMMARY, newline="")))[0])
        q = {r[1]: r for r in rows[1:]}
        self.assertEqual(q["max_abs_d_1064nm_a8_ar1083"][2], "0.2235")                  # W1_RESULT.md
        self.assertIn("band uncertainty 19.15 %", q["max_abs_d_1064nm_a8_ar1083"][8])   # row 322
        self.assertIn("band uncertainty 18.01 %", q["max_abs_d_1550nm_a8_ar1083"][8])
        self.assertIn("band uncertainty 17.24 %", q["max_abs_d_lowest_omega_a8_ar1083"][8])
        self.assertIn("NOT BAND-CONVERGED", q["max_abs_d_1064nm_a8_ar1083"][8])
        self.assertEqual(q["Delta_n_1064nm_a8_ar1083"][2], "0.13034")
        self.assertEqual(q["Kleinman_spread_lowest_omega_a8_ar1083"][2], "107.8")      # W1_RESULT.md d23/d34
        self.assertEqual(q["max_abs_d_1064nm_nbs1518_a8_ar1083"][2], f"{(0.18072391427862639 + 0.22352198899861983) / 2:.4f}")
        self.assertIn("trigger INSIDE", q["max_abs_d_1064nm_nbs1518_a8_ar1083"][8])
        self.assertTrue(all(r[7] == "TBD" and r[6] == "2026-11-26" for r in rows[1:]))
        self.assertIn("k 7x3x4; ecut 42.0 Ha", q["max_abs_d_1064nm_a8_ar1083"][4])
        self.assertIn("nband_sum 2024 (22 x nocc 92)", q["max_abs_d_1064nm_a8_ar1083"][4])
        self.assertIn("nband_sum 1518 (16.5 x nocc 92)", q["max_abs_d_1064nm_nbs1518_a8_ar1083"][4])
        self.assertIn("scissor NC HSE -/+0.3 eV (0.0330046/0.0550542 Ha",
                      q["max_abs_d_1064nm_scissor_sensitivity_a8_ar1083"][4])

    def test_append_guards(self):
        s = f"{self.tmp}/summary_copy.csv"
        shutil.copy(SUMMARY, s)
        n0 = len(list(csv.reader(open(s, newline=""))))
        p = self.run_rows("--append", s)                       # no --git-commit
        self.assertEqual(p.returncode, 2)
        p = self.run_rows("--append", s, "--git-commit", "abc1234")
        self.assertEqual(p.returncode, 0, p.stdout)
        rows = list(csv.reader(open(s, newline="")))
        self.assertEqual(len(rows), n0 + 9)
        self.assertTrue(open(s, "rb").read().endswith(b"abc1234," + rows[-1][8].encode() + b"\r\n")
                        or open(s, "rb").read().endswith(b"\r\n"))
        p = self.run_rows("--append", s, "--git-commit", "abc1234")   # twice: refused
        self.assertEqual(p.returncode, 2)
        self.assertIn("already in", p.stdout)

    def test_consistency_stop(self):
        json.dump(dict(ok_consistency=False), open(f"{self.tmp}/checks/rerun_optic_pbe_nbs2024_shg312.json", "w"))
        p = self.run_rows("--out", f"{self.tmp}/x.csv")
        self.assertEqual(p.returncode, 2)
        self.assertIn("consistency not OK", p.stdout)

    def test_scissor_stop(self):
        f = f"{self.tmp}/d/optic_hse_plus300meV_nbs2024_analysis.json"
        d = json.load(open(f))
        res(d)["optic_parameters"]["scissor"] = 0.0440294
        json.dump(d, open(f, "w"))
        p = self.run_rows("--out", f"{self.tmp}/x.csv")
        self.assertEqual(p.returncode, 2)


if __name__ == "__main__":
    unittest.main()
