#!/usr/bin/env python3
"""Tests of trend_1518.py on the wave-1 analysis JSONs (results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs{1012,2024}
_analysis.json) with synthetic 1518 JSONs (wave 2 has not been analysed yet). Pi system python, stdlib only:
  python3 -I -m unittest discover -s validation/optic1083/a8/w2/tests -v      (from the repo root)
"""
import copy
import json
import math
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
SCRIPT = os.path.join(HERE, "..", "trend_1518.py")
W1 = os.path.join(REPO, "results", "stage3", "SA_ClO4", "a8_ar1083")
J1012 = os.path.join(W1, "optic_hse_nbs1012_analysis.json")
J2024 = os.path.join(W1, "optic_hse_nbs2024_analysis.json")


def blend(a, b, t):
    """every float leaf a + t (b - a); ints, strings, bools and None from b"""
    if isinstance(a, dict):
        return {k: blend(a[k], b[k], t) for k in b}
    if isinstance(a, list):
        return [blend(x, y, t) for x, y in zip(a, b)]
    if isinstance(a, bool) or not isinstance(a, (int, float)) or not isinstance(b, (int, float)):
        return b
    if isinstance(a, int) and isinstance(b, int):          # counts (nocc, k grid, nband) stay integers
        return b
    return a + t * (b - a)


def res(d):
    r = d["results"]
    return r[0] if isinstance(r, list) else r


class TrendTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(J1012) as f:
            cls.a = json.load(f)
        with open(J2024) as f:
            cls.b = json.load(f)

    def synth(self, t=0.5, edit=None):
        d = blend(self.a, self.b, t)
        r = res(d)
        r["optic_parameters"] = copy.deepcopy(res(self.b)["optic_parameters"])
        r["optic_parameters"]["nband_sum"] = 1518
        r["nan_gate"] = dict(status="PASS")
        if edit:
            edit(r)
        fd, p = tempfile.mkstemp(suffix="_nbs1518.json", dir=self.tmp)
        with os.fdopen(fd, "w") as f:
            json.dump(d, f)
        return p

    def run_it(self, j1518, j1012=J1012, j2024=J2024):
        out = os.path.join(self.tmp, "trend.json")
        p = subprocess.run([sys.executable, "-I", SCRIPT, "--j1012", j1012, "--j1518", j1518, "--j2024", j2024,
                            "--json", out], capture_output=True, text=True)
        js = None
        if p.returncode == 0:
            with open(out) as f:
                js = json.load(f)
        return p, js

    def setUp(self):
        self._td = tempfile.TemporaryDirectory()
        self.tmp = self._td.name

    def tearDown(self):
        self._td.cleanup()

    def test_midpoint_inside(self):
        p, js = self.run_it(self.synth(0.5))
        self.assertEqual(p.returncode, 0, p.stdout + p.stderr)
        last = p.stdout.strip().splitlines()[-1]
        self.assertTrue(js["trigger"]["inside"])
        self.assertTrue(js["all_quantities"]["inside"])
        self.assertTrue(last.startswith("TREND_1518 trigger INSIDE; all quantities INSIDE (0 of "), last)
        # 3 max|d| (trigger) + 8 Re d x 3 points + (Delta n + 3 n) x 4 linear points
        self.assertEqual(len(js["trigger"]["quantities"]), 3)
        self.assertEqual(js["all_quantities"]["n"], 3 + 3 * 8 + 4 * 4)
        row = {x["quantity"]: x for x in js["rows"]}["max|d| 1064"]
        self.assertAlmostEqual(row["v1012"], 0.1807, places=4)      # W1_RESULT.md: 0.1807
        self.assertAlmostEqual(row["v2024"], 0.2235, places=4)      # W1_RESULT.md: 0.2235
        self.assertAlmostEqual(row["t"], 0.5, places=9)

    def test_endpoint_is_inside(self):
        p, js = self.run_it(self.synth(0.0))       # 1518 = 1012 values: closed range
        self.assertEqual(p.returncode, 0, p.stdout)
        self.assertTrue(js["all_quantities"]["inside"])

    def test_trigger_outside(self):
        def edit(r):
            r["chi2"]["static"]["max_abs_d_pm_V"] = 0.2400          # 2024 static is 0.2299
        p, js = self.run_it(self.synth(0.5, edit))
        self.assertEqual(p.returncode, 0, p.stdout)
        self.assertFalse(js["trigger"]["inside"])
        self.assertEqual(js["trigger"]["outside"], ["max|d| static"])
        self.assertIn("REPORT TO ANANTHA", p.stdout)
        self.assertIn("TREND_1518 trigger OUTSIDE; all quantities OUTSIDE (1 of 43 outside)",
                      p.stdout.strip().splitlines()[-1])
        row = {x["quantity"]: x for x in js["rows"]}["max|d| static"]
        self.assertAlmostEqual(row["beyond_pct_of_2024"], 100 * (0.2400 - 0.22986688270298383) / 0.22986688270298383)

    def test_info_outside_only(self):
        def edit(r):
            r["chi2"]["at"]["1064"]["d_pm_V"]["d34"][0] = 1.0       # far outside, max|d| untouched
        p, js = self.run_it(self.synth(0.5, edit))
        self.assertEqual(p.returncode, 0, p.stdout)
        self.assertTrue(js["trigger"]["inside"])
        self.assertEqual(js["all_quantities"]["outside"], ["Re d34 1064"])
        self.assertNotIn("REPORT TO ANANTHA", p.stdout)
        self.assertIn("TREND_1518 trigger INSIDE; all quantities OUTSIDE (1 of 43 outside)", p.stdout)

    def test_linear_outside(self):
        def edit(r):
            r["linear"]["at"]["532"]["delta_n"] = 0.2
        p, js = self.run_it(self.synth(0.5, edit))
        self.assertEqual(js["all_quantities"]["outside"], ["Delta n 532"])

    def test_stop_scissor(self):
        def edit(r):
            r["optic_parameters"]["scissor"] = 0.0550542
        p, _ = self.run_it(self.synth(0.5, edit))
        self.assertEqual(p.returncode, 2)
        self.assertIn("STOP trend_1518: nbs1518: optic parameter scissor", p.stdout)

    def test_stop_nan(self):
        def edit(r):
            r["chi2"]["at"]["1550"]["max_abs_d_pm_V"] = math.nan
        p, _ = self.run_it(self.synth(0.5, edit))
        self.assertEqual(p.returncode, 2)
        self.assertIn("not a finite number", p.stdout)

    def test_stop_route(self):
        def edit(r):
            r["shg_normalisation"]["route"] = "R"
        p, _ = self.run_it(self.synth(0.5, edit))
        self.assertEqual(p.returncode, 2)
        self.assertIn("SHG route", p.stdout)

    def test_stop_wrong_nband(self):
        p, _ = self.run_it(J2024)                    # a 2024 file given as the 1518 point
        self.assertEqual(p.returncode, 2)
        self.assertIn("nband_sum 2024 given as the 1518 point", p.stdout)

    def test_stop_components(self):
        def edit(r):
            r["chi2"]["computed"] = r["chi2"]["computed"][:-1]
        p, _ = self.run_it(self.synth(0.5, edit))
        self.assertEqual(p.returncode, 2)


if __name__ == "__main__":
    unittest.main()
