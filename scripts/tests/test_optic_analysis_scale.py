#!/usr/bin/env python3
"""Tests of the SHG normalisation route in scripts/optic_analysis.py (PLAN_2026-11-16_decisions.md §3).

1. Synthetic (ABINIT ChiTot formats from test_optic_analysis.py; logs with the real 10.0.3 / 10.8.3 lines):
   do_antiresonant absent or .TRUE. -> route R, chi_scale 1; .FALSE. + 10.8.3 log naming nlinopt -> (R+AR)/2, 0.5
   (also via --optic-log, and at the 10.4 boundary); STOP for .FALSE. with 10.0.3 or < 10.4, with no log, with no
   nlinopt line, for input/log disagreement, for mixed versions and for --compare across routes; Fortran logical
   spellings; --raw-chi.
2. Real data, validation/optic1083/KDP_c_nb160 (ABINIT 10.8.3 on msi, KDP_c_midH, 160 bands, HSE scissor; d14/d36):
   v1083_T (.TRUE., resonant part R) and v1083_Fn (.FALSE., nlinopt R + AR). The static Re d_il (lowest omega) of Fn
   after chi_scale 0.5 must equal T's within 0.4 % of max|Re d| (static (R+AR)/R = 1.996: the AR part equals R there to
   0.2 %), and a factor-2 slip either way (chi_scale 1 or 0.25) must fail that check.
3. OPTIC.nc (only where h5py/netCDF4 and SULFA_OPTIC1083_KDPC name the msi run folder with the *_OPTIC.nc files):
   ChiTot files = shg_chi2tot (T) / shg_chi2full (Fn) within 1e-5 of max; an input that contradicts OPTIC.nc stops.

run (repo root): python -I scripts/tests/test_optic_analysis_scale.py -v
"""
import contextlib
import io
import os
import shutil
import sys
import tempfile
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import test_optic_analysis as base  # noqa: E402  (also puts scripts/ on sys.path)
import optic_analysis as oa  # noqa: E402

KDPC = os.path.join(REPO, "validation", "optic1083", "KDP_c_nb160")
SI = os.path.join(REPO, "systems", "KDP_c_midH", "system_info.json")
GS = os.path.join(REPO, "systems", "KDP_c_midH", "03_abinit_optics", "gs.abi")
TOL_STATIC = 0.004                       # PLAN §3 (d): 0.4 % of max|d|

INPUT = """&FILES
 ddkfile_1 = 'ddk_xo_EVK.nc',
 ddkfile_2 = 'ddk_yo_EVK.nc',
 ddkfile_3 = 'ddk_zo_EVK.nc',
 wfkfile   = 'nscf_fullbzo_GSR.nc'
/
&PARAMETERS
 broadening = 0.002,
 domega     = 0.0003,
 maxomega   = 0.40,
 scissor    = 0.0,
 tolerance  = 0.002,
 nband_sum  = 160
{ar}/
&COMPUTATIONS
 num_lin_comp = 0,
 num_nonlin_comp = 1,
 nonlin_comp = 123,
 num_linel_comp = 0,
 num_nonlin2_comp = 0,
/
"""
V1003 = ".Version 10.0.3 of OPTIC, released Apr 2024.\n"
V1083 = ".Version 10.8.3 of OPTIC. v10.8.2 released Aug 2026.\n"
ON = " Will use the antiresonant approximation (meaning that the antiresonant terms are neglected)\n"
OFF_1083 = " Will not use the antiresonant approximation (only available for nlinopt, nonlin2 and linel components!) \n"
OFF_1003 = " Will not use the antiresonant approximation (only available for nonlin2 and linel components!) \n"


def quiet(fn, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def static_d(res):
    return {k: complex(v) for k, v in res["chi2"]["static"]["d_pm_V"].items()}


def static_dev(da, db):
    """max |Re da - Re db| over the components / max |Re db|. Re only, as in the plan's validations: below the gap the
    10.8.3 nlinopt Im keeps only the resonant broadening tail (AR terms carry no broadening; validation/optic1083/
    RESULT.md), so Im(R+AR)/2 = Im R/2 there (0.65 % of Re chi for KDP_c, ~2e-5 relative in |d|)"""
    keys = sorted(set(da) & set(db))
    return max(abs(da[k].real - db[k].real) for k in keys) / max(abs(db[k].real) for k in keys)


class Synthetic(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp)
        self.E = base.grid(400)

    def run_case(self, ar=None, logs=(), name="opt", chi=2.0 + 0.02j, optic_logs=None, raw=False):
        d = os.path.join(self.tmp, name)
        os.makedirs(d)
        base.write_chi(d, name, (1, 2, 3), self.E, np.full(self.E.shape, chi))
        with open(os.path.join(d, name + ".in"), "w") as f:
            f.write(INPUT.format(ar="" if ar is None else f" do_antiresonant = {ar},\n"))
        for suffix, text in logs:
            with open(os.path.join(d, name + suffix), "w") as f:
                f.write("\n" + text + "\n Calculation completed.\n")
        return oa.analyse(os.path.join(d, name + ".in"), frame="synthetic frame", optic_logs=optic_logs, raw_chi=raw)

    def test_default_routes_unchanged(self):
        for i, (ar, logs) in enumerate([(None, ()), (".TRUE.", ()), (".TRUE.", ((".log", V1003 + ON),)),
                                        (".true.", ((".log", V1083 + ON),)), ("T", ())]):
            r = self.run_case(ar, logs, name=f"t{i}")
            self.assertEqual(r["shg_normalisation"]["route"], oa.ROUTE_R)
            self.assertEqual(r["shg_normalisation"]["chi_scale"], 1.0)
            self.assertAlmostEqual(static_d(r)["d14"].real, 1.0, places=5)

    def test_false_1083_halves(self):
        r = self.run_case(".FALSE.", ((".log", V1083 + OFF_1083), (".seg0.log", V1083 + OFF_1083)))
        sn = r["shg_normalisation"]
        self.assertEqual((sn["route"], sn["chi_scale"], sn["optic_version"]), (oa.ROUTE_RAR2, 0.5, "10.8.3"))
        self.assertEqual((r["chi2"]["route"], r["chi2"]["chi_scale"]), (oa.ROUTE_RAR2, 0.5))
        self.assertAlmostEqual(static_d(r)["d14"].real, 0.5, places=5)
        self.assertAlmostEqual(static_d(r)["d14"].imag, 0.005, places=6)          # Im scaled too
        at = r["chi2"]["at"]["1064"]
        self.assertAlmostEqual(at["d_pm_V"]["d14"].real, 0.5, places=5)
        self.assertAlmostEqual(at["max_abs_d_pm_V"], abs(1.0 + 0.01j) / 2, places=5)

    def test_false_version_boundary(self):
        r = self.run_case(".FALSE.", ((".log", V1083.replace("10.8.3", "10.4.7") + OFF_1083),), name="b1")
        self.assertEqual(r["shg_normalisation"]["chi_scale"], 0.5)
        with self.assertRaises(SystemExit):
            self.run_case(".FALSE.", ((".log", V1083.replace("10.8.3", "10.3.9") + OFF_1083),), name="b2")

    def test_false_stops(self):
        cases = {
            "old_version": ((".log", V1003 + OFF_1003),),
            "no_log": (),
            "no_nlinopt_line": ((".log", V1083 + OFF_1003),),
            "no_ar_line": ((".log", V1083),),
            "log_disagrees": ((".log", V1083 + ON),),
            "mixed_versions": ((".log", V1083 + OFF_1083), (".seg0.log", V1003 + OFF_1003)),
        }
        for name, logs in cases.items():
            with self.subTest(name), self.assertRaises(SystemExit):
                self.run_case(".FALSE.", logs, name=name)

    def test_true_with_off_log_stops(self):
        with self.assertRaises(SystemExit):
            self.run_case(".TRUE.", ((".log", V1083 + OFF_1083),))
        with self.assertRaises(SystemExit):
            self.run_case(None, ((".log", V1083 + OFF_1083),), name="absent")

    def test_optic_log_option(self):
        lg = os.path.join(self.tmp, "elsewhere.log")
        with open(lg, "w") as f:
            f.write(V1083 + OFF_1083)
        r = self.run_case(".FALSE.", (), optic_logs=[lg])
        self.assertEqual(r["shg_normalisation"]["chi_scale"], 0.5)
        with self.assertRaises(SystemExit):
            self.run_case(".FALSE.", (), name="missing", optic_logs=[lg + ".nope"])

    def test_logical_spellings(self):
        for s, v in ((".false.", False), ("F", False), (".f.", False), ("false", False), (".FALSE.", False),
                     (".T.", True), ("t", True), (".TRUE.", True)):
            self.assertIs(oa.fortran_logical(s, "x"), v, s)
        with self.assertRaises(SystemExit):
            oa.fortran_logical("1", "x")

    def test_raw_chi(self):
        r = self.run_case(".FALSE.", (), raw=True)
        self.assertEqual((r["shg_normalisation"]["route"], r["shg_normalisation"]["chi_scale"]), (oa.ROUTE_RAW, 1.0))
        self.assertAlmostEqual(static_d(r)["d14"].real, 1.0, places=5)

    def test_compare_across_routes_stops(self):
        a = self.run_case(None, (), name="r1")
        b = self.run_case(".FALSE.", ((".log", V1083 + OFF_1083),), name="r2")
        with self.assertRaises(SystemExit):
            oa.compare([a, b], "bands")


@unittest.skipUnless(os.path.isfile(os.path.join(KDPC, "v1083_Fn.log")), "validation/optic1083/KDP_c_nb160 not present")
class RealKDPc(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        kw = dict(system_info=SI, structure_abi=GS)
        cls.T = quiet(oa.analyse, os.path.join(KDPC, "v1083_T.in"), **kw)
        cls.F = quiet(oa.analyse, os.path.join(KDPC, "v1083_Fn.in"), **kw)
        cls.Fraw = quiet(oa.analyse, os.path.join(KDPC, "v1083_Fn.in"), raw_chi=True, **kw)

    def test_routes(self):
        self.assertEqual((self.T["shg_normalisation"]["route"], self.T["shg_normalisation"]["chi_scale"]),
                         (oa.ROUTE_R, 1.0))
        sn = self.F["shg_normalisation"]
        self.assertEqual((sn["route"], sn["chi_scale"], sn["optic_version"]), (oa.ROUTE_RAR2, 0.5, "10.8.3"))

    def test_static_d_equal_within_0p4pct(self):
        dT, dF = static_d(self.T), static_d(self.F)
        dev = static_dev(dF, dT)
        print(f"\n  KDP_c 160 bands static d (pm/V): T d14 {dT['d14'].real:.5f} d36 {dT['d36'].real:.5f}; "
              f"Fn/2 d14 {dF['d14'].real:.5f} d36 {dF['d36'].real:.5f}; max dev {100 * dev:.3f} % of max|d|",
              file=sys.stderr)
        self.assertLess(dev, TOL_STATIC)
        self.assertGreater(len(set(dT) & set(dF)), 1)

    def test_factor_two_slips_fail(self):
        dT, dF = static_d(self.T), static_d(self.F)
        for slip in (2.0, 0.5):                      # chi_scale 1 (forgotten) or 0.25 (applied twice)
            dev = static_dev({k: slip * v for k, v in dF.items()}, dT)
            self.assertGreater(dev, TOL_STATIC, f"a x{slip} slip passed the check ({dev:.4f})")
        self.assertGreater(static_dev(static_d(self.Fraw), dT), TOL_STATIC)   # the unscaled files fail

    def test_kdp_frame_static(self):
        kT, kF = self.T["chi2"]["static"]["kdp"], self.F["chi2"]["static"]["kdp"]
        self.assertLess(abs(complex(kF["d36_t"]).real - complex(kT["d36_t"]).real) / abs(complex(kT["d36_t"]).real),
                        TOL_STATIC)


NCDIR = os.environ.get("SULFA_OPTIC1083_KDPC")


def _nc_reader():
    for m in ("h5py", "netCDF4"):
        try:
            __import__(m)
            return True
        except ImportError:
            pass
    return False


@unittest.skipUnless(NCDIR and os.path.isfile(os.path.join(NCDIR or "", "v1083_Fn_OPTIC.nc")) and _nc_reader(),
                     "SULFA_OPTIC1083_KDPC (msi run folder with *_OPTIC.nc) and h5py/netCDF4 needed")
class OpticNC(unittest.TestCase):
    def test_files_match_nc(self):
        for stem, var in (("v1083_T", "shg_chi2tot"), ("v1083_Fn", "shg_chi2full")):
            r = quiet(oa.analyse, os.path.join(NCDIR, stem + ".in"), system_info=SI, structure_abi=GS)
            oc = r["shg_normalisation"]["optic_nc_check"]
            self.assertEqual(oc["variable"], var)
            self.assertTrue(all(isinstance(v, float) and v < 1e-5 for v in oc["max_rel_dev"].values()), oc)

    def test_input_contradicting_nc_stops(self):
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp)
        for f in os.listdir(NCDIR):
            if f.startswith("v1083_Fn_") and (f.endswith("ChiTotRe.out") or f.endswith("ChiTotIm.out") or
                                              f.endswith("_OPTIC.nc")):
                os.symlink(os.path.join(NCDIR, f), os.path.join(tmp, f))
        with open(os.path.join(NCDIR, "v1083_Fn.in")) as f:
            txt = f.read().replace(".FALSE.", ".TRUE.")
        with open(os.path.join(tmp, "v1083_Fn.in"), "w") as f:
            f.write(txt)
        with self.assertRaises(SystemExit):
            quiet(oa.analyse, os.path.join(tmp, "v1083_Fn.in"), system_info=SI, structure_abi=GS)


if __name__ == "__main__":
    unittest.main()
