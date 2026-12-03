#!/usr/bin/env python3
"""Tests for scripts/optic_analysis.py (no DFT): synthetic optic outputs written in the exact ABINIT 10.0.3 formats
(m_optic_tools.F90 nlinopt / linopt write statements), and, when available, the ABINIT toptic_2 reference outputs.

1. Voigt mapping and units: 18 distinct components (also a j > k file name), d = chi/2 from column 3, interpolation
   at 1064/1550 nm; unit-header and column-ratio checks; header/input mismatches stop.
2. KDP_a rotation: a random mm2 tensor in the Fdd2 frame, the real KDP_a system_info.json, gs.abi and optic input:
   d36_t, d14_t (and d31_t, d15_t, d33_t) equal the structures/ordered/README.md relations; forbidden components
   vanish (point group mm2 from gs.abi); rotate3 equals an explicit loop for a random rotation.
3. Linear: a monoclinic-type eps tensor (xz off-diagonal) -> principal n and Delta n from the 3x3 diagonalisation.
   NaN gate (26 Nov 2026): a NaN linopt value or a '*****' ChiTotIm field stops the analysis naming the file; a clean
   root records nan_gate PASS; another root's NaN files do not stop this root.
4. Kleinman ratios and the --compare verdicts (bands: last doubling; broadening vs 0.002 Ha; ecut series detection).
5. Real data (skipped unless SULFA_TOPTIC_REFS and SULFA_TOPTIC_INPUTS name folders with the abinit f77dbb1
   tests/tutorespfn/Refs/toptic_2_* files and tests/tutorespfn/Input/toptic_{1,2}.abi): GaAs, point group -43m,
   only the xyz family non-zero, d14 at 1064 nm equal to an independent interpolation of the file.

run:  /root/.venvs/sulfa/bin/python -I scripts/tests/test_optic_analysis.py -v
"""
import io
import json
import math
import os
import shutil
import sys
import tempfile
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import optic_analysis as oa  # noqa: E402

DE_HA, HA2EV = 0.0003, 13.60569172 * 2          # optic domega of our inputs; m_optic_tools ha2ev
F = 4 * math.pi / 0.3                            # column3 / column2 (nlinopt)


def grid(n=1333):
    return np.array([(iw - 1) * DE_HA * HA2EV for iw in range(2, n + 1)])


def write_chi(d, root, comp, E, chi_pm, broadening=0.002, scissor=0.0, unit_line=None, factor=F):
    """ChiTotRe/ChiTotIm as nlinopt writes them; chi_pm: complex pm/V on E"""
    for part, lab, vals in (("Re", "Tot-Re", chi_pm.real), ("Im", "Tot-Im", chi_pm.imag)):
        name = f"{root}_{comp[0]:04d}_{comp[1]:04d}_{comp[2]:04d}-ChiTot{part}.out"
        with open(os.path.join(d, name), "w") as f:
            f.write(" #calculated the component:%3d%3d%3d\n" % comp)
            f.write(" #tolerance:%16.6E\n" % 0.002)
            f.write(" #broadening:%16.6EHa\n" % broadening)
            f.write(" #scissors shift:%16.6EHa\n" % scissor)
            f.write(" #energy window:%16.6EeV%16.6EHa\n" % (40.0, 40.0 / HA2EV))
            f.write(f" # Energy      {lab} Chi(-2w,w,w)  {lab} Chi(-2w,w,w)\n")
            f.write((unit_line or " # eV          *10^-7 esu        *10^-12 m/V SI units ") + "\n")
            f.write(" # \n")
            for e, v in zip(E, vals):
                f.write(f"{e:15.6f}{v / factor:15.6E}{v:15.6E}\n")


def write_linopt(d, root, comp, E, eps, broadening=0.002, scissor=0.0):
    """linopt file as m_optic_tools linopt writes it (nsppol 1); eps: complex on E"""
    name = f"{root}_{comp[0]:04d}_{comp[1]:04d}-linopt.out"
    with open(os.path.join(d, name), "w") as f:
        f.write(" #calculated the component:%3d%3d  of dielectric function\n" % comp)
        f.write(" #broadening:%16.6E%16.6E\n" % (0.0, broadening))
        f.write(" #scissors shift:%16.6E\n" % scissor)
        f.write(" #energy window:%16.6EeV%16.6EHa\n" % (40.0, 40.0 / HA2EV))
        f.write(" \n")
        blocks = [("Im(eps(w))", eps.imag), ("Re(eps(w))", eps.real), ("abs(eps(w))", np.abs(eps)),
                  ("Re(refractive index(w)) aka n", np.sqrt(0.5 * (np.abs(eps) + eps.real)))]
        for i, (lab, v) in enumerate(blocks):
            if i:
                f.write(" \n \n")
            f.write(f" # Energy(eV)         {lab}\n")
            for e, x in zip(E, v):
                f.write(f"{e:16.6E}{x:16.6E}\n")


def optic_input(path, broadening=0.002, nband_sum=96, scissor=0.0):
    with open(path, "w") as f:
        f.write("&FILES\n ddkfile_1 = 'a',\n ddkfile_2 = 'b',\n ddkfile_3 = 'c',\n wfkfile   = 'w'\n/\n"
                f"&PARAMETERS\n broadening = {broadening:g},\n domega     = 0.0003,\n maxomega   = 0.40,\n"
                f" scissor    = {scissor:.10f},\n tolerance  = 0.002,\n nband_sum  = {nband_sum}\n/\n"
                "&COMPUTATIONS\n num_lin_comp = 6,\n lin_comp = 11,22,33,23,13,12,\n num_nonlin_comp = 18,\n"
                " nonlin_comp = 111,122,133,123,113,112,211,222,233,223,213,212,311,322,333,323,313,312,\n"
                " num_linel_comp = 0,\n num_nonlin2_comp = 0,\n/\n")


def disp(E):
    return 1 + 0.05 * E ** 2                     # smooth dispersion; linear interpolation error ~1e-6 relative


def interp_file_col3(path, e0):
    """independent reading of column 3 (no optic_analysis code)"""
    with open(path) as f:
        rows = [l.split() for l in f if not l.lstrip().startswith("#") and l.strip()]
    E = [float(r[0]) for r in rows]
    v = [float(r[2]) for r in rows]
    for a in range(len(E) - 1):
        if E[a] <= e0 <= E[a + 1]:
            return v[a] + (v[a + 1] - v[a]) * (e0 - E[a]) / (E[a + 1] - E[a])
    raise ValueError("out of range")


class Base(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="optic-analysis-test-")
        self.E = grid()

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def quiet(self, *a, **k):
        return oa.analyse(*a, **k)


class TestVoigtAndUnits(Base):
    def test_voigt_mapping_units_interpolation(self):
        d = self.tmp
        vals = {}
        for (i, j, k) in oa.COMP3:
            dv = 10.0 * (i + 1) + oa.VOIGT[(j, k)]               # d_il = 10 i + l (pm/V), all distinct
            vals[(i, j, k)] = dv
            comp = (i + 1, k + 1, j + 1) if (i, j, k) == (0, 0, 2) else (i + 1, j + 1, k + 1)   # one j > k name
            write_chi(d, "opt", comp, self.E, 2 * dv * disp(self.E) + 0j)
        r = self.quiet(d, root="opt", frame="test frame: x, y, z of the test")
        for lam in (1064.0, 1550.0):
            at = r["chi2"]["at"][f"{lam:g}"]
            e0 = oa.HC_EV_NM / lam
            self.assertAlmostEqual(at["E_eV"], e0, places=12)
            for (i, j, k), dv in vals.items():
                got = at["d_pm_V"][f"d{i + 1}{oa.VOIGT[(j, k)]}"]
                self.assertAlmostEqual(got.real / (dv * disp(e0)), 1, delta=2e-6, msg=(i, j, k))
            self.assertEqual(at["max_abs_d_component"], "d36")
        self.assertEqual(r["frame"]["definition"], "test frame: x, y, z of the test")
        self.assertIn("1e-12 m/V", r["units"])

    def test_unit_checks_stop(self):
        d = self.tmp
        write_chi(d, "a", (1, 2, 3), self.E, 10 * disp(self.E) + 0j, unit_line=" # eV   arbitrary units")
        with self.assertRaises(SystemExit):
            self.quiet(d, root="a", frame="f")
        write_chi(d, "b", (1, 2, 3), self.E, 10 * disp(self.E) + 0j, factor=F * 1.01)   # wrong esu/SI ratio
        with self.assertRaises(SystemExit):
            self.quiet(d, root="b", frame="f")
        write_chi(d, "c", (1, 2, 3), self.E, 10 * disp(self.E) + 0j, broadening=0.004)
        optic_input(os.path.join(d, "c.in"), broadening=0.002)
        with self.assertRaises(SystemExit):                       # header broadening != input broadening
            self.quiet(os.path.join(d, "c.in"), frame="f")
        with self.assertRaises(SystemExit):                       # no frame, no system_info.json
            self.quiet(d, root="c")


def mm2_case(tmp, E, rng, name="KDP_a_Fdd2"):
    """copy the real KDP_a records (system_info, gs.abi, optic input) and write a random mm2 tensor"""
    src = os.path.join(REPO, "systems", name)
    dst = os.path.join(tmp, name)
    os.makedirs(os.path.join(dst, "03_abinit_optics"))
    shutil.copy(os.path.join(src, "system_info.json"), dst)
    for f in ("gs.abi", "optic_pbe.in"):
        shutil.copy(os.path.join(src, "03_abinit_optics", f), os.path.join(dst, "03_abinit_optics", f))
    dv = {"d15": rng.uniform(0.2, 0.6), "d24": rng.uniform(-0.6, -0.2), "d31": rng.uniform(0.1, 0.5),
          "d32": rng.uniform(-0.5, -0.1), "d33": rng.uniform(0.3, 0.9)}
    for (i, j, k) in oa.COMP3:
        v = dv.get(f"d{i + 1}{oa.VOIGT[(j, k)]}", 0.0)
        write_chi(os.path.join(dst, "03_abinit_optics"), "optic_pbe", (i + 1, j + 1, k + 1), E,
                  2 * v * disp(E) + 1j * 1e-4 * v * E)
    return dst, dv


class TestKDPRotation(Base):
    def test_kdp_a_readme_relations(self):
        rng = np.random.default_rng(7)
        dst, dv = mm2_case(self.tmp, self.E, rng)
        r = self.quiet(os.path.join(dst, "03_abinit_optics", "optic_pbe.in"))
        self.assertEqual(r["symmetry"]["pointgroup"], "mm2")
        at = r["chi2"]["at"]["1064"]
        e0 = oa.HC_EV_NM / 1064
        k = at["kdp"]
        self.assertTrue(k["R_matches_kdp_models_json"])
        s = disp(e0)
        want = dict(d36_t=(dv["d31"] - dv["d32"]) / 2, d14_t=(dv["d15"] - dv["d24"]) / 2)
        for key, w in want.items():
            self.assertAlmostEqual(k[key].real, w * s, delta=1e-5, msg=key)
            self.assertAlmostEqual(k["readme_relations"][key].real, k[key].real, delta=1e-12, msg=key)
        self.assertAlmostEqual(k["d25_t"].real, k["d14_t"].real, delta=1e-12)
        # the full rotated tensor: d31_t = d32_t, d15_t = d24_t, d33_t = d33 (README)
        T = np.zeros((3, 3, 3), complex)
        for (i, j, kk) in oa.COMP3:
            T[i, j, kk] = T[i, kk, j] = at["chi_pm_V"][oa.cname((i, j, kk))] / 2
        Tt = oa.rotate3(T, np.array(k["R"]))
        rr = k["readme_relations"]
        self.assertAlmostEqual(Tt[2, 0, 0].real, rr["d31_t"].real, delta=1e-12)
        self.assertAlmostEqual(Tt[2, 1, 1].real, rr["d31_t"].real, delta=1e-12)
        self.assertAlmostEqual(Tt[0, 0, 2].real, rr["d15_t"].real, delta=1e-12)
        self.assertAlmostEqual(Tt[1, 1, 2].real, rr["d15_t"].real, delta=1e-12)
        self.assertAlmostEqual(Tt[2, 2, 2].real, rr["d33_t"].real, delta=1e-12)
        sym = at["symmetry"]
        self.assertEqual(sym["forbidden_computed_max_rel"], 0.0)
        self.assertEqual(sym["missing"], [])
        self.assertEqual(sorted(sym["forbidden"]), sorted(
            oa.cname(c) for c in oa.COMP3 if f"d{c[0] + 1}{oa.VOIGT[(c[1], c[2])]}" not in dv))
        self.assertIn("x||a", r["frame"]["definition"].replace(" ", ""))
        self.assertIn("Fdd2", r["frame"]["model_frame"])
        out = io.StringIO()
        oa.report(r, out)
        self.assertIn("tetragonal frame", out.getvalue())

    def test_rotate3_matches_loops(self):
        rng = np.random.default_rng(3)
        T = rng.normal(size=(3, 3, 3))
        T = T + T.transpose(0, 2, 1)
        q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        ref = np.zeros((3, 3, 3))
        for i in range(3):
            for j in range(3):
                for k in range(3):
                    ref[i, j, k] = sum(q[i, l] * q[j, m] * q[k, n] * T[l, m, n]
                                       for l in range(3) for m in range(3) for n in range(3))
        self.assertTrue(np.allclose(oa.rotate3(T, q), ref, atol=1e-12))
        with open(os.path.join(REPO, "structures", "ordered", "kdp_models.json")) as f:
            R = np.array(json.load(f)["models"]["KDP_a_Fdd2"]["rotation_to_tetragonal_frame"]["R"])
        d = np.zeros((3, 3, 3))                                   # mm2: d15 d24 d31 d32 d33
        d15, d24, d31, d32, d33 = rng.normal(size=5)
        d[0, 0, 2] = d[0, 2, 0] = d15
        d[1, 1, 2] = d[1, 2, 1] = d24
        d[2, 0, 0], d[2, 1, 1], d[2, 2, 2] = d31, d32, d33
        t = oa.rotate3(d, R)
        self.assertAlmostEqual(t[2, 0, 1], (d31 - d32) / 2, places=12)
        self.assertAlmostEqual(t[0, 1, 2], (d15 - d24) / 2, places=12)


class TestLinear(Base):
    def test_principal_n_monoclinic(self):
        d = self.tmp
        base = {(0, 0): 2.40, (1, 1): 2.55, (2, 2): 2.90, (1, 2): 0.0, (0, 2): 0.12, (0, 1): 0.0}
        for c, v in base.items():
            write_linopt(d, "lin", (c[0] + 1, c[1] + 1), self.E, v * disp(self.E) + 1j * 1e-6)
        r = self.quiet(d, root="lin", frame="f")
        for lam in (1064.0, 532.0):
            e0 = oa.HC_EV_NM / lam
            M = np.zeros((3, 3))
            for (i, j), v in base.items():
                M[i, j] = M[j, i] = v * disp(e0)
            n = np.sqrt(np.linalg.eigvalsh(M))
            at = r["linear"]["at"][f"{lam:g}"]
            self.assertTrue(np.allclose(at["n_principal"], n, atol=2e-6), (at["n_principal"], n))
            self.assertAlmostEqual(at["delta_n"], n[-1] - n[0], delta=2e-6)
        self.assertIn("principal_eps", r["linear"]["at"]["lowest_omega"])


class TestNaNGate(Base):
    """26 Nov 2026 (Anantha, rule 3 of the 1e-10 Ha guard decision): NaN/Inf in any optic output of the root is a STOP
    naming the file (tools/optic_nan_check.py; validation/v4/SA_Cl/diag_sc1e-10/NAN_GATE.md), never a skip"""

    def lin_set(self, root, bad=None):
        for c in ((1, 1), (2, 2), (3, 3), (2, 3), (1, 3), (1, 2)):
            write_linopt(self.tmp, root, c, self.E, 2.4 * disp(self.E) + 1j * 1e-6)
        if bad:
            name, old, new = bad
            p = os.path.join(self.tmp, name)
            with open(p) as f:
                t = f.read()
            with open(p, "w") as f:
                f.write(t.replace(old, new, 1))
            return p

    def test_clean_records_gate(self):
        self.lin_set("lin")
        write_chi(self.tmp, "lin", (1, 2, 3), self.E, 10 * disp(self.E) + 0j)
        r = self.quiet(self.tmp, root="lin", frame="f")
        g = r["nan_gate"]
        self.assertEqual((g["status"], g["n_text"], g["n_checked"]), ("PASS", 8, 8))
        self.assertTrue(r["linear"] and r["chi2"])

    def test_nan_linopt_stops(self):
        p = self.lin_set("lin", bad=("lin_0002_0003-linopt.out", f"{self.E[3]:16.6E}{2.4 * disp(self.E[3]):16.6E}",
                                     f"{self.E[3]:16.6E}{'NaN':>16}"))
        with self.assertRaises(SystemExit) as cm:
            self.quiet(self.tmp, root="lin", frame="f")
        msg = str(cm.exception)
        self.assertIn("OPTIC_NAN_CHECK FAIL 1 of 6", msg)
        self.assertIn(p, msg)
        self.assertIn("nan=1", msg)

    def test_overflow_in_chitotim_stops(self):
        write_chi(self.tmp, "shg", (1, 2, 3), self.E, 10 * disp(self.E) + 1j)
        p = os.path.join(self.tmp, "shg_0001_0002_0003-ChiTotIm.out")
        with open(p) as f:
            t = f.read().splitlines()
        t[12] = f"{self.E[4]:15.6f} {'*' * 14} {'*' * 14}"
        t[13] = f"{self.E[5]:15.6f}{'*' * 15}{'*' * 15}"          # fields merged into one token: still caught
        with open(p, "w") as f:
            f.write("\n".join(t) + "\n")
        with self.assertRaises(SystemExit) as cm:
            self.quiet(self.tmp, root="shg", frame="f")
        self.assertIn("overflow=3", str(cm.exception))
        self.assertIn(p, str(cm.exception))

    def test_gate_ignores_other_roots(self):
        self.lin_set("good")
        self.lin_set("other", bad=("other_0001_0001-linopt.out", f"{2.4 * disp(self.E[0]):16.6E}", f"{'Infinity':>16}"))
        self.assertEqual(self.quiet(self.tmp, root="good", frame="f")["nan_gate"]["n_text"], 6)
        with self.assertRaises(SystemExit):
            self.quiet(self.tmp, root="other", frame="f")


def kdp_c_series(tmp, E, scales, nbs, kleinman=(1.0, 1.0), broadenings=None):
    """entries in one folder: roots optic_pbe_nbs<N> (or broadening variants) of a -42m tensor scaled per entry"""
    src = os.path.join(REPO, "systems", "KDP_c_midH")
    dst = os.path.join(tmp, "KDP_c_midH")
    os.makedirs(os.path.join(dst, "03_abinit_optics"), exist_ok=True)
    shutil.copy(os.path.join(src, "system_info.json"), dst)
    shutil.copy(os.path.join(src, "03_abinit_optics", "gs.abi"), os.path.join(dst, "03_abinit_optics"))
    paths = []
    for idx, (s, nb) in enumerate(zip(scales, nbs)):
        b = broadenings[idx] if broadenings else 0.002
        root = f"optic_pbe_nbs{nb}" if not broadenings else f"optic_pbe_b{b:g}".replace(".", "p")
        od = os.path.join(dst, "03_abinit_optics")
        optic_input(os.path.join(od, root + ".in"), broadening=b, nband_sum=nb)
        vals = {(0, 1, 2): 0.40 * kleinman[0], (1, 0, 2): 0.40 * kleinman[0], (2, 0, 1): 0.40 * kleinman[1]}
        for c in oa.COMP3:
            write_chi(od, root, (c[0] + 1, c[1] + 1, c[2] + 1), E, 2 * s * vals.get(c, 0.0) * disp(E) + 0j,
                      broadening=b)
        for c, v in {(0, 0): 2.2, (1, 1): 2.2, (2, 2): 2.1, (1, 2): 0.0, (0, 2): 0.0, (0, 1): 0.0}.items():
            write_linopt(od, root, (c[0] + 1, c[1] + 1), E, v * (1 + 0.001 * (s - 1)) * disp(E) + 0j, broadening=b)
        paths.append(os.path.join(od, root + ".in"))
    return paths


class TestKleinmanAndCompare(Base):
    def test_kleinman_spread(self):
        p = kdp_c_series(self.tmp, self.E, [1.0], [96], kleinman=(1.0, 1.10))
        r = self.quiet(p[0])
        self.assertEqual(r["symmetry"]["pointgroup"], "-42m")
        k = {x["set"]: x for x in r["chi2"]["kleinman_lowest_omega"]}
        self.assertEqual(k["xxz/zxx"]["status"], "zero (forbidden)")
        x = k["xyz/yxz/zxy"]
        self.assertEqual(x["voigt"], "d14/d25/d36")
        self.assertAlmostEqual(x["spread"], 0.10 / 1.10, delta=1e-5)
        self.assertAlmostEqual(x["ratios_to_first"][2], 1.10, delta=1e-5)

    def test_compare_bands_last_doubling(self):
        paths = kdp_c_series(self.tmp, self.E, [0.90, 1.00, 1.03, 1.04], [96, 160, 240, 440], kleinman=(1.0, 1.02))
        out = io.StringIO()
        sys_stdout, sys.stdout = sys.stdout, out
        try:
            res = oa.main(["--compare", *reversed(paths)])
        finally:
            sys.stdout = sys_stdout
        c = res["compare"]
        self.assertEqual(c["series"], "bands")
        self.assertEqual([r["value"] for r in c["rows"]], [96, 160, 240, 440])
        v = {x["criterion"].split(" (")[0]: x for x in c["verdicts"]}
        dbl = next(x for x in c["verdicts"] if "last doubling" in x["criterion"])
        self.assertIn("160 -> 440", dbl["criterion"])                 # largest nband_sum <= 440/2
        self.assertAlmostEqual(dbl["value"], 0.04, delta=1e-5)
        self.assertEqual(dbl["verdict"], "PASS")
        kl = next(x for x in c["verdicts"] if x["criterion"].startswith("Kleinman spread xyz"))
        self.assertAlmostEqual(kl["value"], 0.02 / 1.02, delta=1e-5)
        self.assertEqual(kl["verdict"], "PASS")
        self.assertIn("PLAN 6.3 verdicts", out.getvalue())
        self.assertTrue(v)

    def test_compare_broadening_and_failures(self):
        paths = kdp_c_series(self.tmp, self.E, [1.00, 1.02, 0.995], [96, 96, 96], broadenings=[0.002, 0.001, 0.004])
        res = oa.compare([oa.analyse(p) for p in paths], "auto")
        self.assertEqual(res["series"], "broadening")
        d = [x for x in res["verdicts"] if x["criterion"].startswith("max|d|")]
        got = {x["criterion"]: x["verdict"] for x in d}
        self.assertEqual(got["max|d| at 1064 nm, 0.001 vs 0.002 Ha (rel)"], "FAIL")      # 2 %
        self.assertEqual(got["max|d| at 1064 nm, 0.004 vs 0.002 Ha (rel)"], "PASS")      # 0.5 %

    def test_compare_ecut_detection(self):
        roots = []
        for ec, s in ((42.0, 1.0), (48.0, 1.02)):
            sub = os.path.join(self.tmp, f"e{ec:g}")
            p = kdp_c_series(sub, self.E, [s], [96])[0]
            info_p = os.path.join(sub, "KDP_c_midH", "system_info.json")
            with open(info_p) as f:
                info = json.load(f)
            info["abinit"]["ecut_Ha"] = ec
            with open(info_p, "w") as f:
                json.dump(info, f)
            roots.append(p)
        res = oa.compare([oa.analyse(p) for p in roots], "auto")
        self.assertEqual(res["series"], "ecut")
        v = {x["criterion"]: x for x in res["verdicts"]}
        self.assertEqual(v["max|d| at 1064 nm, last ecut step (rel)"]["verdict"], "PASS")       # 2 % < 3 %
        self.assertIn("not evaluated", v["PBE gap < 0.01 eV"]["verdict"])


@unittest.skipUnless(os.environ.get("SULFA_TOPTIC_REFS") and os.environ.get("SULFA_TOPTIC_INPUTS"),
                     "set SULFA_TOPTIC_REFS / SULFA_TOPTIC_INPUTS to the abinit f77dbb1 toptic files")
class TestToptic2GaAs(unittest.TestCase):
    def test_gaas(self):
        refs, inp = os.environ["SULFA_TOPTIC_REFS"], os.environ["SULFA_TOPTIC_INPUTS"]
        r = oa.analyse(refs, root="toptic_2", optic_input=os.path.join(inp, "toptic_2.abi"),
                       structure_abi=os.path.join(inp, "toptic_1.abi"),
                       frame="ABINIT Cartesian frame of toptic_1.abi: x, y, z along the cubic axes")
        self.assertEqual(r["symmetry"]["pointgroup"], "-43m")
        self.assertEqual(r["chi2"]["computed"], ["xyz"])
        at = r["chi2"]["at"]["1064"]
        want = interp_file_col3(os.path.join(refs, "toptic_2_0001_0002_0003-ChiTotRe.out"), oa.HC_EV_NM / 1064) / 2
        self.assertAlmostEqual(at["d_pm_V"]["d14"].real, want, delta=1e-9)
        nonzero = {k for k, v in at["d_pm_V"].items() if abs(v) > 1e-9}
        self.assertEqual(nonzero, {"d14", "d25", "d36"})              # only the xyz family (-43m)
        self.assertEqual(at["symmetry"]["forbidden_computed_max_rel"], 0.0)
        print(f"\n  toptic_2 GaAs: d14(1064 nm) = {at['d_pm_V']['d14'].real:.4f} pm/V "
              f"(Im {at['d_pm_V']['d14'].imag:.4f}); d14(1550 nm) = "
              f"{r['chi2']['at']['1550']['d_pm_V']['d14'].real:.4f} pm/V", file=sys.stderr)


if __name__ == "__main__":
    unittest.main()
