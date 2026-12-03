#!/usr/bin/env python3
"""Unit and regression tests for the numpy parts of the PySCF production package (no PySCF; Pi).

  /root/.venvs/sulfa/bin/python -B -I analysis/pyscf_prod_20261126/tests/test_numpy_parts.py [-v]

Needs: the repo files of record, the gate archive /root/sulfa-nlo-archive/msi/runs/pyscf_cpks_validation_20261120,
numpy, scipy, ase, spglib. A staged tree is assembled into a temporary folder by make_jobs.py assemble.
"""
import json, math, os, shutil, subprocess, sys, tempfile, unittest
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(PKG, "..", ".."))
sys.path.insert(0, os.path.join(PKG, "scripts"))
import cut_cluster_gen as ccg  # noqa: E402
import esp_fit  # noqa: E402
import og_analysis as og  # noqa: E402
import t_tests  # noqa: E402
import run_prod  # noqa: E402

GATE = "/root/sulfa-nlo-archive/msi/runs/pyscf_cpks_validation_20261120"
STAGE = None


def setUpModule():
    global STAGE
    STAGE = tempfile.mkdtemp(prefix="pyscf_prod_stage_")
    subprocess.run([sys.executable, "-I", os.path.join(PKG, "make_jobs.py"), "assemble", "--stage", STAGE], check=True,
                   stdout=subprocess.DEVNULL)


def tearDownModule():
    shutil.rmtree(STAGE)


def crystal(s, projwfc=False):
    d = os.path.join(STAGE, "inputs", s)
    return ccg.Crystal(s, os.path.join(d, "relax_fixedcell.out"), os.path.join(d, "scf.in"),
                       os.path.join(d, "projwfc.out") if projwfc else None)


class TestCutter(unittest.TestCase):
    def test_ewald_selftest(self):
        self.assertAlmostEqual(ccg.ewald_selftest(), 1.747565, places=6)

    def test_kernel_equals_gate_formula_at_nuclei(self):
        cr = crystal("SA_NO3", True)
        q = cr.charges("loewdin")
        idx, P, _ = cr.qm_atoms(cr.qm_set("cation"))
        cb, pb = cr.cell / ccg.BOHR, cr.pos / ccg.BOHR
        phi = ccg.ewald_potential(cb, pb, q, idx, **ccg.EWALD)
        own = np.array([sum(q[j] / np.linalg.norm(pb[i] - pb[j]) for j in idx if j != i) for i in idx])
        K = ccg.ewald_kernel(cb, pb, P / ccg.BOHR, **ccg.EWALD) - ccg.qm_subtraction(P / ccg.BOHR, P / ccg.BOHR, idx, cr.n)
        self.assertLess(np.abs(K @ q - (phi - own)).max(), 1e-12)

    def test_v1_gate_cluster(self):
        cr = crystal("SA_NO3", True)
        out = ccg.ClusterBuilder(cr, "cation", 15, [10, 15, 20, 25]).to_json(cr.charges("loewdin"), "loewdin", "nuclei")
        g = json.load(open(os.path.join(GATE, "cluster", "cluster_rc15.json")))
        self.assertEqual(out["mm"]["n_ions"], 113)
        self.assertEqual(len(out["mm"]["charges"]), 1348)
        self.assertLess(np.abs(np.array(out["mm"]["positions_A"]) - np.array(g["mm"]["positions_A"])).max(), 1e-8)
        self.assertLess(np.abs(np.array(out["mm"]["charges"]) - np.array(g["mm"]["charges"])).max(), 1e-8)
        for r in ("10", "15", "20", "25"):
            a = out["embedding_diagnostic"]["radii"][r]["nuclei"]["uniform_field_diff_cluster_minus_ewald_au"]
            b = g["embedding_diagnostic"]["radii"][r]["uniform_field_diff_cluster_minus_ewald_au"]
            self.assertLess(np.abs(np.array(a) - np.array(b)).max(), 1e-6)

    def test_all_salts_neutral_clusters(self):
        expect_contact = {"SA_Cl": (1.9235, 2.0398), "SA_SO4": (1.7567, 1.7567), "SA_NO3": (1.6717, 1.6717),
                          "SA_H2PO4": (1.6653, 1.476), "SA_ClO4": (1.8631, 1.8631)}
        for s in ccg.SALTS:
            cr = crystal(s, True)
            q = cr.charges("loewdin")
            self.assertLess(abs(q.sum()), 1e-10, s)
            for k, which in enumerate(("cation", "anion")):
                cb = ccg.ClusterBuilder(cr, which, 15.0, [15.0])
                sel, P, Q, rem = cb.mm(q)
                self.assertLess(abs(Q.sum() + cb.qm_charge), 1e-10, (s, which))
                dmin = float(min(np.linalg.norm(P - r, axis=1).min() for r in cb.qm_pos))
                self.assertAlmostEqual(dmin, expect_contact[s][k], places=3, msg=(s, which))
                self.assertGreaterEqual(dmin, 1.3)
            if s == "SA_SO4":
                self.assertEqual(cb.qm_charge, -2)
                self.assertEqual(len(cr.maps()["site_group"]["anion"]), 2)

    def test_anion_pair(self):
        cr = crystal("SA_H2PO4")
        cb = ccg.ClusterBuilder(cr, "anionpair", 15.0, [15.0])
        self.assertEqual(len(cb.qm_idx), 14)
        self.assertEqual(cb.qm_charge, -2)
        self.assertAlmostEqual(cr.pair_contact_A, 1.476, places=3)
        q = cr.espsc_cell_charges(np.full(20, 0.05), np.full(7, -1 / 7))
        sel, P, Q, rem = cb.mm(q)
        self.assertLess(abs(Q.sum() - 2), 1e-10)
        for gi, n in cb.qmset:                   # neither QM ion image is in the MM set
            self.assertFalse(any(x[2] == gi and tuple(x[3]) == tuple(n) for x in sel))

    def test_espsc_mapping_and_site_symmetry(self):
        rng = np.random.default_rng(1)
        for s in ("SA_SO4", "SA_Cl", "SA_NO3"):
            cr = crystal(s)
            nc, na = 20, len(cr.groups[cr.ref["anion"]])
            qc = rng.normal(size=nc)
            qc += (1 - qc.sum()) / nc
            qa = rng.normal(size=na)
            qa += (cr.anion_formal - qa.sum()) / na
            q = cr.espsc_cell_charges(qc, qa)
            self.assertLess(abs(q.sum()), 1e-10)
            qa_s, order = cr.site_symmetrise_charges("anion", qa)
            self.assertAlmostEqual(qa_s.sum(), cr.anion_formal, places=12)
            m = cr.maps()
            for k, rec in m["ions"].items():          # every image carries the (site-symmetrised) reference charges
                ref = qc if cr.kinds[k] == "cation" else qa_s
                self.assertLess(np.abs(q[rec["perm"]] - ref).max(), 1e-14)
            if s == "SA_SO4":
                self.assertEqual(order, 2)
                again, _ = cr.site_symmetrise_charges("anion", qa_s)
                self.assertLess(np.abs(again - qa_s).max(), 1e-15)

    def test_field_fit(self):
        rng = np.random.default_rng(2)
        pts = ccg.fit_points(rng.normal(size=(5, 3)) * 2, "spheres") / ccg.BOHR
        E = np.array([1e-3, -2e-3, 5e-4])
        Efit, rms, rank = ccg.field_fit(pts, 0.3 - pts @ E)
        self.assertLess(np.abs(Efit - E).max(), 1e-14)
        one = ccg.fit_points(np.zeros((1, 3)), "nuclei") / ccg.BOHR
        self.assertIsNone(ccg.field_fit(one, np.zeros(1))[0])
        planar = np.array([[0, 0, 0], [1.2, 0, 0], [-0.6, 1.04, 0], [-0.6, -1.04, 0.0]]) / ccg.BOHR
        self.assertIsNone(ccg.field_fit(planar, np.zeros(4))[0])


class TestESP(unittest.TestCase):
    def test_exact_recovery_and_constraint(self):
        cr = crystal("SA_NO3")
        idx, P, S = cr.qm_atoms(cr.qm_set("cation"))
        rng = np.random.default_rng(3)
        q0 = rng.normal(scale=0.3, size=len(S))
        q0 += (1 - q0.sum()) / len(S)
        pts = esp_fit.mk_points(S, P) / esp_fit.BOHR
        cb = P / esp_fit.BOHR
        V = esp_fit.design_matrix(cb, pts) @ q0
        q, d = esp_fit.fit_charges(cb, pts, V, 1.0)
        qn = esp_fit.fit_charges_nullspace(cb, pts, V, 1.0)
        self.assertLess(abs(q.sum() - 1), 1e-12)
        self.assertLess(np.abs(q - q0).max(), 1e-6)
        self.assertLess(np.abs(q - qn).max(), 1e-6)
        self.assertLess(d["rrms"], 1e-8)

    def test_mk_points(self):
        cr = crystal("SA_ClO4")
        idx, P, S = cr.qm_atoms(cr.qm_set("anion"))
        pts = esp_fit.mk_points(S, P)
        dmin = (np.linalg.norm(pts[:, None] - P[None], axis=2) / np.array([esp_fit.BONDI[x] for x in S])).min(1)
        self.assertGreaterEqual(dmin.min(), 1.4 - 1e-9)
        self.assertLessEqual(dmin.max(), 2.0 + 1e-9)
        self.assertGreater(len(pts), 200)


class TestOG(unittest.TestCase):
    def test_powder_and_LL(self):
        rng = np.random.default_rng(4)
        T = og.kleinman(rng.normal(size=(3, 3, 3)))
        self.assertLess(abs(og.powder_par2(T) - og.powder_par2_numeric(T)) / og.powder_par2(T), 1e-6)
        A = rng.normal(size=(3, 3))
        A = A @ A.T * 20 + 300 * np.eye(3)
        V = 3000.0
        E = og.eps_LL(A, V)
        self.assertLess(np.abs(og.A_from_eps(E, V) - A).max() / np.abs(A).max(), 1e-12)
        f = og.lorentz_tensor(E)
        eog = np.eye(3) + 4 * np.pi * (A @ f) / V
        self.assertLess(np.abs(0.5 * (eog + eog.T) - E).max(), 1e-12)

    def test_d_units_au_route(self):
        """d via a.u. (P_au = (1/V) f^3 beta/2 E^2 -> SI) equals the SI formula of d_static_pm_V."""
        e, Eh, a0, eps0 = 1.602176634e-19, 4.3597447222071e-18, 0.529177210903e-10, 8.8541878128e-12
        rng = np.random.default_rng(5)
        B = og.kleinman(rng.normal(size=(3, 3, 3))) * 300
        f = np.diag([1.5, 1.6, 1.55])
        V_A3 = 480.0
        d_si = og.d_static_pm_V(B, f, V_A3)
        V_b = V_A3 / (a0 * 1e10) ** 3
        d_au_route = np.einsum("Ia,Jb,Kc,abc->IJK", f, f, f, B) / (4 * V_b) * e ** 3 / (eps0 * Eh ** 2) * 1e12
        self.assertLess(np.abs(d_si - d_au_route).max() / np.abs(d_si).max(), 1e-6)

    def test_selftest_V4(self):
        rc = subprocess.run([sys.executable, "-I", os.path.join(STAGE, "scripts", "og_analysis.py"), "selftest", "--base",
                             STAGE, "--json", os.path.join(STAGE, "v", "V4.json")], capture_output=True, text=True)
        self.assertEqual(rc.returncode, 0, rc.stdout[-2000:] + rc.stderr[-2000:])

    def test_run_end_to_end_synthetic(self):
        """og_analysis run on synthetic results.json (random tensors) with real clusters/geometry: T10 passes, the
        centrosymmetric salts give B = 0, LF-1/LF-2/A3 blocks exist."""
        rng = np.random.default_rng(6)
        base = STAGE
        for s in og.SALTS:
            cr = crystal(s)
            for kind, rids in (("cation", ("P1", "P5", "P4", "P3")), ("anion", ("A1", "A3L") + (("A4",) if s != "SA_SO4"
                                                                                               else ()))):
                cb = ccg.ClusterBuilder(cr, kind, 15.0, [15.0], check=False)
                q = cr.espsc_cell_charges(np.full(20, 0.05), np.full(len(cr.groups[cr.ref["anion"]]),
                                          cr.anion_formal / len(cr.groups[cr.ref["anion"]])))
                cl = cb.to_json(q, "espsc", "spheres")
                os.makedirs(os.path.join(base, "clusters", s), exist_ok=True)
                cp = os.path.join(base, "clusters", s, f"{kind}_synthetic.json")
                json.dump(cl, open(cp, "w"))
                for rid in rids:
                    al = rng.normal(size=(3, 3))
                    al = al @ al.T + (100 if kind == "cation" else 30) * np.eye(3)
                    be = og.kleinman(rng.normal(size=(3, 3, 3)) * 100)
                    if s == "SA_Cl" and kind == "anion" and rid == "A4":
                        be = np.zeros((3, 3, 3))
                    od = os.path.join(base, "runs", s, rid)
                    os.makedirs(od, exist_ok=True)
                    json.dump({"meta": {"label": rid, "cluster": {"path": cp}, "args": {"embed": "pc", "basis": "x",
                                                                                         "xc": "camb3lyp"}},
                               "uniform_field_au": [0, 0, 0],
                               "cpks": {"alpha_pkg": {"tensor_au": al.tolist()}, "beta_A": {"tensor_au": be.tolist()}}},
                              open(os.path.join(od, "results.json"), "w"))
        rc = subprocess.run([sys.executable, "-I", os.path.join(base, "scripts", "og_analysis.py"), "run", "--base", base,
                             "--out", os.path.join(base, "og")], capture_output=True, text=True)
        self.assertEqual(rc.returncode, 0, rc.stdout[-3000:] + rc.stderr[-3000:])
        summ = json.load(open(os.path.join(base, "og", "og_summary.json")))
        self.assertTrue(summ["T10_all_pass"])
        for s in ("SA_Cl", "SA_SO4"):
            r = json.load(open(os.path.join(base, "og", f"{s}.json")))
            self.assertLess(np.abs(np.array(r["LF2"]["d_pm_V"]["total"])).max(), 1e-12)
        r = json.load(open(os.path.join(base, "og", "SA_NO3.json")))
        self.assertIn("A3_closure", r["LF1"]["hse"])
        self.assertLess(r["LF1"]["hse"]["A3_closure"]["roundtrip_max_abs"], 1e-10)
        self.assertGreater(np.abs(np.array(r["LF1"]["hse"]["d_pm_V"]["total"])).max(), 0)
        self.assertEqual(r["sums"]["n_cations"], 2)
        shutil.rmtree(os.path.join(base, "runs"))
        shutil.rmtree(os.path.join(base, "og"))


def fake_results(path, alpha, beta, homo=-5.0, resid=1e-9, own=1e-13, conv=True, field=(0, 0, 0), cluster=None):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    be = np.array(beta, float)
    nb = float(np.linalg.norm(be))
    json.dump({"meta": {"end": "x", "label": "t", "args": {"conv_tol": 1e-12, "conv_tol_grad": 1e-8, "embed": "pc"},
                        "cluster": {"path": cluster or ""}},
               "uniform_field_au": list(field),
               "scf0": {"converged": conv, "cycles": 20, "homo_eV": homo},
               "cpks": {"cpks_residual_max_abs": resid, "alpha_own_solve_max_abs_diff_vs_pkg": own,
                        "alpha_pkg": {"tensor_au": np.array(alpha, float).tolist()},
                        "beta_A": {"tensor_au": be.tolist(), "frobenius_au": nb},
                        "E3_xc_frob_over_beta_A_frob": (0.01 if nb > 0 else float("nan"))}},
              open(path, "w"))


class TestDriverAndT(unittest.TestCase):
    def setUp(self):
        self.base = tempfile.mkdtemp(prefix="pyscf_prod_drv_")
        cr = crystal("SA_Cl")
        q = cr.espsc_cell_charges(np.full(20, 0.05), np.array([-1.0]))
        cl = ccg.ClusterBuilder(cr, "anion", 15.0, [15.0], check=False).to_json(q, "espsc", "spheres")
        self.cl = os.path.join(self.base, "clusters", "cl.json")
        os.makedirs(os.path.dirname(self.cl))
        json.dump(cl, open(self.cl, "w"))
        self.F0 = cl["ewald_correction_field_au"]

    def tearDown(self):
        shutil.rmtree(self.base)

    def ctx(self, runs):
        json.dump({"runs": runs}, open(os.path.join(self.base, "runs_table.json"), "w"))
        return run_prod.Ctx(self.base, sys.executable)

    def test_p0_nan_safe_bare_cl(self):
        r = {"id": "A4", "job": "J", "type": "cpks", "embed": "none", "qm": "anion", "cluster": self.cl,
             "outdir": "runs/A4", "e2": False}
        fake_results(os.path.join(self.base, "runs/A4/results.json"), np.eye(3) * 30, np.zeros((3, 3, 3)), homo=1.0)
        p0 = run_prod.p0_cpks(self.ctx([r]), r, {"rc": 0, "P0g_pass": True, "P0d_min_overlap_eig": 1e-3})
        self.assertTrue(p0["pass"], p0)
        self.assertIsNone(p0["info"]["P0f_E3xc_over_betaA"])

    def test_p0_embedded_anion_homo_and_field(self):
        r = {"id": "A1", "job": "J", "type": "cpks", "embed": "pc", "qm": "anion", "cluster": self.cl,
             "outdir": "runs/A1", "e2": True}
        ctx = self.ctx([r])
        fake_results(os.path.join(self.base, "runs/A1/results.json"), np.eye(3) * 30, np.ones((3, 3, 3)), homo=-1.0,
                     field=self.F0)
        self.assertTrue(run_prod.p0_cpks(ctx, r, {"rc": 0, "P0g_pass": True, "P0d_min_overlap_eig": 1e-3})["pass"])
        fake_results(os.path.join(self.base, "runs/A1/results.json"), np.eye(3) * 30, np.ones((3, 3, 3)), homo=0.5,
                     field=self.F0)
        self.assertFalse(run_prod.p0_cpks(ctx, r, {"rc": 0, "P0g_pass": True, "P0d_min_overlap_eig": 1e-3})["pass"])
        fake_results(os.path.join(self.base, "runs/A1/results.json"), np.eye(3) * 30, np.ones((3, 3, 3)), homo=-1.0,
                     field=(0, 0, 0))
        self.assertFalse(run_prod.p0_cpks(ctx, r, {"rc": 0, "P0g_pass": True, "P0d_min_overlap_eig": 1e-3})["pass"])
        fake_results(os.path.join(self.base, "runs/A1/results.json"), np.eye(3) * 30, np.ones((3, 3, 3)), homo=-1.0,
                     field=self.F0, resid=1e-5)
        self.assertFalse(run_prod.p0_cpks(ctx, r, {"rc": 0, "P0g_pass": True, "P0d_min_overlap_eig": 1e-3})["pass"])
        self.assertFalse(run_prod.p0_cpks(ctx, r, {"rc": 0, "P0g_pass": False, "P0d_min_overlap_eig": 1e-3})["pass"])

    def test_rerun_once_then_stop_skip_and_condition(self):
        flag = os.path.join(self.base, "count")
        script = os.path.join(self.base, "s.py")
        open(script, "w").write("import json,sys,os\nf=sys.argv[1]\nn=int(open(f).read()) if os.path.exists(f) else 0\n"
                                "open(f,'w').write(str(n+1))\nok=n>=int(sys.argv[3])\n"
                                "json.dump({'pass':ok},open(sys.argv[2],'w'))\nsys.exit(0 if ok else 1)\n")
        runs = [{"id": "ok_after_1", "job": "J", "type": "cmd", "argv": ["{PY}", script, flag, "{BASE}/v/a.json", "1"],
                 "inputs": [], "outdir": "steps/a", "pass_json": "v/a.json", "pass_key": "pass"},
                {"id": "cond", "job": "J", "type": "cmd", "argv": ["{PY}", "-c", "import sys; sys.exit(1)"], "inputs": [],
                 "outdir": "steps/c", "condition": "false:v/a.json:pass"}]
        os.makedirs(os.path.join(self.base, "v"))
        ctx = self.ctx(runs)
        run_prod.SAMPLE_S = 0.2
        self.assertEqual(run_prod.do_run(ctx, runs[0]), 0)            # fails once, rerun passes
        att = json.load(open(os.path.join(self.base, "steps/a/attempts.json")))
        self.assertEqual(len(att), 2)
        self.assertEqual(run_prod.do_run(ctx, runs[0]), 0)            # DONE -> skipped
        self.assertEqual(len(json.load(open(os.path.join(self.base, "steps/a/attempts.json")))), 2)
        self.assertEqual(run_prod.do_run(ctx, runs[1]), 0)            # condition not met -> SKIPPED
        self.assertTrue(os.path.exists(os.path.join(self.base, "steps/c/SKIPPED.json")))
        os.remove(flag)
        runs2 = [{"id": "never", "job": "K", "type": "cmd", "argv": ["{PY}", script, flag, "{BASE}/v/b.json", "9"],
                  "inputs": [], "outdir": "steps/b", "pass_json": "v/b.json", "pass_key": "pass"}]
        ctx = self.ctx(runs2)
        self.assertEqual(run_prod.do_run(ctx, runs2[0]), 3)           # same failure twice -> stop
        self.assertEqual(len(json.load(open(os.path.join(self.base, "steps/b/attempts.json")))), 2)

    def test_memory_kill_switch(self):
        old = run_prod.GIB6_KB, run_prod.SAMPLE_S
        run_prod.GIB6_KB, run_prod.SAMPLE_S = 150 * 1024, 0.3
        try:
            runs = [{"id": "mem", "job": "J", "type": "cmd", "inputs": [], "outdir": "steps/m",
                     "argv": ["{PY}", "-c", "import time; b = bytearray(400*1024*1024); time.sleep(20)"]}]
            ctx = self.ctx(runs)
            self.assertEqual(run_prod.do_run(ctx, runs[0]), 3)
            p0 = json.load(open(os.path.join(self.base, "steps/m/p0.json")))
            self.assertIsNotNone(p0["execution"]["memory"]["killed"])
        finally:
            run_prod.GIB6_KB, run_prod.SAMPLE_S = old

    def test_t8_policy_switch(self):
        r = {"id": "Q-X", "job": "J", "type": "cmd", "argv": ["{PY}", "x.py"], "inputs": [], "outdir": "steps/q",
             "t8_policy_file": "policy/t8_max_cycles.json"}
        ctx = self.ctx([r])
        self.assertNotIn("--max-cycles", run_prod.cmd_command(ctx, r))
        os.makedirs(os.path.join(self.base, "policy"))
        json.dump({"max_cycles": 12, "approved_by": "owner"}, open(os.path.join(self.base, r["t8_policy_file"]), "w"))
        self.assertEqual(run_prod.cmd_command(ctx, r)[-2:], ["--max-cycles", "12"])
        json.dump({"max_cycles": 40, "approved_by": "owner"}, open(os.path.join(self.base, r["t8_policy_file"]), "w"))
        with self.assertRaises(SystemExit):
            run_prod.cmd_command(ctx, r)

    def test_t1_floor_and_cl(self):
        runs = os.path.join(self.base, "r")
        rng = np.random.default_rng(7)
        b20 = og.kleinman(rng.normal(size=(3, 3, 3))) * 10
        b15 = b20 * 1.05                       # 5 % off: fails 2 %/3 % unless the floor applies
        bare = og.kleinman(rng.normal(size=(3, 3, 3))) * 1000
        al = np.diag([100.0, 110, 120])
        fake_results(f"{runs}/P1/results.json", al, b20)
        fake_results(f"{runs}/P2/results.json", al * 1.001, b15)
        fake_results(f"{runs}/P5/results.json", al, bare)
        fake_results(f"{runs}/A1/results.json", al / 3, np.zeros((3, 3, 3)))
        fake_results(f"{runs}/A2/results.json", al / 3 * 1.002, np.zeros((3, 3, 3)))

        class A:
            pass
        a = A()
        a.runs, a.salt, a.json, a.radius_pair = runs, "SA_Cl", os.path.join(self.base, "t1.json"), "15,20"
        t_tests.t1(a)
        v = json.load(open(a.json))
        self.assertTrue(v["cation_pass"], v["cation"])           # passed by the floor (1 % of the large bare beta)
        self.assertTrue(v["cation"].get("beta_vec_passed_by_floor") or v["cation"]["checks"]["beta_vec"])
        self.assertTrue(v["anion_pass"])                         # Cl-: alpha only, beta 0/0 not judged
        fake_results(f"{runs}/P5/results.json", al, b20)         # small bare beta: the floor is too small -> fail
        t_tests.t1(a)
        self.assertFalse(json.load(open(a.json))["cation_pass"])


class TestJobs(unittest.TestCase):
    def test_jobs_validate_with_runner(self):
        sys.path.insert(0, os.path.join(REPO, "vm", "runner"))
        import sulfa_runner as sr
        cfg = {"envs": {"abinit": "mpich", "d3ref": None, "py": None, "qe": "openmpi"}}
        jd = os.path.join(PKG, "jobs")
        order = open(os.path.join(jd, "ORDER.txt")).read().split()
        files = [os.path.join(jd, f"{j}.json") for j in order] + [os.path.join(jd, "optional", f)
                                                                   for f in os.listdir(os.path.join(jd, "optional"))]
        known = set(order) | {"PYSCF-td4-control", "V4R-SA_Cl-gate_all"}
        seen = set()
        for f in files:
            raw = json.load(open(f))
            n = sr.normalize_job(raw, raw["job_id"], "/data/queue/" + raw["job_id"], cfg, 2)
            self.assertEqual(n["cores"], 2)
            self.assertEqual(n["threads"], 4)
            self.assertEqual(n["extra_env"], {"OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"})
            for d in n["depends_on"]:
                self.assertIn(d, known)
                if raw["job_id"] in order and d in order:
                    self.assertIn(d, seen, f"{raw['job_id']} depends on a later job {d}")
            if raw["job_id"] in order:
                seen.add(raw["job_id"])
        table = json.load(open(os.path.join(jd, "runs_table.json")))
        self.assertEqual({r["job"] for r in table["runs"]} - known, set())
        ids = [r["id"] for r in table["runs"]]
        self.assertEqual(len(ids), len(set(ids)))
        self.assertFalse(any(r.get("salt") == "SA_SO4" and r["id"].startswith("A4") for r in table["runs"]),
                         "never a bare SO4 2-")
        mm = {r["id"]: r["max_memory"] for r in table["runs"] if r["type"] == "cpks"}
        for r in table["runs"]:
            if r["type"] == "cpks":
                want = 3000 if r["basis_name"] in ("d-aug-cc-pvdz", "aug-cc-pvtz") else 4500
                self.assertEqual(mm[r["id"]], want, r["id"])      # TD-5


if __name__ == "__main__":
    unittest.main()
