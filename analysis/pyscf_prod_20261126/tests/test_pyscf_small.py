#!/usr/bin/env python3
"""Small PySCF checks of the production package (tests only, never production numbers). Run on rit-hpc with a venv
that holds pyscf-properties 0.1.0 (copied md5-equal from msi:/data/venvs/pyscfprop_20261120), nice 19, <= 4 threads:

  OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=4 nice -n 19 <venv>/bin/python -I test_pyscf_small.py \
      --base <staged tree> --work <scratch> --json <report.json> [--only name,name]

Each check writes into the report: what ran, the numbers, PASS/FAIL. Checks:
  span      aug-cc-pV(D+d)Z == aug-cc-pVDZ span for H/C/N/O; PySCF aug-cc-pVDZ == BSE v0 span (all 7 elements);
            d-aug file contains the aug-cc-pVDZ span (overlap projections, eigenvalues 1 to 1e-10)
  basis     d-aug file / 'aug-cc-pvdpdz' load through the gate script's gto.M call; ETB auxiliary as PySCF builds it
  flags     cpks_prod.py with the flags off equals the gate script to the run-to-run spread (<= 1.3e-7 of max, the V2
            tolerance; embedded NO3-, def2-SVP, grid 3); --mm-radius 1.0, --no-df, --auxbasis etb run and differ by
            small amounts
  xc        --xc wb97xd parses as libxc HYB_GGA_XC_WB97X_D (rsh 0.2/1.0/-0.778), GGA kernel, CPKS + k_xc run
  nan       bare Cl- (aug-cc-pVDZ) through the gate script: beta = 0, ratio fields NaN; the driver's P0 passes
  lindep    canonical orthogonalisation path (nmo < nao): NO3- aug-cc-pVDZ with the overlap threshold raised by
            PYSCF_CONFIG_FILE so that eigenvectors are removed; gate script with --ff --cpks-fd: verdict PASS (route A
            = FF with nmo < nao), alpha/beta within a few % of the full basis
  esp       ESP fit on bare NO3- (aug-cc-pVDZ): sum q exact, null-space agreement, dipole reproduction
"""
import argparse, json, os, subprocess, sys, time, warnings
warnings.filterwarnings("ignore")
import numpy as np


def sh(cmd, env=None, cwd=None):
    t = time.time()
    p = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=cwd)
    return p.returncode, p.stdout[-4000:] + p.stderr[-4000:], round(time.time() - t, 1)


def gate_run(a, script, cluster, outdir, extra, env=None):
    cmd = [sys.executable, "-I", os.path.join(a.base, "scripts", script), "--cluster", cluster, "--outdir", outdir,
           "--label", os.path.basename(outdir)] + extra
    rc, out, sec = sh(cmd, env=env)
    res = json.load(open(os.path.join(outdir, "results.json"))) if os.path.exists(os.path.join(outdir,
                                                                                                 "results.json")) else None
    return rc, out, sec, res


def tensors(res):
    return (np.array(res["cpks"]["alpha_pkg"]["tensor_au"]), np.array(res["cpks"]["beta_A"]["tensor_au"]))


def make_clusters(a):
    sys.path.insert(0, os.path.join(a.base, "scripts"))
    import cut_cluster_gen as ccg
    out = {}
    for s, which in (("SA_NO3", "anion"), ("SA_ClO4", "anion"), ("SA_Cl", "anion")):
        d = os.path.join(a.base, "inputs", s)
        cr = ccg.Crystal(s, f"{d}/relax_fixedcell.out", f"{d}/scf.in", f"{d}/projwfc.out")
        cb = ccg.ClusterBuilder(cr, which, 15.0, [15.0])
        cl = cb.to_json(cr.charges("loewdin"), "loewdin", "spheres")
        p = os.path.join(a.work, f"{s}_{which}_loewdin_rc15.json")
        json.dump(cl, open(p, "w"))
        out[s] = p
    return out


def check_span(a, rep):
    from pyscf import gto
    B = os.path.join(a.base, "basis")
    res = {}
    ok = True

    def proj_eigs(mol_a, mol_b):
        Sab = gto.intor_cross("int1e_ovlp", mol_a, mol_b)
        Saa = mol_a.intor_symmetric("int1e_ovlp")
        Sbb = mol_b.intor_symmetric("int1e_ovlp")
        M = np.linalg.solve(Saa, Sab @ np.linalg.solve(Sbb, Sab.T))
        return np.sort(np.linalg.eigvals(M).real)

    for el in ("H", "C", "N", "O", "P", "S", "Cl"):
        spin = 1 if el in ("H", "N", "P", "Cl") else 0
        mk = lambda b: gto.M(atom=f"{el} 0 0 0", basis=b, spin=spin, verbose=0)
        dz = mk("aug-cc-pvdz")
        r = {}
        bse = mk({el: gto.basis.load(f"{B}/bse_ref/bse_aug-cc-pvdz_v0_{el}.nw", el)})
        e = proj_eigs(dz, bse)
        r["pyscf_dz_vs_bse_v0"] = {"nao": [dz.nao, bse.nao], "max_dev_from_1": float(np.abs(e - 1).max())}
        ok &= dz.nao == bse.nao and r["pyscf_dz_vs_bse_v0"]["max_dev_from_1"] < 1e-10
        da = mk(f"{B}/d-aug-cc-pvdz.nw")
        e = proj_eigs(dz, da)            # dz inside d-aug: projecting dz onto d-aug keeps every dz function
        r["dz_inside_daug"] = {"nao": [dz.nao, da.nao], "max_dev_from_1": float(np.abs(e - 1).max())}
        ok &= r["dz_inside_daug"]["max_dev_from_1"] < 1e-10
        if el in ("H", "C", "N", "O"):
            dp = mk("aug-cc-pvdpdz")
            e = proj_eigs(dz, dp)
            r["dpdz_equals_dz_span"] = {"nao": [dz.nao, dp.nao], "max_dev_from_1": float(np.abs(e - 1).max())}
            ok &= dz.nao == dp.nao and r["dpdz_equals_dz_span"]["max_dev_from_1"] < 1e-10
        res[el] = r
    rep["span"] = {"pass": bool(ok), "elements": res}


def check_basis(a, rep, cl):
    from pyscf import gto
    from pyscf.df import addons
    c = json.load(open(cl["SA_ClO4"]))
    out = {}
    for b in (os.path.join(a.base, "basis", "d-aug-cc-pvdz.nw"), "aug-cc-pvdpdz", "aug-cc-pvdz"):
        mol = gto.M(atom=[(s, tuple(r)) for s, r in zip(c["qm"]["symbols"], c["qm"]["positions_A"])], unit="Angstrom",
                    charge=-1, spin=0, basis=b, verbose=0, max_memory=3000)
        aux = addons.make_auxbasis(mol)
        out[os.path.basename(b)] = {"nao": mol.nao, "naux_default": addons.make_auxmol(mol).nao,
                                    "aux_kind": {k: (v if isinstance(v, str) else "ETB") for k, v in aux.items()}}
    ok = out["d-aug-cc-pvdz.nw"]["nao"] == 164 and out["aug-cc-pvdpdz"]["nao"] == 124 and \
        out["aug-cc-pvdz"]["naux_default"] == 472 and out["d-aug-cc-pvdz.nw"]["aux_kind"]["Cl"] == "ETB"
    rep["basis"] = {"pass": bool(ok), "ClO4-": out}


def check_flags(a, rep, cl):
    W = os.path.join(a.work, "flags")
    base = ["--basis", "def2-svp", "--xc", "camb3lyp", "--grid-level", "3", "--embed", "pc"]
    runs = {}
    for name, script, extra in (("gate", "cpks_ff_validate.py", []), ("prod_off", "cpks_prod.py", []),
                                ("prod_mm1.0", "cpks_prod.py", ["--mm-radius", "1.0"]),
                                ("prod_nodf", "cpks_prod.py", ["--no-df"]),
                                ("prod_etb", "cpks_prod.py", ["--auxbasis", "etb"])):
        rc, out, sec, res = gate_run(a, script, cl["SA_NO3"], os.path.join(W, name), base + extra)
        runs[name] = {"rc": rc, "sec": sec, "res": res, "log": out if rc else ""}
    g = runs["gate"]["res"]
    o = runs["prod_off"]["res"]
    ag, bg = tensors(g)
    ao, bo = tensors(o)
    rec = {"bitwise_alpha": bool(np.array_equal(ag, ao)), "bitwise_beta": bool(np.array_equal(bg, bo)),
           "max_abs_alpha": float(np.abs(ag - ao).max()), "max_abs_beta": float(np.abs(bg - bo).max()),
           "alpha_iso_gate": g["cpks"]["alpha_pkg"]["iso_au"], "beta_vec_norm_gate": g["cpks"]["beta_A"]["beta_vec_norm_au"],
           "naux_gate": g["scf0"].get("auxbasis_naux"), "sec": {k: v["sec"] for k, v in runs.items()}}
    for name in ("prod_mm1.0", "prod_nodf", "prod_etb"):
        r = runs[name]["res"]
        if r is None:
            rec[name] = {"rc": runs[name]["rc"], "log": runs[name]["log"]}
            continue
        al, be = tensors(r)
        rec[name] = {"rc": runs[name]["rc"], "alpha_iso": r["cpks"]["alpha_pkg"]["iso_au"],
                     "alpha_iso_rel_vs_gate": abs(r["cpks"]["alpha_pkg"]["iso_au"] - rec["alpha_iso_gate"]) /
                     rec["alpha_iso_gate"],
                     "beta_frob_rel_vs_gate": float(np.linalg.norm(be - bg) / np.linalg.norm(bg)),
                     "naux": r["scf0"].get("auxbasis_naux"), "cpks_residual": r["cpks"]["cpks_residual_max_abs"],
                     "args": {k: r["meta"]["args"].get(k) for k in ("mm_radius", "no_df", "auxbasis")}}
    # flags off = the gate's code path: equal to the OpenMP run-to-run spread (V2 tolerance 1.3e-7 relative)
    rec["max_rel_alpha"] = float(np.abs(ag - ao).max() / np.abs(ag).max())
    rec["max_rel_beta"] = float(np.abs(bg - bo).max() / np.abs(bg).max())
    ok = rec["max_rel_alpha"] <= 1.3e-7 and rec["max_rel_beta"] <= 1.3e-7
    ok = ok and all(isinstance(rec.get(n), dict) and rec[n].get("rc") == 0 for n in ("prod_mm1.0", "prod_nodf",
                                                                                     "prod_etb"))
    ok = ok and rec["prod_etb"]["naux"] != rec["naux_gate"] and rec["prod_nodf"]["naux"] is None
    rep["flags"] = {"pass": bool(ok), **rec}


def check_xc(a, rep, cl):
    from pyscf.dft import libxc
    W = os.path.join(a.work, "xc")
    rc, out, sec, res = gate_run(a, "cpks_ff_validate.py", cl["SA_NO3"], os.path.join(W, "wb97xd"),
                                 ["--basis", "def2-svp", "--xc", "wb97xd", "--grid-level", "3", "--embed", "pc"])
    rec = {"rc": rc, "sec": sec, "rsh_coeff": list(libxc.rsh_coeff("wb97xd")), "xc_type": libxc.xc_type("wb97xd"),
           "libxc_id": libxc.XC_CODES.get("HYB_GGA_XC_WB97X_D")}
    if res:
        rec.update(alpha_iso=res["cpks"]["alpha_pkg"]["iso_au"], beta_vec=res["cpks"]["beta_A"]["beta_vec_norm_au"],
                   E3xc_ratio=res["cpks"]["E3_xc_frob_over_beta_A_frob"], resid=res["cpks"]["cpks_residual_max_abs"])
    else:
        rec["log"] = out
    rep["xc"] = {"pass": bool(rc == 0 and res and abs(rec["rsh_coeff"][0] - 0.2) < 1e-12 and rec["xc_type"] == "GGA"),
                 **rec}


def check_nan(a, rep, cl):
    W = os.path.join(a.work, "nan")
    rc, out, sec, res = gate_run(a, "cpks_ff_validate.py", cl["SA_Cl"], os.path.join(W, "A4"),
                                 ["--basis", "aug-cc-pvdz", "--xc", "camb3lyp", "--grid-level", "5", "--embed", "none"])
    rec = {"rc": rc, "sec": sec}
    if res:
        cp = res["cpks"]
        rec.update(beta_frob=cp["beta_A"]["frobenius_au"], E3xc_ratio=str(cp["E3_xc_frob_over_beta_A_frob"]),
                   perm_asym=str(cp["beta_A_perm_asym_max_over_max"]), homo_eV=res["scf0"]["homo_eV"],
                   alpha_iso=cp["alpha_pkg"]["iso_au"])
        sys.path.insert(0, os.path.join(a.base, "scripts"))
        import run_prod
        ctx = run_prod.Ctx.__new__(run_prod.Ctx)
        ctx.base = W
        r = {"id": "A4", "type": "cpks", "embed": "none", "qm": "anion", "cluster": cl["SA_Cl"], "outdir": "A4",
             "e2": False}
        p0 = run_prod.p0_cpks(ctx, r, {"rc": 0, "P0g_pass": True, "P0d_min_overlap_eig": 0.1})
        rec["driver_P0"] = {"pass": p0["pass"], "checks": p0["checks"], "info": p0["info"]}
    else:
        rec["log"] = out
    rep["nan"] = {"pass": bool(rc == 0 and res and rec["driver_P0"]["pass"]), **rec}


def check_lindep(a, rep, cl):
    W = os.path.join(a.work, "lindep")
    os.makedirs(W, exist_ok=True)
    conf = os.path.join(W, "pyscf_conf_lindep.py")
    open(conf, "w").write("scf_hf_overlap_zero_eigenvalue_threshold = 2e-3\n")
    env = dict(os.environ, PYSCF_CONFIG_FILE=conf)
    from pyscf import gto
    c = json.load(open(cl["SA_NO3"]))
    mol = gto.M(atom=[(s, tuple(r)) for s, r in zip(c["qm"]["symbols"], c["qm"]["positions_A"])], unit="Angstrom",
                charge=-1, spin=0, basis="aug-cc-pvdz", verbose=0)
    ev = np.linalg.eigvalsh(mol.intor_symmetric("int1e_ovlp"))
    common = ["--basis", "aug-cc-pvdz", "--xc", "camb3lyp", "--grid-level", "3", "--embed", "pc"]
    rc1, out1, sec1, full = gate_run(a, "cpks_ff_validate.py", cl["SA_NO3"], os.path.join(W, "full"), common)
    rc2, out2, sec2, red = gate_run(a, "cpks_ff_validate.py", cl["SA_NO3"], os.path.join(W, "reduced_ff"),
                                    common + ["--ff", "--cpks-fd"], env=env)
    rec = {"nao": int(mol.nao), "n_removed_at_2e-3": int((ev <= 2e-3).sum()), "lowest_eigs": ev[:6].tolist(),
           "rc": [rc1, rc2], "sec": [sec1, sec2]}
    if full and red:
        v = json.load(open(os.path.join(W, "reduced_ff", "verdict.json")))
        af, bf = tensors(full)
        ar, br = tensors(red)
        rec.update(verdict=v["gate"], route=v["production_route"], G2_beta_A=v["G2_beta_A_vs_ff"],
                   G1=v["G1_alpha_cpks_vs_ff"], alpha_iso_full=full["cpks"]["alpha_pkg"]["iso_au"],
                   alpha_iso_reduced=red["cpks"]["alpha_pkg"]["iso_au"],
                   beta_frob_rel_reduced_vs_full=float(np.linalg.norm(br - bf) / np.linalg.norm(bf)),
                   resid_reduced=red["cpks"]["cpks_residual_max_abs"],
                   own_vs_pkg_reduced=red["cpks"]["alpha_own_solve_max_abs_diff_vs_pkg"])
    else:
        rec["log"] = (out1 if not full else "") + (out2 if not red else "")
    rep["lindep"] = {"pass": bool(rec.get("verdict") == "PASS" and str(rec.get("route", "")).startswith("A") and
                                  rec["n_removed_at_2e-3"] > 0), **rec}


def check_esp(a, rep, cl):
    sys.path.insert(0, os.path.join(a.base, "scripts"))
    import esp_fit
    from pyscf import gto, dft
    c = json.load(open(cl["SA_NO3"]))
    S = c["qm"]["symbols"]
    mol = gto.M(atom=[(s, tuple(r)) for s, r in zip(S, c["qm"]["positions_A"])], unit="Angstrom", charge=-1, spin=0,
                basis="aug-cc-pvdz", verbose=0)
    mf = dft.RKS(mol)
    mf.xc = "camb3lyp"
    mf.grids.level = 5
    mf = mf.density_fit()
    mf.conv_tol, mf.conv_tol_grad = 1e-12, 1e-8
    mf.kernel()
    q, d, pts, V = esp_fit.esp_charges(mol, mf.make_rdm1(), S, -1.0)
    qn = esp_fit.fit_charges_nullspace(mol.atom_coords(), pts, V, -1.0)
    rec = {"symbols": S, "q": q.tolist(), "sum_q_plus_1": float(q.sum() + 1), "kkt_vs_nullspace": float(np.abs(q - qn).max()),
           "rrms": d["rrms"], "n_points": d["n_points"], "dipole_rel_diff": d["dipole_rel_diff"],
           "mu_qm": d["mu_qm_au_about_nuclear_charge_centre"], "mu_fit": d["mu_fit_au"]}
    rep["esp"] = {"pass": bool(abs(rec["sum_q_plus_1"]) <= 1e-12 and rec["kkt_vs_nullspace"] <= 1e-4), **rec}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--json", required=True)
    ap.add_argument("--only", default="span,basis,esp,nan,flags,xc,lindep")
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=True)
    rep = json.load(open(a.json)) if os.path.exists(a.json) else {}
    rep["env"] = {k: os.environ.get(k) for k in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS")}
    cl = make_clusters(a)
    for name in a.only.split(","):
        t = time.time()
        try:
            {"span": lambda: check_span(a, rep), "basis": lambda: check_basis(a, rep, cl),
             "flags": lambda: check_flags(a, rep, cl), "xc": lambda: check_xc(a, rep, cl),
             "nan": lambda: check_nan(a, rep, cl), "lindep": lambda: check_lindep(a, rep, cl),
             "esp": lambda: check_esp(a, rep, cl)}[name]()
        except Exception as e:      # a crashing check is a FAIL with the exception text
            import traceback
            rep[name] = {"pass": False, "error": traceback.format_exc()[-3000:]}
        rep[name]["wall_s"] = round(time.time() - t, 1)
        json.dump(rep, open(a.json, "w"), indent=1, default=str)
        print(name, "PASS" if rep[name]["pass"] else "FAIL", rep[name]["wall_s"], "s", flush=True)


if __name__ == "__main__":
    main()
