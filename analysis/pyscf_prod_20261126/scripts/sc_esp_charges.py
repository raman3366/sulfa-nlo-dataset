#!/usr/bin/env python3
"""Phase 1 for one salt (DESIGN.md 6.1-6.3, 10 'Q-<ID>'; OD-1 = C3, OD-2 = E2, OD-3 = 20 A, TD-1, TD-2; test T8).

1. C1 (Loewdin, the gate scheme) clusters for the QM cation and the QM anion at R_c 15, 20, 25 A, each with its
   Ewald correction field (fit set: nuclei + 26-point spheres, TD-2) and the nuclei-only fit recorded.
2. Self-consistent embedded ESP charges (C3), started from C1: per cycle, the cation SCF (CAM-B3LYP/aug-cc-pVDZ, grid 5,
   point charges of the current charge set at R_c 20 A + the uniform field F0 = -E_fit of that cluster), MK/ESP fit
   with sum q = +1 (esp_fit.py); the cell charges are updated (Gauss-Seidel), then the same for the anion (sum q =
   formal; site-symmetrised). Converged (T8) when, between two consecutive cycles, max|dq| <= 1e-3 e over the cation
   and anion atoms and |d mu_QM| <= 1e-3 a.u. (QM dipole about the centre of nuclear charge) for both ions, within 8
   cycles; otherwise the script stops with exit code 3 (T8: stop and report). The next cycle's input charges are
   Anderson-accelerated (default; depth 3, an affine combination of the last fitted charge sets, which keeps every
   ion's sum and the site symmetry exact; same fixed point as plain iteration, which needed 7 of the 8 cycles in the
   def2-SVP tests of SA_NO3 and SA_SO4). With acceleration the fixed-point residual max|q_fit - q_in| <= 1e-3 e is
   required as well ('--accel none' = plain iteration, where both are the same number).
3. C3 clusters (cation, anion at 15, 20, 25 A; the SA_H2PO4 anion pair at 20 A) with their Ewald fields.
4. phase1_summary.json: per cluster |E_fit(spheres) - E_fit(nuclei)| and the implied |beta_vec| shift at the gate slope.

SCF settings are the gate's (cpks_ff_validate.py build(): RKS, density_fit (default auxbasis), qmmm.mm_charge point
charges, conv_tol 1e-12, conv_tol_grad 1e-8, max_cycle 200, max_memory from --max-memory) and the uniform field enters
as h = h0 + F.r with r about the centre of nuclear charge (gate set_field). Frame: crystal Cartesian (x || a, y || b).
SCF energies are internal and never reported.

usage (msi, venv /data/venvs/pyscfprop_20261120, OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4):
  sc_esp_charges.py --salt SA_NO3 --relax-out ... --scf-in ... --projwfc-out ... --clusters clusters/SA_NO3 \
      --charges-dir charges/SA_NO3 [--basis aug-cc-pvdz --xc camb3lyp --grid-level 5 --max-memory 4500]
"""
import argparse, hashlib, json, os, platform, sys, time, warnings
warnings.filterwarnings("ignore", message=".*under testing.*")
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cut_cluster_gen as ccg  # noqa: E402
import esp_fit  # noqa: E402

T0 = time.time()


def log(*a):
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')} +{time.time() - T0:7.0f}s]", *a, flush=True)


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def scf_embedded(a, symbols, pos_A, charge, P, Q, F0, dm0=None):
    """The gate's build() + set_field(0) for one embedded ion; returns mol, mf, dm, info."""
    from pyscf import gto, dft, qmmm
    mol = gto.M(atom=[(s, tuple(r)) for s, r in zip(symbols, pos_A)], unit="Angstrom", charge=int(charge), spin=0,
                basis=a.basis, verbose=0, max_memory=a.max_memory)
    mf = dft.RKS(mol)
    mf.xc = a.xc
    mf.grids.level = a.grid_level
    mf = mf.density_fit()
    if P is not None:
        mf = qmmm.mm_charge(mf, np.asarray(P), np.asarray(Q), unit="Angstrom")
    mf.conv_tol, mf.conv_tol_grad, mf.max_cycle, mf.max_memory, mf.verbose = \
        a.conv_tol, a.conv_tol_grad, 200, a.max_memory, 0
    Z = mol.atom_charges()
    O = Z @ mol.atom_coords() / Z.sum()
    with mol.with_common_orig(O):
        r_ao = mol.intor_symmetric("int1e_r", comp=3)
    h0 = mf.get_hcore()
    Ft = np.asarray(F0, float)
    mf.get_hcore = lambda *args, **kw: h0 + np.einsum("x,xij->ij", Ft, r_ao)
    t = time.time()
    mf.kernel(dm0=dm0)
    if not mf.converged:
        raise SystemExit("SCF not converged (P0a): stop")
    nocc = mol.nelectron // 2
    info = {"converged": True, "cycles": getattr(mf, "cycles", None), "sec": round(time.time() - t, 1),
            "homo_eV": float(mf.mo_energy[nocc - 1] * 27.211386), "lumo_eV": float(mf.mo_energy[nocc] * 27.211386),
            "nao": int(mol.nao), "n_mm": 0 if P is None else int(len(Q)), "uniform_field_au": Ft.tolist()}
    return mol, mf, mf.make_rdm1(), info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--salt", required=True, choices=ccg.SALTS)
    ap.add_argument("--relax-out", required=True)
    ap.add_argument("--scf-in", required=True)
    ap.add_argument("--projwfc-out", required=True)
    ap.add_argument("--clusters", required=True, help="output folder for the cluster JSONs")
    ap.add_argument("--charges-dir", required=True, help="output folder for cycle_N.json and espsc_final.json")
    ap.add_argument("--rc", type=float, default=20.0)
    ap.add_argument("--partner-radii", default="15,25")
    ap.add_argument("--fit-set", default="spheres", choices=["spheres", "nuclei"])
    ap.add_argument("--basis", default="aug-cc-pvdz")
    ap.add_argument("--xc", default="camb3lyp")
    ap.add_argument("--grid-level", type=int, default=5)
    ap.add_argument("--conv-tol", type=float, default=1e-12)
    ap.add_argument("--conv-tol-grad", type=float, default=1e-8)
    ap.add_argument("--max-memory", type=int, default=4500)
    ap.add_argument("--max-cycles", type=int, default=8)
    ap.add_argument("--dq-tol", type=float, default=1e-3)
    ap.add_argument("--dmu-tol", type=float, default=1e-3)
    ap.add_argument("--esp-density", type=float, default=1.0)
    ap.add_argument("--accel", default="anderson", choices=["anderson", "none"])
    ap.add_argument("--anderson-depth", type=int, default=3)
    a = ap.parse_args()
    os.makedirs(a.clusters, exist_ok=True)
    os.makedirs(a.charges_dir, exist_ok=True)
    import pyscf
    from pyscf import lib
    meta = {"script": {"path": os.path.abspath(__file__), "md5": md5(__file__)},
            "modules": {m.__name__: {"path": m.__file__, "md5": md5(m.__file__)} for m in (ccg, esp_fit)},
            "args": vars(a), "versions": {"pyscf": pyscf.__version__, "numpy": np.__version__,
                                          "python": platform.python_version()},
            "host": platform.node(), "omp_threads": lib.num_threads(), "start": time.strftime("%Y-%m-%d %H:%M:%S")}
    log("start", json.dumps({"salt": a.salt, "versions": meta["versions"], "omp_threads": meta["omp_threads"]}))

    cr = ccg.Crystal(a.salt, a.relax_out, a.scf_in, a.projwfc_out)
    radii = sorted({a.rc} | {float(x) for x in a.partner_radii.split(",") if x.strip()})
    kinds = ["cation", "anion"] + (["anionpair"] if a.salt == "SA_H2PO4" else [])
    builders = {k: ccg.ClusterBuilder(cr, k, a.rc, radii) for k in kinds}
    m = cr.maps()
    log("crystal", json.dumps({"spacegroup": m["spacegroup"], "n_ops": m["n_ops"],
                               "site_group_order": {k: len(v) for k, v in m["site_group"].items()},
                               "max_map_rmsd_A": max(r["rmsd_A"] for r in m["ions"].values())}))

    summary = {"salt": a.salt, "meta": meta, "clusters": {}, "frame": ccg.FRAME}

    def write_cluster(kind, model, q_cell, rc, src=None):
        name = f"{kind}_{model}_rc{rc:g}.json"
        path = os.path.join(a.clusters, name)
        out = builders[kind].to_json(q_cell, model, a.fit_set, espsc_src=src, rc=rc)
        json.dump(out, open(path, "w"), indent=1)
        ccg.write_xyz(path.replace(".json", "_qm.xyz"), out, f"{a.salt} QM {kind}, crystal Cartesian frame (A)")
        rec = out["embedding_diagnostic"]["radii"][f"{rc:g}"]
        summary["clusters"][name] = {
            "md5": md5(path), "n_ions": out["mm"]["n_ions"], "n_charges": len(out["mm"]["charges"]),
            "mm_total_charge": out["mm"]["total_charge"], "qm_charge": out["qm"]["charge"],
            "min_qm_mm_distance_A": out["mm"]["min_qm_mm_distance_A"],
            "ewald_correction_field_au": out["ewald_correction_field_au"],
            "E_fit_spheres_au": rec["spheres"]["uniform_field_diff_cluster_minus_ewald_au"],
            "E_fit_nuclei_au": rec["nuclei"]["uniform_field_diff_cluster_minus_ewald_au"],
            "fit_set_difference_norm_au": rec["fit_set_difference_norm_au"],
            "implied_beta_vec_shift_au_at_gate_slope": rec["implied_beta_vec_shift_au_at_gate_slope"],
            "rms_after_fit_spheres_au": rec["spheres"]["rms_diff_after_const_and_field_fit_au"],
            "ewald_param_check_max_abs_diff_au": out["embedding_diagnostic"]["ewald_param_check_max_abs_diff_au"],
            "ewald_selftest_rocksalt_madelung": out["embedding_diagnostic"]["ewald_selftest_rocksalt_madelung"]}
        log("cluster", name, json.dumps({k: v for k, v in summary["clusters"][name].items() if k != "md5"}))
        return path

    # 1. C1 (Loewdin) clusters
    q_l = cr.charges("loewdin")
    for kind in ("cation", "anion"):
        for rc in radii:
            write_cluster(kind, "loewdin", q_l, rc)

    # 2. self-consistent ESP loop at R_c = a.rc
    ref = {k: [int(i) for i in cr.groups[cr.ref[k]]] for k in ("cation", "anion")}   # plain ints (JSON)
    qcur = {"cation": q_l[ref["cation"]].copy(), "anion": q_l[ref["anion"]].copy()}
    qcur["anion"], _ = cr.site_symmetrise_charges("anion", qcur["anion"])
    formal = {"cation": 1, "anion": cr.anion_formal}
    mu_prev = {"cation": None, "anion": None}
    dm_prev = {"cation": None, "anion": None}
    history, converged = [], False
    nc = len(qcur["cation"])
    X, Gs = [], []                                   # inputs and fitted outputs (cation + anion concatenated)
    gprev = None
    for cyc in range(1, a.max_cycles + 1):
        rec = {"cycle": cyc, "start_charges": {k: v.tolist() for k, v in qcur.items()}, "ions": {}}
        qnew = dict(qcur)
        for kind in ("cation", "anion"):
            q_cell = cr.espsc_cell_charges(qnew["cation"], qnew["anion"])
            b = builders[kind]
            sel, P, Q, removed = b.mm(q_cell, a.rc)
            F0, rms = b.correction_field(q_cell, a.fit_set, a.rc)
            mol, mf, dm, info = scf_embedded(a, b.qm_sym, b.qm_pos, b.qm_charge, P, Q, F0, dm_prev[kind])
            dm_prev[kind] = dm
            t = time.time()
            q_fit, diag, pts_b, V = esp_fit.esp_charges(mol, dm, b.qm_sym, formal[kind], a.esp_density)
            diag["sec"] = round(time.time() - t, 1)
            q_sym, order = cr.site_symmetrise_charges(kind, q_fit)
            diag["site_group_order"] = order
            diag["site_symmetrisation_max_change"] = float(np.abs(q_sym - q_fit).max())
            mu = np.array(diag["mu_qm_au_about_nuclear_charge_centre"])
            rec["ions"][kind] = {"scf": info, "esp": diag, "q_fit": q_fit.tolist(), "q": q_sym.tolist(),
                                 "symbols": b.qm_sym, "mm_total_charge": float(Q.sum()), "n_mm": int(len(Q)),
                                 "ewald_correction_field_au": F0.tolist(), "ewald_rms_after_fit_au": rms,
                                 "dq_max": float(np.abs(q_sym - qcur[kind]).max()),
                                 "dmu_au": None if mu_prev[kind] is None else float(np.linalg.norm(mu - mu_prev[kind]))}
            qnew[kind] = q_sym
            mu_prev[kind] = mu
            log(f"cycle {cyc} {kind}: scf {info['sec']} s ({info['cycles']} it), HOMO {info['homo_eV']:.3f} eV, "
                f"ESP {diag['n_points']} pts rrms {diag['rrms']:.4f}, dipole rel {diag['dipole_rel_diff']}, "
                f"dq {rec['ions'][kind]['dq_max']:.2e}, dmu {rec['ions'][kind]['dmu_au']}")
        x = np.concatenate([qcur["cation"], qcur["anion"]])
        g = np.concatenate([qnew["cation"], qnew["anion"]])
        resid = float(np.abs(g - x).max())                       # fixed-point residual of this cycle
        dq = resid if gprev is None else float(np.abs(g - gprev).max())   # fitted charges, consecutive cycles
        dmus = [rec["ions"][k]["dmu_au"] for k in ("cation", "anion")]
        dmu = None if None in dmus else max(dmus)
        rec.update(dq_max=dq, residual_max=resid, dmu_max_au=dmu, accel=a.accel)
        rec["converged"] = bool(cyc >= 2 and dq <= a.dq_tol and resid <= a.dq_tol and dmu is not None
                                and dmu <= a.dmu_tol)
        X.append(x)
        Gs.append(g)
        gprev = g
        nxt = g.copy()
        if a.accel == "anderson" and len(X) >= 2 and not rec["converged"]:
            m = min(a.anderson_depth, len(X) - 1)
            F = [Gs[i] - X[i] for i in range(len(X) - m - 1, len(X))]
            dF = np.array([F[i + 1] - F[i] for i in range(m)]).T
            dG = np.array([Gs[len(X) - m + i] - Gs[len(X) - m - 1 + i] for i in range(m)]).T
            gam, *_ = np.linalg.lstsq(dF, F[-1], rcond=1e-10)
            cand = g - dG @ gam
            rec["anderson"] = {"depth": m, "gamma": gam.tolist(), "max_step_from_g": float(np.abs(cand - g).max())}
            if np.isfinite(cand).all() and np.abs(cand - g).max() <= 0.5:
                nxt = cand
            else:
                rec["anderson"]["rejected"] = True
        json.dump(rec, open(os.path.join(a.charges_dir, f"cycle_{cyc}.json"), "w"), indent=1)
        history.append({"cycle": cyc, "dq_max": dq, "residual_max": resid, "dmu_max_au": dmu})
        log(f"cycle {cyc}: dq {dq:.2e} residual {resid:.2e} dmu {dmu}")
        if rec["converged"]:
            qcur = qnew                                          # the last fitted (self-consistent) charges
            converged = True
            break
        qcur = {"cation": nxt[:nc], "anion": nxt[nc:]}
    final = {"salt": a.salt, "model": "C3 self-consistent embedded ESP (MK shells 1.4/1.6/1.8/2.0 x Bondi, ~1 pt/A^2, "
                                      "sum q exact, no restraint)", "converged": converged,
             "criterion": {"dq_tol_e": a.dq_tol, "dmu_tol_au": a.dmu_tol, "max_cycles": a.max_cycles,
                           "residual_tol_e": a.dq_tol, "accel": a.accel, "anderson_depth": a.anderson_depth},
             "history": history, "level": {"xc": a.xc, "basis": a.basis, "grid_level": a.grid_level,
                                           "rc_A": a.rc, "fit_set": a.fit_set},
             "cation": {"symbols": [cr.sym[i] for i in ref["cation"]], "atoms_0based": ref["cation"],
                        "q": qcur["cation"].tolist(), "q_loewdin_C1": q_l[ref["cation"]].tolist()},
             "anion": {"symbols": [cr.sym[i] for i in ref["anion"]], "atoms_0based": ref["anion"],
                       "q": qcur["anion"].tolist(), "q_loewdin_C1": q_l[ref["anion"]].tolist()},
             "frame": ccg.FRAME, "meta": meta}
    fpath = os.path.join(a.charges_dir, "espsc_final.json")
    json.dump(final, open(fpath, "w"), indent=1)
    summary["T8"] = {"pass": converged, "cycles": len(history), "history": history}
    if not converged:
        summary["meta"]["end"] = time.strftime("%Y-%m-%d %H:%M:%S")
        json.dump(summary, open(os.path.join(a.charges_dir, "phase1_summary.json"), "w"), indent=1)
        log("T8 FAIL: not converged in", a.max_cycles, "cycles; stop and report")
        sys.exit(3)
    log("T8 PASS after", len(history), "cycles")

    # 3. C3 clusters
    q_e = cr.espsc_cell_charges(qcur["cation"], qcur["anion"])
    for kind in ("cation", "anion"):
        for rc in radii:
            write_cluster(kind, "espsc", q_e, rc, fpath)
    if "anionpair" in builders:
        write_cluster("anionpair", "espsc", q_e, a.rc, fpath)
    summary["meta"]["end"] = time.strftime("%Y-%m-%d %H:%M:%S")
    summary["meta"]["wall_s"] = round(time.time() - T0, 1)
    json.dump(summary, open(os.path.join(a.charges_dir, "phase1_summary.json"), "w"), indent=1)
    log("done; wall", summary["meta"]["wall_s"], "s")


if __name__ == "__main__":
    main()
