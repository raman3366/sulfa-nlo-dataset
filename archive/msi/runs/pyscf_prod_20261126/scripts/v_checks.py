#!/usr/bin/env python3
"""Phase-0 tool checks (DESIGN.md section 9, table V; each failing check stops the chain).

  v1  generalised cutter vs the gate's cluster_rc15.json (md5 622cbaa0) and cut_cluster.log: SA_NO3, Loewdin, R_c 15 A,
      nuclei fit. Counts and removed ions identical; QM/MM positions and charges <= 1e-8; the uniform-field difference
      cluster - Ewald <= 1e-6 a.u. at every gate radius (10, 15, 20, 25 A; log l.160-181 is the 15 A block).
  v2  cpks_prod.py with the new flags off on the gate cluster (def2-SVP, grid 3, pc, OPENBLAS 1) vs the BLAS A/B run B
      (README.md l.46-47): alpha_iso 91.59967 and |beta_A,vec| 369.87866 a.u. to <= 1.3e-7 relative (as written; the
      reviewer's 3e-7 is reported as information). Full-precision reference: archived B/results.json.
  v3  ESP fitter on the bare SA_NO3 cation (CAM-B3LYP/aug-cc-pVDZ, grid 5, gate SCF settings): sum q = +1 to 1e-12;
      the independent null-space fit agrees <= 1e-4 e per atom; dipole about the centre of nuclear charge within 2 %;
      ESP relative RMS reported; points, potentials and charges saved (v3_esp.npz) for the verifier's own refit.
  v0  dry builds (no SCF) of every fragment x basis x grid of the run table: nao, naux (the auxbasis the run will
      use), grid points, predicted DF tensor size and in-memory decision at the run's --max-memory, smallest overlap
      eigenvalue (P0d >= 1e-7) and the number of overlap eigenvalues <= 1e-6 that PySCF 2.14's SCF removes by default
      (scf.hf.remove_overlap_zero_eigenvalue); nao/naux compared with DESIGN.md section 5 (ETB rows recorded).
      Runs listed in runs_table 'p0d_deferred_to_run' (the d-aug-cc-pVDZ cation, M1/M2: smallest eigenvalue 2.5e-10
      found by this check on 26 Nov) do not fail V0: the driver stops at that run instead (stop and ask), placed last
      in its job, unless the owner-approved exception file exists (SUBMIT.md).
Each writes a JSON with "pass" and prints one 'V<n> PASS|FAIL' line.
"""
import argparse, hashlib, json, math, os, re, sys, time, warnings
warnings.filterwarnings("ignore", message=".*under testing.*")
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cut_cluster_gen as ccg  # noqa: E402

GATE_CLUSTER_MD5 = "622cbaa08e626148fcddc49d723bfd56"
REF_ALPHA_ISO, REF_BETA_VEC = 91.59967, 369.87866
# DESIGN.md section 5 table (check_fragments.json basis_counts): (nao, naux) per fragment and basis; None = ETB, record
DESIGN_COUNTS = {
    "cation": {"aug-cc-pvdz": (338, 1276), "d-aug-cc-pvdz": (473, None), "aug-cc-pvdpdz": (343, None),
               "aug-cc-pvtz": (717, 1600)},
    "anion:SA_SO4": {"aug-cc-pvdz": (119, 472), "aug-cc-pvtz": (234, 562)},
    "anion:SA_ClO4": {"aug-cc-pvdz": (119, 472), "aug-cc-pvtz": (234, 562)},
    "anion:SA_H2PO4": {"aug-cc-pvdz": (137, 536), "aug-cc-pvtz": (280, 654)},
    "anion:SA_NO3": {"aug-cc-pvdz": (92, 344), "aug-cc-pvtz": (184, 416)},
    "anion:SA_Cl": {"aug-cc-pvdz": (27, 128), "aug-cc-pvtz": (50, 146)},
}
ETB_ESTIMATE = {("cation", "d-aug-cc-pvdz"): 2822, ("cation", "aug-cc-pvdpdz"): 2253}   # verify_etb_naux.txt


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def dump(path, obj, tag):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    json.dump(obj, open(path, "w"), indent=1)
    print(f"{tag} {'PASS' if obj['pass'] else 'FAIL'}")
    return 0 if obj["pass"] else 1


# ------------------------------------------------------------------------------------------------ V1
def v1(a):
    d = os.path.join(a.base, "inputs", "SA_NO3")
    cr = ccg.Crystal("SA_NO3", os.path.join(d, "relax_fixedcell.out"), os.path.join(d, "scf.in"),
                     os.path.join(d, "projwfc.out"))
    cb = ccg.ClusterBuilder(cr, "cation", 15.0, [10, 15, 20, 25])
    out = cb.to_json(cr.charges("loewdin"), "loewdin", fit_set="nuclei")
    gp = os.path.join(a.base, "inputs", "gate", "cluster_rc15.json")
    g = json.load(open(gp))
    res = {"gate_cluster": {"path": gp, "md5": md5(gp), "md5_expected": GATE_CLUSTER_MD5}, "checks": {}}
    c = res["checks"]
    c["md5_gate_cluster"] = res["gate_cluster"]["md5"] == GATE_CLUSTER_MD5
    c["n_ions"] = [out["mm"]["n_ions"], g["mm"]["n_ions"]]
    c["n_charges"] = [len(out["mm"]["charges"]), len(g["mm"]["charges"])]
    c["qm_atoms_identical"] = out["qm"]["atoms_0based"] == g["qm"]["atoms_0based"] and \
        out["qm"]["symbols"] == g["qm"]["symbols"]
    rm = lambda L: [(x["kind"], x["centroid_dist_A"]) for x in L]
    c["removed_identical"] = rm(out["mm"]["removed_for_neutrality"]) == rm(g["mm"]["removed_for_neutrality"])
    c["qm_pos_max_abs_A"] = float(np.abs(np.array(out["qm"]["positions_A"]) - np.array(g["qm"]["positions_A"])).max())
    same_n = len(out["mm"]["charges"]) == len(g["mm"]["charges"])
    c["mm_pos_max_abs_A"] = float(np.abs(np.array(out["mm"]["positions_A"]) - np.array(g["mm"]["positions_A"])).max()) \
        if same_n else None
    c["mm_q_max_abs"] = float(np.abs(np.array(out["mm"]["charges"]) - np.array(g["mm"]["charges"])).max()) \
        if same_n else None
    c["field_diff_max_abs_au"] = {}
    c["radii_counts_and_removed_identical"] = {}
    for r in ("10", "15", "20", "25"):
        mine = out["embedding_diagnostic"]["radii"][r]
        gr = g["embedding_diagnostic"]["radii"][r]
        c["field_diff_max_abs_au"][r] = float(np.abs(np.array(mine["nuclei"]["uniform_field_diff_cluster_minus_ewald_au"])
                                                     - np.array(gr["uniform_field_diff_cluster_minus_ewald_au"])).max())
        c["radii_counts_and_removed_identical"][r] = (mine["n_ions"] == gr["n_ions"] and mine["n_charges"] ==
                                                      gr["n_charges"] and rm(mine["removed_for_neutrality"]) ==
                                                      rm(gr["removed_for_neutrality"]))
    # the 15 A block of the gate log (cut_cluster.log l.160-181) = the JSON numbers; read them from the log too
    lp = os.path.join(a.base, "inputs", "gate", "cut_cluster.log")
    txt = open(lp).read()
    blk = txt[txt.index('"15": {'):]
    nums = re.search(r'"uniform_field_diff_cluster_minus_ewald_au": \[\s*([-0-9.eE]+),\s*([-0-9.eE]+),\s*([-0-9.eE]+)',
                     blk)
    logE = np.array([float(x) for x in nums.groups()])
    c["log_15A_field_au"] = logE.tolist()
    c["log_15A_field_diff_max_abs_au"] = float(np.abs(np.array(out["embedding_diagnostic"]["radii"]["15"]["nuclei"]
                                                                ["uniform_field_diff_cluster_minus_ewald_au"]) - logE).max())
    c["ewald_selftest"] = out["embedding_diagnostic"]["ewald_selftest_rocksalt_madelung"]
    c["ewald_param_check"] = out["embedding_diagnostic"]["ewald_param_check_max_abs_diff_au"]
    c["mm_charge_plus_qm"] = out["mm"]["total_charge"] + out["qm"]["charge"]
    res["pass"] = bool(c["md5_gate_cluster"] and c["n_ions"][0] == c["n_ions"][1] == 113 and
                       c["n_charges"][0] == c["n_charges"][1] == 1348 and c["qm_atoms_identical"] and
                       c["removed_identical"] and c["qm_pos_max_abs_A"] <= 1e-8 and same_n and
                       c["mm_pos_max_abs_A"] <= 1e-8 and c["mm_q_max_abs"] <= 1e-8 and
                       max(c["field_diff_max_abs_au"].values()) <= 1e-6 and
                       all(c["radii_counts_and_removed_identical"].values()) and
                       c["log_15A_field_diff_max_abs_au"] <= 1e-6 and abs(c["ewald_selftest"] - 1.747565) < 5e-7 and
                       c["ewald_param_check"] <= 1e-10 and abs(c["mm_charge_plus_qm"]) <= 1e-10)
    rc = dump(a.json, res, "V1")
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(a.json)), "v1_cluster_rc15.json"), "w"), indent=1)
    return rc


# ------------------------------------------------------------------------------------------------ V2
def cpks_numbers(r):
    c = r["cpks"]
    vals = {"alpha_iso": c["alpha_pkg"]["iso_au"], "beta_A_vec_norm": c["beta_A"]["beta_vec_norm_au"]}
    flat = []
    for key in ("alpha_pkg", "beta_A", "beta_A0_pkg_no_kxc"):
        t = np.array(c[key]["tensor_au"]).ravel()
        flat.append((key, t, np.abs(t).max()))
    return vals, flat


def v2(a):
    r = json.load(open(a.result))
    ref = json.load(open(a.ref))
    mv, mf = cpks_numbers(r)
    rv, rf = cpks_numbers(ref)
    res = {"result": {"path": a.result, "md5": md5(a.result)}, "reference": {"path": a.ref, "md5": md5(a.ref)},
           "limit_rel": 1.3e-7, "reviewer_limit_rel_info": 3e-7}
    res["alpha_iso"] = {"run": mv["alpha_iso"], "ref_full": rv["alpha_iso"], "ref_readme": REF_ALPHA_ISO,
                        "rel_vs_full": abs(mv["alpha_iso"] - rv["alpha_iso"]) / rv["alpha_iso"],
                        "rel_vs_readme": abs(mv["alpha_iso"] - REF_ALPHA_ISO) / REF_ALPHA_ISO}
    res["beta_A_vec_norm"] = {"run": mv["beta_A_vec_norm"], "ref_full": rv["beta_A_vec_norm"], "ref_readme": REF_BETA_VEC,
                              "rel_vs_full": abs(mv["beta_A_vec_norm"] - rv["beta_A_vec_norm"]) / rv["beta_A_vec_norm"],
                              "rel_vs_readme": abs(mv["beta_A_vec_norm"] - REF_BETA_VEC) / REF_BETA_VEC}
    res["all_tensor_components_max_rel_to_tensor_max"] = max(float(np.abs(t1 - t2).max() / m2)
                                                             for (_, t1, _), (_, t2, m2) in zip(mf, rf))
    res["args_flags_off"] = (r["meta"]["args"].get("mm_radius", 0.0) == 0.0 and not r["meta"]["args"].get("no_df")
                             and r["meta"]["args"].get("auxbasis") is None)
    res["same_level"] = all(r["meta"]["args"][k] == ref["meta"]["args"][k] for k in
                            ("basis", "xc", "grid_level", "embed", "conv_tol", "conv_tol_grad", "cphf_tol",
                             "uniform_field"))
    res["cluster_md5"] = r["meta"]["cluster"]["md5"]
    worst = max(res["alpha_iso"]["rel_vs_full"], res["beta_A_vec_norm"]["rel_vs_full"])
    res["within_3e-7"] = worst <= 3e-7
    res["pass"] = bool(worst <= 1.3e-7 and res["args_flags_off"] and res["same_level"] and
                       res["cluster_md5"] == GATE_CLUSTER_MD5)
    return dump(a.json, res, "V2")


# ------------------------------------------------------------------------------------------------ V3
def v3(a):
    import esp_fit
    from pyscf import gto, dft
    d = os.path.join(a.base, "inputs", "SA_NO3")
    cr = ccg.Crystal("SA_NO3", os.path.join(d, "relax_fixedcell.out"), os.path.join(d, "scf.in"))
    idx, P, S = cr.qm_atoms(cr.qm_set("cation"))
    mol = gto.M(atom=[(s, tuple(r)) for s, r in zip(S, P)], unit="Angstrom", charge=1, spin=0, basis=a.basis,
                verbose=0, max_memory=a.max_memory)
    mf = dft.RKS(mol)
    mf.xc = a.xc
    mf.grids.level = a.grid_level
    mf = mf.density_fit()
    mf.conv_tol, mf.conv_tol_grad, mf.max_cycle, mf.max_memory = 1e-12, 1e-8, 200, a.max_memory
    t = time.time()
    mf.kernel()
    assert mf.converged, "SCF not converged"
    tscf = time.time() - t
    dm = mf.make_rdm1()
    t = time.time()
    q, diag, pts_b, V = esp_fit.esp_charges(mol, dm, S, 1.0)
    tesp = time.time() - t
    qn = esp_fit.fit_charges_nullspace(mol.atom_coords(), pts_b, V, 1.0)
    res = {"system": "SA_NO3 cation (first cation), bare", "level": {"xc": a.xc, "basis": a.basis,
                                                                     "grid_level": a.grid_level},
           "symbols": S, "q": q.tolist(), "q_nullspace": qn.tolist(), "esp": diag,
           "sum_q_minus_1": float(q.sum() - 1.0), "max_abs_diff_kkt_vs_nullspace": float(np.abs(q - qn).max()),
           "sec": {"scf": round(tscf, 1), "esp": round(tesp, 1)}, "nao": int(mol.nao)}
    res["pass"] = bool(abs(res["sum_q_minus_1"]) <= 1e-12 and res["max_abs_diff_kkt_vs_nullspace"] <= 1e-4 and
                       diag["dipole_rel_diff"] is not None and diag["dipole_rel_diff"] <= 0.02)
    rc = dump(a.json, res, "V3")
    np.savez(os.path.join(os.path.dirname(os.path.abspath(a.json)), "v3_esp.npz"), coords_bohr=mol.atom_coords(),
             points_bohr=pts_b, V_au=V, q=q, dm=dm)
    return rc


# ------------------------------------------------------------------------------------------------ V0
def v0(a):
    from pyscf import gto, dft
    from pyscf.df import addons
    table = json.load(open(a.runs_table))
    combos = {}
    for r in table["runs"]:
        if r.get("type") != "cpks":
            continue
        aux = "none" if r.get("no_df") else (r.get("auxbasis") or "default")
        key = (r["salt"], r["qm"], r["basis_name"], aux, r["grid_level"], r["max_memory"])
        combos.setdefault(key, []).append(r["id"])
    out = {"runs_table": {"path": a.runs_table, "md5": md5(a.runs_table)}, "builds": [], "pass": True}
    crystals = {}
    for (salt, qm, bname, aux, grid, mm), ids in sorted(combos.items()):
        if salt not in crystals:
            d = os.path.join(a.base, "inputs", salt if salt != "gate" else "SA_NO3")
            crystals[salt] = ccg.Crystal(salt if salt != "gate" else "SA_NO3", os.path.join(d, "relax_fixedcell.out"),
                                         os.path.join(d, "scf.in"))
        cr = crystals[salt]
        idx, P, S = cr.qm_atoms(cr.qm_set(qm))
        charge = sum(cr.formal[gi] for gi, _ in cr.qm_set(qm))
        basis = os.path.join(a.base, "basis", "d-aug-cc-pvdz.nw") if bname == "d-aug-cc-pvdz" else bname
        t = time.time()
        mol = gto.M(atom=[(s, tuple(r)) for s, r in zip(S, P)], unit="Angstrom", charge=int(charge), spin=0,
                    basis=basis, verbose=0, max_memory=mm)
        ev = np.linalg.eigvalsh(mol.intor_symmetric("int1e_ovlp"))
        smin = float(ev.min())
        if aux == "default":
            auxmol = addons.make_auxmol(mol)
        elif aux == "etb":
            auxmol = addons.make_auxmol(mol, addons.aug_etb(mol))
        elif aux == "none":
            auxmol = None
        else:
            auxmol = addons.make_auxmol(mol, aux)
        g = dft.gen_grid.Grids(mol)
        g.level = grid
        g.build()
        naux = None if auxmol is None else int(auxmol.nao)
        gb = None if naux is None else 8 * naux * mol.nao * (mol.nao + 1) / 2 / 1e9
        incore = None if gb is None else bool(gb * 1e3 < 0.9 * (mm - 400))   # df.py l.163-174 with ~400 MB in use
        frag = "cation" if qm == "cation" else f"{qm}:{salt}"
        want = DESIGN_COUNTS.get(frag, {}).get(bname)
        rec = {"salt": salt, "qm": qm, "basis": bname, "auxbasis": aux, "grid_level": grid, "max_memory": mm,
               "runs": ids, "natm": mol.natm, "nao": int(mol.nao), "naux": naux, "grid_points": int(g.weights.size),
               "df_tensor_one_GB": gb, "df_tensors_full_plus_LR_GB": None if gb is None else 2 * gb,
               "first_tensor_in_memory_est": incore, "min_overlap_eig": smin, "P0d_pass": smin >= 1e-7,
               "n_overlap_eig_le_1e-6_removed_by_pyscf_default": int((ev <= 1e-6).sum()),
               "n_overlap_eig_lt_1e-7": int((ev < 1e-7).sum()),
               "P0d_deferred_to_run": all(i in table.get("p0d_deferred_to_run", []) for i in ids),
               "design_nao_naux": want, "sec": round(time.time() - t, 1)}
        if want is not None:
            rec["nao_match"] = want[0] == rec["nao"]
            rec["naux_match"] = None if (want[1] is None or aux != "default") else want[1] == naux
        est = ETB_ESTIMATE.get((frag, bname))
        if est and aux == "default":
            rec["etb_naux_estimate"] = est
        ok = (rec["P0d_pass"] or rec["P0d_deferred_to_run"]) and rec.get("nao_match", True) is not False and \
            rec.get("naux_match", True) is not False
        if not rec["P0d_pass"]:
            out.setdefault("P0d_below_1e-7", []).append({"runs": ids, "min_overlap_eig": smin,
                                                          "deferred_to_run": rec["P0d_deferred_to_run"]})
        rec["pass"] = bool(ok)
        out["pass"] = out["pass"] and rec["pass"]
        out["builds"].append(rec)
        print(json.dumps({k: rec[k] for k in ("salt", "qm", "basis", "auxbasis", "grid_level", "nao", "naux",
                                              "grid_points", "min_overlap_eig", "pass")}), flush=True)
    return dump(a.json, out, "V0")


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("v1")
    p.add_argument("--base", required=True)
    p.add_argument("--json", required=True)
    p = sp.add_parser("v2")
    p.add_argument("--result", required=True)
    p.add_argument("--ref", required=True)
    p.add_argument("--json", required=True)
    p = sp.add_parser("v3")
    p.add_argument("--base", required=True)
    p.add_argument("--json", required=True)
    p.add_argument("--basis", default="aug-cc-pvdz")
    p.add_argument("--xc", default="camb3lyp")
    p.add_argument("--grid-level", type=int, default=5)
    p.add_argument("--max-memory", type=int, default=4500)
    p = sp.add_parser("v0")
    p.add_argument("--base", required=True)
    p.add_argument("--runs-table", required=True)
    p.add_argument("--json", required=True)
    a = ap.parse_args()
    sys.exit({"v1": v1, "v2": v2, "v3": v3, "v0": v0}[a.cmd](a))


if __name__ == "__main__":
    main()
