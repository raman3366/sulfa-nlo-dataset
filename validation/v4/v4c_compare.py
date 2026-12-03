#!/usr/bin/env python3
"""V4-C in-system acceptance (reports/V4_PLAN_DRAFT_2026-11-17.md §5; limits fixed before any result, the approved
14 Nov limits as in T1/T2). Run by run_cmp_v4c.sh as the last V4 job (cwd = /data/runs/v4/<ID>, env py: numpy, h5py).

  python -I ../v4c_compare.py RUN CMP --nbs NBS_REF [--prod-dir DIR]

RUN holds every V4 output and the links to the production files (nscf_ibzo_EIG.nc, nscf_ibzo_GSR.nc, ...). Writes
CMP/V4C_VERDICT.json (+ one JSON per optic pair) and prints the table. Exit 0 always (the verdict is in the file).

Checks (draft §5, numbered as there):
 1. eigenvalues, bands <= NBS_REF, <= 1e-10 Ha: C1 vs the production IBZ run (same k list); R vs C1 and A1_ref vs C1
    for the k-points that are the same up to G and time reversal ("direct"; acceptance); all other k-points through the
    crystal's symmetry operations (reported).
 2. R's within-star eigenvalue spread (stars from the symmetry operations of c1o_GSR.nc), reported; >= 1e-10 Ha: STOP.
 3. no "not compatible with symmetries" (FFT mesh warning) in any log or .abo of RUN or of the production directory.
 4. EVK matrix elements: gauge-invariant block norms ||h1_c[I,J]||_F over degenerate groups (|de| < 1e-5 Ha, groups
    wholly within bands <= NBS_REF; groups from the reference eigenvalues), per reduced direction c, A3_ref vs R after
    k matching (direct, or through a symmetry operation whose Cartesian matrix is diagonal: the per-direction norms
    are then invariant; otherwise the norm summed over directions is used), relative to the largest reference norm,
    <= 1e-6. Reported too: A1_ref vs R, A3_prod vs A3_ref.
 5. linear optic, A3_ref, A1_ref and A3_prod (GSR) each vs R: cmp_routes.py optic (OPTIC.nc and text max|d| <= 1e-6
    max|y|; n and Delta n at 532 / 1064 / 1550 nm and at the lowest omega |d| < 1e-5), and in every route the
    symmetry-forbidden components (eps_23, eps_13, eps_12 of mmm) <= 1e-6 of the largest component (OPTIC.nc, Re and Im).
 6. A3_prod with nscf_ibzo_GSR.nc vs with nscf_ibzo_WFK: identical text outputs (md5) and OPTIC.nc arrays.
Verdict PASS only if 1 (direct), 2, 3, 4 (A3_ref vs R), 5 and 6 all pass; STOP_STARSPREAD if 2 fails (check 1 is then
not meaningful, the T2 issue); else FAIL.
"""
import argparse
import glob
import hashlib
import json
import os
import re
import sys

import h5py
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # cmp_routes.py beside this script (md5-checked)
import cmp_routes  # noqa: E402

EIG, EVK_REL, LIN, NLIM, FORBID = 1e-10, 1e-6, 1e-6, 1e-5, 1e-6
DEG = 1e-5


def read_eig(path):
    with h5py.File(path, "r") as f:
        if "Eigenvalues" in f:
            return np.array(f["Eigenvalues"])[0], np.array(f["Kptns"])
        return np.array(f["eigenvalues"])[0], np.array(f["reduced_coordinates_of_kpoints"])


def read_evk(files):
    h, e, k = [], None, None
    for name in files:
        with h5py.File(name, "r") as f:
            a = f["h1_matrix_elements"][...]
            h.append(a[0, ..., 0] + 1j * a[0, ..., 1])          # (nk, nb, nb), spin 1
            if e is None:
                e = np.array(f["eigenvalues"])[0]
                k = np.array(f["reduced_coordinates_of_kpoints"])
    return np.array(h), e, k


def k_ops(gsr):
    """k-space operations: S^T for every symrel S of the file (the set {(S^-1)^T} of the group), and their time-reversed
    partners -S^T; plus the Cartesian matrices to tell whether an operation is diagonal in Cartesian coordinates"""
    with h5py.File(gsr, "r") as f:
        sr = np.array(f["reduced_symmetry_matrices"]).astype(int)
        rprimd = np.array(f["primitive_vectors"])                  # rows a_i (bohr)
    ops = []
    A = rprimd.T                                                   # columns a_i
    # symrel S maps reduced coordinates (x' = S x), so A S A^-1 is orthogonal; the netCDF layout may hold S^T (Fortran
    # order): take the reading for which every Cartesian matrix is orthogonal (both are in an orthogonal cell)
    orth = lambda M: np.allclose(M @ M.T, np.eye(3), atol=1e-8)   # noqa: E731
    if not all(orth(A @ S @ np.linalg.inv(A)) for S in sr):
        sr = np.transpose(sr, (0, 2, 1))
        assert all(orth(A @ S @ np.linalg.inv(A)) for S in sr), "symmetry matrices are not rotations in either layout"
    for S in sr:
        cart = A @ S @ np.linalg.inv(A)                            # real-space Cartesian matrix of symrel S
        diag = bool(np.allclose(cart, np.diag(np.diag(cart)), atol=1e-8))
        for tr in (1, -1):
            ops.append(dict(K=tr * S.T, diag=diag, identity=bool((S == np.eye(3, dtype=int)).all()), tr=tr == -1))
    return ops


def partner(k, kref, ops):
    """(j, op): the reference k-point j and operation with k = K kref[j] + G; direct operations (identity, time
    reversal) are tried first"""
    order = sorted(range(len(ops)), key=lambda i: not ops[i]["identity"])
    for i in order:
        rot = kref @ ops[i]["K"].T
        d = rot - k
        r = np.abs(d - np.round(d)).sum(1)
        j = int(np.argmin(r))
        if r[j] < 1e-6:
            return j, ops[i]
    return None, None


def eig_cmp(e_t, k_t, e_r, k_r, nbs, ops):
    out = dict(nk_test=len(k_t), nk_ref=len(k_r), direct_max=0.0, sym_max=0.0, n_direct=0, n_sym=0, unmatched=0)
    for i, k in enumerate(k_t):
        j, op = partner(k, k_r, ops)
        if j is None:
            out["unmatched"] += 1
            continue
        d = float(np.abs(e_t[i, :nbs] - e_r[j, :nbs]).max())
        key = "direct" if op["identity"] else "sym"
        out[f"{key}_max"] = max(out[f"{key}_max"], d)
        out[f"n_{key}"] += 1
    return out


def groups(e, nbs):
    g, cur = [], [0]
    for b in range(1, len(e)):
        if abs(e[b] - e[cur[-1]]) < DEG:
            cur.append(b)
        else:
            g.append(cur); cur = [b]
    g.append(cur)
    return [x for x in g if x[-1] < nbs]


def bnorms(hk, gs):
    """per direction: block norms ||h[I,J]||_F for the groups gs (vectorised: G^T |h|^2 G)"""
    nb = gs[-1][-1] + 1
    G = np.zeros((nb, len(gs)))
    for n, g in enumerate(gs):
        G[g, n] = 1.0
    M = np.abs(hk[:, :nb, :nb]) ** 2
    return np.sqrt(np.stack([G.T @ M[c] @ G for c in range(M.shape[0])]))


def evk_cmp(test, ref, nbs, ops):
    """block norms of TEST vs REF after k matching (each test k to a reference k)"""
    ht, et, kt = read_evk(test)
    hr, er, kr = read_evk(ref)
    num, den, worst, nk, ndiag, emax = 0.0, 0.0, None, 0, 0, 0.0
    unmatched = 0
    for i, k in enumerate(kt):
        j, op = partner(k, kr, ops)
        if j is None:
            unmatched += 1
            continue
        gs = groups(er[j], nbs)
        Br, Bt = bnorms(hr[:, j], gs), bnorms(ht[:, i], gs)
        if not op["diag"]:                                     # per-direction norms not invariant: use the total
            Br, Bt = np.sqrt((Br ** 2).sum(0))[None], np.sqrt((Bt ** 2).sum(0))[None]
        else:
            ndiag += 1
        d = float(np.abs(Bt - Br).max())
        if d > num:
            num, worst = d, dict(k_test=k.tolist(), k_ref=kr[j].tolist(), direct=op["identity"])
        den = max(den, float(Br.max()))
        emax = max(emax, float(np.abs(et[i, :nbs] - er[j, :nbs]).max()))
        nk += 1
    return dict(test=test, ref=ref, nk_test=len(kt), nk_ref=len(kr), matched=nk, unmatched=unmatched,
                matched_with_diagonal_op=ndiag, blocknorm_rel_nbs=(num / den if den else None), worst=worst,
                eig_max_abs_diff_nbs=emax)


def star_spread(e_r, k_r, k_ibz, nbs, ops):
    stars = {}
    for i, k in enumerate(k_r):
        j, _ = partner(k, k_ibz, ops)
        stars.setdefault(j, []).append(i)
    sp = max(float(np.ptp(e_r[s, :nbs], axis=0).max()) for s in stars.values())
    return dict(nk=len(k_r), stars=len(stars), unmatched=len(stars.get(None, [])),
                star_sizes=sorted(len(s) for s in stars.values()), max_spread_Ha=sp)


def forbidden(nc):
    with h5py.File(nc, "r") as f:
        comps = [str(int(c)) for c in f["linopt_components"][...]]
        eps = np.array(f["linopt_epsilon"])                    # (ntemp, ncomp, nomega, 2)
    mx = {c: float(np.abs(eps[:, i, 1:, :]).max()) for i, c in enumerate(comps)}
    big = max(mx.values())
    off = {c: v / big for c, v in mx.items() if c[0] != c[1]}
    return dict(components=mx, offdiag_rel=off, max_offdiag_rel=max(off.values()) if off else None)


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def identical(run, a, b):
    fa, fb = cmp_routes.outputs(os.path.join(run, a)), cmp_routes.outputs(os.path.join(run, b))
    txt = {k: md5(fa[k]) == md5(fb[k]) for k in fa if k != "OPTIC.nc" and k in fb}
    nc = {}
    if "OPTIC.nc" in fa and "OPTIC.nc" in fb:
        with h5py.File(fa["OPTIC.nc"], "r") as A, h5py.File(fb["OPTIC.nc"], "r") as B_:
            for n in A:
                if n in B_ and isinstance(A[n], h5py.Dataset) and A[n].dtype.kind in "fiu" and A[n].shape == B_[n].shape:
                    nc[n] = float(np.abs(A[n][...].astype(float) - B_[n][...].astype(float)).max()) if A[n].size else 0.0
    ok = bool(txt) and all(txt.values()) and set(fa) == set(fb) and bool(nc) and max(nc.values()) == 0.0
    return dict(text_identical=txt, nc_max_abs_diff=nc, missing=sorted(set(fa) ^ set(fb)), pass_=ok)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run"); ap.add_argument("cmp")
    ap.add_argument("--nbs", type=int, required=True)
    ap.add_argument("--prod-dir", default="/data/runs/conv/nb6/SA_Cl/03_abinit_optics")
    a = ap.parse_args()
    R, C, nbs = a.run, a.cmp, a.nbs
    os.makedirs(C, exist_ok=True)
    p = lambda n: os.path.join(R, n)                           # noqa: E731
    ops = k_ops(p("c1o_GSR.nc"))
    res = dict(nbs=nbs, limits=dict(eig_Ha=EIG, evk_rel=EVK_REL, linear_rel=LIN, n_abs=NLIM, forbidden_rel=FORBID),
               n_ops=len(ops) // 2, all_ops_diagonal=all(o["diag"] for o in ops))
    # 1. eigenvalues
    e_p, k_p = read_eig(p("nscf_ibzo_EIG.nc"))
    e_c, k_c = read_eig(p("c1o_EIG.nc"))
    e_R, k_R = read_eig(p("rnscfo_EIG.nc"))
    _, e_A1, k_A1 = read_evk([p(f"a1refo_{i}_EVK.nc") for i in (1, 2, 3)])
    assert np.allclose(k_p, k_c), "C1 and the production IBZ run have different k lists"
    c1 = dict(nk=len(k_c), max_abs_diff=float(np.abs(e_c[:, :nbs] - e_p[:, :nbs]).max()))
    rc = eig_cmp(e_R, k_R, e_c, k_c, nbs, ops)
    a1 = eig_cmp(e_A1, k_A1, e_c, k_c, nbs, ops)
    res["1_eigenvalues"] = dict(C1_vs_prod=c1, R_vs_C1=rc, A1ref_vs_C1=a1)
    ok1 = (c1["max_abs_diff"] <= EIG and rc["n_direct"] > 0 and rc["direct_max"] <= EIG and rc["unmatched"] == 0
           and a1["n_direct"] > 0 and a1["direct_max"] <= EIG and a1["unmatched"] == 0)
    res["1_eigenvalues"]["pass_direct"] = ok1
    res["1_eigenvalues"]["sym_max_reported"] = max(rc["sym_max"], a1["sym_max"])
    # 2. star spread of R (and starspread.py's eigenvalue-similarity grouping, as T2, for continuity)
    ss = star_spread(e_R, k_R, k_c, nbs, ops)
    ss["pass_"] = ss["max_spread_Ha"] < EIG and ss["unmatched"] == 0
    res["2_R_star_spread"] = ss
    # 3. FFT warning
    hits = []
    for d in (R, a.prod_dir):
        for f in sorted(glob.glob(os.path.join(d, "*.log")) + glob.glob(os.path.join(d, "*.abo*"))):
            if re.search(r"not compatible with symmetr", open(f, errors="ignore").read(), re.I):
                hits.append(f)
    res["3_fft_warning"] = dict(files_with_warning=hits, pass_=not hits)
    # 4. EVK block norms
    Rf = [p(f"r_ddk_{c}o_EVK.nc") for c in "xyz"]
    e4 = evk_cmp([p(f"a3refo_{i}_EVK.nc") for i in (1, 2, 3)], Rf, nbs, ops)
    e4["pass_"] = (e4["blocknorm_rel_nbs"] is not None and e4["blocknorm_rel_nbs"] <= EVK_REL and e4["unmatched"] == 0
                   and e4["eig_max_abs_diff_nbs"] <= EIG)
    res["4_evk_A3ref_vs_R"] = e4
    res["4_evk_reported"] = dict(
        A1ref_vs_R=evk_cmp(Rf, [p(f"a1refo_{i}_EVK.nc") for i in (1, 2, 3)], nbs, ops),
        A3prod_vs_A3ref=evk_cmp([p(f"a3o_{i}_EVK.nc") for i in (1, 2, 3)],
                                [p(f"a3refo_{i}_EVK.nc") for i in (1, 2, 3)], nbs, ops))
    # 5. optic vs R
    o5, ok5 = {}, True
    for t in ("A3ref", "A1ref", "A3prod_gsr"):
        o = cmp_routes.cmp_optic(argparse.Namespace(ref=p("optic_R.in"), test=p(f"optic_{t}.in")))
        json.dump(o, open(os.path.join(C, f"optic_{t}_vs_R.json"), "w"), indent=1, default=float)
        o5[t] = dict(verdict=o["verdict"], missing=o["missing"],
                     checks={k: [v["value"], v["limit"], v["pass_"]] for k, v in o["checks"].items()})
        ok5 &= o["verdict"] == "PASS"
    fb = {}
    for t in ("R", "A3ref", "A1ref", "A3prod_gsr"):
        nc = cmp_routes.outputs(p(f"optic_{t}.in")).get("OPTIC.nc")
        fb[t] = forbidden(nc) if nc else None
        ok5 &= fb[t] is not None and fb[t]["max_offdiag_rel"] is not None and fb[t]["max_offdiag_rel"] <= FORBID
    res["5_optic_vs_R"] = dict(pairs=o5, forbidden_components=fb, pass_=bool(ok5))
    # 6. GSR vs WFK as wfkfile
    res["6_A3prod_gsr_vs_wfk"] = identical(R, "optic_A3prod_gsr.in", "optic_A3prod_wfk.in")
    # verdict
    if not ss["pass_"]:
        v = "STOP_STARSPREAD"
    elif ok1 and res["3_fft_warning"]["pass_"] and e4["pass_"] and ok5 and res["6_A3prod_gsr_vs_wfk"]["pass_"]:
        v = "PASS"
    else:
        v = "FAIL"
    res["V4C_verdict"] = v
    json.dump(res, open(os.path.join(C, "V4C_VERDICT.json"), "w"), indent=1, default=float)
    print(f"V4-C verdict: {v} (bands <= {nbs}; {res['n_ops']} symmetry operations, all Cartesian-diagonal: "
          f"{res['all_ops_diagonal']})")
    print(f"  1 eigenvalues: C1 vs prod {c1['max_abs_diff']:.2e} Ha; R vs C1 direct {rc['direct_max']:.2e} "
          f"({rc['n_direct']} k) / via symmetry {rc['sym_max']:.2e} ({rc['n_sym']} k); A1_ref vs C1 direct "
          f"{a1['direct_max']:.2e} ({a1['n_direct']} k) / via symmetry {a1['sym_max']:.2e} ({a1['n_sym']} k) "
          f"-> {'ok' if ok1 else 'FAIL'}")
    print(f"  2 R star spread {ss['max_spread_Ha']:.2e} Ha ({ss['stars']} stars, sizes {ss['star_sizes']}) "
          f"-> {'ok' if ss['pass_'] else 'STOP'}")
    print(f"  3 FFT warning: {hits or 'none'}")
    print(f"  4 EVK A3_ref vs R block norms {e4['blocknorm_rel_nbs']}, eig {e4['eig_max_abs_diff_nbs']:.2e} "
          f"({e4['matched']} k) -> {'ok' if e4['pass_'] else 'FAIL'}; reported: A1_ref vs R "
          f"{res['4_evk_reported']['A1ref_vs_R']['blocknorm_rel_nbs']}, A3_prod vs A3_ref "
          f"{res['4_evk_reported']['A3prod_vs_A3ref']['blocknorm_rel_nbs']}")
    for t, o in o5.items():
        k, (val, lim, ok) = max(o["checks"].items(), key=lambda kv: kv[1][0] / kv[1][1])
        print(f"  5 optic {t} vs R: {o['verdict']} (worst {k} {val:.2e}, limit {lim:.0e})")
    print("  5 forbidden eps_23/13/12 (max rel): "
          + ", ".join(f"{t} {x['max_offdiag_rel']:.1e}" if x else f"{t} -" for t, x in fb.items()))
    print(f"  6 A3_prod GSR vs WFK identical: {res['6_A3prod_gsr_vs_wfk']['pass_']}")


if __name__ == "__main__":
    main()
