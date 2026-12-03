#!/usr/bin/env python3
"""Oriented-gas sums and local-field analysis (DESIGN.md sections 7-8; OD-6, OD-12, OD-13, TD-6, TD-7, TD-8; checks V4,
T9, T10). numpy + ASE + spglib (through cut_cluster_gen.Crystal); no PySCF.

Frame: every tensor is in the crystal Cartesian frame of the calculation cell (x || a, y in the a-b plane (|| b for
the orthorhombic and b-unique monoclinic cells), z = x cross y; system_info 'frame'). For SA_Cl this is the CIF's
Pbnb setting, not the standard Pccn axes.
Conventions: alpha_ij = d mu_i / d F_j; beta in the Taylor (T) convention mu = mu0 + alpha F + 1/2 beta F F, static,
Kleinman-symmetric (route A). Units a.u. unless stated; alpha -> A^3 (x 0.1481847096), SI (x 1.64877727436e-41
C^2 m^2 J^-1); beta -> esu (x 8.639418e-33), SI (x 3.2063613061e-53 C^3 m^3 J^-2).

Sums over the calculation cell (SA_NO3: the primitive C-centred cell, 2 cations): operation g_k maps the QM ion onto
ion k atom by atom (<= 0.02 A, minimum image); R_k = A^T W_k A^-T; alpha_k = R alpha R^T, beta_k,IJK = R_Ii R_Jj R_Kk
beta_ijk (polar tensors: improper operations with the full R). A_cat, A_an, B_cat, B_an. An ion on a site of order
> 1 (SO4 2-, 2-fold) is first symmetrised over its site group (TD-6; T9 reports the deviation).
Local fields (OD-12): LF-1 f = Q diag((eps_p + 2)/3) Q^T from the DFPT eps_inf (HSE NC-scissor rows; scissor-0 as
sensitivity); LF-2 eps_LL = (1 + (8 pi/3V) A)(1 - (4 pi/3V) A)^-1 (a.u., V in bohr^3, A = A_cat + A_an), always.
Static d (Boyd instantaneous chi(2), P(2) = eps0 chi(2) E E, d = chi(2)/2, matched to the T-convention beta):
  d_IJK [m/V] = (1/(4 eps0 V)) sum_abc f_Ia f_Jb f_Kc B_abc (SI); reported in pm/V for B_cat, B_an, B_cat + B_an.
chi(1)_OG = (1/V) sym(A f) (a.u.), eps_OG = 1 + 4 pi chi(1)_OG. Delta n = n_max - n_min of the principal n.
Group split of Delta n (TD-7): eps_LL with the anion alpha replaced by its isotropic part (cation share), and with
the cation alpha replaced (anion share); non-additivity = total - both shares.
A3 closure (polar salts): A_DFPT = (3V/4 pi)(eps - 1)(eps + 2)^-1; A_an,eff = A_DFPT - A_cat vs A_an (A1 anions).
Comparisons (information only): eps_LL vs DFPT eps_inf; d_OG vs the periodic static d (optic lowest frequency,
production analysis JSON 'chi2.static.d_pm_V', Re): cosine similarity of the Kleinman-symmetrised tensors, angle of
the vector parts v_I = T_IJJ, sqrt(<d_par^2>) (powder: (2 |K|^2 + 3 |v|^2)/35) relative to SA_NO3; d_OG vs the
Zyss-Oudar F = <u u u> (u = N(ammonium) -> S unit vector). SA_ClO4's periodic SHG is not band-converged (~19 %).

usage:
  og_analysis.py run --base /data/runs/pyscf_prod_20261126 --out og        (phase 4; needs phase 2 results)
  og_analysis.py selftest --base ... --json og/V4_selftest.json           (V4 i-iv, T10 maps; no results needed)
"""
import argparse, hashlib, itertools, json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cut_cluster_gen as ccg  # noqa: E402

AU2A3 = 0.1481847096
AU2SI_ALPHA = 1.64877727436e-41
AU2ESU_BETA = 8.639418e-33
AU2SI_BETA = 3.2063613061e-53
EPS0 = 8.8541878128e-12
BOHR_A = 0.529177210903
SALTS = ["SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4"]
POLAR = ["SA_NO3", "SA_H2PO4", "SA_ClO4"]
EPS_ROWS = {   # DESIGN.md 8 LF-1: HSE NC-scissor rows (headline) and scissor-0 rows (sensitivity); full precision text
    "SA_NO3": {"hse": ("SA_NO3/emacro_cart.txt", "hse", "results/summary.csv l.208"),
               "sciss0": ("SA_NO3/emacro_cart.txt", "sciss0", "results/summary.csv l.206")},
    "SA_H2PO4": {"hse": ("SA_H2PO4/hse_nc/emacro_cart.txt", "hse", "results/summary.csv l.210 (hse_nc)"),
                 "sciss0": ("SA_H2PO4/emacro_cart.txt", "sciss0", "results/summary.csv l.145")},
    "SA_ClO4": {"hse": ("SA_ClO4/emacro_cart.txt", "hse", "results/summary.csv l.178"),
                "sciss0": ("SA_ClO4/emacro_cart.txt", "sciss0", "results/summary.csv l.176")}}
VOIGT = {1: (0, 0), 2: (1, 1), 3: (2, 2), 4: (1, 2), 5: (0, 2), 6: (0, 1)}
# stated with every output (DESIGN.md 7-8: "Absolute pm/V values are shown with the convention stated"; HANDOVER: frame)
CONVENTIONS = {
    "frame": ccg.FRAME + "; SA_Cl: the CIF's Pbnb setting (a, b, c of the CIF), not the standard Pccn axes",
    "alpha": "alpha_ij = d mu_i / d F_j, static, a.u.; A^3 = a.u. x 0.1481847096; SI = a.u. x 1.64877727436e-41 "
             "C^2 m^2 J^-1",
    "beta": "T (Taylor) convention mu = mu0 + alpha F + 1/2 beta F F, static, Kleinman-symmetric (route A: 2n+1 incl. "
            "k_xc), a.u.; esu = a.u. x 8.639418e-33; SI = a.u. x 3.2063613061e-53 C^3 m^3 J^-2",
    "d": "static d_IJK [pm/V] = 1e12 (1/(4 eps0 V)) sum_abc f_Ia f_Jb f_Kc B_abc (SI); d = chi(2)/2, chi(2) in Boyd's "
         "instantaneous convention P(2) = eps0 chi(2) E E, matched to the T-convention beta; V = calculation-cell volume; "
         "absolute OG/periodic ratios depend on the optic chi(2) convention: compare ratios to SA_NO3",
    "local_fields": "LF-1 f = Q diag((eps_p + 2)/3) Q^T from the DFPT eps_inf (HSE NC-scissor rows; scissor-0 = "
                    "sensitivity); LF-2 eps_LL = (1 + (8 pi/3V) A)(1 - (4 pi/3V) A)^-1, a.u., V in bohr^3",
    "Delta_n": "n_max - n_min of the principal n = sqrt(eig(eps)); group split by isotropic replacement (TD-7)",
    "nature": "molecular / oriented-gas values, not periodic results"}


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


# ------------------------------------------------------------------------------------------------ tensor algebra
def rot2(R, a):
    return R @ a @ R.T


def rot3(R, b):
    return np.einsum("Ii,Jj,Kk,ijk->IJK", R, R, R, b)


def kleinman(T):
    return sum(np.transpose(T, p) for p in itertools.permutations(range(3))) / 6.0


def bvec(b):
    return (np.einsum("ijj->i", b) + np.einsum("jij->i", b) + np.einsum("jji->i", b)) / 3


def powder_par2(T):
    """<(e.T:ee)^2> over the unit sphere for the fully symmetric part K of T: (2|K|^2 + 3|v|^2)/35, v_i = K_ijj."""
    K = kleinman(T)
    v = np.einsum("ijj->i", K)
    return float((2 * (K ** 2).sum() + 3 * (v ** 2).sum()) / 35.0)


def powder_par2_numeric(T, n=200000):
    k = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * k / n)
    th = np.pi * (1 + 5 ** 0.5) * k
    e = np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]
    v = np.einsum("ijk,ni,nj,nk->n", T, e, e, e)
    return float((v ** 2).mean())


def cos_sim(a, b):
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    return None if na == 0 or nb == 0 else float((a * b).sum() / (na * nb))


def angle_deg(u, v):
    nu, nv = np.linalg.norm(u), np.linalg.norm(v)
    if nu == 0 or nv == 0:
        return None
    return float(np.degrees(np.arccos(np.clip(u @ v / (nu * nv), -1, 1))))


def lorentz_tensor(eps):
    w, Q = np.linalg.eigh(0.5 * (eps + eps.T))
    return Q @ np.diag((w + 2) / 3) @ Q.T


def eps_LL(A, V_b):
    I = np.eye(3)
    return (I + (8 * np.pi / (3 * V_b)) * A) @ np.linalg.inv(I - (4 * np.pi / (3 * V_b)) * A)


def A_from_eps(eps, V_b):
    I = np.eye(3)
    return (3 * V_b / (4 * np.pi)) * (eps - I) @ np.linalg.inv(eps + 2 * I)


def principal_n(eps):
    w, Q = np.linalg.eigh(0.5 * (eps + eps.T))
    n = np.sqrt(w)
    return n, Q, float(n.max() - n.min())


def d_static_pm_V(B_au, f, V_A3):
    """d_IJK (pm/V) = 1e12 (1/(4 eps0 V)) f_Ia f_Jb f_Kc B_abc, B in a.u. -> SI, V in A^3 -> m^3."""
    Bf = np.einsum("Ia,Jb,Kc,abc->IJK", f, f, f, B_au) * AU2SI_BETA
    return Bf / (4 * EPS0 * V_A3 * 1e-30) * 1e12


def alpha_units(a):
    w = np.linalg.eigvalsh(0.5 * (a + a.T))
    return {"tensor_au": a.tolist(), "iso_au": float(np.trace(a) / 3), "iso_A3": float(np.trace(a) / 3 * AU2A3),
            "iso_SI_C2m2_per_J": float(np.trace(a) / 3 * AU2SI_ALPHA), "principal_au": w.tolist(),
            "aniso_au": float(np.sqrt(((w[0] - w[1]) ** 2 + (w[1] - w[2]) ** 2 + (w[2] - w[0]) ** 2) / 2))}


def beta_units(b):
    v = bvec(b)
    nv = float(np.linalg.norm(v))
    return {"tensor_au": b.tolist(), "beta_vec_au": v.tolist(), "beta_vec_norm_au": nv,
            "beta_vec_norm_esu": nv * AU2ESU_BETA, "beta_vec_norm_SI_C3m3_per_J2": nv * AU2SI_BETA,
            "frobenius_au": float(np.linalg.norm(b))}


def point_group(maps):
    """Distinct Cartesian rotations of the space-group operations (the point group)."""
    out = []
    for rec in maps["all_R"]:
        if not any(np.abs(rec - R).max() < 1e-8 for R in out):
            out.append(rec)
    return out


def forbidden_part(T, G):
    """T minus its point-group average (rank 2 or 3): what the point group forbids."""
    rot = rot2 if T.ndim == 2 else rot3
    Tinv = sum(rot(R, T) for R in G) / len(G)
    return T - Tinv


# ------------------------------------------------------------------------------------------------ crystal helpers
def crystal_for(base, salt):
    d = os.path.join(base, "inputs", salt)
    return ccg.Crystal(salt, os.path.join(d, "relax_fixedcell.out"), os.path.join(d, "scf.in"))


def all_rotations(cr):
    _, Ws, _ = cr.symmetry_ops()
    return [cr.cart_rotation(W) for W in Ws]


def ct_axis(cr, ion):
    """u = unit(S - N(ammonium)) of a cation (unwrapped positions); N(ammonium) = the N with 3 H within 1.25 A."""
    g = cr.groups[ion]
    P = cr.pos[g]
    sym = [cr.sym[i] for i in g]
    S = [k for k, s in enumerate(sym) if s == "S"]
    Ns = [k for k, s in enumerate(sym) if s == "N" and
          sum(1 for j, t in enumerate(sym) if t == "H" and np.linalg.norm(P[j] - P[k]) < 1.25) == 3]
    assert len(S) == 1 and len(Ns) == 1, "cation N(ammonium)/S not identified"
    u = P[S[0]] - P[Ns[0]]
    return u / np.linalg.norm(u)


def sum_over_cell(cr, kind, alpha, beta):
    """Oriented-gas sums of the reference ion's tensors over every ion of `kind` in the cell (after site symmetry)."""
    m = cr.maps()
    hs = m["site_group"][kind]
    a_s = sum(rot2(h["R"], alpha) for h in hs) / len(hs)
    b_s = sum(rot3(h["R"], beta) for h in hs) / len(hs)
    T9 = {"site_group_order": len(hs),
          "alpha_dev_rel": float(np.linalg.norm(alpha - a_s) / np.linalg.norm(alpha)),
          "beta_dev_rel": float(np.linalg.norm(beta - b_s) / np.linalg.norm(beta)) if np.linalg.norm(beta) > 0 else None}
    A = np.zeros((3, 3))
    B = np.zeros((3, 3, 3))
    nk, rmsd, norms = 0, 0.0, 0.0
    for k, rec in m["ions"].items():
        if cr.kinds[k] != kind:
            continue
        A += rot2(rec["R"], a_s)
        B += rot3(rec["R"], b_s)
        nk += 1
        rmsd = max(rmsd, rec["rmsd_A"])
        norms += float(np.linalg.norm(b_s))
    return A, B, {"n_ions": nk, "max_map_rmsd_A": rmsd, "sum_beta_norms_au": norms, "T9": T9,
                  "alpha_symmetrised": a_s, "beta_symmetrised": b_s}


# ------------------------------------------------------------------------------------------------ inputs
def read_emacro(path, label):
    """emacro_cart block '== <label>' of an ncdump text (9 numbers between 'emacro_cart =' and ';')."""
    blk = open(path).read().split(f"== {label}")[1]
    seg = blk.split("emacro_cart =")[1].split(";")[0]
    E = np.array([float(x) for x in seg.replace(",", " ").split()]).reshape(3, 3)
    return 0.5 * (E + E.T), float(np.abs(E - E.T).max())


def periodic_static_d(path):
    r = json.load(open(path))["results"][0]
    d = np.zeros((3, 3, 3))
    for k, v in r["chi2"]["static"]["d_pm_V"].items():
        i = int(k[1]) - 1
        j, l = VOIGT[int(k[2])]
        d[i, j, l] = d[i, l, j] = v[0]
    return d, {"E_eV": r["chi2"]["static"]["E_eV"], "route": r["chi2"].get("route"),
               "chi_scale": r["chi2"].get("chi_scale"), "frame": r["frame"]["definition"]
               if isinstance(r["frame"], dict) else r["frame"]}


def load_run(path):
    r = json.load(open(path))
    al = np.array(r["cpks"]["alpha_pkg"]["tensor_au"])
    be = np.array(r["cpks"]["beta_A"]["tensor_au"])
    return r, 0.5 * (al + al.T), be


# ------------------------------------------------------------------------------------------------ per salt
def analyse_salt(base, salt, runs_dir, eps_dir, optic_dir, sd):
    cr = crystal_for(base, salt)
    m = cr.maps()
    G = point_group({"all_R": all_rotations(cr)})
    V_A3 = float(abs(np.linalg.det(cr.cell)))
    V_b = V_A3 / BOHR_A ** 3
    out = {"salt": salt, "frame": ccg.FRAME, "conventions": CONVENTIONS, "cell_volume_A3": V_A3,
           "spacegroup_spglib": m["spacegroup"],
           "point_group_order": len(G), "n_ops": m["n_ops"], "sources": {}}
    tens = {}
    for tag, rid in (("cation", "P1"), ("anion", "A1"), ("cation_bare", "P5"), ("anion_bare", "A4"),
                     ("cation_C1", "P4"), ("cation_E0", "P3"), ("anion_C1", "A3L")):
        p = os.path.join(runs_dir, salt, rid, "results.json")
        if not os.path.exists(p):
            continue
        r, al, be = load_run(p)
        kind = "cation" if tag.startswith("cation") else "anion"
        cl = json.load(open(r["meta"]["cluster"]["path"])) if os.path.exists(r["meta"]["cluster"]["path"]) else None
        if cl is not None:      # the tensors must belong to the reference ion, in its atom order (T10 precondition)
            ref = cr.groups[cr.ref[kind]]
            assert cl["qm"]["atoms_0based"] == list(ref), f"{p}: QM atoms are not the reference {kind}"
            assert np.abs(np.array(cl["qm"]["positions_A"]) - cr.pos[ref]).max() < 1e-6, f"{p}: QM positions differ"
        tens[tag] = (al, be)
        out["sources"][tag] = {"path": p, "md5": md5(p), "run": rid, "label": r["meta"].get("label"),
                               "uniform_field_au": r.get("uniform_field_au"),
                               "embed": r["meta"]["args"]["embed"], "basis": r["meta"]["args"]["basis"],
                               "xc": r["meta"]["args"]["xc"]}
    if "cation" not in tens or "anion" not in tens:
        raise SystemExit(f"{salt}: production P1/A1 results missing")
    # per-ion tensors, CT axis
    u = ct_axis(cr, cr.ref["cation"])
    al_c, be_c = tens["cation"]
    ions = {}
    for tag, (al, be) in tens.items():
        rec = {"alpha": alpha_units(al), "beta": beta_units(be)}
        if tag.startswith("cation"):
            rec["beta_uuu_au"] = float(np.einsum("ijk,i,j,k->", be, u, u, u))
            rec["angle_beta_vec_to_u_deg"] = angle_deg(bvec(be), u)
        ions[tag] = rec
    out["ions"] = ions
    out["ct_axis_u"] = u.tolist()
    # sums
    A_cat, B_cat, ic = sum_over_cell(cr, "cation", *tens["cation"])
    A_an, B_an, ia = sum_over_cell(cr, "anion", *tens["anion"])
    A = A_cat + A_an
    B = B_cat + B_an
    out["T9_site_symmetry"] = {"cation": ic["T9"], "anion": ia["T9"]}
    out["sums"] = {"n_cations": ic["n_ions"], "n_anions": ia["n_ions"], "A_cat_au": A_cat.tolist(),
                   "A_an_au": A_an.tolist(), "A_au": A.tolist(), "B_cat_au": B_cat.tolist(), "B_an_au": B_an.tolist(),
                   "B_au": B.tolist()}
    # T10
    fb = {k: float(np.abs(forbidden_part(T, G)).max() / max(np.abs(T).max(), 1e-300))
          for k, T in (("A_cat", A_cat), ("A_an", A_an), ("B_cat", B_cat), ("B_an", B_an))}
    T10 = {"max_map_rmsd_A": max(ic["max_map_rmsd_A"], ia["max_map_rmsd_A"]), "forbidden_rel": fb}
    T10["pass"] = bool(T10["max_map_rmsd_A"] <= 0.02 and all(v <= 1e-10 for v in fb.values()))
    if salt in ("SA_Cl", "SA_SO4"):
        T10["centrosymmetric_B_over_sum_norms"] = float(np.abs(B).max() / max(ic["sum_beta_norms_au"]
                                                                           + ia["sum_beta_norms_au"], 1e-300))
        T10["pass"] = T10["pass"] and T10["centrosymmetric_B_over_sum_norms"] <= 1e-10
    out["T10"] = T10
    # LF-2 (always)
    eLL = eps_LL(A, V_b)
    nLL, QLL, dnLL = principal_n(eLL)
    iso = lambda X: np.trace(X) / 3 * np.eye(3)
    dn_cat = principal_n(eps_LL(A_cat + iso(A_an), V_b))[2]
    dn_an = principal_n(eps_LL(iso(A_cat) + A_an, V_b))[2]
    out["LF2"] = {"eps_LL": eLL.tolist(), "n_principal": nLL.tolist(), "axes_columns": QLL.tolist(),
                  "Delta_n": dnLL, "Delta_n_share_cation": dn_cat, "Delta_n_share_anion": dn_an,
                  "Delta_n_nonadditivity": dnLL - dn_cat - dn_an}
    fLL = lorentz_tensor(eLL)
    out["LF2"]["d_pm_V"] = {"cation": d_static_pm_V(B_cat, fLL, V_A3).tolist(),
                            "anion": d_static_pm_V(B_an, fLL, V_A3).tolist(),
                            "total": d_static_pm_V(B, fLL, V_A3).tolist()}
    # LF-1 (polar salts with DFPT eps)
    if salt in EPS_ROWS:
        out["LF1"] = {}
        for lab, (rel, blk, row) in EPS_ROWS[salt].items():
            p = os.path.join(eps_dir, rel)
            E, asym = read_emacro(p, blk)
            f = lorentz_tensor(E)
            nE, QE, dnE = principal_n(E)
            chi = A @ f / V_b
            eOG = np.eye(3) + 4 * np.pi * 0.5 * (chi + chi.T)
            nOG, _, dnOG = principal_n(eOG)
            A_dfpt = A_from_eps(E, V_b)
            A_an_eff = A_dfpt - A_cat
            rec = {"source": {"path": p, "md5": md5(p), "block": blk, "summary_row": row, "asym_max": asym},
                   "eps_dfpt": E.tolist(), "n_dfpt": nE.tolist(), "Delta_n_dfpt": dnE, "f_lorentz": f.tolist(),
                   "d_pm_V": {"cation": d_static_pm_V(B_cat, f, V_A3).tolist(),
                              "anion": d_static_pm_V(B_an, f, V_A3).tolist(),
                              "total": d_static_pm_V(B, f, V_A3).tolist()},
                   "eps_OG": eOG.tolist(), "n_OG": nOG.tolist(), "Delta_n_OG": dnOG,
                   "A3_closure": {"A_DFPT_au": A_dfpt.tolist(), "A_an_eff_au": A_an_eff.tolist(),
                                  "A_an_PySCF_au": A_an.tolist(),
                                  "iso_A_an_eff_au": float(np.trace(A_an_eff) / 3),
                                  "iso_A_an_PySCF_au": float(np.trace(A_an) / 3),
                                  "rel_diff_iso": float((np.trace(A_an) - np.trace(A_an_eff)) / np.trace(A_an_eff)),
                                  "roundtrip_max_abs": float(np.abs(eps_LL(A_dfpt, V_b) - E).max())},
                   "eps_LL_vs_dfpt": {"principal_LL": nLL.tolist(), "principal_dfpt": nE.tolist(),
                                      "axis_angles_deg": [float(np.degrees(np.arccos(min(1.0, abs(QLL[:, i] @ QE[:, i])))))
                                                          for i in range(3)],
                                      "note": "principal axes paired by ascending eigenvalue"}}
            out["LF1"][lab] = rec
    # comparisons with the periodic static d (polar salts)
    dOG = (out["LF1"]["hse"]["d_pm_V"]["total"] if "LF1" in out else out["LF2"]["d_pm_V"]["total"])
    dOG = np.array(dOG)
    cmp_ = {"d_OG_used": "LF1 hse total" if "LF1" in out else "LF2 total",
            "powder_rms_d_par_OG_pm_V": math.sqrt(powder_par2(dOG))}
    if salt in POLAR:
        p = os.path.join(optic_dir, f"{salt}_optic_hse_analysis.json")
        dP, info = periodic_static_d(p)
        K1, K2 = kleinman(dOG), kleinman(dP)
        cmp_.update({"periodic_source": {"path": p, "md5": md5(p), **info},
                     "cos_sim_kleinman": cos_sim(K1, K2),
                     "angle_vector_parts_deg": angle_deg(np.einsum("ijj->i", K1), np.einsum("ijj->i", K2)),
                     "powder_rms_d_par_periodic_pm_V": math.sqrt(powder_par2(dP))})
        if salt == "SA_ClO4":
            cmp_["note"] = "periodic SHG of SA_ClO4 is not band-converged (2024-band runs; ~19 % band uncertainty)"
    us = [ct_axis(cr, k) for k in range(len(cr.groups)) if cr.kinds[k] == "cation"]
    F = sum(np.einsum("i,j,k->ijk", x, x, x) for x in us) / len(us)
    cmp_["zyss_oudar_F_norm"] = float(np.linalg.norm(F))
    cmp_["cos_sim_dOG_F"] = cos_sim(kleinman(dOG), F)
    if sd is not None and salt in sd["systems"]:
        cmp_["F_norm_struct_descriptors"] = sd["systems"][salt].get("oriented_gas", {}).get("F_norm")
    out["comparisons"] = cmp_
    return out


def run(a):
    base = a.base
    runs = os.path.join(base, "runs")
    eps_dir = os.path.join(base, "inputs", "eps")
    optic_dir = os.path.join(base, "inputs", "optic")
    sdp = os.path.join(base, "inputs", "struct_descriptors.json")
    sd = json.load(open(sdp)) if os.path.exists(sdp) else None
    os.makedirs(a.out, exist_ok=True)
    summary = {"frame": ccg.FRAME, "conventions": CONVENTIONS, "salts": {},
               "script": {"path": os.path.abspath(__file__), "md5": md5(__file__)}}
    ok = True
    for s in SALTS:
        r = analyse_salt(base, s, runs, eps_dir, optic_dir, sd)
        json.dump(r, open(os.path.join(a.out, f"{s}.json"), "w"), indent=1)
        ok = ok and r["T10"]["pass"]
        summary["salts"][s] = {"T10_pass": r["T10"]["pass"], "Delta_n_LL": r["LF2"]["Delta_n"],
                               "rms_d_par_OG_pm_V": r["comparisons"]["powder_rms_d_par_OG_pm_V"],
                               "rms_d_par_periodic_pm_V": r["comparisons"].get("powder_rms_d_par_periodic_pm_V")}
    ref = summary["salts"]["SA_NO3"]
    for s, v in summary["salts"].items():
        v["rms_d_par_OG_rel_SA_NO3"] = v["rms_d_par_OG_pm_V"] / ref["rms_d_par_OG_pm_V"]
        if v["rms_d_par_periodic_pm_V"] is not None:
            v["rms_d_par_periodic_rel_SA_NO3"] = v["rms_d_par_periodic_pm_V"] / ref["rms_d_par_periodic_pm_V"]
    summary["T10_all_pass"] = ok
    json.dump(summary, open(os.path.join(a.out, "og_summary.json"), "w"), indent=1)
    print(json.dumps(summary, indent=1))
    print("OG_DONE T10", "PASS" if ok else "FAIL")
    return 0 if ok else 3


# ------------------------------------------------------------------------------------------------ V4 self-test
def selftest(a):
    rng = np.random.default_rng(20261126)
    res = {"V4": {}, "pass": True}
    sdp = os.path.join(a.base, "inputs", "struct_descriptors.json")
    sd = json.load(open(sdp)) if os.path.exists(sdp) else None
    for s in SALTS:
        cr = crystal_for(a.base, s)
        m = cr.maps()
        G = point_group({"all_R": all_rotations(cr)})
        rec = {"spacegroup": m["spacegroup"], "point_group_order": len(G),
               "max_map_rmsd_A": max(r["rmsd_A"] for r in m["ions"].values()),
               "site_group_order": {k: len(v) for k, v in m["site_group"].items()},
               "max_R_orth_err": m["max_R_orth_err"]}
        # (i) synthetic 1D beta = b u u u per cation
        b = 100.0
        u = ct_axis(cr, cr.ref["cation"])
        beta1 = b * np.einsum("i,j,k->ijk", u, u, u)
        _, Bc, info = sum_over_cell(cr, "cation", np.eye(3), beta1)
        us = [ct_axis(cr, k) for k in range(len(cr.groups)) if cr.kinds[k] == "cation"]
        F = sum(np.einsum("i,j,k->ijk", x, x, x) for x in us) / len(us)
        ref_ = len(us) * b * F
        scale = max(np.abs(ref_).max(), b)
        rec["i_synthetic_1D_max_abs_diff_rel"] = float(np.abs(Bc - ref_).max() / scale)
        rec["i_F_norm_here"] = float(np.linalg.norm(F))
        if sd is not None and s in sd["systems"]:
            fn = sd["systems"][s].get("oriented_gas", {}).get("F_norm")
            rec["i_F_norm_struct_descriptors"] = fn
            rec["i_F_norm_diff"] = None if fn is None else abs(fn - float(np.linalg.norm(F)))
        # DESIGN V4(i): F is the struct_descriptors tensor, to 1e-10; its JSON keeps u to 5 decimals only, so the
        # full-precision quantity it holds, F_norm, is gated (verifier, 26 Nov)
        ok_i = rec["i_synthetic_1D_max_abs_diff_rel"] <= 1e-10 and \
            (rec.get("i_F_norm_diff") is not None and rec["i_F_norm_diff"] <= 1e-10)
        # (ii) forbidden components for random tensors (ion site symmetry applied)
        al = rng.normal(size=(3, 3))
        al = al @ al.T + 50 * np.eye(3)
        be = kleinman(rng.normal(size=(3, 3, 3)) * 50)
        worst = 0.0
        sums = {}
        for kind in ("cation", "anion"):
            A_, B_, inf_ = sum_over_cell(cr, kind, al, be)
            sums[kind] = (A_, B_, inf_)
            for T in (A_, B_):
                if np.abs(T).max() > 0:
                    worst = max(worst, float(np.abs(forbidden_part(T, G)).max() / np.abs(T).max()))
        rec["ii_forbidden_max_rel"] = worst
        ok_ii = worst <= 1e-10
        # (iii) centrosymmetric salts: B sums vanish
        ok_iii = True
        if s in ("SA_Cl", "SA_SO4"):
            tot = sum(np.abs(sums[k][1]).max() for k in sums)
            norms = sum(sums[k][2]["sum_beta_norms_au"] for k in sums)
            rec["iii_B_over_sum_norms"] = float(tot / norms)
            ok_iii = rec["iii_B_over_sum_norms"] <= 1e-10
        # (iv) A3 inversion round trip and LL consistency
        ok_iv = True
        if s in EPS_ROWS:
            V_b = abs(np.linalg.det(cr.cell)) / BOHR_A ** 3
            rt = []
            for lab, (rel, blk, row) in EPS_ROWS[s].items():
                E, _ = read_emacro(os.path.join(a.base, "inputs", "eps", rel), blk)
                Ad = A_from_eps(E, V_b)
                rt.append(float(np.abs(eps_LL(Ad, V_b) - E).max()))
                fl = lorentz_tensor(E)
                eog = np.eye(3) + 4 * np.pi * (Ad @ fl) / V_b
                rt.append(float(np.abs(0.5 * (eog + eog.T) - E).max()))
            rec["iv_roundtrip_max_abs"] = max(rt)
            ok_iv = rec["iv_roundtrip_max_abs"] <= 1e-10
        rec["pass"] = bool(ok_i and ok_ii and ok_iii and ok_iv and rec["max_map_rmsd_A"] <= 0.02)
        res["V4"][s] = rec
        res["pass"] = res["pass"] and rec["pass"]
    # powder formula vs quadrature
    T = kleinman(rng.normal(size=(3, 3, 3)))
    res["powder_formula_vs_numeric_rel"] = abs(powder_par2(T) - powder_par2_numeric(T)) / powder_par2(T)
    u = np.array([0.3, -0.5, 0.8])
    u /= np.linalg.norm(u)
    res["powder_single_1D_unit_times_7"] = 7 * powder_par2(np.einsum("i,j,k->ijk", u, u, u))
    res["pass"] = bool(res["pass"] and res["powder_formula_vs_numeric_rel"] < 1e-6
                       and abs(res["powder_single_1D_unit_times_7"] - 1) < 1e-12)
    os.makedirs(os.path.dirname(os.path.abspath(a.json)), exist_ok=True)
    json.dump(res, open(a.json, "w"), indent=1)
    print(json.dumps({s: {k: v for k, v in r.items() if k != "site_group_order"} for s, r in res["V4"].items()},
                     indent=1))
    print("V4", "PASS" if res["pass"] else "FAIL")
    return 0 if res["pass"] else 1


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    r = sp.add_parser("run")
    r.add_argument("--base", required=True)
    r.add_argument("--out", required=True)
    t = sp.add_parser("selftest")
    t.add_argument("--base", required=True)
    t.add_argument("--json", required=True)
    a = ap.parse_args()
    sys.exit(run(a) if a.cmd == "run" else selftest(a))


if __name__ == "__main__":
    main()
