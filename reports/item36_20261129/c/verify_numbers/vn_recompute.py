#!/usr/bin/env python3
"""Independent numeric verification of the item-3.6 candidate rows (verifier, 30 Nov 2026).
Reads the RAW optic text outputs (ChiTotRe/ChiTotIm, linopt) of O1/O2/O3, production SA_NO3, KDP_a, KDP_b;
own parsing/interpolation; imports only scripts/optics_tools.py (powder, tensor) and, for the PM rows,
validation/optic1083/s18/san_phase_matched.py (crystal/fib_integrals/meridian/summary/ratio).
Writes one JSON with every recomputed number. Frame: calculation frame x||a, y||b, z = x cross y (Cc, point group m)
for SA_NO3; KDP_a Fdd2 frame x||a_o, y||b_o, z||c; KDP_b calc frame (= tetragonal)."""
import glob, importlib.util, json, math, os, re, sys
import numpy as np

IN = sys.argv[1]
OUT = sys.argv[2]
DO_PM = len(sys.argv) > 3 and sys.argv[3] == "pm"
HC = 1239.84198
HA_EV = 27.211386245988
A8 = IN + "/root/sulfa-nlo-archive/skdt/s8/item36/final/item36/SA_NO3/optb88_ar1083"
P = IN + "/root/sulfa-nlo-archive/skdt/s1/ar1083/SA_NO3/production_ar1083"
KA = IN + "/root/sulfa-nlo-archive/piserver/ar1083/KDP_a_Fdd2/production_ar1083"
KB = IN + "/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083"
REPO = IN + "/root/workspace/R012_sulfa-nlo"


def load_mod(name, path):
    sp = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(m)
    return m


ot = load_mod("optics_tools", REPO + "/scripts/optics_tools.py")
VO = {(0, 0): 1, (1, 1): 2, (2, 2): 3, (1, 2): 4, (2, 1): 4, (0, 2): 5, (2, 0): 5, (0, 1): 6, (1, 0): 6}


def read_cols(path):
    head, rows = [], []
    for l in open(path):
        if l.lstrip().startswith("#"):
            head.append(l)
        elif l.strip():
            rows.append([float(x) for x in l.split()])
    a = np.array(rows)
    assert np.isfinite(a).all(), path
    return head, a


def chi_file(path):
    head, a = read_cols(path)
    m = re.search(r"component:\s*(\d)\s+(\d)\s+(\d)", "".join(head))
    comp = tuple(int(x) - 1 for x in m.groups())
    sc = float(re.search(r"scissors shift:\s*([0-9.E+-]+)", "".join(head)).group(1))
    big = np.abs(a[:, 1]) > 1e-3 * np.abs(a[:, 1]).max()
    ratio_dev = float(np.abs(a[big, 2] / a[big, 1] / (4 * math.pi / 0.3) - 1).max())
    return comp, a[:, 0], a[:, 2], sc, ratio_dev


def lin_file(path):
    txt = open(path).read().splitlines()
    comp = tuple(int(x) - 1 for x in re.search(r"component:\s*(\d)\s+(\d)", "\n".join(txt[:3])).groups())
    blocks, cur = {}, None
    for l in txt:
        s = l.strip()
        if s.startswith("#"):
            mm = re.match(r"#\s*Energy\(eV\)\s+(.*)$", s)
            if mm:
                cur = mm.group(1).split("  ")[0].strip()
                blocks[cur] = []
            continue
        if s and cur:
            blocks[cur].append([float(x) for x in s.split()[:2]])
    re_ = np.array(blocks["Re(eps(w))"])
    im_ = np.array(blocks["Im(eps(w))"])
    assert np.isfinite(re_).all() and np.isfinite(im_).all(), path
    return comp, re_[:, 0], re_[:, 1], im_[:, 1]


def run(d, stem, chi_glob=None, lin_glob=None):
    out = dict(chi={}, lin={}, scissor=set(), ratio_dev=0.0)
    for f in sorted(glob.glob(os.path.join(d, chi_glob or f"{stem}_[0-9][0-9][0-9][0-9]_*-ChiTotRe.out"))):
        comp, E, re_pm, sc, rd = chi_file(f)
        compi, Ei, im_pm, sci, rdi = chi_file(f.replace("ChiTotRe", "ChiTotIm"))
        assert comp == compi and np.allclose(E, Ei)
        out["chi"][comp] = (E, 0.5 * (re_pm + 1j * im_pm))      # (R+AR)/2 route, chi_scale 0.5 (pm/V)
        out["scissor"].add(sc)
        out["ratio_dev"] = max(out["ratio_dev"], rd, rdi)
    for f in sorted(glob.glob(os.path.join(d, lin_glob or f"{stem}_[0-9][0-9][0-9][0-9]_[0-9][0-9][0-9][0-9]-linopt.out"))):
        comp, E, re_, im_ = lin_file(f)
        out["lin"][tuple(sorted(comp))] = (E, re_, im_)
    out["scissor"] = sorted(out["scissor"])
    return out


def dvals(r, e0=None):
    """d_il (complex, pm/V) at energy e0 (None: first grid point)"""
    d = {}
    for (i, j, k), (E, chi) in r["chi"].items():
        if e0 is None:
            v = chi[0]
        else:
            v = np.interp(e0, E, chi.real) + 1j * np.interp(e0, E, chi.imag)
        d[f"d{i + 1}{VO[(j, k)]}"] = v / 2
    return d


def dtensor(d, part="re"):
    T = np.zeros((3, 3, 3))
    inv = {1: (0, 0), 2: (1, 1), 3: (2, 2), 4: (1, 2), 5: (0, 2), 6: (0, 1)}
    for k, v in d.items():
        i = int(k[1]) - 1
        j, l = inv[int(k[2])]
        x = v.real if part == "re" else v.imag
        T[i, j, l] = T[i, l, j] = x
    return T


def eps_at(r, e0=None):
    M = np.zeros((3, 3))
    for (i, j), (E, re_, im_) in r["lin"].items():
        v = re_[0] if e0 is None else np.interp(e0, E, re_)
        M[i, j] = M[j, i] = v
    return M


def lin_E0(r):
    return min(float(v[0][0]) for v in r["lin"].values())


def principal(M):
    w, V = np.linalg.eigh(M)
    n = np.sqrt(w)
    return n, V


ORDER = ["d11", "d12", "d13", "d15", "d24", "d26", "d31", "d32", "d33", "d35"]
E1064, E1550, E532, E546 = HC / 1064, HC / 1550, HC / 532, HC / 546
runs = {
    "O1": run(A8 + "/optic_hse", "optic_hse"),
    "O2": run(A8 + "/optic_hse_prodsc", "optic_hse_prodsc"),
    "O3": run(A8 + "/optic_hse_nbs462", "optic_hse_nbs462"),
    "PROD": run(P, "optic_hse"),
    "PROD462": run(P, "optic_hse_nbs462"),
    "KDP_a": run(KA, "optic_hse"),
    "KDP_b": run(KB, "optic_hse", chi_glob="optic_hse_shg[0-9][0-9][0-9]_*-ChiTotRe.out",
                 lin_glob="optic_hse_lin[0-9][0-9]_*-linopt.out"),
}
R = dict(meta=dict(HC=HC, E1064=E1064, E1550=E1550, E532=E532, E546=E546), runs={})
for name, r in runs.items():
    rec = dict(scissor=r["scissor"], ratio_dev=r["ratio_dev"], n_chi=len(r["chi"]), n_lin=len(r["lin"]),
               chi_E0=float(min(v[0][0] for v in r["chi"].values())), lin_E0=lin_E0(r) if r["lin"] else None)
    for key, e0 in (("1064", E1064), ("1550", E1550), ("static", None)):
        d = dvals(r, e0)
        mx = max(d.items(), key=lambda kv: abs(kv[1]))
        rec[f"d_{key}"] = {k: [v.real, v.imag] for k, v in d.items()}
        rec[f"maxabs_{key}"] = [abs(mx[1]), mx[0]]
        par, perp = ot.powder(dtensor(d, "re"))
        pim, _ = ot.powder(dtensor(d, "im"))
        rec[f"powder_{key}"] = dict(par=par, perp=perp, par_im=pim)
    # Kleinman at lowest omega, Re chi
    low = {c: v[1][0].real for c, v in r["chi"].items()}
    kl = {}
    for a, b in (("xxz", "zxx"), ("xyy", "yxy"), ("yyz", "zyy"), ("xzz", "zxz")):
        def cidx(s):
            i, j, k = ("xyz".index(ch) for ch in s)
            return (i, min(j, k), max(j, k))
        ca, cb = cidx(a), cidx(b)
        if ca in low and cb in low:
            v = [low[ca], low[cb]]
            kl[f"{a}/{b}"] = dict(re_chi=v, spread=(max(v) - min(v)) / max(abs(x) for x in v))
    rec["kleinman"] = kl
    if r["lin"]:
        rec["lin"] = {}
        for key, e0 in (("532", E532), ("546", E546), ("1064", E1064), ("1550", E1550), ("static", None)):
            M = eps_at(r, e0)
            n, V = principal(M)
            cuts = sorted([n[2] - n[1], n[1] - n[0], n[2] - n[0]])
            tvz = (1 / n[0] ** 2 - 1 / n[1] ** 2) / (1 / n[1] ** 2 - 1 / n[2] ** 2)
            rec["lin"][key] = dict(eps=M.tolist(), n=n.tolist(), dn=float(n[2] - n[0]), cuts=cuts,
                                   axes_cols=V.tolist(), Vz_deg=math.degrees(math.atan(math.sqrt(tvz))))
    R["runs"][name] = rec

# KDP references
ka = R["runs"]["KDP_a"]; kb = R["runs"]["KDP_b"]
for key in ("1064", "1550", "static"):
    dka = ka[f"d_{key}"]
    ka[f"d36_t_{key}"] = (dka["d31"][0] - dka["d32"][0]) / 2        # mm2 relation (structures/ordered/README.md)
    kb[f"d36_{key}"] = kb[f"d_{key}"]["d36"][0]

# derived numbers for the candidate rows
D = {}
O1, O2, O3, PR, PR462 = (R["runs"][k] for k in ("O1", "O2", "O3", "PROD", "PROD462"))


def pct(a, b):
    return (a / b - 1) * 100


for key in ("1064", "1550", "static"):
    D[f"Re_d_{key}"] = {k: O1[f"d_{key}"][k][0] for k in ORDER}
    D[f"Re_d_{key}_O2"] = {k: O2[f"d_{key}"][k][0] for k in ORDER}
    D[f"Re_d_{key}_PROD"] = {k: PR[f"d_{key}"][k][0] for k in ORDER}
    D[f"dgeom_Re_d_{key}_O1"] = {k: pct(O1[f"d_{key}"][k][0], PR[f"d_{key}"][k][0]) for k in ORDER}
    D[f"dgeom_Re_d_{key}_O2"] = {k: pct(O2[f"d_{key}"][k][0], PR[f"d_{key}"][k][0]) for k in ORDER}
    for nm, X in (("O1", O1), ("O2", O2), ("O3", O3), ("PROD", PR), ("PROD462", PR462)):
        D[f"maxabs_{key}_{nm}"] = X[f"maxabs_{key}"]
    D[f"dgeom_maxabs_{key}_O1"] = pct(O1[f"maxabs_{key}"][0], PR[f"maxabs_{key}"][0])
    D[f"dgeom_maxabs_{key}_O2"] = pct(O2[f"maxabs_{key}"][0], PR[f"maxabs_{key}"][0])
    D[f"nbscan_{key}"] = pct(O1[f"maxabs_{key}"][0], O3[f"maxabs_{key}"][0])
    D[f"nbscan_{key}_PROD"] = pct(PR[f"maxabs_{key}"][0], PR462[f"maxabs_{key}"][0])
    D[f"dgeom_maxabs_{key}_nbs462"] = pct(O3[f"maxabs_{key}"][0], PR462[f"maxabs_{key}"][0])
    for nm, X in (("O1", O1), ("O2", O2), ("PROD", PR), ("O3", O3)):
        pa = X[f"powder_{key}"]
        D[f"powder_KDPa_{key}_{nm}"] = pa["par"] / ka[f"powder_{key}"]["par"]
        D[f"powder_KDPb_{key}_{nm}"] = pa["par"] / kb[f"powder_{key}"]["par"]
        D[f"powder_KDPa_{key}_{nm}_withIm"] = (pa["par"] + pa["par_im"]) / (ka[f"powder_{key}"]["par"] + ka[f"powder_{key}"]["par_im"])
        D[f"powder_KDPb_{key}_{nm}_withIm"] = (pa["par"] + pa["par_im"]) / (kb[f"powder_{key}"]["par"] + kb[f"powder_{key}"]["par_im"])
        D[f"powder_KDPa_{key}_{nm}_perp"] = pa["perp"] / ka[f"powder_{key}"]["perp"]
        D[f"powder_KDPb_{key}_{nm}_perp"] = pa["perp"] / kb[f"powder_{key}"]["perp"]
        D[f"maxd_over_d36a_{key}_{nm}"] = X[f"maxabs_{key}"][0] / ka[f"d36_t_{key}"]
        D[f"maxd_over_d36b_{key}_{nm}"] = X[f"maxabs_{key}"][0] / kb[f"d36_{key}"]
    D[f"dgeom_powder_{key}_O1"] = pct(O1[f"powder_{key}"]["par"], PR[f"powder_{key}"]["par"])
    D[f"dgeom_powder_{key}_O2"] = pct(O2[f"powder_{key}"]["par"], PR[f"powder_{key}"]["par"])
for nm, X in (("O1", O1), ("O2", O2), ("O3", O3), ("PROD", PR)):
    D[f"kleinman_{nm}"] = {k: v["spread"] * 100 for k, v in X["kleinman"].items()}
    D[f"kleinman_max_{nm}"] = max(v["spread"] * 100 for v in X["kleinman"].values())
    D[f"kleinman_vals_{nm}"] = {k: v["re_chi"] for k, v in X["kleinman"].items()}
D["dgeom_kleinman_O1"] = pct(D["kleinman_max_O1"], D["kleinman_max_PROD"])
D["dgeom_kleinman_O2"] = pct(D["kleinman_max_O2"], D["kleinman_max_PROD"])
for key in ("532", "546", "1064", "1550", "static"):
    for nm, X in (("O1", O1), ("O2", O2), ("PROD", PR)):
        D[f"dn_{key}_{nm}"] = X["lin"][key]["dn"]
        D[f"n_{key}_{nm}"] = X["lin"][key]["n"]
    D[f"dgeom_dn_{key}_O1"] = pct(O1["lin"][key]["dn"], PR["lin"][key]["dn"])
    D[f"dgeom_dn_{key}_O2"] = pct(O2["lin"][key]["dn"], PR["lin"][key]["dn"])
for nm, X in (("O1", O1), ("O2", O2), ("PROD", PR)):
    D[f"cuts546_{nm}"] = X["lin"]["546"]["cuts"]
    D[f"Vz546_{nm}"] = X["lin"]["546"]["Vz_deg"]
    D[f"axes546_{nm}"] = X["lin"]["546"]["axes_cols"]
for o in ("O1", "O2"):
    D[f"dgeom_span546_{o}"] = [pct(D[f"cuts546_{o}"][0], D["cuts546_PROD"][0]),
                               pct(D[f"cuts546_{o}"][2], D["cuts546_PROD"][2])]
D["q2_window_O1"] = [0.7 * D["cuts546_O1"][0], 1.3 * D["cuts546_O1"][2]]

# gaps / scissor
qe = open(REPO + "/conv/optb88/SA_NO3/scissor/nc_hse/hse_nc_e90.out").read()
lv = re.findall(r"highest occupied, lowest unoccupied level \(ev\):\s+(\S+)\s+(\S+)", qe)
pbe = float(lv[0][1]) - float(lv[0][0])
hse = float(lv[-1][1]) - float(lv[-1][0])
ev = re.findall(r"-?\d+\.\d+(?:[eE][-+]?\d+)?", open(REPO + "/conv/optb88/SA_NO3/scissor/delta_nc/gamma_pbeo_GSR_eigenvalues.txt").read().split("eigenvalues =")[1])
ev = np.array([float(x) for x in ev])
ab_gap = (ev[84] - ev[83]) * HA_EV
D["gaps"] = dict(qe_levels_first=lv[0], qe_levels_last=lv[-1], n_level_lines=len(lv), pbe=pbe, hse=hse,
                 delta_hse=hse - pbe, abinit_gap=ab_gap, n_abinit_eig=len(ev), delta_nc_raw=pbe - ab_gap,
                 scissor_eV=(hse - pbe), scissor_Ha_from_eV=(hse - pbe) / HA_EV,
                 prod_scissor_Ha_from_eV=1.6259 / HA_EV)
prod_sc = json.load(open(REPO + "/results/stage2/SA_NO3/scissor_nc.json"))
D["gaps"]["dgeom_pbe"] = pct(pbe, prod_sc["gap_pbe_eV"])
D["gaps"]["dgeom_hse"] = pct(hse, prod_sc["gap_hse_eV"])
D["gaps"]["dgeom_delta"] = pct(hse - pbe, prod_sc["delta_hse_eV"])
R["derived"] = D

# ---------------- phase-matched (PM) rows
if DO_PM:
    spm = load_mod("san_phase_matched", REPO + "/validation/optic1083/s18/san_phase_matched.py")
    nfib, chunk, nphi = 2000000, 100000, 2880

    def crys(label, X, e1=None, e2=None):
        d = {k: complex(v[0], v[1]) for k, v in X["d_1064"].items()}
        return spm.crystal(label, np.array(X["lin"]["1064"]["eps"]) if e1 is None else e1,
                           np.array(X["lin"]["532"]["eps"]) if e2 is None else e2,
                           dtensor(d, "re"), dtensor(d, "im"))

    def evalc(cr):
        fib = spm.fib_integrals(cr, nfib, chunk, use_E=True)
        fibD = spm.fib_integrals(cr, nfib // 4, chunk, use_E=False)
        mer = spm.meridian(cr, nphi=nphi, use_E=True)
        return spm.summary(cr, fib, mer, fibD)

    # KDP_a crystal: needs 532/1064 eps (lin at 532 only computed above via keys) -> ensure
    S = {}
    S["KDP_a_Fdd2"] = evalc(crys("KDP_a_Fdd2", ka))
    # KDP_a_42m and exp references for the note values
    Rm = np.array([[0.7071067811865476, -0.7071067811865475, 0.0], [0.7071067811865475, 0.7071067811865476, 0.0],
                   [0.0, 0.0, 1.0]])
    dk = {k: complex(v[0], v[1]) for k, v in ka["d_1064"].items()}
    Tre, Tim = dtensor(dk, "re"), dtensor(dk, "im")
    rot = lambda T: np.einsum("il,jm,kn,lmn->ijk", Rm, Rm, Rm, T)
    Tt, Tti = rot(Tre), rot(Tim)
    d42 = spm.d_from_voigt({"d14": Tt[0, 1, 2], "d25": Tt[1, 0, 2], "d36": Tt[2, 0, 1]})
    d42i = spm.d_from_voigt({"d14": Tti[0, 1, 2], "d25": Tti[1, 0, 2], "d36": Tti[2, 0, 1]})
    e1k, e2k = np.array(ka["lin"]["1064"]["eps"]), np.array(ka["lin"]["532"]["eps"])
    uni = lambda e: np.diag([0.5 * (e[0, 0] + e[1, 1])] * 2 + [e[2, 2]])
    no1, ne1 = spm.zernike(1.064); no2, ne2 = spm.zernike(0.532)
    S["KDP_a_42m"] = evalc(spm.crystal("KDP_a_42m", uni(e1k), uni(e2k), d42, d42i))
    S["KDP_a_42m_nexp"] = evalc(spm.crystal("KDP_a_42m_nexp", np.diag([no1 ** 2, no1 ** 2, ne1 ** 2]),
                                            np.diag([no2 ** 2, no2 ** 2, ne2 ** 2]), d42, d42i))
    S["KDP_exp"] = evalc(spm.crystal("KDP_exp", np.diag([no1 ** 2, no1 ** 2, ne1 ** 2]),
                                     np.diag([no2 ** 2, no2 ** 2, ne2 ** 2]),
                                     spm.d_from_voigt({"d14": spm.KDP_D36_EXP, "d25": spm.KDP_D36_EXP,
                                                       "d36": spm.KDP_D36_EXP})))
    for nm in ("PROD", "O1", "O2"):
        S[nm] = evalc(crys(nm, R["runs"][nm]))
    # LF (production DFPT static factors, DFPT principal axes; san_pm_lf.lf_tensor logic re-implemented)
    def lfcase(path, sc):
        J = json.load(open(path))
        c = [c for c in J["cases"] if abs(float(c["scissor_Ha"]) - sc) < 5e-8][0]
        M = np.array(c["dfpt"]["eps_matrix"], float); M = 0.5 * (M + M.T); M[np.abs(M) < 1e-12] = 0.0
        e = c["ipa"]["eps_cart"]
        E0 = np.array([[e["xx"], e["xy"], e["xz"]], [e["xy"], e["yy"], e["yz"]], [e["xz"], e["yz"], e["zz"]]])
        return M, E0
    Msa, E0sa_rec = lfcase(REPO + "/results/stage5/SA_NO3/eps_inf_lf_vs_ipa.json", 0.0597507)
    Mka, E0ka_rec = lfcase(REPO + "/results/stage5/KDP_a_Fdd2/s5_nc/eps_inf_lf_vs_ipa.json", 0.0665493)
    w, Usa = np.linalg.eigh(Msa)
    w, Uka = np.linalg.eigh(Mka)
    E0prod = np.array(PR["lin"]["static"]["eps"]); E0kda = np.array(ka["lin"]["static"]["eps"])
    R["lf_check"] = dict(prod_ipa_static_vs_lfjson=float(np.abs(E0prod - E0sa_rec).max()),
                         kdpa_ipa_static_vs_lfjson=float(np.abs(E0kda - E0ka_rec).max()))
    offd = lambda M: M - np.diag(np.diag(M))

    def corr(eps_w, E0own, U, r_or_s, form):
        A = U.T @ eps_w @ U
        A0 = U.T @ E0own @ U
        At = A - offd(A0)                      # static IPA axes rotated onto the DFPT LF axes (offd(L) = 0)
        if form == "mul":
            B = np.sqrt(np.outer(r_or_s, r_or_s)) * At
        else:
            B = At + np.diag(r_or_s)
        E = U @ B @ U.T
        return 0.5 * (E + E.T)
    A0p = Usa.T @ E0prod @ Usa; Lp = Usa.T @ Msa @ Usa
    r_sa = np.diag(Lp) / np.diag(A0p); s_sa = np.diag(Lp) - np.diag(A0p)
    A0k = Uka.T @ E0kda @ Uka; Lk = Uka.T @ Mka @ Uka
    r_k = np.diag(Lk) / np.diag(A0k); s_k = np.diag(Lk) - np.diag(A0k)
    R["lf_factors"] = dict(r_sa=r_sa.tolist(), s_sa=s_sa.tolist(), r_kdpa=r_k.tolist(), s_kdpa=s_k.tolist())
    for form, f_sa, f_k in (("mul", r_sa, r_k), ("add", s_sa, s_k)):
        e1 = corr(e1k, E0kda, Uka, f_k, form); e2 = corr(e2k, E0kda, Uka, f_k, form)
        S[f"KDP_a_LF{form}"] = evalc(crys("k", ka, e1, e2))
        for nm in ("PROD", "O1", "O2"):
            X = R["runs"][nm]
            E0own = np.array(X["lin"]["static"]["eps"])
            e1 = corr(np.array(X["lin"]["1064"]["eps"]), E0own, Usa, f_sa, form)
            e2 = corr(np.array(X["lin"]["532"]["eps"]), E0own, Usa, f_sa, form)
            S[f"{nm}_LF{form}"] = evalc(crys(nm, X, e1, e2))
    PMR = {}
    for nm in ("PROD", "O1", "O2"):
        for ref in ("KDP_a_Fdd2", "KDP_a_42m", "KDP_a_42m_nexp", "KDP_exp"):
            PMR[f"{nm}/{ref}"] = spm.ratio(S[nm], S[ref])
        for form in ("mul", "add"):
            PMR[f"{nm}_LF{form}/KDP_a_LF{form}"] = spm.ratio(S[f"{nm}_LF{form}"], S[f"KDP_a_LF{form}"])
    R["pm_ratios"] = {k: {kk: vv for kk, vv in v.items() if not isinstance(vv, dict)} for k, v in PMR.items()}
    R["pm_dgeom"] = {}
    for tag in ("", "_LFmul", "_LFadd"):
        ref = "KDP_a_Fdd2" if not tag else f"KDP_a{tag}"
        p = PMR[f"PROD{tag}/{ref}"]["total"]
        R["pm_dgeom"][tag or "_IPA"] = dict(prod=p, O1=PMR[f"O1{tag}/{ref}"]["total"], O2=PMR[f"O2{tag}/{ref}"]["total"],
                                            dO1=pct(PMR[f"O1{tag}/{ref}"]["total"], p),
                                            dO2=pct(PMR[f"O2{tag}/{ref}"]["total"], p))

json.dump(R, open(OUT, "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
print("written", OUT)
