#!/usr/bin/env python3
"""compute_shg.py -- S2 track 'shg' (post-processing only, no new compute).

Every number behind the candidate summary.csv rows of analysis/s2_20261202/shg/ is computed here at full precision from
archived optic analysis JSONs (scripts/optic_analysis.py outputs of the ABINIT 10.8.3 optic production runs) and written
to shg_values.json. make_rows.py only rounds and formats these numbers.

Run on piserver with the project venv (numpy), in a mirror that holds the inputs at their repository paths:
  ~/.venvs/sulfa/bin/python -I compute_shg.py --root MIRROR --out shg_values.json
  ~/.venvs/sulfa/bin/python -I compute_shg.py --root MIRROR --out shg_values.json --check
--check recomputes and compares byte for byte with the existing --out file (nothing is written).

Rules applied:
- every input is md5-checked against the full md5 recorded in INPUTS (the prefix its row of record cites) before use;
- powder averages call scripts/optics_tools.py powder() and tensor() unchanged, exactly as
  scripts/gonogo_table.py powder_par() does (full Re d tensor at the point, 40,000 Fibonacci field directions);
- d36 of a KDP reference = |Re kdp.d36_t| of the JSON (gonogo_table.py verify_json, kind 'd36');
- max|d| = the JSON field max_abs_d_pm_V (modulus of the complex d), re-derived here from d_pm_V as a check;
- relative band steps a -> b = (x_b - x_a) / x_b (relative to the larger nband_sum; the convention of rows L192, L322,
  L613 and of scan_doubling.py / g8_powder_steps.py);
- tensor invariants: full (Kleinman) symmetrisation of Re d_ijk, its l = 1 (vector) and l = 3 (septor) parts.
"""
import argparse
import hashlib
import json
import math
import os
import sys

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True, help="mirror holding the inputs at their repository-relative paths")
ap.add_argument("--out", required=True)
ap.add_argument("--check", action="store_true", help="recompute and compare byte for byte with --out")
A = ap.parse_args()

INPUTS = {
    "NO3": ("results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json", "81730d4eb02993f24fc9bddac0eae84f"),
    "NO3_462": ("results/stage3/SA_NO3/production_ar1083/optic_hse_nbs462_analysis.json", "19e2c66bfe0cb964c7987df5cb994baa"),
    "NO3_693": ("results/stage3/SA_NO3/production_ar1083/optic_hse_nbs693_analysis.json", "3f46432dbee80afab1e732d986af9c1f"),
    "H2PO4": ("results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json", "0c13fb5e0abc66ad406da2b81caf1025"),
    "ClO4_1012": ("results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1012_analysis.json", "c21db3b42e8aada525cfcab92027f6d9"),
    "ClO4_1518": ("results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1518_analysis.json", "f27155e5245f2b3fbfe78d0a989f65cc"),
    "ClO4": ("results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json", "ae795c508b81b16c3b86f76f0c9f9b65"),
    "KDP_a": ("results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json", "6105ddfb9904e666df1650fbcf0dee54"),
    "KDP_b": ("results/stage3/KDP_b_ice/production_ar1083/optic_hse_analysis.json", "eeae75c74237faaae119a87ee484a1a8"),
    "KDP_c": ("results/stage3/KDP_c_midH/production_ar1083/optic_hse_analysis.json", "44048ef45aba5d90007a61d2e752ba97"),
    "OB": ("results/stage3/SA_NO3/optb88_ar1083/optic_hse_analysis.json", "0a72bfa6aa23c77e557e8ebebfea0506"),
    "OB_462": ("results/stage3/SA_NO3/optb88_ar1083/optic_hse_nbs462_analysis.json", "7bbced3b370fdf5101aff2e15570d417"),
    "OB_693": ("results/stage3/SA_NO3/optb88_ar1083/optic_hse_nbs693_analysis.json", "4f3720ac55ae5bea1fe11a5c048e13f2"),
    "optics_tools": ("scripts/optics_tools.py", "1196a3febe8477ecc1b953755cdfc899"),
    "kdp_models": ("structures/ordered/kdp_models.json", "1ec1fe577f17951242dabd85de82390d"),
    "pm_a": ("validation/optic1083/s18/san_phase_matched.json", "d7853ff522140525edda77e948ab7bdb"),
    "pm_b": ("validation/optic1083/p6/kdpb_san_phase_matched.json", "b5274f1df3b0046a4e181b39c1ecfdb0"),
}
# expected system, point group, nband_sum and scissor of each tensor source (from its row of record)
EXPECT = {
    "NO3": ("SA_NO3", "m", 924, 0.0597507), "NO3_462": ("SA_NO3", "m", 462, 0.0597507),
    "NO3_693": ("SA_NO3", "m", 693, 0.0597507), "H2PO4": ("SA_H2PO4", "m", 1012, 0.044926),
    "ClO4_1012": ("SA_ClO4", "2", 1012, 0.0440294), "ClO4_1518": ("SA_ClO4", "2", 1518, 0.0440294),
    "ClO4": ("SA_ClO4", "2", 2024, 0.0440294), "KDP_a": ("KDP_a_Fdd2", "mm2", 440, 0.0665493),
    "KDP_b": ("KDP_b_ice", "222", 880, 0.0642709), "KDP_c": ("KDP_c_midH", "-42m", 440, 0.065344),
    "OB": ("SA_NO3", "m", 924, 0.0600998), "OB_462": ("SA_NO3", "m", 462, 0.0600998),
    "OB_693": ("SA_NO3", "m", 693, 0.0600998),
}
ALLOWED = {
    "m": ["d11", "d12", "d13", "d15", "d24", "d26", "d31", "d32", "d33", "d35"],
    "2": ["d14", "d16", "d21", "d22", "d23", "d25", "d34", "d36"],
    "mm2": ["d15", "d24", "d31", "d32", "d33"],
    "222": ["d14", "d25", "d36"],
    "-42m": ["d14", "d25", "d36"],
}
TET_COMPS = ["d14", "d15", "d24", "d25", "d31", "d32", "d33", "d36"]   # KDP_a in the tetragonal frame
VOIGT = {1: (0, 0), 2: (1, 1), 3: (2, 2), 4: (1, 2), 5: (0, 2), 6: (0, 1)}
PTS = ["1064", "1550", "static"]


def md5file(rel):
    with open(os.path.join(A.root, rel), "rb") as fh:
        return hashlib.md5(fh.read()).hexdigest()


def stop(msg):
    sys.exit("STOP: " + msg)


for key, (rel, m) in INPUTS.items():
    got = md5file(rel)
    if got != m:
        stop(f"md5 of {rel} is {got}, expected {m}")

sys.path.insert(0, os.path.join(A.root, "scripts"))
from optics_tools import powder, tensor  # noqa: E402  (md5-checked above)


def load(key):
    with open(os.path.join(A.root, INPUTS[key][0])) as fh:
        return json.load(fh)


RES = {k: load(k)["results"][0] for k in EXPECT}
KM = load("kdp_models")
PMA, PMB = load("pm_a"), load("pm_b")


def blk(res, pt):
    return res["chi2"]["static"] if pt == "static" else res["chi2"]["at"][pt]


# ---------------------------------------------------------------- source sanity (protocol of record)
for k, (name, pg, nbs, sc) in EXPECT.items():
    r = RES[k]
    if r["system"]["name"] != name or r["symmetry"]["pointgroup"] != pg:
        stop(f"{k}: system/point group {r['system']['name']} {r['symmetry']['pointgroup']}")
    p = r["optic_parameters"]
    if p["nband_sum"] != nbs or p["scissor"] != sc or p["do_antiresonant"] is not False:
        stop(f"{k}: optic parameters {p}")
    if r["chi2"]["route"] != "(R+AR)/2" or r["chi2"]["chi_scale"] != 0.5:
        stop(f"{k}: route {r['chi2']['route']} chi_scale {r['chi2']['chi_scale']}")
    if r["shg_normalisation"]["optic_version"] != "10.8.3":
        stop(f"{k}: optic version {r['shg_normalisation']['optic_version']}")
    for pt in PTS:
        b = blk(r, pt)
        d = b["d_pm_V"]
        for c, v in d.items():
            if c in ALLOWED[pg]:
                if v[0] == 0.0:
                    stop(f"{k} {pt}: allowed {c} is 0")
            elif v != [0.0, 0.0]:
                stop(f"{k} {pt}: forbidden {c} = {v}")
        mods = {c: math.hypot(*v) for c, v in d.items()}
        cmax = max(mods, key=mods.get)
        if cmax != b["max_abs_d_component"] or abs(mods[cmax] - b["max_abs_d_pm_V"]) > 1e-12 * mods[cmax]:
            stop(f"{k} {pt}: max_abs_d field {b['max_abs_d_pm_V']} {b['max_abs_d_component']} vs {mods[cmax]} {cmax}")
if RES["NO3"]["chi2"]["static"]["E_eV"] != 0.008163:
    stop("lowest optic energy")


# ---------------------------------------------------------------- helpers
def powder_par(res, pt, part=0):
    """scripts/gonogo_table.py powder_par(): optics_tools.tensor() of the Re d items (part 0; Im for part 1, used for the
    'with Im' variant), then optics_tools.powder(): (<d_par^2>, <d_perp^2>) in (pm/V)^2."""
    b = blk(res, pt)
    d = tensor([f"{k}={v[part]!r}" for k, v in sorted(b["d_pm_V"].items()) if v[part] != 0.0])
    return powder(d)


def full_tensor(dv, part):
    d = np.zeros((3, 3, 3))
    for c, v in dv.items():
        i = int(c[1]) - 1
        j, k = VOIGT[int(c[2])]
        d[i, j, k] = d[i, k, j] = v[part]
    return d


def ksym(d):
    """full permutation symmetrisation (Kleinman projection) of d_ijk"""
    perms = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
    return sum(np.transpose(d, p) for p in perms) / 6.0


def invariants(dv):
    """Re d -> D = Kleinman-symmetrised tensor; t_i = D_ijj; D1 = (t_i d_jk + t_j d_ik + t_k d_ij)/5 (l = 1 part);
    D3 = D - D1 (l = 3 part, traceless); |X| = sqrt(sum_ijk X_ijk^2)."""
    d = full_tensor(dv, 0)
    D = ksym(d)
    t = np.einsum("ijj->i", D)
    I = np.eye(3)
    D1 = (np.einsum("i,jk->ijk", t, I) + np.einsum("j,ik->ijk", t, I) + np.einsum("k,ij->ijk", t, I)) / 5.0
    D3 = D - D1
    nD, n1, n3 = float(np.sqrt((D ** 2).sum())), float(np.sqrt((D1 ** 2).sum())), float(np.sqrt((D3 ** 2).sum()))
    if np.abs(np.einsum("ijj->i", D3)).max() > 1e-13 or abs(n1 - math.sqrt(0.6) * float(np.linalg.norm(t))) > 1e-13:
        stop("l = 1 / l = 3 split")
    if abs(nD ** 2 - n1 ** 2 - n3 ** 2) > 1e-13:
        stop("orthogonality of the l = 1 and l = 3 parts")
    nd = float(np.sqrt((d ** 2).sum()))
    return dict(t=[float(x) for x in t], t_norm=float(np.linalg.norm(t)), norm_D=nD, norm_vector_part=n1,
                norm_septor_part=n3, norm_d=nd, norm_nonKleinman_part=float(np.sqrt(((d - D) ** 2).sum())),
                powder_par_exact=(2 * nD ** 2 + 3 * float(t @ t)) / 35.0,
                angle_t_from_x_toward_z_deg=math.degrees(math.atan2(t[2], t[0])), t_y=float(t[1]))


def rel_step(a, b):
    """step a -> b relative to the larger nband_sum value b, in %"""
    return 100.0 * (b - a) / b


# ---------------------------------------------------------------- per-source quantities
OUT = {"script": "analysis/s2_20261202/shg/compute_shg.py", "numpy": np.__version__,
       "python": sys.version.split()[0],
       "inputs": {k: {"path": v[0], "md5": v[1]} for k, v in INPUTS.items()},
       "conventions": {
           "powder": "optics_tools.powder(optics_tools.tensor(Re d items)), 40,000 Fibonacci directions, as "
                     "gonogo_table.py powder_par(); with_Im = <(Re d_par)^2> + <(Im d_par)^2>",
           "d36": "|Re kdp.d36_t| (tetragonal frame)",
           "max_abs_d": "JSON max_abs_d_pm_V (modulus of the complex d)",
           "rel_step": "(x_b - x_a) / x_b x 100, b = larger nband_sum",
           "invariants": "D = Kleinman (full permutation) symmetrisation of Re d_ijk; t_i = sum_j D_ijj; "
                         "vector part D1_ijk = (t_i delta_jk + t_j delta_ik + t_k delta_ij)/5, |D1| = sqrt(3/5)|t|; "
                         "septor part D3 = D - D1, |D3| = sqrt(|D|^2 - |D1|^2); angle = atan2(t_z, t_x)"},
       "sources": {}}
for k in EXPECT:
    r = RES[k]
    src = {"system": r["system"]["name"], "pointgroup": r["symmetry"]["pointgroup"],
           "spacegroup": r["symmetry"]["spacegroup"], "nband_sum": r["optic_parameters"]["nband_sum"],
           "scissor_Ha": r["optic_parameters"]["scissor"], "k_optics": r["system"]["k_optics"],
           "frame_definition": r["frame"]["definition"], "model_frame": r["frame"]["model_frame"],
           "conventional_lattice_A": r["frame"]["conventional_lattice_A"], "points": {}}
    for pt in PTS:
        b = blk(r, pt)
        par, perp = powder_par(r, pt, 0)
        par_im, _ = powder_par(r, pt, 1)
        q = {"E_eV": b["E_eV"], "allowed": ALLOWED[src["pointgroup"]],
             "d": {c: b["d_pm_V"][c] for c in ALLOWED[src["pointgroup"]]},
             "abs_d": {c: math.hypot(*b["d_pm_V"][c]) for c in ALLOWED[src["pointgroup"]]},
             "max_abs_d": b["max_abs_d_pm_V"], "max_abs_d_component": b["max_abs_d_component"],
             "powder_par": par, "powder_perp": perp, "powder_par_im": par_im, "powder_par_with_Im": par + par_im,
             "d_eff_rms_par": math.sqrt(par)}
        if "kdp" in b:
            q["d36_t"] = b["kdp"]["d36_t"]
            q["d14_t"] = b["kdp"]["d14_t"]
            q["d25_t"] = b["kdp"]["d25_t"]
            q["d36_abs_Re"] = abs(b["kdp"]["d36_t"][0])
        if src["pointgroup"] == "m":
            q["invariants"] = invariants(q["d"])
            if abs(q["invariants"]["t_y"]) > 1e-14:
                stop(f"{k} {pt}: t_y != 0 for point group m")
            # lattice directions in the calculation frame (rows a, b, c of conventional_lattice_A): unsigned angles
            # between t and +a, +c and +z (z = x cross y, the c* direction), and the monoclinic angle beta
            lat = np.array(src["conventional_lattice_A"], float)
            tv = np.array(q["invariants"]["t"])
            ang = lambda u, v: math.degrees(math.acos(max(-1.0, min(1.0, float(u @ v) / float(np.linalg.norm(u) * np.linalg.norm(v))))))
            q["invariants"]["angle_t_to_plus_a_deg"] = ang(tv, lat[0])
            q["invariants"]["angle_t_to_plus_c_deg"] = ang(tv, lat[2])
            q["invariants"]["angle_t_to_plus_z_deg"] = ang(tv, np.array([0.0, 0.0, 1.0]))
            q["invariants"]["beta_deg"] = ang(lat[0], lat[2])
            if abs(lat[0][1]) + abs(lat[0][2]) + abs(lat[1][0]) + abs(lat[1][2]) + abs(lat[2][1]) > 0 or lat[2][2] <= 0:
                stop(f"{k}: lattice not in the x||a, y||b, z = x cross y frame with c_z > 0")
            if abs(q["invariants"]["powder_par_exact"] - par) > 1e-3 * par:
                stop(f"{k} {pt}: Fibonacci powder vs exact pairing sum")
            # the two single-member Kleinman variants (the ABINIT components 111,122,133,113,223,333 with Kleinman
            # copies; and the other members 212,313,311,322 with 111, 333): spread for a later comparison
            dd = q["d"]
            for tag, (c12, c13, c15, c24) in (("first_members_d12_d13_d15_d24", ("d12", "d13", "d15", "d24")),
                                               ("second_members_d26_d35_d31_d32", ("d26", "d35", "d31", "d32"))):
                v = {"d11": dd["d11"], "d33": dd["d33"], "d12": dd[c12], "d26": dd[c12], "d13": dd[c13],
                     "d35": dd[c13], "d15": dd[c15], "d31": dd[c15], "d24": dd[c24], "d32": dd[c24]}
                q["invariants"]["variant_" + tag] = {kk: vv for kk, vv in invariants(v).items()
                                                     if kk in ("norm_vector_part", "norm_septor_part", "t",
                                                               "angle_t_from_x_toward_z_deg", "powder_par_exact")}
        src["points"][pt] = q
    src["kleinman_lowest_omega"] = [x for x in r["chi2"]["kleinman_lowest_omega"] if x["status"] == "ok"]
    for x in src["kleinman_lowest_omega"]:          # re-derive the spread definition of optic_analysis.py
        v = x["re_chi_pm_V"]
        s = (max(v) - min(v)) / max(abs(y) for y in v)
        if abs(s - x["spread"]) > 1e-14:
            stop(f"{k}: Kleinman spread {x['set']} {s} vs {x['spread']}")
    src["kleinman_worst"] = max(src["kleinman_lowest_omega"], key=lambda x: x["spread"])
    OUT["sources"][k] = src

# ---------------------------------------------------------------- KDP_a: Fdd2 frame -> tetragonal frame
rot = KM["models"]["KDP_a_Fdd2"]["rotation_to_tetragonal_frame"]
R = np.array(rot["R"])
if rot["theta_deg"] != -45.0 or not np.allclose(R @ R.T, np.eye(3), atol=1e-15) or abs(np.linalg.det(R) - 1) > 1e-15:
    stop("kdp_models.json rotation")
s2 = 1 / math.sqrt(2)
if not np.allclose(R, [[s2, -s2, 0], [s2, s2, 0], [0, 0, 1]], atol=1e-15):
    stop("R differs from rows x_t = (1,-1,0)/sqrt2, y_t = (1,1,0)/sqrt2")
TET = {"R": rot["R"], "theta_deg": rot["theta_deg"], "points": {}}
for pt in PTS:
    b = blk(RES["KDP_a"], pt)
    if not np.allclose(np.array(b["kdp"]["R"]), R, atol=0, rtol=0) or not b["kdp"]["R_matches_kdp_models_json"]:
        stop(f"KDP_a {pt}: R of the JSON differs from kdp_models.json")
    dc = full_tensor(b["d_pm_V"], 0) + 1j * full_tensor(b["d_pm_V"], 1)
    out = {}
    for tag, M in (("as_stored", R), ("opposite_sense", R.T)):
        dt = np.einsum("il,jm,kn,lmn->ijk", M, M, M, dc)
        vo = {}
        for i in range(3):
            for l, (j, k) in VOIGT.items():
                if abs(dt[i, j, k] - dt[i, k, j]) > 1e-15:
                    stop("rotated tensor not symmetric in j,k")
                vo[f"d{i + 1}{l}"] = [float(dt[i, j, k].real), float(dt[i, j, k].imag)]
        out[tag] = vo
    vo = out["as_stored"]
    big = max(math.hypot(*v) for v in vo.values())
    nz = [c for c, v in vo.items() if math.hypot(*v) > 1e-12 * big]
    if nz != TET_COMPS:
        stop(f"KDP_a {pt}: tetragonal non-zero set {nz}")
    kb, rr = b["kdp"], b["kdp"]["readme_relations"]
    pairs = [("d36", kb["d36_t"]), ("d14", kb["d14_t"]), ("d25", kb["d25_t"]), ("d31", rr["d31_t"]),
             ("d15", rr["d15_t"]), ("d33", rr["d33_t"])]
    dev = max(max(abs(vo[c][0] - v[0]), abs(vo[c][1] - v[1])) for c, v in pairs)
    if dev > 1e-14:
        stop(f"KDP_a {pt}: rotation vs JSON kdp block {dev}")
    eq = max(abs(vo["d14"][0] - vo["d25"][0]), abs(vo["d31"][0] - vo["d32"][0]), abs(vo["d15"][0] - vo["d24"][0]))
    # -42m projection (d14 = d25, d36 only) and the share of <d_par^2> carried by the ordering (polar) components
    proj = tensor([f"d14={vo['d14'][0]!r}", f"d25={vo['d25'][0]!r}", f"d36={vo['d36'][0]!r}"])
    par_proj, _ = powder(proj)
    par_full = OUT["sources"]["KDP_a"]["points"][pt]["powder_par"]
    TET["points"][pt] = {"d_t": {c: vo[c] for c in TET_COMPS}, "abs_d_t": {c: math.hypot(*vo[c]) for c in TET_COMPS},
                         "max_dev_vs_json_kdp_block": dev, "max_dev_pairs_equal": eq,
                         "d36_opposite_sense": out["opposite_sense"]["d36"],
                         "d14_opposite_sense": out["opposite_sense"]["d14"],
                         "powder_par_42m_projection": par_proj, "powder_par_full": par_full,
                         "polar_share_of_powder_par": 1.0 - par_proj / par_full}
OUT["KDP_a_tetragonal"] = TET

# ---------------------------------------------------------------- ratios to KDP (same protocol)
S = OUT["sources"]
RAT = {}
for salt in ("NO3", "H2PO4", "ClO4", "ClO4_1012", "ClO4_1518", "OB"):
    for ref in ("KDP_a", "KDP_b"):
        e = {}
        for pt in PTS:
            ps, pr = S[salt]["points"][pt], S[ref]["points"][pt]
            e[pt] = {"max_abs_d": ps["max_abs_d"], "max_abs_d_component": ps["max_abs_d_component"],
                     "d36": pr["d36_abs_Re"], "max_abs_d_over_d36": ps["max_abs_d"] / pr["d36_abs_Re"],
                     "powder_par_salt": ps["powder_par"], "powder_par_kdp": pr["powder_par"],
                     "powder_ratio": ps["powder_par"] / pr["powder_par"],
                     "powder_ratio_with_Im": ps["powder_par_with_Im"] / pr["powder_par_with_Im"],
                     "perp_ratio": ps["powder_perp"] / pr["powder_perp"]}
        RAT[f"{salt}/{ref}"] = e
for salt in ("NO3_462", "NO3_693", "OB_462", "OB_693"):
    for ref in ("KDP_a", "KDP_b"):
        RAT[f"{salt}/{ref}"] = {pt: {"powder_ratio": S[salt]["points"][pt]["powder_par"] / S[ref]["points"][pt]["powder_par"]}
                                for pt in PTS}
OUT["ratios"] = RAT

# ---------------------------------------------------------------- band steps
STEPS = {}
for name, a, b in (("ClO4_powder_1012_2024", "ClO4_1012", "ClO4"), ("ClO4_powder_1012_1518", "ClO4_1012", "ClO4_1518"),
                   ("ClO4_powder_1518_2024", "ClO4_1518", "ClO4"), ("NO3_powder_693_924", "NO3_693", "NO3"),
                   ("NO3_powder_462_924", "NO3_462", "NO3"), ("OB_powder_462_924", "OB_462", "OB"),
                   ("OB_powder_693_924", "OB_693", "OB"), ("OB_powder_462_693", "OB_462", "OB_693")):
    STEPS[name] = {ref: {pt: {"a": RAT[f"{a}/{ref}"][pt]["powder_ratio"], "b": RAT[f"{b}/{ref}"][pt]["powder_ratio"],
                              "rel_pct": rel_step(RAT[f"{a}/{ref}"][pt]["powder_ratio"], RAT[f"{b}/{ref}"][pt]["powder_ratio"])}
                         for pt in PTS} for ref in ("KDP_a", "KDP_b")}
for name, a, b in (("OB_maxd_693_924", "OB_693", "OB"), ("OB_maxd_462_924", "OB_462", "OB"),
                   ("NO3_maxd_693_924", "NO3_693", "NO3"), ("ClO4_maxd_1012_2024", "ClO4_1012", "ClO4")):
    STEPS[name] = {pt: {"a": S[a]["points"][pt]["max_abs_d"], "comp_a": S[a]["points"][pt]["max_abs_d_component"],
                        "b": S[b]["points"][pt]["max_abs_d"], "comp_b": S[b]["points"][pt]["max_abs_d_component"],
                        "rel_pct": rel_step(S[a]["points"][pt]["max_abs_d"], S[b]["points"][pt]["max_abs_d"])}
                   for pt in PTS}
OUT["steps"] = STEPS

# ---------------------------------------------------------------- phase-matched (IPA) ratios: fields of the PM JSONs
PM = {}
for tag, J, key, ref in (("KDP_a", PMA, "SA_NO3/KDP_a_Fdd2", "KDP_a_Fdd2"), ("KDP_b", PMB, "SA_NO3/KDP_b_ice", "KDP_b_ice")):
    if J["inputs"]["SA_NO3"]["md5"] != INPUTS["NO3"][1]:
        stop(f"PM {tag}: SA_NO3 input md5")
    refin = J["inputs"]["KDP_a" if tag == "KDP_a" else "KDP_b_ice"]
    if refin["md5"] != INPUTS[tag][1]:
        stop(f"PM {tag}: KDP input md5")
    rr = J["ratios"][key]
    spm_s, spm_r = J["crystals"]["SA_NO3"]["S_PM"], J["crystals"][ref]["S_PM"]
    if abs(rr["total"] - spm_s / spm_r) > 1e-14:
        stop(f"PM {tag}: ratio != S_PM(SA_NO3)/S_PM(KDP)")
    PM[tag] = {"total": rr["total"], "type_I": rr["type_I"], "type_II": rr["type_II"],
               "total_with_Im": rr["total_with_Im"], "total_meridian": rr["total_meridian"],
               "total_D_vectors": rr["total_D_vectors"], "total_x_fresnel": rr["total_x_fresnel"],
               "vs_measured": rr["vs_measured"], "S_PM_SA_NO3": spm_s, "S_PM_KDP": spm_r,
               "formula": J["formula"], "script": J["script"]}
if PMB["ratios"]["SA_NO3/KDP_a_Fdd2"]["total"] != PMA["ratios"]["SA_NO3/KDP_a_Fdd2"]["total"]:
    stop("PM: kdpb file's SA_NO3/KDP_a_Fdd2 differs from san_phase_matched.json")
OUT["phase_matched"] = PM

text = json.dumps(OUT, indent=1, sort_keys=True) + "\n"
if A.check:
    with open(A.out) as fh:
        old = fh.read()
    if old != text:
        stop(f"--check: {A.out} differs from the recomputation")
    print(f"CHECK OK: {A.out} reproduced byte for byte (md5 {hashlib.md5(text.encode()).hexdigest()})")
else:
    with open(A.out, "w") as fh:
        fh.write(text)
    print(f"wrote {A.out} (md5 {hashlib.md5(text.encode()).hexdigest()})")
