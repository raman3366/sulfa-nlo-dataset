#!/usr/bin/env python3
"""compute_derived3.py -- S2 track 'derived3' (3 Dec 2026; post-processing only, no new compute).

Full-precision values behind the derived rows that the internal referee R1 asked for
(paper/manuscript/review/R1_referee.md; paper/manuscript/FINAL_CHECK.md section 7, items 1-5, 7-9, 11 and 12).
make_rows.py only rounds and formats them. Every value comes from md5-checked archived files, project documents or
summary.csv rows; nothing is typed by hand.

Blocks:
  maxd   (R1 M1) the static LDA local-field factor on the largest-component ratio, SA_NO3 against KDP_a:
         F = [max|d_DFPT| / max|d_IPA|](SA_NO3) / R_LF(d36, KDP_a); the per-component T of the tied DFPT maximum
         (d12, d26); the identity of the largest component on each side (RESULT_q3_SA_NO3.json R_LF_blocks,
         RESULT_step1_KDPa_mm2.json R_LF).
  Tvar   (R1 M2, FIXES item 8) T at matched band fractions, T with both PEAD numerators, |T - 1|, the PLAN 6.5
         criterion 0.20 (PLAN.md, DESIGN_Q3_SA_NO3.md, 2026-11-29 decision R3), the static-point IPA powder ratio of
         SA_NO3 / KDP_a and the both-static T^2 estimate.
  alp    (R1 M3) AlP optic-vs-DFPT normalisation (validation/optic_antiresonant/normalisation/norm_summary.json) and
         the literature anchor of d = chi/2 (lit_anchor.json of this folder). Static optic values: both R and R+AR
         linearly extrapolated to omega = 0 from the first two grid rows (norm_summary chi_w0, as the RESULT.md
         section 5 table); the variant with R+AR at the first grid row (chi_first) is recorded (VERIFY.md F-2).
  kp     (R1 M4) total-power powder averages <d_par^2> + <d_perp^2> of the production Re d tensors at 1064 nm and their
         salt / KDP ratios; the same average for the static LDA pilot tensors (R_LF and T with the total-power
         average). Exact isotropic averages: <d_par^2> = (2|D|^2 + 3|t|^2)/35 (D = full permutation symmetrisation,
         t_i = D_ijj); <|P|^2> = (|u|^2 + 2|d|^2)/15 (u_i = d_ijj, |d|^2 = sum d_ijk^2; P_i = d_ijk e_j e_k);
         <d_perp^2> = (<|P|^2> - <d_par^2>)/2 per transverse direction. Checked against scripts/optics_tools.py
         powder() (40,000 Fibonacci directions; it returns <d_par^2> and the same <d_perp^2>). The coefficient set
         attributed to Kurtz & Perry (19/105, 13/105, 44/105, 13/105, 5/7, as printed by Cheng et al., SI Eq. 10) is
         evaluated on the Kleinman-symmetrised tensor D as a variant, with its cross term read literally over the
         three cyclic (a, b, c); it is checked to equal (11/12)<d_par^2> + (7/4)<d_perp^2>(D) = (25|D|^2 + 13|t|^2)/210
         and to be rotation-invariant; the six-ordering reading (Cheng's Eq. 11) is evaluated only to show that it is
         not rotation-invariant (fixed after VERIFY.md F-1). The dipole-integrated <|P|^2> = <d_par^2> +
         2<d_perp^2> is recorded as a further convention.
  kl     (R1 M5) Kleinman spread at the lowest omega normalised by the largest |Re d| of the tensor:
         max over the Kleinman sets of (max - min of the set) / max|Re chi| over the computed components
         (= spread x relative_size of scripts/optic_analysis.py).
  dpar   (R1 M9) max over all directions n of |d_par(n)| = |sum n_i n_j n_k Re d_ijk| for SA_H2PO4 and SA_ClO4
         (the derived2 code and grid: 400,000 Fibonacci directions + Nelder-Mead).
  gam    (R1 M11) Gamma HSE06 - PBE eigenvalue shifts of the SA_NO3 band-edge states (NC run of record
         hse_nc_e90.out; bands matched by index), their spread within 0.2 / 0.5 / 1.0 eV of the Gamma PBE edges and
         the deviation of each pair correction from Delta_HSE.
  r1     (R1 m2) R1 = (eps_IPA(w1) - 1)/(eps_DFPT - 1), LDA against PBE (RESULT_q3 R6).
  kdpd   (R1 m20) KDP_a static LDA d36 / d14 in the tetragonal frame, DFPT and IPA (RESULT_step1_KDPa_mm2.json).

Run on piserver with the project venv, in a mirror holding the inputs at their repository paths:
  ~/.venvs/sulfa/bin/python -I compute_derived3.py --root MIRROR --out derived3_values.json [--check]
--check recomputes and compares byte for byte with the existing --out file (nothing is written).
"""
import argparse
import csv
import hashlib
import itertools
import json
import math
import os
import re
import sys

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True, help="mirror holding the inputs at their repository-relative paths")
ap.add_argument("--out", required=True)
ap.add_argument("--check", action="store_true", help="recompute and compare byte for byte with --out")
A = ap.parse_args()

SUMMARY, SUMMARY_LINES, SUMMARY_MD5 = "results/summary.csv", 1333, "b44959d4fbe66f85c48209e461465c1a"
S3 = "results/stage3"
NORM = "validation/optic_antiresonant/normalisation"
INPUTS = {
    # Q3 local-field chi(2) pilot (SA_NO3) and its KDP_a reference (step 1)
    "Q3": ("validation/lf_chi2_pilot/RESULT_q3_SA_NO3.json", "f8b589f6a96d459c4442a0cc85629f72"),
    "STEP1": ("validation/lf_chi2_pilot/RESULT_step1_KDPa_mm2.json", "fb2ee3c1f0116d9b43cf9a31767b94b9"),
    # source of L187 and of the static-point powder ratio
    "S18": ("validation/optic1083/s18/san_powder_benchmark.json", "9ae95f520d2955cc0169a3bd7a392928"),
    # archived optic analysis JSONs (ABINIT 10.8.3 optic, (R+AR)/2)
    "NO3": (f"{S3}/SA_NO3/production_ar1083/optic_hse_analysis.json", "81730d4eb02993f24fc9bddac0eae84f"),
    "H2PO4": (f"{S3}/SA_H2PO4/production_ar1083/optic_hse_analysis.json", "0c13fb5e0abc66ad406da2b81caf1025"),
    "H2PO4_nb14_1288": (f"{S3}/SA_H2PO4/nb14_ar1083/optic_hse_nbs1288_analysis.json", "ec3120cacb955d8a399b891f1f87ae05"),
    "ClO4": (f"{S3}/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json", "ae795c508b81b16c3b86f76f0c9f9b65"),
    "KDP_a": (f"{S3}/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json", "6105ddfb9904e666df1650fbcf0dee54"),
    "KDP_b": (f"{S3}/KDP_b_ice/production_ar1083/optic_hse_analysis.json", "eeae75c74237faaae119a87ee484a1a8"),
    # project documents holding the PLAN 6.5 criterion
    "PLAN": ("PLAN.md", "1857fb1835806ef0ca156953a9ea6640"),
    "DQ3": ("validation/lf_chi2_pilot/DESIGN_Q3_SA_NO3.md", "b726b2346ad3c17a4c73a9fe2962e2cc"),
    "DEC": ("reports/decisions/2026-11-29_DECISIONS.md", "e8386f77e44bfed57a97f934c93b29cf"),
    # AlP normalisation test (msi, 15-16 Nov 2026) and the literature anchor read for this track
    "ALP": (f"{NORM}/norm_summary.json", "ade4703e531fc7e8245b40d990b93c9f"),
    "LIT": ("analysis/s2_20261203/derived3/lit_anchor.json", "954d9777fc867b30e5ad375d3832ed22"),
    # SA_NO3 NC HSE06 run of record (Gamma) and its scissor file
    "HSE": ("validation/hse_nc_crosscheck/SA_NO3/hse_nc_e90.out", "64dd95d58ec8d7609665e526946243d6"),
    "SC_NO3": ("results/stage2/SA_NO3/scissor_nc.json", "50481a5951658ffa7f858c3721b72183"),
    "optics_tools": ("scripts/optics_tools.py", "1196a3febe8477ecc1b953755cdfc899"),
}
EXPECT = {
    "NO3": ("SA_NO3", "m", 924, 0.0597507), "H2PO4": ("SA_H2PO4", "m", 1012, 0.044926),
    "H2PO4_nb14_1288": ("SA_H2PO4", "m", 1288, 0.044926), "ClO4": ("SA_ClO4", "2", 2024, 0.0440294),
    "KDP_a": ("KDP_a_Fdd2", "mm2", 440, 0.0665493), "KDP_b": ("KDP_b_ice", "222", 880, 0.0642709),
}
VOIGT = {1: (0, 0), 2: (1, 1), 3: (2, 2), 4: (1, 2), 5: (0, 2), 6: (0, 1)}
CART_TO_VOIGT = {"11": 1, "22": 2, "33": 3, "23": 4, "32": 4, "13": 5, "31": 5, "12": 6, "21": 6}


def stop(msg):
    sys.exit("STOP: " + msg)


def md5file(rel):
    with open(os.path.join(A.root, rel), "rb") as fh:
        return hashlib.md5(fh.read()).hexdigest()


for key, (rel, m) in INPUTS.items():
    got = md5file(rel)
    if got != m:
        stop(f"md5 of {rel} is {got}, expected {m}")

raw = open(os.path.join(A.root, SUMMARY), "rb").read()
LINES = raw.splitlines(keepends=True)
if len(LINES) < SUMMARY_LINES or hashlib.md5(b"".join(LINES[:SUMMARY_LINES])).hexdigest() != SUMMARY_MD5:
    stop(f"{SUMMARY}: first {SUMMARY_LINES} lines do not have md5 {SUMMARY_MD5}")


def row(n):
    """summary.csv physical line n (header = line 1), parsed with the csv module"""
    return next(csv.reader([LINES[n - 1].decode("utf-8").rstrip("\r\n")]))


def expect_row(n, system, quantity, value=None):
    r = row(n)
    if r[0] != system or r[1] != quantity or (value is not None and r[2] != value):
        stop(f"L{n} is {r[:3]}, expected {[system, quantity, value]}")
    return r


sys.path.insert(0, os.path.join(A.root, "scripts"))
from optics_tools import powder, tensor  # noqa: E402  (md5-checked above)


def load(key):
    with open(os.path.join(A.root, INPUTS[key][0])) as fh:
        return json.load(fh)


def text(key):
    with open(os.path.join(A.root, INPUTS[key][0]), encoding="utf-8") as fh:
        return fh.read()


RES = {k: load(k)["results"][0] for k in EXPECT}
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
    if abs(r["chi2"]["at"]["1064"]["E_eV"] - 1.1652650187969924) > 1e-12 or r["chi2"]["lowest_omega_eV"] != 0.008163:
        stop(f"{k}: photon energies")


def at1064(k):
    return RES[k]["chi2"]["at"]["1064"]


def full_tensor(dv):
    d = np.zeros((3, 3, 3))
    for c, v in dv.items():
        i = int(c[1]) - 1
        j, k = VOIGT[int(c[2])]
        d[i, j, k] = d[i, k, j] = v
    return d


def ksym(d):
    perms = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
    return sum(np.transpose(d, p) for p in perms) / 6.0


def re_d(k):
    return {c: v[0] for c, v in at1064(k)["d_pm_V"].items()}


def averages(dv, fib=True):
    """exact isotropic averages of a Voigt dict of real d (symmetric in the last two indices)"""
    d = full_tensor(dv)
    D = ksym(d)
    t = np.einsum("ijj->i", D)
    u = np.einsum("ijj->i", d)
    par = float((2.0 * (D ** 2).sum() + 3.0 * (t @ t)) / 35.0)
    P2 = float(((u @ u) + 2.0 * (d ** 2).sum()) / 15.0)
    perp = (P2 - par) / 2.0
    # the same averages of the Kleinman-symmetrised tensor D (its <d_par^2> equals par)
    perp_D = (float(((t @ t) + 2.0 * (D ** 2).sum()) / 15.0) - par) / 2.0
    cyc = kp_cheng_cyclic(D)
    lin = 11.0 / 12.0 * par + 7.0 / 4.0 * perp_D
    if abs(cyc - lin) > 1e-12 * max(abs(cyc), 1e-300):
        stop("cyclic coefficient set vs (11/12)<d_par^2> + (7/4)<d_perp^2>(D)")
    out = {"par": par, "perp": perp, "total": par + perp, "P2": P2, "perp_D": perp_D, "kp_cheng_cyclic_on_D": cyc,
           "kp_cheng_cyclic_as_11_12_par_7_4_perp_D": lin}
    if fib:
        fp, fq = powder(d)
        out["par_fib"], out["perp_fib"] = fp, fq
        if abs(fp - par) > 2e-4 * par or abs(fq - perp) > 2e-4 * max(perp, 1e-300) or \
                abs(fp + fq - par - perp) > 2e-4 * (par + perp):
            stop("Fibonacci vs exact averages")
    return out


CYCLIC = ((0, 1, 2), (1, 2, 0), (2, 0, 1))


def kp_terms(D, cross):
    s1 = sum(D[a, a, a] ** 2 for a in range(3))
    s2 = sum(D[a, a, a] * D[a, b, b] for a in range(3) for b in range(3) if a != b)
    s3 = sum(D[a, a, b] ** 2 for a in range(3) for b in range(3) if a != b)
    s4 = sum(D[a, a, b] * D[b, c, c] for a, b, c in cross)
    s5 = D[0, 1, 2] ** 2
    return float(19 / 105 * s1 + 13 / 105 * s2 + 44 / 105 * s3 + 13 / 105 * s4 + 5 / 7 * s5)


def kp_cheng_cyclic(D):
    """the coefficient set printed by Cheng et al. (arXiv:1803.00748, SI Eq. 10, attributed to Kurtz & Perry and Cyvin
    et al.) on a Kleinman-symmetric tensor D, read literally: the 13/105 cross term over the three cyclic (a, b, c)
    = (1, 2, 3), (2, 3, 1), (3, 1, 2). Rotation-invariant; equals (11/12)<d_par^2> + (7/4)<d_perp^2> of D
    (checked in averages() and in the reading test of block kp). Corrected after VERIFY.md F-1: the first version
    summed the cross term over all six orderings."""
    return kp_terms(D, CYCLIC)


def kp_cheng_six_orderings(D):
    """the same set with the cross term over all six orderings of distinct (a, b, c), the reading that Cheng's mm2
    Eq. 11 (26/105 d113 d322) implies; NOT rotation-invariant (reading test of block kp); information only, never in
    a row or a row note"""
    return kp_terms(D, itertools.permutations(range(3)))


OUT = {"script": "analysis/s2_20261203/derived3/compute_derived3.py", "numpy": np.__version__,
       "python": sys.version.split()[0], "summary_csv": {"lines": SUMMARY_LINES, "md5": SUMMARY_MD5},
       "inputs": {k: {"path": v[0], "md5": v[1]} for k, v in INPUTS.items()}}

# ================================================================= block maxd (R1 M1)
q3 = load("Q3")
step1 = load("STEP1")
R2 = q3["reported"]["R2_powder_and_max_component"]
R8 = q3["reported"]["R8_section_6_5_test"]
Q3V = {"111": "d11", "122": "d12", "133": "d13", "113": "d15", "223": "d24", "212": "d26", "311": "d31",
       "322": "d32", "333": "d33", "313": "d35"}
KV = {"113": "d15", "223": "d24", "311": "d31", "322": "d32", "333": "d33"}
expect_row(519, "KDP_a_Fdd2", "R_LF_static_LDA_d36_d14", "0.7207/0.7371")
expect_row(520, "KDP_a_Fdd2", "R_LF_static_LDA_KP_powder", "0.6999")
expect_row(522, "KDP_a_Fdd2", "d_static_DFPT_LDA_full_mm2proj_d15_d24_d33", "0.609147/-0.421117/0.032907")
expect_row(523, "KDP_a_Fdd2", "d_static_IPA_LDA_nbs440_d15_d31_d24_d32_d33",
           "0.559451/0.587282/-0.838305/-0.842175/-0.227704")
expect_row(618, "SA_NO3", "R_LF_static_LDA_KP_powder", "0.5259")
expect_row(619, "SA_NO3", "R_LF_static_LDA_KP_ratio_T_to_KDP_a", "0.7514")
expect_row(620, "SA_NO3", "R_LF_static_LDA_d11_d12_d15_d24_d26_d31_d32_d33")
expect_row(621, "SA_NO3", "d_static_DFPT_LDA_full_mproj_d11_d12_d13_d15_d24_d33",
           "0.446296/1.078443/-0.106613/-0.279009/-0.114058/0.180701")
expect_row(622, "SA_NO3", "d_static_IPA_LDA_nbs924_d11_d12_d13_d15_d24_d26_d31_d32_d33_d35",
           "-1.675838/1.427897/-0.848268/-1.311307/-1.025654/1.228074/-1.214102/-1.116836/1.682273/-1.118852")
expect_row(180, "SA_NO3", "max_abs_d_1064nm_production_ar1083", "0.9578")
expect_row(182, "SA_NO3", "max_abs_d_lowest_omega_production_ar1083", "0.8408")
expect_row(625, "SA_NO3", "max_abs_d_over_KDP_a_d36_1064nm_production_ar1083", "2.390")
PAIRS = [("924", "440"), ("693", "330"), ("462", "220")]


def largest(dct):
    """largest |value| and every component tied with it (relative 1e-12)"""
    m = max(abs(v) for v in dct.values())
    return m, sorted(c for c, v in dct.items() if abs(abs(v) - m) <= 1e-12 * m)


maxd = {"pairs": {}, "pead": {}}
for nb, nk in PAIRS:
    blk = q3["R_LF_blocks"][nb]
    pc = blk["full_projected"]["per_component"]
    mn, cn = largest({c: v["d_num"] for c, v in pc.items()})
    mi, ci = largest({c: v["d_IPA"] for c, v in pc.items()})
    kd36 = step1["R_LF"][nk]["full_mm2_projected"]["R_LF_d36"]
    maxd["pairs"][f"{nb}/{nk}"] = {
        "max_abs_d_DFPT": mn, "max_DFPT_components": [Q3V[c] for c in cn],
        "max_abs_d_IPA": mi, "max_IPA_components": [Q3V[c] for c in ci],
        "ratio_SA_NO3": mn / mi, "KDP_a_R_LF_d36": kd36, "factor": (mn / mi) / kd36}
    pp = blk["pead"]["per_component"]
    if {c: v["d_IPA"] for c, v in pp.items()} != {c: v["d_IPA"] for c, v in pc.items()}:
        stop(f"PEAD block {nb}: other IPA tensor")
    mp, cp = largest({c: v["d_num"] for c, v in pp.items()})
    kp36 = step1["R_LF"][nk]["pead"]["R_LF_d36"]
    maxd["pead"][f"{nb}/{nk}"] = {"max_abs_d_PEAD": mp, "components": [Q3V[c] for c in cp], "ratio_SA_NO3": mp / mi,
                                 "KDP_a_R_LF_d36_PEAD": kp36, "factor": (mp / mi) / kp36}
m924 = maxd["pairs"]["924/440"]
if m924["max_DFPT_components"] != ["d12", "d26"] or m924["max_IPA_components"] != ["d33"]:
    stop(f"largest components at 924: {m924}")
if m924["KDP_a_R_LF_d36"] != R8["T_max"]["KDP_a_R_LF_d36"] or \
        step1["R_LF_of_record"]["R_LF_d36"] != m924["KDP_a_R_LF_d36"]:
    stop("KDP_a R_LF(d36) of RESULT_q3 vs RESULT_step1_KDPa_mm2.json")
pc924 = q3["R_LF_blocks"]["924"]["full_projected"]["per_component"]
T_comp = {Q3V[c]: pc924[c]["R_LF"] / m924["KDP_a_R_LF_d36"] for c in ("122", "212")}
for c, v in (("122", T_comp["d12"]), ("212", T_comp["d26"])):
    if abs(v - R8["T_max"]["T_for_each_tied_component"][c]) > 1e-15:
        stop(f"T_max {c} of RESULT_q3")
# identity of the largest component in the production tensor (1064 nm and lowest omega)
prod_1064 = {c: math.hypot(*v) for c, v in at1064("NO3")["d_pm_V"].items()}
prod_low = {c: math.hypot(*v) for c, v in RES["NO3"]["chi2"]["static"]["d_pm_V"].items()}
maxd["production_largest"] = {
    "1064": {"component": max(prod_1064, key=prod_1064.get), "abs_d": max(prod_1064.values()),
             "d33_abs_d": prod_1064["d33"], "d33_re_d": at1064("NO3")["d_pm_V"]["d33"][0],
             "d12_abs_d": prod_1064["d12"], "d26_abs_d": prod_1064["d26"]},
    "lowest_omega": {"component": max(prod_low, key=prod_low.get), "abs_d": max(prod_low.values()),
                     "d33_abs_d": prod_low["d33"]}}
maxd["T_per_component_d12_d26"] = T_comp
maxd["R_LF_d12_d26"] = {"d12": pc924["122"]["R_LF"], "d26": pc924["212"]["R_LF"]}
maxd["L625_ratio_times_factor_information"] = float(row(625)[2]) * m924["factor"]
# variant: the IPA side taken at d11, the largest component of the production (10.8.3, HSE scissor) tensor
maxd["variant_IPA_d11"] = {"ratio_SA_NO3": m924["max_abs_d_DFPT"] / abs(pc924["111"]["d_IPA"]),
                           "factor": m924["max_abs_d_DFPT"] / abs(pc924["111"]["d_IPA"]) / m924["KDP_a_R_LF_d36"],
                           "abs_d11_IPA": abs(pc924["111"]["d_IPA"])}
maxd["IPA_d11_over_d33_924"] = abs(pc924["111"]["d_IPA"]) / abs(pc924["333"]["d_IPA"])
OUT["maxd"] = maxd

# ================================================================= block Tvar (R1 M2, FIXES item 8)
T = R8["T_KP"]
if abs(T - R2["R_LF_KP"] / step1["R_LF"]["440"]["full_mm2_projected"]["R_LF_KP"]) > 1e-15:
    stop("T = R_LF(SA_NO3)/R_LF(KDP_a)")
tm = {}
for nb, nk in PAIRS:
    sa = R2["band_trend_R_LF_KP"][nb]
    kd = step1["R_LF"][nk]["full_mm2_projected"]["R_LF_KP"]
    tm[f"{nb}/{nk}"] = sa / kd
    if abs(sa / kd - R8["T_matched_band_fractions"][f"{nb}/{nk}"]["T"]) > 1e-15:
        stop(f"T matched {nb}/{nk}")
t_pead = R2["R_LF_KP_PEAD_numerator"] / step1["R_LF"]["440"]["pead"]["R_LF_KP"]
if abs(t_pead - R8["T_PEAD_both"]["T"]) > 1e-15:
    stop("T PEAD")
# PLAN 6.5 criterion in the three documents
crit = {
    "PLAN": "if R_LF differs between the salts and KDP by more than ~20 %, ratios to KDP do not cancel local",
    "DQ3": "If |T − 1| > 0.20, ratios to",
    "DEC": "the 20 % test on the d ratio (not intensity)",
}
for k, s in crit.items():
    if s not in text(k):
        stop(f"criterion text not found in {INPUTS[k][0]}: {s!r}")
if R8["threshold"] != 0.2:
    stop("RESULT_q3 R8 threshold")
# static-point IPA powder ratio (source of record: san_powder_benchmark.json points.static) and its exact check
s18st = load("S18")["points"]["static"]
P_static = s18st["powder_ratio"]
low_N = {c: v[0] for c, v in RES["NO3"]["chi2"]["static"]["d_pm_V"].items()}
low_K = {c: v[0] for c, v in RES["KDP_a"]["chi2"]["static"]["d_pm_V"].items()}
aN, aK = averages(low_N), averages(low_K)
if abs(aN["par_fib"] / aK["par_fib"] - P_static) > 1e-12 * P_static:
    stop(f"static powder ratio: optics_tools {aN['par_fib'] / aK['par_fib']} vs san_powder_benchmark {P_static}")
P_static_exact = aN["par"] / aK["par"]
expect_row(187, "SA_NO3", "powder_SHG_x_KDP_1064nm_production_ar1083", "6.00")
expect_row(1119, "SA_NO3", "R_LF_static_LDA_KP_ratio_T_squared_to_KDP_a", "0.5645")
expect_row(1120, "SA_NO3", "powder_SHG_x_KDP_1064nm_LF_static_T2_scaled_estimate_production_ar1083", "3.39")
OUT["Tvar"] = {
    "T": T, "T_squared": T * T, "abs_T_minus_1": abs(T - 1.0), "T_matched_band_fractions": tm,
    "abs_T_minus_1_matched": {k: abs(v - 1.0) for k, v in tm.items()}, "T_PEAD_both": t_pead,
    "abs_T_minus_1_PEAD": abs(t_pead - 1.0), "criterion_threshold": R8["threshold"], "criterion_text": crit,
    "powder_ratio_static_point_SA_NO3_KDP_a": P_static, "powder_ratio_static_point_exact": P_static_exact,
    "static_point_E_eV": s18st["E_eV_SA_NO3"], "powder_ratio_1064_L187_source": load("S18")["points"]["1064"]["powder_ratio"],
    "both_static_T2_estimate": P_static * T * T, "both_static_T2_estimate_exact": P_static_exact * T * T,
    "R_LF_KP_SA_NO3_band_trend": {nb: R2["band_trend_R_LF_KP"][nb] for nb, _ in PAIRS},
    "R_LF_KP_KDP_a_band_trend": {nk: step1["R_LF"][nk]["full_mm2_projected"]["R_LF_KP"] for _, nk in PAIRS},
    "R_LF_KP_PEAD": {"SA_NO3_924": R2["R_LF_KP_PEAD_numerator"], "KDP_a_440": step1["R_LF"]["440"]["pead"]["R_LF_KP"]},
}

# ================================================================= block alp (R1 M3)
alp = load("ALP")
lit = load("LIT")["values"]
RUNS = [("k6", "12"), ("k6", "24"), ("k6", "38"), ("k6c", "46"), ("k8", "24"), ("k8", "38"), ("k12", "38"),
        ("e30k6", "24"), ("e30k6", "38"), ("e30k6", "58")]
tab = {}
for lab, nb in RUNS:
    r = alp[lab]
    o = r["optic"][nb]
    dref = r["dfpt_full_d123"]
    if abs(r["anaddb_full_d14"] - dref) > 1e-6 or abs(r["anaddb_pead_d14"] - r["dfpt_pead_d123"]) > 1e-6:
        stop(f"AlP {lab}: anaddb vs abinit d")
    R_, RAR, R2_ = o["nlinopt_R"]["chi_w0"] / 2, o["nonlin2_RAR"]["chi_w0"] / 2, o["nonlin2_R"]["chi_w0"] / 2
    RAR1 = o["nonlin2_RAR"]["chi_first"] / 2
    if any(o[x]["E1_eV"] != 0.008163 for x in ("nlinopt_R", "nonlin2_RAR", "nonlin2_R")):
        stop(f"AlP {lab}/{nb}: first grid row not at 0.008163 eV")
    eps = o.get("eps_linopt")
    tab[f"{lab}/{nb}"] = {"dfpt_full": dref, "dfpt_pead": r["dfpt_pead_d123"], "optic_R": R_, "optic_RAR": RAR,
                          "R_over_DFPT": R_ / dref, "RAR_over_DFPT": RAR / dref, "RAR_over_R_nlinopt": RAR / R_,
                          "RAR_over_R_nonlin2": RAR / R2_,
                          "optic_RAR_first_row": RAR1, "RAR_first_row_over_DFPT": RAR1 / dref,
                          "RAR_first_row_over_R_nonlin2": RAR1 / R2_,
                          "eps_linopt": eps[1] if eps else None, "eps_inf_dfpt": r["eps_inf_dfpt"],
                          "epsm1_IPA_over_DFPT": (eps[1] - 1) / (r["eps_inf_dfpt"] - 1) if eps else None}
ref = tab["e30k6/58"]
dc_chi = lit["AlP_chi2_static_LDA_DalCorso1996"]["value"]
vt_d = lit["AlP_d123_static_LDA_Veithen2005_present"]["value"]
vt_dc = lit["AlP_d123_static_LDA_DalCorso1996_as_tabulated_Veithen2005"]["value"]
OUT["alp"] = {
    "runs": tab, "reference_run": "e30k6/58",
    "R_over_DFPT_min_max": [min(v["R_over_DFPT"] for v in tab.values()), max(v["R_over_DFPT"] for v in tab.values())],
    "RAR_over_DFPT_min_max": [min(v["RAR_over_DFPT"] for v in tab.values()),
                              max(v["RAR_over_DFPT"] for v in tab.values())],
    "RAR_over_R_nonlin2_min_max": [min(v["RAR_over_R_nonlin2"] for v in tab.values()),
                                   max(v["RAR_over_R_nonlin2"] for v in tab.values())],
    "static_rule": "both R and R+AR linearly extrapolated to omega = 0 from the first two grid rows (norm_summary "
                   "chi_w0); variant: R+AR at the first grid row (chi_first, 0.008163 eV), R extrapolated",
    "RAR_first_row_over_DFPT_min_max": [min(v["RAR_first_row_over_DFPT"] for v in tab.values()),
                                        max(v["RAR_first_row_over_DFPT"] for v in tab.values())],
    "RAR_first_row_over_R_nonlin2_min_max": [min(v["RAR_first_row_over_R_nonlin2"] for v in tab.values()),
                                             max(v["RAR_first_row_over_R_nonlin2"] for v in tab.values())],
    "epsm1_ecut28_k6_k8_k12_nb38": [tab[k]["epsm1_IPA_over_DFPT"] for k in ("k6/38", "k8/38", "k12/38")],
    "literature": {"DalCorso1996_chi2": dc_chi, "DalCorso1996_half_chi2": dc_chi / 2, "Veithen2005_d123": vt_d,
                   "Veithen2005_tabulated_DalCorso_d123": vt_dc},
    "anchor": {"DFPT_over_half_chi2_DalCorso": ref["dfpt_full"] / (dc_chi / 2),
               "DFPT_over_Veithen_d123": ref["dfpt_full"] / vt_d,
               "DFPT_over_half_chi2_if_d_equalled_chi_information": ref["dfpt_full"] / dc_chi},
}

# ================================================================= block kp (R1 M4)
SYS = {"NO3": "SA_NO3", "H2PO4": "SA_H2PO4", "ClO4": "SA_ClO4", "KDP_a": "KDP_a_Fdd2", "KDP_b": "KDP_b_ice"}
AV = {k: averages(re_d(k)) for k in SYS}
for n, s, q in ((629, "SA_H2PO4", "powder_SHG_x_KDP_1064nm_production_ar1083"),
                (630, "SA_H2PO4", "powder_SHG_x_KDP_b_1064nm_production_ar1083"),
                (631, "SA_ClO4", "powder_SHG_x_KDP_1064nm_a8_ar1083"),
                (632, "SA_ClO4", "powder_SHG_x_KDP_b_1064nm_a8_ar1083"),
                (203, "SA_NO3", "powder_SHG_x_KDP_b_1064nm_production_ar1083")):
    expect_row(n, s, q)
expect_row(694, "SA_NO3", "d_par_sq_powder_1064nm_production_ar1083", "0.37325")
kp = {"systems": {}, "ratios": {}}
for k, s in SYS.items():
    a = AV[k]
    kp["systems"][s] = dict(a, d_eff_rms_total=math.sqrt(a["total"]), d_eff_rms_par=math.sqrt(a["par"]),
                            perp_over_par=a["perp"] / a["par"])
for k in ("NO3", "H2PO4", "ClO4"):
    for kk in ("KDP_a", "KDP_b"):
        kp["ratios"][f"{SYS[k]}/{SYS[kk]}"] = {
            "total": AV[k]["total"] / AV[kk]["total"], "par": AV[k]["par"] / AV[kk]["par"],
            "par_fib": AV[k]["par_fib"] / AV[kk]["par_fib"], "perp": AV[k]["perp"] / AV[kk]["perp"],
            "total_fib": (AV[k]["par_fib"] + AV[k]["perp_fib"]) / (AV[kk]["par_fib"] + AV[kk]["perp_fib"]),
            "kp_cheng_cyclic_on_D": AV[k]["kp_cheng_cyclic_on_D"] / AV[kk]["kp_cheng_cyclic_on_D"],
            "P2": AV[k]["P2"] / AV[kk]["P2"],
            "total_over_par_ratio": (AV[k]["total"] / AV[kk]["total"]) / (AV[k]["par"] / AV[kk]["par"])}
# static LDA pilot tensors (DFPT numerator projected, IPA denominator) with the total-power average
pil_N = {"DFPT": {Q3V[c]: v["d_num"] for c, v in pc924.items()}, "IPA": {Q3V[c]: v["d_IPA"] for c, v in pc924.items()}}
pk = step1["R_LF"]["440"]["full_mm2_projected"]["per_component_Fdd2"]
pil_K = {"DFPT": {KV[c]: v["d_num"] for c, v in pk.items()}, "IPA": {KV[c]: v["d_IPA"] for c, v in pk.items()}}
pil = {}
for s, pt in (("SA_NO3", pil_N), ("KDP_a_Fdd2", pil_K)):
    a, b = averages(pt["DFPT"]), averages(pt["IPA"])
    pil[s] = {"DFPT": a, "IPA": b, "R_LF_par": math.sqrt(a["par"] / b["par"]),
              "R_LF_total": math.sqrt(a["total"] / b["total"]), "R_LF_perp": math.sqrt(a["perp"] / b["perp"]),
              "R_LF_kp_cheng_cyclic_on_D": math.sqrt(a["kp_cheng_cyclic_on_D"] / b["kp_cheng_cyclic_on_D"]),
              "R_LF_P2": math.sqrt(a["P2"] / b["P2"])}
if abs(pil["SA_NO3"]["R_LF_par"] - R2["R_LF_KP"]) > 2e-4 * R2["R_LF_KP"] or \
        abs(pil["KDP_a_Fdd2"]["R_LF_par"] - step1["R_LF"]["440"]["full_mm2_projected"]["R_LF_KP"]) > 2e-4:
    stop("pilot R_LF (parallel, exact) vs RESULT files")
pil["T_par_exact"] = pil["SA_NO3"]["R_LF_par"] / pil["KDP_a_Fdd2"]["R_LF_par"]
pil["T_total"] = pil["SA_NO3"]["R_LF_total"] / pil["KDP_a_Fdd2"]["R_LF_total"]
pil["T_kp_cheng_cyclic_on_D"] = (pil["SA_NO3"]["R_LF_kp_cheng_cyclic_on_D"] /
                                 pil["KDP_a_Fdd2"]["R_LF_kp_cheng_cyclic_on_D"])
pil["T_P2"] = pil["SA_NO3"]["R_LF_P2"] / pil["KDP_a_Fdd2"]["R_LF_P2"]
pil["T_total_squared"] = pil["T_total"] ** 2
pil["abs_T_total_minus_1"] = abs(pil["T_total"] - 1.0)
pil["abs_T_kp_cheng_cyclic_minus_1"] = abs(pil["T_kp_cheng_cyclic_on_D"] - 1.0)
kp["pilot"] = pil
# lone-component checks of the coefficient sets (information): lone d33: parallel 15/105, perp 3/105, total 18/105,
# cyclic set 19/105; lone D_xyz (d14 = d25 = d36 = 1): cyclic set 5/7; lone D_xxz (d15 = d31 = 1): cyclic set 44/105
lone = averages({"d33": 1.0}, fib=False)
kp["lone_d33"] = {"par": lone["par"], "perp": lone["perp"], "total": lone["total"],
                  "kp_cheng_cyclic": lone["kp_cheng_cyclic_on_D"]}
for key, want in (("par", 15 / 105), ("perp", 3 / 105), ("total", 18 / 105), ("kp_cheng_cyclic", 19 / 105)):
    if abs(kp["lone_d33"][key] - want) > 1e-15:
        stop(f"lone d33 {key}")
for lab_, dv_, want in (("lone_D_xyz", {"d14": 1.0, "d25": 1.0, "d36": 1.0}, 5 / 7),
                        ("lone_D_xxz", {"d15": 1.0, "d31": 1.0}, 44 / 105)):
    v_ = averages(dv_, fib=False)["kp_cheng_cyclic_on_D"]
    if abs(v_ - want) > 1e-15:
        stop(f"{lab_} cyclic set")
    kp[lab_] = {"kp_cheng_cyclic": v_}


# reading test of the printed coefficient set (VERIFY.md F-1): the literal cyclic reading must be rotation-invariant;
# the six-ordering reading is not (its calculation-frame values are artefacts of the frame and are not printed in
# rows); 2000 seeded random proper rotations applied to each production tensor
def rand_rot(rng_):
    q, r_ = np.linalg.qr(rng_.standard_normal((3, 3)))
    q = q * np.sign(np.diag(r_))
    if np.linalg.det(q) < 0:
        q[:, 0] = -q[:, 0]
    return q


rng = np.random.default_rng(20261203)
NROT = 2000
ROTS = [rand_rot(rng) for _ in range(NROT)]
test = {"n_rotations": NROT, "seed": 20261203, "systems": {}}
for k, s in SYS.items():
    D0 = ksym(full_tensor(re_d(k)))
    cyc0, six0 = kp_cheng_cyclic(D0), kp_cheng_six_orderings(D0)
    cyc_r, six_r = [], []
    for Q in ROTS:
        Dr = np.einsum("ia,jb,kc,abc->ijk", Q, Q, Q, D0)
        cyc_r.append(kp_cheng_cyclic(Dr))
        six_r.append(kp_cheng_six_orderings(Dr))
    dev = max(abs(x - cyc0) for x in cyc_r) / cyc0
    if dev > 1e-12:
        stop(f"{s}: cyclic coefficient set not rotation-invariant ({dev:.1e})")
    if abs(cyc0 - AV[k]["kp_cheng_cyclic_on_D"]) > 1e-15 * cyc0:
        stop(f"{s}: cyclic set in the test vs averages()")
    test["systems"][s] = {"cyclic_calc_frame": cyc0, "cyclic_max_rel_dev_over_rotations": dev,
                          "six_orderings_calc_frame_frame_dependent": six0,
                          "six_orderings_min_over_rotations": min(six_r),
                          "six_orderings_max_over_rotations": max(six_r),
                          "six_orderings_max_rel_change": (max(six_r) - min(six_r)) / cyc0}
kp["kp_reading_test"] = test
OUT["kp"] = kp

# ================================================================= block kl (R1 M5)
KLROWS = {"NO3": (186, "SA_NO3", "Kleinman_spread_lowest_omega_production_ar1083", "29.6"),
          "H2PO4": (175, "SA_H2PO4", "Kleinman_spread_lowest_omega_production_ar1083", "57.9"),
          "ClO4": (329, "SA_ClO4", "Kleinman_spread_lowest_omega_a8_ar1083", "107.8"),
          "KDP_a": (690, "KDP_a_Fdd2", "Kleinman_spread_lowest_omega_production_ar1083", "7.1"),
          "KDP_b": (691, "KDP_b_ice", "Kleinman_spread_lowest_omega_production_ar1083", "2.5"),
          "H2PO4_nb14_1288": (245, "SA_H2PO4", "Kleinman_spread_lowest_omega_nbs1288_nb14_ar1083", "54.2")}
kl = {}
for k, (n, s, q, v) in KLROWS.items():
    expect_row(n, s, q, v)
    c2 = RES[k]["chi2"]
    low = c2["static"]["chi_pm_V"]
    mx0 = max(abs(low[c][0]) for c in c2["computed"])
    sets = {}
    for e in c2["kleinman_lowest_omega"]:
        if e["status"] != "ok":
            continue
        vals = e["re_chi_pm_V"]
        big = max(abs(x) for x in vals)
        if abs(big / mx0 - e["relative_size"]) > 1e-12 or abs((max(vals) - min(vals)) / big - e["spread"]) > 1e-12:
            stop(f"{k} Kleinman set {e['set']}: relative_size / spread")
        sets[e["voigt"]] = {"re_chi": vals, "spread": e["spread"], "relative_size": e["relative_size"],
                            "norm_spread": (max(vals) - min(vals)) / mx0,
                            "spread_x_relative_size": e["spread"] * e["relative_size"]}
    best = max(sets, key=lambda x: sets[x]["norm_spread"])
    worst_set = max(sets, key=lambda x: sets[x]["spread"])
    if abs(100 * sets[worst_set]["spread"] - float(v)) > 0.05 + 1e-9:
        stop(f"{k}: largest set spread vs L{n}")
    kl[k] = {"system": s, "max_abs_re_chi_computed": mx0, "max_abs_re_d": mx0 / 2, "sets": sets,
             "norm_spread_max": sets[best]["norm_spread"], "norm_spread_max_set": best,
             "spread_max_set_L_row": worst_set, "spread_max": sets[worst_set]["spread"],
             "norm_spread_of_the_L_row_set": sets[worst_set]["norm_spread"],
             "static_max_abs_d_modulus": c2["static"]["max_abs_d_pm_V"],
             "static_max_abs_d_component": c2["static"]["max_abs_d_component"]}
OUT["kl"] = kl

# ================================================================= block dpar (R1 M9)


def d_par_max(dv):
    """(derived2 code) max over unit vectors n of |sum_ijk n_i n_j n_k d_ijk| for a real Voigt dict (only the
    Kleinman-symmetric part enters); 400,000 Fibonacci directions, then Nelder-Mead in (theta, phi) from the 40 best;
    returns the value, the direction (sign chosen with n_x >= 0) and the stationarity residual |D:nn - lambda n|"""
    from scipy.optimize import minimize
    D = ksym(full_tensor(dv))
    N = 400000
    i = np.arange(N) + 0.5
    zc = 1.0 - 2.0 * i / N
    rc = np.sqrt(1.0 - zc ** 2)
    ph = np.pi * (1.0 + 5.0 ** 0.5) * i
    nn = np.stack([rc * np.cos(ph), rc * np.sin(ph), zc], axis=1)
    f = np.abs(np.einsum("ijk,ni,nj,nk->n", D, nn, nn, nn))
    best = None
    for idx in np.argsort(-f, kind="stable")[:40]:
        n0 = nn[idx]
        th0, ph0 = math.acos(max(-1.0, min(1.0, n0[2]))), math.atan2(n0[1], n0[0])

        def neg(x):
            v = np.array([math.sin(x[0]) * math.cos(x[1]), math.sin(x[0]) * math.sin(x[1]), math.cos(x[0])])
            return -abs(float(np.einsum("ijk,i,j,k->", D, v, v, v)))
        res = minimize(neg, [th0, ph0], method="Nelder-Mead", options={"xatol": 1e-13, "fatol": 1e-16,
                                                                       "maxiter": 20000})
        if best is None or res.fun < best[0] - 1e-15:
            best = (float(res.fun), res.x)
    th, phi = best[1]
    n = np.array([math.sin(th) * math.cos(phi), math.sin(th) * math.sin(phi), math.cos(th)])
    if n[0] < 0:
        n = -n
    val = float(np.einsum("ijk,i,j,k->", D, n, n, n))
    g = np.einsum("ijk,j,k->i", D, n, n)
    resid = float(np.linalg.norm(g - val * n))
    if resid > 1e-6:
        stop(f"d_par max not stationary (residual {resid})")
    return {"max_abs_d_par": abs(val), "d_par_signed": val, "direction": [float(x) for x in n],
            "grid_max": float(f.max()), "stationarity_residual": resid}


expect_row(169, "SA_H2PO4", "max_abs_d_1064nm_production_ar1083", "0.8522")
expect_row(323, "SA_ClO4", "max_abs_d_1064nm_a8_ar1083", "0.2235")
expect_row(1156, "SA_NO3", "max_abs_d_par_over_directions_1064nm_production_ar1083", "1.4992")
dpar = {}
for k in ("H2PO4", "ClO4", "NO3"):
    v = d_par_max(re_d(k))
    v["max_abs_d_il_modulus"] = at1064(k)["max_abs_d_pm_V"]
    v["max_abs_d_il_component"] = at1064(k)["max_abs_d_component"]
    v["ratio_to_max_abs_d_il"] = v["max_abs_d_par"] / v["max_abs_d_il_modulus"]
    v["axis_values_abs_Re_d_ii"] = {c: abs(re_d(k)[c]) for c in ("d11", "d22", "d33")}
    dpar[SYS[k]] = v
if abs(dpar["SA_NO3"]["max_abs_d_par"] - 1.4992) > 5e-5:
    stop("SA_NO3 max |d_par| does not reproduce L1156")
OUT["dpar"] = dpar

# ================================================================= block gam (R1 M11)
hse = text("HSE").splitlines()
blocks = []
for i, line in enumerate(hse):
    if "End of self-consistent calculation" in line:
        j = i + 1
        while "bands (ev)" not in hse[j]:
            j += 1
        hdr = j + 1
        k0 = hse[j].split("=")[1].split("(")[0].split()
        vals = []
        j += 1
        while "occupation numbers" not in hse[j]:
            vals += [float(x) for x in re.findall(r"-?\d+\.\d+", hse[j])]
            j += 1
        while "highest occupied, lowest unoccupied level" not in hse[j]:
            j += 1
        homo, lumo = [float(x) for x in hse[j].split(":")[1].split()]
        blocks.append({"line": i + 1, "hdr": hdr, "k": k0, "eig": vals, "homo": homo, "lumo": lumo})
ix_exx = max(i for i, line in enumerate(hse) if "EXX self-consistency reached" in line)
final = [b for b in blocks if b["line"] - 1 < ix_exx][-1]
pbe = blocks[0]
sc = load("SC_NO3")
nocc = sc["nocc"]
for b in (pbe, final):
    if b["k"] != ["0.0000", "0.0000", "0.0000"] or len(b["eig"]) != 100 or b["eig"] != sorted(b["eig"]):
        stop(f"Gamma block at line {b['line']}")
    if b["eig"][nocc - 1] != b["homo"] or b["eig"][nocc] != b["lumo"]:
        stop(f"edges of the block at line {b['line']}")
gap_pbe, gap_hse = pbe["lumo"] - pbe["homo"], final["lumo"] - final["homo"]
d_hse = gap_hse - gap_pbe
if abs(gap_pbe - sc["gap_pbe_eV"]) > 1e-9 or abs(gap_hse - sc["gap_hse_eV"]) > 1e-9 or \
        abs(d_hse - sc["delta_hse_eV"]) > 1e-9:
    stop("Gamma gaps vs scissor_nc.json")
expect_row(153, "SA_NO3", "Delta_HSE_NC", "1.6259")
shift = [h - p for h, p in zip(final["eig"], pbe["eig"])]
gam = {"pbe_block_line": pbe["line"], "hse_block_line": final["line"], "pbe_eig_header_line": pbe["hdr"],
       "hse_eig_header_line": final["hdr"], "nocc": nocc, "nbnd": 100,
       "gap_pbe_Gamma": gap_pbe, "gap_hse_Gamma": gap_hse, "Delta_HSE": d_hse, "windows": {}}
for W in (0.2, 0.5, 1.0):
    vb = [n for n in range(nocc) if pbe["homo"] - pbe["eig"][n] <= W + 1e-9]
    cb = [n for n in range(nocc, 100) if pbe["eig"][n] - pbe["lumo"] <= W + 1e-9]
    sv, scb = [shift[n] for n in vb], [shift[n] for n in cb]
    pair = [(shift[c] - shift[v]) - d_hse for v in vb for c in cb]
    pairs_vc = [(v + 1, c + 1) for v in vb for c in cb]
    near = [n for n in range(100) if abs(abs((pbe["homo"] if n < nocc else pbe["lumo"]) - pbe["eig"][n]) - W) < 0.02]
    gam["windows"][f"{W:.1f}"] = {
        "vb_bands_1based": [n + 1 for n in vb], "cb_bands_1based": [n + 1 for n in cb],
        "vb_shift_spread": max(sv) - min(sv), "cb_shift_spread": max(scb) - min(scb),
        "vb_shifts": sv, "cb_shifts": scb, "vb_pbe_below_vbm": [pbe["homo"] - pbe["eig"][n] for n in vb],
        "cb_pbe_above_cbm": [pbe["eig"][n] - pbe["lumo"] for n in cb],
        "pair_minus_Delta_min": min(pair), "pair_minus_Delta_max": max(pair),
        "pair_min_bands_v_c": pairs_vc[pair.index(min(pair))], "pair_max_bands_v_c": pairs_vc[pair.index(max(pair))],
        "bands_within_0.02_eV_of_the_window_edge": [n + 1 for n in near]}
gam["top10_vb_shift_spread_A6"] = max(shift[nocc - 10:nocc]) - min(shift[nocc - 10:nocc])
gam["bottom10_cb_shift_spread_A6"] = max(shift[nocc:nocc + 10]) - min(shift[nocc:nocc + 10])
OUT["gam"] = gam

# ================================================================= block r1 (R1 m2)
R5 = q3["reported"]["R5_LDA_eps_inf_and_gap"]
R6 = q3["reported"]["R6_R1_LDA_vs_PBE"]
r1 = {"R1_LDA": {}, "R1_PBE_sciss0": {}, "diff_rel_pct": {}, "R1_LDA_recomputed": {}}
for ax in ("xx", "yy", "zz"):
    lda = (R6["eps_IPA_LDA_w1"][ax] - 1.0) / (R5["eps_LDA_DS4"][ax] - 1.0)
    if abs(lda - R6["R1_LDA"][ax]) > 1e-14:
        stop(f"R1_LDA {ax}")
    if R6["R1_PBE_sciss0"][ax] != q3["reported"]["R7_gap_evidence_linear"]["this_system"]["R1_PBE_sciss0"][ax]:
        stop(f"R1_PBE R6 vs R7 {ax}")
    r1["R1_LDA"][ax] = R6["R1_LDA"][ax]
    r1["R1_LDA_recomputed"][ax] = lda
    r1["R1_PBE_sciss0"][ax] = R6["R1_PBE_sciss0"][ax]
    dr = R6["R1_LDA"][ax] / R6["R1_PBE_sciss0"][ax] - 1.0
    if abs(dr - R6["diff_rel"][ax]) > 1e-15:
        stop(f"R6 diff_rel {ax}")
    r1["diff_rel_pct"][ax] = 100.0 * dr
r1["statement"] = R6["statement"]
r1["E_w1_eV"] = R6["E_w1_eV"]
OUT["r1"] = r1

# ================================================================= block kdpd (R1 m20)
tv = step1["R_LF"]["440"]["full_mm2_projected"]["tetragonal_voigt"]
fd = {KV[c]: v for c, v in pk.items()}
d36_num = (fd["d15"]["d_num"] - fd["d24"]["d_num"]) / 2.0
d36_ipa = (fd["d31"]["d_IPA"] - fd["d32"]["d_IPA"]) / 2.0
d14_ipa = (fd["d15"]["d_IPA"] - fd["d24"]["d_IPA"]) / 2.0
if abs(d36_num - tv["d36"]["d_num"]) > 1e-15 or abs(d36_ipa - tv["d36"]["d_IPA"]) > 1e-15 or \
        abs(d14_ipa - tv["d14"]["d_IPA"]) > 1e-15 or tv["d14"]["d_num"] != tv["d36"]["d_num"]:
    stop("KDP_a tetragonal d36 / d14 vs RESULT_step1_KDPa_mm2.json")
OUT["kdpd"] = {"DFPT_d36_t": tv["d36"]["d_num"], "DFPT_d14_t": tv["d14"]["d_num"], "IPA_d36_t": tv["d36"]["d_IPA"],
               "IPA_d14_t": tv["d14"]["d_IPA"], "R_LF_d36": tv["d36"]["R_LF"], "R_LF_d14": tv["d14"]["R_LF"],
               "frame": step1["frame"]}

text_out = json.dumps(OUT, indent=1, sort_keys=True) + "\n"
if A.check:
    old = open(A.out).read()
    if old != text_out:
        stop(f"--check: {A.out} differs from the recomputation")
    print(f"check OK: {A.out} reproduced byte for byte")
else:
    with open(A.out, "w") as fh:
        fh.write(text_out)
    print(f"wrote {A.out} (md5 {hashlib.md5(text_out.encode()).hexdigest()})")
