#!/usr/bin/env python3
"""compute_derived2.py -- S2 track 'derived2' (3 Dec 2026; post-processing only, no new compute).

Full-precision values behind the follow-up derived rows of analysis/s2_20261203/derived2/ (ROW_BUILD_RULINGS.md
'Follow-up row batch' and the error-budget rows of outline section 4). make_rows.py only rounds and formats them.

Blocks (each value from md5-checked archived files or summary.csv rows; nothing is typed by hand):
  T      T^2 of the Q3 pilot and the T^2-scaled SA_NO3 IPA powder ratio vs KDP_a (an estimate; static-point variant
         beside it), ratios to the measured 2.5 x KDP, the R7 indicative gap bound (difference of the relative changes
         of R1 = (eps_IPA - 1)/(eps_DFPT - 1), IPA over local-field) and the change of the linear analogue of T,
         T_lin = (1/R1)_SA_NO3 / (1/R1)_KDP_a, from scissor 0 to the HSE scissor (RESULT_q3_SA_NO3.json,
         san_powder_benchmark.json, kdpb_benchmarks.json, summary.csv L187/L188/L203/L618/L619/L520).
  zhang  frame-invariant quantities of Zhang et al. 2026's six published SA_NO3 components (summary.csv L1082-L1087)
         with Kleinman completion, the same quantities of our production tensor (recomputed from its archived optic
         JSON, checked against shg_values.json and L694-L696), and their ratios; input-rounding sensitivity.
         <d_par^2> rows use the exact pairing sum (2|D|^2 + 3|t|^2)/35, as L694; the 40,000-direction Fibonacci value
         is kept beside it as a check. Also max over all directions n of |d_par(n)| = |sum_ijk n_i n_j n_k Re d_ijk| of
         our production tensor (no Kleinman assumption: d11 in any rotated frame is d_par along the new x axis).
  sciss  like-for-like (salt and KDP shifted by the same -/+0.3 eV) changes of max|d|/d36 and of the powder ratio,
         SA_NO3, SA_H2PO4, SA_ClO4 against KDP_a and KDP_b, 1064 nm.
  spread KDP model spread: ratio vs KDP_b / ratio vs KDP_a - 1, for max|d|/d36 and the powder ratio (salt-independent
         by construction; checked for every salt).
  band   SA_H2PO4 powder-ratio band steps 506 -> 1012 and 759 -> 1012 (production EVK) and 1012 -> 1288 (nb14 EVK,
         beyond the production nband_sum; the nb14 1012 tensor equals the production 1012 tensor).
  kconv  route-R k-mesh change of SA_H2PO4 d31 (compare_SA_H2PO4_k.json).
  qeab   maximum |QE ph.x - ABINIT DFPT| no-scissor local-field change of the static Delta n (lf track map).

Run on piserver with the project venv, in a mirror holding the inputs at their repository paths:
  ~/.venvs/sulfa/bin/python -I compute_derived2.py --root MIRROR --out derived2_values.json [--check]
--check recomputes and compares byte for byte with the existing --out file (nothing is written).
"""
import argparse
import csv
import hashlib
import itertools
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

SUMMARY, SUMMARY_LINES, SUMMARY_MD5 = "results/summary.csv", 1099, "e9da6ff2addd8b5ff142fc9621ddac94"
S3 = "results/stage3"
INPUTS = {
    # Q3 local-field chi(2) pilot and its KDP_a reference
    "Q3": ("validation/lf_chi2_pilot/RESULT_q3_SA_NO3.json", "f8b589f6a96d459c4442a0cc85629f72"),
    "STEP1": ("validation/lf_chi2_pilot/RESULT_step1_KDPa_mm2.json", "fb2ee3c1f0116d9b43cf9a31767b94b9"),
    # sources of L187 (SA_NO3 vs KDP_a) and L203 (SA_NO3 vs KDP_b)
    "S18": ("validation/optic1083/s18/san_powder_benchmark.json", "9ae95f520d2955cc0169a3bd7a392928"),
    "P6": ("validation/optic1083/p6/kdpb_benchmarks.json", "e956cd44a205e2b4834f823a93d12dbd"),
    # archived optic analysis JSONs (ABINIT 10.8.3 optic, (R+AR)/2)
    "NO3": (f"{S3}/SA_NO3/production_ar1083/optic_hse_analysis.json", "81730d4eb02993f24fc9bddac0eae84f"),
    "NO3_m": (f"{S3}/SA_NO3/production_ar1083/optic_hse_minus300meV_analysis.json", "3e10a96f4b2291659fcebb2f95b1f1b4"),
    "NO3_p": (f"{S3}/SA_NO3/production_ar1083/optic_hse_plus300meV_analysis.json", "bc4fd850ee96b196f32cb2e2cff0a483"),
    "H2PO4": (f"{S3}/SA_H2PO4/production_ar1083/optic_hse_analysis.json", "0c13fb5e0abc66ad406da2b81caf1025"),
    "H2PO4_m": (f"{S3}/SA_H2PO4/production_ar1083/optic_hse_minus300meV_analysis.json", "887628f391610d0493c79ce24f8d6d23"),
    "H2PO4_p": (f"{S3}/SA_H2PO4/production_ar1083/optic_hse_plus300meV_analysis.json", "33eca53ada55173c29b9155399862545"),
    "H2PO4_506": (f"{S3}/SA_H2PO4/production_ar1083/optic_hse_nbs506_analysis.json", "d43572db133bc6a4ae218af474031571"),
    "H2PO4_759": (f"{S3}/SA_H2PO4/production_ar1083/optic_hse_nbs759_analysis.json", "06635efdaa7d05dd4f3a3bde8d299fef"),
    "H2PO4_nb14_1012": (f"{S3}/SA_H2PO4/nb14_ar1083/optic_hse_nbs1012_analysis.json", "35b8129435a333efd03a5b23c23430e6"),
    "H2PO4_nb14_1288": (f"{S3}/SA_H2PO4/nb14_ar1083/optic_hse_nbs1288_analysis.json", "ec3120cacb955d8a399b891f1f87ae05"),
    "ClO4": (f"{S3}/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json", "ae795c508b81b16c3b86f76f0c9f9b65"),
    "ClO4_m": (f"{S3}/SA_ClO4/a8_ar1083/optic_hse_minus300meV_nbs2024_analysis.json", "c1e3fbc51e6939d9ab1044fb41bfff29"),
    "ClO4_p": (f"{S3}/SA_ClO4/a8_ar1083/optic_hse_plus300meV_nbs2024_analysis.json", "e43233dea57b777ba339ca9966b85253"),
    "KDP_a": (f"{S3}/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json", "6105ddfb9904e666df1650fbcf0dee54"),
    "KDP_a_m": (f"{S3}/KDP_a_Fdd2/production_ar1083/optic_hse_minus300meV_analysis.json", "9cec87e9be99cb683cbadaa944e32541"),
    "KDP_a_p": (f"{S3}/KDP_a_Fdd2/production_ar1083/optic_hse_plus300meV_analysis.json", "b68b66c7bd7bd043e8a5cf8af356e746"),
    "KDP_b": (f"{S3}/KDP_b_ice/production_ar1083/optic_hse_analysis.json", "eeae75c74237faaae119a87ee484a1a8"),
    "KDP_b_m": (f"{S3}/KDP_b_ice/production_ar1083/optic_hse_minus300meV_analysis.json", "55aa42b894576f8b753a95f61cc344e4"),
    "KDP_b_p": (f"{S3}/KDP_b_ice/production_ar1083/optic_hse_plus300meV_analysis.json", "f65264e60613b51a1ea462a7a149ed9b"),
    # NC scissors of record (+/-0.3 eV values)
    "SC_NO3": ("results/stage2/SA_NO3/scissor_nc.json", "50481a5951658ffa7f858c3721b72183"),
    "SC_H2PO4": ("results/stage2/SA_H2PO4/scissor_nc.json", "ae4f010a8c3393f0edb85c002a13fd66"),
    "SC_ClO4": ("results/stage2/SA_ClO4/scissor_nc.json", "27801a01c0757b71f125b9cb8bd5cafd"),
    "SC_KDP_a": ("results/stage2/KDP_a_Fdd2/scissor_nc.json", "fd09be471d14c40694825f5cc6cbb575"),
    "SC_KDP_b": ("results/stage2/KDP_b_ice/scissor_nc.json", "0fc2dfa514e319fda4f547cd10e5a660"),
    # route-R k-mesh comparison, lf-track map (QE vs ABINIT), shg-track values (check only), literature values
    "KCONV": ("results/conv/compare_SA_H2PO4_k.json", "b2dfe6d770c5fff5a4fdadd29b815ef9"),
    "LFMAP": ("analysis/s2_20261202/lf/candidate_rows_map.json", "8d5d6ec35e7e380fbfc89b5d302e047e"),
    "SHGV": ("analysis/s2_20261202/shg/shg_values.json", "011712e9deac5b467f58cac53534630b"),
    "LITV": ("analysis/s2_20261202/literature/lit_values.json", "4b3dd08b6289b7db9c53b5f9cb637a81"),
    "optics_tools": ("scripts/optics_tools.py", "1196a3febe8477ecc1b953755cdfc899"),
}
# expected system, point group, nband_sum and scissor (Ha) of every optic JSON used (from its row of record and the
# scissor_nc.json files, which are checked below)
EXPECT = {
    "NO3": ("SA_NO3", "m", 924, 0.0597507), "NO3_m": ("SA_NO3", "m", 924, 0.0487259),
    "NO3_p": ("SA_NO3", "m", 924, 0.0707755),
    "H2PO4": ("SA_H2PO4", "m", 1012, 0.044926), "H2PO4_m": ("SA_H2PO4", "m", 1012, 0.0339012),
    "H2PO4_p": ("SA_H2PO4", "m", 1012, 0.0559508), "H2PO4_506": ("SA_H2PO4", "m", 506, 0.044926),
    "H2PO4_759": ("SA_H2PO4", "m", 759, 0.044926),
    "H2PO4_nb14_1012": ("SA_H2PO4", "m", 1012, 0.044926), "H2PO4_nb14_1288": ("SA_H2PO4", "m", 1288, 0.044926),
    "ClO4": ("SA_ClO4", "2", 2024, 0.0440294), "ClO4_m": ("SA_ClO4", "2", 2024, 0.0330046),
    "ClO4_p": ("SA_ClO4", "2", 2024, 0.0550542),
    "KDP_a": ("KDP_a_Fdd2", "mm2", 440, 0.0665493), "KDP_a_m": ("KDP_a_Fdd2", "mm2", 440, 0.0555246),
    "KDP_a_p": ("KDP_a_Fdd2", "mm2", 440, 0.0775741),
    "KDP_b": ("KDP_b_ice", "222", 880, 0.0642709), "KDP_b_m": ("KDP_b_ice", "222", 880, 0.0532461),
    "KDP_b_p": ("KDP_b_ice", "222", 880, 0.0752957),
}
SCISSOR_FILE = {"NO3": "SC_NO3", "H2PO4": "SC_H2PO4", "ClO4": "SC_ClO4", "KDP_a": "SC_KDP_a", "KDP_b": "SC_KDP_b"}
VOIGT = {1: (0, 0), 2: (1, 1), 3: (2, 2), 4: (1, 2), 5: (0, 2), 6: (0, 1)}
M_COMPS = ["d11", "d12", "d13", "d15", "d24", "d26", "d31", "d32", "d33", "d35"]
ZHANG_ROWS = {"d11": 1082, "d12": 1083, "d13": 1084, "d15": 1085, "d24": 1086, "d33": 1087}
# Kleinman partners for point group m with the mirror normal along y (d26 = d12, d35 = d13, d31 = d15, d32 = d24)
KL_PAIRS = [("d12", "d26"), ("d13", "d35"), ("d15", "d31"), ("d24", "d32")]
ROUND_HALF_STEP = 0.005  # Zhang's components are printed to 0.01 pm/V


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


RES = {k: load(k)["results"][0] for k in EXPECT}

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
    b = r["chi2"]["at"]["1064"]
    if abs(b["E_eV"] - 1.1652650187969924) > 1e-12:
        stop(f"{k}: 1064 nm photon energy {b['E_eV']}")
    mods = {c: math.hypot(*v) for c, v in b["d_pm_V"].items()}
    cmax = max(mods, key=mods.get)
    if cmax != b["max_abs_d_component"] or abs(mods[cmax] - b["max_abs_d_pm_V"]) > 1e-12 * mods[cmax]:
        stop(f"{k}: max_abs_d field {b['max_abs_d_pm_V']} {b['max_abs_d_component']} vs {mods[cmax]} {cmax}")
for base, sk in SCISSOR_FILE.items():
    s = load(sk)
    if (s["scissor_Ha"], s["scissor_minus300meV_Ha"], s["scissor_plus300meV_Ha"]) != (
            EXPECT[base][3], EXPECT[base + "_m"][3], EXPECT[base + "_p"][3]):
        stop(f"{sk}: scissors {s['scissor_Ha']} {s['scissor_minus300meV_Ha']} {s['scissor_plus300meV_Ha']}")


def at1064(k):
    return RES[k]["chi2"]["at"]["1064"]


def powder_par(k):
    """scripts/gonogo_table.py powder_par(): optics_tools.tensor() of the Re d items, then optics_tools.powder()"""
    d = tensor([f"{c}={v[0]!r}" for c, v in sorted(at1064(k)["d_pm_V"].items()) if v[0] != 0.0])
    return powder(d)[0]


def d36(k):
    return abs(at1064(k)["kdp"]["d36_t"][0])


def maxd(k):
    return at1064(k)["max_abs_d_pm_V"]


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


def invariants(dv, with_fib=True):
    """Voigt dict of real d -> D = Kleinman symmetrisation; t_i = D_ijj; |D1| = sqrt(3/5)|t|; |D3|^2 = |D|^2 - |D1|^2;
    <d_par^2> exact = (2|D|^2 + 3|t|^2)/35 and (optionally) by optics_tools.powder (40,000 Fibonacci directions)."""
    d = full_tensor(dv)
    D = ksym(d)
    t = np.einsum("ijj->i", D)
    I3 = np.eye(3)
    D1 = (np.einsum("i,jk->ijk", t, I3) + np.einsum("j,ik->ijk", t, I3) + np.einsum("k,ij->ijk", t, I3)) / 5.0
    D3 = D - D1
    nD, n1, n3 = float(np.sqrt((D ** 2).sum())), float(np.sqrt((D1 ** 2).sum())), float(np.sqrt((D3 ** 2).sum()))
    if np.abs(np.einsum("ijj->i", D3)).max() > 1e-13 or abs(n1 - math.sqrt(0.6) * float(np.linalg.norm(t))) > 1e-13:
        stop("l = 1 / l = 3 split")
    if abs(nD ** 2 - n1 ** 2 - n3 ** 2) > 1e-12:
        stop("orthogonality of the l = 1 and l = 3 parts")
    out = dict(t=[float(x) for x in t], norm_D=nD, norm_vector_part=n1, norm_septor_part=n3,
               vector_to_septor=n1 / n3, powder_par_exact=(2 * nD ** 2 + 3 * float(t @ t)) / 35.0,
               norm_d=float(np.sqrt((d ** 2).sum())), norm_nonKleinman_part=float(np.sqrt(((d - D) ** 2).sum())))
    if with_fib:
        out["powder_par_fib"] = powder(d)[0]
        if abs(out["powder_par_fib"] - out["powder_par_exact"]) > 2e-4 * out["powder_par_exact"]:
            stop("Fibonacci vs exact powder average")
    return out


OUT = {"script": "analysis/s2_20261203/derived2/compute_derived2.py", "numpy": np.__version__,
       "python": sys.version.split()[0], "summary_csv": {"lines": SUMMARY_LINES, "md5": SUMMARY_MD5},
       "inputs": {k: {"path": v[0], "md5": v[1]} for k, v in INPUTS.items()}}

# ================================================================= block T
q3 = load("Q3")
R8 = q3["reported"]["R8_section_6_5_test"]
R2 = q3["reported"]["R2_powder_and_max_component"]
R7 = q3["reported"]["R7_gap_evidence_linear"]
T = R8["T_KP"]
T2 = T * T
if abs(T2 - R8["T_KP_squared_powder_intensity_factor"]) > 1e-15:
    stop("T^2 field of RESULT_q3")
if abs(T - R2["R_LF_KP"] / R8["denominator"]["R_LF_KP_KDP_a_nbs440"]) > 1e-15:
    stop("T = R_LF(SA_NO3)/R_LF(KDP_a)")
step1 = load("STEP1")
if step1["R_LF"]["440"]["full_mm2_projected"]["R_LF_KP"] != R8["denominator"]["R_LF_KP_KDP_a_nbs440"] or \
        step1["R_LF_of_record"]["R_LF_KP"] != R8["denominator"]["R_LF_KP_KDP_a_nbs440"]:
    stop("KDP_a denominator of RESULT_q3 vs RESULT_step1_KDPa_mm2.json")
expect_row(618, "SA_NO3", "R_LF_static_LDA_KP_powder", "0.5259")
expect_row(619, "SA_NO3", "R_LF_static_LDA_KP_ratio_T_to_KDP_a", "0.7514")
expect_row(520, "KDP_a_Fdd2", "R_LF_static_LDA_KP_powder", "0.6999")
expect_row(187, "SA_NO3", "powder_SHG_x_KDP_1064nm_production_ar1083", "6.00")
expect_row(188, "SA_NO3", "powder_SHG_x_KDP_measured", "2.5")
expect_row(203, "SA_NO3", "powder_SHG_x_KDP_b_1064nm_production_ar1083", "6.38")
s18 = load("S18")["points"]["1064"]
p6 = load("P6")["powder_ratio"]
P_a = s18["powder_ratio"]
P_b = p6["SA_NO3/KDP_b_ice"]["points"]["1064"]["powder_ratio"]
meas = float(row(188)[2])
if meas != load("S18")["measured"]["value"]:
    stop("measured value of san_powder_benchmark.json vs L188")
# recompute both IPA ratios from the archived optic JSONs (same call chain as L187/L203)
pN, pKa, pKb = powder_par("NO3"), powder_par("KDP_a"), powder_par("KDP_b")
if abs(pN / pKa - P_a) > 1e-12 * P_a or abs(pN / pKb - P_b) > 1e-12 * P_b:
    stop(f"IPA powder ratios: recomputed {pN / pKa} {pN / pKb} vs sources {P_a} {P_b}")
if abs(p6["SA_NO3/KDP_a_Fdd2"]["points"]["1064"]["powder_ratio"] - P_a) > 1e-15:
    stop("kdpb_benchmarks.json SA_NO3/KDP_a vs san_powder_benchmark.json")
est = P_a * T2
# static-point variant (information): P_IPA at the lowest omega of san_powder_benchmark.json (the 'lowest omega 5.02'
# of the L187 note), checked against its own d_par2 fields
s18st = load("S18")["points"]["static"]
P_static = s18st["powder_ratio"]
if abs(s18st["SA_NO3"]["d_par2"] / s18st["KDP_a"]["d_par2"] - P_static) > 1e-12 * P_static or \
        abs(s18st["E_eV_SA_NO3"] - 0.008163) > 1e-12:
    stop("static point of san_powder_benchmark.json")
# R7: R1 = (eps_IPA(w1) - 1)/(eps_DFPT - 1) is IPA over local-field (> 1); the linear analogue of R_LF is 1/R1 and
# the linear analogue of T is T_lin = (1/R1)_SA_NO3 / (1/R1)_KDP_a = R1_KDP_a / R1_SA_NO3
T_lin = {}
for ax in ("xx", "yy", "zz"):
    s0, sh = R7["this_system"]["R1_PBE_sciss0"][ax], R7["this_system"]["R1_PBE_hse"][ax]
    k0, kh = R7["KDP_a"]["R1_PBE_sciss0"][ax], R7["KDP_a"]["R1_PBE_hse"][ax]
    for blk, a0, a1 in (("this_system", s0, sh), ("KDP_a", k0, kh)):
        if abs(R7[blk]["change_rel"][ax] - (a1 / a0 - 1.0)) > 1e-15:
            stop(f"R7 change_rel {blk} {ax}")
    if min(s0, sh, k0, kh) <= 1.0:
        stop(f"R1 <= 1 ({ax}): not IPA over local-field")
    T_lin[ax] = {"sciss0": k0 / s0, "hse": kh / sh, "rel_change_pct": 100.0 * ((kh / sh) / (k0 / s0) - 1.0),
                 "rel_change_from_change_rel_pct": 100.0 * ((1.0 + R7["KDP_a"]["change_rel"][ax])
                                                            / (1.0 + R7["this_system"]["change_rel"][ax]) - 1.0)}
    if abs(T_lin[ax]["rel_change_pct"] - T_lin[ax]["rel_change_from_change_rel_pct"]) > 1e-12:
        stop(f"T_lin change {ax}")
tm = R8["T_matched_band_fractions"]
OUT["T"] = {
    "T": T, "T_squared": T2, "abs_T_minus_1": abs(T - 1.0),
    "R_LF_SA_NO3": R2["R_LF_KP"], "R_LF_KDP_a": R8["denominator"]["R_LF_KP_KDP_a_nbs440"],
    "powder_ratio_IPA_vs_KDP_a_1064": P_a, "powder_ratio_IPA_vs_KDP_b_1064": P_b,
    "powder_ratio_IPA_vs_KDP_a_recomputed": pN / pKa, "powder_ratio_IPA_vs_KDP_b_recomputed": pN / pKb,
    "measured": meas,
    "IPA_vs_KDP_a_over_measured": P_a / meas, "IPA_vs_KDP_b_over_measured": P_b / meas,
    "IPA_vs_KDP_a_over_measured_source": s18["ratio_to_measured"],
    "IPA_vs_KDP_b_over_measured_source": p6["SA_NO3/KDP_b_ice"]["points"]["1064"]["ratio_to_measured"],
    "T2_scaled_vs_KDP_a": est, "T2_scaled_vs_KDP_a_over_measured": est / meas,
    "T2_scaled_change_rel_pct": 100.0 * (T2 - 1.0),
    "variants_information": {
        "T_matched_band_fractions": {k: v["T"] for k, v in tm.items()},
        "T2_scaled_matched_band_fractions": {k: P_a * v["T"] ** 2 for k, v in tm.items()},
        "T_PEAD_both": R8["T_PEAD_both"]["T"],
        "T2_scaled_PEAD_both": P_a * R8["T_PEAD_both"]["T"] ** 2,
        "powder_ratio_IPA_vs_KDP_a_static_point": P_static,
        "static_point_E_eV": s18st["E_eV_SA_NO3"],
        "T2_scaled_static_point": P_static * T2,
    },
    "R7_indicative_gap_bound_R1_difference_pct": {ax: 100.0 * v for ax, v in R7["indicative_bound_on_T_rel"].items()},
    "R7_T_lin": T_lin,
    "R7_change_rel_SA_NO3_pct": {ax: 100.0 * v for ax, v in R7["this_system"]["change_rel"].items()},
    "R7_change_rel_KDP_a_pct": {ax: 100.0 * v for ax, v in R7["KDP_a"]["change_rel"].items()},
}
for ax in ("xx", "yy", "zz"):
    dd = R7["this_system"]["change_rel"][ax] - R7["KDP_a"]["change_rel"][ax]
    if abs(dd - R7["indicative_bound_on_T_rel"][ax]) > 1e-15:
        stop(f"R7 indicative bound {ax}")
    if abs(R8["beside_it"]["R7_indicative_bound_on_T_rel"][ax] - R7["indicative_bound_on_T_rel"][ax]) > 0:
        stop(f"R7 copy in R8 {ax}")

# ================================================================= block zhang
zd = {}
for c, n in ZHANG_ROWS.items():
    r = expect_row(n, "SA_NO3", f"{c}_1064nm_calc_Zhang2026")
    if r[3] != "pm/V":
        stop(f"L{n} unit {r[3]}")
    zd[c] = float(r[2])
litv = {(v["system"], v["quantity"]): v for v in load("LITV")["values"]}
for c, n in ZHANG_ROWS.items():
    v = litv.get(("SA_NO3", f"{c}_1064nm_calc_Zhang2026"))
    if v is None or float(v["value"]) != zd[c]:
        stop(f"lit_values.json vs L{n} for {c}")


def complete(dv, mode):
    """Kleinman completion of a point-group-m Voigt set: 'first' fills d26, d35, d31, d32 from d12, d13, d15, d24;
    'second' fills d12, d13, d15, d24 from d26, d35, d31, d32"""
    out = dict(dv)
    for a, b in KL_PAIRS:
        if mode == "first":
            out[b] = dv[a]
        else:
            out[a] = dv[b]
    return out


ZK = complete(zd, "first")
zinv = invariants(ZK)
# input-rounding sensitivity: each printed component varied over 5 points in [-0.005, +0.005] (5^6 grid), exact
# powder formula; min/max of every invariant and of every ratio to ours
ours_d = {c: v[0] for c, v in at1064("NO3")["d_pm_V"].items() if c in M_COMPS}
oinv = invariants(ours_d)
o1 = invariants(complete(ours_d, "first"), with_fib=False)
o2 = invariants(complete(ours_d, "second"), with_fib=False)
# checks against the shg track (full precision) and rows L694-L696, L635
sv = load("SHGV")["sources"]["NO3"]["points"]["1064"]
for key, ref in (("norm_vector_part", sv["invariants"]["norm_vector_part"]),
                 ("norm_septor_part", sv["invariants"]["norm_septor_part"]),
                 ("powder_par_exact", sv["invariants"]["powder_par_exact"]), ("powder_par_fib", sv["powder_par"])):
    if abs(oinv[key] - ref) > 1e-12 * abs(ref):
        stop(f"ours {key} {oinv[key]} vs shg_values.json {ref}")
for key, var, ref in (("norm_vector_part", o1, "variant_first_members_d12_d13_d15_d24"),
                      ("norm_vector_part", o2, "variant_second_members_d26_d35_d31_d32"),
                      ("norm_septor_part", o1, "variant_first_members_d12_d13_d15_d24"),
                      ("norm_septor_part", o2, "variant_second_members_d26_d35_d31_d32"),
                      ("powder_par_exact", o1, "variant_first_members_d12_d13_d15_d24"),
                      ("powder_par_exact", o2, "variant_second_members_d26_d35_d31_d32")):
    if abs(var[key] - sv["invariants"][ref][key]) > 1e-12 * abs(var[key]):
        stop(f"ours variant {ref} {key}")
expect_row(694, "SA_NO3", "d_par_sq_powder_1064nm_production_ar1083", "0.37325")
expect_row(695, "SA_NO3", "d_Kleinman_sym_vector_part_norm_1064nm_production_ar1083", "0.6080")
expect_row(696, "SA_NO3", "d_Kleinman_sym_septor_part_norm_1064nm_production_ar1083", "2.2887")
expect_row(635, "SA_NO3", "d_eff_rms_par_powder_1064nm_production_ar1083", "0.6109")

ratios = {
    "d_par_sq": zinv["powder_par_exact"] / oinv["powder_par_exact"],
    "d_eff_rms": math.sqrt(zinv["powder_par_exact"]) / math.sqrt(oinv["powder_par_exact"]),
    "d_par_sq_fib": zinv["powder_par_fib"] / oinv["powder_par_fib"],
    "vector": zinv["norm_vector_part"] / oinv["norm_vector_part"],
    "septor": zinv["norm_septor_part"] / oinv["norm_septor_part"],
    "vector_to_septor": zinv["vector_to_septor"] / oinv["vector_to_septor"],
}
ratios_variants = {
    "first_members": {"d_par_sq": zinv["powder_par_exact"] / o1["powder_par_exact"],
                      "vector": zinv["norm_vector_part"] / o1["norm_vector_part"],
                      "septor": zinv["norm_septor_part"] / o1["norm_septor_part"]},
    "second_members": {"d_par_sq": zinv["powder_par_exact"] / o2["powder_par_exact"],
                       "vector": zinv["norm_vector_part"] / o2["norm_vector_part"],
                       "septor": zinv["norm_septor_part"] / o2["norm_septor_part"]},
}
grid = {"powder_par_exact": [], "norm_vector_part": [], "norm_septor_part": [], "d_eff_rms": []}
steps = [-ROUND_HALF_STEP, -ROUND_HALF_STEP / 2, 0.0, ROUND_HALF_STEP / 2, ROUND_HALF_STEP]
comps6 = list(ZHANG_ROWS)
for deltas in itertools.product(steps, repeat=6):
    dv = complete({c: zd[c] + dx for c, dx in zip(comps6, deltas)}, "first")
    iv = invariants(dv, with_fib=False)
    grid["powder_par_exact"].append(iv["powder_par_exact"])
    grid["norm_vector_part"].append(iv["norm_vector_part"])
    grid["norm_septor_part"].append(iv["norm_septor_part"])
    grid["d_eff_rms"].append(math.sqrt(iv["powder_par_exact"]))
rng = {k: [min(v), max(v)] for k, v in grid.items()}


def d_par_max(dv):
    """max over unit vectors n of |sum_ijk n_i n_j n_k d_ijk| for a real Voigt dict (only the Kleinman-symmetric part
    enters); 400,000 Fibonacci directions, then Nelder-Mead in (theta, phi) from the 40 best; returns the value, the
    direction (sign chosen with n_x >= 0) and the stationarity residual |D:nn - lambda n|"""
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


dpm = d_par_max(ours_d)
# complex variant (information): |sum n n n d| with d = Re d + i Im d along the direction of the Re d maximum
_dc = full_tensor({c: v[0] for c, v in at1064("NO3")["d_pm_V"].items() if c in M_COMPS}) + \
    1j * full_tensor({c: v[1] for c, v in at1064("NO3")["d_pm_V"].items() if c in M_COMPS})
_Dc = ksym(_dc.real) + 1j * ksym(_dc.imag)
_n = np.array(dpm["direction"])
dpm_c = float(abs(np.einsum("ijk,i,j,k->", _Dc, _n, _n, _n)))
OUT["zhang_max_d_par"] = {
    "ours_Re_d_1064": dpm,
    "ours_complex_abs_d_par_along_the_same_direction": dpm_c,
    "zhang_abs_d11": abs(zd["d11"]),
    "zhang_abs_d11_over_ours_max_abs_d_par": abs(zd["d11"]) / dpm["max_abs_d_par"],
    "ours_max_abs_d_il_component_modulus": maxd("NO3"),
    "ours_max_abs_d_par_over_max_abs_d_il": dpm["max_abs_d_par"] / maxd("NO3"),
}
if not abs(zd["d11"]) > dpm["max_abs_d_par"]:
    stop("Zhang |d11| does not exceed our max |d_par|; the frame-only argument would not hold")
OUT["zhang"] = {
    "components_rows": {c: [n, zd[c]] for c, n in ZHANG_ROWS.items()},
    "kleinman_completed": ZK,
    "invariants": zinv,
    "d_eff_rms_par": math.sqrt(zinv["powder_par_exact"]),
    "rounding_range_5pow6_grid": rng,
    "ratio_rounding_range": {
        "d_par_sq": [rng["powder_par_exact"][0] / oinv["powder_par_exact"],
                     rng["powder_par_exact"][1] / oinv["powder_par_exact"]],
        "vector": [rng["norm_vector_part"][0] / oinv["norm_vector_part"],
                   rng["norm_vector_part"][1] / oinv["norm_vector_part"]],
        "septor": [rng["norm_septor_part"][0] / oinv["norm_septor_part"],
                   rng["norm_septor_part"][1] / oinv["norm_septor_part"]],
    },
    "ours": {"Re_d_1064": ours_d, "invariants": oinv, "variant_first_members": o1, "variant_second_members": o2,
             "d_eff_rms_par": math.sqrt(oinv["powder_par_exact"]),
             "d_eff_rms_par_fib": math.sqrt(oinv["powder_par_fib"])},
    "ratios_zhang_over_ours": ratios,
    "ratios_zhang_over_ours_variants": ratios_variants,
}

# ================================================================= blocks sciss and spread
SALTS = {"NO3": "SA_NO3", "H2PO4": "SA_H2PO4", "ClO4": "SA_ClO4"}
KDPS = {"KDP_a": "KDP_a_Fdd2", "KDP_b": "KDP_b_ice"}
POW = {k: powder_par(k) for k in EXPECT if not k.startswith("H2PO4_5") and not k.startswith("H2PO4_7")
       and not k.startswith("H2PO4_nb14")}
sc = {}
for s in SALTS:
    for kk in KDPS:
        ent = {}
        for sh in ("", "_m", "_p"):
            ent["maxd_over_d36" + sh] = maxd(s + sh) / d36(kk + sh)
            ent["powder_ratio" + sh] = POW[s + sh] / POW[kk + sh]
        for q in ("maxd_over_d36", "powder_ratio"):
            ent[q + "_change_minus300_pct"] = 100.0 * (ent[q + "_m"] / ent[q] - 1.0)
            ent[q + "_change_plus300_pct"] = 100.0 * (ent[q + "_p"] / ent[q] - 1.0)
        ent["salt_maxd_component"] = {sh or "_0": at1064(s + sh)["max_abs_d_component"] for sh in ("", "_m", "_p")}
        sc[f"{s}/{kk}"] = ent
# cross-checks against the files of record that already hold some of these numbers
for s, kk, key in (("NO3", "KDP_b", "SA_NO3_plus300meV/KDP_b_ice_plus300meV"),
                   ("NO3", "KDP_b", "SA_NO3_minus300meV/KDP_b_ice_minus300meV")):
    ref = p6[key]["points"]["1064"]["powder_ratio"]
    got = sc[f"{s}/{kk}"]["powder_ratio_p" if "plus" in key else "powder_ratio_m"]
    if abs(ref - got) > 1e-12 * ref:
        stop(f"like-for-like {key}: {got} vs kdpb_benchmarks.json {ref}")
spread = {
    "d36_KDP_a": d36("KDP_a"), "d36_KDP_b": d36("KDP_b"),
    "powder_KDP_a": POW["KDP_a"], "powder_KDP_b": POW["KDP_b"],
    "maxd_ratio_b_over_a_minus_1_pct": 100.0 * (d36("KDP_a") / d36("KDP_b") - 1.0),
    "powder_ratio_b_over_a_minus_1_pct": 100.0 * (POW["KDP_a"] / POW["KDP_b"] - 1.0),
    "kdp_b_d36_over_kdp_a_minus_1_pct": 100.0 * (d36("KDP_b") / d36("KDP_a") - 1.0),
    "kdp_b_powder_over_kdp_a_minus_1_pct": 100.0 * (POW["KDP_b"] / POW["KDP_a"] - 1.0),
    "per_salt": {},
}
for s in SALTS:
    a, b = sc[f"{s}/KDP_a"], sc[f"{s}/KDP_b"]
    m_ = 100.0 * (b["maxd_over_d36"] / a["maxd_over_d36"] - 1.0)
    p_ = 100.0 * (b["powder_ratio"] / a["powder_ratio"] - 1.0)
    spread["per_salt"][s] = {"maxd": m_, "powder": p_}
    if abs(m_ - spread["maxd_ratio_b_over_a_minus_1_pct"]) > 1e-10 or \
            abs(p_ - spread["powder_ratio_b_over_a_minus_1_pct"]) > 1e-10:
        stop(f"KDP spread not salt-independent for {s}")
if abs(load("P6")["KDP_b_over_KDP_a_d36"]["1064"] - d36("KDP_b") / d36("KDP_a")) > 1e-15:
    stop("KDP_b_over_KDP_a_d36 of kdpb_benchmarks.json")
OUT["sciss"] = sc
OUT["spread"] = spread

# ================================================================= block band (SA_H2PO4 powder ratio vs KDP_a)
pb = {n: powder_par(k) / POW["KDP_a"] for n, k in ((506, "H2PO4_506"), (759, "H2PO4_759"), (1012, "H2PO4"))}
OUT["band"] = {
    "powder_ratio_vs_KDP_a": pb,
    "powder_ratio_vs_KDP_b": {n: v * POW["KDP_a"] / POW["KDP_b"] for n, v in pb.items()},
    "rel_change_506_1012_pct": 100.0 * (pb[1012] - pb[506]) / pb[1012],
    "rel_change_759_1012_pct": 100.0 * (pb[1012] - pb[759]) / pb[1012],
    "rel_change_506_759_pct": 100.0 * (pb[759] - pb[506]) / pb[759],
    "maxd": {506: maxd("H2PO4_506"), 759: maxd("H2PO4_759"), 1012: maxd("H2PO4")},
}
# nb14 EVK (nband 1420, converged 1288): beyond the production nband_sum; its 1012 tensor must equal the production one
for c, v in at1064("H2PO4")["d_pm_V"].items():
    w = at1064("H2PO4_nb14_1012")["d_pm_V"][c]
    if abs(v[0] - w[0]) > 1e-12 * maxd("H2PO4") or abs(v[1] - w[1]) > 1e-12 * maxd("H2PO4"):
        stop(f"nb14 1012 vs production 1012 tensor ({c})")
p12, p13 = powder_par("H2PO4_nb14_1012") / POW["KDP_a"], powder_par("H2PO4_nb14_1288") / POW["KDP_a"]
if abs(p12 - pb[1012]) > 1e-12 * pb[1012]:
    stop("nb14 1012 powder ratio vs production 1012")
OUT["band"]["nb14"] = {
    "powder_ratio_vs_KDP_a": {1012: p12, 1288: p13},
    "powder_ratio_vs_KDP_b": {1012: p12 * POW["KDP_a"] / POW["KDP_b"], 1288: p13 * POW["KDP_a"] / POW["KDP_b"]},
    "rel_change_1012_1288_pct": 100.0 * (p13 - p12) / p13,
    "maxd": {1012: maxd("H2PO4_nb14_1012"), 1288: maxd("H2PO4_nb14_1288")},
    "maxd_rel_change_1012_1288_pct": 100.0 * (maxd("H2PO4_nb14_1288") - maxd("H2PO4_nb14_1012"))
    / maxd("H2PO4_nb14_1288"),
}
expect_row(242, "SA_H2PO4", "nband_sum_rel_change_max_abs_d_1064nm_nb14_1012_1288_ar1083", "-1.04")
if f'{OUT["band"]["nb14"]["maxd_rel_change_1012_1288_pct"]:.2f}' != "-1.04":
    stop("L242 not reproduced from the nb14 JSONs")

# ================================================================= block kconv (route R)
kc = load("KCONV")["compare"]
r0, r1 = kc["rows"]
if r0["kmesh"] != [7, 3, 3] or r1["kmesh"] != [10, 5, 5] or r0["value"] != 63 or r1["value"] != 250:
    stop("compare_SA_H2PO4_k.json rows")
d31a, d31b = r0["metrics"]["d"]["d31"][0], r1["metrics"]["d"]["d31"][0]
v_fail = [v for v in kc["verdicts"] if v["criterion"].startswith("each |d_il|")][0]
comp_changes = {}
for c, v in r0["metrics"]["d"].items():
    if v[0] != 0.0 and abs(complex(*v)) > 0.1 * r0["metrics"]["maxd"]:
        comp_changes[c] = 100.0 * (abs(complex(*r1["metrics"]["d"][c])) - abs(complex(*v))) / abs(complex(*v))
cmax = max(comp_changes, key=lambda c: abs(comp_changes[c]))
if cmax != "d31" or abs(abs(comp_changes[cmax]) - 100.0 * v_fail["value"]) > 1e-10 or \
        abs(r1["vs_previous"]["d_rel_max"] - v_fail["value"]) > 0:
    stop(f"k-mesh: largest component change {cmax} {comp_changes[cmax]} vs verdict {v_fail['value']}")
OUT["kconv"] = {
    "d31_Re_k63": d31a, "d31_Re_k250": d31b,
    "d31_rel_change_Re_pct": 100.0 * (d31b - d31a) / d31a,
    "d31_rel_change_abs_pct": 100.0 * (abs(complex(*r1["metrics"]["d"]["d31"])) - abs(complex(*r0["metrics"]["d"]["d31"])))
    / abs(complex(*r0["metrics"]["d"]["d31"])),
    "verdict_each_component_value": v_fail["value"],
    "maxd_k63": r0["metrics"]["maxd"], "maxd_k250": r1["metrics"]["maxd"],
    "d31_abs_rel_to_maxd_k63": abs(complex(*r0["metrics"]["d"]["d31"])) / r0["metrics"]["maxd"],
    "component_changes_abs_pct_above_10pct_of_max": comp_changes,
}
expect_row(67, "SA_H2PO4", "conv_k_maxd_rel_change_63_250", "0.46")

# ================================================================= block qeab
lfm = load("LFMAP")
qa = lfm["qe_minus_abinit_points"]
mx = max(qa, key=lambda s: abs(qa[s]))
salts_only = {s: v for s, v in qa.items() if s.startswith("SA_")}
mxs = max(salts_only, key=lambda s: abs(salts_only[s]))
OUT["qeab"] = {"qe_minus_abinit_points": qa, "max_abs": abs(qa[mx]), "max_abs_system": mx,
               "max_abs_salts_only": abs(salts_only[mxs]), "max_abs_salts_only_system": mxs}

text = json.dumps(OUT, indent=1, sort_keys=True) + "\n"
if A.check:
    old = open(A.out).read()
    if old != text:
        stop(f"--check: {A.out} differs from the recomputation")
    print(f"check OK: {A.out} reproduced byte for byte")
else:
    with open(A.out, "w") as fh:
        fh.write(text)
    print(f"wrote {A.out} (md5 {hashlib.md5(text.encode()).hexdigest()})")
