#!/usr/bin/env python3
"""independent_check.py -- independent check of the S2 'derived2' values (stdlib only; no numpy, no optics_tools).

Recomputes every quantity behind the derived2 candidate rows from the source files by a separate route and compares:
  * powder averages by the exact pairing sum <d_par^2> = (2|D|^2 + 3|t|^2)/35 with D_ijk = (d_ijk + d_jki + d_kij)/3
    written out in plain Python (compute_derived2.py uses numpy, the 6-permutation average and the 40,000-direction
    Fibonacci average of scripts/optics_tools.py);
  * vector / septor norms from |D1|^2 = (3/5)|t|^2 and |D3|^2 = |D|^2 - |D1|^2, and, for point group m, from the
    explicit D components (D_xxx = d11, D_xyy = (d12 + 2 d26)/3, D_xzz = (d13 + 2 d35)/3, D_xxz = (2 d15 + d31)/3,
    D_yyz = (2 d24 + d32)/3, D_zzz = d33) with their 27-entry multiplicities;
  * every ratio, change and T^2 by direct arithmetic on the source JSON fields; the linear analogue of T from the R1
    values themselves (T_lin = R1_KDP_a / R1_SA_NO3);
  * max over directions of |d_par(n)| for the point-group-m tensor by a one-dimensional reduction: with
    n = (c p_x, s, c p_z), p = (cos psi, 0, sin psi), d_par = c^3 F(psi) + 3 c (1 - c^2) g(psi); for each psi the best c
    is c = 1 (|F|) or the interior stationary point c^2 = g / (3 g - F) (|d_par| = 2 |g| c); psi scanned on 720,000
    points and refined by golden section (compute_derived2.py: 400,000 Fibonacci directions + Nelder-Mead, scipy);
  * the values printed in earlier notes, RESULT files, the lf README table and GONOGO_TABLE.md (string comparison after
    rounding half-up to the printed decimals).
It also writes the expected value string of every candidate row (its own rounding, Decimal half-up), which
make_rows.py must reproduce exactly.

usage: python3 -I independent_check.py --root ROOT --values derived2_values.json --out independent_check.json
ROOT holds the inputs at their repository-relative paths (the repository itself, or the piserver mirror).
Exit status 1 on any failed check.
"""
import argparse
import csv
import hashlib
import json
import math
import os
import re
import sys
from decimal import Decimal, ROUND_HALF_UP

ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True)
ap.add_argument("--values", required=True)
ap.add_argument("--out", required=True)
A = ap.parse_args()

S3 = "results/stage3"
SRC = {
    "Q3": ("validation/lf_chi2_pilot/RESULT_q3_SA_NO3.json", "f8b589f6a96d459c4442a0cc85629f72"),
    "STEP1": ("validation/lf_chi2_pilot/RESULT_step1_KDPa_mm2.json", "fb2ee3c1f0116d9b43cf9a31767b94b9"),
    "S18": ("validation/optic1083/s18/san_powder_benchmark.json", "9ae95f520d2955cc0169a3bd7a392928"),
    "P6": ("validation/optic1083/p6/kdpb_benchmarks.json", "e956cd44a205e2b4834f823a93d12dbd"),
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
    "KCONV": ("results/conv/compare_SA_H2PO4_k.json", "b2dfe6d770c5fff5a4fdadd29b815ef9"),
    "LFMAP": ("analysis/s2_20261202/lf/candidate_rows_map.json", "8d5d6ec35e7e380fbfc89b5d302e047e"),
    "LFREADME": ("analysis/s2_20261202/lf/README.md", "ea39de689c930b7109b5a8dc020f45c9"),
    "SHGV": ("analysis/s2_20261202/shg/shg_values.json", "011712e9deac5b467f58cac53534630b"),
    "GONOGO": ("reports/gonogo/GONOGO_TABLE.md", "2b52a6af3e825c5c59c5da2e2f8a7967"),
}
SUMMARY, SUMMARY_LINES, SUMMARY_MD5 = "results/summary.csv", 1099, "e9da6ff2addd8b5ff142fc9621ddac94"

CHECKS = []


def md5b(b):
    return hashlib.md5(b).hexdigest()


def rd(rel, mode="rb"):
    with open(os.path.join(A.root, rel), mode) as fh:
        return fh.read()


for k, (rel, m) in SRC.items():
    got = md5b(rd(rel))
    if got != m:
        sys.exit(f"STOP: md5 of {rel} is {got}, expected {m}")
raw = rd(SUMMARY)
LINES = raw.splitlines(keepends=True)
if md5b(b"".join(LINES[:SUMMARY_LINES])) != SUMMARY_MD5:
    sys.exit("STOP: summary.csv first 1099 lines md5")
J = {k: json.loads(rd(v[0]).decode()) for k, v in SRC.items() if v[0].endswith(".json")}
TXT = {k: rd(v[0]).decode() for k, v in SRC.items() if v[0].endswith(".md")}
VAL = json.loads(open(A.values).read())


def row(n):
    return next(csv.reader([LINES[n - 1].decode().rstrip("\r\n")]))


def rhu(x, n):
    """round half-up to n decimals from the shortest repr of x; returns (string, near_tie)"""
    q = Decimal(1).scaleb(-n)
    d = Decimal(repr(x))
    s = d.quantize(q, rounding=ROUND_HALF_UP)
    frac = abs(d * (Decimal(10) ** n)) % 1
    return format(s, "f"), abs(frac - Decimal("0.5")) < Decimal("1e-6")


def signed(x, n):
    s, tie = rhu(x, n)
    if not s.startswith("-"):
        s = "+" + s
    return s, tie


def check(name, expected, got, kind="eq", tol=0.0):
    if kind == "eq":
        ok = expected == got
    elif kind == "rel":
        ok = abs(got - expected) <= tol * abs(expected)
    elif kind == "abs":
        ok = abs(got - expected) <= tol
    elif kind == "in":
        ok = expected in got
        got = "(text)" if ok else "(not found)"
    else:
        raise ValueError(kind)
    CHECKS.append({"check": name, "expected": expected, "got": got, "kind": kind, "tol": tol, "pass": bool(ok)})
    return ok


# ------------------------------------------------------------------ tensor helpers (plain Python)
VOIGT = {1: (0, 0), 2: (1, 1), 3: (2, 2), 4: (1, 2), 5: (0, 2), 6: (0, 1)}


def full(dv):
    d = [[[0.0] * 3 for _ in range(3)] for _ in range(3)]
    for c, v in dv.items():
        i = int(c[1]) - 1
        j, k = VOIGT[int(c[2])]
        d[i][j][k] = v
        d[i][k][j] = v
    return d


def inv(dv):
    d = full(dv)
    D = [[[(d[i][j][k] + d[j][k][i] + d[k][i][j]) / 3.0 for k in range(3)] for j in range(3)] for i in range(3)]
    t = [sum(D[i][j][j] for j in range(3)) for i in range(3)]
    nD2 = sum(D[i][j][k] ** 2 for i in range(3) for j in range(3) for k in range(3))
    t2 = sum(x * x for x in t)
    n1 = math.sqrt(0.6 * t2)
    n3 = math.sqrt(nD2 - 0.6 * t2)
    return {"powder": (2 * nD2 + 3 * t2) / 35.0, "vector": n1, "septor": n3, "normD": math.sqrt(nD2), "t": t}


def inv_m_explicit(dv):
    """point group m (mirror normal y): explicit Kleinman components, 27-entry multiplicities"""
    Dxxx = dv["d11"]
    Dxyy = (dv["d12"] + 2 * dv["d26"]) / 3
    Dxzz = (dv["d13"] + 2 * dv["d35"]) / 3
    Dxxz = (2 * dv["d15"] + dv["d31"]) / 3
    Dyyz = (2 * dv["d24"] + dv["d32"]) / 3
    Dzzz = dv["d33"]
    nD2 = Dxxx ** 2 + Dzzz ** 2 + 3 * (Dxyy ** 2 + Dxzz ** 2 + Dxxz ** 2 + Dyyz ** 2)
    tx, tz = Dxxx + Dxyy + Dxzz, Dxxz + Dyyz + Dzzz
    t2 = tx * tx + tz * tz
    return {"powder": (2 * nD2 + 3 * t2) / 35.0, "vector": math.sqrt(0.6 * t2), "septor": math.sqrt(nD2 - 0.6 * t2)}


def at(k):
    return J[k]["results"][0]["chi2"]["at"]["1064"]


def re_d(k):
    return {c: v[0] for c, v in at(k)["d_pm_V"].items() if v[0] != 0.0}


def powder(k):
    return inv(re_d(k))["powder"]


def maxd(k):
    return max(math.hypot(*v) for v in at(k)["d_pm_V"].values())


def d36(k):
    return abs(at(k)["kdp"]["d36_t"][0])


EXP = {}  # expected row value strings: "system|quantity" -> value


def expect(system, quantity, value):
    key = f"{system}|{quantity}"
    if key in EXP:
        sys.exit(f"STOP: duplicate expected row {key}")
    EXP[key] = value


TIES = []


def r(x, n, name):
    s, tie = rhu(x, n)
    if tie:
        TIES.append(name)
    return s


def rs(x, n, name):
    s, tie = signed(x, n)
    if tie:
        TIES.append(name)
    return s


# ================================================================== T block
q3 = J["Q3"]["reported"]
T = q3["R2_powder_and_max_component"]["R_LF_KP"] / J["STEP1"]["R_LF"]["440"]["full_mm2_projected"]["R_LF_KP"]
check("T = R_LF(SA_NO3)/R_LF(KDP_a) vs RESULT_q3 T_KP", q3["R8_section_6_5_test"]["T_KP"], T, "rel", 1e-14)
check("T vs derived2", VAL["T"]["T"], T, "rel", 1e-14)
T2 = T * T
check("T^2 vs derived2", VAL["T"]["T_squared"], T2, "rel", 1e-14)
pN, pKa, pKb = powder("NO3"), powder("KDP_a"), powder("KDP_b")
Pa_exact, Pb_exact = pN / pKa, pN / pKb
Pa_src = J["S18"]["points"]["1064"]["powder_ratio"]
Pb_src = J["P6"]["powder_ratio"]["SA_NO3/KDP_b_ice"]["points"]["1064"]["powder_ratio"]
check("exact-sum SA_NO3/KDP_a powder ratio vs san_powder_benchmark.json (Fibonacci)", Pa_src, Pa_exact, "rel", 2e-6)
check("exact-sum SA_NO3/KDP_b powder ratio vs kdpb_benchmarks.json (Fibonacci)", Pb_src, Pb_exact, "rel", 2e-6)
meas = float(row(188)[2])
check("L188 measured", 2.5, meas)
est = Pa_src * T2
check("T^2-scaled estimate vs derived2", VAL["T"]["T2_scaled_vs_KDP_a"], est, "rel", 1e-14)
check("T^2-scaled estimate with the exact-sum ratio (2 decimals)", r(est, 2, "est"), r(Pa_exact * T2, 2, "est_exact"))
expect("SA_NO3", "R_LF_static_LDA_KP_ratio_T_squared_to_KDP_a", r(T2, 4, "T2"))
expect("SA_NO3", "powder_SHG_x_KDP_1064nm_LF_static_T2_scaled_estimate_production_ar1083", r(est, 2, "est"))
expect("SA_NO3", "powder_SHG_x_KDP_1064nm_LF_static_T2_scaled_estimate_over_measured_production_ar1083",
       r(est / meas, 2, "est/meas"))
expect("SA_NO3", "powder_SHG_x_KDP_1064nm_over_measured_production_ar1083", r(Pa_src / meas, 2, "Pa/meas"))
expect("SA_NO3", "powder_SHG_x_KDP_b_1064nm_over_measured_production_ar1083", r(Pb_src / meas, 2, "Pb/meas"))
R7 = q3["R7_gap_evidence_linear"]
bound = [100 * (R7["this_system"]["change_rel"][a] - R7["KDP_a"]["change_rel"][a]) for a in ("xx", "yy", "zz")]
# R7 change_rel recomputed from the R1 values printed beside them
for a in ("xx", "yy", "zz"):
    for blk in ("this_system", "KDP_a"):
        b = R7[blk]
        check(f"R7 {blk} change_rel {a} = R1_hse/R1_sciss0 - 1", b["change_rel"][a],
              b["R1_PBE_hse"][a] / b["R1_PBE_sciss0"][a] - 1, "rel", 1e-12)
expect("SA_NO3", "R_LF_static_LDA_KP_ratio_T_indicative_gap_bound_R1_xx_yy_zz",
       "/".join(r(x, 2, "R7") for x in bound))
# R1 = (eps_IPA - 1)/(eps_DFPT - 1) is IPA over local-field (> 1); it falls at the HSE scissor on both sides, so the
# linear analogue of T, T_lin = (1/R1)_SA / (1/R1)_KDP_a = R1_KDP_a / R1_SA, rises
AX = ("xx", "yy", "zz")
check("R1 > 1 on both sides and at both scissors (IPA over local-field)", True,
      all(R7[b][f][a] > 1.0 for b in ("this_system", "KDP_a") for f in ("R1_PBE_sciss0", "R1_PBE_hse") for a in AX))
check("R1 falls from scissor 0 to the HSE scissor (SA_NO3 and KDP_a, every axis label)", True,
      all(R7[b]["R1_PBE_hse"][a] < R7[b]["R1_PBE_sciss0"][a] for b in ("this_system", "KDP_a") for a in AX))
tlin = {}
for a in AX:
    t0 = R7["KDP_a"]["R1_PBE_sciss0"][a] / R7["this_system"]["R1_PBE_sciss0"][a]
    t1 = R7["KDP_a"]["R1_PBE_hse"][a] / R7["this_system"]["R1_PBE_hse"][a]
    tlin[a] = 100 * (t1 / t0 - 1)
    check(f"T_lin change {a} vs derived2", VAL["T"]["R7_T_lin"][a]["rel_change_pct"], tlin[a], "abs", 1e-12)
    check(f"R7 bound {a} vs derived2", VAL["T"]["R7_indicative_gap_bound_R1_difference_pct"][a], bound[AX.index(a)],
          "abs", 1e-12)
check("T_lin rises at the HSE scissor (every axis label)", True, all(tlin[a] > 0 for a in AX))
expect("SA_NO3", "R_LF_linear_PBE_ratio_T_lin_to_KDP_a_rel_change_sciss0_to_HSE_xx_yy_zz",
       "/".join(rs(tlin[a], 2, "Tlin") for a in AX))
# static-point variant of the T^2-scaled estimate (information, in the estimate row's note)
st = J["S18"]["points"]["static"]
P_st = st["SA_NO3"]["d_par2"] / st["KDP_a"]["d_par2"]
check("static-point powder ratio = d_par2 ratio (san_powder_benchmark.json)", st["powder_ratio"], P_st, "rel", 1e-12)
check("static-point variant vs derived2", VAL["T"]["variants_information"]["T2_scaled_static_point"], P_st * T2,
      "rel", 1e-12)
check("L187 note prints the lowest-omega ratio", f"lowest omega {r(P_st, 2, 'x')} (x{r(P_st / meas, 2, 'x')}",
      row(187)[8], "in")
n619 = row(619)[8]
check("L619 note prints T^2", f"T^2 = {r(T2, 4, 'x')}", n619, "in")
check("L619 note prints the R7 bound", "R7 indicative gap bound on T (linear evidence, xx/yy/zz): " +
      "/".join(r(x, 2, "x") for x in bound) + " %", n619, "in")
tm = q3["R8_section_6_5_test"]["T_matched_band_fractions"]
check("L619 note prints T at matched band fractions",
      "0.7514/" + r(tm["693/330"]["T"], 4, "x") + "/" + r(tm["462/220"]["T"], 4, "x"), n619, "in")
check("L619 note prints T with both PEAD numerators", "T with both PEAD numerators " +
      r(q3["R8_section_6_5_test"]["T_PEAD_both"]["T"], 4, "x"), n619, "in")
check("L187 note prints computed / measured", f"computed / measured = {r(Pa_src / meas, 2, 'x')}", row(187)[8], "in")
check("GONOGO prints IPA vs KDP_a / measured", f"| 6.00 x KDP | {r(Pa_src / meas, 2, 'x')} x measured |",
      TXT["GONOGO"], "in")
check("GONOGO prints IPA vs KDP_b / measured", f"| 6.38 x KDP | {r(Pb_src / meas, 2, 'x')} x measured |",
      TXT["GONOGO"], "in")
check("GONOGO prints the KDP_a intensity factor R_LF^2", "its square, " +
      r(J["STEP1"]["R_LF"]["440"]["full_mm2_projected"]["R_LF_KP"] ** 2, 3, "x"), TXT["GONOGO"], "in")
check("L187 value", row(187)[2], r(Pa_src, 2, "x"))
check("L203 value", row(203)[2], r(Pb_src, 2, "x"))
check("L618 value", row(618)[2], r(q3["R2_powder_and_max_component"]["R_LF_KP"], 4, "x"))
check("L520 value", row(520)[2], r(J["STEP1"]["R_LF"]["440"]["full_mm2_projected"]["R_LF_KP"], 4, "x"))
check("L619 value", row(619)[2], r(T, 4, "x"))

# ================================================================== Zhang block
ZR = {"d11": 1082, "d12": 1083, "d13": 1084, "d15": 1085, "d24": 1086, "d33": 1087}
zd = {}
for c, n in ZR.items():
    rr = row(n)
    check(f"L{n} is SA_NO3 {c}_1064nm_calc_Zhang2026", f"SA_NO3|{c}_1064nm_calc_Zhang2026|pm/V",
          f"{rr[0]}|{rr[1]}|{rr[3]}")
    zd[c] = float(rr[2])
check("Zhang components (as printed)", {"d11": -1.87, "d12": 0.66, "d13": -0.08, "d15": 0.14, "d24": -0.72,
                                        "d33": -0.07}, zd)
zk = dict(zd, d26=zd["d12"], d35=zd["d13"], d31=zd["d15"], d32=zd["d24"])
zi, zx = inv(zk), inv_m_explicit(zk)
for q in ("powder", "vector", "septor"):
    check(f"Zhang {q}: general vs explicit m formula", zi[q], zx[q], "rel", 1e-13)
check("Zhang powder vs derived2 (exact)", VAL["zhang"]["invariants"]["powder_par_exact"], zi["powder"], "rel", 1e-13)
check("Zhang powder vs derived2 (Fibonacci)", VAL["zhang"]["invariants"]["powder_par_fib"], zi["powder"], "rel", 1e-6)
check("Zhang vector vs derived2", VAL["zhang"]["invariants"]["norm_vector_part"], zi["vector"], "rel", 1e-13)
check("Zhang septor vs derived2", VAL["zhang"]["invariants"]["norm_septor_part"], zi["septor"], "rel", 1e-13)
od = re_d("NO3")
oi, ox = inv(od), inv_m_explicit(od)
for q in ("powder", "vector", "septor"):
    check(f"ours {q}: general vs explicit m formula", oi[q], ox[q], "rel", 1e-13)
sv = J["SHGV"]["sources"]["NO3"]["points"]["1064"]
check("ours powder vs shg_values.json exact", sv["invariants"]["powder_par_exact"], oi["powder"], "rel", 1e-13)
check("ours vector vs shg_values.json", sv["invariants"]["norm_vector_part"], oi["vector"], "rel", 1e-13)
check("ours septor vs shg_values.json", sv["invariants"]["norm_septor_part"], oi["septor"], "rel", 1e-13)
check("L694 value", row(694)[2], r(oi["powder"], 5, "x"))
check("L695 value", row(695)[2], r(oi["vector"], 4, "x"))
check("L696 value", row(696)[2], r(oi["septor"], 4, "x"))
check("L635 value", row(635)[2], r(math.sqrt(oi["powder"]), 4, "x"))
o1 = inv_m_explicit(dict(od, d26=od["d12"], d35=od["d13"], d31=od["d15"], d32=od["d24"]))
o2 = inv_m_explicit(dict(od, d12=od["d26"], d13=od["d35"], d15=od["d31"], d24=od["d32"]))
for lab, o, key in (("first", o1, "variant_first_members_d12_d13_d15_d24"),
                    ("second", o2, "variant_second_members_d26_d35_d31_d32")):
    for q, f in (("powder", "powder_par_exact"), ("vector", "norm_vector_part"), ("septor", "norm_septor_part")):
        check(f"ours {lab}-member variant {q} vs shg_values.json", sv["invariants"][key][f], o[q], "rel", 1e-13)
Z = "_1064nm_calc_Zhang2026_Kleinman_completed"
expect("SA_NO3", "d_par_sq_powder" + Z, r(zi["powder"], 5, "zp"))
expect("SA_NO3", "d_eff_rms_par_powder" + Z, r(math.sqrt(zi["powder"]), 4, "zr"))
expect("SA_NO3", "d_Kleinman_sym_vector_part_norm" + Z, r(zi["vector"], 4, "zv"))
expect("SA_NO3", "d_Kleinman_sym_septor_part_norm" + Z, r(zi["septor"], 4, "zs"))
expect("SA_NO3", "d_Kleinman_sym_vector_to_septor_norm_ratio" + Z, r(zi["vector"] / zi["septor"], 3, "zvs"))
expect("SA_NO3", "d_Kleinman_sym_vector_to_septor_norm_ratio_1064nm_production_ar1083",
       r(oi["vector"] / oi["septor"], 3, "ovs"))
expect("SA_NO3", "d_par_sq_powder_1064nm_ratio_Zhang2026_over_production_ar1083", r(zi["powder"] / oi["powder"], 3, "rp"))
expect("SA_NO3", "d_Kleinman_sym_vector_part_norm_1064nm_ratio_Zhang2026_over_production_ar1083",
       r(zi["vector"] / oi["vector"], 3, "rv"))
expect("SA_NO3", "d_Kleinman_sym_septor_part_norm_1064nm_ratio_Zhang2026_over_production_ar1083",
       r(zi["septor"] / oi["septor"], 3, "rs"))
V = "_1064nm_ratio_Zhang2026_over_production_Kleinman_member_variants_ar1083"
expect("SA_NO3", "d_par_sq_powder" + V, r(zi["powder"] / o1["powder"], 3, "v") + "/" + r(zi["powder"] / o2["powder"], 3, "v"))
expect("SA_NO3", "d_Kleinman_sym_vector_part_norm" + V,
       r(zi["vector"] / o1["vector"], 3, "v") + "/" + r(zi["vector"] / o2["vector"], 3, "v"))
expect("SA_NO3", "d_Kleinman_sym_septor_part_norm" + V,
       r(zi["septor"] / o1["septor"], 3, "v") + "/" + r(zi["septor"] / o2["septor"], 3, "v"))


def dpar_max_m(dv):
    """max over unit n of |d_par(n)| for point group m (mirror normal y), Kleinman-symmetric part, 1-D reduction"""
    Dxxx, Dzzz = dv["d11"], dv["d33"]
    Dxyy, Dxzz = (dv["d12"] + 2 * dv["d26"]) / 3, (dv["d13"] + 2 * dv["d35"]) / 3
    Dxxz, Dyyz = (2 * dv["d15"] + dv["d31"]) / 3, (2 * dv["d24"] + dv["d32"]) / 3

    def best(psi):
        px, pz = math.cos(psi), math.sin(psi)
        F = Dxxx * px ** 3 + 3 * Dxxz * px * px * pz + 3 * Dxzz * px * pz * pz + Dzzz * pz ** 3
        g = Dxyy * px + Dyyz * pz
        out = (abs(F), 1.0)
        den = 3 * g - F
        if den != 0.0:
            c2 = g / den
            if 0.0 < c2 < 1.0:
                c = math.sqrt(c2)
                if abs(2 * g * c) > out[0]:
                    out = (abs(2 * g * c), c)
        return out
    M = 720000
    step = 2 * math.pi / M
    k = max(range(M), key=lambda j: best(j * step)[0])
    lo, hi = (k - 2) * step, (k + 2) * step
    gr = (math.sqrt(5) - 1) / 2
    for _ in range(200):
        a1, a2 = hi - gr * (hi - lo), lo + gr * (hi - lo)
        if best(a1)[0] >= best(a2)[0]:
            hi = a2
        else:
            lo = a1
    psi = (lo + hi) / 2
    v, c = best(psi)
    s_ = math.sqrt(max(0.0, 1 - c * c))
    n = [c * math.cos(psi), s_, c * math.sin(psi)]
    if n[0] < 0:
        n = [-n[0], n[1], -n[2]]
    # direct evaluation with the full 27-term sum as a check of the reduction
    d = full(dv)
    D = [[[(d[i][j][k_] + d[j][k_][i] + d[k_][i][j]) / 3.0 for k_ in range(3)] for j in range(3)] for i in range(3)]
    direct = sum(D[i][j][k_] * n[i] * n[j] * n[k_] for i in range(3) for j in range(3) for k_ in range(3))
    return v, n, direct


vmax, nmax, direct = dpar_max_m(od)
ZM = VAL["zhang_max_d_par"]["ours_Re_d_1064"]
check("max |d_par| (1-D reduction) vs derived2 (Fibonacci + Nelder-Mead)", ZM["max_abs_d_par"], vmax, "rel", 1e-9)
check("max |d_par|: direct 27-term evaluation at the maximising direction", vmax, abs(direct), "rel", 1e-12)
check("max |d_par| direction vs derived2 (|n_x|, |n_y|, |n_z| within 1e-5)", True,
      all(abs(abs(a) - abs(b)) < 1e-5 for a, b in zip(nmax, ZM["direction"])))
check("Zhang |d11| (L1082) exceeds our max |d_par| over all directions", True, abs(zd["d11"]) > vmax)
check("max |d_par| >= our largest |Re d_il| along an axis-type component (d11, d33)", True,
      vmax >= max(abs(od["d11"]), abs(od["d33"])))
expect("SA_NO3", "max_abs_d_par_over_directions_1064nm_production_ar1083", r(vmax, 4, "dpm"))
# rounding sensitivity: first-order bound (sum of |partial| x 0.005) must contain the 5^6-grid range of derived2
h = 1e-7
for q, key in (("powder", "powder_par_exact"), ("vector", "norm_vector_part"), ("septor", "norm_septor_part")):
    b = 0.0
    for c in ZR:
        zp = dict(zd)
        zp[c] += h
        zkp = dict(zp, d26=zp["d12"], d35=zp["d13"], d31=zp["d15"], d32=zp["d24"])
        b += abs(inv(zkp)[q] - zi[q]) / h * 0.005
    lo, hi = VAL["zhang"]["rounding_range_5pow6_grid"][key]
    check(f"Zhang {q} rounding range within the first-order bound (+5 % slack)",
          True, (zi[q] - 1.05 * b <= lo <= zi[q] <= hi <= zi[q] + 1.05 * b) and (hi - lo) > 1.6 * b)

# ================================================================== scissor block (like-for-like)
SAL = {"NO3": "SA_NO3", "H2PO4": "SA_H2PO4", "ClO4": "SA_ClO4"}
SUF = {"NO3": "production_ar1083", "H2PO4": "production_ar1083", "ClO4": "a8_ar1083"}
for s in SAL:
    for kk, tag in (("KDP_a", "KDP_a"), ("KDP_b", "KDP_b")):
        rm = {sh: maxd(s + sh) / d36(kk + sh) for sh in ("", "_m", "_p")}
        rp = {sh: powder(s + sh) / powder(kk + sh) for sh in ("", "_m", "_p")}
        dm = (100 * (rm["_m"] / rm[""] - 1), 100 * (rm["_p"] / rm[""] - 1))
        dp = (100 * (rp["_m"] / rp[""] - 1), 100 * (rp["_p"] / rp[""] - 1))
        v = VAL["sciss"][f"{s}/{kk}"]
        check(f"{s}/{kk} max|d|/d36 -0.3 change vs derived2", v["maxd_over_d36_change_minus300_pct"], dm[0],
              "abs", 1e-10)
        check(f"{s}/{kk} max|d|/d36 +0.3 change vs derived2", v["maxd_over_d36_change_plus300_pct"], dm[1], "abs", 1e-10)
        check(f"{s}/{kk} powder -0.3 change vs derived2 (exact vs Fibonacci)", v["powder_ratio_change_minus300_pct"],
              dp[0], "abs", 2e-4)
        check(f"{s}/{kk} powder +0.3 change vs derived2 (exact vs Fibonacci)", v["powder_ratio_change_plus300_pct"],
              dp[1], "abs", 2e-4)
        mq = ("max_abs_d_over_KDP_a_d36_1064nm" if kk == "KDP_a" else "max_abs_d_over_KDP_b_d36_1064nm")
        pq = ("powder_SHG_x_KDP_1064nm" if kk == "KDP_a" else "powder_SHG_x_KDP_b_1064nm")
        expect(SAL[s], f"{mq}_scissor_sensitivity_like_for_like_{SUF[s]}",
               rs(dm[0], 1, f"{s}{kk}m") + "/" + rs(dm[1], 1, f"{s}{kk}m"))
        expect(SAL[s], f"{pq}_scissor_sensitivity_like_for_like_{SUF[s]}",
               rs(dp[0], 1, f"{s}{kk}p") + "/" + rs(dp[1], 1, f"{s}{kk}p"))
        if s == "NO3" and kk == "KDP_b":
            check("L204 note prints the like-for-like max|d|/d36 pair",
                  f"like-for-like (both shifted) {r(rm['_m'], 3, 'x')} / {r(rm['_p'], 3, 'x')}", row(204)[8], "in")
            check("L203 note prints the like-for-like powder pair",
                  f"like-for-like (both shifted) {r(rp['_m'], 3, 'x')} / {r(rp['_p'], 3, 'x')}", row(203)[8], "in")
        if s == "H2PO4" and kk == "KDP_b":
            check("L205 note prints the like-for-like max|d|/d36 pair",
                  f"like-for-like (both shifted) {r(rm['_m'], 3, 'x')} / {r(rm['_p'], 3, 'x')}", row(205)[8], "in")
        if s == "NO3" and kk == "KDP_a":
            # L192 prints the pair in the order (+0.3 eV)/(-0.3 eV)
            check("L192 note prints the like-for-like powder changes (order +0.3/-0.3)",
                  f"{rs(dp[1], 1, 'x')}/{rs(dp[0], 1, 'x')} % like-for-like", row(192)[8], "in")
            check("L189 note prints the like-for-like powder ratios vs KDP_a",
                  f"shifted by the same -/+0.3 eV {r(rp['_m'], 3, 'x')} / {r(rp[''], 3, 'x')} / {r(rp['_p'], 3, 'x')}",
                  row(189)[8], "in")
# salt-alone and KDP-alone sensitivity rows: the -0.3 / 0 / +0.3 values printed in their notes
for n, k, comp in ((189, "NO3", "max"), (195, "H2PO4", "max"), (330, "ClO4", "max"), (190, "KDP_a", "d36"),
                   (202, "KDP_b", "d36")):
    f = maxd if comp == "max" else d36
    if k == "ClO4":  # L330 prints the component beside each value
        s = " / ".join(r(f(k + sh), 4, "x") + " (" + at(k + sh)["max_abs_d_component"] + ")" for sh in ("_m", "", "_p"))
    else:
        s = " / ".join(r(f(k + sh), 4, "x") for sh in ("_m", "", "_p"))
    check(f"L{n} note prints -0.3 / 0 / +0.3 values", s, row(n)[8], "in")
for n, s, kk, kind in ((625, "NO3", "KDP_a", "m"), (204, "NO3", "KDP_b", "m"), (626, "H2PO4", "KDP_a", "m"),
                       (205, "H2PO4", "KDP_b", "m"), (627, "ClO4", "KDP_a", "m"), (628, "ClO4", "KDP_b", "m"),
                       (629, "H2PO4", "KDP_a", "p"), (630, "H2PO4", "KDP_b", "p"), (631, "ClO4", "KDP_a", "p"),
                       (632, "ClO4", "KDP_b", "p")):
    val = maxd(s) / d36(kk) if kind == "m" else powder(s) / powder(kk)
    check(f"L{n} value reproduced", row(n)[2], r(val, 3, "x"))
check("L164 value", row(164)[2], r(d36("KDP_a"), 4, "x"))
check("L197 value", row(197)[2], r(d36("KDP_b"), 4, "x"))
check("L633 value", row(633)[2], r(math.sqrt(powder("KDP_a")), 4, "x"))
check("L634 value", row(634)[2], r(math.sqrt(powder("KDP_b")), 4, "x"))

# ================================================================== KDP model spread
sm = 100 * (d36("KDP_a") / d36("KDP_b") - 1)
sp = 100 * (powder("KDP_a") / powder("KDP_b") - 1)
for s in SAL:
    a_ = maxd(s) / d36("KDP_a")
    b_ = maxd(s) / d36("KDP_b")
    check(f"KDP spread max|d| salt-independent ({s})", sm, 100 * (b_ / a_ - 1), "abs", 1e-10)
    pa_, pb_ = powder(s) / powder("KDP_a"), powder(s) / powder("KDP_b")
    check(f"KDP spread powder salt-independent ({s})", sp, 100 * (pb_ / pa_ - 1), "abs", 1e-10)
check("KDP spread max|d| vs derived2", VAL["spread"]["maxd_ratio_b_over_a_minus_1_pct"], sm, "abs", 1e-10)
check("KDP spread powder vs derived2 (exact vs Fibonacci)", VAL["spread"]["powder_ratio_b_over_a_minus_1_pct"], sp,
      "abs", 2e-4)
check("KDP spread from rows L204/L625 (3-decimal rows)", r(sm, 1, "x"),
      r(100 * (float(row(204)[2]) / float(row(625)[2]) - 1), 1, "x"))
expect("KDP_b_ice", "salt_max_abs_d_over_d36_ratio_rel_change_KDP_b_vs_KDP_a_1064nm_production_ar1083", r(sm, 2, "sm"))
expect("KDP_b_ice", "salt_powder_SHG_ratio_rel_change_KDP_b_vs_KDP_a_1064nm_production_ar1083", r(sp, 2, "sp"))

# ================================================================== band (SA_H2PO4 powder ratio vs KDP_a)
pb = {506: powder("H2PO4_506") / pKa, 759: powder("H2PO4_759") / pKa, 1012: powder("H2PO4") / pKa}
c1 = 100 * (pb[1012] - pb[506]) / pb[1012]
c2 = 100 * (pb[1012] - pb[759]) / pb[1012]
check("band 506->1012 vs derived2", VAL["band"]["rel_change_506_1012_pct"], c1, "abs", 2e-4)
check("band 759->1012 vs derived2", VAL["band"]["rel_change_759_1012_pct"], c2, "abs", 2e-4)
cb = {n: powder(k) / pKb for n, k in ((506, "H2PO4_506"), (1012, "H2PO4"))}
check("band 506->1012 identical against KDP_b", c1, 100 * (cb[1012] - cb[506]) / cb[1012], "abs", 1e-10)
for k, nb in (("H2PO4_506", 506), ("H2PO4_759", 759), ("H2PO4", 1012)):
    check(f"{k} nband_sum", nb, J[k]["results"][0]["optic_parameters"]["nband_sum"])
check("L196 value (max|d| 506 -> 1012)", row(196)[2],
      r(100 * (maxd("H2PO4") - maxd("H2PO4_506")) / maxd("H2PO4"), 2, "x"))
expect("SA_H2PO4", "powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_ar1083", r(c1, 2, "b1"))
# nb14 EVK, beyond the production nband_sum
check("nb14 1012 tensor equals the production 1012 tensor (1064 nm, every component, Re and Im)", True,
      all(abs(at("H2PO4")["d_pm_V"][c][q] - at("H2PO4_nb14_1012")["d_pm_V"][c][q]) <= 1e-12
          for c in at("H2PO4")["d_pm_V"] for q in (0, 1)))
for k, nb in (("H2PO4_nb14_1012", 1012), ("H2PO4_nb14_1288", 1288)):
    rr_ = J[k]["results"][0]
    check(f"{k} nband_sum, scissor, route, version", f"{nb}|0.044926|(R+AR)/2|10.8.3|False",
          f"{rr_['optic_parameters']['nband_sum']}|{rr_['optic_parameters']['scissor']}|{rr_['chi2']['route']}|"
          f"{rr_['shg_normalisation']['optic_version']}|{rr_['optic_parameters']['do_antiresonant']}")
q12, q13 = powder("H2PO4_nb14_1012") / pKa, powder("H2PO4_nb14_1288") / pKa
c3 = 100 * (q13 - q12) / q13
check("band nb14 1012->1288 vs derived2", VAL["band"]["nb14"]["rel_change_1012_1288_pct"], c3, "abs", 2e-4)
check("band nb14 1012->1288 identical against KDP_b", c3,
      100 * (powder("H2PO4_nb14_1288") / pKb - powder("H2PO4_nb14_1012") / pKb) / (powder("H2PO4_nb14_1288") / pKb),
      "abs", 1e-10)
check("L242 value (max|d| nb14 1012 -> 1288)", row(242)[2],
      r(100 * (maxd("H2PO4_nb14_1288") - maxd("H2PO4_nb14_1012")) / maxd("H2PO4_nb14_1288"), 2, "x"))
expect("SA_H2PO4", "powder_SHG_x_KDP_1064nm_nband_sum_rel_change_nb14_1012_1288_ar1083", r(c3, 2, "b3"))
expect("SA_H2PO4", "powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_759_1012_ar1083", r(c2, 2, "b2"))

# ================================================================== k mesh (route R)
kr = J["KCONV"]["compare"]["rows"]
a0, a1 = kr[0]["metrics"]["d"]["d31"], kr[1]["metrics"]["d"]["d31"]
ch = 100 * (math.hypot(*a1) - math.hypot(*a0)) / math.hypot(*a0)
check("k-mesh d31 change vs derived2", VAL["kconv"]["d31_rel_change_abs_pct"], ch, "abs", 1e-10)
check("L67 note prints d31 0.2862 -> 0.3281 (+14.6 %; 17 % of max)",
      f"d31 {r(a0[0], 4, 'x')} -> {r(a1[0], 4, 'x')} pm/V (+{r(ch, 1, 'x')} %; "
      f"{r(100 * math.hypot(*a0) / kr[0]['metrics']['maxd'], 0, 'x')} % of max)", row(67)[8], "in")
check("L67 value (max|d| change)", row(67)[2],
      r(100 * (kr[1]["metrics"]["maxd"] - kr[0]["metrics"]["maxd"]) / kr[0]["metrics"]["maxd"], 2, "x"))
expect("SA_H2PO4", "conv_k_d31_rel_change_63_250", r(ch, 2, "k"))

# ================================================================== QE ph.x - ABINIT DFPT sciss0
qa = J["LFMAP"]["qe_minus_abinit_points"]
pairs = {"KDP_a_Fdd2": (844, 804), "KDP_b_ice": (845, 805), "KDP_c_midH": (846, 806), "SA_H2PO4": (847, 808),
         "SA_ClO4": (305, 809), "SA_NO3": (311, 807)}
for s, (nq, na) in pairs.items():
    rq, ra = row(nq), row(na)
    check(f"{s} QE/ABINIT rows", f"{s}|Delta_n_static_QE_ph_LF_change|{s}|Delta_n_static_DFPT_sciss0_LF_change",
          f"{rq[0]}|{rq[1]}|{ra[0]}|{ra[1]}")
    check(f"{s} QE - ABINIT from the 2-decimal rows (within 0.01)", qa[s], float(rq[2]) - float(ra[2]), "abs", 0.0100001)
mx = max(abs(v) for v in qa.values())
check("max |QE - ABINIT| system", "KDP_b_ice", max(qa, key=lambda s: abs(qa[s])))
check("max |QE - ABINIT| vs derived2", VAL["qeab"]["max_abs"], mx, "abs", 0.0)
check("lf README prints 'within 1.22 percentage points (largest: KDP_b_ice)'",
      f"agree within {r(mx, 2, 'x')} percentage points (largest: KDP_b_ice)", TXT["LFREADME"], "in")
check("L845 note prints QE - ABINIT", f"QE - ABINIT {r(qa['KDP_b_ice'], 2, 'x')} percentage points", row(845)[8], "in")
check("max without KDP_c unchanged", mx, max(abs(v) for s, v in qa.items() if s != "KDP_c_midH"), "abs", 0.0)
expect("KDP_b_ice", "Delta_n_static_LF_change_QE_ph_minus_ABINIT_DFPT_sciss0_max_abs_6_systems", r(mx, 2, "qe"))

fails = [c for c in CHECKS if not c["pass"]]
out = {"script": "analysis/s2_20261203/derived2/independent_check.py", "python": sys.version.split()[0],
       "values_file": {"path": A.values, "md5": md5b(open(A.values, "rb").read())},
       "inputs": {k: {"path": v[0], "md5": v[1]} for k, v in SRC.items()},
       "summary_csv": {"lines": SUMMARY_LINES, "md5": SUMMARY_MD5},
       "n_checks": len(CHECKS), "n_pass": len(CHECKS) - len(fails), "n_fail": len(fails),
       "near_ties_in_rounding": TIES, "expected_row_values": EXP, "checks": CHECKS}
with open(A.out, "w") as fh:
    fh.write(json.dumps(out, indent=1, sort_keys=True, default=str) + "\n")
print(f"{len(CHECKS) - len(fails)}/{len(CHECKS)} checks PASS; {len(EXP)} expected row values; near ties: {TIES}")
for c in fails:
    print("FAIL:", c["check"], "expected", c["expected"], "got", c["got"])
sys.exit(1 if fails else 0)
