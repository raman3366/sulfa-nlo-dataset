#!/usr/bin/env python3
"""independent_check.py -- independent check of the S2 'derived3' values (stdlib only; no numpy, no optics_tools).

Recomputes every quantity behind the derived3 candidate rows from the source files by a separate route and compares:
  * M1: the largest |d| on each side from the per-component pilot dicts, and R_LF(d36) of KDP_a rebuilt from the Fdd2
    components (d36_t = (d15 - d24)/2 for the Kleinman-symmetric DFPT side, (d31 - d32)/2 for the IPA side) at every
    band count, for the full and the PEAD numerators;
  * M2: T from the band-trend fields of the two RESULT files (compute_derived3.py uses the R_LF_blocks / R_LF fields),
    the 0.20 criterion read from the three documents, the static-point powder ratio by the exact pairing sum in plain
    Python (the source of record is the Fibonacci value of san_powder_benchmark.json);
  * M3: every AlP number parsed again from the raw abinit / anaddb / optic outputs (md5 against runs/MD5SUMS.txt),
    not from norm_summary.json; R and R+AR both linearly extrapolated from the first two grid rows, and the
    first-row and even-in-omega variants of R+AR (VERIFY.md F-2);
  * M4: orientation averages by a Gauss-Legendre (cos theta) x uniform (phi) product rule, exact for the degree-4 and
    degree-6 sphere polynomials involved (compute_derived3.py uses the closed forms and the 40,000-direction
    Fibonacci average); the coefficient set printed by Cheng et al. from the Voigt-type sums written out, its cross
    term over the three cyclic (a, b, c) as printed (VERIFY.md F-1), checked against (11/12)<d_par^2> +
    (7/4)<d_perp^2> of the Kleinman-symmetrised tensor by the product rule and for invariance under fixed rotations
    (the six-ordering reading is shown to change); the dipole-integrated <|P|^2> ratios;
  * M5: the Kleinman sets rebuilt from the static chi of the computed components (not from the kleinman list);
  * M9: one-dimensional reductions (point group m: the derived2 reduction; point group 2 (axis y):
    d_par = n_y [D_yyy n_y^2 + 3 (1 - n_y^2) q(psi)], q = in-plane quadratic form, maximised over c = n_y for each q in
    the eigenvalue range of q);
  * M11: the Gamma blocks of hse_nc_e90.out parsed by a regex over the whole text;
  * m2: R1_PBE from results/stage5/SA_NO3/eps_inf_lf_vs_ipa.json eps values, R1_LDA from the R5/R6 eps values;
  * m20: the tetragonal d36 / d14 from the Fdd2 components;
  * the values printed in summary.csv rows and notes, RESULT_q3.md, RESULT.md / norm_table.md of the AlP test,
    A6_pdos_inputs.md section 7 and the SA_NO3 HSE RESULT.md (string comparison after rounding half-up).
It also writes the expected value string of every candidate row (its own rounding, Decimal half-up), which
make_rows.py must reproduce exactly.

usage: python3 -I independent_check.py --root ROOT --values derived3_values.json --out independent_check.json
ROOT holds the inputs at their repository-relative paths (the repository itself, or the piserver mirror).
Exit status 1 on any failed check.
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
from decimal import Decimal, ROUND_HALF_UP

ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True)
ap.add_argument("--values", required=True)
ap.add_argument("--out", required=True)
A = ap.parse_args()

S3 = "results/stage3"
NORM = "validation/optic_antiresonant/normalisation"
SRC = {
    "Q3": ("validation/lf_chi2_pilot/RESULT_q3_SA_NO3.json", "f8b589f6a96d459c4442a0cc85629f72"),
    "Q3MD": ("validation/lf_chi2_pilot/RESULT_q3.md", "0f5d3bbcb655f46b5ebc259825f78a74"),
    "STEP1": ("validation/lf_chi2_pilot/RESULT_step1_KDPa_mm2.json", "fb2ee3c1f0116d9b43cf9a31767b94b9"),
    "S18": ("validation/optic1083/s18/san_powder_benchmark.json", "9ae95f520d2955cc0169a3bd7a392928"),
    "NO3": (f"{S3}/SA_NO3/production_ar1083/optic_hse_analysis.json", "81730d4eb02993f24fc9bddac0eae84f"),
    "H2PO4": (f"{S3}/SA_H2PO4/production_ar1083/optic_hse_analysis.json", "0c13fb5e0abc66ad406da2b81caf1025"),
    "H2PO4_nb14_1288": (f"{S3}/SA_H2PO4/nb14_ar1083/optic_hse_nbs1288_analysis.json", "ec3120cacb955d8a399b891f1f87ae05"),
    "ClO4": (f"{S3}/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json", "ae795c508b81b16c3b86f76f0c9f9b65"),
    "KDP_a": (f"{S3}/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json", "6105ddfb9904e666df1650fbcf0dee54"),
    "KDP_b": (f"{S3}/KDP_b_ice/production_ar1083/optic_hse_analysis.json", "eeae75c74237faaae119a87ee484a1a8"),
    "PLAN": ("PLAN.md", "1857fb1835806ef0ca156953a9ea6640"),
    "DQ3": ("validation/lf_chi2_pilot/DESIGN_Q3_SA_NO3.md", "b726b2346ad3c17a4c73a9fe2962e2cc"),
    "DEC": ("reports/decisions/2026-11-29_DECISIONS.md", "e8386f77e44bfed57a97f934c93b29cf"),
    "ALP_MD5": (f"{NORM}/runs/MD5SUMS.txt", "8cfe8845769ce0d9391eb7e461f3f8e5"),
    "ALP_RES": (f"{NORM}/RESULT.md", "18427461564bbb03719a68652bf68c8a"),
    "ALP_TAB": (f"{NORM}/norm_table.md", "c91d7fee93256b903a6f68d5a9b1d175"),
    "LIT": ("analysis/s2_20261203/derived3/lit_anchor.json", "954d9777fc867b30e5ad375d3832ed22"),
    "HSE": ("validation/hse_nc_crosscheck/SA_NO3/hse_nc_e90.out", "64dd95d58ec8d7609665e526946243d6"),
    "HSE_RES": ("validation/hse_nc_crosscheck/SA_NO3/RESULT.md", "23b15f4ee2c028413cb7f8bdcce98f0b"),
    "SC_NO3": ("results/stage2/SA_NO3/scissor_nc.json", "50481a5951658ffa7f858c3721b72183"),
    "A6": ("reports/s2_20261202/inventory/A6_pdos_inputs.md", "6661917482b4d7a977cd6ae297529014"),
    "EPS5": ("results/stage5/SA_NO3/eps_inf_lf_vs_ipa.json", "9182214d300ef57d7af0a8743958f8dc"),
}
SUMMARY, SUMMARY_LINES, SUMMARY_MD5 = "results/summary.csv", 1333, "b44959d4fbe66f85c48209e461465c1a"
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
    sys.exit("STOP: summary.csv first 1333 lines md5")
J = {k: json.loads(rd(v[0]).decode()) for k, v in SRC.items() if v[0].endswith(".json")}
TXT = {k: rd(v[0]).decode() for k, v in SRC.items() if not v[0].endswith(".json")}
VAL = json.loads(open(A.values).read())
if VAL["summary_csv"]["md5"] != SUMMARY_MD5:
    sys.exit("STOP: derived3_values.json was made against another summary.csv pin")
for k, (rel, m) in SRC.items():
    if k in VAL["inputs"] and (VAL["inputs"][k]["path"], VAL["inputs"][k]["md5"]) != (rel, m):
        sys.exit(f"STOP: input {k} differs between the two scripts")


def row(n):
    return next(csv.reader([LINES[n - 1].decode().rstrip("\r\n")]))


def rhu(x, n):
    """round half-up to n decimals from the shortest repr of x; returns (string, near_tie)"""
    q = Decimal(1).scaleb(-n)
    d = Decimal(repr(x))
    s = d.quantize(q, rounding=ROUND_HALF_UP)
    frac = abs(d * (Decimal(10) ** n)) % 1
    return format(s, "f"), abs(frac - Decimal("0.5")) < Decimal("1e-6")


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


EXP = {}
TIES = []


def expect(system, quantity, value):
    key = f"{system}|{quantity}"
    if key in EXP:
        sys.exit(f"STOP: duplicate expected row {key}")
    EXP[key] = value


def r(x, n, name):
    s, tie = rhu(x, n)
    if tie:
        TIES.append(name)
    if s.startswith("-") and float(s) == 0.0:
        s = s[1:]
    return s


def rs(x, n, name):
    s = r(x, n, name)
    return s if s.startswith("-") else "+" + s


def flat(s):
    """collapse white space (markdown line breaks) for text comparisons"""
    return " ".join(s.split())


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


def ksym(d):
    return [[[(d[i][j][k] + d[j][k][i] + d[k][i][j]) / 3.0 for k in range(3)] for j in range(3)] for i in range(3)]


def legendre_nodes(n):
    """Gauss-Legendre nodes and weights on [-1, 1] by Newton iteration"""
    xs, ws = [], []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-16:
                break
        xs.append(x)
        ws.append(2.0 / ((1 - x * x) * dp * dp))
    return xs, ws


GX, GW = legendre_nodes(8)
NPHI = 16
QUAD = []
for x, w in zip(GX, GW):
    s_ = math.sqrt(1 - x * x)
    for kk in range(NPHI):
        ph = 2 * math.pi * (kk + 0.5) / NPHI
        QUAD.append(((s_ * math.cos(ph), s_ * math.sin(ph), x), w / (2.0 * NPHI)))
check("quadrature weights sum to 1", 1.0, sum(w for _, w in QUAD), "abs", 1e-14)
check("quadrature <z^6> = 1/7", 1 / 7, sum(w * e[2] ** 6 for e, w in QUAD), "abs", 1e-15)
check("quadrature <x^2 y^2 z^2> = 1/105", 1 / 105, sum(w * (e[0] * e[1] * e[2]) ** 2 for e, w in QUAD), "abs", 1e-15)


def quad_avg(dv):
    """<P_par^2>, <P_perp^2> (per transverse direction) and <|P|^2> by the product rule, P_i = d_ijk e_j e_k"""
    d = full(dv)
    par = P2 = 0.0
    for e, w in QUAD:
        P = [sum(d[i][j][k] * e[j] * e[k] for j in range(3) for k in range(3)) for i in range(3)]
        p = sum(P[i] * e[i] for i in range(3))
        par += w * p * p
        P2 += w * sum(x * x for x in P)
    return {"par": par, "perp": (P2 - par) / 2.0, "total": par + (P2 - par) / 2.0, "P2": P2}


def kp_set(D, cross):
    """Cheng et al. Eq. 10 on a full (Kleinman-symmetric) 3x3x3 list D, with the 13/105 cross term over `cross`"""
    t1 = sum(D[a][a][a] ** 2 for a in range(3))
    t2 = sum(D[a][a][a] * D[a][b][b] for a in range(3) for b in range(3) if b != a)
    t3 = sum(D[a][a][b] ** 2 for a in range(3) for b in range(3) if b != a)
    t4 = sum(D[a][a][b] * D[b][c][c] for a, b, c in cross)
    t5 = D[0][1][2] ** 2
    return (19 * t1 + 13 * t2 + 44 * t3 + 13 * t4) / 105.0 + 5.0 / 7.0 * t5


def kp_cyclic(dv):
    """as printed: 'abc, cyclic' = (1, 2, 3), (2, 3, 1), (3, 1, 2)"""
    return kp_set(ksym(full(dv)), ((0, 1, 2), (1, 2, 0), (2, 0, 1)))


def kp_six(dv):
    """the six-ordering reading (Cheng's Eq. 11); frame-dependent"""
    return kp_set(ksym(full(dv)), list(itertools.permutations(range(3))))


def quad_full(d):
    """<P_par^2> and <P_perp^2> of a full 3x3x3 list by the product rule"""
    par = P2 = 0.0
    for e, w in QUAD:
        P = [sum(d[i][j][k] * e[j] * e[k] for j in range(3) for k in range(3)) for i in range(3)]
        p = sum(P[i] * e[i] for i in range(3))
        par += w * p * p
        P2 += w * sum(x * x for x in P)
    return par, (P2 - par) / 2.0


def rot_euler(a, b, c):
    """proper rotation Rz(a) Ry(b) Rz(c) as a 3x3 list"""
    def mm(X, Y):
        return [[sum(X[i][k] * Y[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    rz = lambda t: [[math.cos(t), -math.sin(t), 0.0], [math.sin(t), math.cos(t), 0.0], [0.0, 0.0, 1.0]]  # noqa: E731
    ry = lambda t: [[math.cos(t), 0.0, math.sin(t)], [0.0, 1.0, 0.0], [-math.sin(t), 0.0, math.cos(t)]]  # noqa: E731
    return mm(mm(rz(a), ry(b)), rz(c))


def rotate(D, Q):
    return [[[sum(Q[i][a] * Q[j][b] * Q[k][c] * D[a][b][c] for a in range(3) for b in range(3) for c in range(3))
              for k in range(3)] for j in range(3)] for i in range(3)]


def at(k, w="1064"):
    c2 = J[k]["results"][0]["chi2"]
    return c2["at"]["1064"] if w == "1064" else c2["static"]


def re_d(k, w="1064"):
    return {c: v[0] for c, v in at(k, w)["d_pm_V"].items()}


def exact_par(dv):
    D = ksym(full(dv))
    t = [sum(D[i][j][j] for j in range(3)) for i in range(3)]
    return (2 * sum(D[i][j][k] ** 2 for i in range(3) for j in range(3) for k in range(3))
            + 3 * sum(x * x for x in t)) / 35.0


# ================================================================== M1 (maxd)
q3 = J["Q3"]
s1 = J["STEP1"]
QV = {"111": "d11", "122": "d12", "133": "d13", "113": "d15", "223": "d24", "212": "d26", "311": "d31",
      "322": "d32", "333": "d33", "313": "d35"}


def kdp_d36(nk, route):
    pc = s1["R_LF"][nk][route]["per_component_Fdd2"]
    num = (pc["113"]["d_num"] - pc["223"]["d_num"]) / 2.0          # (d15 - d24)/2, Kleinman-symmetric DFPT
    num2 = (pc["311"]["d_num"] - pc["322"]["d_num"]) / 2.0         # (d31 - d32)/2, the same for DFPT
    ipa = (pc["311"]["d_IPA"] - pc["322"]["d_IPA"]) / 2.0          # (d31 - d32)/2
    check(f"KDP_a {nk} {route}: DFPT d36 from d15/d24 equals d36 from d31/d32", num, num2, "abs", 1e-15)
    return num / ipa


V1 = VAL["maxd"]
for nb, nk in (("924", "440"), ("693", "330"), ("462", "220")):
    for route, vk in (("full_projected", "pairs"), ("pead", "pead")):
        pc = q3["R_LF_blocks"][nb][route]["per_component"]
        num = {QV[c]: abs(v["d_num"]) for c, v in pc.items()}
        ipa = {QV[c]: abs(v["d_IPA"]) for c, v in pc.items()}
        cn, ci = max(num, key=num.get), max(ipa, key=ipa.get)
        k36 = kdp_d36(nk, "full_mm2_projected" if route == "full_projected" else "pead")
        fac = (num[cn] / ipa[ci]) / k36
        vv = V1[vk][f"{nb}/{nk}"]
        check(f"M1 factor {nb}/{nk} {route} vs derived3", vv["factor"], fac, "rel", 1e-12)
        if route == "full_projected":
            check(f"M1 largest IPA component at {nb}", vv["max_IPA_components"], [ci])
            check(f"M1 DFPT max tied d12 = d26 at {nb}", True, abs(num["d12"] - num["d26"]) <= 1e-15 and
                  num["d12"] == num[cn])
            check(f"M1 KDP_a R_LF(d36) {nk} rebuilt vs RESULT_step1 field", s1["R_LF"][nk]["full_mm2_projected"]
                  ["R_LF_d36"], k36, "rel", 1e-14)
g10 = flat(row(619)[8])
check("L619 note prints the largest |d_IPA| as d12/d33/d33 at nband_sum 462/693/924",
      "largest |d_IPA| (d12/d33/d33 at nband_sum 462/693/924)", g10, "in")
f924 = V1["pairs"]["924/440"]
pc924 = q3["R_LF_blocks"]["924"]["full_projected"]["per_component"]
ratio = abs(pc924["122"]["d_num"]) / abs(pc924["333"]["d_IPA"])
check("M1 ratio |d12_DFPT| / |d33_IPA| (924) vs derived3", f924["ratio_SA_NO3"], ratio, "rel", 1e-14)
check("M1 ratio from the 6-decimal rows L621 / L622 (d12 1.078443, d33 1.682273) within 1e-6", ratio,
      float(row(621)[2].split("/")[1]) / float(row(622)[2].split("/")[8]), "abs", 1e-6)
F = ratio / s1["R_LF"]["440"]["full_mm2_projected"]["R_LF_d36"]
check("M1 factor from L519 (0.7207) and the rows L621/L622 within 1e-4", F,
      (1.078443 / 1.682273) / float(row(519)[2].split("/")[0]), "abs", 1e-4)
expect("SA_NO3", "R_LF_static_LDA_max_abs_d_DFPT_over_max_abs_d_IPA", r(ratio, 4, "m1r"))
expect("SA_NO3", "R_LF_static_LDA_max_abs_d_factor_to_KDP_a_d36", r(F, 4, "m1f"))
Td12 = pc924["122"]["d_num"] / pc924["122"]["d_IPA"] / kdp_d36("440", "full_mm2_projected")
Td26 = pc924["212"]["d_num"] / pc924["212"]["d_IPA"] / kdp_d36("440", "full_mm2_projected")
check("T d12 vs derived3", V1["T_per_component_d12_d26"]["d12"], Td12, "rel", 1e-13)
check("T d26 vs derived3", V1["T_per_component_d12_d26"]["d26"], Td26, "rel", 1e-13)
tstr = r(Td12, 4, "td12") + "/" + r(Td26, 4, "td26")
check("RESULT_q3.md prints T_max = 1.0479 (d12) and 1.2184 (d26)",
      f"T_max = {r(Td12, 4, 'x')} (d12) and {r(Td26, 4, 'x')} (d26)", flat(TXT["Q3MD"]), "in")
check("L619 note prints d12: 1.0479, d26: 1.2184", f"d12: {r(Td12, 4, 'x')}, d26: {r(Td26, 4, 'x')}", row(619)[8], "in")
expect("SA_NO3", "R_LF_static_LDA_ratio_T_d12_d26_to_KDP_a_d36", tstr)
pl = V1["production_largest"]
check("production 1064 nm largest |d| is d11 (L180 0.9578)", ["d11", "0.9578"], [pl["1064"]["component"],
                                                                             r(pl["1064"]["abs_d"], 4, "x")])
check("production lowest-omega largest |d| is d11 (L182 0.8408)", ["d11", "0.8408"],
      [pl["lowest_omega"]["component"], r(pl["lowest_omega"]["abs_d"], 4, "x")])

# ================================================================== M2 (Tvar)
bt_sa = q3["reported"]["R2_powder_and_max_component"]["band_trend_R_LF_KP"]
bt_k = s1["R_LF_of_record"]["band_trend_220_330_440"]["R_LF_KP"]          # [220, 330, 440]
Tm = [bt_sa["924"] / bt_k[2], bt_sa["693"] / bt_k[1], bt_sa["462"] / bt_k[0]]
for key, v in zip(("924/440", "693/330", "462/220"), Tm):
    check(f"T matched {key} vs derived3", VAL["Tvar"]["T_matched_band_fractions"][key], v, "rel", 1e-14)
tm_s = "/".join(r(v, 4, "tm") for v in Tm)
check("L619 note prints the matched-fraction T", f"924/440, 693/330, 462/220: {tm_s}", row(619)[8], "in")
check("RESULT_q3.md prints the matched-fraction T", f"(924/440, 693/330, 462/220): {tm_s.replace('/', ' / ')}",
      flat(TXT["Q3MD"]), "in")
expect("SA_NO3", "R_LF_static_LDA_KP_ratio_T_to_KDP_a_matched_band_fractions_924_440_693_330_462_220", tm_s)
Tp = q3["R_LF_blocks"]["924"]["pead"]["R_LF_KP"] / s1["R_LF"]["440"]["pead"]["R_LF_KP"]
check("T PEAD vs derived3", VAL["Tvar"]["T_PEAD_both"], Tp, "rel", 1e-14)
check("L619 note prints T with both PEAD numerators", f"T with both PEAD numerators {r(Tp, 4, 'x')}", row(619)[8], "in")
expect("SA_NO3", "R_LF_static_LDA_KP_ratio_T_to_KDP_a_PEAD_numerators", r(Tp, 4, "tp"))
T = q3["R_LF_blocks"]["924"]["full_projected"]["R_LF_KP"] / s1["R_LF"]["440"]["full_mm2_projected"]["R_LF_KP"]
check("T vs L619", row(619)[2], r(T, 4, "x"))
check("|T - 1| vs derived3", VAL["Tvar"]["abs_T_minus_1"], abs(T - 1), "rel", 1e-13)
check("L619 note prints |T - 1| = 0.2486", f"|T - 1| = {r(abs(T - 1), 4, 'x')}", row(619)[8], "in")
expect("SA_NO3", "R_LF_static_LDA_KP_ratio_T_abs_T_minus_1", r(abs(T - 1), 4, "tm1"))
m = re.search(r"If \|T − 1\| > (0\.\d+), ratios to", TXT["DQ3"])
check("DESIGN_Q3_SA_NO3.md states the threshold", "0.20", m.group(1) if m else None)
check("PLAN.md 6.5 states ~20 %", "differs between the salts and KDP by more than ~20 %, ratios to KDP do not cancel",
      flat(TXT["PLAN"]), "in")
check("decision R3: the 20 % test on the d ratio", "the 20 % test on the d ratio (not intensity)", TXT["DEC"], "in")
check("RESULT_q3 R8 threshold", 0.2, q3["reported"]["R8_section_6_5_test"]["threshold"])
# the criterion itself is a protocol row of the S2 track 'protocol' (all|protocol_lf_pilot_T_minus_1_limit), not here
st = J["S18"]["points"]["static"]
pex = exact_par(re_d("NO3", "low")) / exact_par(re_d("KDP_a", "low"))
check("static-point powder ratio: exact (plain Python) vs san_powder_benchmark.json Fibonacci", st["powder_ratio"], pex,
      "rel", 2e-4)
check("static-point ratio rounds the same (exact and Fibonacci, 3 decimals)", r(st["powder_ratio"], 3, "x"),
      r(pex, 3, "x"))
check("static-point E", 0.008163, st["E_eV_SA_NO3"])
check("L187 note prints 'lowest omega 5.02'", f"lowest omega {r(st['powder_ratio'], 2, 'x')}", row(187)[8], "in")
check("static ratio vs derived3", VAL["Tvar"]["powder_ratio_static_point_SA_NO3_KDP_a"], st["powder_ratio"], "eq")
expect("SA_NO3", "powder_SHG_x_KDP_lowest_omega_production_ar1083", r(st["powder_ratio"], 3, "pst"))
est = st["powder_ratio"] * T * T
check("both-static estimate vs derived3", VAL["Tvar"]["both_static_T2_estimate"], est, "rel", 1e-13)
check("both-static estimate rounds the same with the exact ratio", r(est, 3, "x"), r(pex * T * T, 3, "x"))
check("R1_referee.md / FIXES quote 2.835", "2.835", r(est, 3, "x"))
expect("SA_NO3", "powder_SHG_x_KDP_lowest_omega_LF_static_T2_scaled_estimate_production_ar1083", r(est, 3, "est"))

# ================================================================== M3 (AlP)
md5list = {}
for line in TXT["ALP_MD5"].splitlines():
    if line.strip():
        h, p = line.split(None, 1)
        md5list[p.strip()[2:] if p.strip().startswith("./") else p.strip()] = h


def alp_file(rel):
    b = rd(f"{NORM}/runs/{rel}")
    if md5list.get(rel) != md5b(b):
        sys.exit(f"STOP: {rel} md5 {md5b(b)} != runs/MD5SUMS.txt {md5list.get(rel)}")
    return b.decode()


def first_rows(txt):
    out = []
    for line in txt.splitlines():
        s = line.split()
        if not s or s[0].startswith("#"):
            continue
        try:
            out.append([float(x) for x in s])
        except ValueError:
            continue
        if len(out) == 2:
            break
    return out


def chi0(txt):
    (e1, _, c1), (e2, _, c2) = [x[:3] for x in first_rows(txt)]
    return c1 - e1 * (c2 - c1) / (e2 - e1)


def anaddb_d14(txt):
    ls = txt.splitlines()
    i = next(i for i, l_ in enumerate(ls) if "Non-linear optical coefficients d (pm/V)" in l_)
    return float(ls[i + 1].split()[3])


def abinit_d123(txt):
    """d_123 of each 'Non-linear optical susceptibility tensor d (pm/V)' block of the abinit output (DS7 full, DS8 PEAD)"""
    return [float(m_.group(1)) for m_ in re.finditer(
        r"Non-linear optical susceptibility tensor d \(pm/V\).*?\n\s+1\s+2\s+3\s+(\S+)", txt, re.S)]


def eps_dfpt(txt):
    m_ = re.search(r"Dielectric tensor, in cartesian coordinates,.*?\n\s+1\s+4\s+1\s+4\s+(\S+)", txt, re.S)
    return float(m_.group(1))


def eps_lin(txt):
    m_ = re.search(r"Re\(eps\(w\)\)\s*\n\s*(\S+)\s+(\S+)", txt)
    return float(m_.group(2))


RUNS = [("k6", "k6", "12"), ("k6", "k6", "24"), ("k6", "k6", "38"), ("k6c", "k6", "46"), ("k8", "k8", "24"),
        ("k8", "k8", "38"), ("k12", "k12", "38"), ("e30k6", "e30k6", "24"), ("e30k6", "e30k6", "38"),
        ("e30k6", "e30k6", "58")]
alp = {}
for lab, dl, nb in RUNS:
    full_d = anaddb_d14(alp_file(f"{dl}/ddb/anaddb_{dl}_full.abo"))
    pead_d = anaddb_d14(alp_file(f"{dl}/ddb/anaddb_{dl}_pead.abo"))
    dabo = alp_file(f"{dl}/dfpt/dfpt_{dl}.abo")
    epsd = eps_dfpt(dabo)
    ab = abinit_d123(dabo)
    check(f"AlP {lab}/{nb}: abinit d123 (full, PEAD) vs anaddb d14 within 1e-6", True,
          len(ab) == 2 and abs(ab[0] - full_d) <= 1e-6 and abs(ab[1] - pead_d) <= 1e-6)
    t = f"{lab}/optic_{lab}_T_nb{nb}/optic_{lab}_T_nb{nb}"
    f_ = f"{lab}/optic_{lab}_F_nb{nb}/optic_{lab}_F_nb{nb}"
    R_ = chi0(alp_file(f"{t}_0001_0002_0003-ChiTotRe.out")) / 2
    R2_ = chi0(alp_file(f"{t}_0001_0002_0003-ChiSHGTotRe.out")) / 2
    rar_txt = alp_file(f"{f_}_0001_0002_0003-ChiSHGTotRe.out")
    RAR = chi0(rar_txt) / 2
    (e1_, _, c1_), (e2_, _, c2_) = [x[:3] for x in first_rows(rar_txt)]
    RAR1 = c1_ / 2
    RAR_even = (e2_ ** 2 * c1_ - e1_ ** 2 * c2_) / (e2_ ** 2 - e1_ ** 2) / 2
    el = eps_lin(alp_file(f"{t}_0001_0001-linopt.out"))
    alp[f"{lab}/{nb}"] = dict(full=full_d, pead=pead_d, R=R_, R2=R2_, RAR=RAR, epsd=epsd, el=el, RAR1=RAR1,
                              RAR_even=RAR_even)
    vv = VAL["alp"]["runs"][f"{lab}/{nb}"]
    check(f"AlP {lab}/{nb} DFPT d14 (anaddb) vs derived3 (abinit d123)", vv["dfpt_full"], full_d, "abs", 1e-6)
    check(f"AlP {lab}/{nb} R/DFPT vs derived3", vv["R_over_DFPT"], R_ / full_d, "rel", 1e-6)
    check(f"AlP {lab}/{nb} (R+AR)/DFPT vs derived3", vv["RAR_over_DFPT"], RAR / full_d, "rel", 1e-6)
    check(f"AlP {lab}/{nb} (R+AR at the first grid row)/DFPT vs derived3", vv["RAR_first_row_over_DFPT"],
          RAR1 / full_d, "rel", 1e-6)
    check(f"AlP {lab}/{nb} (R+AR at the first grid row)/R (nonlin2, extrapolated) vs derived3",
          vv["RAR_first_row_over_R_nonlin2"], RAR1 / R2_, "rel", 1e-6)
    check(f"norm_table.md row {lab}/{nb}: R/DFPT, (R+AR)/DFPT", f"| {nb} | {r(ab[0], 4, 'x')} ({r(ab[1], 4, 'x')}) | "
          f"{r(R_, 4, 'x')} | {r(RAR, 4, 'x')} | {r(R_ / full_d, 3, 'x')} | {r(RAR / full_d, 3, 'x')} |",
          TXT["ALP_TAB"], "in")
e = alp["e30k6/58"]
check("RESULT.md: DFPT d14 = 20.78 pm/V (PEAD 19.83)", f"DFPT d14 = **{r(e['full'], 2, 'x')} pm/V** (PEAD "
      f"{r(e['pead'], 2, 'x')})", flat(TXT["ALP_RES"]), "in")
expect("AlP_zincblende", "d14_static_LDA_DFPT_full_ecut30_k6_normalisation_test", r(e["full"], 2, "a1"))
expect("AlP_zincblende", "d14_static_LDA_DFPT_PEAD_ecut30_k6_normalisation_test", r(e["pead"], 2, "a2"))
check("RESULT.md: R/DFPT 1.148, (R+AR)/DFPT 2.296 at ecut 30",
      f"R/DFPT {r(e['R'] / e['full'], 3, 'x')}, (R+AR)/DFPT {r(e['RAR'] / e['full'], 3, 'x')}", flat(TXT["ALP_RES"]),
      "in")
expect("AlP_zincblende", "optic_R_over_DFPT_static_d14_ecut30_k6_nbs58", r(e["R"] / e["full"], 3, "a3"))
expect("AlP_zincblende", "optic_RAR_over_DFPT_static_d14_ecut30_k6_nbs58", r(e["RAR"] / e["full"], 3, "a4"))
check("row 12 with R+AR at the first grid row and with the even-in-omega estimate both round to 2.297 (F-2)",
      ["2.297", "2.297"], [r(e["RAR1"] / e["full"], 3, "x"), r(e["RAR_even"] / e["full"], 3, "x")])
check("rows 13 and 15 unchanged with R+AR at the first grid row (F-2)",
      [r(e["RAR"] / e["R2"], 3, "x"), r(min(v["RAR"] / v["full"] for v in alp.values()), 3, "x"),
       r(max(v["RAR"] / v["full"] for v in alp.values()), 3, "x")],
      [r(e["RAR1"] / e["R2"], 3, "x"), r(min(v["RAR1"] / v["full"] for v in alp.values()), 3, "x"),
       r(max(v["RAR1"] / v["full"] for v in alp.values()), 3, "x")])
check("(R+AR)/R with R from nonlin2 .TRUE. (same routine) vs derived3", VAL["alp"]["runs"]["e30k6/58"]
      ["RAR_over_R_nonlin2"], e["RAR"] / e["R2"], "rel", 1e-6)
check("(R+AR)/R (nonlin2) is 2 within 2e-4 in all 10 runs", True,
      all(abs(v["RAR"] / v["R2"] - 2.0) < 2e-4 for v in alp.values()))
expect("AlP_zincblende", "optic_RAR_over_R_static_d14_ecut30_k6_nbs58", r(e["RAR"] / e["R2"], 3, "a5"))
rr = [v["R"] / v["full"] for v in alp.values()]
ra = [v["RAR"] / v["full"] for v in alp.values()]
expect("AlP_zincblende", "optic_R_over_DFPT_static_d14_min_max_10_runs", r(min(rr), 3, "a6") + "/" + r(max(rr), 3, "a6"))
expect("AlP_zincblende", "optic_RAR_over_DFPT_static_d14_min_max_10_runs",
       r(min(ra), 3, "a7") + "/" + r(max(ra), 3, "a7"))
check("R/DFPT min vs derived3", VAL["alp"]["R_over_DFPT_min_max"][0], min(rr), "rel", 1e-6)
check("R/DFPT max vs derived3", VAL["alp"]["R_over_DFPT_min_max"][1], max(rr), "rel", 1e-6)
check("RESULT.md prints the (R+AR)/DFPT range (2.19-2.41)", f"({r(min(ra), 2, 'x')}-{r(max(ra), 2, 'x')})",
      flat(TXT["ALP_RES"]), "in")
check("RESULT.md prints the R/DFPT range 1.10-1.21", f"; {r(min(rr), 2, 'x')}-{r(max(rr), 2, 'x')} over all meshes",
      flat(TXT["ALP_RES"]), "in")
check("RAR/DFPT min vs derived3", VAL["alp"]["RAR_over_DFPT_min_max"][0], min(ra), "rel", 1e-6)
check("RAR/DFPT max vs derived3", VAL["alp"]["RAR_over_DFPT_min_max"][1], max(ra), "rel", 1e-6)
em = (e["el"] - 1) / (e["epsd"] - 1)
check("RESULT.md: eps - 1 IPA/DFPT 1.105 at ecut 30 and 1.110 at ecut 2.8",
      f"for ε − 1, **{r((alp['k6/38']['el'] - 1) / (alp['k6/38']['epsd'] - 1), 3, 'x')} at ecut 2.8** (k6/k8/k12, 38 "
      f"bands) **and {r(em, 3, 'x')} at ecut 30**", flat(TXT["ALP_RES"]), "in")
check("eps - 1 ratio ecut 2.8, k6/k8/k12 nb38 all round to 1.110", ["1.110"] * 3,
      [r((alp[k]["el"] - 1) / (alp[k]["epsd"] - 1), 3, "x") for k in ("k6/38", "k8/38", "k12/38")])
expect("AlP_zincblende", "eps_minus_1_IPA_over_DFPT_static_ecut30_k6_nbs58", r(em, 3, "a8"))
lit = J["LIT"]["values"]
dc, vt, vdc = (lit["AlP_chi2_static_LDA_DalCorso1996"]["value"], lit["AlP_d123_static_LDA_Veithen2005_present"]["value"],
               lit["AlP_d123_static_LDA_DalCorso1996_as_tabulated_Veithen2005"]["value"])
check("RESULT.md quotes Dal Corso chi(2) = 39 pm/V", f"χ(2) = {dc} pm/V", flat(TXT["ALP_RES"]), "in")
check("RESULT.md quotes Veithen 21 pm/V", f"**{vt} pm/V**", flat(TXT["ALP_RES"]), "in")
check("RESULT.md quotes Veithen's table: AlP d123 = Dal Corso 19", f"AlP d123 = Dal Corso {vdc}", flat(TXT["ALP_RES"]),
      "in")
expect("AlP_zincblende", "chi2_static_LDA_calc_DalCorso1996", str(dc))
expect("AlP_zincblende", "d123_static_LDA_calc_Veithen2005", str(vt))
expect("AlP_zincblende", "d123_static_LDA_calc_DalCorso1996_as_tabulated_Veithen2005", str(vdc))
expect("AlP_zincblende", "d14_static_LDA_DFPT_ecut30_k6_over_DalCorso1996_half_chi2_and_Veithen2005_d123",
       r(e["full"] / (dc / 2), 3, "a9") + "/" + r(e["full"] / vt, 3, "a9"))
check("anchor vs derived3", VAL["alp"]["anchor"]["DFPT_over_half_chi2_DalCorso"], e["full"] / (dc / 2), "rel", 1e-6)

# ================================================================== M4 (total-power averages)
SYS = {"NO3": ("SA_NO3", "production"), "H2PO4": ("SA_H2PO4", "production"), "ClO4": ("SA_ClO4", "a8"),
       "KDP_a": ("KDP_a_Fdd2", "production"), "KDP_b": ("KDP_b_ice", "production")}
QA = {k: quad_avg(re_d(k)) for k in SYS}
for k, (s, tag) in SYS.items():
    v = VAL["kp"]["systems"][s]
    check(f"{s} <d_par^2> quadrature vs derived3 closed form", v["par"], QA[k]["par"], "rel", 1e-12)
    check(f"{s} <d_par^2> quadrature vs plain-Python closed form", exact_par(re_d(k)), QA[k]["par"], "rel", 1e-12)
    check(f"{s} total quadrature vs derived3", v["total"], QA[k]["total"], "rel", 1e-12)
    check(f"{s} P2 = <|P|^2> quadrature vs derived3", v["P2"], QA[k]["P2"], "rel", 1e-12)
    kc = kp_cyclic(re_d(k))
    check(f"{s} cyclic coefficient set vs derived3", v["kp_cheng_cyclic_on_D"], kc, "rel", 1e-12)
    pD, qD = quad_full(ksym(full(re_d(k))))
    check(f"{s} cyclic set = (11/12)<d_par^2> + (7/4)<d_perp^2> of the Kleinman-symmetrised tensor (product rule)",
          kc, 11 / 12 * pD + 7 / 4 * qD, "rel", 1e-12)
    check(f"{s} six-ordering value in the calculation frame vs derived3 (labelled frame-dependent)",
          VAL["kp"]["kp_reading_test"]["systems"][s]["six_orderings_calc_frame_frame_dependent"], kp_six(re_d(k)),
          "rel", 1e-12)
    D0 = ksym(full(re_d(k)))
    cyc_rot, six_rot = [], []
    for ang in ((0.3, 0.7, 1.1), (1.9, 2.2, 0.4), (2.5, 0.9, 4.0)):
        Dr = rotate(D0, rot_euler(*ang))
        cyc_rot.append(kp_set(Dr, ((0, 1, 2), (1, 2, 0), (2, 0, 1))))
        six_rot.append(kp_set(Dr, list(itertools.permutations(range(3)))))
    check(f"{s} cyclic set invariant under three fixed rotations (1e-12)", True,
          all(abs(x - kc) <= 1e-12 * kc for x in cyc_rot))
    check(f"{s} six-ordering reading changes under the same rotations (> 1e-3 relative)", True,
          max(abs(x - kp_six(re_d(k))) for x in six_rot) > 1e-3 * kc)
    expect(s, f"d_sq_powder_total_power_par_plus_perp_1064nm_{tag}_ar1083", r(QA[k]["total"], 5, "kp" + s))
# parallel values against the rows of record (Fibonacci there; exact here)
for n, k, kk, dec in ((187, "NO3", "KDP_a", 2), (203, "NO3", "KDP_b", 2), (629, "H2PO4", "KDP_a", 3),
                      (630, "H2PO4", "KDP_b", 3), (631, "ClO4", "KDP_a", 3), (632, "ClO4", "KDP_b", 3)):
    check(f"L{n} parallel ratio reproduced by the exact average", row(n)[2], r(QA[k]["par"] / QA[kk]["par"], dec, "x"))
for n, k in ((633, "KDP_a"), (634, "KDP_b"), (635, "NO3"), (636, "H2PO4"), (637, "ClO4")):
    check(f"L{n} d_eff,rms (parallel) reproduced", row(n)[2], r(math.sqrt(QA[k]["par"]), 4, "x"))
check("L694 <d_par^2> SA_NO3 reproduced", row(694)[2], r(QA["NO3"]["par"], 5, "x"))
p18 = J["S18"]["points"]["1064"]
check("san_powder_benchmark.json powder_ratio_perp (Fibonacci) vs quadrature perp ratio", p18["powder_ratio_perp"],
      QA["NO3"]["perp"] / QA["KDP_a"]["perp"], "rel", 2e-4)
for k in ("NO3", "H2PO4", "ClO4"):
    for kk, lab in (("KDP_a", "KDP"), ("KDP_b", "KDP_b")):
        s, tag = SYS[k]
        x = QA[k]["total"] / QA[kk]["total"]
        check(f"{s}/{SYS[kk][0]} total-power ratio vs derived3", VAL["kp"]["ratios"][f"{s}/{SYS[kk][0]}"]["total"], x,
              "rel", 1e-12)
        check(f"{s}/{SYS[kk][0]} cyclic-set ratio vs derived3",
              VAL["kp"]["ratios"][f"{s}/{SYS[kk][0]}"]["kp_cheng_cyclic_on_D"],
              kp_cyclic(re_d(k)) / kp_cyclic(re_d(kk)), "rel", 1e-12)
        check(f"{s}/{SYS[kk][0]} <|P|^2> ratio vs derived3", VAL["kp"]["ratios"][f"{s}/{SYS[kk][0]}"]["P2"],
              QA[k]["P2"] / QA[kk]["P2"], "rel", 1e-12)
        expect(s, f"powder_SHG_total_power_x_{lab}_1064nm_{tag}_ar1083", r(x, 3, "kr" + s + kk))
# static LDA pilot tensors
pcN = q3["R_LF_blocks"]["924"]["full_projected"]["per_component"]
pkK = s1["R_LF"]["440"]["full_mm2_projected"]["per_component_Fdd2"]
KVm = {"113": "d15", "223": "d24", "311": "d31", "322": "d32", "333": "d33"}
qN = {s_: quad_avg({QV[c]: v[f] for c, v in pcN.items()}) for s_, f in (("DFPT", "d_num"), ("IPA", "d_IPA"))}
qK = {s_: quad_avg({KVm[c]: v[f] for c, v in pkK.items()}) for s_, f in (("DFPT", "d_num"), ("IPA", "d_IPA"))}
RN, RK = math.sqrt(qN["DFPT"]["total"] / qN["IPA"]["total"]), math.sqrt(qK["DFPT"]["total"] / qK["IPA"]["total"])
RNp, RKp = math.sqrt(qN["DFPT"]["par"] / qN["IPA"]["par"]), math.sqrt(qK["DFPT"]["par"] / qK["IPA"]["par"])
check("pilot R_LF parallel (exact) SA_NO3 rounds to L618", row(618)[2], r(RNp, 4, "x"))
check("pilot R_LF parallel (exact) KDP_a rounds to L520", row(520)[2], r(RKp, 4, "x"))
check("pilot T parallel (exact) rounds to L619", row(619)[2], r(RNp / RKp, 4, "x"))
check("pilot R_LF total SA_NO3 vs derived3", VAL["kp"]["pilot"]["SA_NO3"]["R_LF_total"], RN, "rel", 1e-12)
check("pilot R_LF total KDP_a vs derived3", VAL["kp"]["pilot"]["KDP_a_Fdd2"]["R_LF_total"], RK, "rel", 1e-12)
expect("SA_NO3", "R_LF_static_LDA_total_power_powder", r(RN, 4, "rn"))
expect("KDP_a_Fdd2", "R_LF_static_LDA_total_power_powder", r(RK, 4, "rk"))
expect("SA_NO3", "R_LF_static_LDA_total_power_ratio_T_to_KDP_a", r(RN / RK, 4, "tt"))
cN = {s_: kp_cyclic({QV[c]: v[f] for c, v in pcN.items()}) for s_, f in (("DFPT", "d_num"), ("IPA", "d_IPA"))}
cK = {s_: kp_cyclic({KVm[c]: v[f] for c, v in pkK.items()}) for s_, f in (("DFPT", "d_num"), ("IPA", "d_IPA"))}
check("pilot T with the cyclic coefficient set vs derived3", VAL["kp"]["pilot"]["T_kp_cheng_cyclic_on_D"],
      math.sqrt(cN["DFPT"] / cN["IPA"]) / math.sqrt(cK["DFPT"] / cK["IPA"]), "rel", 1e-12)
check("pilot T with <|P|^2> vs derived3", VAL["kp"]["pilot"]["T_P2"],
      math.sqrt(qN["DFPT"]["P2"] / qN["IPA"]["P2"]) / math.sqrt(qK["DFPT"]["P2"] / qK["IPA"]["P2"]), "rel", 1e-12)
lone = quad_avg({"d33": 1.0})
check("lone d33: total = 18/105 (parallel 15/105 + perpendicular 3/105)", 18 / 105, lone["total"], "abs", 1e-15)
check("lone d33: cyclic coefficient set gives 19/105", 19 / 105, kp_cyclic({"d33": 1.0}), "abs", 1e-15)
check("lone D_xyz (d14 = d25 = d36 = 1): cyclic set gives 5/7", 5 / 7, kp_cyclic({"d14": 1.0, "d25": 1.0, "d36": 1.0}),
      "abs", 1e-15)
check("lone D_xxz (d15 = d31 = 1): cyclic set gives 44/105", 44 / 105, kp_cyclic({"d15": 1.0, "d31": 1.0}), "abs",
      1e-15)

# ================================================================== M5 (normalised Kleinman spread)
SETS = ["xxy/yxx", "xxz/zxx", "xyy/yxy", "yyz/zyy", "xzz/zxz", "yzz/zyz", "xyz/yxz/zxy"]
VO = {"xx": 1, "yy": 2, "zz": 3, "yz": 4, "zy": 4, "xz": 5, "zx": 5, "xy": 6, "yx": 6}
KLR = {"NO3": (186, "SA_NO3", "production"), "H2PO4": (175, "SA_H2PO4", "production"), "ClO4": (329, "SA_ClO4", "a8"),
       "KDP_a": (690, "KDP_a_Fdd2", "production"), "KDP_b": (691, "KDP_b_ice", "production"),
       "H2PO4_nb14_1288": (245, "SA_H2PO4", "nb14_1288")}
for k, (n, s, tag) in KLR.items():
    c2 = J[k]["results"][0]["chi2"]
    low = c2["static"]["chi_pm_V"]
    comp = c2["computed"]
    mx0 = max(abs(low[c][0]) for c in comp)
    best, raw_best = (0.0, None), (0.0, None)
    for st_ in SETS:
        mem = st_.split("/")
        if not all(m_ in comp for m_ in mem):
            continue
        v = [low[m_][0] for m_ in mem]
        big = max(abs(x) for x in v)
        if big < 1e-6 * mx0:
            continue
        name = "/".join(f"d{m_[0].translate(str.maketrans('xyz', '123'))}{VO[m_[1:]]}" for m_ in mem)
        ns = (max(v) - min(v)) / mx0
        rs_ = (max(v) - min(v)) / big
        if ns > best[0]:
            best = (ns, name)
        if rs_ > raw_best[0]:
            raw_best = (rs_, name)
    check(f"{s} {tag}: largest per-set spread reproduces L{n}", row(n)[2], r(100 * raw_best[0], 1, "x"))
    check(f"{s} {tag}: normalised spread vs derived3", VAL["kl"][k]["norm_spread_max"], best[0], "rel", 1e-12)
    check(f"{s} {tag}: set of the largest normalised spread", VAL["kl"][k]["norm_spread_max_set"], best[1])
    if k != "H2PO4_nb14_1288":
        expect(s, f"Kleinman_spread_lowest_omega_normalised_by_max_abs_d_{tag}_ar1083", r(100 * best[0], 1, "kl" + s))

# ================================================================== M9 (max |d_par| over directions)


def dpar_max_m(dv):
    """point group m (mirror normal y): derived2's 1-D reduction"""
    Dxxx, Dzzz = dv["d11"], dv["d33"]
    Dxyy, Dxzz = (dv["d12"] + 2 * dv["d26"]) / 3, (dv["d13"] + 2 * dv["d35"]) / 3
    Dxxz, Dyyz = (2 * dv["d15"] + dv["d31"]) / 3, (2 * dv["d24"] + dv["d32"]) / 3

    def best(psi):
        px, pz = math.cos(psi), math.sin(psi)
        F_ = Dxxx * px ** 3 + 3 * Dxxz * px * px * pz + 3 * Dxzz * px * pz * pz + Dzzz * pz ** 3
        g = Dxyy * px + Dyyz * pz
        out = (abs(F_), 1.0)
        den = 3 * g - F_
        if den != 0.0:
            c2_ = g / den
            if 0.0 < c2_ < 1.0:
                c = math.sqrt(c2_)
                if abs(2 * g * c) > out[0]:
                    out = (abs(2 * g * c), c)
        return out
    return golden_1d(best, 2 * math.pi)


def golden_1d(best, period, M=720000):
    step = period / M
    k = max(range(M), key=lambda j: best(j * step)[0])
    lo, hi = (k - 2) * step, (k + 2) * step
    gr = (math.sqrt(5) - 1) / 2
    for _ in range(200):
        a1, a2 = hi - gr * (hi - lo), lo + gr * (hi - lo)
        if best(a1)[0] >= best(a2)[0]:
            hi = a2
        else:
            lo = a1
    return best((lo + hi) / 2)[0]


def dpar_max_2(dv):
    """point group 2 with the axis along y: d_par = c (Dyyy c^2 + 3 (1 - c^2) q), c = n_y, q = p.Q.p for the in-plane
    unit vector p; for each q in [q_min, q_max] (eigenvalues of Q) the best c is 1 or c^2 = q / (3 q - Dyyy)"""
    Dyyy = dv["d22"]
    Dxxy = (dv["d21"] + 2 * dv["d16"]) / 3
    Dyzz = (dv["d23"] + 2 * dv["d34"]) / 3
    Dxyz = (dv["d14"] + dv["d25"] + dv["d36"]) / 3
    for c in dv:
        if c not in ("d14", "d16", "d21", "d22", "d23", "d25", "d34", "d36") and dv[c] != 0.0:
            sys.exit(f"STOP: component {c} not allowed in point group 2 (axis y)")
    tr, det = Dxxy + Dyzz, Dxxy * Dyzz - Dxyz ** 2
    disc = math.sqrt(tr * tr / 4 - det)
    qmin, qmax = tr / 2 - disc, tr / 2 + disc

    def best(u):
        q = qmin + (qmax - qmin) * (0.5 - 0.5 * math.cos(u))
        out = (abs(Dyyy), 1.0)
        den = 3 * q - Dyyy
        if den != 0.0:
            c2_ = q / den
            if 0.0 < c2_ < 1.0:
                c = math.sqrt(c2_)
                v = abs(c * (Dyyy * c2_ + 3 * (1 - c2_) * q))
                if v > out[0]:
                    out = (v, c)
        return out
    return golden_1d(best, math.pi, 200000)


for k, fn, s, q in (("H2PO4", dpar_max_m, "SA_H2PO4", "max_abs_d_par_over_directions_1064nm_production_ar1083"),
                    ("ClO4", dpar_max_2, "SA_ClO4", "max_abs_d_par_over_directions_1064nm_a8_ar1083"),
                    ("NO3", dpar_max_m, "SA_NO3", None)):
    v = fn(re_d(k))
    check(f"{s} max |d_par| (1-D reduction) vs derived3 (Fibonacci + Nelder-Mead)", VAL["dpar"][s]["max_abs_d_par"], v,
          "rel", 1e-9)
    nvec = VAL["dpar"][s]["direction"]
    D = ksym(full(re_d(k)))
    direct = sum(D[i][j][kk] * nvec[i] * nvec[j] * nvec[kk] for i in range(3) for j in range(3) for kk in range(3))
    check(f"{s} max |d_par|: 27-term sum along the derived3 direction", v, abs(direct), "rel", 1e-9)
    check(f"{s} max |d_par| >= max |Re d_ii| (axis components)", True,
          v >= max(abs(re_d(k)[c]) for c in ("d11", "d22", "d33")) - 1e-12)
    if q:
        expect(s, q, r(v, 4, "dp" + s))
    else:
        check("SA_NO3 max |d_par| reproduces L1156", row(1156)[2], r(v, 4, "x"))

# ================================================================== M11 (Gamma HSE - PBE shifts)
ht = TXT["HSE"]
iexx = ht.index("EXX self-consistency reached")
pat = re.compile(r"k = 0\.0000 0\.0000 0\.0000 \(\s*\d+ PWs\)\s+bands \(ev\):\s*\n(.*?)\n\s*occupation numbers", re.S)
bl = [(m_.start(), [float(x) for x in m_.group(1).split()]) for m_ in pat.finditer(ht)]
pbe = bl[0][1]
hse = [b for pos, b in bl if pos < iexx][-1]
hdr_lines = [ht[:pos].count("\n") + 1 for pos, _ in bl]
check("Gamma eigenvalue headers (PBE first, final HSE) at the lines derived3 cites",
      [VAL["gam"]["pbe_eig_header_line"], VAL["gam"]["hse_eig_header_line"]],
      [hdr_lines[0], [ln for (pos, _), ln in zip(bl, hdr_lines) if pos < iexx][-1]])
nocc = J["SC_NO3"]["nocc"]
check("Gamma blocks have 100 bands", [100, 100], [len(pbe), len(hse)])
check("HSE RESULT.md prints the PBE and HSE edges",
      f"{pbe[nocc - 1]:.4f} / {pbe[nocc]:.4f} | 3.7146 |", TXT["HSE_RES"], "in")
check("HSE RESULT.md prints the final HSE edges", f"−{abs(hse[nocc - 1]):.4f} / {hse[nocc]:.4f} | **5.3405** |",
      TXT["HSE_RES"], "in")
dH = (hse[nocc] - hse[nocc - 1]) - (pbe[nocc] - pbe[nocc - 1])
check("Delta_HSE reproduces L153", row(153)[2], r(dH, 4, "x"))
sh = [a - b for a, b in zip(hse, pbe)]
a6 = TXT["A6"].split("| SA_NO3 (`hse_nc_e90.out`, 64dd95d5) |")[1].split("\n")[0].split("|")
check("A6 section 7 prints the SA_NO3 top-10 VB / bottom-10 CB shift spreads (0.443 / 0.246)",
      [a6[0].strip(), a6[2].strip()], [r(max(sh[nocc - 10:nocc]) - min(sh[nocc - 10:nocc]), 3, "x"),
                                       r(max(sh[nocc:nocc + 10]) - min(sh[nocc:nocc + 10]), 3, "x")])
check("A6 spreads vs derived3", [VAL["gam"]["top10_vb_shift_spread_A6"], VAL["gam"]["bottom10_cb_shift_spread_A6"]],
      [max(sh[nocc - 10:nocc]) - min(sh[nocc - 10:nocc]), max(sh[nocc:nocc + 10]) - min(sh[nocc:nocc + 10])])
for W, tag in ((0.5, "0.5eV"), (1.0, "1.0eV"), (0.2, None)):
    vb = [n for n in range(nocc) if pbe[nocc - 1] - pbe[n] <= W + 1e-9]
    cb = [n for n in range(nocc, len(pbe)) if pbe[n] - pbe[nocc] <= W + 1e-9]
    svb = max(sh[n] for n in vb) - min(sh[n] for n in vb)
    scb = max(sh[n] for n in cb) - min(sh[n] for n in cb)
    pr = [sh[c] - sh[v] - dH for v in vb for c in cb]
    w = VAL["gam"]["windows"][f"{W:.1f}"]
    check(f"Gamma window {W} eV: VB/CB spreads vs derived3", [w["vb_shift_spread"], w["cb_shift_spread"]], [svb, scb])
    check(f"Gamma window {W} eV: pair deviation range vs derived3",
          [w["pair_minus_Delta_min"], w["pair_minus_Delta_max"]], [min(pr), max(pr)])
    if tag:
        expect("SA_NO3", f"Delta_HSE_shift_spread_VB_top_CB_bottom_{tag}_Gamma_NC_rank_matched",
               r(svb, 4, "g" + tag) + "/" + r(scb, 4, "g" + tag))
        expect("SA_NO3", f"Delta_HSE_pair_correction_minus_Delta_HSE_min_max_VB_top_CB_bottom_{tag}_Gamma_NC_rank_matched",
               rs(min(pr), 4, "p" + tag) + "/" + rs(max(pr), 4, "p" + tag))

# ================================================================== m2 (R1 LDA vs PBE)
R5 = q3["reported"]["R5_LDA_eps_inf_and_gap"]
R6 = q3["reported"]["R6_R1_LDA_vs_PBE"]
case = next(c for c in J["EPS5"]["cases"] if c["case"] == "sciss0")
AX = ("xx", "yy", "zz")
lda = [(R6["eps_IPA_LDA_w1"][a] - 1) / (R5["eps_LDA_DS4"][a] - 1) for a in AX]
pbe1 = [(case["ipa"]["eps_cart"][a] - 1) / (case["dfpt"]["eps_cart"][a] - 1) for a in AX]
check("eps_inf_lf_vs_ipa.json sciss0: IPA at the lowest omega, scissor 0", [0.0, 0.0],
      [case["scissor_Ha"], case["ipa"]["scissor_Ha"]])
for a, x, y in zip(AX, lda, pbe1):
    check(f"R1_LDA {a} vs derived3", VAL["r1"]["R1_LDA"][a], x, "rel", 1e-13)
    check(f"R1_PBE {a} from stage5 eps vs derived3", VAL["r1"]["R1_PBE_sciss0"][a], y, "rel", 1e-12)
ls, ps = "/".join(r(x, 4, "l") for x in lda), "/".join(r(x, 4, "p") for x in pbe1)
ds = "/".join(rs(100 * (x / y - 1), 2, "d") for x, y in zip(lda, pbe1))
check("RESULT_q3.md prints R1_LDA and R1_PBE", f"R1_LDA = {ls.replace('/', ' / ')}, against R1_PBE = "
      f"{ps.replace('/', ' / ')}", flat(TXT["Q3MD"]), "in")
check("RESULT_q3.md prints the differences", f"The differences are {ds.replace('/', ' / ')} %", flat(TXT["Q3MD"]), "in")
expect("SA_NO3", "R1_linear_IPA_over_LF_LDA_sciss0_xx_yy_zz", ls)
expect("SA_NO3", "R1_linear_IPA_over_LF_PBE_sciss0_xx_yy_zz", ps)
expect("SA_NO3", "R1_linear_LDA_vs_PBE_sciss0_rel_diff_xx_yy_zz", ds)

# ================================================================== m20 (KDP_a tetragonal d36 / d14)
dn36 = (pkK["113"]["d_num"] - pkK["223"]["d_num"]) / 2
di36 = (pkK["311"]["d_IPA"] - pkK["322"]["d_IPA"]) / 2
di14 = (pkK["113"]["d_IPA"] - pkK["223"]["d_IPA"]) / 2
check("KDP_a DFPT d36 from the L522 6-decimal row (d15, d24) within 1e-6", dn36,
      (float(row(522)[2].split("/")[0]) - float(row(522)[2].split("/")[1])) / 2, "abs", 1e-6)
check("KDP_a IPA d36 from L523 (d31, d32) within 1e-6", di36,
      (float(row(523)[2].split("/")[1]) - float(row(523)[2].split("/")[3])) / 2, "abs", 1e-6)
check("L519 note prints d36 / d14 DFPT/IPA", f"d36 {r(dn36, 6, 'x')}/{r(di36, 6, 'x')} pm/V, d14 "
      f"{r(dn36, 6, 'x')}/{r(di14, 6, 'x')} pm/V", row(519)[8], "in")
check("KDP_a DFPT d36 vs derived3", VAL["kdpd"]["DFPT_d36_t"], dn36, "rel", 1e-14)
check("KDP_a IPA d36 vs derived3", VAL["kdpd"]["IPA_d36_t"], di36, "rel", 1e-14)
check("KDP_a IPA d14 vs derived3", VAL["kdpd"]["IPA_d14_t"], di14, "rel", 1e-14)
expect("KDP_a_Fdd2", "d_static_DFPT_LDA_full_mm2proj_d36_d14_tetragonal_frame", r(dn36, 6, "k1") + "/" + r(dn36, 6, "k1"))
expect("KDP_a_Fdd2", "d_static_IPA_LDA_nbs440_d36_d14_tetragonal_frame", r(di36, 6, "k2") + "/" + r(di14, 6, "k2"))

fails = [c for c in CHECKS if not c["pass"]]
out = {"script": "analysis/s2_20261203/derived3/independent_check.py", "python": sys.version.split()[0],
       "values_file": {"path": A.values, "md5": md5b(open(A.values, "rb").read())},
       "inputs": {k: {"path": v[0], "md5": v[1]} for k, v in SRC.items()},
       "alp_raw_files_checked_against": f"{NORM}/runs/MD5SUMS.txt",
       "summary_csv": {"lines": SUMMARY_LINES, "md5": SUMMARY_MD5},
       "n_checks": len(CHECKS), "n_pass": len(CHECKS) - len(fails), "n_fail": len(fails),
       "near_ties_in_rounding": TIES, "expected_row_values": EXP, "checks": CHECKS}
with open(A.out, "w") as fh:
    fh.write(json.dumps(out, indent=1, sort_keys=True, default=str) + "\n")
print(f"{len(CHECKS) - len(fails)}/{len(CHECKS)} checks PASS; {len(EXP)} expected row values; near ties: {TIES}")
for c in fails:
    print("FAIL:", c["check"], "expected", c["expected"], "got", c["got"])
sys.exit(1 if fails else 0)
