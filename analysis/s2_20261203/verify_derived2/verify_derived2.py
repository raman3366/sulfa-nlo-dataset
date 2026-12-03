#!/usr/bin/env python3
"""verify_derived2.py -- independent verifier of S2 track derived2 (3 Dec 2026). Post-processing only.

Recomputes every value of analysis/s2_20261203/derived2/candidate_rows.csv from the primary sources with code written
here (no import of the builder's scripts or of scripts/optics_tools.py):
  * powder <d_par^2> by direct numerical quadrature over the sphere (Gauss-Legendre in cos(theta) x uniform phi,
    exact for the degree-6 polynomial d_par(n)^2), and by the exact pairing formula (2|D|^2 + 3|t|^2)/35;
  * Kleinman symmetrisation, l = 1 / l = 3 split by explicit projection (|D3| as the norm of D - D1, not by
    subtraction of squares);
  * every ratio and percentage from full-precision JSON fields.
Rounds each value once (Decimal, ROUND_HALF_UP and ROUND_HALF_EVEN both) and compares with the candidate strings.
Stdlib only.  Usage:  python3 -I verify_derived2.py --root REPO_OR_MIRROR --cand candidate_rows.csv --out out.json
"""
import argparse
import csv
import hashlib
import itertools
import json
import math
import os
import sys
from decimal import Decimal, ROUND_HALF_UP, ROUND_HALF_EVEN

ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True)
ap.add_argument("--cand", required=True)
ap.add_argument("--out", required=True)
A = ap.parse_args()
R = A.root

PINS = {
    "validation/lf_chi2_pilot/RESULT_q3_SA_NO3.json": "f8b589f6a96d459c4442a0cc85629f72",
    "validation/lf_chi2_pilot/RESULT_step1_KDPa_mm2.json": "fb2ee3c1f0116d9b43cf9a31767b94b9",
    "validation/optic1083/s18/san_powder_benchmark.json": "9ae95f520d2955cc0169a3bd7a392928",
    "validation/optic1083/p6/kdpb_benchmarks.json": "e956cd44a205e2b4834f823a93d12dbd",
    "results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json": "81730d4eb02993f24fc9bddac0eae84f",
    "results/stage3/SA_NO3/production_ar1083/optic_hse_minus300meV_analysis.json": "3e10a96f4b2291659fcebb2f95b1f1b4",
    "results/stage3/SA_NO3/production_ar1083/optic_hse_plus300meV_analysis.json": "bc4fd850ee96b196f32cb2e2cff0a483",
    "results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json": "0c13fb5e0abc66ad406da2b81caf1025",
    "results/stage3/SA_H2PO4/production_ar1083/optic_hse_minus300meV_analysis.json": "887628f391610d0493c79ce24f8d6d23",
    "results/stage3/SA_H2PO4/production_ar1083/optic_hse_plus300meV_analysis.json": "33eca53ada55173c29b9155399862545",
    "results/stage3/SA_H2PO4/production_ar1083/optic_hse_nbs506_analysis.json": "d43572db133bc6a4ae218af474031571",
    "results/stage3/SA_H2PO4/production_ar1083/optic_hse_nbs759_analysis.json": "06635efdaa7d05dd4f3a3bde8d299fef",
    "results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json": "ae795c508b81b16c3b86f76f0c9f9b65",
    "results/stage3/SA_ClO4/a8_ar1083/optic_hse_minus300meV_nbs2024_analysis.json": "c1e3fbc51e6939d9ab1044fb41bfff29",
    "results/stage3/SA_ClO4/a8_ar1083/optic_hse_plus300meV_nbs2024_analysis.json": "e43233dea57b777ba339ca9966b85253",
    "results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json": "6105ddfb9904e666df1650fbcf0dee54",
    "results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_minus300meV_analysis.json": "9cec87e9be99cb683cbadaa944e32541",
    "results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_plus300meV_analysis.json": "b68b66c7bd7bd043e8a5cf8af356e746",
    "results/stage3/KDP_b_ice/production_ar1083/optic_hse_analysis.json": "eeae75c74237faaae119a87ee484a1a8",
    "results/stage3/KDP_b_ice/production_ar1083/optic_hse_minus300meV_analysis.json": "55aa42b894576f8b753a95f61cc344e4",
    "results/stage3/KDP_b_ice/production_ar1083/optic_hse_plus300meV_analysis.json": "f65264e60613b51a1ea462a7a149ed9b",
    "results/stage2/SA_NO3/scissor_nc.json": "50481a5951658ffa7f858c3721b72183",
    "results/stage2/SA_H2PO4/scissor_nc.json": "ae4f010a8c3393f0edb85c002a13fd66",
    "results/stage2/SA_ClO4/scissor_nc.json": "27801a01c0757b71f125b9cb8bd5cafd",
    "results/stage2/KDP_a_Fdd2/scissor_nc.json": "fd09be471d14c40694825f5cc6cbb575",
    "results/stage2/KDP_b_ice/scissor_nc.json": "0fc2dfa514e319fda4f547cd10e5a660",
    "results/conv/compare_SA_H2PO4_k.json": "b2dfe6d770c5fff5a4fdadd29b815ef9",
    "analysis/s2_20261202/lf/candidate_rows_map.json": "8d5d6ec35e7e380fbfc89b5d302e047e",
    "analysis/s2_20261202/shg/shg_values.json": "011712e9deac5b467f58cac53534630b",
}
SUMMARY, NLINES, SMD5 = "results/summary.csv", 1099, "e9da6ff2addd8b5ff142fc9621ddac94"
HA_EV = 27.211386245988

out = {"md5": {}, "values": {}, "row_checks": [], "extra": {}}
bad = []


def md5(path):
    with open(path, "rb") as fh:
        return hashlib.md5(fh.read()).hexdigest()


for rel, m in PINS.items():
    got = md5(os.path.join(R, rel))
    out["md5"][rel] = got
    if got != m:
        bad.append(f"md5 {rel} {got} != {m}")
raw = open(os.path.join(R, SUMMARY), "rb").read().splitlines(keepends=True)
smd5 = hashlib.md5(b"".join(raw[:NLINES])).hexdigest()
out["md5"]["summary_first_1099"] = smd5
if smd5 != SMD5:
    bad.append("summary.csv first 1099 lines md5")


def row(n):
    return next(csv.reader([raw[n - 1].decode("utf-8").rstrip("\r\n")]))


def J(rel):
    with open(os.path.join(R, rel)) as fh:
        return json.load(fh)


# ------------------------------------------------------------------ tensor tools (own implementation)
VO = {"1": (0, 0), "2": (1, 1), "3": (2, 2), "4": (1, 2), "5": (0, 2), "6": (0, 1)}


def tens(voigt):
    """Voigt dict {'d11': x, ...} -> nested 3x3x3 list, d[i][j][k] = d[i][k][j]"""
    d = [[[0.0] * 3 for _ in range(3)] for _ in range(3)]
    for c, v in voigt.items():
        i = int(c[1]) - 1
        j, k = VO[c[2]]
        d[i][j][k] = v
        d[i][k][j] = v
    return d


def ksym(d):
    D = [[[0.0] * 3 for _ in range(3)] for _ in range(3)]
    for i, j, k in itertools.product(range(3), repeat=3):
        D[i][j][k] = (d[i][j][k] + d[i][k][j] + d[j][i][k] + d[j][k][i] + d[k][i][j] + d[k][j][i]) / 6.0
    return D


def norm2(d):
    return sum(d[i][j][k] ** 2 for i, j, k in itertools.product(range(3), repeat=3))


def split(d):
    D = ksym(d)
    t = [sum(D[i][j][j] for j in range(3)) for i in range(3)]
    dl = lambda a, b: 1.0 if a == b else 0.0
    D1 = [[[(t[i] * dl(j, k) + t[j] * dl(i, k) + t[k] * dl(i, j)) / 5.0 for k in range(3)] for j in range(3)]
          for i in range(3)]
    D3 = [[[D[i][j][k] - D1[i][j][k] for k in range(3)] for j in range(3)] for i in range(3)]
    tr3 = max(abs(sum(D3[i][j][j] for j in range(3))) for i in range(3))
    n1, n3, nD = math.sqrt(norm2(D1)), math.sqrt(norm2(D3)), math.sqrt(norm2(D))
    tt = sum(x * x for x in t)
    return dict(t=t, nD=nD, n1=n1, n3=n3, tr3=tr3, pair=(2 * nD ** 2 + 3 * tt) / 35.0)


# Gauss-Legendre nodes (Newton on P_n)
def gauss_legendre(n):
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
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


GLX, GLW = gauss_legendre(10)
NPHI = 24


def powder_quad(d):
    """<d_par^2> = (1/4pi) int (sum_ijk d_ijk n_i n_j n_k)^2 dOmega; exact for this degree-6 polynomial"""
    s = 0.0
    for x, w in zip(GLX, GLW):
        st = math.sqrt(1 - x * x)
        for m in range(NPHI):
            ph = 2 * math.pi * m / NPHI
            n = (st * math.cos(ph), st * math.sin(ph), x)
            v = sum(d[i][j][k] * n[i] * n[j] * n[k] for i, j, k in itertools.product(range(3), repeat=3))
            s += w * v * v
    return s / (2.0 * NPHI)  # sum w = 2, so mean over sphere = s/(2*NPHI)


S3 = "results/stage3"
F = {
    "NO3": f"{S3}/SA_NO3/production_ar1083/optic_hse_analysis.json",
    "NO3_m": f"{S3}/SA_NO3/production_ar1083/optic_hse_minus300meV_analysis.json",
    "NO3_p": f"{S3}/SA_NO3/production_ar1083/optic_hse_plus300meV_analysis.json",
    "H2PO4": f"{S3}/SA_H2PO4/production_ar1083/optic_hse_analysis.json",
    "H2PO4_m": f"{S3}/SA_H2PO4/production_ar1083/optic_hse_minus300meV_analysis.json",
    "H2PO4_p": f"{S3}/SA_H2PO4/production_ar1083/optic_hse_plus300meV_analysis.json",
    "H2PO4_506": f"{S3}/SA_H2PO4/production_ar1083/optic_hse_nbs506_analysis.json",
    "H2PO4_759": f"{S3}/SA_H2PO4/production_ar1083/optic_hse_nbs759_analysis.json",
    "ClO4": f"{S3}/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json",
    "ClO4_m": f"{S3}/SA_ClO4/a8_ar1083/optic_hse_minus300meV_nbs2024_analysis.json",
    "ClO4_p": f"{S3}/SA_ClO4/a8_ar1083/optic_hse_plus300meV_nbs2024_analysis.json",
    "KDP_a": f"{S3}/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json",
    "KDP_a_m": f"{S3}/KDP_a_Fdd2/production_ar1083/optic_hse_minus300meV_analysis.json",
    "KDP_a_p": f"{S3}/KDP_a_Fdd2/production_ar1083/optic_hse_plus300meV_analysis.json",
    "KDP_b": f"{S3}/KDP_b_ice/production_ar1083/optic_hse_analysis.json",
    "KDP_b_m": f"{S3}/KDP_b_ice/production_ar1083/optic_hse_minus300meV_analysis.json",
    "KDP_b_p": f"{S3}/KDP_b_ice/production_ar1083/optic_hse_plus300meV_analysis.json",
}
RES = {k: J(v)["results"][0] for k, v in F.items()}
SC = {k: J(f"results/stage2/{n}/scissor_nc.json") for k, n in
      (("NO3", "SA_NO3"), ("H2PO4", "SA_H2PO4"), ("ClO4", "SA_ClO4"), ("KDP_a", "KDP_a_Fdd2"), ("KDP_b", "KDP_b_ice"))}
info = {}
for k, r in RES.items():
    p = r["optic_parameters"]
    b = r["chi2"]["at"]["1064"]
    info[k] = dict(sys=r["system"]["name"], pg=r["symmetry"]["pointgroup"], nbs=p["nband_sum"], sc=p["scissor"],
                   dar=p["do_antiresonant"], route=r["chi2"]["route"], ver=r["shg_normalisation"]["optic_version"],
                   E=b["E_eV"], lam=1239.8419843320026 / b["E_eV"])
    base = k.split("_")[0] if not k.startswith("KDP") else "_".join(k.split("_")[:2])
    s = SC[base]
    want = s["scissor_Ha"] if k == base else (s["scissor_minus300meV_Ha"] if k.endswith("_m") else
                                            s["scissor_plus300meV_Ha"] if k.endswith("_p") else s["scissor_Ha"])
    if p["scissor"] != want:
        bad.append(f"scissor {k} {p['scissor']} != {want}")
    if k.endswith("_m") or k.endswith("_p"):
        dE = (p["scissor"] - s["scissor_Ha"]) * HA_EV
        info[k]["shift_eV"] = dE
        if abs(abs(dE) - 0.3) > 2e-5:
            bad.append(f"shift {k} {dE} eV")
    if p["do_antiresonant"] is not False or r["chi2"]["route"] != "(R+AR)/2" or info[k]["ver"] != "10.8.3":
        bad.append(f"protocol {k}")
out["extra"]["optic_inputs"] = info


def reD(k):
    return {c: v[0] for c, v in RES[k]["chi2"]["at"]["1064"]["d_pm_V"].items() if v[0] != 0.0}


def maxmod(k):
    dd = RES[k]["chi2"]["at"]["1064"]["d_pm_V"]
    c = max(dd, key=lambda c: math.hypot(*dd[c]))
    return math.hypot(*dd[c]), c


def d36(k):
    return abs(RES[k]["chi2"]["at"]["1064"]["kdp"]["d36_t"][0])


PW = {}
for k in RES:
    d = tens(reD(k))
    q, p = powder_quad(d), split(d)["pair"]
    if abs(q - p) > 1e-12 * p:
        bad.append(f"quadrature vs pairing {k} {q} {p}")
    PW[k] = p
out["extra"]["powder_par"] = PW

V = out["values"]
# ================================================================ item 1
q3 = J("validation/lf_chi2_pilot/RESULT_q3_SA_NO3.json")["reported"]
st1 = J("validation/lf_chi2_pilot/RESULT_step1_KDPa_mm2.json")
RSA = math.sqrt(q3["R2_powder_and_max_component"]["dpar2_DFPT"] / q3["R2_powder_and_max_component"]["dpar2_IPA"])
RKA = st1["R_LF_of_record"]["R_LF_KP"]
if abs(RSA - q3["R2_powder_and_max_component"]["R_LF_KP"]) > 1e-12:
    bad.append("R_LF SA from dpar2")
T = RSA / RKA
T2 = T * T
V["T2"] = T2
Pa = PW["NO3"] / PW["KDP_a"]
Pb = PW["NO3"] / PW["KDP_b"]
s18 = J("validation/optic1083/s18/san_powder_benchmark.json")
p6 = J("validation/optic1083/p6/kdpb_benchmarks.json")
if abs(Pa - s18["points"]["1064"]["powder_ratio"]) > 2e-7 * Pa:
    bad.append(f"Pa {Pa} vs s18 {s18['points']['1064']['powder_ratio']}")
if abs(Pb - p6["powder_ratio"]["SA_NO3/KDP_b_ice"]["points"]["1064"]["powder_ratio"]) > 2e-7 * Pb:
    bad.append("Pb vs p6")
meas = float(row(188)[2])
V["est"] = Pa * T2
V["est_over_meas"] = Pa * T2 / meas
V["Pa_over_meas"] = Pa / meas
V["Pb_over_meas"] = Pb / meas
R7 = q3["R7_gap_evidence_linear"]
ch_sa = {a: R7["this_system"]["R1_PBE_hse"][a] / R7["this_system"]["R1_PBE_sciss0"][a] - 1 for a in ("xx", "yy", "zz")}
ch_ka = {a: R7["KDP_a"]["R1_PBE_hse"][a] / R7["KDP_a"]["R1_PBE_sciss0"][a] - 1 for a in ("xx", "yy", "zz")}
V["R7"] = [100 * (ch_sa[a] - ch_ka[a]) for a in ("xx", "yy", "zz")]
# linear analogue of T: R_LF,lin = 1/R1 (R1 = (eps_IPA - 1)/(eps_DFPT - 1) is IPA over LF)
V["R7_linear_T_analogue_pct"] = [100 * ((1 / (1 + ch_sa[a])) / (1 / (1 + ch_ka[a])) - 1) for a in ("xx", "yy", "zz")]
# static (lowest omega) IPA powder ratio x T^2, information
lo = s18["points"]
out["extra"]["s18_point_keys"] = list(lo.keys())
tm = q3["R8_section_6_5_test"]["T_matched_band_fractions"]
out["extra"]["variants"] = {k: Pa * v["T"] ** 2 for k, v in tm.items()}
out["extra"]["variant_PEAD"] = Pa * q3["R8_section_6_5_test"]["T_PEAD_both"]["T"] ** 2
out["extra"]["T"] = T

# ================================================================ item 2
Zrow = {"d11": 1082, "d12": 1083, "d13": 1084, "d15": 1085, "d24": 1086, "d33": 1087}
Z = {}
for c, n in Zrow.items():
    r = row(n)
    if r[0] != "SA_NO3" or r[1] != f"{c}_1064nm_calc_Zhang2026" or r[3] != "pm/V":
        bad.append(f"Zhang row L{n} {r[:4]}")
    Z[c] = float(r[2])


def compl(dv, mode):
    pairs = (("d12", "d26"), ("d13", "d35"), ("d15", "d31"), ("d24", "d32"))
    o = dict(dv)
    for a, b in pairs:
        if mode == "first":
            o[b] = dv[a]
        else:
            o[a] = dv[b]
    return o


zs = split(tens(compl(Z, "first")))
zq = powder_quad(tens(compl(Z, "first")))
ours = reD("NO3")
os_ = split(tens(ours))
o1 = split(tens(compl(ours, "first")))
o2 = split(tens(compl(ours, "second")))
V["Z_dpar2"] = zs["pair"]
V["Z_deff"] = math.sqrt(zs["pair"])
V["Z_v"] = zs["n1"]
V["Z_s"] = zs["n3"]
V["Z_vs"] = zs["n1"] / zs["n3"]
V["O_vs"] = os_["n1"] / os_["n3"]
V["r_dpar2"] = zs["pair"] / os_["pair"]
V["r_v"] = zs["n1"] / os_["n1"]
V["r_s"] = zs["n3"] / os_["n3"]
V["rv_dpar2"] = (zs["pair"] / o1["pair"], zs["pair"] / o2["pair"])
V["rv_v"] = (zs["n1"] / o1["n1"], zs["n1"] / o2["n1"])
V["rv_s"] = (zs["n3"] / o1["n3"], zs["n3"] / o2["n3"])
out["extra"]["zhang"] = dict(z=zs, quad=zq, ours=os_, o1=o1, o2=o2)
# rounding range (corners and centre and +-half on 7-point grid per component)
grid = [-0.005, -0.0025, 0.0, 0.0025, 0.005]
mins = {"pair": 1e9, "n1": 1e9, "n3": 1e9}
maxs = {"pair": -1e9, "n1": -1e9, "n3": -1e9}
for dl in itertools.product(grid, repeat=6):
    dv = {c: Z[c] + x for c, x in zip(Zrow, dl)}
    # closed forms: |D|^2 = d11^2 + 3(d12^2+d13^2+d15^2+d24^2) + d33^2; t = (d11+d12+d13, 0, d15+d24+d33)
    nD2 = dv["d11"] ** 2 + 3 * (dv["d12"] ** 2 + dv["d13"] ** 2 + dv["d15"] ** 2 + dv["d24"] ** 2) + dv["d33"] ** 2
    tt = (dv["d11"] + dv["d12"] + dv["d13"]) ** 2 + (dv["d15"] + dv["d24"] + dv["d33"]) ** 2
    vals = {"pair": (2 * nD2 + 3 * tt) / 35, "n1": math.sqrt(0.6 * tt), "n3": math.sqrt(nD2 - 0.6 * tt)}
    for kk, x in vals.items():
        mins[kk] = min(mins[kk], x)
        maxs[kk] = max(maxs[kk], x)
out["extra"]["zhang_range"] = {k: [mins[k], maxs[k]] for k in mins}
out["extra"]["zhang_ratio_range"] = {k: [mins[k] / os_[k], maxs[k] / os_[k]] for k in mins}
# closed-form cross-check of the split for Zhang
nD2 = Z["d11"] ** 2 + 3 * (Z["d12"] ** 2 + Z["d13"] ** 2 + Z["d15"] ** 2 + Z["d24"] ** 2) + Z["d33"] ** 2
if abs(nD2 - zs["nD"] ** 2) > 1e-12:
    bad.append("Zhang |D|^2 closed form")
shg = J("analysis/s2_20261202/shg/shg_values.json")["sources"]["NO3"]["points"]["1064"]["invariants"]
for kk, ref in (("n1", shg["norm_vector_part"]), ("n3", shg["norm_septor_part"]), ("pair", shg["powder_par_exact"])):
    if abs(os_[kk] - ref) > 1e-12:
        bad.append(f"ours {kk} vs shg_values")

# ================================================================ item 3: scissor like-for-like
SALT = ("NO3", "H2PO4", "ClO4")
KK = ("KDP_a", "KDP_b")
sc = {}
for s in SALT:
    for kk in KK:
        e = {}
        for sh in ("", "_m", "_p"):
            e["m" + sh] = maxmod(s + sh)[0] / d36(kk + sh)
            e["p" + sh] = PW[s + sh] / PW[kk + sh]
            e["comp" + sh] = maxmod(s + sh)[1]
        e["m_pct"] = (100 * (e["m_m"] / e["m"] - 1), 100 * (e["m_p"] / e["m"] - 1))
        e["p_pct"] = (100 * (e["p_m"] / e["p"] - 1), 100 * (e["p_p"] / e["p"] - 1))
        sc[f"{s}/{kk}"] = e
out["extra"]["sciss"] = sc
# KDP spread
V["spread_m"] = 100 * (d36("KDP_a") / d36("KDP_b") - 1)
V["spread_p"] = 100 * (PW["KDP_a"] / PW["KDP_b"] - 1)
for s in SALT:
    a, b = sc[f"{s}/KDP_a"], sc[f"{s}/KDP_b"]
    if abs(100 * (b["m"] / a["m"] - 1) - V["spread_m"]) > 1e-9 or abs(100 * (b["p"] / a["p"] - 1) - V["spread_p"]) > 1e-9:
        bad.append(f"spread {s}")
# QE - ABINIT max
lfm = J("analysis/s2_20261202/lf/candidate_rows_map.json")["qe_minus_abinit_points"]
# own from rows (2-decimal values) for a consistency check
qe = {"KDP_a_Fdd2": 844, "KDP_b_ice": 845, "KDP_c_midH": 846, "SA_H2PO4": 847, "SA_ClO4": 305, "SA_NO3": 311}
ab = {"KDP_a_Fdd2": 804, "KDP_b_ice": 805, "KDP_c_midH": 806, "SA_NO3": 807, "SA_H2PO4": 808, "SA_ClO4": 809}
fromrows = {}
for s in qe:
    rq, ra = row(qe[s]), row(ab[s])
    if rq[0] != s or ra[0] != s or rq[1] != "Delta_n_static_QE_ph_LF_change" or ra[1] != "Delta_n_static_DFPT_sciss0_LF_change":
        bad.append(f"QE/ABINIT rows {s}")
    fromrows[s] = float(rq[2]) - float(ra[2])
out["extra"]["qe_minus_abinit_from_rows"] = fromrows
out["extra"]["qe_minus_abinit_lfmap"] = lfm
V["qeab"] = max(abs(v) for v in lfm.values())
for s in lfm:
    if abs(lfm[s] - fromrows[s]) > 0.011:
        bad.append(f"QE-ABINIT {s}: map {lfm[s]} vs rows {fromrows[s]}")
# k mesh
kc = J("results/conv/compare_SA_H2PO4_k.json")["compare"]["rows"]
d0, d1 = kc[0]["metrics"]["d"], kc[1]["metrics"]["d"]
m0 = kc[0]["metrics"]["maxd"]
V["k_d31"] = 100 * (math.hypot(*d1["d31"]) - math.hypot(*d0["d31"])) / math.hypot(*d0["d31"])
out["extra"]["k_components"] = {c: [math.hypot(*d0[c]) / m0, 100 * (math.hypot(*d1[c]) - math.hypot(*d0[c])) / math.hypot(*d0[c])]
                                for c in d0 if d0[c][0] != 0.0}
out["extra"]["k_meshes"] = [kc[0]["kmesh"], kc[1]["kmesh"]]
# band steps SA_H2PO4
pb = {506: PW["H2PO4_506"] / PW["KDP_a"], 759: PW["H2PO4_759"] / PW["KDP_a"], 1012: PW["H2PO4"] / PW["KDP_a"]}
V["band_506"] = 100 * (pb[1012] - pb[506]) / pb[1012]
V["band_759"] = 100 * (pb[1012] - pb[759]) / pb[1012]
out["extra"]["band_pb"] = pb
out["extra"]["band_maxd"] = {n: maxmod(k)[0] for n, k in ((506, "H2PO4_506"), (759, "H2PO4_759"), (1012, "H2PO4"))}
out["extra"]["band_506_759"] = 100 * (pb[759] - pb[506]) / pb[759]


# ================================================================ formatting and comparison
def fmt(x, n, mode=ROUND_HALF_UP, sign=False):
    q = Decimal(repr(x)).quantize(Decimal(1).scaleb(-n), rounding=mode)
    s = f"{q:f}"
    if sign and not s.startswith("-"):
        s = "+" + s
    return s


def tie(x, n):
    y = abs(x) * 10 ** n
    return abs((y - math.floor(y)) - 0.5) < 1e-6


def pair(t, n, sign=True):
    return "/".join(fmt(x, n, sign=sign) for x in t)


EXP = {}
EXP[("SA_NO3", "R_LF_static_LDA_KP_ratio_T_squared_to_KDP_a")] = (fmt(V["T2"], 4), [V["T2"]], 4)
EXP[("SA_NO3", "powder_SHG_x_KDP_1064nm_LF_static_T2_scaled_estimate_production_ar1083")] = (fmt(V["est"], 2), [V["est"]], 2)
EXP[("SA_NO3", "powder_SHG_x_KDP_1064nm_LF_static_T2_scaled_estimate_over_measured_production_ar1083")] = (
    fmt(V["est_over_meas"], 2), [V["est_over_meas"]], 2)
EXP[("SA_NO3", "powder_SHG_x_KDP_1064nm_over_measured_production_ar1083")] = (fmt(V["Pa_over_meas"], 2), [V["Pa_over_meas"]], 2)
EXP[("SA_NO3", "powder_SHG_x_KDP_b_1064nm_over_measured_production_ar1083")] = (fmt(V["Pb_over_meas"], 2), [V["Pb_over_meas"]], 2)
EXP[("SA_NO3", "R_LF_static_LDA_KP_ratio_T_indicative_scissor_change_xx_yy_zz")] = (pair(V["R7"], 2, sign=False), V["R7"], 2)
zq_ = "1064nm_calc_Zhang2026_Kleinman_completed"
EXP[("SA_NO3", f"d_par_sq_powder_{zq_}")] = (fmt(V["Z_dpar2"], 5), [V["Z_dpar2"]], 5)
EXP[("SA_NO3", f"d_eff_rms_par_powder_{zq_}")] = (fmt(V["Z_deff"], 4), [V["Z_deff"]], 4)
EXP[("SA_NO3", f"d_Kleinman_sym_vector_part_norm_{zq_}")] = (fmt(V["Z_v"], 4), [V["Z_v"]], 4)
EXP[("SA_NO3", f"d_Kleinman_sym_septor_part_norm_{zq_}")] = (fmt(V["Z_s"], 4), [V["Z_s"]], 4)
EXP[("SA_NO3", f"d_Kleinman_sym_vector_to_septor_norm_ratio_{zq_}")] = (fmt(V["Z_vs"], 3), [V["Z_vs"]], 3)
EXP[("SA_NO3", "d_Kleinman_sym_vector_to_septor_norm_ratio_1064nm_production_ar1083")] = (fmt(V["O_vs"], 3), [V["O_vs"]], 3)
EXP[("SA_NO3", "d_par_sq_powder_1064nm_ratio_Zhang2026_over_production_ar1083")] = (fmt(V["r_dpar2"], 3), [V["r_dpar2"]], 3)
EXP[("SA_NO3", "d_Kleinman_sym_vector_part_norm_1064nm_ratio_Zhang2026_over_production_ar1083")] = (fmt(V["r_v"], 3), [V["r_v"]], 3)
EXP[("SA_NO3", "d_Kleinman_sym_septor_part_norm_1064nm_ratio_Zhang2026_over_production_ar1083")] = (fmt(V["r_s"], 3), [V["r_s"]], 3)
kv = "1064nm_ratio_Zhang2026_over_production_Kleinman_member_variants_ar1083"
EXP[("SA_NO3", f"d_par_sq_powder_{kv}")] = (pair(V["rv_dpar2"], 3, sign=False), list(V["rv_dpar2"]), 3)
EXP[("SA_NO3", f"d_Kleinman_sym_vector_part_norm_{kv}")] = (pair(V["rv_v"], 3, sign=False), list(V["rv_v"]), 3)
EXP[("SA_NO3", f"d_Kleinman_sym_septor_part_norm_{kv}")] = (pair(V["rv_s"], 3, sign=False), list(V["rv_s"]), 3)
SN = {"NO3": ("SA_NO3", "production_ar1083"), "H2PO4": ("SA_H2PO4", "production_ar1083"), "ClO4": ("SA_ClO4", "a8_ar1083")}
for s, (name, tag) in SN.items():
    for kk, lab, plab in (("KDP_a", "KDP_a", "KDP"), ("KDP_b", "KDP_b", "KDP_b")):
        e = sc[f"{s}/{kk}"]
        EXP[(name, f"max_abs_d_over_{lab}_d36_1064nm_scissor_sensitivity_like_for_like_{tag}")] = (pair(e["m_pct"], 1), list(e["m_pct"]), 1)
        EXP[(name, f"powder_SHG_x_{plab}_1064nm_scissor_sensitivity_like_for_like_{tag}")] = (pair(e["p_pct"], 1), list(e["p_pct"]), 1)
EXP[("KDP_b_ice", "salt_max_abs_d_over_d36_ratio_rel_change_KDP_b_vs_KDP_a_1064nm_production_ar1083")] = (fmt(V["spread_m"], 2), [V["spread_m"]], 2)
EXP[("KDP_b_ice", "salt_powder_SHG_ratio_rel_change_KDP_b_vs_KDP_a_1064nm_production_ar1083")] = (fmt(V["spread_p"], 2), [V["spread_p"]], 2)
EXP[("KDP_b_ice", "Delta_n_static_LF_change_QE_ph_minus_ABINIT_DFPT_sciss0_max_abs_6_systems")] = (fmt(V["qeab"], 2), [V["qeab"]], 2)
EXP[("SA_H2PO4", "conv_k_d31_rel_change_63_250")] = (fmt(V["k_d31"], 2), [V["k_d31"]], 2)
EXP[("SA_H2PO4", "powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_ar1083")] = (fmt(V["band_506"], 2), [V["band_506"]], 2)
EXP[("SA_H2PO4", "powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_759_1012_ar1083")] = (fmt(V["band_759"], 2), [V["band_759"]], 2)

with open(A.cand, newline="") as fh:
    cand = list(csv.reader(fh))
hdr = row(1)
if cand[0] != hdr:
    bad.append("candidate header != summary.csv line 1")
seen = set()
sumkeys = {(r[0], r[1]) for r in (row(n) for n in range(2, NLINES + 1))}
for r in cand[1:]:
    key = (r[0], r[1])
    if key in seen:
        bad.append(f"duplicate candidate key {key}")
    seen.add(key)
    if key in sumkeys:
        bad.append(f"candidate key already in summary.csv {key}")
    if key not in EXP:
        bad.append(f"no independent value for {key}")
        continue
    want, xs, n = EXP[key]
    # half-even variant
    he = "/".join(fmt(x, n, ROUND_HALF_EVEN, sign=r[2].startswith("+") or "/+" in r[2]) for x in xs)
    near = [x for x in xs if tie(x, n)]
    ok = (r[2] == want)
    out["row_checks"].append(dict(system=r[0], quantity=r[1], candidate=r[2], verifier=want, half_even=he,
                                  full=xs, near_tie=bool(near), match=ok, date=r[6], commit=r[7]))
    if not ok:
        bad.append(f"value {key}: candidate {r[2]} verifier {want} (full {xs})")
    if r[6] != "2026-12-03" or r[7] != "PENDING_COMMIT":
        bad.append(f"date/commit {key}")
for k in EXP:
    if k not in seen:
        bad.append(f"expected row missing from candidates {k}")
txt = open(A.cand, "rb").read()
out["extra"]["cand_ascii"] = all(b < 128 for b in txt)
out["extra"]["cand_crlf_only"] = txt.count(b"\r\n") == txt.count(b"\n")
out["extra"]["n_cand"] = len(cand) - 1
out["bad"] = bad
out["n_rows_matched"] = sum(1 for c in out["row_checks"] if c["match"])
with open(A.out, "w") as fh:
    json.dump(out, fh, indent=1, sort_keys=True, default=list)
print(f"rows checked {len(out['row_checks'])}, matched {out['n_rows_matched']}, problems {len(bad)}")
for b in bad:
    print("  BAD:", b)
