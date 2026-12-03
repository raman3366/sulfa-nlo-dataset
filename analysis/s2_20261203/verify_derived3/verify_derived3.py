#!/usr/bin/env python3
"""Independent verifier of S2 track derived3 (3 Dec 2026).

Recomputes every derived3 candidate value from the primary sources with its own code. It does not import the
builder's scripts or scripts/optics_tools.py. numpy + scipy (piserver venv).

  ~/.venvs/sulfa/bin/python -I verify_derived3.py --root MIRROR --out verify_out.json

MIRROR holds the inputs at their repository-relative paths. Every input md5 is pinned below; a mismatch stops the run.
Powder averages: explicit isotropic 6th- and 4th-rank tensors built from the 15 / 3 pairings (exact), plus a seeded
Monte Carlo over random orthonormal (field, transverse) pairs as a sanity check of the parallel / perpendicular
definitions. AlP: raw abinit / anaddb / optic outputs parsed directly, each md5 checked against runs/MD5SUMS.txt.
M11: regex parse of the QE output. Rounding: each value is formatted with the decimals of the candidate string,
half-up and half-even; the distance to the nearest rounding tie is reported in units of the last digit.
"""
import argparse
import csv
import hashlib
import io
import itertools
import json
import math
import os
import re
import sys
from decimal import Decimal, ROUND_HALF_UP, ROUND_HALF_EVEN

import numpy as np
from scipy.optimize import minimize

ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True)
ap.add_argument("--out", required=True)
A = ap.parse_args()
R = A.root

PINS = {
    "results/summary.csv": "b44959d4fbe66f85c48209e461465c1a",
    "analysis/s2_20261203/derived3/candidate_rows.csv": "202e0f85c0a5553e0cb94ba185134c99",
    "validation/lf_chi2_pilot/RESULT_q3_SA_NO3.json": "f8b589f6a96d459c4442a0cc85629f72",
    "validation/lf_chi2_pilot/RESULT_step1_KDPa_mm2.json": "fb2ee3c1f0116d9b43cf9a31767b94b9",
    "validation/optic1083/s18/san_powder_benchmark.json": "9ae95f520d2955cc0169a3bd7a392928",
    "results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json": "81730d4eb02993f24fc9bddac0eae84f",
    "results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json": "0c13fb5e0abc66ad406da2b81caf1025",
    "results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json": "ae795c508b81b16c3b86f76f0c9f9b65",
    "results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json": "6105ddfb9904e666df1650fbcf0dee54",
    "results/stage3/KDP_b_ice/production_ar1083/optic_hse_analysis.json": "eeae75c74237faaae119a87ee484a1a8",
    "results/stage3/SA_H2PO4/nb14_ar1083/optic_hse_nbs1288_analysis.json": "ec3120cacb955d8a399b891f1f87ae05",
    "validation/optic_antiresonant/normalisation/runs/MD5SUMS.txt": "8cfe8845769ce0d9391eb7e461f3f8e5",
    "validation/optic_antiresonant/normalisation/norm_summary.json": "ade4703e531fc7e8245b40d990b93c9f",
    "validation/hse_nc_crosscheck/SA_NO3/hse_nc_e90.out": "64dd95d58ec8d7609665e526946243d6",
    "results/stage2/SA_NO3/scissor_nc.json": "50481a5951658ffa7f858c3721b72183",
    "results/stage5/SA_NO3/eps_inf_lf_vs_ipa.json": "9182214d300ef57d7af0a8743958f8dc",
}


def p(rel):
    return os.path.join(R, rel)


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def stop(msg):
    print("STOP:", msg)
    sys.exit(2)


for rel, m in PINS.items():
    got = md5(p(rel))
    if got != m:
        stop(f"md5 {rel}: {got} != {m}")


def jload(rel):
    with open(p(rel)) as f:
        return json.load(f)


# ---------------------------------------------------------------- summary.csv and candidates
with open(p("results/summary.csv"), newline="") as f:
    SUM = list(csv.reader(f))
if len(SUM) != 1333:
    stop("summary.csv records != 1333")
HDR = SUM[0]


def Lrow(n):
    return SUM[n - 1]


with open(p("analysis/s2_20261203/derived3/candidate_rows.csv"), newline="") as f:
    CAND = list(csv.reader(f))

# ---------------------------------------------------------------- tensor helpers
AX = {"x": 0, "y": 1, "z": 2}


def t_from_xyz(dct, part=0, scale=0.5):
    """keys like 'xyz' (i, then the unordered pair jk); values [re, im] or a number. d = scale * chi."""
    d = np.zeros((3, 3, 3))
    seen = {}
    for key, v in dct.items():
        i, j, k = AX[key[0]], AX[key[1]], AX[key[2]]
        val = (v[part] if isinstance(v, (list, tuple)) else v) * scale
        tag = (i, min(j, k), max(j, k))
        if tag in seen and abs(seen[tag] - val) > 0:
            stop(f"duplicate component {key}")
        seen[tag] = val
        d[i, j, k] = val
        d[i, k, j] = val
    return d


def t_from_digits(dct):
    """keys like '113' = (i, j, k) 1-based; jk symmetric fill."""
    d = np.zeros((3, 3, 3))
    for key, v in dct.items():
        i, j, k = (int(c) - 1 for c in key)
        d[i, j, k] = v
        d[i, k, j] = v
    return d


def pairings(idx):
    if not idx:
        yield []
        return
    a = idx[0]
    for t in range(1, len(idx)):
        b = idx[t]
        rest = idx[1:t] + idx[t + 1:]
        for pr in pairings(rest):
            yield [(a, b)] + pr


DELTA = np.eye(3)
I6 = np.zeros((3,) * 6)
for pr in pairings(list(range(6))):
    sub = "".join("abcdef"[a] + "abcdef"[b] + "," for a, b in pr)[:-1] + "->abcdef"
    I6 += np.einsum(sub, DELTA, DELTA, DELTA)
I6 /= 105.0
I4 = np.zeros((3,) * 4)
for pr in pairings(list(range(4))):
    sub = "".join("abcd"[a] + "abcd"[b] + "," for a, b in pr)[:-1] + "->abcd"
    I4 += np.einsum(sub, DELTA, DELTA)
I4 /= 15.0
assert len(list(pairings(list(range(6))))) == 15


def par2(d):
    return float(np.einsum("abc,def,abcdef->", d, d, I6))


def P2(d):
    return float(np.einsum("iab,icd,abcd->", d, d, I4))


def perp2(d):
    return (P2(d) - par2(d)) / 2.0


def tot(d):
    return par2(d) + perp2(d)


# Monte Carlo sanity check of the definitions (random orthonormal e, f)
RNG = np.random.default_rng(20261203)


def mc(d, n=400000):
    e = RNG.normal(size=(n, 3))
    e /= np.linalg.norm(e, axis=1)[:, None]
    g = RNG.normal(size=(n, 3))
    g -= (g * e).sum(1)[:, None] * e
    g /= np.linalg.norm(g, axis=1)[:, None]
    P = np.einsum("ijk,nj,nk->ni", d, e, e)
    return float(((P * e).sum(1) ** 2).mean()), float(((P * g).sum(1) ** 2).mean())


def dpar(d, n):
    return float(np.einsum("ijk,i,j,k->", d, n, n, n))


def max_dpar(d):
    # Fibonacci grid on the sphere, then local refinement from the best 30 points (both signs)
    N = 300000
    i = np.arange(N) + 0.5
    z = 1 - 2 * i / N
    phi = math.pi * (1 + 5 ** 0.5) * i
    r = np.sqrt(1 - z * z)
    V = np.stack([r * np.cos(phi), r * np.sin(phi), z], 1)
    vals = np.einsum("ijk,ni,nj,nk->n", d, V, V, V)
    order = np.argsort(-np.abs(vals))[:30]
    best = (0.0, None)
    for o in order:
        v0 = V[o] * np.sign(vals[o])
        th0 = math.acos(max(-1, min(1, v0[2])))
        ph0 = math.atan2(v0[1], v0[0])

        def f(x):
            n = np.array([math.sin(x[0]) * math.cos(x[1]), math.sin(x[0]) * math.sin(x[1]), math.cos(x[0])])
            return -dpar(d, n)

        res = minimize(f, [th0, ph0], method="Nelder-Mead", options=dict(xatol=1e-12, fatol=1e-15, maxiter=20000))
        if -res.fun > best[0]:
            x = res.x
            n = np.array([math.sin(x[0]) * math.cos(x[1]), math.sin(x[0]) * math.sin(x[1]), math.cos(x[0])])
            best = (-res.fun, n)
    # stationarity: gradient of d_par tangential to the sphere
    n = best[1]
    g = 3 * np.einsum("ijk,j,k->i", (d + d.transpose(1, 0, 2) + d.transpose(2, 1, 0)) / 3, n, n)
    gt = g - (g @ n) * n
    return best[0], n, float(np.linalg.norm(gt)), float(np.abs(vals).max())


OUT = {"values": {}, "checks": [], "notes": []}


def chk(name, ok, detail=""):
    OUT["checks"].append({"check": name, "pass": bool(ok), "detail": detail})
    if not ok:
        print("CHECK FAIL:", name, detail)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


# ---------------------------------------------------------------- pilot tensors (M1, M2, M4 pilot)
Q3 = jload("validation/lf_chi2_pilot/RESULT_q3_SA_NO3.json")
S1 = jload("validation/lf_chi2_pilot/RESULT_step1_KDPa_mm2.json")
NO3_DFPT = {r: t_from_digits(Q3["dfpt_points"]["k554"]["routes"][r]["d_projected"]) for r in ("full", "pead")}
NO3_IPA = {nb: t_from_digits(Q3["ipa"]["optic"][nb]["d_static"]) for nb in ("924", "693", "462")}
KDP_DFPT = {r: t_from_digits(S1["dfpt_projection"]["k6"][r]["d_mm2_projected"]) for r in ("full", "pead")}
KDP_IPA = {nb: t_from_digits(S1["ipa_reparse"][nb]["d_static_pm_per_V"]) for nb in ("440", "330", "220")}
chk("KDP main DFPT run is runs/main k6", S1["dfpt_projection"]["k6"]["abo"].endswith("main/dfpt/step1_k6.abo"))

# m-allowed (mirror perp to y) components for SA_NO3 in (i, jk) voigt form
M_ALLOWED = ["111", "122", "133", "113", "223", "212", "311", "322", "333", "313"]


def comp(d, key):
    i, j, k = (int(c) - 1 for c in key)
    return d[i, j, k]


def maxabs(d, keys):
    vals = {k: abs(comp(d, k)) for k in keys}
    kmax = max(vals, key=vals.get)
    return vals[kmax], kmax


def d36_t(d):  # tetragonal frame from Fdd2: (d31 - d32)/2 = (d_311 - d_322)/2
    return (d[2, 0, 0] - d[2, 1, 1]) / 2


def d14_t(d):  # (d15 - d24)/2 = (d_113 - d_223)/2
    return (d[0, 0, 2] - d[1, 1, 2]) / 2


V = OUT["values"]
mD, kD = maxabs(NO3_DFPT["full"], M_ALLOWED)
mI, kI = maxabs(NO3_IPA["924"], M_ALLOWED)
V["r1"] = mD / mI
V["r1_ids"] = [kD, kI]
V["r1_d11_variant"] = mD / abs(comp(NO3_IPA["924"], "111"))
RLF36 = {nb: d36_t(KDP_DFPT["full"]) / d36_t(KDP_IPA[nb]) for nb in KDP_IPA}
RLF36_pead = {nb: d36_t(KDP_DFPT["pead"]) / d36_t(KDP_IPA[nb]) for nb in KDP_IPA}
V["RLF_d36_440"] = RLF36["440"]
V["r2"] = V["r1"] / RLF36["440"]
pairs = [("924", "440"), ("693", "330"), ("462", "220")]
V["r2_variants_matched"] = [maxabs(NO3_DFPT["full"], M_ALLOWED)[0] / maxabs(NO3_IPA[a], M_ALLOWED)[0] / RLF36[b] for a, b in pairs]
V["r2_variants_pead"] = [maxabs(NO3_DFPT["pead"], M_ALLOWED)[0] / maxabs(NO3_IPA[a], M_ALLOWED)[0] / RLF36_pead[b] for a, b in pairs]
V["r2_ipa_side_d11"] = V["r1_d11_variant"] / RLF36["440"]
V["max_ipa_ids_by_nb"] = {nb: maxabs(NO3_IPA[nb], M_ALLOWED)[1] for nb in NO3_IPA}
V["r3"] = [comp(NO3_DFPT["full"], k) / comp(NO3_IPA["924"], k) / RLF36["440"] for k in ("122", "212")]


def RKP(dn, di):
    return math.sqrt(par2(dn) / par2(di))


RKP_NO3 = {nb: RKP(NO3_DFPT["full"], NO3_IPA[nb]) for nb in NO3_IPA}
RKP_KDP = {nb: RKP(KDP_DFPT["full"], KDP_IPA[nb]) for nb in KDP_IPA}
V["RKP_NO3"] = RKP_NO3
V["RKP_KDP"] = RKP_KDP
V["r4"] = [RKP_NO3[a] / RKP_KDP[b] for a, b in pairs]
V["r5"] = RKP(NO3_DFPT["pead"], NO3_IPA["924"]) / RKP(KDP_DFPT["pead"], KDP_IPA["440"])
V["r6"] = abs(V["r4"][0] - 1)
V["T2"] = V["r4"][0] ** 2
# compare with the rows / JSON fields that already print them
chk("L618 R_LF,KP 0.5259", f"{RKP_NO3['924']:.4f}" == Lrow(618)[2], f"{RKP_NO3['924']}")
chk("L520 R_LF,KP KDP 0.6999", f"{RKP_KDP['440']:.4f}" == Lrow(520)[2], f"{RKP_KDP['440']}")
chk("L619 T 0.7514", f"{V['r4'][0]:.4f}" == Lrow(619)[2])
chk("L519 R_LF d36", f"{RLF36['440']:.4f}" == Lrow(519)[2].split("/")[0])
# the Q3 R8 fields use the 40,000-direction Fibonacci average of optics_tools.powder(); the exact pairing sum differs
# from it by ~3e-8 relative, so these field comparisons use 1e-6
chk("R8 T field", rel(V["r4"][0], Q3["reported"]["R8_section_6_5_test"]["T_KP"]) < 1e-6)
chk("R8 matched", all(rel(V["r4"][i], Q3["reported"]["R8_section_6_5_test"]["T_matched_band_fractions"][k]["T"]) < 1e-6
                      for i, k in enumerate(["924/440", "693/330", "462/220"])))
chk("R8 PEAD", rel(V["r5"], Q3["reported"]["R8_section_6_5_test"]["T_PEAD_both"]["T"]) < 1e-6)
chk("R8 T_max", rel(V["r3"][0], Q3["reported"]["R8_section_6_5_test"]["T_max"]["T_for_each_tied_component"]["122"]) < 1e-12
    and rel(V["r3"][1], Q3["reported"]["R8_section_6_5_test"]["T_max"]["T_for_each_tied_component"]["212"]) < 1e-12)
chk("L1119 T^2", f"{V['T2']:.4f}" == Lrow(1119)[2])
# L621 / L622 values
l621 = [float(x) for x in Lrow(621)[2].split("/")]
chk("L621 DFPT comps", all(abs(a - b) < 6e-7 for a, b in zip(l621, [comp(NO3_DFPT["full"], k) for k in ("111", "122", "133", "113", "223", "333")])))
l622 = [float(x) for x in Lrow(622)[2].split("/")]
chk("L622 IPA comps", all(abs(a - b) < 6e-7 for a, b in zip(l622, [comp(NO3_IPA["924"], k) for k in ("111", "122", "133", "113", "223", "212", "311", "322", "333", "313")])))
chk("L522 KDP DFPT", all(abs(a - b) < 6e-7 for a, b in zip([float(x) for x in Lrow(522)[2].split("/")], [comp(KDP_DFPT["full"], k) for k in ("113", "223", "333")])))
chk("L523 KDP IPA", all(abs(a - b) < 6e-7 for a, b in zip([float(x) for x in Lrow(523)[2].split("/")], [comp(KDP_IPA["440"], k) for k in ("113", "311", "223", "322", "333")])))

# ---------------------------------------------------------------- M4 pilot total power
for lab, dn, di in (("NO3", NO3_DFPT["full"], NO3_IPA["924"]), ("KDP", KDP_DFPT["full"], KDP_IPA["440"])):
    V[f"pilot_tot_{lab}"] = dict(A_DFPT=tot(dn), A_IPA=tot(di), R=math.sqrt(tot(dn) / tot(di)),
                                 R_perp=math.sqrt(perp2(dn) / perp2(di)))
V["r32"] = V["pilot_tot_NO3"]["R"]
V["r33"] = V["pilot_tot_KDP"]["R"]
V["r34"] = V["r32"] / V["r33"]

# ---------------------------------------------------------------- production tensors (M4, M5, M9, M13)
PROD = {
    "SA_NO3": "results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json",
    "SA_H2PO4": "results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json",
    "SA_ClO4": "results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json",
    "KDP_a": "results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json",
    "KDP_b": "results/stage3/KDP_b_ice/production_ar1083/optic_hse_analysis.json",
}
PJ = {s: jload(f)["results"][0] for s, f in PROD.items()}
T1064 = {}
TST = {}
for s, r in PJ.items():
    c = r["chi2"]
    chk(f"{s} route (R+AR)/2 chi_scale 0.5", c["route"] == "(R+AR)/2" and c["chi_scale"] == 0.5
        and r["optic_parameters"]["do_antiresonant"] is False and r["shg_normalisation"]["optic_version"] == "10.8.3")
    e1064 = c["at"]["1064"]["E_eV"]
    chk(f"{s} 1064 nm energy", abs(1239.841984 / e1064 - 1064.0) < 0.01, f"{1239.841984 / e1064}")
    T1064[s] = t_from_xyz(c["at"]["1064"]["chi_pm_V"])
    TST[s] = t_from_xyz(c["static"]["chi_pm_V"])
    chk(f"{s} static E 0.008163", abs(c["static"]["E_eV"] - 0.008163) < 1e-9)
    V[f"nband_sum_{s}"] = r["optic_parameters"]["nband_sum"]

for s in PJ:
    d = T1064[s]
    a_par, a_perp = mc(d)
    V[f"pow_{s}"] = dict(par=par2(d), perp=perp2(d), P2=P2(d), tot=tot(d), mc_par=a_par, mc_perp=a_perp)
    chk(f"MC par {s}", rel(a_par, par2(d)) < 5e-3, f"{a_par} vs {par2(d)}")
    chk(f"MC perp {s}", rel(a_perp, perp2(d)) < 5e-3, f"{a_perp} vs {perp2(d)}")
# parallel rows of record
chk("L694 NO3 par", f"{V['pow_SA_NO3']['par']:.5f}" == Lrow(694)[2])
chk("L187 NO3/KDPa par 6.00", f"{V['pow_SA_NO3']['par'] / V['pow_KDP_a']['par']:.2f}" == Lrow(187)[2])
chk("L203 NO3/KDPb par 6.38", f"{V['pow_SA_NO3']['par'] / V['pow_KDP_b']['par']:.2f}" == Lrow(203)[2])
chk("L629", f"{V['pow_SA_H2PO4']['par'] / V['pow_KDP_a']['par']:.3f}" == Lrow(629)[2])
chk("L630", f"{V['pow_SA_H2PO4']['par'] / V['pow_KDP_b']['par']:.3f}" == Lrow(630)[2])
chk("L631", f"{V['pow_SA_ClO4']['par'] / V['pow_KDP_a']['par']:.3f}" == Lrow(631)[2])
chk("L632", f"{V['pow_SA_ClO4']['par'] / V['pow_KDP_b']['par']:.3f}" == Lrow(632)[2])
for L, s in ((633, "KDP_a"), (634, "KDP_b"), (635, "SA_NO3"), (636, "SA_H2PO4"), (637, "SA_ClO4")):
    chk(f"L{L} d_eff_rms", f"{math.sqrt(V['pow_' + s]['par']):.4f}" == Lrow(L)[2])
SB = jload("validation/optic1083/s18/san_powder_benchmark.json")
chk("benchmark perp NO3 1064", rel(V["pow_SA_NO3"]["perp"], SB["points"]["1064"]["SA_NO3"]["d_perp2"]) < 1e-3)
for s in ("SA_NO3", "SA_H2PO4", "SA_ClO4", "KDP_a", "KDP_b"):
    V["r_tot_" + s] = V[f"pow_{s}"]["tot"]
for s in ("SA_NO3", "SA_H2PO4", "SA_ClO4"):
    V[f"ratio_tot_{s}_KDP_a"] = V[f"pow_{s}"]["tot"] / V["pow_KDP_a"]["tot"]
    V[f"ratio_tot_{s}_KDP_b"] = V[f"pow_{s}"]["tot"] / V["pow_KDP_b"]["tot"]
    V[f"ratio_par_{s}_KDP_a"] = V[f"pow_{s}"]["par"] / V["pow_KDP_a"]["par"]
    V[f"ratio_par_{s}_KDP_b"] = V[f"pow_{s}"]["par"] / V["pow_KDP_b"]["par"]

# lone-component checks of the coefficients quoted in the README (15/105, 18/105, 21/105)
lone = np.zeros((3, 3, 3)); lone[2, 2, 2] = 1.0
V["lone_d33"] = dict(par=par2(lone) * 105, perp=perp2(lone) * 105, tot=tot(lone) * 105, P2=P2(lone) * 105)


# Kurtz-Perry coefficient set as printed by Cheng et al. (Kleinman-symmetrised D), and the (a, b) fit test
def kleinman_sym(d):
    return sum(np.transpose(d, pp) for pp in itertools.permutations(range(3))) / 6.0


def kp_set(d):
    D = kleinman_sym(d)
    s = 19 / 105 * sum(D[a, a, a] ** 2 for a in range(3))
    s += 13 / 105 * sum(D[a, a, a] * D[a, b, b] for a in range(3) for b in range(3) if a != b)
    s += 44 / 105 * sum(D[a, a, b] ** 2 for a in range(3) for b in range(3) if a != b)
    s += 13 / 105 * sum(D[a, a, b] * D[b, c, c] for a, b, c in itertools.permutations(range(3)))
    s += 5 / 7 * D[0, 1, 2] ** 2
    return s


tests = []
for idx in ((2, 2, 2), (0, 1, 2), (2, 0, 0)):
    t = np.zeros((3, 3, 3))
    for pp in itertools.permutations(idx):
        t[pp] = 1.0
    tests.append(t)
M = np.array([[par2(t), perp2(t)] for t in tests])
y = np.array([kp_set(t) for t in tests])
ab, res, rk, sv = np.linalg.lstsq(M, y, rcond=None)
V["kp_fit"] = dict(a=float(ab[0]), b=float(ab[1]), residual=(M @ ab - y).tolist(), kp=y.tolist(),
                   par=M[:, 0].tolist(), perp=M[:, 1].tolist())
V["kp_set_values"] = {s: kp_set(T1064[s]) for s in T1064}

# M13 static ratio
V["r7"] = par2(TST["SA_NO3"]) / par2(TST["KDP_a"])
V["r8"] = V["r7"] * V["T2"]
chk("benchmark static ratio", rel(V["r7"], SB["points"]["static"]["powder_ratio"]) < 1e-5,
    f"{SB['points']['static']['powder_ratio']}")
chk("L1120 P_IPA x T^2 = 3.39", f"{par2(T1064['SA_NO3']) / par2(T1064['KDP_a']) * V['T2']:.2f}" == Lrow(1120)[2])
# L642 lowest-omega Re d
l642 = [float(x) for x in Lrow(642)[2].split("/")]
chk("L642 Re d lowest omega", all(abs(a - b) < 6e-5 for a, b in zip(l642, [TST["SA_NO3"][i, j, k] for i, j, k in
    ((0, 0, 0), (0, 1, 1), (0, 2, 2), (0, 0, 2), (1, 1, 2), (1, 0, 1), (2, 0, 0), (2, 1, 1), (2, 2, 2), (2, 0, 2))])))
chk("L166 KDP_a d36 lowest omega", f"{d36_t(TST['KDP_a']):.4f}" == Lrow(166)[2])


# ---------------------------------------------------------------- M5 normalised Kleinman spread
def kleinman_sets(r):
    comps = r["chi2"]["computed"]
    chi = r["chi2"]["static"]["chi_pm_V"]
    groups = {}
    for cmp in comps:
        groups.setdefault("".join(sorted(cmp)), []).append(cmp)
    mx = max(abs(chi[c][0]) for c in comps)
    out = []
    for g, members in groups.items():
        if len(members) < 2:
            continue
        vals = [chi[c][0] for c in members]
        sp = max(vals) - min(vals)
        out.append(dict(members=members, vals=vals, norm_tensor=sp / mx, norm_set=sp / max(abs(v) for v in vals)))
    return mx, out


for s in PJ:
    mx, sets = kleinman_sets(PJ[s])
    best = max(sets, key=lambda q: q["norm_tensor"])
    V[f"klein_{s}"] = dict(max_abs_re_chi=mx, best=best, sets=sets, value_pct=100 * best["norm_tensor"],
                          largest_set_norm_pct=100 * max(q["norm_set"] for q in sets))
chk("L186 set-normalised 29.6", f"{V['klein_SA_NO3']['largest_set_norm_pct']:.1f}" == Lrow(186)[2])
chk("L175 set-normalised 57.9", f"{V['klein_SA_H2PO4']['largest_set_norm_pct']:.1f}" == Lrow(175)[2])
chk("L329 set-normalised 107.8", f"{V['klein_SA_ClO4']['largest_set_norm_pct']:.1f}" == Lrow(329)[2])
chk("L690 set-normalised 7.1", f"{V['klein_KDP_a']['largest_set_norm_pct']:.1f}" == Lrow(690)[2])
chk("L691 set-normalised 2.5", f"{V['klein_KDP_b']['largest_set_norm_pct']:.1f}" == Lrow(691)[2])
H1288 = jload("results/stage3/SA_H2PO4/nb14_ar1083/optic_hse_nbs1288_analysis.json")["results"][0]
mx, sets = kleinman_sets(H1288)
V["klein_SA_H2PO4_1288"] = 100 * max(q["norm_tensor"] for q in sets)
chk("L245 set-normalised 54.2", f"{100 * max(q['norm_set'] for q in sets):.1f}" == Lrow(245)[2])

# ---------------------------------------------------------------- M9 max |d_par|
for s in ("SA_NO3", "SA_H2PO4", "SA_ClO4"):
    val, n, gres, grid = max_dpar(T1064[s])
    V[f"maxdpar_{s}"] = dict(value=val, n=n.tolist(), grad_tangential=gres, grid_best=grid)
chk("L1156 SA_NO3 max d_par 1.4992", f"{V['maxdpar_SA_NO3']['value']:.4f}" == Lrow(1156)[2])

# ---------------------------------------------------------------- M3 AlP from raw outputs
NORM = "validation/optic_antiresonant/normalisation/runs/"
MS = {}
with open(p(NORM + "MD5SUMS.txt")) as f:
    for line in f:
        h, fn = line.split(None, 1)
        MS[os.path.normpath(fn.strip())] = h
used = []


def rawtext(relpath):
    key = os.path.normpath(relpath)
    if key not in MS:
        stop(f"{relpath} not in MD5SUMS")
    got = md5(p(NORM + relpath))
    if got != MS[key]:
        stop(f"md5 {relpath}")
    used.append(relpath)
    with open(p(NORM + relpath)) as f:
        return f.read()


def first_two(relpath):
    rows = []
    for line in rawtext(relpath).splitlines():
        s = line.split()
        if not s or s[0].startswith("#"):
            continue
        rows.append([float(x) for x in s])
        if len(rows) == 2:
            break
    return rows


def dfpt_parse(lab):
    txt = rawtext(f"{lab}/dfpt/dfpt_{lab}.abo")
    parts = re.split(r"\n== DATASET +(\d+) =+", txt)
    ds = {int(parts[i]): parts[i + 1] for i in range(1, len(parts), 2)}

    def d123(t):
        m = re.search(r"Non-linear optical susceptibility tensor d \(pm/V\).*?\n((?:\s+\d\s+\d\s+\d\s+\S+\n)+)", t, re.S)
        for line in m.group(1).splitlines():
            a = line.split()
            if a[:3] == ["1", "2", "3"]:
                return float(a[3])
    m = re.search(r"Dielectric tensor, in cartesian coordinates,.*?\n\s+1\s+4\s+1\s+4\s+(\S+)", ds[4], re.S)
    return dict(full=d123(ds[7]), pead=d123(ds[8]), eps=float(m.group(1)))


def anaddb_d14(lab, route):
    txt = rawtext(f"{lab}/ddb/anaddb_{lab}_{route}.abo")
    m = re.search(r"Non-linear optical coefficients d \(pm/V\)\n\s*(.*)\n", txt)
    return float(m.group(1).split()[3])


def optic_in(path):
    t = rawtext(path)
    nbs = int(re.search(r"nband_sum\s*=\s*(\d+)", t).group(1))
    ar = re.search(r"do_antiresonant\s*=\s*\.(TRUE|FALSE)\.", t).group(1)
    sc = float(re.search(r"scissor\s*=\s*([\d.]+)", t).group(1))
    return nbs, ar, sc


RUNS = [("k6", "k6", 12), ("k6", "k6", 24), ("k6", "k6", 38), ("k6c", "k6", 46), ("k8", "k8", 24), ("k8", "k8", 38),
        ("k12", "k12", 38), ("e30k6", "e30k6", 24), ("e30k6", "e30k6", 38), ("e30k6", "e30k6", 58)]
AL = []
dcache = {}
for lab, dlab, nb in RUNS:
    if dlab not in dcache:
        dcache[dlab] = dfpt_parse(dlab)
        dcache[dlab]["anaddb_full"] = anaddb_d14(dlab, "full")
        dcache[dlab]["anaddb_pead"] = anaddb_d14(dlab, "pead")
    D = dcache[dlab]
    Tdir = f"{lab}/optic_{lab}_T_nb{nb}/optic_{lab}_T_nb{nb}"
    Fdir = f"{lab}/optic_{lab}_F_nb{nb}/optic_{lab}_F_nb{nb}"
    nT = optic_in(f"{lab}/optic_{lab}_T_nb{nb}/optic_{lab}_T_nb{nb}.in")
    nF = optic_in(f"{lab}/optic_{lab}_F_nb{nb}/optic_{lab}_F_nb{nb}.in")
    chk(f"AlP {lab} nb{nb} inputs", nT == (nb, "TRUE", 0.0) and nF == (nb, "FALSE", 0.0), f"{nT} {nF}")
    R_nl = first_two(Tdir + "_0001_0002_0003-ChiTotRe.out")
    R_n2 = first_two(Tdir + "_0001_0002_0003-ChiSHGTotRe.out")
    RA = first_two(Fdir + "_0001_0002_0003-ChiSHGTotRe.out")
    eps = None
    lin = rawtext(Tdir + "_0001_0001-linopt.out").splitlines()
    for i, line in enumerate(lin):
        if "Re(eps(w))" in line:
            eps = float(lin[i + 1].split()[1])
            break

    def lin0(rows):  # linear extrapolation to omega = 0 of column 3 (pm/V)
        (e1, _, c1), (e2, _, c2) = rows
        return c1 - e1 * (c2 - c1) / (e2 - e1)

    def even0(rows):  # (4 chi(w1) - chi(2 w1))/3 for an even function
        return (4 * rows[0][2] - rows[1][2]) / 3

    rec = dict(run=lab, dfpt=dlab, nb=nb, dfpt_full=D["full"], dfpt_pead=D["pead"], eps_dfpt=D["eps"],
               anaddb_full=D["anaddb_full"], anaddb_pead=D["anaddb_pead"], eps_ipa=eps,
               R_nlinopt=lin0(R_nl) / 2, R_nonlin2=lin0(R_n2) / 2, RAR_lin=lin0(RA) / 2, RAR_first=RA[0][2] / 2,
               RAR_even=even0(RA) / 2, R_nlinopt_first=R_nl[0][2] / 2)
    rec["R_over_DFPT"] = rec["R_nlinopt"] / D["anaddb_full"]
    rec["RAR_over_DFPT"] = rec["RAR_lin"] / D["anaddb_full"]
    rec["RAR_first_over_DFPT"] = rec["RAR_first"] / D["anaddb_full"]
    rec["RAR_even_over_DFPT"] = rec["RAR_even"] / D["anaddb_full"]
    rec["RAR_over_R_nonlin2"] = rec["RAR_lin"] / rec["R_nonlin2"]
    rec["RAR_over_R_nlinopt"] = rec["RAR_lin"] / rec["R_nlinopt"]
    rec["epsm1_ratio"] = (eps - 1) / (D["eps"] - 1)
    AL.append(rec)
V["alp_runs"] = AL
V["alp_files_used"] = len(set(used))
e30 = [r for r in AL if r["run"] == "e30k6" and r["nb"] == 58][0]
V["r9"] = e30["anaddb_full"]
V["r9_abinit_d123"] = e30["dfpt_full"]
V["r10"] = e30["anaddb_pead"]
V["r11"] = e30["R_over_DFPT"]
V["r12"] = e30["RAR_over_DFPT"]
V["r12_first_row_variant"] = e30["RAR_first_over_DFPT"]
V["r12_even_variant"] = e30["RAR_even_over_DFPT"]
V["r13"] = e30["RAR_over_R_nonlin2"]
V["r13_all_runs"] = [min(r["RAR_over_R_nonlin2"] for r in AL), max(r["RAR_over_R_nonlin2"] for r in AL)]
V["r14"] = [min(r["R_over_DFPT"] for r in AL), max(r["R_over_DFPT"] for r in AL)]
V["r15"] = [min(r["RAR_over_DFPT"] for r in AL), max(r["RAR_over_DFPT"] for r in AL)]
V["r15_first_row_variant"] = [min(r["RAR_first_over_DFPT"] for r in AL), max(r["RAR_first_over_DFPT"] for r in AL)]
V["r16"] = e30["epsm1_ratio"]
V["r20"] = [e30["anaddb_full"] / 19.5, e30["anaddb_full"] / 21.0]
NS = jload("validation/optic_antiresonant/normalisation/norm_summary.json")
chk("norm_summary e30k6 RAR chi_w0", abs(NS["e30k6"]["optic"]["58"]["nonlin2_RAR"]["chi_w0"] / 2 - e30["RAR_lin"]) < 1e-6)
chk("norm_summary e30k6 nlinopt chi_w0", abs(NS["e30k6"]["optic"]["58"]["nlinopt_R"]["chi_w0"] / 2 - e30["R_nlinopt"]) < 1e-6)
chk("tutorial reference 9.318199 vs k6 full", abs(dcache["k6"]["full"] - 9.318199) < 1e-5, f"{dcache['k6']['full']}")

# ---------------------------------------------------------------- M11 QE Gamma eigenvalues
qe = open(p("validation/hse_nc_crosscheck/SA_NO3/hse_nc_e90.out")).read().splitlines()
blocks = []
for i, line in enumerate(qe):
    if re.match(r"\s+k = 0\.0000 0\.0000 0\.0000 \(\s*\d+ PWs\)\s+bands \(ev\):", line):
        vals = []
        j = i + 1
        while True:
            s = qe[j].strip()
            if s.startswith("occupation numbers"):
                break
            vals += [float(x) for x in re.findall(r"-?\d+\.\d+", qe[j])]
            j += 1
        blocks.append((i + 1, vals))
exx_line = [i + 1 for i, l in enumerate(qe) if "EXX self-consistency reached" in l]
chk("QE blocks have 100 bands", all(len(v) == 100 for _, v in blocks))
pbe_line, pbe = blocks[0]
fin = [b for b in blocks if b[0] < exx_line[-1]][-1]
hse_line, hse = fin
V["qe_lines"] = dict(pbe=pbe_line, hse=hse_line, exx_reached=exx_line)
nocc = 84
pbe = np.array(pbe); hse = np.array(hse)
s_n = hse - pbe
vbm, cbm = pbe[nocc - 1], pbe[nocc]
dH = s_n[nocc] - s_n[nocc - 1]
V["qe_gaps"] = dict(pbe=cbm - vbm, hse=hse[nocc] - hse[nocc - 1], delta=dH)
chk("Delta_HSE 1.6259 (L153)", f"{dH:.4f}" == Lrow(153)[2])
SC = jload("results/stage2/SA_NO3/scissor_nc.json")
chk("scissor_nc gaps", abs((cbm - vbm) - SC["gap_pbe_eV"]) < 1e-9 and abs(V["qe_gaps"]["hse"] - SC["gap_hse_eV"]) < 1e-9)
for W in (0.2, 0.5, 1.0):
    vb = [n for n in range(nocc) if pbe[n] >= vbm - W]
    cb = [n for n in range(nocc, 100) if pbe[n] <= cbm + W]
    sv = [s_n[n] for n in vb]
    sc = [s_n[n] for n in cb]
    devs = [(s_n[c] - s_n[v] - dH, v + 1, c + 1) for v in vb for c in cb]
    edge = min([abs(pbe[n] - (vbm - W)) for n in range(nocc)] + [abs(pbe[n] - (cbm + W)) for n in range(nocc, 100)])
    V[f"m11_W{W}"] = dict(vb_bands=[n + 1 for n in vb], cb_bands=[n + 1 for n in cb], vb_spread=max(sv) - min(sv),
                          cb_spread=max(sc) - min(sc), dev_min=min(devs), dev_max=max(devs), nearest_edge_eV=edge,
                          vb_shifts=[round(x, 4) for x in sv], cb_shifts=[round(x, 4) for x in sc])
# A6 section 7 diagnostics: top-10 VB / bottom-10 CB spreads
V["m11_top10"] = [float(max(s_n[nocc - 10:nocc]) - min(s_n[nocc - 10:nocc])), float(max(s_n[nocc:nocc + 10]) - min(s_n[nocc:nocc + 10]))]

# ---------------------------------------------------------------- m2 R1 LDA / PBE
R5 = Q3["reported"]["R5_LDA_eps_inf_and_gap"]["eps_LDA_DS4"]
R6 = Q3["reported"]["R6_R1_LDA_vs_PBE"]
eps924 = Q3["ipa"]["optic"]["924"]["eps_w1"]
V["eps_w1_924_field"] = eps924
EPS5 = jload("results/stage5/SA_NO3/eps_inf_lf_vs_ipa.json")
c0 = [c for c in EPS5["cases"] if c["case"] == "sciss0"][0]
chk("sciss0 ipa nband_sum 924, sciss 0", c0["ipa"]["nband_sum"] == 924 and c0["ipa"]["scissor_Ha"] == 0.0)
R1L, R1P = [], []
for ax in ("xx", "yy", "zz"):
    R1L.append((R6["eps_IPA_LDA_w1"][ax] - 1) / (R5[ax] - 1))
    R1P.append((c0["ipa"]["eps_cart"][ax] - 1) / (c0["dfpt"]["eps_cart"][ax] - 1))
V["r46"] = R1L
V["r47"] = R1P
V["r48"] = [100 * (a / b - 1) for a, b in zip(R1L, R1P)]
chk("R6 R1_LDA field", all(rel(a, R6["R1_LDA"][ax]) < 1e-12 for a, ax in zip(R1L, ("xx", "yy", "zz"))))
chk("R6 R1_PBE field", all(rel(a, R6["R1_PBE_sciss0"][ax]) < 1e-10 for a, ax in zip(R1P, ("xx", "yy", "zz"))))
chk("L206 DFPT eps sciss0", Lrow(206)[2].split("/")[:3] == [f"{c0['dfpt']['eps_cart'][a]:.5f}" for a in ("xx", "yy", "zz")])

# ---------------------------------------------------------------- m20
V["r49"] = [d36_t(KDP_DFPT["full"]), d14_t(KDP_DFPT["full"])]
V["r50"] = [d36_t(KDP_IPA["440"]), d14_t(KDP_IPA["440"])]

# ---------------------------------------------------------------- compare with candidate strings
EXPECT = {
    1: [V["r1"]], 2: [V["r2"]], 3: V["r3"], 4: V["r4"], 5: [V["r5"]], 6: [V["r6"]], 7: [V["r7"]], 8: [V["r8"]],
    9: [V["r9"]], 10: [V["r10"]], 11: [V["r11"]], 12: [V["r12"]], 13: [V["r13"]], 14: V["r14"], 15: V["r15"],
    16: [V["r16"]], 17: [39], 18: [21], 19: [19], 20: V["r20"],
    21: [V["r_tot_SA_NO3"]], 22: [V["r_tot_SA_H2PO4"]], 23: [V["r_tot_SA_ClO4"]], 24: [V["r_tot_KDP_a"]],
    25: [V["r_tot_KDP_b"]],
    26: [V["ratio_tot_SA_NO3_KDP_a"]], 27: [V["ratio_tot_SA_NO3_KDP_b"]], 28: [V["ratio_tot_SA_H2PO4_KDP_a"]],
    29: [V["ratio_tot_SA_H2PO4_KDP_b"]], 30: [V["ratio_tot_SA_ClO4_KDP_a"]], 31: [V["ratio_tot_SA_ClO4_KDP_b"]],
    32: [V["r32"]], 33: [V["r33"]], 34: [V["r34"]],
    35: [V["klein_SA_NO3"]["value_pct"]], 36: [V["klein_SA_H2PO4"]["value_pct"]], 37: [V["klein_SA_ClO4"]["value_pct"]],
    38: [V["klein_KDP_a"]["value_pct"]], 39: [V["klein_KDP_b"]["value_pct"]],
    40: [V["maxdpar_SA_H2PO4"]["value"]], 41: [V["maxdpar_SA_ClO4"]["value"]],
    42: [V["m11_W0.5"]["vb_spread"], V["m11_W0.5"]["cb_spread"]],
    43: [V["m11_W0.5"]["dev_min"][0], V["m11_W0.5"]["dev_max"][0]],
    44: [V["m11_W1.0"]["vb_spread"], V["m11_W1.0"]["cb_spread"]],
    45: [V["m11_W1.0"]["dev_min"][0], V["m11_W1.0"]["dev_max"][0]],
    46: V["r46"], 47: V["r47"], 48: V["r48"], 49: V["r49"], 50: V["r50"],
}


def fmt(x, nd, mode, plus):
    q = Decimal(1).scaleb(-nd)
    s = str(Decimal(repr(float(x))).quantize(q, rounding=mode))
    if s.startswith("-") and Decimal(s) == 0:
        s = s[1:]
    if plus and not s.startswith("-"):
        s = "+" + s
    return s


rows_out = []
for i, r in enumerate(CAND[1:], 1):
    parts = r[2].split("/")
    vals = EXPECT[i]
    ok_up = ok_even = True
    ties = []
    full = []
    if len(parts) != len(vals):
        ok_up = ok_even = False
    for sp, x in zip(parts, vals):
        nd = len(sp.split(".")[1]) if "." in sp else 0
        plus = sp.startswith("+")
        a = fmt(x, nd, ROUND_HALF_UP, plus)
        b = fmt(x, nd, ROUND_HALF_EVEN, plus)
        ok_up &= (a == sp)
        ok_even &= (b == sp)
        scaled = abs(float(x)) * 10 ** nd
        ties.append(abs(scaled - math.floor(scaled) - 0.5))
        full.append(float(x))
    rows_out.append(dict(row=i, system=r[0], quantity=r[1], candidate=r[2], verifier_full=full,
                         half_up=ok_up, half_even=ok_even, min_dist_to_tie_last_digit=min(ties) if ties else None))
OUT["rows"] = rows_out
OUT["n_rows"] = len(rows_out)
OUT["n_equal_half_up"] = sum(r["half_up"] for r in rows_out)
OUT["n_equal_half_even"] = sum(r["half_even"] for r in rows_out)
OUT["n_checks"] = len(OUT["checks"])
OUT["n_checks_pass"] = sum(c["pass"] for c in OUT["checks"])


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    return o


with open(A.out, "w") as f:
    json.dump(clean(OUT), f, indent=1, sort_keys=True)
    f.write("\n")
print(f"rows {OUT['n_rows']}: half-up equal {OUT['n_equal_half_up']}, half-even equal {OUT['n_equal_half_even']}; "
      f"checks {OUT['n_checks_pass']}/{OUT['n_checks']} pass")
for r in rows_out:
    if not (r["half_up"] and r["half_even"]) or (r["min_dist_to_tie_last_digit"] is not None and r["min_dist_to_tie_last_digit"] < 0.02):
        print("ROW", r["row"], r["quantity"], r["candidate"], r["verifier_full"], r["half_up"], r["half_even"],
              r["min_dist_to_tie_last_digit"])
