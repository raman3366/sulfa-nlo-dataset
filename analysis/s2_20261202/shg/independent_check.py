#!/usr/bin/env python3
"""independent_check.py -- second code path for the S2 'shg' track (stdlib only: no numpy, no optics_tools).

It recomputes the numbers of shg_values.json from the raw optic analysis JSONs by other formulas and compares:
  (1) with shg_values.json (compute_shg.py, numpy / optics_tools path);
  (2) with the earlier derived files that hold the same quantities (kdpb_benchmarks.json, san_powder_benchmark.json,
      powder_steps_462_693_924.json, scan_SA_NO3_optb88_462_693_924_steps.json, san_powder_benchmark_O1.json,
      powder_kdpb.json);
  (3) with the values printed in reports/gonogo/GONOGO_TABLE.md, in the notes of the summary.csv rows the new rows
      replace, and in the S2 inventory A2 (JSON-only values): equal at the printed number of decimals = PASS; anything
      else is reported as a difference beyond rounding.

Independent formulas used here:
  - powder <d_par^2> = (2 |D|^2 + 3 |t|^2) / 35 (exact pairing sum of <n_i n_j n_k n_l n_m n_n> over the sphere),
    D_ijk = (d_i,jk + d_j,ki + d_k,ij) / 3 from the Voigt components (d_i,jk = d_i(Voigt jk)), t_i = sum_j D_ijj; the
    compute path uses optics_tools.powder() on 40,000 Fibonacci directions, so the two agree to the quadrature error
    (checked: relative difference < 1e-4, and every ratio equal at its row precision);
  - KDP_a tetragonal frame: d36_t = (d31 - d32)/2, d14_t = d25_t = (d15 - d24)/2, d31_t = d32_t = (d31 + d32)/2,
    d15_t = d24_t = (d15 + d24)/2, d33_t = d33 (structures/ordered/README.md, for R of kdp_models.json);
  - vector / septor norms from the explicit point-group-m expressions (see make_rows.py notes).

Usage (piserver): python3 -I independent_check.py --root MIRROR --values shg_values.json --out independent_check.json
"""
import argparse
import csv
import hashlib
import io
import json
import math
import os
import re
import sys

ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True)
ap.add_argument("--values", required=True)
ap.add_argument("--out", required=True)
A = ap.parse_args()

CHECKS = []


def md5(path):
    with open(path, "rb") as fh:
        return hashlib.md5(fh.read()).hexdigest()


def J(rel):
    with open(os.path.join(A.root, rel)) as fh:
        return json.load(fh)


def add(name, new, ref, kind, tol=None, nd=None, where=""):
    """kind 'close': |new - ref| <= tol (absolute); 'printed': round(new, nd) == float(ref) (ref is the printed string)"""
    if kind == "close":
        ok = abs(new - ref) <= tol
        CHECKS.append(dict(name=name, new=new, ref=ref, kind=kind, tol=tol, status="PASS" if ok else "FAIL", where=where))
    else:
        ok = f"{new:.{nd}f}" == f"{float(ref):.{nd}f}" or (f"{new:.{nd}f}" == "-0." + "0" * nd and float(ref) == 0)
        CHECKS.append(dict(name=name, new=new, new_rounded=f"{new:.{nd}f}", printed=ref, kind=kind, decimals=nd,
                           status="PASS" if ok else "DIFFERS", where=where))


V = json.load(open(A.values))
for k, v in V["inputs"].items():
    got = md5(os.path.join(A.root, v["path"]))
    add(f"md5 {v['path']}", 0.0 if got == v["md5"] else 1.0, 0.0, "close", tol=0.0)
SRC = {k: J(v["path"])["results"][0] for k, v in V["inputs"].items()
       if v["path"].startswith("results/stage3/")}
PTS = ["1064", "1550", "static"]
VO = {1: (0, 0), 2: (1, 1), 3: (2, 2), 4: (1, 2), 5: (0, 2), 6: (0, 1)}


def blk(r, pt):
    return r["chi2"]["static"] if pt == "static" else r["chi2"]["at"][pt]


def voigt_of(j, k):
    for l, (a, b) in VO.items():
        if (a, b) == (j, k) or (b, a) == (j, k):
            return l


def dget(dv, i, j, k, part=0):
    return dv[f"d{i + 1}{voigt_of(j, k)}"][part]


def sym_D(dv, part=0):
    """D_ijk = (d_i,jk + d_j,ki + d_k,ij)/3 as nested lists (d symmetric in its last two indices)"""
    return [[[(dget(dv, i, j, k, part) + dget(dv, j, k, i, part) + dget(dv, k, i, j, part)) / 3.0 for k in range(3)]
             for j in range(3)] for i in range(3)]


def norm2(D):
    return sum(D[i][j][k] ** 2 for i in range(3) for j in range(3) for k in range(3))


def trace_vec(D):
    return [sum(D[i][j][j] for j in range(3)) for i in range(3)]


def powder_exact(dv, part=0):
    D = sym_D(dv, part)
    t = trace_vec(D)
    return (2 * norm2(D) + 3 * sum(x * x for x in t)) / 35.0


def maxabs(dv):
    m = {c: math.hypot(v[0], v[1]) for c, v in dv.items()}
    c = max(m, key=m.get)
    return m[c], c


S = V["sources"]
# ---------------------------------------------------------------- (1) per-source values vs shg_values.json
for key, r in SRC.items():
    for pt in PTS:
        b, s = blk(r, pt), S[key]["points"][pt]
        dv = b["d_pm_V"]
        m, c = maxabs(dv)
        add(f"{key} {pt} max|d|", m, s["max_abs_d"], "close", tol=1e-15)
        add(f"{key} {pt} max|d| component {c}", 0.0 if c == s["max_abs_d_component"] else 1.0, 0.0, "close", tol=0)
        pe = powder_exact(dv, 0)
        add(f"{key} {pt} <d_par^2> exact vs Fibonacci (relative)", (s["powder_par"] - pe) / pe, 0.0, "close", tol=1e-4)
        for cc in s["allowed"]:
            add(f"{key} {pt} {cc} Re/Im", max(abs(dv[cc][0] - s["d"][cc][0]), abs(dv[cc][1] - s["d"][cc][1])), 0.0,
                "close", tol=0.0)
            add(f"{key} {pt} |{cc}|", math.sqrt(dv[cc][0] ** 2 + dv[cc][1] ** 2), s["abs_d"][cc], "close", tol=1e-15)
        if "kdp" in b:
            add(f"{key} {pt} |Re d36_t|", abs(b["kdp"]["d36_t"][0]), s["d36_abs_Re"], "close", tol=0.0)
        if "invariants" in s:
            inv = s["invariants"]
            D = sym_D(dv, 0)
            t = trace_vec(D)
            tn = math.sqrt(sum(x * x for x in t))
            # explicit point-group-m expressions
            d = {cc: dv[cc][0] for cc in s["allowed"]}
            Dxxx, Dzzz = d["d11"], d["d33"]
            Dxyy, Dxzz = (d["d12"] + 2 * d["d26"]) / 3, (d["d13"] + 2 * d["d35"]) / 3
            Dxxz, Dyyz = (2 * d["d15"] + d["d31"]) / 3, (2 * d["d24"] + d["d32"]) / 3
            tx, tz = Dxxx + Dxyy + Dxzz, Dxxz + Dyyz + Dzzz
            nD2 = Dxxx ** 2 + Dzzz ** 2 + 3 * (Dxyy ** 2 + Dxzz ** 2 + Dxxz ** 2 + Dyyz ** 2)
            add(f"{key} {pt} t_x (explicit m)", tx, inv["t"][0], "close", tol=1e-13)
            add(f"{key} {pt} t_z (explicit m)", tz, inv["t"][2], "close", tol=1e-13)
            add(f"{key} {pt} |D|^2 (explicit m vs nested)", nD2, norm2(D), "close", tol=1e-13)
            add(f"{key} {pt} |vector part|", math.sqrt(0.6) * math.hypot(tx, tz), inv["norm_vector_part"], "close", tol=1e-13)
            add(f"{key} {pt} |septor part|", math.sqrt(nD2 - 0.6 * (tx * tx + tz * tz)), inv["norm_septor_part"], "close",
                tol=1e-13)
            add(f"{key} {pt} angle t", math.degrees(math.atan2(tz, tx)), inv["angle_t_from_x_toward_z_deg"], "close",
                tol=1e-10)
            add(f"{key} {pt} exact powder", pe, inv["powder_par_exact"], "close", tol=1e-15)
            add(f"{key} {pt} |t|", tn, inv["t_norm"], "close", tol=1e-13)

# ---------------------------------------------------------------- (1b) KDP_a tetragonal frame by the README relations
for pt in PTS:
    dv = blk(SRC["KDP_a"], pt)["d_pm_V"]
    T = V["KDP_a_tetragonal"]["points"][pt]["d_t"]
    rel = {"d36": ("d31", "d32", -1), "d14": ("d15", "d24", -1), "d25": ("d15", "d24", -1), "d31": ("d31", "d32", 1),
           "d32": ("d31", "d32", 1), "d15": ("d15", "d24", 1), "d24": ("d15", "d24", 1)}
    for c, (p, q, sg) in rel.items():
        for part in (0, 1):
            add(f"KDP_a {pt} tetragonal {c} part {part} (README relation)", (dv[p][part] + sg * dv[q][part]) / 2,
                T[c][part], "close", tol=1e-15)
    add(f"KDP_a {pt} tetragonal d33", dv["d33"][0], T["d33"][0], "close", tol=1e-15)
    add(f"KDP_a {pt} d36 opposite sense = -d36", V["KDP_a_tetragonal"]["points"][pt]["d36_opposite_sense"][0],
        -T["d36"][0], "close", tol=1e-15)

# ---------------------------------------------------------------- (1c) ratios and steps from the exact powder
PE = {k: {pt: powder_exact(blk(r, pt)["d_pm_V"]) for pt in PTS} for k, r in SRC.items()}
D36 = {k: {pt: abs(blk(SRC[k], pt)["kdp"]["d36_t"][0]) for pt in PTS} for k in ("KDP_a", "KDP_b")}
for key, e in V["ratios"].items():
    salt, ref = key.split("/")
    for pt in PTS:
        rp = PE[salt][pt] / PE[ref][pt]
        add(f"{key} {pt} powder ratio exact vs Fibonacci (3 d.p.)", rp, f"{e[pt]['powder_ratio']:.3f}", "printed", nd=3)
        add(f"{key} {pt} powder ratio exact vs Fibonacci (relative)", e[pt]["powder_ratio"] / rp - 1, 0.0, "close",
            tol=1e-4)
        if "max_abs_d_over_d36" in e[pt]:
            m, _ = maxabs(blk(SRC[salt], pt)["d_pm_V"])
            add(f"{key} {pt} max|d|/d36", m / D36[ref][pt], e[pt]["max_abs_d_over_d36"], "close", tol=1e-14)
for name, st in V["steps"].items():
    if "powder" in name:
        for ref in ("KDP_a", "KDP_b"):
            for pt in PTS:
                a, b = st[ref][pt]["a"], st[ref][pt]["b"]
                add(f"step {name} vs {ref} {pt}", 100 * (b - a) / b, st[ref][pt]["rel_pct"], "close", tol=1e-12)
            add(f"step {name}: vs KDP_a = vs KDP_b (KDP fixed)", st["KDP_a"]["1064"]["rel_pct"], st["KDP_b"]["1064"]["rel_pct"],
                "close", tol=1e-11)
    else:
        for pt in PTS:
            a, b = st[pt]["a"], st[pt]["b"]
            add(f"step {name} {pt}", 100 * (b - a) / b, st[pt]["rel_pct"], "close", tol=1e-12)

# ---------------------------------------------------------------- (2) earlier derived files (second code path, older)
KB = J("validation/optic1083/p6/kdpb_benchmarks.json")
for salt, sk in (("SA_NO3", "NO3"), ("SA_H2PO4", "H2PO4")):
    for ref, rk in (("KDP_a_Fdd2", "KDP_a"), ("KDP_b_ice", "KDP_b")):
        e = V["ratios"][f"{sk}/{rk}"]["1064"]
        add(f"kdpb_benchmarks max_abs_d_over_d36 {salt}/{ref}",
            KB["max_abs_d_over_d36"][f"{salt}/{ref}"]["points"]["1064"]["ratio"], e["max_abs_d_over_d36"], "close", tol=1e-14)
        pr = KB["powder_ratio"][f"{salt}/{ref}"]["points"]["1064"]
        add(f"kdpb_benchmarks powder_ratio {salt}/{ref}", pr["powder_ratio"], e["powder_ratio"], "close", tol=1e-14)
        add(f"kdpb_benchmarks d_eff_rms_sample {salt}/{ref}", pr["d_eff_rms_sample"], S[sk]["points"]["1064"]["d_eff_rms_par"],
            "close", tol=1e-14)
        add(f"kdpb_benchmarks d_eff_rms_kdp {salt}/{ref}", pr["d_eff_rms_kdp"], S[rk]["points"]["1064"]["d_eff_rms_par"],
            "close", tol=1e-14)
PS = J("reports/item36_20261129/c/g8_evidence/o4_analysis/powder_steps_462_693_924.json")
for series, name, ref in (("production_xKDPa", "NO3_powder_693_924", "KDP_a"), ("optB88_xKDPa", "OB_powder_693_924", "KDP_a"),
                          ("optB88_xKDPa", "OB_powder_462_924", "KDP_a"), ("optB88_xKDPb", "OB_powder_693_924", "KDP_b"),
                          ("optB88_xKDPb", "OB_powder_462_924", "KDP_b"), ("production_xKDPa", "NO3_powder_462_924", "KDP_a")):
    step = "693->924" if "693_924" in name else "462->924"
    for pt in PTS:
        add(f"powder_steps {series} {step} {pt}", PS["series"][series]["steps"][pt][step]["powder_ratio"]["rel_to_larger_pct"],
            V["steps"][name][ref][pt]["rel_pct"], "close", tol=1e-10)
SC = J("reports/item36_20261129/c/g8_evidence/o4_analysis/scan_SA_NO3_optb88_462_693_924_steps.json")
for s in SC["steps"]:
    nm = {(693, 924): "OB_maxd_693_924", (462, 924): "OB_maxd_462_924"}.get((s["a"], s["b"]))
    if nm:
        for pt in PTS:
            add(f"scan_SA_NO3_optb88 steps {s['a']}->{s['b']} {pt}", 100 * s["points"][pt]["rel_change"],
                V["steps"][nm][pt]["rel_pct"], "close", tol=1e-12)
O1 = J("reports/item36_20261129/c/c1_powder/san_powder_benchmark_O1.json")
add("san_powder_benchmark_O1 max_abs_d_over_d36 (optB88 / KDP_a)", O1["points"]["1064"]["max_abs_d_over_d36"],
    V["ratios"]["OB/KDP_a"]["1064"]["max_abs_d_over_d36"], "close", tol=1e-14)
add("san_powder_benchmark_O1 powder_ratio (optB88 / KDP_a)", O1["points"]["1064"]["powder_ratio"],
    V["ratios"]["OB/KDP_a"]["1064"]["powder_ratio"], "close", tol=1e-14)
PK = J("reports/item36_20261129/c/c1_powder/powder_kdpb.json")
add("powder_kdpb max_abs_d_over_d36 (optB88 / KDP_b)", PK["samples"]["O1"]["vs_KDP_b_ice"]["1064"]["max_abs_d_over_d36"],
    V["ratios"]["OB/KDP_b"]["1064"]["max_abs_d_over_d36"], "close", tol=1e-14)
SPB = J("validation/optic1083/s18/san_powder_benchmark.json")
add("san_powder_benchmark (L187 source) powder ratio", SPB["points"]["1064"]["powder_ratio"],
    V["ratios"]["NO3/KDP_a"]["1064"]["powder_ratio"], "close", tol=1e-14)

# ---------------------------------------------------------------- (3) printed values
with open(os.path.join(A.root, "results/summary.csv"), newline="") as fh:
    RAW = fh.read()
LINES = RAW.split("\n")
ROW = {}
for i, l in enumerate(LINES[:624], 1):
    ROW[i] = next(csv.reader(io.StringIO(l.rstrip("\r"))))


def note(n, pat):
    m = re.search(pat, ROW[n][8])
    if not m:
        sys.exit(f"STOP: pattern {pat!r} not in the note of L{n}")
    return m.groups()


def val(n):
    return ROW[n][2]


GT = open(os.path.join(A.root, "reports/gonogo/GONOGO_TABLE.md")).read().split("\n")


def gt(lineno, pat):
    m = re.search(pat, GT[lineno - 1])
    if not m:
        sys.exit(f"STOP: pattern {pat!r} not on GONOGO_TABLE.md line {lineno}")
    return m.groups()


R_ = V["ratios"]
P = lambda s: S[s]["points"]
# go/no-go DERIVED cells (GONOGO_TABLE.md section 2)
add("GONOGO SA_H2PO4 max|d|/d36 KDP_a", R_["H2PO4/KDP_a"]["1064"]["max_abs_d_over_d36"], gt(36, r"\| (\d\.\d+) \[D:L169,L164\] \|")[0], "printed", nd=3, where="GONOGO_TABLE.md l.36")
add("GONOGO SA_H2PO4 powder x KDP_a", R_["H2PO4/KDP_a"]["1064"]["powder_ratio"], gt(36, r"\| (\d\.\d+) \[D:L169,L164\] \| (\d\.\d+) \[D:L169,L197\]")[0], "printed", nd=3, where="GONOGO_TABLE.md l.36")
add("GONOGO SA_H2PO4 powder x KDP_b", R_["H2PO4/KDP_b"]["1064"]["powder_ratio"], gt(36, r"\| (\d\.\d+) \[D:L169,L197\]")[0], "printed", nd=3, where="GONOGO_TABLE.md l.36")
add("GONOGO SA_NO3 max|d|/d36 KDP_a", R_["NO3/KDP_a"]["1064"]["max_abs_d_over_d36"], gt(35, r"\| (\d\.\d+) \[D:L180,L164\]")[0], "printed", nd=3, where="GONOGO_TABLE.md l.35")
cl = gt(37, r"\| (\d\.\d+) \(not band-converged\) \[D:L323,L164\] \| (\d\.\d+) \(not band-converged\) \[D:L323,L197\] \| (\d\.\d+) \(not band-converged\) \[D:L323,L164\] \| (\d\.\d+) \(not band-converged\) \[D:L323,L197\]")
add("GONOGO SA_ClO4 max|d|/d36 KDP_a", R_["ClO4/KDP_a"]["1064"]["max_abs_d_over_d36"], cl[0], "printed", nd=3, where="GONOGO_TABLE.md l.37")
add("GONOGO SA_ClO4 max|d|/d36 KDP_b", R_["ClO4/KDP_b"]["1064"]["max_abs_d_over_d36"], cl[1], "printed", nd=3, where="GONOGO_TABLE.md l.37")
add("GONOGO SA_ClO4 powder x KDP_a", R_["ClO4/KDP_a"]["1064"]["powder_ratio"], cl[2], "printed", nd=3, where="GONOGO_TABLE.md l.37")
add("GONOGO SA_ClO4 powder x KDP_b", R_["ClO4/KDP_b"]["1064"]["powder_ratio"], cl[3], "printed", nd=3, where="GONOGO_TABLE.md l.37")
for ln, sk in ((32, "KDP_a"), (33, "KDP_b"), (35, "NO3"), (36, "H2PO4"), (37, "ClO4")):
    add(f"GONOGO d_eff,rms {sk}", P(sk)["1064"]["d_eff_rms_par"], gt(ln, r"\| (\d\.\d+) \(D\) \|")[0], "printed", nd=4, where=f"GONOGO_TABLE.md l.{ln}")
for ln, nb, sk in ((48, "1012", "ClO4_1012"), (49, "1518", "ClO4_1518"), (50, "2024", "ClO4")):
    a, b = gt(ln, r"^\| " + nb + r" \| (\d\.\d+) \| (\d\.\d+) \|")
    add(f"GONOGO SA_ClO4 trend {nb} x KDP_a", R_[f"{sk}/KDP_a"]["1064"]["powder_ratio"], a, "printed", nd=3, where=f"GONOGO_TABLE.md l.{ln}")
    add(f"GONOGO SA_ClO4 trend {nb} x KDP_b", R_[f"{sk}/KDP_b"]["1064"]["powder_ratio"], b, "printed", nd=3, where=f"GONOGO_TABLE.md l.{ln}")
# row notes that the new rows replace
add("L180 note max|d|/d36(KDP_a)", R_["NO3/KDP_a"]["1064"]["max_abs_d_over_d36"], note(180, r"d36\(KDP_a_Fdd2\) 0\.4008 = (\d\.\d+)")[0], "printed", nd=3, where="L180")
add("L169 note max|d|/d36(KDP_a)", R_["H2PO4/KDP_a"]["1064"]["max_abs_d_over_d36"], note(169, r"d36\(KDP_a_Fdd2\) 0\.4008 = (\d\.\d+)")[0], "printed", nd=3, where="L169")
for n, sk in ((204, "NO3"), (205, "H2PO4")):
    xs = note(n, r"vs KDP_a_Fdd2 (\d\.\d+) / (\d\.\d+) / (\d\.\d+)")
    for pt, x in zip(PTS, xs):
        add(f"L{n} note {sk} max|d|/d36(KDP_a) {pt}", R_[f"{sk}/KDP_a"][pt]["max_abs_d_over_d36"], x, "printed", nd=3, where=f"L{n}")
    xs = note(n, r"vs KDP_b (\d\.\d+) \(1064 nm\), (\d\.\d+) \(1550 nm\), (\d\.\d+) \(lowest omega\)")
    for pt, x in zip(PTS, xs):
        add(f"L{n} note {sk} max|d|/d36(KDP_b) {pt}", R_[f"{sk}/KDP_b"][pt]["max_abs_d_over_d36"], x, "printed", nd=3, where=f"L{n}")
b_, a_ = note(205, r"(\d\.\d+) vs KDP_b, (\d\.\d+) vs KDP_a_Fdd2 at 1064 nm")
add("L205 note SA_H2PO4 powder x KDP_b", R_["H2PO4/KDP_b"]["1064"]["powder_ratio"], b_, "printed", nd=3, where="L205")
add("L205 note SA_H2PO4 powder x KDP_a", R_["H2PO4/KDP_a"]["1064"]["powder_ratio"], a_, "printed", nd=3, where="L205")
s_, k_ = note(187, r"<d_par\^2> SA_NO3 (\d\.\d+), KDP_a (\d\.\d+) \(pm/V\)\^2")
add("L187 note <d_par^2> SA_NO3 1064", P("NO3")["1064"]["powder_par"], s_, "printed", nd=5, where="L187")
add("L187 note <d_par^2> KDP_a 1064", P("KDP_a")["1064"]["powder_par"], k_, "printed", nd=5, where="L187")
r1, r2 = note(187, r"rms (\d\.\d+) / (\d\.\d+) pm/V")
add("L187 note rms SA_NO3", P("NO3")["1064"]["d_eff_rms_par"], r1, "printed", nd=3, where="L187")
add("L187 note rms KDP_a", P("KDP_a")["1064"]["d_eff_rms_par"], r2, "printed", nd=3, where="L187")
sh, = note(187, r"in the tetragonal frame; (\d+\.\d) % of its <d_par\^2>")
add("L187 note KDP_a polar share of <d_par^2>", 100 * V["KDP_a_tetragonal"]["points"]["1064"]["polar_share_of_powder_par"], sh, "printed", nd=1, where="L187")
kb, = note(203, r"KDP_b (\d\.\d+) \(pm/V\)\^2")
add("L203 note <d_par^2> KDP_b 1064", P("KDP_b")["1064"]["powder_par"], kb, "printed", nd=5, where="L203")
pb, pa = note(203, r"phase-matched ratio .*?\) (\d\.\d+) vs KDP_b \((\d\.\d+) vs KDP_a_Fdd2\)")
add("L203 note PM IPA x KDP_b", V["phase_matched"]["KDP_b"]["total"], pb, "printed", nd=3, where="L203")
add("L203 note PM IPA x KDP_a", V["phase_matched"]["KDP_a"]["total"], pa, "printed", nd=3, where="L203")
pa4, = note(574, r"production (\d\.\d+) \(validation/optic1083/s18/san_phase_matched\.json")
add("L574 note PM IPA production x KDP_a", V["phase_matched"]["KDP_a"]["total"], pa4, "printed", nd=4, where="L574")
pc6, = note(215, r"IPA control (\d\.\d+) reproduces")
add("L215 note PM IPA control", V["phase_matched"]["KDP_a"]["total"], pc6, "printed", nd=6, where="L215")
st = V["steps"]
x1064, = note(192, r"693 -> 924 (-?\d\.\d+) % \(6\.310 -> 5\.999\)")
add("L192 note production powder 693->924 1064", st["NO3_powder_693_924"]["KDP_a"]["1064"]["rel_pct"], x1064, "printed", nd=2, where="L192")
a15, b15 = note(192, r"1550 nm 5\.378 / 5\.714 / 5\.436 \(\+(\d\.\d+) / (-\d\.\d+) %\)")
add("L192 note production powder 462->924 1550", st["NO3_powder_462_924"]["KDP_a"]["1550"]["rel_pct"], a15, "printed", nd=2, where="L192")
add("L192 note production powder 693->924 1550", st["NO3_powder_693_924"]["KDP_a"]["1550"]["rel_pct"], b15, "printed", nd=2, where="L192")
a0, b0 = note(192, r"lowest omega 4\.970 / 5\.276 / 5\.022 \(\+(\d\.\d+) / (-\d\.\d+) %")
add("L192 note production powder 462->924 static", st["NO3_powder_462_924"]["KDP_a"]["static"]["rel_pct"], a0, "printed", nd=2, where="L192")
add("L192 note production powder 693->924 static", st["NO3_powder_693_924"]["KDP_a"]["static"]["rel_pct"], b0, "printed", nd=2, where="L192")
add("L192 value production powder 462->924 1064", st["NO3_powder_462_924"]["KDP_a"]["1064"]["rel_pct"], val(192), "printed", nd=2, where="L192 value")
g = note(613, r"converged on the 693 -> 924 step: \+(\d\.\d+) % at 1064 nm, \+(\d\.\d+) % at 1550 nm, \+(\d\.\d+) % static")
for pt, x in zip(PTS, g):
    add(f"L613 note optB88 max|d| 693->924 {pt}", st["OB_maxd_693_924"][pt]["rel_pct"], x, "printed", nd=2, where="L613")
oa, ob = note(560, r"d36\(KDP_a_Fdd2\) 0\.4008 = (\d\.\d+) .*? d36\(KDP_b_ice\) 0\.4186 = (\d\.\d+)")
add("L560 note optB88 max|d|/d36 KDP_a", R_["OB/KDP_a"]["1064"]["max_abs_d_over_d36"], oa, "printed", nd=3, where="L560")
add("L560 note optB88 max|d|/d36 KDP_b", R_["OB/KDP_b"]["1064"]["max_abs_d_over_d36"], ob, "printed", nd=3, where="L560")
add("L572 value optB88 powder x KDP_a (2 d.p.)", R_["OB/KDP_a"]["1064"]["powder_ratio"], val(572), "printed", nd=2, where="L572")
add("L573 value optB88 powder x KDP_b (2 d.p.)", R_["OB/KDP_b"]["1064"]["powder_ratio"], val(573), "printed", nd=2, where="L573")
add("L187 value production powder x KDP_a (2 d.p.)", R_["NO3/KDP_a"]["1064"]["powder_ratio"], val(187), "printed", nd=2, where="L187 value")
add("L203 value production powder x KDP_b (2 d.p.)", R_["NO3/KDP_b"]["1064"]["powder_ratio"], val(203), "printed", nd=2, where="L203 value")
add("L204 value max|d|/d36 KDP_b", R_["NO3/KDP_b"]["1064"]["max_abs_d_over_d36"], val(204), "printed", nd=3, where="L204 value")
add("L205 value max|d|/d36 KDP_b", R_["H2PO4/KDP_b"]["1064"]["max_abs_d_over_d36"], val(205), "printed", nd=3, where="L205 value")
m1012 = note(322, r"nband_sum 1012 \(new EVK\): max\|d\| (\d\.\d+) \(d22\), 1550 nm (\d\.\d+), static (\d\.\d+)")
for pt, x in zip(PTS, m1012):
    add(f"L322 note SA_ClO4 max|d| nbs1012 {pt}", P("ClO4_1012")[pt]["max_abs_d"], x, "printed", nd=4, where="L322")
add("L322 value SA_ClO4 max|d| 1012->2024", st["ClO4_maxd_1012_2024"]["1064"]["rel_pct"], val(322), "printed", nd=2, where="L322 value")
k1, k2 = note(166, r"Kleinman at the lowest omega d15/d31 (\d\.\d) %, d24/d32 (\d\.\d) %")
kl = {x["voigt"]: x["spread"] for x in S["KDP_a"]["kleinman_lowest_omega"]}
add("L166 note KDP_a Kleinman d15/d31", 100 * kl["d15/d31"], k1, "printed", nd=1, where="L166")
add("L166 note KDP_a Kleinman d24/d32", 100 * kl["d24/d32"], k2, "printed", nd=1, where="L166")
kb1, = note(199, r"Kleinman spread d14/d25/d36 at the lowest omega (\d\.\d) %")
add("L199 note KDP_b Kleinman", 100 * S["KDP_b"]["kleinman_worst"]["spread"], kb1, "printed", nd=1, where="L199")
# full tensors printed in notes (Re d, 4 d.p.)
COMP_M = ["d11", "d12", "d13", "d15", "d24", "d26", "d31", "d32", "d33", "d35"]
COMP_2 = ["d14", "d16", "d21", "d22", "d23", "d25", "d34", "d36"]


def tensor_note(n, comps, pat_prefix, sk, pt, label):
    for cc in comps:
        x, = note(n, pat_prefix + r".*?" + cc + r" (-?\d\.\d+)")
        add(f"L{n} note {label} {cc}", P(sk)[pt]["d"][cc][0], x, "printed", nd=4, where=f"L{n}")


tensor_note(180, COMP_M, r"Re d \(pm/V, calculation frame\):", "NO3", "1064", "SA_NO3 Re d 1064")
tensor_note(169, COMP_M, r"Re d \(pm/V, calculation frame\):", "H2PO4", "1064", "SA_H2PO4 Re d 1064")
for n, pt in ((323, "1064"), (324, "1550"), (325, "static")):
    tensor_note(n, COMP_2, r"Re d \(pm/V, calculation frame\):", "ClO4", pt, f"SA_ClO4 Re d {pt}")
for n, pt in ((559, "1064"), (561, "1550"), (563, "static")):
    xs = note(n, r"81730d4e\) (-?\d\.\d+)/(-?\d\.\d+)/(-?\d\.\d+)/(-?\d\.\d+)/(-?\d\.\d+)/(-?\d\.\d+)/(-?\d\.\d+)/(-?\d\.\d+)/(-?\d\.\d+)/(-?\d\.\d+)")
    for cc, x in zip(COMP_M, xs):
        add(f"L{n} note production SA_NO3 Re {cc} {pt}", P("NO3")[pt]["d"][cc][0], x, "printed", nd=4, where=f"L{n}")
for n, pt in ((164, "1064"), (165, "1550"), (166, "static")):
    x, = note(n, r"d14 = d25 = (\d\.\d+) pm/V")
    add(f"L{n} note KDP_a d14_t = d25_t {pt}", V["KDP_a_tetragonal"]["points"][pt]["d_t"]["d14"][0], x, "printed", nd=4, where=f"L{n}")
    add(f"L{n} value KDP_a d36 {pt}", V["KDP_a_tetragonal"]["points"][pt]["d_t"]["d36"][0], val(n), "printed", nd=4, where=f"L{n} value")
for n, pt in ((197, "1064"), (198, "1550"), (199, "static")):
    x14, x25 = note(n, r"d14 (\d\.\d+), d25 (\d\.\d+) pm/V")
    add(f"L{n} note KDP_b d14 {pt}", P("KDP_b")[pt]["d"]["d14"][0], x14, "printed", nd=4, where=f"L{n}")
    add(f"L{n} note KDP_b d25 {pt}", P("KDP_b")[pt]["d"]["d25"][0], x25, "printed", nd=4, where=f"L{n}")
    add(f"L{n} value KDP_b d36 {pt}", P("KDP_b")[pt]["d36_abs_Re"], val(n), "printed", nd=4, where=f"L{n} value")
for n, sk, pt in ((180, "NO3", "1064"), (181, "NO3", "1550"), (182, "NO3", "static"), (169, "H2PO4", "1064"),
                  (170, "H2PO4", "1550"), (171, "H2PO4", "static"), (323, "ClO4", "1064"), (324, "ClO4", "1550"),
                  (325, "ClO4", "static"), (331, "ClO4_1518", "1064"), (560, "OB", "1064")):
    add(f"L{n} value max|d| {sk} {pt}", P(sk)[pt]["max_abs_d"], val(n), "printed", nd=4, where=f"L{n} value")
# S2 inventory A2 (JSON-only values quoted there)
A2 = open(os.path.join(A.root, "reports/s2_20261202/inventory/A2_shg_rows.md")).read().replace("\u2212", "-")
if A2:
    m = re.search(r"d36 (\d\.\d+), d14 = d25 (\d\.\d+) at 1064 nm; d36 (\d\.\d+) static", A2)
    add("A2 KDP_c d36 1064", P("KDP_c")["1064"]["d36_abs_Re"], m.group(1), "printed", nd=4, where="A2 2.6")
    add("A2 KDP_c d14 1064", P("KDP_c")["1064"]["d"]["d14"][0], m.group(2), "printed", nd=4, where="A2 2.6")
    add("A2 KDP_c d36 static", P("KDP_c")["static"]["d36_abs_Re"], m.group(3), "printed", nd=4, where="A2 2.6")
    m = re.search(r"JSON-only: d15 (-?\d\.\d+), d24 (-?\d\.\d+), d31 (-?\d\.\d+), d32 (-?\d\.\d+), d33 (-?\d\.\d+)", A2)
    for cc, x in zip(["d15", "d24", "d31", "d32", "d33"], m.groups()):
        add(f"A2 KDP_a Fdd2 Re {cc} 1064", P("KDP_a")["1064"]["d"][cc][0], x, "printed", nd=4, where="A2 3")
    m = re.search(r"JSON-only d31_t (-?\d\.\d+), d15_t (-?\d\.\d+), d33_t (-?\d\.\d+)", A2)
    for cc, x in zip(["d31", "d15", "d33"], m.groups()):
        add(f"A2 KDP_a tetragonal Re {cc} 1064", V["KDP_a_tetragonal"]["points"]["1064"]["d_t"][cc][0], x, "printed", nd=4, where="A2 3")
    for lab, sk in (("SA_NO3 production", "NO3"), ("SA_H2PO4 production", "H2PO4")):
        row = [l for l in A2.split("\n") if l.startswith(f"| {lab} |")][0]
        cells = [x.strip() for x in row.split("|")]
        for pt, cell in (("1550", cells[3]), ("static", cells[4])):
            xs = re.findall(r"(-?\d\.\d+)", cell.replace("**", "").replace("+", ""))
            for cc, x in zip(COMP_M, xs):
                add(f"A2 {lab} Re {cc} {pt}", P(sk)[pt]["d"][cc][0], x, "printed", nd=4, where="A2 3")
    m = re.search(r"Kleinman 2\.3 %", A2)
    add("A2 KDP_c Kleinman 2.3 %", 100 * S["KDP_c"]["kleinman_worst"]["spread"], "2.3" if m else "nan", "printed", nd=1, where="A2 2.6")

n_fail = sum(1 for c in CHECKS if c["status"] == "FAIL")
n_diff = sum(1 for c in CHECKS if c["status"] == "DIFFERS")
out = dict(script="analysis/s2_20261202/shg/independent_check.py", values_file=A.values,
           values_md5=md5(A.values), n_checks=len(CHECKS), n_fail=n_fail, n_differs_beyond_rounding=n_diff,
           verdict="PASS" if n_fail == 0 and n_diff == 0 else "SEE DETAILS",
           differences=[c for c in CHECKS if c["status"] != "PASS"], checks=CHECKS)
text = json.dumps(out, indent=1, sort_keys=True) + "\n"
with open(A.out, "w") as fh:
    fh.write(text)
print(f"{len(CHECKS)} checks, {n_fail} FAIL, {n_diff} differ beyond rounding -> {out['verdict']}; wrote {A.out} "
      f"(md5 {hashlib.md5(text.encode()).hexdigest()})")
for c in out["differences"]:
    print("  ", c["status"], c["name"], c.get("new_rounded", c["new"]), "vs", c.get("printed", c.get("ref")), c["where"])
