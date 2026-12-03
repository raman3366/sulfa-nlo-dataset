#!/usr/bin/env python3
"""fix_component_check.py -- S2 track 'shg': independent check of the changes made after VERIFY.md (stdlib only).

It does not import make_rows.py, compute_shg.py or independent_check.py and does not read shg_values.json. From the raw
optic analysis JSONs it recomputes, at 1064 nm, 1550 nm and the lowest omega (0.008163 eV), every number of the new
component-level caveat in the 18 salt tensor rows:
  SA_NO3    |Re d(924) - Re d(n)| / max|d|(924), n = 462, 693 (largest component, sign changes)
  SA_ClO4   |Re d(2024) - Re d(1012)| / max|d|(2024), and the same change relative to |Re d(2024)| of that component;
            the max|d| step (max|d|_2024 - max|d|_1012) / max|d|_2024
  SA_H2PO4  |Re d(1012) - Re d(506)| / max|d|(1012) (largest, d33, sign changes); Re d33 at -0.3 / 0 / +0.3 eV
and checks that each appears in the note of its rows. It also checks the quoted row-of-record texts (L191, L195, L196,
L242, L322 of summary.csv) against the recomputed numbers (L196's Re d32 253 / 506 / 1012 from the 253-band file),
the minor-note fixes, and that the regenerated candidate file differs from the previous one (md5 d1a750b1) only in the
text fields (system, quantity, value, unit, date, git_commit and row order unchanged).

usage: python3 -I fix_component_check.py --root MIRROR --cand candidate_rows.csv --map candidate_rows_map.json
                                          --prev PREVIOUS_candidate_rows.csv --out fix_component_check.json [--check]
"""
import argparse
import csv
import hashlib
import io
import json
import os
import sys

ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True)
ap.add_argument("--cand", required=True)
ap.add_argument("--map", required=True)
ap.add_argument("--prev", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--check", action="store_true")
A = ap.parse_args()
PREV_MD5 = "d1a750b1d88068e29b7e3fba5138aa4e"
CHECKS = []


def md5f(p):
    with open(p, "rb") as fh:
        return hashlib.md5(fh.read()).hexdigest()


def ok(name, cond, detail=""):
    CHECKS.append({"check": name, "pass": bool(cond), "detail": detail})


def res(rel):
    with open(os.path.join(A.root, rel)) as fh:
        return json.load(fh)["results"][0]


def dpt(r, pt):
    c2 = r["chi2"]
    blk = c2["static"] if pt == "static" else c2["at"][pt]
    return blk["E_eV"], blk["d_pm_V"], blk["max_abs_d_pm_V"]


def modmax(d, comps):
    return max(abs(complex(d[c][0], d[c][1])) for c in comps)


F = {"NO3_924": "results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json",
     "NO3_462": "results/stage3/SA_NO3/production_ar1083/optic_hse_nbs462_analysis.json",
     "NO3_693": "results/stage3/SA_NO3/production_ar1083/optic_hse_nbs693_analysis.json",
     "ClO4_2024": "results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json",
     "ClO4_1012": "results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1012_analysis.json",
     "H2_1012": "results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json",
     "H2_506": "results/stage3/SA_H2PO4/production_ar1083/optic_hse_nbs506_analysis.json",
     "H2_253": "results/stage3/SA_H2PO4/production_ar1083/optic_hse_nbs253_analysis.json",
     "H2_m300": "results/stage3/SA_H2PO4/production_ar1083/optic_hse_minus300meV_analysis.json",
     "H2_p300": "results/stage3/SA_H2PO4/production_ar1083/optic_hse_plus300meV_analysis.json"}
MD5 = {k: md5f(os.path.join(A.root, p)) for k, p in F.items()}
with open(A.map) as fh:
    MAP = json.load(fh)
for k, p in F.items():
    if p in MAP["cited_files"]:
        ok(f"input md5 {p} = cited", MAP["cited_files"][p] == MD5[k], MD5[k])
HERE = os.path.dirname(os.path.abspath(__file__))
OWN = "analysis/s2_20261202/shg/"
for p, m in MAP["cited_files"].items():      # own files next to this script, the others under --root
    q = os.path.join(HERE, p[len(OWN):]) if p.startswith(OWN) else os.path.join(A.root, p)
    if p != "results/summary.csv":
        ok(f"md5 {p} = cited", md5f(q) == m, m)
with open(os.path.join(A.root, "results/summary.csv"), "rb") as fh:
    _s = fh.read()
_end = [i for i, c in enumerate(_s) if c == 10][623] + 1          # end of physical line 624
ok("summary.csv first 624 lines md5 15681bcc = cited",
   hashlib.md5(_s[:_end]).hexdigest() == MAP["cited_files"]["results/summary.csv"] == "dd238c49e0b1cae8fec84ceb8dc2ffe8")
R = {k: res(p) for k, p in F.items()}
for k, nb in (("NO3_924", 924), ("NO3_462", 462), ("NO3_693", 693), ("ClO4_2024", 2024), ("ClO4_1012", 1012),
              ("H2_1012", 1012), ("H2_506", 506), ("H2_253", 253), ("H2_m300", 1012), ("H2_p300", 1012)):
    op = R[k]["optic_parameters"]
    ok(f"{k} nband_sum {nb}, (R+AR)/2, 10.8.3", op["nband_sum"] == nb and op["do_antiresonant"] is False
       and R[k]["chi2"]["route"] == "(R+AR)/2" and R[k]["chi2"]["chi_scale"] == 0.5
       and R[k]["shg_normalisation"]["optic_version"] == "10.8.3")
sc = {k: R[k]["optic_parameters"]["scissor"] for k in R}
ok("H2PO4 scissors 0.044926 (506, 253, 1012), 0.0339012 (-0.3 eV), 0.0559508 (+0.3 eV)",
   sc["H2_1012"] == sc["H2_506"] == sc["H2_253"] == 0.044926 and sc["H2_m300"] == 0.0339012 and sc["H2_p300"] == 0.0559508)
ok("SA_NO3 scan scissors equal", sc["NO3_924"] == sc["NO3_462"] == sc["NO3_693"])
ok("SA_ClO4 scan scissors equal", sc["ClO4_2024"] == sc["ClO4_1012"])

M = ["d11", "d12", "d13", "d15", "d24", "d26", "d31", "d32", "d33", "d35"]
TWO = ["d14", "d16", "d21", "d22", "d23", "d25", "d34", "d36"]
PTS = ("1064", "1550", "static")
PTX = {"1064": "1064 nm", "1550": "1550 nm", "static": "the lowest omega"}
TAG = {"1064": "1064nm", "1550": "1550nm", "static": "lowest_omega"}


def step(ka, kb, pt, comps):
    ea, da, _ = dpt(R[ka], pt)
    eb, db, mb_json = dpt(R[kb], pt)
    mb = modmax(db, comps)
    ok(f"{ka}/{kb} {pt}: same photon energy; own max|d| = JSON max_abs_d", ea == eb and abs(mb - mb_json) < 1e-12)
    mv = {c: 100.0 * abs(db[c][0] - da[c][0]) / mb for c in comps}
    top = sorted(comps, key=lambda c: (-mv[c], comps.index(c)))[0]
    fl = [c for c in comps if (da[c][0] < 0) != (db[c][0] < 0)]
    return da, db, mb, mv, top, fl


def fltxt(fl, da, db):
    return "no sign change" if not fl else "sign change " + ", ".join(
        f"Re {c} {da[c][0]:.4f} -> {db[c][0]:.4f} pm/V" for c in fl)


EXP = {}          # (system, pt) -> substrings the notes must hold
OUT = {"SA_NO3": {}, "SA_ClO4": {}, "SA_H2PO4": {}}
for pt in PTS:
    a = step("NO3_462", "NO3_924", pt, M)
    b = step("NO3_693", "NO3_924", pt, M)
    OUT["SA_NO3"][pt] = {"462_924": {"top": a[4], "pct_of_maxd": a[3], "sign_changes": a[5]},
                         "693_924": {"top": b[4], "pct_of_maxd": b[3], "sign_changes": b[5]}}
    EXP[("SA_NO3", pt)] = [
        f"at {PTX[pt]} reaches {a[3][a[4]]:.1f} % for n = 462 ({a[4]}; {fltxt(a[5], a[0], a[1])})",
        f"and {b[3][b[4]]:.1f} % for n = 693 ({b[4]}; {fltxt(b[5], b[0], b[1])})",
        f"{F['NO3_462']} md5 {MD5['NO3_462'][:8]}", f"{F['NO3_693']} md5 {MD5['NO3_693'][:8]}"]
    c = step("ClO4_1012", "ClO4_2024", pt, TWO)
    da, db, mb, mv, top, fl = c
    own = 100.0 * abs(db[top][0] - da[top][0]) / abs(db[top][0])
    ma = modmax(da, TWO)
    sm = 100.0 * (mb - ma) / mb
    OUT["SA_ClO4"][pt] = {"top": top, "pct_of_maxd": mv, "pct_of_own": own, "maxd_step_pct": sm, "sign_changes": fl}
    EXP[("SA_ClO4", pt)] = [
        f"({sm:+.2f} % at {PTX[pt]}): 1012 -> 2024 {top} changes by {mv[top]:.1f} % of max|d|(2024), i.e. {own:.1f} % "
        f"of |Re {top}| itself ({fltxt(fl, da, db)};", f"{F['ClO4_1012']} md5 {MD5['ClO4_1012'][:8]}"]
    h = step("H2_506", "H2_1012", pt, M)
    da, db, mb, mv, top, fl = h
    d33 = [dpt(R[k], pt)[1]["d33"][0] for k in ("H2_m300", "H2_1012", "H2_p300")]
    sflip = min(d33) < 0 < max(d33)
    OUT["SA_H2PO4"][pt] = {"top": top, "pct_of_maxd": mv, "sign_changes": fl, "Re_d33_m03_0_p03": d33,
                           "Re_d32_253_506_1012": [dpt(R[k], pt)[1]["d32"][0] for k in ("H2_253", "H2_506", "H2_1012")]}
    EXP[("SA_H2PO4", pt)] = [
        f"506 -> 1012 at {PTX[pt]} the components change by up to {mv[top]:.1f} % of max|d|(1012) ({top}; d33 "
        f"{mv['d33']:.1f} %; {fltxt(fl, da, db)};",
        f"Re d33 at -0.3 / 0 / +0.3 eV {d33[0]:.4f} / {d33[1]:.4f} / {d33[2]:.4f} pm/V at {PTX[pt]} "
        f"({'sign change' if sflip else 'no sign change'};",
        f"{F['H2_506']} md5 {MD5['H2_506'][:8]}", f"{F['H2_m300']} md5 {MD5['H2_m300'][:8]}",
        f"{F['H2_p300']} md5 {MD5['H2_p300'][:8]}", "quote d32 and d33 (size, and the sign of d33) as unsettled"]

# ---- the row-of-record texts the clauses quote, against the recomputed numbers
with open(os.path.join(A.root, "results/summary.csv"), "rb") as fh:
    SUM = fh.read().decode()
LINES = [l for l in SUM.split("\n") if l]
ROWS = {i: next(csv.reader(io.StringIO(l.rstrip("\r")))) for i, l in enumerate(LINES, 1) if i <= 624}
n1 = OUT["SA_NO3"]["1064"]
ok("L191 quotes 462 -> 924 (1064 nm) = recomputed",
   f"462 -> 924 components change by up to {n1['462_924']['pct_of_maxd']['d12']:.1f} % of max|d| (d12, 1064 nm; d13 "
   f"{n1['462_924']['pct_of_maxd']['d13']:.1f} %, d11 {n1['462_924']['pct_of_maxd']['d11']:.1f} %), no sign change"
   in ROWS[191][8] and n1["462_924"]["top"] == "d12" and not n1["462_924"]["sign_changes"])
ok("L191 quotes 693 -> 924 d12 (1064 nm) = recomputed",
   f"d12 still moves {n1['693_924']['pct_of_maxd']['d12']:.1f} % of max|d|" in ROWS[191][8]
   and n1["693_924"]["top"] == "d12")
c1 = OUT["SA_ClO4"]["1064"]
lst = ", ".join(f"{c} {c1['pct_of_maxd'][c]:.1f}" for c in sorted(TWO, key=lambda c: -c1["pct_of_maxd"][c]))
ok("L322 component list (1064 nm) = recomputed",
   f"1012 -> 2024 components (% of max|d| at 2024, 1064 nm): {lst}; no sign change" in ROWS[322][8], lst)
ok("SA_ClO4 d21 1064 nm: 24.2 % of max|d|, 43.9 % of |Re d21| (VERIFY.md)",
   c1["top"] == "d21" and f"{c1['pct_of_maxd']['d21']:.1f}" == "24.2" and f"{c1['pct_of_own']:.1f}" == "43.9")
ok("SA_ClO4 max|d| step 1064 nm = L322 value 19.15", f"{c1['maxd_step_pct']:.2f}" == "19.15" and ROWS[322][2] == "19.15")
h1 = OUT["SA_H2PO4"]["1064"]
p = h1["pct_of_maxd"]
d32 = h1["Re_d32_253_506_1012"]
ok("L196 quotes 506 -> 1012 (1064 nm) and Re d32 253 / 506 / 1012 = recomputed",
   f"506 -> 1012 components change by up to {p['d32']:.1f} % of max|d| (d32, 1064 nm; d33 {p['d33']:.1f} %, d24 "
   f"{p['d24']:.1f} %, d13 {p['d13']:.1f} %; Re d32(1064) {d32[0]:.4f} / {d32[1]:.4f} / {d32[2]:.4f}, not monotonic)"
   in ROWS[196][8] and h1["top"] == "d32" and not (d32[0] < d32[1] < d32[2] or d32[0] > d32[1] > d32[2]))
ok("L196 'Re d33 changes sign at the static point and 1550 nm' = recomputed (none at 1064 nm)",
   "Re d33 changes sign at the static point and 1550 nm" in ROWS[196][8] and h1["sign_changes"] == []
   and OUT["SA_H2PO4"]["1550"]["sign_changes"] == ["d33"] and OUT["SA_H2PO4"]["static"]["sign_changes"] == ["d33"])
s3 = h1["Re_d33_m03_0_p03"]
ok("L195 Re d33 -0.3 / 0 / +0.3 eV (1064 nm) = recomputed",
   f"Re d33 (smallest component) changes sign between -0.3 and +0.3 eV ({s3[0]:.4f} / {s3[1]:.4f} / {s3[2]:+.4f} at "
   f"1064 nm)" in ROWS[195][8])
ok("L242 text quoted", "every component <= 4.8 % of max|d| (d31 +0.4106 -> +0.4514)" in ROWS[242][8])

# ---- the candidate file
with open(A.cand, newline="") as fh:
    CAND = fh.read()
with open(A.prev, newline="") as fh:
    PREV = fh.read()
ok("previous candidate md5 d1a750b1", hashlib.md5(PREV.encode()).hexdigest() == PREV_MD5)
cr = list(csv.reader(io.StringIO(CAND)))
pr = list(csv.reader(io.StringIO(PREV)))
ok("header = summary.csv line 1", cr[0] == next(csv.reader(io.StringIO(LINES[0].rstrip("\r")))))
ok("CRLF only", CAND.count("\r\n") == CAND.count("\n") and CAND.count("\n") == len(cr))
ok("77 rows, 9 fields each", len(cr) == 78 and all(len(r) == 9 for r in cr))
ok("system, quantity, value, unit, date, git_commit and order unchanged vs previous candidate",
   [[r[0], r[1], r[2], r[3], r[6], r[7]] for r in cr] == [[r[0], r[1], r[2], r[3], r[6], r[7]] for r in pr])
changed = {"level_of_theory": [], "source_file": []}
for i, (a, b) in enumerate(zip(cr[1:], pr[1:]), 1):
    if a[4] != b[4]:
        changed["level_of_theory"].append(i)
    if a[5] != b[5]:
        changed["source_file"].append(i)
ok("level_of_theory changed only in rows 64 and 66 (VERIFY minor notes 2 and 1)", changed["level_of_theory"] == [64, 66],
   str(changed["level_of_theory"]))
ok("source_file changed only in row 57 (VERIFY minor note 5)", changed["source_file"] == [57], str(changed["source_file"]))
ok("row 57 source names the archived run folder optic_hse_nbs462",
   "/root/sulfa-nlo-archive/skdt/s8/item36/final/item36/SA_NO3/optb88_ar1083/optic_hse_nbs462)" in cr[57][5])
ok("row 64 level_of_theory: no doubled label", "KDP_a_Fdd2 KDP_a Fdd2" not in cr[64][4] and "KDP_a_Fdd2 KDP_a Fdd2" in pr[64][4])
ok("row 66 level_of_theory ends with the Fdd2 frame",
   cr[66][4].endswith("; this row: KDP_a Fdd2 calculation frame x||a_o, y||b_o, z||c (point group mm2)"))
tet = [i for i, r in enumerate(cr) if "_tetragonal_frame_" in r[1]]
ok("6 KDP_a tetragonal rows carry 'largest |Im d|' once", len(tet) == 6 and all(cr[i][8].count("largest |Im d|") == 1 for i in tet))
SYS = {"SA_NO3": "d11_d12_d13_d15_d24_d26_d31_d32_d33_d35_production_ar1083",
       "SA_H2PO4": "d11_d12_d13_d15_d24_d26_d31_d32_d33_d35_production_ar1083",
       "SA_ClO4": "d14_d16_d21_d22_d23_d25_d34_d36_a8_ar1083"}
hits = [i for i, r in enumerate(cr[1:], 1) if "component caveat" in r[8]]
ok("the component caveat is in rows 14-31 only, once each", hits == list(range(14, 32))
   and all(cr[i][8].count("component caveat") == 1 for i in hits), str(hits))
for (s, pt), subs in EXP.items():
    for kind in ("Re_d", "abs_d"):
        q = f"{kind}_{TAG[pt]}_{SYS[s]}"
        rr = [r for r in cr[1:] if r[0] == s and r[1] == q]
        miss = [x for x in subs if len(rr) != 1 or x not in rr[0][8]]
        ok(f"{s} {q}: recomputed clause numbers in the note", not miss, "; ".join(miss))
for i, r in enumerate(cr[1:], 1):
    if r[3] == "x KDP":
        model = "KDP_b_ice" if "KDP_b" in r[1] else "KDP_a_Fdd2"
        other = "KDP_a_Fdd2" if model == "KDP_b_ice" else "KDP_b_ice"
        ok(f"row {i} {r[1]}: KDP reference band caveat for {model} once",
           r[8].count(f"KDP reference {model}: band convergence not tested on the 10.8.3 route") == 1
           and f"KDP reference {other}:" not in r[8])
ok("no other row lost or gained the KDP reference clause",
   all(("KDP reference KDP_" in r[8]) == (r[3] == "x KDP") for r in cr[1:]))
for i, r in enumerate(cr[1:], 1):
    for bad in ("vc-relax", "{", "}", "[PENDING"):
        if bad in r[4] + r[5] + r[8]:
            ok(f"row {i}: no '{bad}'", False)

n_fail = sum(not c["pass"] for c in CHECKS)
OUTJ = {"script": "analysis/s2_20261202/shg/fix_component_check.py", "python": sys.version.split()[0],
        "inputs_md5": {F[k]: MD5[k] for k in F}, "candidate_md5": hashlib.md5(CAND.encode()).hexdigest(),
        "map_md5": md5f(A.map), "previous_candidate_md5": PREV_MD5, "changed_text_fields_vs_previous": changed,
        "recomputed": OUT, "n_checks": len(CHECKS), "n_fail": n_fail, "verdict": "PASS" if n_fail == 0 else "FAIL",
        "checks": CHECKS}
TXT = json.dumps(OUTJ, indent=1, sort_keys=True) + "\n"
if A.check:                                  # machine-independent: the python version is not compared
    with open(A.out) as fh:
        old = json.load(fh)
    old.pop("python")
    OUTJ.pop("python")
    if json.dumps(old, indent=1, sort_keys=True) != json.dumps(OUTJ, indent=1, sort_keys=True):
            sys.exit("CHECK FAIL: fix_component_check.json differs from the rerun")
    print(f"CHECK OK: {A.out} reproduced (all fields except python)")
else:
    with open(A.out, "w") as fh:
        fh.write(TXT)
for c in CHECKS:
    if not c["pass"]:
        print("FAIL", c["check"], c["detail"])
print(f"{len(CHECKS)} checks, {n_fail} fail -> {OUTJ['verdict']}")
sys.exit(1 if n_fail else 0)
