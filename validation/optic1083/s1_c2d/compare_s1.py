#!/usr/bin/env python3
"""Compare the s1 (c2d, AMD Milan) runs of the msi 10.8.3 optic copy with the msi x86 reference outputs, file by file,
and the 1- vs 4-rank runs on s1 (plan §3 "Other machines" and (e)). Pure Python, run on the Pi from the repo root:
    python3 validation/optic1083/s1_c2d/compare_s1.py
A pair passes "to the printed digit" when every numeric token is identical as printed; otherwise the script reports the
rows that differ and the largest difference in units of the last printed digit and relative to the column maximum.
Writes compare_s1.txt and compare_s1.json next to this script."""
import hashlib
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
V = os.path.dirname(HERE)
RUNS = os.path.join(HERE, "runs")
NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eEdD][-+]?\d+)?")
# (label, s1 directory, s1 file prefix, reference directory, reference prefix)
PAIRS = [
    ("AlP T vs msi", "AlP_k6/v1083_T_nb38", "v1083_T_nb38", f"{V}/AlP_k6/v1083_T_nb38", "v1083_T_nb38"),
    ("AlP F vs msi", "AlP_k6/v1083_F_nb38", "v1083_F_nb38", f"{V}/AlP_k6/v1083_F_nb38", "v1083_F_nb38"),
    ("AlP F np4 vs s1 np1", "AlP_k6/v1083_F_nb38_np4", "v1083_F_nb38", f"{RUNS}/AlP_k6/v1083_F_nb38", "v1083_F_nb38"),
    ("AlP F np4 vs msi np2", "AlP_k6/v1083_F_nb38_np4", "v1083_F_nb38", f"{V}/AlP_k6/v1083_F_nb38_np2", "v1083_F_nb38"),
    ("KDP_c nb160 T vs msi", "KDP_c_nb160", "v1083_T", f"{V}/KDP_c_nb160", "v1083_T"),
    ("KDP_c nb160 Fn vs msi", "KDP_c_nb160", "v1083_Fn", f"{V}/KDP_c_nb160", "v1083_Fn"),
    ("KDP_a nb160 Fn np1 vs msi (M1 b2)", "KDP_a_nb160/np1", "b2_kdpa_nb160_Fn", f"{V}/m1/runs/b2_kdpa_nb160_Fn",
     "b2_kdpa_nb160_Fn"),
    ("(e) KDP_a nb160 Fn np4 vs s1 np1", "KDP_a_nb160/np4", "b2_kdpa_nb160_Fn", f"{RUNS}/KDP_a_nb160/np1",
     "b2_kdpa_nb160_Fn"),
    ("KDP_a nb160 Fn np4 vs msi (M1 b2)", "KDP_a_nb160/np4", "b2_kdpa_nb160_Fn", f"{V}/m1/runs/b2_kdpa_nb160_Fn",
     "b2_kdpa_nb160_Fn"),
]


def md5(p):
    with open(p, "rb") as f:
        return hashlib.md5(f.read()).hexdigest()


def ulp(tok):
    """Value of one unit in the last printed digit of a numeric token."""
    m = re.match(r"[-+]?(\d*)\.?(\d*)(?:[eEdD]([-+]?\d+))?$", tok)
    frac = len(m.group(2)) if "." in tok else 0
    exp = int(m.group(3)) if m.group(3) else 0
    return 10.0 ** (exp - frac)


def compare_text(a, b):
    la, lb = open(a).read().splitlines(), open(b).read().splitlines()
    res = {"rows": len(la), "rows_ref": len(lb), "rows_differ": 0, "max_ulps": 0.0, "max_rel_colmax": 0.0,
           "nonnumeric_differ": 0}
    if len(la) != len(lb):
        res["error"] = "row count differs"
        return res
    colmax = {}
    for line in lb:
        for i, t in enumerate(NUM.findall(line)):
            v = abs(float(t.replace("D", "E").replace("d", "e")))
            colmax[i] = max(colmax.get(i, 0.0), v)
    for x, y in zip(la, lb):
        if x == y:
            continue
        ta, tb = NUM.findall(x), NUM.findall(y)
        if len(ta) != len(tb) or NUM.sub("#", x) != NUM.sub("#", y):
            res["nonnumeric_differ"] += 1
            res["rows_differ"] += 1
            continue
        row = False
        for i, (p, q) in enumerate(zip(ta, tb)):
            if p == q:
                continue
            row = True
            d = abs(float(p.replace("D", "E")) - float(q.replace("D", "E")))
            res["max_ulps"] = max(res["max_ulps"], d / ulp(q))
            if colmax.get(i):
                res["max_rel_colmax"] = max(res["max_rel_colmax"], d / colmax[i])
        res["rows_differ"] += row
    return res


out, lines = {}, []
for label, sd, sp, rd, rp in PAIRS:
    d = os.path.join(RUNS, sd)
    files = sorted(f for f in os.listdir(d) if f.startswith(sp + "_") and f.endswith(".out"))
    rec = {"s1_dir": sd, "ref_dir": os.path.relpath(rd, V), "files": len(files), "identical": 0, "differ": {},
           "missing_ref": []}
    for f in files:
        g = os.path.join(rd, rp + f[len(sp):])
        if not os.path.exists(g):
            rec["missing_ref"].append(f)
            continue
        if md5(os.path.join(d, f)) == md5(g):
            rec["identical"] += 1
        else:
            rec["differ"][f] = compare_text(os.path.join(d, f), g)
    ref_files = sorted(f for f in os.listdir(rd) if f.startswith(rp + "_") and f.endswith(".out"))
    rec["ref_files"] = len(ref_files)
    out[label] = rec
    lines.append(f"{label}: {rec['identical']}/{rec['files']} files byte-identical (reference has {rec['ref_files']})"
                 + (f"; missing in reference: {rec['missing_ref']}" if rec["missing_ref"] else ""))
    for f, r in rec["differ"].items():
        lines.append(f"   {f}: {r['rows_differ']} of {r['rows']} rows differ; max {r['max_ulps']:.2f} units of the last "
                     f"printed digit; max |diff|/column max {r['max_rel_colmax']:.2e}"
                     + (f"; {r.get('error')}" if r.get("error") else ""))
with open(os.path.join(HERE, "compare_s1.json"), "w") as f:
    json.dump(out, f, indent=1)
with open(os.path.join(HERE, "compare_s1.txt"), "w") as f:
    f.write("\n".join(lines) + "\n")
print("\n".join(lines))
