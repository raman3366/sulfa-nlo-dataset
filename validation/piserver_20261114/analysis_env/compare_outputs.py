"""Compare rerun analysis outputs (arya Pi, piserver) with the committed files and with each other.
For each pair: byte-identical?  If not: identical after replacing the repo root with <REPO>?  If not: every differing
JSON leaf (numbers: max relative difference) / text line (numeric tokens: max relative difference).
usage: python3 compare_outputs.py REPO OUT_PI OUT_PISERVER RESULT.json"""
import json
import math
import os
import re
import sys

REPO, PI, PS, RES = sys.argv[1:5]
ROOTS = ["/root/workspace/R012_sulfa-nlo", "/root/workspace/sulfa-nlo", "/home/drar/sulfa-nlo"]
NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?")

PAIRS = [  # (label, committed path relative to REPO or None, output path relative to OUT)
    ("KDP_a expedge json", "results/stage3/KDP_a_Fdd2/expedge/optic_expedge_analysis.json", "KDP_a_Fdd2/expedge/optic_expedge_analysis.json"),
    ("KDP_a expedge txt", "results/stage3/KDP_a_Fdd2/expedge/optic_expedge_analysis.txt", "KDP_a_Fdd2/expedge/optic_expedge_analysis.txt"),
    ("KDP_c expedge json", "results/stage3/KDP_c_midH/expedge/optic_expedge_analysis.json", "KDP_c_midH/expedge/optic_expedge_analysis.json"),
    ("KDP_c expedge txt", "results/stage3/KDP_c_midH/expedge/optic_expedge_analysis.txt", "KDP_c_midH/expedge/optic_expedge_analysis.txt"),
]
for v in ("optic_pbe", "optic_hse", "optic_hse_plus300meV", "optic_hse_minus300meV"):
    for ext in ("json", "txt"):
        PAIRS.append((f"KDP_a production {v} {ext}", f"results/stage3/KDP_a_Fdd2/production/{v}_analysis.{ext}",
                      f"KDP_a_Fdd2/production/{v}_analysis.{ext}"))
PAIRS += [
    ("KDP_c nb16 --compare json", "results/conv/nb16/KDP_c_midH/compare_bands.json", "conv/nb16/KDP_c_midH/compare_bands.json"),
    ("KDP_c nb16 --compare stdout", None, "conv/nb16/KDP_c_midH/compare_bands.stdout"),
    ("KDP_c nb16 --compare stderr (NaN warnings)", None, "conv/nb16/KDP_c_midH/compare_bands.stderr"),
    ("expedge_rows.py: summary.csv after append", "results/summary.csv", "expedge_rows_cwd/results/summary.csv"),
    ("expedge_rows.py stdout", None, "expedge_rows.stdout"),
    ("optics_tools.py selftest stdout", None, "optics_tools_selftest.stdout"),
]


def norm(b):
    t = b.decode("utf-8")
    for r in ROOTS:
        t = t.replace(r, "<REPO>")
    return t


def rel(a, b):
    if a == b:
        return 0.0
    if isinstance(a, float) and isinstance(b, float) and math.isnan(a) and math.isnan(b):
        return 0.0
    d = max(abs(a), abs(b))
    return abs(a - b) / d if d else 0.0


def json_diff(a, b, path="", out=None):
    out = [] if out is None else out
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                out.append(dict(field=f"{path}/{k}", kind="missing in one"))
            else:
                json_diff(a[k], b[k], f"{path}/{k}", out)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append(dict(field=path, kind=f"length {len(a)} vs {len(b)}"))
        for i, (x, y) in enumerate(zip(a, b)):
            json_diff(x, y, f"{path}[{i}]", out)
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        if a != b and not (a != a and b != b):
            out.append(dict(field=path, kind="number", a=a, b=b, rel=rel(float(a), float(b))))
    elif a != b:
        out.append(dict(field=path, kind="value", a=str(a)[:160], b=str(b)[:160]))
    return out


def text_diff(a, b):
    la, lb = a.splitlines(), b.splitlines()
    out = []
    if len(la) != len(lb):
        out.append(dict(field="line count", kind=f"{len(la)} vs {len(lb)}"))
    for i, (x, y) in enumerate(zip(la, lb)):
        if x == y:
            continue
        na, nb = NUM.findall(x), NUM.findall(y)
        if NUM.sub("#", x) == NUM.sub("#", y) and len(na) == len(nb):
            r = max(rel(float(p), float(q)) for p, q in zip(na, nb))
            out.append(dict(field=f"line {i+1}", kind="numbers", rel=r, a=x[:160], b=y[:160]))
        else:
            out.append(dict(field=f"line {i+1}", kind="text", a=x[:160], b=y[:160]))
    return out


def compare(pa, pb):
    A, B = open(pa, "rb").read(), open(pb, "rb").read()
    r = dict(a=pa, b=pb, size=(len(A), len(B)), bytes_identical=A == B)
    if A == B:
        return r
    na, nb = norm(A), norm(B)
    r["identical_after_path_normalisation"] = na == nb
    if pa.endswith(".json"):
        r["diffs"] = json_diff(json.loads(A), json.loads(B))
        r["diffs_after_path_normalisation"] = json_diff(json.loads(na), json.loads(nb))
    else:
        r["diffs"] = text_diff(A.decode(), B.decode())
        r["diffs_after_path_normalisation"] = text_diff(na, nb)
    nums = [d["rel"] for d in r["diffs_after_path_normalisation"] if "rel" in d]
    r["max_rel_numeric"] = max(nums) if nums else 0.0
    return r


res = []
for label, committed, out in PAIRS:
    row = dict(label=label, committed=committed, output=out)
    ppi, pps = os.path.join(PI, out), os.path.join(PS, out)
    row["pi_vs_piserver"] = compare(ppi, pps)
    if committed:
        c = os.path.join(REPO, committed)
        row["committed_vs_pi"] = compare(c, ppi)
        row["committed_vs_piserver"] = compare(c, pps)
    res.append(row)
json.dump(res, open(RES, "w"), indent=1)


def cell(r):
    if r is None:
        return "-"
    if r["bytes_identical"]:
        return "byte-identical"
    if r["identical_after_path_normalisation"]:
        n = len(r["diffs"])
        return f"identical except the repo path ({n} field{'s' if n > 1 else ''}/line{'s' if n > 1 else ''})"
    return f"DIFFERS: {len(r['diffs_after_path_normalisation'])} items, max rel {r['max_rel_numeric']:.2e}"


print("| Output | committed vs Pi rerun | committed vs piserver rerun | Pi vs piserver |")
print("|---|---|---|---|")
for row in res:
    print(f"| {row['label']} | {cell(row.get('committed_vs_pi'))} | {cell(row.get('committed_vs_piserver'))} | "
          f"{cell(row['pi_vs_piserver'])} |")
for row in res:
    for k in ("committed_vs_pi", "committed_vs_piserver", "pi_vs_piserver"):
        r = row.get(k)
        if r and not r["bytes_identical"]:
            print(f"\n{row['label']} [{k}]:")
            for d in r["diffs"][:8]:
                print("   ", json.dumps(d)[:300])
