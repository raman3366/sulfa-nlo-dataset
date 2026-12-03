"""usage: python -I jsondiff.py A.json B.json  -> every differing leaf (numbers with relative difference)"""
import json, sys
def walk(a, b, p, out):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b: out.append((p + "/" + k, "missing in one", "", ""))
            else: walk(a[k], b[k], p + "/" + k, out)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b): out.append((p, f"len {len(a)} vs {len(b)}", "", ""))
        for i, (x, y) in enumerate(zip(a, b)): walk(x, y, f"{p}[{i}]", out)
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and a != b:
        out.append((p, f"rel {abs(a-b)/max(abs(a),abs(b)):.2e}", a, b))
    elif a != b:
        out.append((p, "value", str(a)[:120], str(b)[:120]))
    return out
for d in walk(json.load(open(sys.argv[1])), json.load(open(sys.argv[2])), "", []):
    print(*d, sep=" | ")
