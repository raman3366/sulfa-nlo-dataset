#!/usr/bin/env python3
"""cmp_json.py -- item 3.6 step C.1 helper: compare two JSON files value by value (reproduction checks of the C.1
pipeline against archived production outputs). Standard library only.

Every leaf is compared: numbers by |a - b| (and the relative value |a - b| / max(|b|, 1e-300)), everything else by
equality. Keys named with --ignore (at any depth) are skipped and listed; keys present on one side only are listed.
Exit 0 and last line 'CMP_JSON IDENTICAL' when every compared leaf is equal (numbers bitwise equal), 'CMP_JSON
WITHIN <tol>' when every number difference is <= --tol relative or <= --atol absolute (for values near 0, e.g.
residuals ~1e-17) and nothing else differs, else exit 1 and 'CMP_JSON DIFFERENT'.

usage: python -I cmp_json.py NEW.json REF.json [--ignore KEY ...] [--tol 0] [--atol 0] --out OUT.json
"""
import argparse
import json
import math


def walk(a, b, path, ign, out, atol=0.0):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            p = f"{path}/{k}"
            if k in ign:
                out["ignored"].append(p)
                continue
            if k not in a or k not in b:
                out["one_side"].append(p + (" (new only)" if k in a else " (ref only)"))
                continue
            walk(a[k], b[k], p, ign, out, atol)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out["other_diff"].append(f"{path}: list length {len(a)} vs {len(b)}")
            return
        for i, (x, y) in enumerate(zip(a, b)):
            walk(x, y, f"{path}[{i}]", ign, out, atol)
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool) and not isinstance(b, bool):
        out["n_numbers"] += 1
        if a != b:
            if isinstance(a, float) and isinstance(b, float) and math.isnan(a) and math.isnan(b):
                return
            d = abs(a - b)
            r = d / max(abs(b), 1e-300)
            out["n_number_diff"] += 1
            out["max_abs"] = max(out["max_abs"], d)
            if d > atol and r > out["max_rel_beyond_atol"]:
                out["max_rel_beyond_atol"], out["max_rel_beyond_atol_at"] = r, path
            if r > out["max_rel"]:
                out["max_rel"], out["max_rel_at"], out["max_abs_at_max_rel"] = r, path, d
    else:
        out["n_other"] += 1
        if a != b:
            out["other_diff"].append(f"{path}: {str(a)[:120]!r} vs {str(b)[:120]!r}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("new")
    ap.add_argument("ref")
    ap.add_argument("--ignore", nargs="*", default=[])
    ap.add_argument("--tol", type=float, default=0.0)
    ap.add_argument("--atol", type=float, default=0.0)
    ap.add_argument("--out", required=True)
    A = ap.parse_args()
    out = dict(new=A.new, ref=A.ref, ignore=A.ignore, tol=A.tol, atol=A.atol, ignored=[], one_side=[], other_diff=[],
               n_numbers=0, n_number_diff=0, n_other=0, max_rel=0.0, max_rel_at=None, max_abs_at_max_rel=None,
               max_abs=0.0, max_rel_beyond_atol=0.0, max_rel_beyond_atol_at=None)
    walk(json.load(open(A.new)), json.load(open(A.ref)), "", set(A.ignore), out, A.atol)
    clean = not out["one_side"] and not out["other_diff"]
    if clean and out["n_number_diff"] == 0:
        out["verdict"] = "IDENTICAL"
    elif clean and out["max_rel_beyond_atol"] <= A.tol:
        out["verdict"] = f"WITHIN rel {A.tol:g} / abs {A.atol:g}"
    else:
        out["verdict"] = "DIFFERENT"
    json.dump(out, open(A.out, "w"), indent=1)
    print(f"{A.new} vs {A.ref}: {out['n_numbers']} numbers ({out['n_number_diff']} differ, max rel {out['max_rel']:.3e} at "
          f"{out['max_rel_at']}, max abs {out['max_abs']:.3e}, max rel beyond atol {out['max_rel_beyond_atol']:.3e}), {out['n_other']} other leaves ({len(out['other_diff'])} differ), one side only "
          f"{len(out['one_side'])}, ignored {len(out['ignored'])}: {out['one_side'][:6]} {out['other_diff'][:6]}")
    print(f"CMP_JSON {out['verdict']}")
    raise SystemExit(0 if out["verdict"] != "DIFFERENT" else 1)


if __name__ == "__main__":
    main()
