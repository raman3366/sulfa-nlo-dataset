#!/usr/bin/env python3
"""SA_ClO4 A8 band trend 1012 / 1518 / 2024 (hse, NC scissor 0.0440294 Ha, D2-A2 EVKs): is the 1518 value inside the
closed range [min(v1012, v2024), max(v1012, v2024)] for every reported quantity?

Why: validation/optic1083/a8/DECISION_SHG_REPORTING.md (Anantha 25 Nov 2026, option A). hse nbs1518 is reported as the
trend at 1012 / 1518 / 2024; it does not change the stated band uncertainty (~19 %). Reporting trigger, fixed before
wave 2's results: "If max|d| at 1518 falls outside the range between the 1012 and 2024 values at any point, Anantha is
told before the go/no-go table is finished." This script evaluates that trigger and, for information, the same range
test on every other quantity of the wave-1 analysis. It changes no criterion and decides nothing else.

Quantities (all read from the scripts/optic_analysis.py JSONs, nothing recomputed or fitted):
  SHG, at static (lowest omega 0.008163 eV), 1550 nm and 1064 nm (the plan 7.2 (a) points of W1_RESULT.md):
    max|d|  modulus of the complex d (pm/V, calculation frame)          -> the TRIGGER (DECISION_SHG_REPORTING.md)
    Re d_il of each computed component (point group 2: d14 d16 d21 d22 d23 d25 d34 d36)   -> information
  Linear, at 1064, 532 and 546 nm and the lowest omega (eps_inf; the points optic_analysis.py evaluates; it has no
  linear 1550 nm point, so n and Delta n at 1550 nm are N/A):
    Delta n and the three principal n (sorted)                                            -> information
A value is INSIDE when min(v1012, v2024) <= v1518 <= max(v1012, v2024) (no tolerance). For a value outside, the
distance beyond the nearer end is printed as % of |v2024|; t = (v1518 - v1012) / (v2024 - v1012) is printed for
every value (t in [0, 1] = inside).

Checks before anything is compared (STOP, exit 2, no verdict): the three JSONs are SA_ClO4, nband_sum 1012 / 1518 /
2024 as named, the same optic parameters apart from nband_sum (scissor, broadening, domega, maxomega, tolerance,
do_antiresonant), the same SHG route, point group, frame source and computed components; every value used is finite.

usage: python3 -I trend_1518.py --j1012 A.json --j1518 B.json --j2024 C.json --json OUT.json [> OUT.txt]
last line: TREND_1518 trigger INSIDE|OUTSIDE; all quantities INSIDE|OUTSIDE (k of n outside)
exit 0 with a verdict (INSIDE or OUTSIDE), 2 on STOP
"""
import argparse
import hashlib
import json
import math
import sys

SHG_POINTS = (("static", None), ("1550", "1550"), ("1064", "1064"))
LIN_POINTS = ("1064", "532", "546", "lowest_omega")
SAME_PARAMS = ("scissor", "broadening", "domega", "maxomega", "tolerance", "do_antiresonant")


def stop(msg):
    print(f"STOP trend_1518: {msg}")
    sys.exit(2)


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def load(path, nb):
    try:
        a = json.load(open(path))["results"]
    except (OSError, ValueError, KeyError) as e:
        stop(f"{path}: cannot read an optic_analysis.py result ({type(e).__name__}: {e})")
    r = a[0] if isinstance(a, list) else a
    if r.get("system", {}).get("name") != "SA_ClO4":
        stop(f"{path}: system {r.get('system', {}).get('name')!r}, not SA_ClO4")
    if r["optic_parameters"].get("nband_sum") != nb:
        stop(f"{path}: nband_sum {r['optic_parameters'].get('nband_sum')} given as the {nb} point")
    return r


def finite(x, what):
    if not isinstance(x, (int, float)) or isinstance(x, bool) or not math.isfinite(x):
        stop(f"{what}: value {x!r} is not a finite number")
    return float(x)


def shg_point(r, key):
    return r["chi2"]["static"] if key is None else r["chi2"]["at"][key]


def collect(r, label, comps):
    """{quantity name: (value, kind)}; kind 'trigger' or 'info'"""
    out = {}
    for p, key in SHG_POINTS:
        a = shg_point(r, key)
        out[f"max|d| {p}"] = (finite(a["max_abs_d_pm_V"], f"{label} max|d| {p}"), "trigger")
        for c in comps:
            re_d, im_d = a["d_pm_V"][c]
            out[f"Re {c} {p}"] = (finite(re_d, f"{label} Re {c} {p}"), "info")
            finite(im_d, f"{label} Im {c} {p}")
    for p in LIN_POINTS:
        if p not in r["linear"]["at"]:
            continue
        a = r["linear"]["at"][p]
        out[f"Delta n {p}"] = (finite(a["delta_n"], f"{label} Delta n {p}"), "info")
        for i, n in enumerate(sorted(a["n_principal"]), 1):
            out[f"n{i} {p}"] = (finite(n, f"{label} n{i} {p}"), "info")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--j1012", required=True)
    ap.add_argument("--j1518", required=True)
    ap.add_argument("--j2024", required=True)
    ap.add_argument("--json", required=True)
    A = ap.parse_args()
    paths = {1012: A.j1012, 1518: A.j1518, 2024: A.j2024}
    R = {nb: load(p, nb) for nb, p in paths.items()}
    ref = R[2024]
    try:    # a missing entry (point, component, key) is a STOP (exit 2), not a traceback (VERIFY 26 Nov)
        for nb, r in R.items():
            for k in SAME_PARAMS:
                if r["optic_parameters"].get(k) != ref["optic_parameters"].get(k):
                    stop(f"nbs{nb}: optic parameter {k} {r['optic_parameters'].get(k)!r} != nbs2024 "
                         f"{ref['optic_parameters'].get(k)!r}")
            for what, get in (("SHG route", lambda x: (x.get("shg_normalisation") or {}).get("route")),
                              ("point group", lambda x: x["symmetry"]["pointgroup"]),
                              ("frame source", lambda x: x["frame"]["source"]),
                              ("computed chi2 components", lambda x: sorted(x["chi2"]["computed"])),
                              ("computed linear components", lambda x: sorted(x["linear"]["computed"]))):
                if get(r) != get(ref):
                    stop(f"nbs{nb}: {what} {get(r)!r} != nbs2024 {get(ref)!r}")
        # the d_il that are not zero by symmetry: nonzero in any file at any point (as reruns/scan_doubling.py)
        comps = sorted(c for c in shg_point(ref, None)["d_pm_V"]
                       if any(abs(complex(*shg_point(r, k)["d_pm_V"][c])) > 0 for r in R.values() for _, k in SHG_POINTS))
        Q = {nb: collect(r, f"nbs{nb}", comps) for nb, r in R.items()}
    except (KeyError, IndexError, TypeError) as e:
        stop(f"an analysis JSON lacks an expected entry ({type(e).__name__}: {e})")
    allq = set().union(*(set(q) for q in Q.values()))
    if any(set(q) != allq for q in Q.values()):
        stop("quantity sets differ: " + "; ".join(f"nbs{nb} lacks {sorted(allq - set(q))}"
                                                  for nb, q in Q.items() if set(q) != allq))
    for p in ("1064", "532", "lowest_omega"):
        if f"Delta n {p}" not in Q[2024]:
            stop(f"linear point {p} missing from the analysis JSONs")
    rows = []
    for name in Q[2024]:
        a, b, c = Q[1012][name][0], Q[1518][name][0], Q[2024][name][0]
        lo, hi = min(a, c), max(a, c)
        inside = lo <= b <= hi
        beyond = 0.0 if inside else (lo - b if b < lo else b - hi)
        rows.append(dict(quantity=name, kind=Q[2024][name][1], v1012=a, v1518=b, v2024=c, lo=lo, hi=hi,
                         inside=inside, beyond=beyond,
                         beyond_pct_of_2024=(100 * beyond / abs(c)) if c else None,
                         t=((b - a) / (c - a)) if c != a else None))
    trig = [x for x in rows if x["kind"] == "trigger"]
    trig_in = all(x["inside"] for x in trig)
    n_out = sum(not x["inside"] for x in rows)
    sc = ref["optic_parameters"]["scissor"]
    print(f"SA_ClO4 A8 band trend 1012 / 1518 / 2024 (hse, scissor {sc} Ha, SHG route "
          f"{ref['shg_normalisation']['route']}; d in pm/V, calculation frame x||a, y||b, z = x cross y, point group "
          f"{ref['symmetry']['pointgroup']}); INSIDE = min(1012, 2024) <= 1518 <= max(1012, 2024)")
    for nb, p in paths.items():
        gate = (R[nb].get("nan_gate") or {}).get("status", "not recorded (optic_analysis.py before f0726aba)")
        print(f"  nbs{nb}: {p} (md5 {md5(p)}; nan_gate {gate})")
    print(f"{'quantity':<22} {'1012':>11} {'1518':>11} {'2024':>11}  {'t':>7}  verdict")
    for kind, title in (("trigger", "TRIGGER (DECISION_SHG_REPORTING.md): max|d| at static, 1550 nm, 1064 nm"),
                        ("info", "information: Re d_il, Delta n and principal n (n at 1550 nm: N/A, not evaluated "
                                 "by optic_analysis.py)")):
        print(f"-- {title}")
        for x in rows:
            if x["kind"] != kind:
                continue
            t = f"{x['t']:7.3f}" if x["t"] is not None else "    n/a"
            v = "INSIDE" if x["inside"] else (f"OUTSIDE by {x['beyond']:.3g} ({x['beyond_pct_of_2024']:.2f} % of "
                                               f"|v2024|)" if x["beyond_pct_of_2024"] is not None else
                                               f"OUTSIDE by {x['beyond']:.3g}")
            print(f"{x['quantity']:<22} {x['v1012']:11.5f} {x['v1518']:11.5f} {x['v2024']:11.5f}  {t}  {v}")
    out = dict(what="SA_ClO4 A8 band trend 1012/1518/2024: 1518 inside [min, max] of 1012 and 2024",
               decision="validation/optic1083/a8/DECISION_SHG_REPORTING.md (option A; reporting trigger only)",
               inputs={str(nb): dict(path=p, md5=md5(p), nan_gate=(R[nb].get("nan_gate") or {}).get("status"))
                       for nb, p in paths.items()},
               scissor_Ha=sc, route=ref["shg_normalisation"]["route"], components=comps, rows=rows,
               trigger=dict(quantities=[x["quantity"] for x in trig], inside=trig_in,
                            outside=[x["quantity"] for x in trig if not x["inside"]]),
               all_quantities=dict(n=len(rows), n_outside=n_out, inside=n_out == 0,
                                   outside=[x["quantity"] for x in rows if not x["inside"]]),
               linear_1550nm="N/A: optic_analysis.py evaluates n at 1064, 532, 546 nm and the lowest omega only")
    json.dump(out, open(A.json, "w"), indent=1)
    if not trig_in:
        print("REPORT TO ANANTHA before the go/no-go table is finished (DECISION_SHG_REPORTING.md): max|d| at 1518 is "
              "outside the 1012-2024 range at " + ", ".join(x["quantity"][7:] for x in trig if not x["inside"]))
    print(f"TREND_1518 trigger {'INSIDE' if trig_in else 'OUTSIDE'}; all quantities "
          f"{'INSIDE' if n_out == 0 else 'OUTSIDE'} ({n_out} of {len(rows)} outside)")


if __name__ == "__main__":
    main()
