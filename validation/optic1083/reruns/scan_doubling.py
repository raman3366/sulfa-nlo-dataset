#!/usr/bin/env python3
"""Band-scan steps of one optic nband_sum scan at static (lowest omega), 1064 and 1550 nm, from the optic_analysis.py
JSONs (optic_hse_nbs<N>_analysis.json and optic_hse_analysis.json) in one results directory.

Used for plan §7.2 (a) (reports/PLAN_2026-11-16_decisions.md, approved by Anantha 16 Nov 2026): band acceptance on
max|d| < 5 % over the last doubling; the Kleinman spread is reported as an uncertainty, not a criterion.
Conventions, as scripts/nband_scan_summary.py: max|d| is the modulus of the complex d (pm/V, calculation frame), and a
step a -> b is (max|d|_b - max|d|_a) / max|d|_b, relative to the larger nband_sum. Nothing is fitted or extrapolated.
Per component (the computed, point-group-independent d_il): |d_b - d_a| (complex) / max|d|_b, and whether Re d
changes sign. The step a -> b is printed for every pair given with --pairs (default: last doubling, and the
consecutive steps).

usage: python -I scan_doubling.py DIR --pairs 506:1012,759:1012,506:759 --json OUT > OUT.txt
"""
import argparse
import glob
import json
import os


def res(path):
    a = json.load(open(path))["results"]
    return a[0] if isinstance(a, list) else a


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dir")
    ap.add_argument("--pairs", default="")
    ap.add_argument("--json", required=True)
    A = ap.parse_args()
    runs = {}
    for f in sorted(glob.glob(os.path.join(A.dir, "optic_hse_nbs*_analysis.json")) +
                    [os.path.join(A.dir, "optic_hse_analysis.json")]):
        if os.path.exists(f):
            r = res(f)
            runs[r["optic_parameters"]["nband_sum"]] = (os.path.basename(f), r)
    ns = sorted(runs)
    sc = {runs[n][1]["optic_parameters"]["scissor"] for n in ns}
    rt = {(runs[n][1]["shg_normalisation"] or {}).get("route") for n in ns}
    assert len(sc) == 1 and len(rt) == 1, (sc, rt)
    pts = {"static": lambda c: c["static"], "1064": lambda c: c["at"]["1064"], "1550": lambda c: c["at"]["1550"]}
    comps = None
    table = {}
    for n in ns:
        c = runs[n][1]["chi2"]
        row = {}
        for p, g in pts.items():
            a = g(c)
            d = {k: complex(*v) for k, v in a["d_pm_V"].items()}
            if comps is None:
                comps = [k for k in sorted(d) if any(abs(complex(*g(runs[m][1]["chi2"])["d_pm_V"][k])) > 0 for m in ns)]
            row[p] = dict(E_eV=a["E_eV"], max_abs_d=a["max_abs_d_pm_V"], comp=a["max_abs_d_component"],
                          d={k: [d[k].real, d[k].imag] for k in comps})
        table[n] = row
    pairs = [tuple(int(x) for x in s.split(":")) for s in A.pairs.split(",") if s] or \
        [(min(ns[:-1], key=lambda m: abs(m - ns[-1] / 2)), ns[-1])] + list(zip(ns[:-1], ns[1:]))
    steps = []
    for a, b in pairs:
        st = dict(a=a, b=b, points={})
        for p in pts:
            ta, tb = table[a][p], table[b][p]
            ch = (tb["max_abs_d"] - ta["max_abs_d"]) / tb["max_abs_d"]
            cc = {}
            for k in comps:
                da, db = complex(*ta["d"][k]), complex(*tb["d"][k])
                cc[k] = dict(change_of_max_b=abs(db - da) / tb["max_abs_d"], re_a=da.real, re_b=db.real,
                             re_sign_change=(da.real * db.real < 0))
            worst = max(cc, key=lambda k: cc[k]["change_of_max_b"])
            st["points"][p] = dict(max_abs_d_a=ta["max_abs_d"], comp_a=ta["comp"], max_abs_d_b=tb["max_abs_d"],
                                   comp_b=tb["comp"], rel_change=ch, meets_5pct=abs(ch) < 0.05, components=cc,
                                   worst_component=worst, worst_component_change_of_max_b=cc[worst]["change_of_max_b"],
                                   re_sign_changes=[k for k in comps if cc[k]["re_sign_change"]])
        steps.append(st)
    sid = runs[ns[0]][1]["system"]["name"]
    print(f"{sid}: nband_sum scan steps in {A.dir} (scissor {sc.pop()} Ha; SHG route {rt.pop()}; d in pm/V, calculation "
          f"frame; max|d| = modulus of complex d; step a -> b = (max|d|_b - max|d|_a)/max|d|_b; component change = "
          f"|d_b - d_a| / max|d|_b)")
    print(f"{'nband_sum':>9} " + " ".join(f"{'max|d| ' + p:>15} {'comp':>4}" for p in pts))
    for n in ns:
        print(f"{n:>9} " + " ".join(f"{table[n][p]['max_abs_d']:>15.4f} {table[n][p]['comp']:>4}" for p in pts))
    for st in steps:
        print(f"step {st['a']} -> {st['b']}:")
        for p, v in st["points"].items():
            cl = ", ".join(f"{k} {100 * v['components'][k]['change_of_max_b']:.1f}" for k in comps)
            print(f"  {p:>6}: max|d| {v['max_abs_d_a']:.4f} ({v['comp_a']}) -> {v['max_abs_d_b']:.4f} ({v['comp_b']}) "
                  f"{100 * v['rel_change']:+.2f} % ({'meets' if v['meets_5pct'] else 'FAILS'} < 5 %); components (% of "
                  f"max|d|_b): {cl}; Re sign changes: {', '.join(v['re_sign_changes']) or 'none'}")
    json.dump(dict(system=sid, dir=A.dir, nband_sums=ns, files={n: runs[n][0] for n in ns}, components=comps,
                   table=table, steps=steps), open(A.json, "w"), indent=1)


if __name__ == "__main__":
    main()
