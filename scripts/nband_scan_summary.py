#!/usr/bin/env python3
"""Summarise the PLAN 6.3 optic nband_sum scan of one salt from the optic_analysis JSONs in
results/stage3/<ID>/<DIR>/ (optic_hse_nbs<N>_analysis.json and optic_hse_analysis.json; DIR default production).

One SHG route per scan (PLAN_2026-11-16_decisions.md §3), read from each JSON's shg_normalisation (absent in JSONs
written before 16 Nov 2026 = route R): route R = ABINIT 10.0.3 resonant-only nlinopt (anti-resonant terms missing);
route (R+AR)/2 = ABINIT >= 10.4 (10.8.3) nlinopt with the anti-resonant terms, chi(2) = (R+AR)/2 (chi_scale 0.5).
Stops when the runs mix routes (or scissors). The route is printed and written to the JSON ("shg_route").

PLAN 6.3 acceptance: max |d| at 1064 nm changes < 5 % over the last doubling of nband_sum, and the Kleinman pairs agree
within 5 % at omega -> 0 (at the largest nband_sum). "Last doubling" = the largest nband_sum against the scan value
closest to half of it. Every number printed comes from the JSONs; nothing is fitted or extrapolated.
usage: python3 scripts/nband_scan_summary.py ID [--dir DIR] [--json OUT]"""
import glob
import json
import os
import re
import sys

sid = sys.argv[1]
out = sys.argv[sys.argv.index("--json") + 1] if "--json" in sys.argv else None
DIR = sys.argv[sys.argv.index("--dir") + 1] if "--dir" in sys.argv else "production"
P = f"results/stage3/{sid}/{DIR}"


def res(path):
    a = json.load(open(path))["results"]
    return a[0] if isinstance(a, list) else a


runs = {}
for f in glob.glob(f"{P}/optic_hse_nbs*_analysis.json") + [f"{P}/optic_hse_analysis.json"]:
    if not os.path.exists(f):
        continue
    r = res(f)
    runs[r["optic_parameters"]["nband_sum"]] = (os.path.basename(f), r)
ns = sorted(runs)
sc = {runs[n][1]["optic_parameters"]["scissor"] for n in ns}
assert len(sc) == 1, f"scan runs differ in scissor: {sc}"


def shg_route(r):
    sn = r.get("shg_normalisation") or {"route": "R", "chi_scale": 1.0}
    return sn["route"], sn["chi_scale"]


rt = {shg_route(runs[n][1]) for n in ns}
if len(rt) != 1:
    sys.exit(f"nband_scan_summary: STOP, the scan mixes SHG routes {sorted(rt)}: one route per scan")
ROUTE = rt.pop()
ROUTE_TXT = ("(R+AR)/2: ABINIT >= 10.4 nlinopt with the anti-resonant terms, chi_scale %g" % ROUTE[1]
             if ROUTE[0] == "(R+AR)/2" else
             "R: ABINIT 10.0.3 resonant-only nlinopt (anti-resonant terms missing)" if ROUTE[0] == "R" else ROUTE[0])

rows = []
for n in ns:
    name, r = runs[n]
    c = r["chi2"]
    kl = [k for k in c["kleinman_lowest_omega"] if k["status"] == "ok"]
    rows.append({
        "nband_sum": n, "file": name,
        "max_abs_d_1064": c["at"]["1064"]["max_abs_d_pm_V"], "comp_1064": c["at"]["1064"]["max_abs_d_component"],
        "max_abs_d_1550": c["at"]["1550"]["max_abs_d_pm_V"],
        "delta_n_1064": r["linear"]["at"]["1064"]["delta_n"],
        "kleinman": {k["voigt"]: k["spread"] for k in kl},
        "kleinman_worst": max((k["spread"] for k in kl), default=None),
        "lowest_omega_eV": c["lowest_omega_eV"],
    })

top = ns[-1]
half = min(ns[:-1], key=lambda n: abs(n - top / 2)) if len(ns) > 1 else None
by = {r["nband_sum"]: r for r in rows}
print(f"{sid}: optic nband_sum scan in {P} (HSE scissor {sc.pop()} Ha; SHG route {ROUTE_TXT}; d in pm/V, "
      f"calculation frame; modulus of complex d)")
print(f"{'nband_sum':>9} {'max|d|1064':>11} {'comp':>5} {'max|d|1550':>11} {'dn1064':>8} {'Kleinman spreads at lowest omega (%)'}")
for r in rows:
    k = ", ".join(f"{v} {100 * s:.1f}" for v, s in r["kleinman"].items())
    print(f"{r['nband_sum']:>9} {r['max_abs_d_1064']:>11.4f} {r['comp_1064']:>5} {r['max_abs_d_1550']:>11.4f} "
          f"{r['delta_n_1064']:>8.5f} {k}")
verdict = {}
if half:
    a, b = by[half], by[top]
    ch = (b["max_abs_d_1064"] - a["max_abs_d_1064"]) / b["max_abs_d_1064"]
    chn = (b["delta_n_1064"] - a["delta_n_1064"]) / b["delta_n_1064"]
    worst = b["kleinman_worst"]
    verdict = {"last_doubling": [half, top], "rel_change_max_abs_d_1064": ch, "rel_change_delta_n_1064": chn,
               "max_d_criterion_5pct": abs(ch) < 0.05, "kleinman_worst_at_top": worst,
               "kleinman_criterion_5pct": worst is not None and worst < 0.05}
    print(f"last doubling {half} -> {top}: max|d|(1064) changes {100 * ch:+.2f} % ({'meets' if abs(ch) < 0.05 else 'FAILS'} "
          f"< 5 %); Delta n(1064) {100 * chn:+.2f} %")
    print(f"Kleinman at nband_sum {top}: worst spread {100 * worst:.1f} % ({'meets' if worst < 0.05 else 'FAILS'} < 5 %)")
if out:
    json.dump({"system": sid, "dir": P, "shg_route": {"route": ROUTE[0], "chi_scale": ROUTE[1], "text": ROUTE_TXT},
               "runs": rows, "verdict": verdict}, open(out, "w"), indent=1)
