#!/usr/bin/env python3
"""Diagnostic for the static (R+AR) - 2R check of the 10.8.3 optic reruns (16 Nov 2026; follows RERUN_CHECKS.md).

Question: is the (R+AR) - 2R difference at the first text-grid point (0.008163 eV) a defect of the AR term, or
the part of R that is odd in omega, which R+AR cancels by construction?

Background: ABINIT's antiresonant SHG terms are the resonant ones with omega -> -omega, complex conjugated, so
Re(R+AR)(w) = Re R(w) + Re R(-w), the even part of Re R doubled. If that holds:
  (a) at w = 0 exactly (OPTIC.nc wmesh index 0, when wmesh[0] == 0), Re(R+AR) = 2 Re R;
  (b) Re(R+AR) has no linear term in w: fitting c0 + c1 w + c2 w^2 over the first NFIT positive grid points gives
      c1(R+AR) ~ 0 compared with 2 c1(R);
  (c) Re[(R+AR) - 2R](w1) = -2 c1(R) w1 + O(w^3): the ratio actual / predicted -> 1.
A defect of the AR term would show up as a nonzero intercept in (a), not as a linear-in-w difference.
Also reported: (d) how far the (R+AR)/2 value at w1 (the "static" point of optic_analysis.py) is from its w = 0 value,
in % of max|R+AR| at w1: the even part changes only at O(w^2).
Everything is in units of max|2 Re R| at w1, as in the plan check. Reads only; prints a table, writes --json.

usage (msi py env: numpy + h5py):  python -I static_odd_part.py LABEL=OPTIC.nc [...] --nfit 5 --json OUT
"""
import argparse
import json

import h5py
import numpy as np


def read(path):
    with h5py.File(path, "r") as f:
        g = lambda k: f[k][()][0, :, :, 0] + 1j * f[k][()][0, :, :, 1]  # noqa: E731
        return [int(x) for x in f["shg_components"][()]], f["wmesh"][()], g("shg_chi2tot"), g("shg_chi2full")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="+", help="LABEL=path/to/<stem>_OPTIC.nc")
    ap.add_argument("--nfit", type=int, default=5, help="positive grid points used in the quadratic fits")
    ap.add_argument("--json")
    a = ap.parse_args()
    out = {}
    for spec in a.runs:
        label, path = spec.split("=", 1)
        comps, w, R, F = read(path)
        R, F = R.real, F.real
        big = float(np.abs(2 * R[:, 1]).max())
        sl = slice(1, 1 + a.nfit)
        rows = []
        for i, c in enumerate(comps):
            cR = np.polyfit(w[sl], R[i, sl], 2)[::-1]          # c0, c1, c2
            cF = np.polyfit(w[sl], F[i, sl], 2)[::-1]
            d1 = F[i, 1] - 2 * R[i, 1]
            pred = -2 * cR[1] * w[1]
            rows.append(dict(
                comp=c,
                at_w1_pct=100 * d1 / big,                                   # the plan check (signed)
                at_w0_pct=(100 * (F[i, 0] - 2 * R[i, 0]) / big) if w[0] == 0 else None,
                intercept_pct=100 * (cF[0] - 2 * cR[0]) / big,              # fitted w -> 0 limit
                linear_FvsR=float(cF[1] / (2 * cR[1])) if cR[1] != 0 else None,  # (b): ~0 if even
                actual_over_pred=float(d1 / pred) if pred != 0 else None,   # (c): ~1 if odd part of R
                full_w1_vs_w0_pct=(100 * (F[i, 1] - F[i, 0]) / float(np.abs(F[:, 1]).max())) if w[0] == 0 else None))
        out[label] = dict(path=path, w0=float(w[0]), w1=float(w[1]), max_abs_2R_w1=big, nfit=a.nfit, components=rows)
        print(f"\n{label}: wmesh[0] = {w[0]:.6f} eV, w1 = {w[1]:.6f} eV, max|2R| = {big:.4e}, fit over {a.nfit} points")
        print(f"{'comp':>5} {'w1 %':>8} {'w=0 %':>9} {'fit w->0 %':>11} {'c1(F)/2c1(R)':>13} {'actual/pred':>12}"
              f" {'(R+AR) w1-w0 %':>15}")
        for r in rows:
            w0 = "n/a" if r["at_w0_pct"] is None else f"{r['at_w0_pct']:+.4f}"
            lf = "n/a" if r["linear_FvsR"] is None else f"{r['linear_FvsR']:+.4f}"
            ap_ = "n/a" if r["actual_over_pred"] is None else f"{r['actual_over_pred']:.4f}"
            ev = "n/a" if r["full_w1_vs_w0_pct"] is None else f"{r['full_w1_vs_w0_pct']:+.4f}"
            print(f"{r['comp']:>5} {r['at_w1_pct']:+8.4f} {w0:>9} {r['intercept_pct']:+11.4f} {lf:>13} {ap_:>12} {ev:>15}")
    if a.json:
        with open(a.json, "w") as f:
            json.dump(out, f, indent=1)
            f.write("\n")


if __name__ == "__main__":
    main()
