#!/usr/bin/env python3
"""frame_scan_check.py -- verifier's information check (3 Dec 2026), post-processing only, not a row generator.

Question: can ANY change of Cartesian frame (rotation, axis senses, absolute structure) of our SA_NO3 production
tensor (Re d at 1064 nm, optic_hse_analysis.json md5 81730d4e) reproduce Zhang et al.'s printed d11 = -1.87 pm/V
(summary.csv L1082), without assuming anything about Kleinman symmetry of their tensor?
In any frame, d11' = d'_xxx = sum_abc d_abc n_a n_b n_c with n the new x axis, so |d11'| <= max_n |d_par(n)|, which
involves only the fully symmetric part of d. Also scans rotations about b (y) for the best match of all six printed
components (first members 111, 122, 133, 113, 223, 333), with and without one free uniform factor.
Usage: python3 -I frame_scan_check.py --root REPO_OR_MIRROR --out out.json
"""
import argparse
import csv
import hashlib
import itertools
import json
import math
import os

ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True)
ap.add_argument("--out", required=True)
A = ap.parse_args()
F = "results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json"
assert hashlib.md5(open(os.path.join(A.root, F), "rb").read()).hexdigest() == "81730d4eb02993f24fc9bddac0eae84f"
raw = open(os.path.join(A.root, "results/summary.csv"), "rb").read().splitlines(keepends=True)
assert hashlib.md5(b"".join(raw[:1099])).hexdigest() == "e9da6ff2addd8b5ff142fc9621ddac94"
row = lambda n: next(csv.reader([raw[n - 1].decode().rstrip("\r\n")]))
Z = {c: float(row(n)[2]) for c, n in (("d11", 1082), ("d12", 1083), ("d13", 1084), ("d15", 1085), ("d24", 1086),
                                      ("d33", 1087))}
dv = {c: v[0] for c, v in json.load(open(os.path.join(A.root, F)))["results"][0]["chi2"]["at"]["1064"]["d_pm_V"].items()
      if v[0] != 0.0}
VO = {"1": (0, 0), "2": (1, 1), "3": (2, 2), "4": (1, 2), "5": (0, 2), "6": (0, 1)}
d = [[[0.0] * 3 for _ in range(3)] for _ in range(3)]
for c, v in dv.items():
    i = int(c[1]) - 1
    j, k = VO[c[2]]
    d[i][j][k] = d[i][k][j] = v
I3 = list(itertools.product(range(3), repeat=3))


def dpar(n):
    return sum(d[a][b][c] * n[a] * n[b] * n[c] for a, b, c in I3)


# max over the sphere: Fibonacci 200k + local refinement
best = (0.0, None)
N = 200000
ga = math.pi * (3 - math.sqrt(5))
for m in range(N):
    z = 1 - 2 * (m + 0.5) / N
    r = math.sqrt(1 - z * z)
    n = (r * math.cos(ga * m), r * math.sin(ga * m), z)
    v = abs(dpar(n))
    if v > best[0]:
        best = (v, n)
v0, n0 = best
step = 0.01
th, ph = math.acos(n0[2]), math.atan2(n0[1], n0[0])
for _ in range(60):
    imp = False
    for dt, dp in ((step, 0), (-step, 0), (0, step), (0, -step)):
        t2, p2 = th + dt, ph + dp
        n = (math.sin(t2) * math.cos(p2), math.sin(t2) * math.sin(p2), math.cos(t2))
        v = abs(dpar(n))
        if v > v0:
            v0, th, ph, imp = v, t2, p2, True
    if not imp:
        step /= 2
nmax = (math.sin(th) * math.cos(ph), math.sin(th) * math.sin(ph), math.cos(th))


def rot_first_members(phi, flipx):
    c, s = math.cos(phi), math.sin(phi)
    R = [[c, 0, s], [0, 1, 0], [-s, 0, c]]
    if flipx:
        R = [[-x for x in R[0]], R[1], R[2]]
    dp = lambda i, j, k: sum(R[i][a] * R[j][b] * R[k][cc] * d[a][b][cc] for a, b, cc in I3)
    return {"d11": dp(0, 0, 0), "d12": dp(0, 1, 1), "d13": dp(0, 2, 2), "d15": dp(0, 0, 2), "d24": dp(1, 1, 2),
            "d33": dp(2, 2, 2)}


scan = []
for flipx in (False, True):
    for m in range(3600):
        phi = 2 * math.pi * m / 3600
        f = rot_first_members(phi, flipx)
        dmax = max(abs(f[c] - Z[c]) for c in Z)
        # best uniform factor (least squares) and its max deviation
        sxx = sum(f[c] ** 2 for c in Z)
        s = sum(f[c] * Z[c] for c in Z) / sxx
        dmax_s = max(abs(s * f[c] - Z[c]) for c in Z)
        scan.append((dmax, phi, flipx, s, dmax_s))
b0 = min(scan, key=lambda x: x[0])
b1 = min(scan, key=lambda x: x[4])
inplane = max(abs(dpar((math.cos(p), 0.0, math.sin(p)))) for p in [2 * math.pi * m / 36000 for m in range(36000)])
out = {"max_abs_d_par_sphere_pm_V": v0, "direction": nmax, "max_abs_d_par_ac_plane_pm_V": inplane,
       "zhang_abs_d11": abs(Z["d11"]),
       "best_rotation_about_b_no_scale": {"max_abs_dev_pm_V": b0[0], "phi_deg": math.degrees(b0[1]), "flip_x": b0[2]},
       "best_rotation_about_b_with_uniform_factor": {"max_abs_dev_pm_V": b1[4], "phi_deg": math.degrees(b1[1]),
                                                     "flip_x": b1[2], "factor": b1[3]}}
json.dump(out, open(A.out, "w"), indent=1)
print(json.dumps(out, indent=1))
