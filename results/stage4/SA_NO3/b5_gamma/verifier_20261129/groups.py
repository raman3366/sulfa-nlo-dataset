#!/usr/bin/env python3
"""Own Z* group means by bonding role (minimum-image connectivity). indep_groups.py NPZ"""
import itertools
import sys

import numpy as np

BOHR_A = 0.529177210903
d = np.load(sys.argv[1])
Z, tau, A, spec = d['Z'], d['tau'] * BOHR_A, d['A'] * BOHR_A, list(d['spec'])
spec = [s.strip() for s in spec]
nat = len(spec)
imgs = [A @ np.array(v) for v in itertools.product((-1, 0, 1), repeat=3)]


def dist(i, j):
    return min(np.linalg.norm(tau[j] + g - tau[i]) for g in imgs)


D = np.array([[dist(i, j) if i != j else 9e9 for j in range(nat)] for i in range(nat)])


def bonded(i, j):
    a, b = spec[i], spec[j]
    if 'H' in (a, b):
        return D[i, j] < (1.25 if a != b else 0.0)
    return D[i, j] < 1.95


nb = [[j for j in range(nat) if bonded(i, j)] for i in range(nat)]
role = []
for i in range(nat):
    s = spec[i]
    ns = sorted(spec[j] for j in nb[i])
    if s == 'H':
        h = nb[i][0]
        role.append('H on %s[%s]' % (spec[h], ','.join(sorted(spec[j] for j in nb[h]))))
    else:
        role.append('%s[%s]' % (s, ','.join(ns)))
groups = {}
for i, r in enumerate(role):
    groups.setdefault(r, []).append(i)
print('frame: a1..a3 (A, columns of A as rows):')
print(np.round(A.T, 5))
for r, idx in sorted(groups.items()):
    diag = np.mean([np.diag(Z[i]) for i in idx], axis=0)
    iso = np.mean([np.trace(Z[i]) / 3 for i in idx])
    print('%-22s n=%2d atoms(1-based)=%s  xx/yy/zz = %.5f/%.5f/%.5f  iso %.5f' % (r, len(idx), [i + 1 for i in idx][:6], *diag, iso))
# C ring mean
ic = [i for i in range(nat) if spec[i] == 'C']
print('C all n=%d mean diag %.5f/%.5f/%.5f' % (len(ic), *np.mean([np.diag(Z[i]) for i in ic], axis=0)))
# H-bond geometry: for every H, nearest acceptor (N/O) other than donor
for i in range(nat):
    if spec[i] != 'H':
        continue
    h = nb[i][0]
    acc = [j for j in range(nat) if spec[j] in ('O', 'N') and j != h]
    j = min(acc, key=lambda j: D[i, j])
    if D[i, j] < 2.0:
        u = None
        # Z* along D-H bond: e^T Z e with e unit vector D->H (min image)
        g = min(imgs, key=lambda g: np.linalg.norm(tau[i] - (tau[h] + g)))
        e = tau[i] - (tau[h] + g)
        e /= np.linalg.norm(e)
        print('H%d (%s) d(D-H) %.4f  H...%s%d %.4f  D...A %.4f  Z along D-H %.5f' % (i + 1, role[i], D[i, h], spec[j], j + 1, D[i, j], D[h, j], e @ Z[i] @ e))
