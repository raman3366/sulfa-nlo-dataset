#!/usr/bin/env python3
"""(i) six orderings of distinct (a,b,c) in the 13/105 cross term (builder reading, = Cheng Eq. 11 for mm2); (ii) the
three cyclic terms of Cheng Eq. 10 as printed. Is the coefficient set printed as the Kurtz-Perry average (Cheng et al., arXiv:1803.00748 SI Eq. 10, as recorded in
analysis/s2_20261203/derived3/lit_anchor.json) a combination a <d_par^2> + b <d_perp^2> on Kleinman-symmetric tensors?
Tests random Kleinman-symmetric tensors in random frames. Exact averages from the isotropic 6th/4th-rank tensors.
Also reproduces the builder's mm2 Eq. (11) reading (26/105 cross term). numpy only; seeded."""
import itertools, json, sys
import numpy as np

D3 = np.eye(3)
def pairings(idx):
    if not idx:
        yield []; return
    a = idx[0]
    for t in range(1, len(idx)):
        rest = idx[1:t] + idx[t + 1:]
        for pr in pairings(rest):
            yield [(a, idx[t])] + pr
def iso(n):
    T = np.zeros((3,) * n); L = "abcdef"[:n]
    for pr in pairings(list(range(n))):
        T += np.einsum(",".join(L[a] + L[b] for a, b in pr) + "->" + L, *([D3] * (n // 2)))
    return T
I6 = iso(6) / 105; I4 = iso(4) / 15
par = lambda d: float(np.einsum("abc,def,abcdef->", d, d, I6))
P2 = lambda d: float(np.einsum("iab,icd,abcd->", d, d, I4))
perp = lambda d: (P2(d) - par(d)) / 2
def ksym(d):
    return sum(np.transpose(d, p) for p in itertools.permutations(range(3))) / 6
def kp(d, six=True):
    D = ksym(d)
    s = 19 / 105 * sum(D[a, a, a] ** 2 for a in range(3))
    s += 13 / 105 * sum(D[a, a, a] * D[a, b, b] for a in range(3) for b in range(3) if a != b)
    s += 44 / 105 * sum(D[a, a, b] ** 2 for a in range(3) for b in range(3) if a != b)
    trip = list(itertools.permutations(range(3))) if six else [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
    s += 13 / 105 * sum(D[a, a, b] * D[b, c, c] for a, b, c in trip)
    s += 5 / 7 * D[0, 1, 2] ** 2
    return s
def rot(rng):
    q, r = np.linalg.qr(rng.normal(size=(3, 3)))
    return q * np.sign(np.diag(r))
rng = np.random.default_rng(7)
a, b = 11 / 12, 7 / 4
worst = 0.0; worst_rot = 0.0; worst_c = 0.0; worst_c_rot = 0.0
for _ in range(200):
    d = ksym(rng.normal(size=(3, 3, 3)))
    k0 = kp(d)
    worst = max(worst, abs(k0 - (a * par(d) + b * perp(d))) / abs(k0))
    Q = rot(rng)
    dr = np.einsum("ia,jb,kc,abc->ijk", Q, Q, Q, d)
    worst_rot = max(worst_rot, abs(kp(dr) - k0) / abs(k0))
    c0 = kp(d, False)
    worst_c = max(worst_c, abs(c0 - (a * par(d) + b * perp(d))) / abs(c0))
    worst_c_rot = max(worst_c_rot, abs(kp(dr, False) - c0) / abs(c0))
# mm2 Eq. (11) reading check
d = np.zeros((3, 3, 3)); d333, d311, d322 = 0.7, -0.3, 0.45
d[2, 2, 2] = d333
for p in set(itertools.permutations((2, 0, 0))): d[p] = d311
for p in set(itertools.permutations((2, 1, 1))): d[p] = d322
eq11 = 19/105*d333**2 + 13/105*(d333*d311 + d333*d322) + 44/105*(d311**2 + d322**2) + 26/105*d311*d322
out = dict(a=a, b=b, six_orderings_max_rel_residual_random_kleinman=worst, six_orderings_max_rel_change_under_rotation=worst_rot,
           cyclic_max_rel_residual_random_kleinman=worst_c, cyclic_max_rel_change_under_rotation=worst_c_rot,
           mm2_eq11_vs_general=abs(kp(d) - eq11), lone_d33=dict(par=par(np.eye(3)[:, None, None] * 0 + 0) if False else None))
t = np.zeros((3, 3, 3)); t[2, 2, 2] = 1
out["lone_d333_x105"] = dict(par=105 * par(t), perp=105 * perp(t), kp=105 * kp(t), combo=105 * (a * par(t) + b * perp(t)))
del out["lone_d33"]
print(json.dumps(out, indent=1))
