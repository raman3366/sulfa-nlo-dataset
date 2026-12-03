#!/usr/bin/env python3
"""Whole-spectrum difference of two chi(2) outputs (column 3, pm/V) for one component:
max |a-b| / max |b| over the energy grid, for Re and Im, and the same below a given energy.
usage: python3 spectrum_diff.py A_ChiTotRe B_ChiTotRe [EMAX_eV]   (the Im files are found by replacing Re by Im)"""
import sys
def load(p): return [[float(x) for x in l.split()] for l in open(p) if l.strip() and not l.lstrip().startswith('#')]
a, b = sys.argv[1], sys.argv[2]; emax = float(sys.argv[3]) if len(sys.argv) > 3 else 1e9
for part, (pa, pb) in (('Re', (a, b)), ('Im', (a.replace('TotRe', 'TotIm'), b.replace('TotRe', 'TotIm')))):
    A, B = load(pa), load(pb)
    assert len(A) == len(B) and all(abs(x[0] - y[0]) < 1e-5 for x, y in zip(A, B))
    sel = [(x[2], y[2]) for x, y in zip(A, B) if x[0] <= emax]
    m = max(abs(y) for _, y in sel); d = max(abs(x - y) for x, y in sel)
    print('%s: max|diff| %.3e pm/V, max|ref| %.3e pm/V, ratio %.2e (E <= %g eV, %d points)' % (part, d, m, d / m, emax, len(sel)))
