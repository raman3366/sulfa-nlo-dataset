#!/usr/bin/env python3
"""Re chi(2) with / without anti-resonant terms vs photon energy (fundamental), one component:
usage: python3 factor_curve.py RES_ChiSHGTotRe(AR=T) FULL_ChiSHGTotRe(AR=F) [E1 E2 ...]"""
import sys
def load(p): return [[float(x) for x in l.split()] for l in open(p) if l.strip() and not l.lstrip().startswith('#')]
a, b = load(sys.argv[1]), load(sys.argv[2])
Es = [float(x) for x in sys.argv[3:]] or [0.008163, 0.25, 0.5, 0.8, 1.0, 1.165, 1.5, 2.0, 2.5, 3.0, 3.5]
def at(rows, e):
    for i in range(len(rows) - 1):
        if rows[i][0] <= e <= rows[i + 1][0]:
            t = (e - rows[i][0]) / (rows[i + 1][0] - rows[i][0]); return rows[i][2] + t * (rows[i + 1][2] - rows[i][2])
    return rows[0][2] if e <= rows[0][0] else None
print('%8s %12s %12s %8s' % ('E (eV)', 'Re chi R', 'Re chi R+AR', 'ratio'))
for e in Es:
    x, y = at(a, e), at(b, e)
    print('%8.4f %12.5f %12.5f %8.4f' % (e, x, y, y / x))
