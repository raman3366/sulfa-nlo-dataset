#!/usr/bin/env python3
"""GaAs (ABINIT test v7/t48: zinc blende, LDA, scissor 0, broadening 0.001 Ha, do_antiresonant = .FALSE.) reference
outputs of ABINIT's own test suite, read as data: chi(2)_xyz(-2w;w,w) from
  nlinopt 10.0.3 (= 10.2.7): resonant terms only (nlinopt ignored do_antiresonant before 10.4)
  nlinopt 10.4.7 / 10.8.3:  resonant + anti-resonant terms (MR1143, release notes v10.4 D.10)
  nonlin2 10.0.3 / 10.8.3:  nonlinopt, all band pairs with occupation factors (do_antiresonant = .FALSE.)
usage: python3 -I compare_gaas_refs.py abinit_refs_v7_t48 > compare_gaas_refs.txt"""
import os, sys
D = sys.argv[1]
def load(v, f):
    p = os.path.join(D, v, 't48_0001_0002_0003-' + f)
    return [[float(x) for x in l.split()] for l in open(p) if l.strip() and not l.lstrip().startswith('#')]
nl0 = load('10.0.3', 'ChiTotRe.out'); nl2 = load('10.2.7', 'ChiTotRe.out'); nl4 = load('10.4.7', 'ChiTotRe.out')
nl8 = load('10.8.3', 'ChiTotRe.out'); n20 = load('10.0.3', 'ChiSHGTotRe.out'); n28 = load('10.8.3', 'ChiSHGTotRe.out')
mx = lambda a, b, c: max(abs(x[c] - y[c]) / max(abs(y[c]), 1e-30) for x, y in zip(a, b))
print(__doc__.split('usage')[0])
print('identity checks (max relative difference over all 149 energies, column 3 = pm/V):')
print('  nlinopt 10.2.7 vs 10.0.3: %.1e' % mx(nl2, nl0, 2))
print('  nlinopt 10.4.7 vs 10.8.3: %.1e' % mx(nl4, nl8, 2))
print('  nonlin2 10.0.3 vs 10.8.3: %.1e' % mx(n20, n28, 2))
print('  nonlin2 10.0.3 (AR=F) vs nlinopt 10.8.3 (AR=F): %.1e' % mx(n20, nl8, 2))
print()
print('%9s %16s %16s %16s %10s %10s' % ('E (eV)', 'nlin 10.0.3 R', 'nlin 10.8.3 R+AR', 'nonlin2 10.0.3', '10.8.3/10.0.3', 'nonlin2/R'))
for i in [0, 1, 2, 3, 4, 6, 9, 14, 19, 29, 39, 49, 59, 79, 99, 119, 139, 148]:
    a, b, c = nl0[i], nl8[i], n20[i]
    print('%9.4f %16.4e %16.4e %16.4e %10.3f %10.3f' % (a[0], a[2], b[2], c[2], b[2] / a[2], c[2] / a[2]))
