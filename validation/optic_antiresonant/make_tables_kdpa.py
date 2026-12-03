#!/usr/bin/env python3
"""Markdown tables for the KDP_a section of RESULT.md (no number typed by hand).
usage: python3 make_tables_kdpa.py kdpa_compare.json kdpc_compare_all.json KDP_a_production_optic_hse_analysis.json
Re d in pm/V. f = (R+AR)/R = Re d(nonlin2 .FALSE.) / Re d(nonlin2 .TRUE.) at the same scissor and nband_sum (160, 240).
Estimates (labelled so): production d (nlinopt, nband_sum 440) x f/2, the true chi(2) = (R+AR)/2 in optic's
normalisation (normalisation/RESULT.md). KDP_c factors from kdpc_compare_all.json (piserver, 15 Nov), same protocol.
Check: d36_t and d14_t of the production run computed here as (d31-d32)/2 and (d15-d24)/2 must equal the production
analysis (scripts/optic_analysis.py, rotation to the tetragonal frame) at 1064 and 1550 nm."""
import json, sys
A = json.load(open(sys.argv[1]))
C = json.load(open(sys.argv[2]))
PA = json.load(open(sys.argv[3]))['results'][0]
P = ['static', '1550 nm', '1064 nm']
Q = ['d15 (xxz)', 'd24 (yyz)', 'd31 (zxx)', 'd32 (zyy)', 'd33 (zzz)', 'd36_t', 'd14_t']
NB = (160, 240)


def re(J, lab, q, p):
    v = J.get(lab, {}).get(q)
    return None if not v else v[p]['d_pm_V'][0]


def f(J, q, p, nb=160, sc='hse'):
    a, b = re(J, f'{sc} nonlin2 F {nb}', q, p), re(J, f'{sc} nonlin2 T {nb}', q, p)
    return None if a is None or b is None else a / b


def ratio(a, b):
    return None if a is None or b is None else a / b


def pct(a, b):
    return None if a is None or b is None else 100 * (a / b - 1)


fmt = lambda x, s='%.4f': '—' if x is None else s % x
fx = lambda x: fmt(x, '×%.4f')
fp = lambda x: fmt(x, '%+.2f %%')
# production cross-check against scripts/optic_analysis.py
for wl, p in (('1064', '1064 nm'), ('1550', '1550 nm')):
    k = PA['chi2']['at'][wl]['kdp']
    for q in ('d36_t', 'd14_t'):
        dv = abs(re(A, 'hse nlinopt 440', q, p) - k[q][0])
        if dv > 1e-9:
            sys.exit(f'make_tables_kdpa: {q} at {p} differs from the production analysis by {dv}')
print('Check: production (nlinopt 440) d36_t = (d31-d32)/2 and d14_t = (d15-d24)/2 equal the tetragonal-frame values '
      'of `results/stage3/KDP_a_Fdd2/production/optic_hse_analysis.json` (rotation R) at 1064 and 1550 nm to < 1e-9 pm/V.\n')
print('**KDP_a_Fdd2, HSE scissor 0.0680757 Ha, ABINIT 10.0.3 (msi, 1 rank): d in pm/V (real part)**; d15 ... d33 in the '
      'calculation frame (x || a, y || b, z || c of the Fdd2 cell), d36_t = (d31 - d32)/2 and d14_t = (d15 - d24)/2 in '
      'the KDP tetragonal frame.\n')
runs = [('hse nlinopt 440', 'nlinopt 440 (production)')] + \
       [(f'hse {k} {nb}', f'{n} {nb}') for k, n in (('nlinopt', 'nlinopt'), ('nonlin2 T', 'nonlin2 .TRUE.'),
                                                    ('nonlin2 F', 'nonlin2 .FALSE.')) for nb in NB]
print('| d | point | ' + ' | '.join(n for _, n in runs) + ' |')
print('|---' * (2 + len(runs)) + '|')
for q in Q:
    for p in P:
        print('| %s | %s | ' % (q, p) + ' | '.join(fmt(re(A, l, q, p)) for l, _ in runs) + ' |')
print()
print('**Factor f = F/T at 160 and 240 bands, band change of f and of d, R cross-check** (d change: nlinopt; estimates = '
      'production d × f/2, labelled estimates)\n')
print('| d | point | f 160 | f 240 | f change 160 → 240 | d change 160 → 240 | d change 240 → 440 | '
      '.TRUE./nlinopt 160 | .TRUE./nlinopt 240 | estimate: production × f(160)/2 | estimate: production × f(240)/2 |')
print('|---' * 11 + '|')
for q in Q:
    for p in P:
        f1, f2 = f(A, q, p, 160), f(A, q, p, 240)
        n1, n2, n4 = (re(A, f'hse nlinopt {nb}', q, p) for nb in (160, 240, 440))
        t1, t2 = re(A, 'hse nonlin2 T 160', q, p), re(A, 'hse nonlin2 T 240', q, p)
        print('| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |' % (
            q, p, fx(f1), fx(f2), fp(pct(f2, f1)), fp(pct(n2, n1)), fp(pct(n4, n2)), fx(ratio(t1, n1)),
            fx(ratio(t2, n2)), fmt(None if f1 is None else n4 * f1 / 2), fmt(None if f2 is None else n4 * f2 / 2)))
print()
print('**Factor of the d36- and d14-equivalents, KDP_a vs KDP_c at the same nband_sum (HSE scissor of each model; KDP_c '
      'from `kdpc_compare_all.json`)**\n')
print('| quantity (KDP_a / KDP_c) | point | f KDP_a 160 | f KDP_c 160 | f_a/f_c 160 | f KDP_a 240 | f KDP_c 240 | '
      'f_a/f_c 240 | production d KDP_a / KDP_c (ratio) | estimate d KDP_a / KDP_c, f(240)/2 (ratio) |')
print('|---' * 10 + '|')
for qa, qc in (('d36_t', 'zxy (d36)'), ('d14_t', 'xyz (d14)')):
    for p in P:
        fa1, fc1, fa2, fc2 = f(A, qa, p, 160), f(C, qc, p, 160), f(A, qa, p, 240), f(C, qc, p, 240)
        da, dc = re(A, 'hse nlinopt 440', qa, p), re(C, 'hse nlinopt 440', qc, p)
        ea = None if fa2 is None else da * fa2 / 2
        ec = None if fc2 is None else dc * fc2 / 2
        print('| %s / %s | %s | %s | %s | %s | %s | %s | %s | %.4f / %.4f (%.4f) | %s / %s (%s) |' % (
            qa, qc, p, fx(fa1), fx(fc1), fmt(ratio(fa1, fc1)), fx(fa2), fx(fc2), fmt(ratio(fa2, fc2)),
            da, dc, da / dc, fmt(ea), fmt(ec), fmt(ratio(ea, ec))))
print()
print('**Kleinman pairs at the lowest omega (0.008163 eV), Re d in pm/V** (Kleinman symmetry, exact for a lossless '
      'static chi(2), requires d15 = d31 and d24 = d32; spread = |a - b| / max(|a|, |b|), as optic_analysis.py)\n')
print('| pair | run | first | second | spread |')
print('|---|---|---|---|---|')
for a, b in (('d15 (xxz)', 'd31 (zxx)'), ('d24 (yyz)', 'd32 (zyy)')):
    for lab in ('hse nlinopt 440',) + tuple(f'hse nonlin2 {m} {nb}' for nb in NB for m in 'TF'):
        x, y = re(A, lab, a, 'static'), re(A, lab, b, 'static')
        sp = None if x is None or y is None else abs(x - y) / max(abs(x), abs(y))
        print('| %s / %s | %s | %s | %s | %s |' % (a, b, lab, fmt(x), fmt(y),
                                                   fmt(None if sp is None else 100 * sp, '%.1f %%')))
print()
