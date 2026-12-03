#!/usr/bin/env python3
"""Markdown tables for RESULT.md from the JSON of compare_kdpc.py (no number is typed by hand).
usage: python3 make_tables.py kdpc_compare_all.json > kdpc_tables.md
Rows: d (Re, pm/V) per run; factor rows = Re d(nonlin2 .FALSE.) / Re d(nonlin2 .TRUE.) at the same scissor and
nband_sum; estimate rows = production nlinopt (nband_sum 440) x the 240-band factor (marked as an estimate)."""
import json, sys
J = json.load(open(sys.argv[1]))
P = ['static', '1550 nm', '1064 nm']
C = ['xyz (d14)', 'zxy (d36)']
def re(lab, c, p):
    v = J.get(lab, {}).get(c)
    return None if not v else v[p]['d_pm_V'][0]
def row(name, vals, fmt='%.4f'):
    return '| ' + name + ' | ' + ' | '.join('—' if x is None else fmt % x for x in vals) + ' |'
head = '| run | ' + ' | '.join('%s %s' % (c.split()[1].strip('()'), p) for c in C for p in P) + ' |'
sep = '|---' * (1 + len(C) * len(P)) + '|'
def block(title, runs, factors, est=None):
    print('**%s**\n' % title); print(head); print(sep)
    for name, lab in runs:
        print(row(name, [re(lab, c, p) for c in C for p in P]))
    for name, (f, t) in factors:
        vals = []
        for c in C:
            for p in P:
                a, b = re(f, c, p), re(t, c, p)
                vals.append(None if a is None or b is None else a / b)
        print(row(name, vals, '×%.4f'))
    if est:
        name, prod, (f, t) = est
        vals = []
        for c in C:
            for p in P:
                a, b, x = re(f, c, p), re(t, c, p), re(prod, c, p)
                vals.append(None if None in (a, b, x) else x * a / b)
        print(row(name, vals))
    print()
block('HSE scissor 0.0669227 Ha (production)',
      [('nlinopt 440 (production, = piserver n1)', 'hse nlinopt 440'), ('nonlin2 .TRUE. 440', 'hse nonlin2 T 440'),
       ('nlinopt 240', 'hse nlinopt 240'), ('nonlin2 .TRUE. 240', 'hse nonlin2 T 240'),
       ('nonlin2 .FALSE. 240', 'hse nonlin2 F 240'), ('nlinopt 160', 'hse nlinopt 160'),
       ('nonlin2 .TRUE. 160', 'hse nonlin2 T 160'), ('nonlin2 .FALSE. 160', 'hse nonlin2 F 160'),
       ('nonlin2 .FALSE. 440 (zxy only)', 'hse nonlin2 F 440')],
      [('factor F/T, 160 bands', ('hse nonlin2 F 160', 'hse nonlin2 T 160')),
       ('factor F/T, 240 bands', ('hse nonlin2 F 240', 'hse nonlin2 T 240')),
       ('factor F/T, 440 bands (zxy only)', ('hse nonlin2 F 440', 'hse nonlin2 T 440'))],
      ('estimate: nlinopt 440 × factor(240)', 'hse nlinopt 440', ('hse nonlin2 F 240', 'hse nonlin2 T 240')))
block('Experimental-edge scissor 0.0495013 Ha (KDP_c 7.12 eV)',
      [('nlinopt 440 (msi, 14 Nov, results/stage3/KDP_c_midH/expedge)', 'exp nlinopt 440'),
       ('nlinopt 160', 'exp nlinopt 160'), ('nonlin2 .TRUE. 160', 'exp nonlin2 T 160'),
       ('nonlin2 .FALSE. 160', 'exp nonlin2 F 160')],
      [('factor F/T, 160 bands', ('exp nonlin2 F 160', 'exp nonlin2 T 160'))],
      ('estimate: nlinopt 440 × factor(160)', 'exp nlinopt 440', ('exp nonlin2 F 160', 'exp nonlin2 T 160')))
