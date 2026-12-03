#!/usr/bin/env python3
"""Verifier: every number in the TRACE draft captions against its cited summary.csv row; numbers with no row are
listed (verifier, 3 Dec 2026). usage: python3 verify_captions.py"""
import csv
import glob
import io
import os
import re

ROOT = '/root/workspace/R012_sulfa-nlo'
lines = open(os.path.join(ROOT, 'results/summary.csv'), 'rb').read().splitlines()


def row(L):
    return next(csv.reader(io.StringIO(lines[L - 1].decode().rstrip('\r'))))


NUM = re.compile(r'(?<![\w.])([+-]?\d+(?:\.\d+)?)(?![\w.])')
for f in sorted(glob.glob(os.path.join(ROOT, 'paper/figures/TRACE_*.md'))):
    txt = open(f).read()
    cap = txt.split('## Draft caption')[1].split('\n## ')[0].strip()
    print('==', os.path.basename(f))
    # pairs: number [unit] (Lnnn)
    ok, bad, unref = 0, [], []
    for m in re.finditer(r'([+-]?\d+(?:\.\d+)?)\s*(?:%|eV|nm|pm V\^-1)?\s*\(L(\d+)\)', cap):
        v, L = m.group(1), int(m.group(2))
        vals = [x.strip() for x in row(L)[2].split('/')]
        if v in vals or v.lstrip('+') in [x.lstrip('+') for x in vals]:
            ok += 1
        else:
            bad.append((v, L, row(L)[2]))
    spans = [m.span(1) for m in re.finditer(r'([+-]?\d+(?:\.\d+)?)\s*(?:%|eV|nm|pm V\^-1)?\s*\(L(\d+)\)', cap)]
    for m in NUM.finditer(cap):
        s = m.span(1)
        if any(a <= s[0] < b for a, b in spans):
            continue
        ctx = cap[max(0, s[0] - 12):s[1] + 12].replace('\n', ' ')
        # skip L-numbers themselves, panel/figure numbers, subscripts in names
        if re.match(r'L\d', cap[s[0] - 1:s[1]]) or cap[s[0] - 1] == 'L':
            continue
        unref.append((m.group(1), ctx))
    print(f'  numbers with a row reference: {ok} match, {len(bad)} mismatch {bad}')
    print('  numbers without a row reference:')
    for u in unref:
        print('    ', u)
