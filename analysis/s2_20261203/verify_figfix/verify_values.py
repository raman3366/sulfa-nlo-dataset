"""Independent re-computation of the headline values of the round-2 figures (verifier of track figfix, 3 Dec 2026).
Own parser and arithmetic; imports no figure script. Read-only. Run on the Pi from anywhere:
    python3 analysis/s2_20261203/verify_figfix/verify_values.py
Checks
  A. summary.csv: 1333 physical lines, md5 of the whole file and of the first 1099 lines.
  B. rows_used.json (106 rows) = README list; L1324-L1330 system/quantity.
  C. Fig. 4 / S2 / S3 sources: md5 on disk = md5 recorded in TRACE_fig4/TRACE_figS3 = archived-list entry.
  D. Fig. 4: |d| at 1064 nm for the 13 plotted values against L639/L645/L651/L659/L669/L331 (4 dp).
  E. Fig. S2: Re d at 1064 nm against L638/L644/L650/L658/L668 (4 dp).
  F. Fig. S3: max|d| over the 8 (SA)ClO4 components at 1064 nm for nband_sum 1012/1518/2024 = L674/L331/L323, d22
     the largest each time; (L323 - L674)/L323 = L322.
  G. Fig. 5: every plotted row of fig5_check.json against summary.csv (system, quantity, unit, value); T = L618/L520
     rounds to L619.
  H. Fig. 2 / S1: union gap of band_edges.json = gap rows (L34, L35, L37, L38, L40, L58, L73).
"""
import csv
import hashlib
import json
import os
import re
import sys

import numpy as np

REPO = '/root/workspace/R012_sulfa-nlo'
FIG = os.path.join(REPO, 'paper', 'figures')
HC = 1239.84198
FAIL = []


def md5(path=None, data=None):
    h = hashlib.md5()
    if data is not None:
        h.update(data)
    else:
        with open(path, 'rb') as f:
            for b in iter(lambda: f.read(1 << 20), b''):
                h.update(b)
    return h.hexdigest()


def ok(cond, msg):
    print(('PASS ' if cond else 'FAIL ') + msg)
    if not cond:
        FAIL.append(msg)


# ---------------------------------------------------------------- A, summary.csv
raw = open(os.path.join(REPO, 'results', 'summary.csv'), 'rb').read()
phys = raw.splitlines(keepends=True)
ok(len(phys) == 1333, f'summary.csv has {len(phys)} physical lines (1333)')
ok(md5(data=raw) == 'b44959d4fbe66f85c48209e461465c1a', 'summary.csv md5 42d4c4f7')
ok(md5(data=b''.join(phys[:1099])) == 'e9da6ff2addd8b5ff142fc9621ddac94', 'first 1099 lines md5 ee8449aa')


def row(L):
    return next(csv.reader([phys[L - 1].decode('ascii').rstrip('\r\n')]))


def val(L, i=None):
    v = row(L)[2]
    return v.split('/')[i] if i is not None else v


# ---------------------------------------------------------------- B, rows used
ru = json.load(open(os.path.join(FIG, 'scripts', 'out', 'rows_used.json')))
ru = ru['rows'] if isinstance(ru, dict) else ru
ok(len(ru) == 106, f'rows_used.json has {len(ru)} rows (106)')
readme = open(os.path.join(FIG, 'README.md')).read()
sec = readme.split('## Rows used (106)')[1].split('\n\n')[0]
lst = []
for tok in re.findall(r'L(\d+)(?:-L(\d+))?', sec):
    a = int(tok[0])
    b = int(tok[1]) if tok[1] else a
    lst += list(range(a, b + 1))
ok(sorted(lst) == sorted(ru), 'README "Rows used" list = rows_used.json')
for L, sid in zip(range(1324, 1331), ['SA_NO3', 'SA_H2PO4', 'SA_ClO4', 'SA_Cl', 'SA_SO4', 'KDP_a_Fdd2', 'KDP_b_ice']):
    r = row(L)
    ok(r[0] == sid and r[1] == 'input_qe_bands_kpoint_labels_crystal_frame', f'L{L} = {r[0]} {r[1]}')

# ---------------------------------------------------------------- C, sources
src = {}
for tr in ('TRACE_fig4.md', 'TRACE_figS3.md'):
    for line in open(os.path.join(FIG, tr)):
        m = re.match(r'\| (SA_\S+|KDP_\S+)( nbs\d+)? ChiTot(Re|Im) (\d{3}) \| (\S+) \| ([0-9a-f]{32}) \| ([0-9a-f]{32}) \| (\S+): ([0-9a-f]{32}) \|', line)
        if m:
            sid, nbs, ri, ijk, path, on_disk, rec, lst_file, lst_md5 = m.groups()
            nbs = int(nbs.strip()[3:]) if nbs else None
            src[(sid, nbs, ri, ijk)] = (path, rec, lst_file, lst_md5)
ok(len(src) >= 60, f'{len(src)} source entries parsed from TRACE_fig4/figS3')
nbad = 0
for k, (path, rec, lst_file, lst_md5) in src.items():
    got = md5(path)
    rel = os.path.relpath(path, os.path.dirname(lst_file))
    listed = None
    for line in open(lst_file):
        p = line.strip().split(None, 1)
        if len(p) == 2 and p[1].lstrip('*').lstrip('./') == rel.lstrip('./'):
            listed = p[0]
        elif len(p) == 2 and p[1].lstrip('*').endswith('/' + os.path.basename(path)) and listed is None:
            listed = p[0]
    if not (got == rec == lst_md5 == listed):
        nbad += 1
        print('   md5 problem', k, got, rec, lst_md5, listed)
ok(nbad == 0, f'all {len(src)} source files: md5 on disk = recorded = archived list (own parse of the list)')


def chi(sid, ijk, nbs=None):
    """complex d(E) = 0.25 x column 3 (Re + i Im), E in eV."""
    out = []
    for ri in ('Re', 'Im'):
        key = (sid, nbs, ri, ijk)
        if key not in src and nbs == 2024:
            key = (sid, None, ri, ijk)
        a = np.loadtxt(src[key][0], comments='#')
        out.append(a)
    assert np.array_equal(out[0][:, 0], out[1][:, 0])
    return out[0][:, 0], 0.25 * (out[0][:, 2] + 1j * out[1][:, 2])


E1064 = HC / 1064.0


def at(e, y):
    return np.interp(E1064, e, y)


def absd(sid, ijk, nbs=None):
    e, d = chi(sid, ijk, nbs)
    return at(e, np.abs(d)), abs(at(e, d.real) + 1j * at(e, d.imag)), at(e, d.real)


# ---------------------------------------------------------------- D/E, Fig. 4 and S2
cases = [  # system, ijk (or KDP tetragonal combos), row L, index in row value, Re row L
    ('SA_NO3', '111', 639, 0, 638), ('SA_NO3', '333', 639, 8, 638), ('SA_NO3', '122', 639, 1, 638),
    ('SA_H2PO4', '111', 645, 0, 644), ('SA_H2PO4', '113', 645, 3, 644), ('SA_H2PO4', '311', 645, 6, 644),
    ('SA_ClO4', '222', 651, 3, 650), ('SA_ClO4', '211', 651, 2, 650), ('SA_ClO4', '112', 651, 1, 650),
]
re_rows = {}
for L in (638, 644, 650, 658, 668):
    re_rows[L] = (row(L)[1], row(L)[2])
    print('   ', L, row(L)[0], row(L)[1], row(L)[2])


def re_index(L, comp):
    q = re_rows[L][0]
    names = re.findall(r'd\d\d', q)
    return names.index(comp) if comp in names else None


VOIGT = {'11': '1', '22': '2', '33': '3', '23': '4', '32': '4', '13': '5', '31': '5', '12': '6', '21': '6'}
for sid, ijk, L, i, Lre in cases:
    a_abs, a_cplx, a_re = absd(sid, ijk)
    rv = float(val(L, i))
    ok(round(a_abs, 4) == rv and round(a_cplx, 4) == rv, f'Fig4 {sid} d{ijk}: |d|(1064) {a_abs:.6f} / {a_cplx:.6f} vs L{L}[{i}] {rv}')
    comp = 'd' + ijk[0] + VOIGT[ijk[1:]]
    j = re_index(Lre, comp)
    if j is not None:
        rr = float(re_rows[Lre][1].split('/')[j])
        ok(round(a_re, 4) == rr, f'S2 {sid} Re {comp}: {a_re:.6f} vs L{Lre}[{j}] {rr}')
# KDP-a tetragonal d36 = (d311 - d322)/2, d14 = (d113 - d223)/2 (rotation by 45 deg about the polar axis)
e, d311 = chi('KDP_a_Fdd2', '311')
_, d322 = chi('KDP_a_Fdd2', '322')
_, d113 = chi('KDP_a_Fdd2', '113')
_, d223 = chi('KDP_a_Fdd2', '223')
d36t = (d311 - d322) / 2
d14t = (d113 - d223) / 2
ok(round(at(e, np.abs(d36t)), 4) == float(val(659, 7)), f'Fig4 KDP-a |d36| tetragonal {at(e, np.abs(d36t)):.6f} vs L659[7] {val(659, 7)}')
ok(round(at(e, np.abs(d14t)), 4) == float(val(659, 0)), f'Fig4 KDP-a |d14| tetragonal {at(e, np.abs(d14t)):.6f} vs L659[0] {val(659, 0)}')
j = re_index(658, 'd36')
ok(round(at(e, d36t.real), 4) == float(re_rows[658][1].split('/')[j]), f'S2 KDP-a Re d36 {at(e, d36t.real):.6f} vs L658[{j}]')
e, d312 = chi('KDP_b_ice', '312')
ok(round(at(e, np.abs(d312)), 4) == float(val(669, 2)), f'Fig4 KDP-b |d36| {at(e, np.abs(d312)):.6f} vs L669[2] {val(669, 2)}')
j = re_index(668, 'd36')
ok(round(at(e, d312.real), 4) == float(re_rows[668][1].split('/')[j]), f'S2 KDP-b Re d36 {at(e, d312.real):.6f} vs L668[{j}]')

# ---------------------------------------------------------------- F, Fig. S3
comps = ['112', '123', '211', '213', '222', '233', '312', '323']
mx = {}
for nbs, L in ((1012, 674), (1518, 331), (2024, 323)):
    vals = {c: absd('SA_ClO4', c, nbs)[0] for c in comps}
    c = max(vals, key=vals.get)
    mx[nbs] = vals[c]
    ok(c == '222' and round(vals[c], 4) == float(val(L)), f'S3 nband_sum {nbs}: max|d| = d{c} {vals[c]:.6f} vs L{L} {val(L)}')
rel = (mx[2024] - mx[1012]) / mx[2024] * 100
rel_r = (float(val(323)) - float(val(674))) / float(val(323)) * 100
ok(round(rel, 2) == float(val(322)) or round(rel_r, 2) == float(val(322)),
   f'S3 (max2024 - max1012)/max2024 = {rel:.4f} % (from rows {rel_r:.4f} %) vs L322 {val(322)}')
ok(np.array_equal(chi('SA_ClO4', '222', 2024)[1], chi('SA_ClO4', '222')[1]), 'S3 run of record = Fig. 4 (c) d22 arrays')

# ---------------------------------------------------------------- G, Fig. 5
f5 = json.load(open(os.path.join(FIG, 'scripts', 'out', 'fig5_check.json')))
n = 0
for r in f5['rows_used']:
    rr = row(r['L'])
    good = rr[0] == r['system'] and rr[1] == r['quantity'] and rr[3] == r['unit'] and rr[2] == r['value']
    n += good
    if not good:
        print('   mismatch', r, rr[:4])
ok(n == len(f5['rows_used']) == 34, f'Fig5: {n}/{len(f5["rows_used"])} plotted values equal their rows')
T = float(val(618)) / float(val(520))
ok(f'{T:.4f}' == val(619), f'Fig5 T = L618/L520 = {T:.6f} -> {T:.4f} = L619 {val(619)}')
ok(row(618)[0] == 'SA_NO3' and row(520)[0] == 'KDP_a_Fdd2' and row(618)[1] == row(520)[1] == 'R_LF_static_LDA_KP_powder',
   'Fig5 (c) bars: L618 SA_NO3 / L520 KDP_a_Fdd2 R_LF_static_LDA_KP_powder')
kc = [L for L in (798, 806, 814, 822)]
ok(all(row(L)[0] == 'KDP_c_midH' for L in kc) and not any(L in ru for L in kc), 'KDP-c rows L798/806/814/822 not plotted')

# ---------------------------------------------------------------- H, gaps
for sid, L in (('KDP_a_Fdd2', 34), ('KDP_b_ice', 35), ('SA_H2PO4', 37), ('SA_NO3', 38), ('SA_ClO4', 40), ('SA_Cl', 58),
               ('SA_SO4', 73)):
    be = json.load(open(os.path.join(REPO, 'results', 'stage2', sid, 'band_edges.json')))
    g = be['union']['CBM_eV'] - be['union']['VBM_eV']
    ok(row(L)[0] == sid and abs(g - float(val(L))) < 1.5e-4 and abs(be['union']['gap_eV'] - float(val(L))) < 1e-9,
       f'gap {sid}: CBM-VBM {g:.4f}, gap_eV {be["union"]["gap_eV"]} vs L{L} {val(L)}')

print('\nRESULT:', 'ALL PASS' if not FAIL else f'{len(FAIL)} FAIL')
sys.exit(1 if FAIL else 0)
