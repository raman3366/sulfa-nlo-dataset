#!/usr/bin/env python3
"""Candidate rows: the k-point labels of Fig. 2 / Fig. S1 mapped to the crystal frame (VERIFY.md fix 2).

The band-structure figures label the high-symmetry points with the names of the source convention (ASE 3.29.0
bandpath = Setyawan-Curtarolo labels of each lattice's standard cell, or the Setyawan-Curtarolo orthorhombic P path).
Those names need not follow the crystal axes (system_info.json band_path.labels_note). The captions state the
convention, and SI Table S-k (TableS_kpath_labels.md, written here) gives every label in units of the conventional
reciprocal vectors a*, b*, c* of the crystal frame. Each table cell is one candidate row, so the table prints only row
values (owner rule: every printed number is a summary.csv row).

One row per system (KDP_c_midH is not drawn, so it has no row):
  (system, input_qe_bands_kpoint_labels_crystal_frame) = 'Y = c*/2; H = -0.4730a* + 0.6963c*; ...'
Each position is the label_crystal_frame string of systems/<ID>/system_info.json, reproduced here from
k_conventional = P_inverse . k_crystal (frame of system_info, 10 decimals) and rounded once to 4 decimals (exact
halves and integers written as a*/2, a*); the reproduced string must equal the stored one.
Check against the run: k_crystal . (b1, b2, b3) of results/stage2/<ID>/bands.out (reciprocal axes, 2 pi/alat) must equal
the bands.out k list at every labelled path index (the bands run used exactly these points).

Run on the Pi from the repository root (stdlib + numpy):
  python3 -B paper/figures/scripts/make_kpath_rows.py            write candidate_rows.csv and TableS_kpath_labels.md
  python3 -B paper/figures/scripts/make_kpath_rows.py --check    regenerate in memory, compare byte for byte
                                                                 (git_commit excepted)
  python3 -B paper/figures/scripts/make_kpath_rows.py --commit H --check, then verify that commit H holds every cited
                                                                 repo file (and this generator) with its md5 and the
                                                                 pinned summary.csv lines; stamp git_commit = H
"""
import argparse
import csv
import hashlib
import io
import json
import os
import re
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FIGDIR = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(FIGDIR))
SUMMARY = 'results/summary.csv'
SUMMARY_LINES = 1099
SUMMARY_MD5 = 'e9da6ff2addd8b5ff142fc9621ddac94'
GEN = 'paper/figures/scripts/make_kpath_rows.py'
F_CSV = 'candidate_rows.csv'
F_TAB = 'TableS_kpath_labels.md'
PENDING = 'PENDING_COMMIT'
DATE = '2026-12-03'
QUANTITY = 'input_qe_bands_kpoint_labels_crystal_frame'
SYSTEMS = ['SA_NO3', 'SA_H2PO4', 'SA_ClO4', 'SA_Cl', 'SA_SO4', 'KDP_a_Fdd2', 'KDP_b_ice']
FIG = {s: 'Fig. 2' for s in SYSTEMS[:5]}
FIG.update({'KDP_a_Fdd2': 'Fig. S1', 'KDP_b_ice': 'Fig. S1'})
LABEL = {'SA_NO3': '(SA)NO3', 'SA_H2PO4': '(SA)H2PO4', 'SA_ClO4': '(SA)ClO4', 'SA_Cl': '(SA)Cl',
         'SA_SO4': '(SA)2SO4', 'KDP_a_Fdd2': 'KDP-a', 'KDP_b_ice': 'KDP-b'}
SG = {'SA_NO3': 'Cc', 'SA_H2PO4': 'Pc', 'SA_ClO4': 'P2_1', 'SA_Cl': 'Pbnb', 'SA_SO4': 'Pbcn',
      'KDP_a_Fdd2': 'Fdd2', 'KDP_b_ice': 'P2_12_12_1'}
# md5 of the cited repo files (system_info.json: as recorded in fig2_check.json and TRACE_fig1; bands.out: A5 section 7.1)
INPUTS = {
    'systems/SA_NO3/system_info.json': '63a10d7933937f20395289163618626c',
    'systems/SA_H2PO4/system_info.json': '872218ebd214a1652c82653ed9866bac',
    'systems/SA_ClO4/system_info.json': 'e92069d0796999328947c5707c460150',
    'systems/SA_Cl/system_info.json': '9fc712cc586955e76ba03db2928c08d0',
    'systems/SA_SO4/system_info.json': 'a91d1a5d2e138a965ace3d957d5f3d7f',
    'systems/KDP_a_Fdd2/system_info.json': '6a781aaa43daf9916e8f69f4b0380b85',
    'systems/KDP_b_ice/system_info.json': '1b1b930633befca7d97003354899b746',
    'results/stage2/SA_NO3/bands.out': 'ea9e1321cf895d07c252bf77f8c89530',
    'results/stage2/SA_H2PO4/bands.out': 'efcfe203d37658e67c3029a226cd92ed',
    'results/stage2/SA_ClO4/bands.out': 'bde114a86082952e89f5d7c7913ab551',
    'results/stage2/SA_Cl/bands.out': 'b89ee342c2cfd9881940608e323f7665',
    'results/stage2/SA_SO4/bands.out': 'c4e97b10f7ee6bc9bf5c9e547d82cd65',
    'results/stage2/KDP_a_Fdd2/bands.out': 'd169755f683f4b12c72c78e3a23044f6',
    'results/stage2/KDP_b_ice/bands.out': '7ebeb37d66d30d60ad9bec762a0cc735',
}


def stop(msg):
    sys.exit('make_kpath_rows: ' + msg)


def md5b(b):
    return hashlib.md5(b).hexdigest()


def md5(rel):
    with open(os.path.join(REPO, rel), 'rb') as f:
        return md5b(f.read())


def fill_kdp_md5():
    """Cross-check: the system_info md5 recorded by fig2_bands_pdos.py when Figs. 2/S1 were drawn equals INPUTS."""
    with open(os.path.join(HERE, 'out', 'fig2_check.json')) as f:
        d = json.load(f)
    for c in d['checks']:  # every system: the figure check file and this table agree
        if 'system_info_md5' in c and INPUTS[c['system_info']] != c['system_info_md5']:
            stop(f"{c['system_info']}: md5 differs from fig2_check.json")


def pin_summary():
    with open(os.path.join(REPO, SUMMARY), 'rb') as f:
        lines = f.read().splitlines(keepends=True)
    if md5b(b''.join(lines[:SUMMARY_LINES])) != SUMMARY_MD5:
        stop('summary.csv first 1099 lines changed')
    header = next(csv.reader([lines[0].decode().rstrip('\r\n')]))
    keys = set()
    for ln in lines[1:SUMMARY_LINES]:
        r = next(csv.reader([ln.decode('utf-8').rstrip('\r\n')]))
        keys.add((r[0], r[1]))
    return header, keys


def fmt_term(c, ax):
    """One term of a crystal-frame position: exact integers and halves symbolic, otherwise 4 decimals."""
    a = abs(c)
    if abs(a - round(a)) < 1e-9:
        mag = '' if round(a) == 1 else f'{round(a)}'
        return f'{mag}{ax}'
    if abs(2 * a - round(2 * a)) < 1e-9:
        n = round(2 * a)
        return f'{"" if n == 1 else n}{ax}/2'
    return f'{a:.4f}{ax}'


def fmt_pos(k):
    terms = []
    for c, ax in zip(k, ('a*', 'b*', 'c*')):
        if abs(c) < 5e-11:
            continue
        t = fmt_term(c, ax)
        if not terms:
            terms.append(('-' if c < 0 else '') + t)
        else:
            terms.append((' - ' if c < 0 else ' + ') + t)
    return ''.join(terms) if terms else 'Gamma'


def bands_out(sid):
    rel = f'results/stage2/{sid}/bands.out'
    if md5(rel) != INPUTS[rel]:
        stop(f'{rel}: md5 differs')
    lines = open(os.path.join(REPO, rel)).read().splitlines()
    i = [n for n, l in enumerate(lines) if 'reciprocal axes: (cart. coord. in units 2 pi/alat)' in l][0]
    B = np.array([[float(v) for v in lines[i + 1 + j].split('(')[2].split(')')[0].split()] for j in range(3)])
    i0 = [n for n, l in enumerate(lines) if 'number of k points=' in l][0]
    nk = int(lines[i0].split('=')[1].split()[0])
    K = np.array([[float(v) for v in l.split('(')[2].split(')')[0].split()] for l in lines[i0 + 2:i0 + 2 + nk]])
    return B, K


def system_row(sid):
    rel = f'systems/{sid}/system_info.json'
    if md5(rel) != INPUTS[rel]:
        stop(f'{rel}: md5 differs')
    with open(os.path.join(REPO, rel)) as f:
        info = json.load(f)
    bp = info['qe']['electronic']['band_path']
    Pinv = np.array(info['frame']['P_inverse'], dtype=float)
    pts = bp['points']
    B, K = bands_out(sid)
    hidx = np.r_[0, np.cumsum([p['n_to_next'] for p in pts[:-1]])].astype(int)
    if hidx[-1] != len(K) - 1:
        stop(f'{sid}: path has {hidx[-1] + 1} k points, bands.out {len(K)}')
    seen, items, dk_max, conv_max = {}, [], 0.0, 0.0
    for p, ix in zip(pts, hidx):
        lab = p['label']
        kc = np.array(p['k_crystal'], dtype=float)
        kconv = Pinv @ kc
        conv_max = max(conv_max, float(np.max(np.abs(kconv - np.array(p['k_conventional'])))))
        dk_max = max(dk_max, float(np.max(np.abs(kc @ B - K[ix]))))
        s = fmt_pos(kconv)
        if s != p['label_crystal_frame'] or s != bp['special_points'][lab]['label_crystal_frame']:
            stop(f'{sid} {lab}: reproduced "{s}" != stored "{p["label_crystal_frame"]}"')
        if lab in seen:
            if seen[lab] != s:
                stop(f'{sid}: label {lab} at two positions')
            continue
        seen[lab] = s
        if lab != 'G':
            items.append(f'{lab} = {s}')
    if conv_max > 1e-9:
        stop(f'{sid}: k_conventional != P_inverse . k_crystal ({conv_max})')
    if dk_max > 2e-6:
        stop(f'{sid}: labelled k points differ from the bands.out k list by {dk_max} (2 pi/alat)')
    m = re.search(r"Here(?::)? (.*?)\. Label figures", bp['labels_note'])
    here = m.group(1) if m else ''
    here = here.replace("'", '')
    value = '; '.join(items)
    lot = (f"k path of the QE bands run (input; {bp['source']}); positions in units of the conventional reciprocal "
           f"vectors a*, b*, c* of the crystal frame (system_info.json frame: x || a, y in the a-b plane, z = x cross y)")
    src = (f"systems/{sid}/system_info.json (md5 {INPUTS[rel][:8]}; repo; qe.electronic.band_path) + "
           f"results/stage2/{sid}/bands.out (md5 {INPUTS[f'results/stage2/{sid}/bands.out'][:8]}; repo = archived "
           f"run copy, A5 section 7.1; k list check)")
    note = (f"k-point labels of {FIG[sid]} ({LABEL[sid]}, {SG[sid]}) in the crystal frame; Gamma (G) = origin, not "
            f"listed; path {bp['path']} (',' = jump, drawn A|B); the names are those of the source convention for the "
            f"lattice's standard cell and need not follow the crystal axes (system_info labels_note: {here}); each "
            f"position = label_crystal_frame of system_info.json, reproduced from k_conventional = P_inverse . "
            f"k_crystal (10 decimals) rounded once to 4 decimals (exact halves written /2); check: k_crystal . "
            f"(b1, b2, b3) of bands.out = the bands.out k list at every labelled path index (max |dk| "
            f"{dk_max:.1e} 2pi/alat, 7-decimal print); input definition, not a result; generator {GEN}")
    for t in (value, lot, src, note):
        if not t.isascii():
            stop(f'{sid}: non-ASCII text')
    return [sid, QUANTITY, value, '-', lot, src, DATE, PENDING, note], bp['path'], here, dk_max


def build():
    fill_kdp_md5()
    header, keys = pin_summary()
    rows, info = [], {}
    for sid in SYSTEMS:
        r, path, here, dk = system_row(sid)
        if (r[0], r[1]) in keys:
            stop(f'{r[0]} {r[1]} already in summary.csv')
        rows.append(r)
        info[sid] = (path, here, dk)
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator='\r\n')
    w.writerow(header)
    for r in rows:
        w.writerow(r)
    csv_text = buf.getvalue()
    csv_md5 = md5b(csv_text.encode())
    t = []
    a = t.append
    a('# SI Table S-k (draft): high-symmetry k-point labels of Fig. 2 and Fig. S1 in the crystal frame')
    a('')
    a(f'Generated by `{GEN}`; do not edit by hand. Each cell of the column *labels in the crystal frame* is the value '
      f'of one candidate row (system, `{QUANTITY}`) of `paper/figures/{F_CSV}` (md5 at generation, with '
      f'`{PENDING}`: {csv_md5}); in the TeX build it becomes `\\rv{{key}}` of that row once the rows are appended.')
    a('')
    a('The band paths use the labels of the source convention: the ASE `bandpath` labels (Setyawan and Curtarolo '
      '[ref]) for the monoclinic and face-centred orthorhombic lattices, and the Setyawan-Curtarolo orthorhombic P path '
      'for (SA)Cl, (SA)2SO4 and KDP-b. These names refer to the standard cell of each lattice type and need not follow '
      'the crystal axes. Positions are in units of the conventional reciprocal vectors a*, b*, c* of the crystal cell '
      '(frame x || a, y in the a-b plane, z = x cross y; for KDP-a the conventional Fdd2 cell, for (SA)NO3 the '
      'conventional C-centred cell); Gamma is the origin; a comma in the path is a jump (drawn A|B).')
    a('')
    a('| figure | system | space group | path | labels in the crystal frame (row value) |')
    a('|---|---|---|---|---|')
    for r in rows:
        sid = r[0]
        a(f'| {FIG[sid]} | {LABEL[sid]} | {SG[sid]} | `{info[sid][0]}` | {r[2]} |')
    a('')
    a('Checks (generator): every position reproduces the stored `label_crystal_frame` string of '
      '`systems/<ID>/system_info.json` from `k_conventional = P_inverse . k_crystal`; every labelled point equals the '
      'k list of `results/stage2/<ID>/bands.out` at its path index (max |dk| per system: ' +
      ', '.join(f'{LABEL[s]} {info[s][2]:.1e}' for s in SYSTEMS) + ' in units of 2 pi/alat).')
    a('')
    tab = '\n'.join(t)
    return csv_text, tab


def mask_commit(text):
    rows = list(csv.reader(io.StringIO(text, newline='')))
    return [r[:7] + [PENDING] + r[8:] if i else r for i, r in enumerate(rows)]


def check(csv_text, tab):
    bad = []
    for fn, new in ((F_CSV, csv_text), (F_TAB, tab)):
        p = os.path.join(FIGDIR, fn)
        if not os.path.isfile(p):
            bad.append(f'{fn}: missing')
            continue
        with open(p, 'rb') as f:
            old = f.read().decode()
        if fn == F_CSV:
            same = mask_commit(old) == mask_commit(new) and old.count('\r\n') == new.count('\r\n')
        else:
            same = old == new
        if not same:
            bad.append(f'{fn}: differs from the regenerated text')
    return bad


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group()
    g.add_argument('--check', action='store_true')
    g.add_argument('--commit', metavar='HASH')
    A = ap.parse_args()
    csv_text, tab = build()
    if A.check or A.commit:
        bad = check(csv_text, tab)
        if bad:
            stop('check FAILED:\n' + '\n'.join(bad))
        print(f'check OK: {F_CSV}, {F_TAB} = regenerated text (git_commit excepted)')
        if not A.commit:
            return
        h = A.commit
        if subprocess.run(['git', '-C', REPO, 'cat-file', '-e', f'{h}^{{commit}}']).returncode:
            stop(f'unknown commit {h}')
        errs = []
        for rel, m in list(INPUTS.items()) + [(GEN, md5(GEN))]:
            p = subprocess.run(['git', '-C', REPO, 'show', f'{h}:{rel}'], capture_output=True)
            if p.returncode or md5b(p.stdout) != m:
                errs.append(f'{rel}: not in {h} with md5 {m}')
        p = subprocess.run(['git', '-C', REPO, 'show', f'{h}:{SUMMARY}'], capture_output=True)
        if p.returncode or md5b(b''.join(p.stdout.splitlines(keepends=True)[:SUMMARY_LINES])) != SUMMARY_MD5:
            errs.append(f'{SUMMARY}: first {SUMMARY_LINES} lines differ in {h}')
        if errs:
            stop('commit check FAILED:\n' + '\n'.join(errs))
        rows = list(csv.reader(io.StringIO(csv_text, newline='')))
        buf = io.StringIO()
        w = csv.writer(buf, lineterminator='\r\n')
        for i, r in enumerate(rows):
            w.writerow(r if i == 0 else r[:7] + [h] + r[8:])
        with open(os.path.join(FIGDIR, F_CSV), 'w', newline='') as f:
            f.write(buf.getvalue())
        print(f'stamped git_commit = {h} in {F_CSV} ({len(rows) - 1} rows)')
        return
    for fn, t in ((F_CSV, csv_text), (F_TAB, tab)):
        with open(os.path.join(FIGDIR, fn), 'w', newline='') as f:
            f.write(t)
    print(f'wrote {F_CSV} ({csv_text.count(chr(13) + chr(10)) - 1} rows) and {F_TAB} in {FIGDIR}')


if __name__ == '__main__':
    main()
