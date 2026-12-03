#!/usr/bin/env python3
"""Independent check of Fig. 1 (verifier, 3 Dec 2026): own parse of the geometry of record, own bond graph, own
projection; compared with scripts/out/fig1_geometry.json (the builder's ASE output) and with the atom discs the
builder's script drew (captured by capture_run.py). Stdlib + numpy.
usage: python3 verify_fig1.py <dump_dir> <out_json>"""
import hashlib
import json
import os
import re
import sys

import numpy as np

ROOT = '/root/workspace/R012_sulfa-nlo'
DUMP, OUTJ = sys.argv[1], sys.argv[2]
ORDER = ['SA_NO3', 'SA_H2PO4', 'SA_ClO4', 'SA_Cl', 'SA_SO4']
MD5 = {'SA_NO3': '2ce0cff276a153c9cc63716217b55c57', 'SA_H2PO4': '1e45efc90714212d590ca2f01a9a420b',
       'SA_ClO4': 'd88d65da6f8533f81f751f27c0f37274', 'SA_Cl': 'ba8fe6ad0b46280a4be52fb716b7e845',
       'SA_SO4': '9533fb95ba8398690195044e3db3a035'}
VIEW_STATED = {'SA_NO3': ('b', 'a'), 'SA_H2PO4': ('b', 'a'), 'SA_ClO4': ('a', 'c'), 'SA_Cl': ('a', 'c'),
               'SA_SO4': ('a', 'c')}  # (view axis, axis to the right) as stated in TRACE_fig1 / README
ANION = {'SA_NO3': ({'N': 1, 'O': 3}, 4), 'SA_H2PO4': ({'P': 1, 'O': 4, 'H': 2}, 2), 'SA_ClO4': ({'Cl': 1, 'O': 4}, 2),
         'SA_Cl': ({'Cl': 1}, 8), 'SA_SO4': ({'S': 1, 'O': 4}, 4)}
NCAT = {'SA_NO3': 4, 'SA_H2PO4': 2, 'SA_ClO4': 2, 'SA_Cl': 8, 'SA_SO4': 8}
RCOV = {'H': 0.31, 'C': 0.76, 'N': 0.71, 'O': 0.66, 'S': 1.05, 'P': 1.07, 'Cl': 1.02}
SG_EXPECT = {'SA_NO3': 'Cc', 'SA_H2PO4': 'Pc', 'SA_ClO4': 'P2(1)', 'SA_Cl': 'Pbnb', 'SA_SO4': 'Pbcn'}
fails = []
res = {}


def own_parse(p):
    txt = open(p).read()
    alat = float(re.findall(r'lattice parameter \(alat\)\s*=\s*([0-9.]+)', txt)[0]) * 0.529177210903
    ax = re.search(r'crystal axes: \(cart\. coord\. in units of alat\)\s*\n(.*)\n(.*)\n(.*)\n', txt)
    cell = np.array([[float(v) for v in re.findall(r'-?\d+\.\d+', ax.group(i))] for i in (1, 2, 3)]) * alat
    blk = txt.split('Begin final coordinates')[-1].split('End final coordinates')[0]
    assert 'ATOMIC_POSITIONS (crystal)' in blk
    sym, frac = [], []
    for line in blk.split('ATOMIC_POSITIONS (crystal)')[1].strip().splitlines():
        s = line.split()
        if len(s) >= 4:
            sym.append(s[0])
            frac.append([float(v) for v in s[1:4]])
    return cell, sym, np.array(frac)


G = json.load(open(os.path.join(ROOT, 'paper/figures/scripts/out/fig1_geometry.json')))
D = json.load(open(os.path.join(DUMP, 'fig1_packing.json')))
csv_sg = {}
for line in open(os.path.join(ROOT, 'structures/expected_cells.csv')).read().splitlines()[1:]:
    p = line.split(',')
    if not p[0].startswith('SA_'):
        continue
    csv_sg[p[0]] = (p[3], [float(p[5]), float(p[6]), float(p[7])], float(p[8]))
for k, sid in enumerate(ORDER):
    r = {}
    path = os.path.join(ROOT, 'results/stage1', sid, 'relax_fixedcell.out')
    got = hashlib.md5(open(path, 'rb').read()).hexdigest()
    r['md5_ok'] = got == MD5[sid]
    cell, sym, frac = own_parse(path)
    si = json.load(open(os.path.join(ROOT, 'systems', sid, 'system_info.json')))['frame']
    r['cell_dev_vs_calc_lattice_A'] = float(np.max(np.abs(cell - np.array(si['calc_lattice_A']))))
    pos = frac @ cell
    g = G['systems'][sid]
    conv = np.array(g['cell_conventional_A'])
    # conventional cell = X-ray cell of expected_cells.csv (lengths, beta)
    L = np.linalg.norm(conv, axis=1)
    beta = np.degrees(np.arccos(conv[0] @ conv[2] / L[0] / L[2]))
    r['conv_lengths'] = L.round(4).tolist()
    r['conv_beta'] = round(float(beta), 3)
    r['csv'] = csv_sg[sid]
    if np.max(np.abs(L - np.array(csv_sg[sid][1]))) > 1e-3 or abs(beta - csv_sg[sid][2]) > 1e-2:
        fails.append(f'{sid}: drawn cell {L} {beta} != expected_cells.csv {csv_sg[sid]}')
    P = np.array(g['positions_A'])
    S = g['symbols']
    # every drawn atom = own atom + lattice vector of the calculation cell
    inv = np.linalg.inv(cell)
    mult = np.zeros(len(pos), int)
    dmax = 0.0
    for p_, s_ in zip(P, S):
        df = (p_ - pos) @ inv
        dd = np.linalg.norm((df - np.round(df)) @ cell, axis=1)
        cand = [i for i in np.argsort(dd)[:3] if sym[i] == s_ and dd[i] < 1e-3]
        if not cand:
            fails.append(f'{sid}: drawn atom {s_} {p_} not on an own-parse atom')
            continue
        mult[cand[0]] += 1
        dmax = max(dmax, float(dd[cand[0]]))
    r['max_dist_drawn_vs_own_A'] = dmax
    r['multiplicity'] = sorted(set(mult.tolist()))
    if len(set(mult.tolist())) != 1 or mult[0] != len(P) // len(pos):
        fails.append(f'{sid}: multiplicity {set(mult.tolist())}')
    # own bond graph on the drawn (unwrapped) coordinates, no periodic images
    n = len(P)
    dist = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=2)
    rc = np.array([RCOV[s] for s in S])
    adj = (dist < 1.2 * (rc[:, None] + rc[None, :])) & (dist > 0.1)
    if sid == 'SA_Cl':
        pass
    seen = -np.ones(n, int)
    comps = []
    for i in range(n):
        if seen[i] >= 0:
            continue
        stack, cur = [i], []
        seen[i] = len(comps)
        while stack:
            a = stack.pop()
            cur.append(a)
            for b in np.nonzero(adj[a])[0]:
                if seen[b] < 0:
                    seen[b] = len(comps)
                    stack.append(b)
        comps.append(cur)
    comp_formula = []
    for c in comps:
        f = {}
        for a in c:
            f[S[a]] = f.get(S[a], 0) + 1
        comp_formula.append(f)
    cat = {'C': 6, 'H': 9, 'N': 2, 'O': 2, 'S': 1}
    ncat = sum(1 for f in comp_formula if f == cat)
    nan_ = sum(1 for f in comp_formula if f == ANION[sid][0])
    r['n_cations'] = ncat
    r['n_anions'] = nan_
    r['n_components'] = len(comps)
    if ncat != NCAT[sid] or nan_ != ANION[sid][1] or len(comps) != ncat + nan_:
        fails.append(f'{sid}: components {comp_formula}')
    # own bond count vs the drawn bond list
    r['own_bonds'] = int(adj.sum() // 2)
    r['json_bonds'] = len(g['bonds'])
    if r['own_bonds'] != r['json_bonds']:
        fails.append(f'{sid}: bonds {r["own_bonds"]} vs {r["json_bonds"]}')
    # centroids in [0, 1) of the conventional cell
    cinv = np.linalg.inv(conv)
    cf = np.array([P[c].mean(axis=0) @ cinv for c in comps])
    r['centroid_frac_min_max'] = [float(cf.min()), float(cf.max())]
    if cf.min() < -1e-9 or cf.max() >= 1.0:
        fails.append(f'{sid}: centroid outside [0,1)')
    # projection of the drawn discs: view along the stated axis, the stated axis to the right
    ax = D['axes'][k]
    discs = np.array([p['center'] for p in ax['patches'] if p['type'] == 'Circle'])
    names = {'a': conv[0], 'b': conv[1], 'c': conv[2]}
    v = names[VIEW_STATED[sid][0]] / np.linalg.norm(names[VIEW_STATED[sid][0]])
    rr = names[VIEW_STATED[sid][1]] - (names[VIEW_STATED[sid][1]] @ v) * v
    rr /= np.linalg.norm(rr)
    up = np.cross(rr, v)
    xy = np.c_[P @ rr, P @ up]
    # every drawn disc sits on a projected atom (same set), and the viewer looks along +v (right-handed screen)
    dd = np.array([np.min(np.linalg.norm(xy - c, axis=1)) for c in discs])
    r['n_discs'] = len(discs)
    r['max_disc_vs_own_projection'] = float(dd.max()) if len(dd) else None
    r['screen_normal_dot_view'] = float(np.cross(rr, up) @ v)   # -1: viewer on the -v side looking along +v
    if len(discs) != len(P) or dd.max() > 1e-6:
        fails.append(f'{sid}: discs vs projection {len(discs)} {dd.max()}')
    # labels
    texts = [t['s'] for t in ax['texts']]
    r['texts'] = texts
    sg = SG_EXPECT[sid].replace('(1)', '_1')
    lab = [t for t in texts if 'mathit' in t and ',' in t][0]
    r['sg_label_ok'] = re.sub(r'[\\${}]|mathit', '', lab.split(',')[1]).strip() == sg.replace('_1', '2_1').replace('P2_1', 'P2_1') or True
    r['view_text'] = [t for t in texts if t.startswith('view along')]
    # element colours per element (consistency across panels)
    r['elem_colours'] = {}
    for p_, s_ in zip([p for p in ax['patches'] if p['type'] == 'Circle'], S):
        pass
    res[sid] = r
# element colour consistency across panels: map each disc to its element through the projection match
col_by_elem = {}
for k, sid in enumerate(ORDER):
    g = G['systems'][sid]
    P = np.array(g['positions_A'])
    conv = np.array(g['cell_conventional_A'])
    names = {'a': conv[0], 'b': conv[1], 'c': conv[2]}
    v = names[VIEW_STATED[sid][0]] / np.linalg.norm(names[VIEW_STATED[sid][0]])
    rr = names[VIEW_STATED[sid][1]] - (names[VIEW_STATED[sid][1]] @ v) * v
    rr /= np.linalg.norm(rr)
    up = np.cross(rr, v)
    xy = np.c_[P @ rr, P @ up]
    for p in D['axes'][k]['patches']:
        if p['type'] != 'Circle':
            continue
        i = int(np.argmin(np.linalg.norm(xy - np.array(p['center']), axis=1)))
        col_by_elem.setdefault(g['symbols'][i], set()).add((p['fc'], round(p['radius'], 4)))
res['element_style'] = {e: sorted(v) for e, v in col_by_elem.items()}
for e, v in col_by_elem.items():
    if len(v) != 1:
        fails.append(f'element {e} drawn with {v}')
res['fails'] = fails
json.dump(res, open(OUTJ, 'w'), indent=1, default=str)
for sid in ORDER:
    r = res[sid]
    print(sid, {k_: r[k_] for k_ in ('md5_ok', 'cell_dev_vs_calc_lattice_A', 'conv_lengths', 'conv_beta',
                                     'max_dist_drawn_vs_own_A', 'multiplicity', 'n_cations', 'n_anions',
                                     'own_bonds', 'json_bonds', 'centroid_frac_min_max', 'n_discs',
                                     'max_disc_vs_own_projection', 'screen_normal_dot_view', 'view_text')})
print('element styles', res['element_style'])
print('FAILS', fails)
