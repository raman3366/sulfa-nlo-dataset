#!/usr/bin/env python3
"""Fig. 1: crystal packing of the five salts (geometry of record), drawn on the Pi from fig1_geometry.json.

Input: scripts/out/fig1_geometry.json, written on piserver by fig1_geometry.py (ASE 3.29.0) from the final frame of
results/stage1/<ID>/relax_fixedcell.out (fixed-cell PBE+D3(BJ) relax at the X-ray cell), md5 checked here.
Independent cross-check (no ASE): this script parses the same relax_fixedcell.out files itself (alat, crystal axes,
the 'Begin final coordinates' block) and requires every atom of the JSON to sit on an atom of the same element of its
own parse (minimum image, < 2e-3 A), with the right multiplicity, and every drawn bond to be shorter than 2.0 A.

Views (orthographic, painter's order, whole molecules whose centroid lies in the conventional cell):
  (SA)NO3 Cc, (SA)H2PO4 Pc : along b, i.e. the a-c (glide/mirror) plane in the page, a to the right;
  (SA)ClO4 P2_1            : along a, polar b axis up, c to the right;
  (SA)Cl Pbnb, (SA)2SO4 Pbcn: along a, c to the right (long axis), b up: the layers stack along c.
One length scale for all panels. Element colours (Jmol-like), unit-cell outline, axis letters; no numbers.
Round 2: the polar b axis of (SA)ClO4 (P2_1) is marked '(polar)' at its triad arrow (R1 n4).

Run on the Pi from the repository root:  python3 paper/figures/scripts/fig1_packing.py
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figcommon as fc  # noqa: E402

GEOM = os.path.join(fc.FIGDIR, 'scripts', 'out', 'fig1_geometry.json')
GEOM_MD5 = 'ecd7a91d03f6c07bf1d17206ebb599a4'   # piserver /data/work/s2_20261203/figures/out = Pi copy
GEOM_SCRIPT_MD5 = '109fc36c6db792df5a0b633588b14217'
BOHR_A = 0.529177210903
ORDER = ['SA_NO3', 'SA_H2PO4', 'SA_ClO4', 'SA_Cl', 'SA_SO4']
RELAX_MD5 = {
    'SA_NO3': '2ce0cff276a153c9cc63716217b55c57', 'SA_H2PO4': '1e45efc90714212d590ca2f01a9a420b',
    'SA_ClO4': 'd88d65da6f8533f81f751f27c0f37274', 'SA_Cl': 'ba8fe6ad0b46280a4be52fb716b7e845',
    'SA_SO4': '9533fb95ba8398690195044e3db3a035',
}
# view: (axis looked along, axis to the right); 'up' = right x view (right-handed screen)
VIEW = {'SA_NO3': ('b', 'a'), 'SA_H2PO4': ('b', 'a'), 'SA_ClO4': ('a', 'c'), 'SA_Cl': ('a', 'c'),
        'SA_SO4': ('a', 'c')}
TRIAD_ROOM, TRIAD_LEN = 3.4, 2.2  # A: free strip left of each drawing for the a/b/c triad
# polar axis fixed by symmetry, marked at its triad arrow: only P2_1 (point group 2, polar along the 2-fold axis b).
# Cc and Pc (point group m) have a polar plane, not an axis (their polar reference is the mean cation axis, a
# descriptor direction without a row, so it is not drawn); Pbnb and Pbcn are centrosymmetric.
POLAR_AXIS = {'SA_ClO4': 'b'}
ELEM = {  # colour, drawn radius (A)
    'H': ('#FFFFFF', 0.19), 'C': ('#8C8C8C', 0.33), 'N': ('#3050F8', 0.33), 'O': ('#E8251E', 0.32),
    'S': ('#F2CF30', 0.45), 'P': ('#FF8000', 0.45), 'Cl': ('#2DB82D', 0.47),
}


def own_parse(path):
    """alat, crystal axes and the final crystal coordinates of a pw.x relax output, without ASE."""
    lines = open(path).read().splitlines()
    alat = [float(l.split('=')[1].split()[0]) for l in lines if 'lattice parameter (alat)' in l][0] * BOHR_A
    i = [k for k, l in enumerate(lines) if 'crystal axes: (cart. coord. in units of alat)' in l][0]
    cell = np.array([[float(v) for v in lines[i + 1 + j].split('(')[2].split(')')[0].split()] for j in range(3)])
    cell *= alat
    b = [k for k, l in enumerate(lines) if 'Begin final coordinates' in l][-1]
    e = [k for k, l in enumerate(lines) if 'End final coordinates' in l][-1]
    el, fr = [], []
    for l in lines[b:e]:
        t = l.split()
        if len(t) >= 4 and t[0][0].isalpha() and t[0] not in ('ATOMIC_POSITIONS', 'Begin', 'End'):
            try:
                xyz = [float(v) for v in t[1:4]]
            except ValueError:
                continue
            el.append(''.join(c for c in t[0] if c.isalpha()))
            fr.append(xyz)
    return cell, el, np.array(fr)


def cross_check(sid, g):
    path = os.path.join(fc.ROOT, 'results/stage1', sid, 'relax_fixedcell.out')
    fc.checked(path, RELAX_MD5[sid], role=f'{sid} relax_fixedcell.out (geometry of record)')
    cell, el, fr = own_parse(path)
    pos = np.array(g['positions_A'])
    sym = g['symbols']
    if len(el) != g['natoms_calc']:
        sys.exit(f'{sid}: own parse {len(el)} atoms vs {g["natoms_calc"]}')
    inv = np.linalg.inv(cell)
    fj = pos @ inv
    count = np.zeros(len(el), int)
    dmax = 0.0
    for k in range(len(pos)):
        d = fj[k][None, :] - fr
        d -= np.rint(d)
        dist = np.linalg.norm(d @ cell, axis=1)
        dist[[e != sym[k] for e in el]] = np.inf
        j = int(np.argmin(dist))
        if dist[j] > 2e-3:
            sys.exit(f'{sid}: JSON atom {k} {sym[k]} has no partner ({dist[j]:.4f} A)')
        count[j] += 1
        dmax = max(dmax, float(dist[j]))
    mult = g['natoms_conv'] // g['natoms_calc']
    if not np.all(count == mult):
        sys.exit(f'{sid}: multiplicity {sorted(set(count))} vs {mult}')
    blen = [float(np.linalg.norm(pos[i] - pos[j])) for i, j in g['bonds']]
    if max(blen) > 2.0:
        sys.exit(f'{sid}: drawn bond of {max(blen):.3f} A')
    conv = np.array(g['cell_conventional_A'])
    vol_ratio = abs(np.linalg.det(conv) / np.linalg.det(cell))
    return {'system': sid, 'own_parse_atoms': len(el), 'json_atoms': len(pos), 'multiplicity': mult,
            'max_dist_json_vs_own_parse_A': round(dmax, 6), 'n_bonds': len(blen),
            'max_bond_A': round(max(blen), 4), 'min_bond_A': round(min(blen), 4),
            'conv_over_calc_volume': round(vol_ratio, 6)}


def basis(g, sid):
    cell = np.array(g['cell_conventional_A'])
    ax = {'a': cell[0], 'b': cell[1], 'c': cell[2]}
    v = ax[VIEW[sid][0]] / np.linalg.norm(ax[VIEW[sid][0]])
    r = ax[VIEW[sid][1]] - np.dot(ax[VIEW[sid][1]], v) * v
    r /= np.linalg.norm(r)
    up = np.cross(r, v)
    return cell, v, r, up


def main():
    plt = fc.setup_style()
    from matplotlib.patches import Circle
    from matplotlib.lines import Line2D
    fc.checked(GEOM, GEOM_MD5, role='fig1_geometry.json (piserver output, pulled back)')
    with open(GEOM) as f:
        G = json.load(f)
    if G['script_md5'] != GEOM_SCRIPT_MD5 or fc.md5_file(os.path.join(fc.FIGDIR, 'scripts', 'fig1_geometry.py')) \
            != GEOM_SCRIPT_MD5:
        sys.exit('fig1_geometry.py md5 differs from the one that wrote the JSON')
    checks = [cross_check(s, G['systems'][s]) for s in ORDER]

    # projected extents (A) per panel
    proj, ext = {}, {}
    for s in ORDER:
        g = G['systems'][s]
        cell, v, r, up = basis(g, s)
        pos = np.array(g['positions_A'])
        corners = np.array([i * cell[0] + j * cell[1] + k * cell[2] for i in (0, 1) for j in (0, 1) for k in (0, 1)])
        pts = np.vstack([pos, corners])
        xs, ys = pts @ r, pts @ up
        pad = 0.6
        ext[s] = (xs.min() - pad - TRIAD_ROOM, xs.max() + pad, ys.min() - pad, ys.max() + pad)
        proj[s] = (cell, v, r, up, pos)

    W = fc.W2
    left_m, gap = 3.0 * fc.MM, 5.0 * fc.MM
    rows = [['SA_NO3', 'SA_H2PO4', 'SA_ClO4'], ['SA_Cl', 'SA_SO4']]
    widths_A = [sum(ext[s][1] - ext[s][0] for s in row) for row in rows]
    scale = min((W - 2 * left_m - (len(row) - 1) * gap - (40 * fc.MM if k == 0 else 0)) / widths_A[k]
                for k, row in enumerate(rows))  # inches per A; top row keeps room for the legend
    heights = [max(ext[s][3] - ext[s][2] for s in row) * scale for row in rows]
    head = 7.8 * fc.MM
    H = sum(heights) + 2 * head + 2.5 * fc.MM
    fig = plt.figure(figsize=(W, H))
    letters = iter('abcde')
    y_top = H
    for k, row in enumerate(rows):
        y0 = y_top - head - heights[k]
        x0 = left_m
        for s in row:
            x1, x2, y1, y2 = ext[s]
            w, h = (x2 - x1) * scale, (y2 - y1) * scale
            ax = fig.add_axes([x0 / W, (y0 + heights[k] - h) / H, w / W, h / H])
            ax.set_xlim(x1, x2)
            ax.set_ylim(y1, y2)
            ax.set_aspect('equal')
            ax.axis('off')
            draw(ax, s, G['systems'][s], proj[s], scale, Circle)
            ax.text(0.0, 1.0 + 4.1 * fc.MM / h, f'({next(letters)})', transform=ax.transAxes, ha='left',
                    va='bottom', fontsize=8, fontweight='bold')
            ax.text(4.8 * fc.MM / w, 1.0 + 4.1 * fc.MM / h, f'{fc.LABELS[s]}, {fc.SPACEGROUP[s]}',
                    transform=ax.transAxes, ha='left', va='bottom', fontsize=7)
            ax.text(4.8 * fc.MM / w, 1.0 + 0.8 * fc.MM / h, r'view along $\mathit{%s}$' % VIEW[s][0],
                    transform=ax.transAxes, ha='left', va='bottom', fontsize=7, color='0.3')
            x0 += w + gap
        y_top = y0 - 2.5 * fc.MM if k == 0 else y0
    # element legend (top right)
    hs, ls = [], []
    for e in ('H', 'C', 'N', 'O', 'S', 'P', 'Cl'):
        col, rad = ELEM[e]
        hs.append(Line2D([], [], ls='none', marker='o', ms=max(3.0, 9.0 * rad), mfc=col, mec='0.2', mew=0.4))
        ls.append(e)
    fig.legend(hs, ls, loc='upper right', bbox_to_anchor=(1.0 - 2 * fc.MM / W, 1.0 - 1.5 * fc.MM / H), ncol=1,
               handletextpad=0.3, labelspacing=0.35, fontsize=7, title='Element', title_fontsize=7)
    pdf, png = fc.save(fig, 'fig1_packing')
    fc.write_json(os.path.join(fc.FIGDIR, 'scripts', 'out', 'fig1_check.json'),
                  {'cross_checks': checks, 'md5_log': fc.md5_log(), 'views': VIEW, 'ase': G['ase'],
                   'polar_axis_marked': POLAR_AXIS,
                   'scale_mm_per_A': round(scale / fc.MM, 4), 'fonts': fc.FONT_LOG,
                   'outputs': {os.path.basename(pdf): fc.md5_file(pdf), os.path.basename(png): fc.md5_file(png)}})
    print('ok', pdf, png, 'scale', round(scale / fc.MM, 3), 'mm/A')
    for c in checks:
        print(c)


def draw(ax, sid, g, pr, scale, Circle):
    cell, v, r, up, pos = pr
    sym = g['symbols']
    xy = np.c_[pos @ r, pos @ up]
    depth = pos @ v                      # larger = farther from the viewer
    order = np.argsort(-depth)           # far first
    z = np.empty(len(pos))
    z[order] = np.arange(len(pos))
    nb = {i: [] for i in range(len(pos))}
    for i, j in g['bonds']:
        nb[i].append(j)
        nb[j].append(i)
    lw_b = 0.55
    for i in range(len(pos)):
        for j in nb[i]:  # half bond i -> midpoint, drawn just below atom i
            m = 0.5 * (xy[i] + xy[j])
            ax.plot([xy[i, 0], m[0]], [xy[i, 1], m[1]], color='0.30', lw=lw_b, solid_capstyle='butt',
                    zorder=2 + 2 * z[i] - 0.5)
    for i in range(len(pos)):
        col, rad = ELEM[sym[i]]
        ax.add_patch(Circle(xy[i], rad, facecolor=col, edgecolor='0.2', lw=0.3, zorder=2 + 2 * z[i]))
    # unit-cell outline (all 12 edges, thin; drawn above the atoms, light)
    o = np.zeros(3)
    edges = []
    for a_ in range(3):
        others = [k for k in range(3) if k != a_]
        for s1 in (0, 1):
            for s2 in (0, 1):
                p0 = o + s1 * cell[others[0]] + s2 * cell[others[1]]
                edges.append((p0, p0 + cell[a_]))
    for p0, p1 in edges:
        ax.plot([p0 @ r, p1 @ r], [p0 @ up, p1 @ up], color='0.0', lw=0.5, zorder=1e5, alpha=0.75)
    # a/b/c triad in the free strip at the lower left: arrows along the two in-page axes (projected)
    x1, _ = ax.get_xlim()
    y1, _ = ax.get_ylim()
    names = 'abc'
    vname = VIEW[sid][0]
    dirs = []
    for k in range(3):
        if names[k] == vname:
            continue
        p = np.array([cell[k] @ r, cell[k] @ up])
        dirs.append((names[k], p / np.linalg.norm(p)))
    ox = x1 + 0.35 + TRIAD_LEN * max(0.0, max(-d[0] for _, d in dirs))
    oy = y1 + 0.35 + TRIAD_LEN * max(0.0, max(-d[1] for _, d in dirs))
    for nm, d in dirs:
        ax.annotate('', xy=(ox + TRIAD_LEN * d[0], oy + TRIAD_LEN * d[1]), xytext=(ox, oy),
                    arrowprops=dict(arrowstyle='-|>', lw=0.6, color='0.1', mutation_scale=5, shrinkA=0, shrinkB=0),
                    zorder=1e5)
        q = np.array([ox, oy]) + (TRIAD_LEN + 0.55) * d
        ax.text(q[0], q[1], r'$\mathit{%s}$' % nm, ha='center', va='center', fontsize=7, zorder=1e5 + 1)
        if POLAR_AXIS.get(sid) == nm:  # round 2 (R1 n4): the polar axis where symmetry fixes it (P2_1: b)
            ax.text(q[0] + 0.5, q[1], '(polar)', ha='left', va='center', fontsize=7, color='0.3',
                    zorder=1e5 + 1)


if __name__ == '__main__':
    main()
