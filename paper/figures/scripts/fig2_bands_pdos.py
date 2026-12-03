#!/usr/bin/env python3
"""Fig. 2 (five salts) and SI Fig. S3 (KDP-a, KDP-b): PBE band structures with fragment-resolved PDOS.

Bands: QE 7.5 bands.x output (SSSP US/PAW, PBE, on the PBE+D3(BJ) fixed-cell geometry), plotted as computed (no
rigid shift, D-13), energy zero = the union VBM of results/stage2/<ID>/band_edges.json (inventory A5 section 7; never
the nscf 'Fermi energy', I-15). High-symmetry positions from bands_pp.out; labels = the ASE standard path labels of
systems/<ID>/system_info.json (qe.electronic.band_path; 'G' = Gamma; a comma in the path = a jump, drawn 'A|B').
PDOS: the fragment curves of the S2 pdos track (analysis/s2_20261202/pdos/out/curves, route-B curves, D-12):
cation (SA+, or K+ for KDP) and anion; their energy zero is the DOS-set VBM, shifted here by
(VBM_dos - VBM_union) of the same band_edges.json so both panels share the union-VBM zero.
md5: every file checked against the A5 section 7.1 value and a second record (the repo or archive copy, or the pdos
track's MD5SUMS).

Run on the Pi from the repository root:  python3 paper/figures/scripts/fig2_bands_pdos.py
"""
import io
import json
import os
import sys
import tarfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figcommon as fc  # noqa: E402

R = fc.ROOT
A = fc.ARCH
CURVES = os.path.join(R, 'analysis/s2_20261202/pdos/out/curves')
CURVES_MD5 = os.path.join(CURVES, 'MD5SUMS')
PDOS_INPUTS = os.path.join(R, 'analysis/s2_20261202/pdos/inputs')
# A5 section 7.1 md5 (full) of the band files; second record noted per source
SRC = {
    'KDP_a_Fdd2': dict(gnu=('tar', 'results/stage2/KDP_a_Fdd2/pdos_projwfc.tar.gz', 'b50e419ace8290a29a39bf06637eb140',
                            'KDP_a_Fdd2.bands.dat.gnu', 'e92dea84fabb04a15828cfc9a6425191'),
                       pp=(f'{A}/r1_final/runs/KDP_a_Fdd2/02_qe_electronic/bands_pp.out',
                           '659b9e304e7a0a6261dbe2f7045935d8'),
                       arch_gnu=f'{A}/r1_final/runs/KDP_a_Fdd2/02_qe_electronic/KDP_a_Fdd2.bands.dat.gnu',
                       edges='3a4ee27f9c64781c13622c3c6a073a7a', gap_row=34),
    'KDP_b_ice': dict(gnu=('file', 'analysis/s2_20261202/pdos/inputs/KDP_b_ice/KDP_b_ice.bands.dat.gnu',
                           '3316cbd88523fe0cc789217ad05149c8'),
                      pp=(os.path.join(R, 'analysis/s2_20261202/pdos/inputs/KDP_b_ice/bands_pp.out'),
                          'ac3be2ceb6ac06d940fa69197ef729cc'),
                      arch_gnu=f'{A}/v1_runs/KDP_b_ice/02_qe_electronic/KDP_b_ice.bands.dat.gnu',
                      arch_pp=f'{A}/v1_runs/KDP_b_ice/02_qe_electronic/bands_pp.out',
                      edges='8911c0e317d1e88b1ec0e6cc9218b751', gap_row=35),
    'SA_NO3': dict(gnu=('tar', 'results/stage2/SA_NO3/pdos_projwfc.tar.gz', '7ad0b2fa386da2417e71c2ca74e1c524',
                        'SA_NO3.bands.dat.gnu', '2af806a74182b962ec8b3bc7a7e90263'),
                   pp=(f'{A}/v1_final/runs/SA_NO3/02_qe_electronic/bands_pp.out', '088cb98c1c378f814c07fbacce449032'),
                   arch_gnu=f'{A}/v1_final/runs/SA_NO3/02_qe_electronic/SA_NO3.bands.dat.gnu',
                   edges='c7703f36da3d3958068298f221dae6fe', gap_row=38),
    'SA_H2PO4': dict(gnu=('tar', 'results/stage2/SA_H2PO4/pdos_projwfc.tar.gz', '53de281e5d2e87244a94685baac4079a',
                          'SA_H2PO4.bands.dat.gnu', '50da306c1475c3fdc1b345dd0d187dc3'),
                     pp=(f'{A}/r1_final/runs/SA_H2PO4/02_qe_electronic/bands_pp.out',
                         '7e8a729faff80e150620a746e901d4d5'),
                     arch_gnu=f'{A}/r1_final/runs/SA_H2PO4/02_qe_electronic/SA_H2PO4.bands.dat.gnu',
                     edges='04521349dc5e1e104c70c7dab4fd5639', gap_row=37),
    'SA_ClO4': dict(gnu=('tar', 'results/stage2/SA_ClO4/pdos_projwfc.tar.gz', 'de46f4e3bf4b69c4862a6d2e841bb97e',
                         'SA_ClO4.bands.dat.gnu', '8d45ad59d2928b673e84c5732a791bf7'),
                    pp=(f'{A}/v1_final/runs/SA_ClO4/02_qe_electronic/bands_pp.out', 'f1318928be4ae50683b035ec7d890b83'),
                    arch_gnu=f'{A}/v1_final/runs/SA_ClO4/02_qe_electronic/SA_ClO4.bands.dat.gnu',
                    edges='3203e551192a6dd62a786d0bceca335d', gap_row=40),
    'SA_Cl': dict(gnu=('file', 'results/stage2/SA_Cl/SA_Cl.bands.dat.gnu', '792a9694d33d4503e408138eeced6a7d'),
                  pp=(os.path.join(R, 'results/stage2/SA_Cl/bands_pp.out'), '29f45082964df32617c3070580d6bca2'),
                  arch_gnu=f'{A}/r3_final/runs/SA_Cl/02_qe_electronic/SA_Cl.bands.dat.gnu',
                  arch_pp=f'{A}/r3_final/runs/SA_Cl/02_qe_electronic/bands_pp.out',
                  edges='ca97d1bdb3ee5d88ff543369f2ac761b', gap_row=58),
    'SA_SO4': dict(gnu=('file', 'results/stage2/SA_SO4/SA_SO4.bands.dat.gnu', '4ef0eb322d67283cb57e6df7589159b7'),
                   pp=(os.path.join(R, 'results/stage2/SA_SO4/bands_pp.out'), '5fe2612fd81e516e14d12d4efabdcb75'),
                   arch_gnu=f'{A}/r1_final/runs/SA_SO4/02_qe_electronic/SA_SO4.bands.dat.gnu',
                   arch_pp=f'{A}/r1_final/runs/SA_SO4/02_qe_electronic/bands_pp.out',
                   edges='ccc7f820f7667b88469b373f285869a8', gap_row=73),
}
BANDS_OUT_MD5 = {  # A5 section 7.1 (repo results/stage2/<ID>/bands.out = the archived run copy)
    'KDP_a_Fdd2': 'd169755f683f4b12c72c78e3a23044f6', 'KDP_b_ice': '7ebeb37d66d30d60ad9bec762a0cc735',
    'SA_NO3': 'ea9e1321cf895d07c252bf77f8c89530', 'SA_H2PO4': 'efcfe203d37658e67c3029a226cd92ed',
    'SA_ClO4': 'bde114a86082952e89f5d7c7913ab551', 'SA_Cl': 'b89ee342c2cfd9881940608e323f7665',
    'SA_SO4': 'c4e97b10f7ee6bc9bf5c9e547d82cd65',
}
CURVE_MD5 = {  # analysis/s2_20261202/pdos/README.md and out/curves/MD5SUMS
    'KDP_a_Fdd2': '311538451d18b7096f258d6a5ee507a4', 'KDP_b_ice': 'c124275482ef3ef4e4e2ede85f5d2819',
    'SA_NO3': 'c3d326361551a1f18b0415c4e20192e3', 'SA_H2PO4': 'c7f78a3e147d144a362913e5ed13cf5f',
    'SA_ClO4': 'b89fc5ee6bb63e8452e669337aff39e4', 'SA_Cl': 'b3d40391e16cdedf2979dbc3a71cf9fc',
    'SA_SO4': 'f2c2fdbe43b01a0d50e2521d045ecfb5',
}
LOG = []
KFS = 7.0             # k-point label font size (pt); VERIFY.md fix 6: nothing below 7 pt
FIG2_H_MM = 142       # Fig. 2 height (mm); taller than before so that the 7 pt k labels have room
FIGS3_H_MM = 72       # Fig. S3 height (mm)


def _gnu_bytes(sid):
    g = SRC[sid]['gnu']
    if g[0] == 'tar':
        tpath = os.path.join(R, g[1])
        fc.checked(tpath, g[2], role=f'{sid} pdos_projwfc tarball (A5 7.1)')
        with tarfile.open(tpath, 'r:gz') as t:
            b = t.extractfile(g[3]).read()
        if fc.md5_bytes(b) != g[4]:
            sys.exit(f'{sid}: tar member {g[3]} md5 {fc.md5_bytes(b)} != {g[4]}')
        src = f'{g[1]}:{g[3]}'
        expect = g[4]
    else:
        path = os.path.join(R, g[1])
        if g[1].startswith('analysis/s2_20261202/pdos/inputs/'):
            rel = g[1][len('analysis/s2_20261202/pdos/inputs/'):]
            fc.checked(path, g[2], os.path.join(PDOS_INPUTS, 'MD5SUMS'), rel, role=f'{sid} bands.dat.gnu')
        else:
            fc.checked(path, g[2], role=f'{sid} bands.dat.gnu (repo, A5 7.1)')
        with open(path, 'rb') as f:
            b = f.read()
        src, expect = g[1], g[2]
    # second record: the archived copy in the run folder is byte-identical
    arch_md5 = fc.md5_file(SRC[sid]['arch_gnu'])
    if arch_md5 != expect:
        sys.exit(f'{sid}: archive gnu md5 {arch_md5} != {expect}')
    LOG.append({'system': sid, 'bands_gnu': src, 'md5': expect, 'archive_copy': SRC[sid]['arch_gnu'],
                'archive_md5_equal': True})
    return b


def read_bands(sid):
    b = _gnu_bytes(sid)
    blocks, cur = [], []
    for line in b.decode().splitlines():
        s = line.split()
        if not s:
            if cur:
                blocks.append(np.array(cur))
                cur = []
            continue
        cur.append([float(s[0]), float(s[1])])
    if cur:
        blocks.append(np.array(cur))
    nk = {len(x) for x in blocks}
    if len(nk) != 1:
        sys.exit(f'{sid}: ragged bands {nk}')
    x = blocks[0][:, 0]
    E = np.array([blk[:, 1] for blk in blocks])  # (nbnd, nk), eV absolute
    return x, E


def read_kpath(sid, x_gnu, E):
    """x axis from the bands.out k list (cart., 2 pi/alat): cumulative |dk|, zero length across a path jump
    (n_to_next == 1 in system_info, = a comma in the path string). bands.x's own x (bands.dat.gnu, bands_pp.out)
    is only a cross-check: for SA_NO3 it stops advancing after the Y-X1 jump (last three segments collapsed)."""
    path = os.path.join(R, 'results/stage2', sid, 'bands.out')
    fc.checked(path, BANDS_OUT_MD5[sid], role=f'{sid} bands.out (A5 7.1)')
    lines = open(path).read().splitlines()
    i0 = [i for i, l in enumerate(lines) if 'number of k points=' in l][0]
    nk = int(lines[i0].split('=')[1].split()[0])
    k = np.array([[float(v) for v in l.split('(')[2].split(')')[0].split()] for l in lines[i0 + 2:i0 + 2 + nk]])
    # eigenvalues at every k point (bands.out, 4 decimals) vs the gnu file: same k order in both records
    starts = [i for i, l in enumerate(lines) if l.strip().startswith('k =') and 'bands (ev)' in l]
    if len(starts) != nk:
        sys.exit(f'{sid}: {len(starts)} eigenvalue blocks vs {nk} k points')
    EV = np.zeros((E.shape[0], nk))
    for kk, j in enumerate(starts):
        ev = []
        for l in lines[j + 1:]:
            if not l.strip():
                if ev:
                    break
                continue
            ev += [float(v) for v in l.replace('-', ' -').split()]
        EV[:, kk] = ev[:E.shape[0]]
    ev = EV[:, 0]
    dev_all = float(np.max(np.abs(EV - E)))
    if dev_all > 1.5e-4:
        sys.exit(f'{sid}: bands.out vs gnu eigenvalues differ by {dev_all}')
    info_path = os.path.join(R, 'systems', sid, 'system_info.json')
    with open(info_path) as f:
        bp = json.load(f)['qe']['electronic']['band_path']
    pts = bp['points']
    nto = [p['n_to_next'] for p in pts]
    hidx = np.r_[0, np.cumsum(nto[:-1])]
    if hidx[-1] != nk - 1 or nk != len(x_gnu):
        sys.exit(f'{sid}: k count {nk} vs path {hidx[-1] + 1} vs gnu {len(x_gnu)}')
    jumps = {int(hidx[i]) for i in range(len(pts) - 1) if nto[i] == 1}
    if len(jumps) != bp['path'].count(','):
        sys.exit(f'{sid}: {len(jumps)} jumps vs path {bp["path"]}')
    dk = np.linalg.norm(np.diff(k, axis=0), axis=1)
    for jj in jumps:
        dk[jj] = 0.0
    x = np.r_[0.0, np.cumsum(dk)]
    # bands_pp.out positions (bands.x) as a cross-check of the high-symmetry x
    pp_path, pp_md5 = SRC[sid]['pp']
    fc.checked(pp_path, pp_md5, role=f'{sid} bands_pp.out (A5 7.1)')
    if 'arch_pp' in SRC[sid] and fc.md5_file(SRC[sid]['arch_pp']) != pp_md5:
        sys.exit(f'{sid}: archive bands_pp md5 differs')
    xs_pp = [float(l.split('x coordinate')[1]) for l in open(pp_path) if 'high-symmetry point' in l]
    LOG.append({'system': sid, 'system_info': f'systems/{sid}/system_info.json',
                'system_info_md5': fc.md5_file(info_path), 'path': bp['path'],
                'labels': [p['label'] for p in pts], 'nk': nk, 'jumps_at_k_index': sorted(jumps),
                'max_abs_x_minus_bands_x_gnu': round(float(np.max(np.abs(x - x_gnu))), 5),
                'max_abs_hsym_x_minus_bands_pp': round(float(np.max(np.abs(x[hidx] - np.array(xs_pp)))), 5),
                'max_abs_k1_eig_bandsout_minus_gnu_eV': round(float(np.max(np.abs(ev - E[:, 0]))), 5),
                'max_abs_eig_bandsout_minus_gnu_all_k_eV': round(dev_all, 6)})
    ticks, tlabs = [], []
    for xv, p in zip(x[hidx], pts):
        lab = p['label']
        name = r'$\Gamma$' if lab == 'G' else (lab[0] + (r'$_{%s}$' % lab[1:] if len(lab) > 1 else ''))
        if ticks and abs(xv - ticks[-1]) < 1e-9:
            tlabs[-1] = tlabs[-1] + '|' + name
        else:
            ticks.append(xv)
            tlabs.append(name)
    return x, ticks, tlabs, sorted(jumps)


# k-label layout (round 2; R1 n1, R4 S7 / FINAL_CHECK 5.11: crowded labels on lower lines had no visible link to
# their point). Every label hangs from its high-symmetry point on a thin vertical leader line; a label is centered on
# its leader, or starts (left-aligned) or ends (right-aligned) at it. Points closer than KL_MERGE on paper (the
# (SA)NO3 Y-X1 segment, 0.0063 b*; the KDP-a T-X1 segment) share one stacked label, with one leader per point, in
# path order from top to bottom. Layout only: the positions on the path are unchanged.
KL_PAD = 2.0      # pt, axis to the top of the first label line (= the leader stub of a first-line label)
KL_GAP = 3.0      # pt, smallest horizontal gap between two labels on one line (about 1 mm)
KL_CLEAR = 0.8    # pt, smallest gap between a leader and a label it passes
KL_INSET = 0.3    # pt, a left/right-aligned label starts/ends this far beyond its leader
KL_MERGE = 2.5    # pt, points closer than this share one (stacked) label
KL_MAXLINE = 4    # label lines allowed below a band panel
KL_LEFT = -3.0    # pt, labels may start this far left of the axis (the y tick labels sit further left)


def _kl_box(it, k, a, lh):
    """Box (x0, x1, y0, y1) in pt of a label group: x from the axis left edge, y downwards from the axis."""
    top = KL_PAD + k * lh
    if a == 'c':
        x0 = 0.5 * (it['xs'][0] + it['xs'][-1]) - it['w'] / 2
    elif a == 'l':
        x0 = it['xs'][0] - KL_INSET
    else:
        x0 = it['xs'][-1] + KL_INSET - it['w']
    return x0, x0 + it['w'], top, top + it['h']


def _kl_in_bounds(it, o, lh, right):
    x0, x1, _, _ = _kl_box(it, *o, lh)
    return x0 >= KL_LEFT and x1 <= right


def _kl_pair_ok(a, oa, b, ob, lh):
    """Two placed label groups: boxes apart (on overlapping lines), and no leader of one passes the other's box."""
    x0, x1, y0, y1 = _kl_box(a, *oa, lh)
    u0, u1, v0, v1 = _kl_box(b, *ob, lh)
    if v0 < y1 and y0 < v1 and not (x1 + KL_GAP <= u0 or u1 + KL_GAP <= x0):
        return False
    # leaders of a run from the axis (y = 0) down to y0; those of b down to v0
    if v1 <= y0 and any(u0 - KL_CLEAR < x < u1 + KL_CLEAR for x in a['xs']):
        return False
    if y1 <= v0 and any(x0 - KL_CLEAR < x < x1 + KL_CLEAR for x in b['xs']):
        return False
    return True


def _kl_solve(items, lh, right):
    """Exact layout of one cluster of label groups (in path order) by dynamic programming over the sequence: the
    state is the placement of the earlier groups that can still interact with a later one. Cost, compared
    lexicographically: deepest line used, number of groups not centered on their leader, sum of lines.
    Deterministic (fixed option order, first minimum kept)."""
    n = len(items)
    opts = [(k, a) for k in range(KL_MAXLINE) for a in ('c', 'l', 'r')]

    def inter(p, q):  # p < q: can the two groups interact at all (any line, any alignment)?
        return items[q]['xs'][0] - items[p]['xs'][-1] < items[p]['w'] + items[q]['w'] + KL_GAP + KL_CLEAR

    active = [[p for p in range(i) if any(inter(p, q) for q in range(i, n))] for i in range(n + 1)]
    memo = {}

    def solve(i, pmax, state):
        if i == n:
            return (pmax, 0, 0), []
        key = (i, pmax, state)
        if key in memo:
            return memo[key]
        best = None
        placed = dict(state)
        for o in opts:
            k, a = o
            if k + items[i]['nl'] > KL_MAXLINE or not _kl_in_bounds(items[i], o, lh, right):
                continue
            if not all(_kl_pair_ok(items[p], placed[p], items[i], o, lh) for p in placed if inter(p, i)):
                continue
            nxt = dict(placed)
            nxt[i] = o
            sub = solve(i + 1, max(pmax, k + items[i]['nl'] - 1), tuple((p, nxt[p]) for p in active[i + 1]))
            if sub is None:
                continue
            c = (sub[0][0], (a != 'c') + sub[0][1], k + sub[0][2])
            if best is None or c < best[0]:
                best = (c, [o] + sub[1])
        memo[key] = best
        return best

    res = solve(0, 0, ())
    if res is None:
        sys.exit(f'k labels: no layout within {KL_MAXLINE} lines for {[it["lab"] for it in items]}')
    return res[1]


def _plain(lab):
    """Label as plain text for the check file ('$\\Gamma$' -> 'Gamma', 'F$_{1}$' -> 'F1')."""
    return lab.replace('$', '').replace('\\Gamma', 'Gamma').replace('_{', '').replace('}', '')


def place_klabels(fig, axb, axp, ticks, tlabs, fs):
    """Draw the k-point labels of a band panel with leader lines (see the comment above). Returns a layout record
    for the check file: label, line, alignment, and the rendered-geometry checks (no two labels overlap, every
    leader is vertical at its point and passes no other label)."""
    r = fig.canvas.get_renderer()
    ppx = 72.0 / fig.dpi
    pb, pp = axb.get_position(), axp.get_position()
    fw = fig.get_figwidth() * 72.0
    width = pb.width * fw
    right = (pp.x0 - pb.x0) * fw - 1.5  # labels stop short of the PDOS panel
    x0d, x1d = axb.get_xlim()
    xpt = [(xv - x0d) / (x1d - x0d) * width for xv in ticks]
    groups = [[0]]
    for i in range(1, len(ticks)):
        (groups[-1].append(i) if xpt[i] - xpt[groups[-1][-1]] < KL_MERGE else groups.append([i]))
    items = []
    for g in groups:
        lab = '\n'.join(tlabs[i] for i in g)
        t = fig.text(0, 0, lab, fontsize=fs, linespacing=1.15)
        bb = t.get_window_extent(r)
        t.remove()
        items.append({'xs': [xpt[i] for i in g], 'xd': [ticks[i] for i in g], 'lab': lab, 'nl': len(g),
                      'w': bb.width * ppx, 'h': bb.height * ppx})
    lh = max(it['h'] for it in items if it['nl'] == 1) + 0.6
    clusters, cur = [], [items[0]]
    for it in items[1:]:
        p = cur[-1]
        if it['xs'][0] - p['xs'][-1] < it['w'] + p['w'] + KL_GAP + KL_CLEAR:
            cur.append(it)
        else:
            clusters.append(cur)
            cur = [it]
    clusters.append(cur)
    for cl in clusters:
        for it, (k, a) in zip(cl, _kl_solve(cl, lh, right)):
            it['k'], it['a'] = k, a
    tr = axb.get_xaxis_transform()
    layout = []
    for it in items:
        k, a = it['k'], it['a']
        top = KL_PAD + k * lh
        xa = {'c': 0.5 * (it['xd'][0] + it['xd'][-1]), 'l': it['xd'][0], 'r': it['xd'][-1]}[a]
        it['text'] = axb.annotate(it['lab'], xy=(xa, 0.0), xycoords=tr,
                                  xytext=({'c': 0.0, 'l': -KL_INSET, 'r': KL_INSET}[a], -top),
                                  textcoords='offset points', ha={'c': 'center', 'l': 'left', 'r': 'right'}[a],
                                  va='top', fontsize=fs, linespacing=1.15, annotation_clip=False)
        it['leaders'] = [axb.annotate('', xy=(xv, 0.0), xycoords=tr, xytext=(0.0, -top), textcoords='offset points',
                                      annotation_clip=False,
                                      arrowprops=dict(arrowstyle='-', lw=0.4, color='0.55', shrinkA=0, shrinkB=0))
                         for xv in it['xd']]
        layout.append({'label': _plain(it['lab']).replace('\n', ' / '), 'line': k, 'align': a})
    # rendered-geometry check: text boxes do not overlap; every leader is vertical at its point, reaches its own
    # label and passes no other label
    fig.canvas.draw()
    tol = 0.05 / ppx
    bbs = [it['text'].get_window_extent(r) for it in items]
    for i, it in enumerate(items):
        for xv, ld in zip(it['xd'], it['leaders']):
            lx = tr.transform((xv, 0.0))[0]
            ap = ld.arrow_patch
            v = ap.get_transform().transform(ap.get_path().vertices)
            if np.max(np.abs(v[:, 0] - lx)) > 0.5 or abs(v[:, 1].min() - bbs[i].y1) > 0.6 / ppx:
                sys.exit(f"k labels: leader of {it['lab']} is not vertical at its point or misses its label")
            for j, b in enumerate(bbs):
                if j != i and b.x0 + tol < lx < b.x1 - tol and b.y0 > bbs[i].y1 + tol:
                    sys.exit(f"k labels: a leader of {it['lab']} crosses {items[j]['lab']}")
        for j in range(i + 1, len(items)):
            a, b = bbs[i], bbs[j]
            if a.x0 < b.x1 - tol and b.x0 < a.x1 - tol and a.y0 < b.y1 - tol and b.y0 < a.y1 - tol:
                sys.exit(f"k labels overlap: {it['lab']} / {items[j]['lab']}")
    return {'lines': max(it['k'] + it['nl'] for it in items), 'labels': layout, 'line_pitch_pt': round(lh, 3),
            'merged_points': [_plain(it['lab']).replace('\n', ' / ') for it in items if it['nl'] > 1],
            'checks': 'rendered: no overlap; leaders vertical at their points, reaching their labels, clear of others'}


def read_edges(sid):
    path = os.path.join(R, 'results/stage2', sid, 'band_edges.json')
    fc.checked(path, SRC[sid]['edges'], role=f'{sid} band_edges.json (A5 7.1 = row source)')
    with open(path) as f:
        d = json.load(f)
    vbm_u = d['union']['VBM_eV']
    vbm_dos = d['per_file'][f'results/stage2/{sid}/nscf_dos.out']['VBM_eV']
    return d, vbm_u, vbm_dos


def read_pdos(sid):
    path = os.path.join(CURVES, f'{sid}_fragment_pdos.dat')
    fc.checked(path, CURVE_MD5[sid], CURVES_MD5, f'{sid}_fragment_pdos.dat', role=f'{sid} fragment PDOS curves')
    a = np.loadtxt(path, comments='#')
    with open(path) as f:
        cols = [ln for ln in f if ln.startswith('# E_minus_VBM_eV')][0][1:].split()
    return {c: a[:, i] for i, c in enumerate(cols)}


def plot_system(fig, sub, sid, letter, emin, emax, label_y=True):
    import matplotlib.gridspec as gridspec
    inner = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=sub, width_ratios=[3.0, 1.1], wspace=0.16)
    axb = fig.add_subplot(inner[0])
    axp = fig.add_subplot(inner[1], sharey=axb)
    x_gnu, E = read_bands(sid)
    x, ticks, tlabs, jumps = read_kpath(sid, x_gnu, E)
    d, vbm_u, vbm_dos = read_edges(sid)
    nocc = d['nocc']
    Ez = E - vbm_u
    # check: gap row and the band-edge values of the plotted run
    r = fc.row(SRC[sid]['gap_row'], sid)
    path_vbm = Ez[:nocc].max()
    path_cbm = Ez[nocc:].min()
    chk = {'system': sid, 'nocc': nocc, 'union_VBM_eV': vbm_u, 'union_gap_eV': d['union']['gap_eV'],
           'gap_row': f'L{SRC[sid]["gap_row"]} {r[1]} {r[2]}',
           'union_gap_equals_row': f"{d['union']['gap_eV']:.4f}" == r[2],
           'path_VB_max_minus_union_VBM_eV': round(float(path_vbm), 5),
           'path_CB_min_minus_union_VBM_eV': round(float(path_cbm), 5),
           'pdos_shift_VBMdos_minus_VBMunion_eV': round(vbm_dos - vbm_u, 5)}
    if not chk['union_gap_equals_row']:
        sys.exit(f'{sid}: union gap {d["union"]["gap_eV"]} != row {r[2]}')
    LOG.append(chk)
    xb = x.copy()
    Eb = Ez.copy()
    for jj in sorted(jumps, reverse=True):  # a NaN between the two points of each jump: no line across it
        xb = np.insert(xb, jj + 1, np.nan)
        Eb = np.insert(Eb, jj + 1, np.nan, axis=1)
    for k in range(E.shape[0]):
        y = Ez[k]
        if y.max() < emin - 0.5 or y.min() > emax + 0.5:
            continue
        axb.plot(xb, Eb[k], color='0.15', lw=0.45)
    for t in ticks[1:-1]:
        axb.axvline(t, color='0.6', lw=0.4, zorder=0)
    axb.axhline(0, color='0.45', lw=0.5, ls=(0, (3, 2)), zorder=0)
    axb.set_xlim(x[0], x[-1])
    axb.set_ylim(emin, emax)
    axb.set_xticks([])
    axb.tick_params(axis='x', which='both', top=False, bottom=False)
    axb.minorticks_on()
    axb.tick_params(axis='x', which='minor', bottom=False, top=False)
    LOG.append({'system': sid, 'klabel_layout': place_klabels(fig, axb, axp, ticks, tlabs, KFS)})
    if label_y:
        axb.set_ylabel(r'$E - E_{\mathrm{VBM}}$ (eV)')
    # PDOS
    p = read_pdos(sid)
    e = p['E_minus_VBM_eV'] + (vbm_dos - vbm_u)
    m = (e >= emin - 0.2) & (e <= emax + 0.2)
    tot, cat, an = p['dos_total'][m], p['cation'][m], p['anion'][m]
    e = e[m]
    axp.fill_betweenx(e, 0, tot, color='0.86', lw=0, label='total')
    # anion: the color of the salt; for the KDP models (Fig. S3) the gray of the legend swatch (QA langsi-31, FIG-05)
    acol = '0.45' if sid in ('KDP_a_Fdd2', 'KDP_b_ice') else fc.COLORS[sid]
    axp.fill_betweenx(e, 0, an, color=acol, alpha=0.55, lw=0, label='anion')
    axp.plot(an, e, color=acol, lw=0.6)
    axp.plot(cat, e, color='0.1', lw=0.7, label='cation')
    axp.axhline(0, color='0.45', lw=0.5, ls=(0, (3, 2)), zorder=0)
    axp.set_xlim(0, 1.05 * tot.max())
    axp.set_xticks([])
    axp.tick_params(axis='y', which='both', labelleft=False)
    axp.set_xlabel('PDOS\n(arb. units)', fontsize=7, labelpad=2, linespacing=1.05)
    sg = fc.SPACEGROUP[sid]
    axb.text(0.0, 1.03, f'({letter})', transform=axb.transAxes, ha='left', va='bottom', fontsize=8,
             fontweight='bold')
    axb.text(0.12, 1.03, f'{fc.LABELS[sid]}, {sg}', transform=axb.transAxes, ha='left', va='bottom',
             fontsize=7)
    return axb, axp


def legend_axes(fig, sub, anion_color='0.5', cation_label='cation (SA$^{+}$)', anion_label='anion'):
    # ion charges as $^{+}$ / $^{-}$ (in braces): mathtext then adds no binary-operator space after the sign
    # (VERIFY_round2 minor note: 'cation (SA+ )'); the same in the Fig. S3 legend below
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    ax = fig.add_subplot(sub)
    ax.axis('off')
    hs = [Patch(facecolor='0.86', edgecolor='none'),
          Line2D([], [], color='0.1', lw=0.7),
          Patch(facecolor=anion_color, alpha=0.55, edgecolor=anion_color, lw=0.6)]
    ax.legend(hs, ['total DOS', cation_label, anion_label + ' (color of the salt)'], loc='center left',
              fontsize=7, handlelength=1.8, labelspacing=0.5, title='PDOS (PBE, Löwdin; arb. units)',
              title_fontsize=7)
    return ax


def main():
    plt = fc.setup_style()
    # ---- main Fig. 2: five salts
    fig = plt.figure(figsize=(fc.W2, FIG2_H_MM * fc.MM))
    gs = fig.add_gridspec(2, 3, left=0.058, right=0.99, bottom=0.085, top=0.955, wspace=0.20, hspace=0.36)
    salts = ['SA_NO3', 'SA_H2PO4', 'SA_ClO4', 'SA_Cl', 'SA_SO4']
    for k, sid in enumerate(salts):
        plot_system(fig, gs[k // 3, k % 3], sid, 'abcde'[k], -4.0, 6.0, label_y=(k % 3 == 0))
    legend_axes(fig, gs[1, 2])
    pdf, png = fc.save(fig, 'fig2_bands_pdos')
    out = {'fig2': {os.path.basename(pdf): fc.md5_file(pdf), os.path.basename(png): fc.md5_file(png)}}
    plt.close(fig)
    # ---- SI Fig. S3: KDP-a, KDP-b
    fig = plt.figure(figsize=(140 * fc.MM, FIGS3_H_MM * fc.MM))  # Elsevier 1.5-column width
    gs = fig.add_gridspec(1, 2, left=0.085, right=0.99, bottom=0.165, top=0.915, wspace=0.20)
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    for k, sid in enumerate(['KDP_a_Fdd2', 'KDP_b_ice']):
        axb, axp = plot_system(fig, gs[0, k], sid, 'ab'[k], -4.0, 8.0, label_y=(k == 0))
        if k == 0:  # one legend, in the empty gap region of the KDP-a band panel (white box over the k lines)
            leg = axb.legend([Patch(facecolor='0.86', edgecolor='none'), Line2D([], [], color='0.1', lw=0.7),
                              Patch(facecolor='0.45', alpha=0.55, edgecolor='0.45', lw=0.6)],
                             ['total DOS', r'cation (K$^{+}$)', r'anion (H$_2$PO$_4^{-}$, shaded)'],
                             loc='center', bbox_to_anchor=(0.5, 0.52), handlelength=1.6, labelspacing=0.35,
                             title='PDOS (PBE, Löwdin; arb. units)', frameon=True, framealpha=1.0,
                             facecolor='white', edgecolor='none', borderpad=0.5)
            leg.set_zorder(5)
    pdf2, png2 = fc.save(fig, 'figS3_kdp_bands_pdos')
    out['figS3'] = {os.path.basename(pdf2): fc.md5_file(pdf2), os.path.basename(png2): fc.md5_file(png2)}
    fc.write_json(os.path.join(fc.FIGDIR, 'scripts', 'out', 'fig2_check.json'),
                  {'checks': LOG, 'md5_log': fc.md5_log(), 'outputs': out, 'fonts': fc.FONT_LOG,
                   'size_mm': {'fig2': [190, FIG2_H_MM], 'figS3': [140, FIGS3_H_MM]}})
    print('ok', pdf, png, pdf2, png2)


if __name__ == '__main__':
    main()
