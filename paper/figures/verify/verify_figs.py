#!/usr/bin/env python3
"""Independent verification of the S2 figures track (verifier, 3 Dec 2026).

Own code, own parsers; nothing is imported from paper/figures/scripts. It
  1. parses A5 Appendix A and section 7.1 itself and md5-checks every primary file the figures read, against A5 and
     against every archived MD5SUMS* list found next to the file (path-resolved match, not a prefix table);
  2. recomputes principal n / Delta n (linopt block 2, symmetric 3x3 Re eps, eigvalsh), |d| and Re d
     (0.25 x ChiTot column 3), KDP-a d36/d14 in the tetragonal frame (rotation from system_info.json), the SA_ClO4
     band trend, the PBE band structures (bands.out k list + eigenvalues, band_edges.json) and the PDOS shift;
  3. compares every recomputed curve, point by point, with the data the builder's scripts actually drew (captured by
     capture_run.py from an unchanged run in a sandbox mirror), and every headline value with its summary.csv row;
  4. checks the colour/line-style encoding per system across all figures.
usage: python3 verify_figs.py <dump_dir> <out_json>
Stdlib + numpy only (the Pi's python3: numpy 1.26.4).
"""
import csv
import hashlib
import io
import json
import os
import re
import sys
import tarfile

import numpy as np

ROOT = '/root/workspace/R012_sulfa-nlo'
ARCH = '/root/sulfa-nlo-archive'
A5 = os.path.join(ROOT, 'reports/s2_20261202/inventory/A5_spectra_sources.md')
HC = 1239.84198
DUMP, OUTJ = sys.argv[1], sys.argv[2]
RES = {'fail': [], 'notes': []}


def fail(msg):
    RES['fail'].append(msg)
    print('FAIL', msg)


def md5f(p):
    h = hashlib.md5()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


# ------------------------------------------------------------------ summary.csv (own reader)
_raw = open(os.path.join(ROOT, 'results/summary.csv'), 'rb').read()
_lines = _raw.splitlines(keepends=True)
RES['summary_md5'] = hashlib.md5(_raw).hexdigest()
RES['summary_lines'] = len(_lines)
if RES['summary_md5'] != 'e9da6ff2addd8b5ff142fc9621ddac94' or len(_lines) != 1099:
    fail('summary.csv changed')


def row(L):
    return next(csv.reader(io.StringIO(_lines[L - 1].decode('utf-8').rstrip('\r\n'))))


def rv(L, idx=None):
    v = row(L)[2]
    return v.split('/')[idx] if idx is not None else v


# ------------------------------------------------------------------ A5 parse (own)
a5txt = open(A5).read()
RES['A5_md5'] = md5f(A5)
APP = {}
for sec in re.split(r'^#### ', a5txt, flags=re.M)[1:]:
    title = sec.splitlines()[0]
    m = re.search(r'Directory: `([^`]+)`', sec)
    lin, shg = {}, {}
    for line in sec.splitlines():
        m1 = re.match(r'\| (\d\d) \| `([^`]+-linopt\.out)` \| \d+ \| `([0-9a-f]{32})` \|', line)
        m2 = re.match(r'\| (\d\d\d) \| `([^`]+-ChiTotRe\.out)` \| `([0-9a-f]{32})` \| `([0-9a-f]{32})` \|', line)
        if m1:
            lin[m1.group(1)] = (m1.group(2), m1.group(3))
        if m2:
            shg[m2.group(1)] = (m2.group(2), m2.group(3), m2.group(4))
    APP[title] = {'dir': m.group(1), 'lin': lin, 'shg': shg}
SEC = {}
for t in APP:
    for s, pat in (('KDP_a_Fdd2', 'KDP_a_Fdd2 — production_ar1083'), ('KDP_b_ice', 'KDP_b_ice — production_ar1083'),
                   ('SA_NO3', 'SA_NO3 — production_ar1083'), ('SA_H2PO4', 'SA_H2PO4 — production_ar1083'),
                   ('SA_ClO4', 'SA_ClO4 — a8_ar1083'), ('SA_Cl', 'SA_Cl — v4'), ('SA_SO4', 'SA_SO4 — v4')):
        if pat in t:
            SEC[s] = APP[t]
assert len(SEC) == 7, SEC.keys()


def lists_for(path):
    """Every archived MD5SUMS* entry that resolves to `path` (lists in the file's folder and up to 5 parents)."""
    hits = []
    d = os.path.dirname(path)
    for _ in range(6):
        try:
            names = os.listdir(d)
        except OSError:
            break
        for n in names:
            if n.startswith('MD5SUMS'):
                lp = os.path.join(d, n)
                with open(lp, errors='replace') as f:
                    for line in f:
                        p = line.strip().split(None, 1)
                        if len(p) == 2 and re.fullmatch(r'[0-9a-f]{32}', p[0]):
                            rel = p[1].lstrip('*')
                            if os.path.normpath(os.path.join(d, rel)) == os.path.normpath(path):
                                hits.append((lp, p[0]))
        if d == ARCH:
            break
        d = os.path.dirname(d)
    return hits


MD5LOG = []


def check_src(path, a5md5=None, need_list=True, role=''):
    got = md5f(path)
    lst = lists_for(path) if path.startswith(ARCH) else []
    ok = True
    if a5md5 and got != a5md5:
        fail(f'md5 {path} {got} != A5 {a5md5}')
        ok = False
    if need_list:
        if not lst:
            fail(f'no archived list entry for {path}')
            ok = False
        for lp, m in lst:
            if m != got:
                fail(f'md5 {path} {got} != list {lp} {m}')
                ok = False
    MD5LOG.append({'role': role, 'path': path, 'md5': got, 'A5': a5md5, 'lists': lst, 'ok': ok})
    return path


# ------------------------------------------------------------------ linear optics
def linopt_blocks(path):
    blocks, cur, heads = [], [], []
    for line in open(path):
        s = line.strip()
        if s.startswith('#'):
            heads.append(s)
        if not s or s.startswith('#'):
            if cur:
                blocks.append(np.array(cur, float))
                cur = []
            continue
        cur.append(s.split())
    if cur:
        blocks.append(np.array(cur, float))
    return blocks, heads


def header_scissor(path):
    for line in open(path):
        m = re.search(r'scissors shift:\s*([0-9.E+-]+)', line)
        if m:
            return float(m.group(1))
    return None


SCISSOR_HA = {'KDP_a_Fdd2': 0.0665493, 'KDP_b_ice': 0.0642709, 'SA_NO3': 0.0597507, 'SA_H2PO4': 0.044926,
              'SA_ClO4': 0.0440294, 'SA_Cl': 0.051269, 'SA_SO4': 0.0512653}
DELTA_ROW = {'KDP_a_Fdd2': 162, 'KDP_b_ice': 161, 'SA_NO3': 153, 'SA_H2PO4': 151, 'SA_ClO4': 152, 'SA_Cl': 156,
             'SA_SO4': 159}


def principal(sid):
    sec = SEC[sid]
    idx = {'11': (0, 0), '12': (0, 1), '13': (0, 2), '22': (1, 1), '23': (1, 2), '33': (2, 2)}
    E = None
    M = None
    IM = None
    for c, (i, j) in idx.items():
        fn, m = sec['lin'][c]
        p = check_src(os.path.join(sec['dir'], fn), m, role=f'{sid} linopt {c}')
        b, heads = linopt_blocks(p)
        assert len(b) == 7, (p, len(b))
        hb = [h for h in heads if 'Energy' in h]
        assert 'Im(eps' in hb[0] and 'Re(eps' in hb[1], hb[:2]
        sc = header_scissor(p)
        if abs(sc - SCISSOR_HA[sid]) > 5e-8:
            fail(f'{sid} {c} scissor {sc}')
        if E is None:
            E = b[1][:, 0]
            M = np.zeros((len(E), 3, 3))
            IM = np.zeros((len(E), 3, 3))
        assert np.array_equal(E, b[1][:, 0]) and np.array_equal(E, b[0][:, 0])
        M[:, i, j] = M[:, j, i] = b[1][:, 1]
        IM[:, i, j] = IM[:, j, i] = b[0][:, 1]
    w = np.linalg.eigvalsh(M)
    with np.errstate(invalid='ignore'):
        n = np.sqrt(w)
    return E, n, IM


LIN_ROWS = {'KDP_a_Fdd2': (702, 703, 167, 168), 'KDP_b_ice': (711, 712, 200, 201), 'SA_NO3': (731, 732, 183, 184),
            'SA_H2PO4': (738, 739, 172, 173), 'SA_ClO4': (746, 747, 326, 327), 'SA_Cl': (754, 755, 349, 350),
            'SA_SO4': (761, 762, 544, 545)}
ORDER = ['SA_NO3', 'SA_H2PO4', 'SA_ClO4', 'SA_Cl', 'SA_SO4', 'KDP_a_Fdd2', 'KDP_b_ice']
fig3 = json.load(open(os.path.join(DUMP, 'fig3_linear_dispersion.json')))
RES['fig3'] = []
for k, sid in enumerate(ORDER):
    E, n, IM = principal(sid)
    # scissor = Delta_HSE^NC row in eV
    if f'{SCISSOR_HA[sid] * 27.211386:.4f}' != rv(DELTA_ROW[sid]):
        fail(f'{sid} scissor vs Delta row L{DELTA_ROW[sid]}')
    rec = {'system': sid}
    for lam, Ln, Ld in ((1064.0, LIN_ROWS[sid][0], LIN_ROWS[sid][2]), (532.0, LIN_ROWS[sid][1], LIN_ROWS[sid][3])):
        nv = [np.interp(HC / lam, E, n[:, j]) for j in range(3)]
        dv = np.interp(HC / lam, E, n[:, 2] - n[:, 0])
        sn = '/'.join(f'{v:.5f}' for v in nv)
        sd = f'{dv:.5f}'
        rec[f'{int(lam)}'] = {'n': sn, 'row_n': rv(Ln), 'dn': sd, 'row_dn': rv(Ld)}
        if sn != rv(Ln) or sd != rv(Ld):
            fail(f'{sid} {lam}: n {sn} vs L{Ln} {rv(Ln)}; dn {sd} vs L{Ld} {rv(Ld)}')
    # window 250-2000 nm: no NaN, n ascending
    sel = (HC / E >= 250) & (HC / E <= 2000)
    rec['nan_in_window'] = bool(np.isnan(n[sel]).any())
    rec['max_absIm_250nm'] = float(np.max(np.abs([np.interp(HC / 250.0, E, IM[:, i, j]) for i in range(3)
                                                    for j in range(3)])))
    if rec['nan_in_window']:
        fail(f'{sid} NaN in 250-2000 nm window')
    # compare with the drawn curves (axes k: three n lines; axes 7: Delta n)
    ax = fig3['axes'][k]
    dl = [l for l in ax['lines'] if len(l['x']) > 10]
    assert len(dl) == 3
    dmax = 0.0
    for j, l in enumerate(dl):
        x = np.array(l['x'])
        y = np.array(l['y'])
        e = HC / x
        ii = np.array([int(np.argmin(np.abs(E - v))) for v in e])
        if np.max(np.abs(E[ii] - e)) > 1e-9:
            fail(f'fig3 {sid} drawn x not on the omega grid')
        dmax = max(dmax, float(np.max(np.abs(y - n[ii, j]))))
        # drawn window covers 250-2000 nm
        if x.min() > 250.0 or x.max() < 2000.0:
            fail(f'fig3 {sid} drawn x range {x.min()}-{x.max()}')
    ld = [l for l in fig3['axes'][7]['lines'] if len(l['x']) > 10][k]
    x = np.array(ld['x'])
    ii = np.array([int(np.argmin(np.abs(E - v))) for v in HC / x])
    ddn = float(np.max(np.abs(np.array(ld['y']) - (n[ii, 2] - n[ii, 0]))))
    rec['max_abs_diff_drawn_n'] = dmax
    rec['max_abs_diff_drawn_dn'] = ddn
    rec['drawn_colour'] = dl[0]['color']
    rec['dn_colour'] = ld['color']
    rec['dn_ls'] = ld['ls']
    if dmax > 1e-12 or ddn > 1e-12:
        fail(f'fig3 {sid} drawn curve differs from recomputed: {dmax} {ddn}')
    RES['fig3'].append(rec)
    print('fig3', sid, rec['1064'], rec['532']['dn'], 'drawn diff', dmax, ddn)


# ------------------------------------------------------------------ SHG
def chitot(path):
    a = []
    for line in open(path):
        s = line.strip()
        if not s or s.startswith('#'):
            continue
        a.append([float(v) for v in s.split()])
    a = np.array(a)
    assert a.shape == (1332, 3), a.shape
    return a


def d_of(dirn, fre, mre=None, mim=None, sid='', comp=''):
    pre = check_src(os.path.join(dirn, fre), mre, role=f'{sid} ChiTotRe {comp}')
    pim = check_src(os.path.join(dirn, fre.replace('ChiTotRe', 'ChiTotIm')), mim, role=f'{sid} ChiTotIm {comp}')
    ar, ai = chitot(pre), chitot(pim)
    assert np.array_equal(ar[:, 0], ai[:, 0])
    # column 3 / column 2 = 4 pi / 0.3 (pm/V vs 1e-7 esu)
    r = ar[np.abs(ar[:, 1]) > 1e-3, 2] / ar[np.abs(ar[:, 1]) > 1e-3, 1]
    if np.max(np.abs(r - 4 * np.pi / 0.3)) > 1e-3 * 41.8879:
        fail(f'{pre}: col3/col2 not 41.89')
    sc = header_scissor(pre)
    return ar[:, 0], 0.25 * (ar[:, 2] + 1j * ai[:, 2]), sc


def shg(sid, comp):
    fre, mre, mim = SEC[sid]['shg'][comp]
    e, d, sc = d_of(SEC[sid]['dir'], fre, mre, mim, sid, comp)
    if abs(sc - SCISSOR_HA[sid]) > 5e-8:
        fail(f'{sid} SHG {comp} scissor {sc}')
    return e, d


def at(e, y, lam):
    return np.interp(HC / lam, e, y)


# KDP-a tetragonal frame
kd = {c: shg('KDP_a_Fdd2', c) for c in ('113', '223', '311', '322', '333')}
ek = kd['113'][0]
R = np.array(json.load(open(os.path.join(ROOT, 'systems/KDP_a_Fdd2/system_info.json')))['frame']
             ['rotation_to_reference_frame']['R'])
T = np.zeros((len(ek), 3, 3, 3), complex)
for c, (e_, v) in kd.items():
    i, j, k_ = (int(x) - 1 for x in c)
    T[:, i, j, k_] = v
    T[:, i, k_, j] = v
Tt = np.einsum('ai,bj,ck,wijk->wabc', R, R, R, T)
d36a = Tt[:, 2, 0, 1]
d14a = Tt[:, 0, 1, 2]
RES['kdpa_R'] = R.tolist()
RES['kdpa_d36_equals_(d311-d322)/2'] = bool(np.allclose(d36a, 0.5 * (kd['311'][1] - kd['322'][1]), atol=1e-12))
e_b, d36b = shg('KDP_b_ice', '312')
VOIGT = {'11': 1, '22': 2, '33': 3, '23': 4, '32': 4, '13': 5, '31': 5, '12': 6, '21': 6}


def voigt(ijk):
    return f'd{ijk[0]}{VOIGT[ijk[1:]]}'


# the row component lists
ROWCOMP = {'SA_NO3': (639, 638, 'd11_d12_d13_d15_d24_d26_d31_d32_d33_d35'),
           'SA_H2PO4': (645, 644, 'd11_d12_d13_d15_d24_d26_d31_d32_d33_d35'),
           'SA_ClO4': (651, 650, 'd14_d16_d21_d22_d23_d25_d34_d36')}
TOP3 = {}
RES['shg'] = []
for sid, (Labs, Lre, names) in ROWCOMP.items():
    nm = names.split('_')
    if not row(Labs)[1].startswith('abs_d_1064nm_' + names) or not row(Lre)[1].startswith('Re_d_1064nm_' + names):
        fail(f'{sid} row component order')
    absv = {}
    for comp in SEC[sid]['shg']:
        e, d = shg(sid, comp)
        vn = voigt(comp)
        a = at(e, np.abs(d), 1064.0)
        r_ = at(e, d.real, 1064.0)
        absv[comp] = (vn, a, r_)
        if vn in nm:
            i = nm.index(vn)
            ok = f'{a:.4f}' == rv(Labs, i) and f'{r_:.4f}' == rv(Lre, i)
            RES['shg'].append({'system': sid, 'comp': comp, 'voigt': vn, 'abs': f'{a:.4f}', 'row_abs': rv(Labs, i),
                               'Re': f'{r_:.4f}', 'row_Re': rv(Lre, i), 'ok': ok})
            if not ok:
                fail(f'{sid} {comp} {vn}: |d| {a:.4f} vs L{Labs} {rv(Labs, i)}; Re {r_:.4f} vs L{Lre} {rv(Lre, i)}')
    TOP3[sid] = sorted(absv.items(), key=lambda kv: -kv[1][1])[:4]
    print('top components', sid, [(c, v[0], round(v[1], 4)) for c, v in TOP3[sid]])
# KDP rows
for (lab, arr, e_, L, i) in (('KDP_a d36', d36a, ek, 659, 7), ('KDP_a d14', d14a, ek, 659, 0),
                             ('KDP_b d36', d36b, e_b, 669, 2)):
    a = at(e_, np.abs(arr), 1064.0)
    r_ = at(e_, arr.real, 1064.0)
    Lre = 658 if L == 659 else 668
    ok = f'{a:.4f}' == rv(L, i) and f'{r_:.4f}' == rv(Lre, i)
    RES['shg'].append({'system': lab, 'abs': f'{a:.4f}', 'row_abs': rv(L, i), 'Re': f'{r_:.4f}',
                       'row_Re': rv(Lre, i), 'ok': ok})
    if not ok:
        fail(f'{lab}: {a:.4f}/{r_:.4f} vs L{L} {rv(L, i)} / L{Lre} {rv(Lre, i)}')

# SA_ClO4 band trend (A8 runs), own file discovery
A8 = f'{ARCH}/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs'
ROOTS = {'112': 'shg112_lin22', '123': 'shg123_lin11', '211': 'shg211_lin33', '213': 'shg213_lin12',
         '222': 'shg222_lin23', '233': 'shg233_lin13', '312': 'shg312', '323': 'shg323'}
TREND = {}
for nbs, L in ((1012, 674), (1518, 331), (2024, 323)):
    sub = f'optic_hse_nbs{nbs}'
    best = (None, -1)
    curves = {}
    for comp, rt in ROOTS.items():
        fn = f'{sub}_{rt}_' + '_'.join('%04d' % int(c) for c in comp) + '-ChiTotRe.out'
        mre = SEC['SA_ClO4']['shg'][comp][1] if nbs == 2024 else None
        mim = SEC['SA_ClO4']['shg'][comp][2] if nbs == 2024 else None
        e, d, sc = d_of(os.path.join(A8, sub), fn, mre, mim, f'SA_ClO4 nbs{nbs}', comp)
        if abs(sc - 0.0440294) > 5e-8:
            fail(f'SA_ClO4 nbs{nbs} {comp} scissor {sc} (not the NC scissor)')
        a = at(e, np.abs(d), 1064.0)
        curves[comp] = (e, d)
        if a > best[1]:
            best = (comp, a)
    TREND[nbs] = curves
    ok = f'{best[1]:.4f}' == rv(L) and best[0] == '222'
    RES.setdefault('trend', []).append({'nbs': nbs, 'max_comp': best[0], 'max_abs_1064': f'{best[1]:.4f}',
                                        'row': f'L{L} {rv(L)}', 'ok': ok, 'full': best[1]})
    if not ok:
        fail(f'trend nbs{nbs}: {best} vs L{L} {rv(L)}')
f1012 = [t['full'] for t in RES['trend'] if t['nbs'] == 1012][0]
f2024 = [t['full'] for t in RES['trend'] if t['nbs'] == 2024][0]
RES['L322_full'] = 100 * (f2024 - f1012) / f2024
RES['L322_rounded_rows'] = 100 * (float(rv(323)) - float(rv(674))) / float(rv(323))
if f'{RES["L322_full"]:.2f}' != rv(322):
    fail(f'L322 {RES["L322_full"]} vs {rv(322)}')
print('trend', RES['trend'], 'L322 full', RES['L322_full'], 'rounded', RES['L322_rounded_rows'])

# compare the drawn SHG curves (Fig. 4, S1, S2)
fig4 = json.load(open(os.path.join(DUMP, 'fig4_shg_dispersion.json')))
figS1 = json.load(open(os.path.join(DUMP, 'figS1_signed_re_d.json')))
figS2 = json.load(open(os.path.join(DUMP, 'figS2_clo4_band_trend.json')))
PAN = [('SA_NO3', ['111', '333', '122']), ('SA_H2PO4', ['111', '113', '311']), ('SA_ClO4', ['222', '211', '112'])]


def cmp_curve(line, e, y, tag):
    x = np.array(line['x'])
    ee = HC / x
    ii = np.array([int(np.argmin(np.abs(e - v))) for v in ee])
    if np.max(np.abs(e[ii] - ee)) > 1e-9:
        fail(f'{tag}: drawn x off grid')
    diff = float(np.max(np.abs(np.array(line['y']) - y[ii])))
    if diff > 1e-12:
        fail(f'{tag}: drawn differs {diff}')
    if x.min() > 600.0 or x.max() < 2000.0:
        fail(f'{tag}: drawn range {x.min()}-{x.max()}')
    return diff


RES['drawn_shg'] = []
for k, (sid, comps) in enumerate(PAN):
    dl4 = [l for l in fig4['axes'][k]['lines'] if len(l['x']) > 10]
    dlS = [l for l in figS1['axes'][k]['lines'] if len(l['x']) > 10]
    for j, comp in enumerate(comps):
        e, d = (TREND[2024][comp] if sid == 'SA_ClO4' else shg(sid, comp))
        RES['drawn_shg'].append((f'fig4 {sid} {comp} {dl4[j]["label"]}', cmp_curve(dl4[j], e, np.abs(d), f'fig4 {sid} {comp}')))
        RES['drawn_shg'].append((f'figS1 {sid} {comp} {dlS[j]["label"]}', cmp_curve(dlS[j], e, d.real, f'figS1 {sid} {comp}')))
        if voigt(comp)[1:] not in dl4[j]['label'].replace('{', '').replace('}', ''):
            fail(f'fig4 label {dl4[j]["label"]} vs {comp}')
    # top-3 check
    if [c for c, _ in TOP3[sid][:3]] != comps:
        fail(f'{sid} plotted components {comps} are not the three largest at 1064 nm {TOP3[sid][:3]}')
    off = 1 if sid == 'SA_ClO4' else 0
    if sid == 'SA_ClO4':
        e, d = TREND[1518]['222']
        RES['drawn_shg'].append(('fig4 ClO4 nbs1518 d22', cmp_curve(dl4[3], e, np.abs(d), 'fig4 ClO4 1518')))
    RES['drawn_shg'].append((f'fig4 KDP_a {k}', cmp_curve(dl4[3 + off], ek, np.abs(d36a), 'fig4 KDPa')))
    RES['drawn_shg'].append((f'fig4 KDP_b {k}', cmp_curve(dl4[4 + off], e_b, np.abs(d36b), 'fig4 KDPb')))
    RES['drawn_shg'].append((f'figS1 KDP_a {k}', cmp_curve(dlS[3], ek, d36a.real, 'figS1 KDPa')))
    RES['drawn_shg'].append((f'figS1 KDP_b {k}', cmp_curve(dlS[4], e_b, d36b.real, 'figS1 KDPb')))
dl = [l for l in figS2['axes'][0]['lines'] if len(l['x']) > 10]
for j, nbs in enumerate((1012, 1518, 2024)):
    e, d = TREND[nbs]['222']
    RES['drawn_shg'].append((f'figS2 nbs{nbs}', cmp_curve(dl[j], e, np.abs(d), f'figS2 {nbs}')))
pts = [l for l in figS2['axes'][1]['lines'] if len(l['x']) == 3]
for l in pts:
    if [round(v) for v in l['x']] != [1012, 1518, 2024] or ['%.4f' % v for v in l['y']] != [rv(674), rv(331), rv(323)]:
        fail(f'figS2 (b) points {l["x"]} {l["y"]}')
RES['figS2b_points'] = [(l['x'], l['y']) for l in pts]
print('drawn SHG max diff', max(v for _, v in RES['drawn_shg']))

# ------------------------------------------------------------------ bands (own parse of bands.out)
SEC71 = {}
for line in a5txt.split('### 7.1')[1].split('### 7.2')[0].splitlines():
    if line.startswith('| KDP') or line.startswith('| SA_'):
        cells = [c.strip() for c in line.strip('|').split('|')]
        hx = [re.findall(r'[0-9a-f]{32}', c) for c in cells]
        SEC71[cells[0]] = {'bands_out': hx[1][0], 'edges': hx[3][0], 'gnu': hx[4][0], 'pp': hx[5][0] if hx[5] else None}
GAPROW = {'KDP_a_Fdd2': 34, 'KDP_b_ice': 35, 'SA_NO3': 38, 'SA_H2PO4': 37, 'SA_ClO4': 40, 'SA_Cl': 58, 'SA_SO4': 73}


def parse_bands_out(p):
    txt = open(p).read()
    nk = int(re.search(r'number of k points=\s*(\d+)', txt).group(1))
    ks = re.findall(r'k\(\s*\d+\) = \(\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\), wk', txt)[:nk]
    K = np.array(ks, float)
    blocks = re.split(r'\n\s+k =.*bands \(ev\):\s*\n', txt.split('End of band structure calculation')[1])[1:]
    E = []
    for b in blocks[:nk]:
        vals = []
        for line in b.splitlines():
            s = line.strip()
            if not s:
                if vals:
                    break
                continue
            if re.match(r'^[A-Za-z]', s):
                break
            vals += [float(v) for v in re.findall(r'-?\d+\.\d+', s)]
        E.append(vals)
    E = np.array(E)
    return K, E


fig2 = json.load(open(os.path.join(DUMP, 'fig2_bands_pdos.json')))
figS3 = json.load(open(os.path.join(DUMP, 'figS3_kdp_bands_pdos.json')))
BAX = {'SA_NO3': (fig2, 0), 'SA_H2PO4': (fig2, 2), 'SA_ClO4': (fig2, 4), 'SA_Cl': (fig2, 6), 'SA_SO4': (fig2, 8),
       'KDP_a_Fdd2': (figS3, 0), 'KDP_b_ice': (figS3, 2)}
RES['bands'] = []
for sid in ORDER:
    rec = {'system': sid}
    pb = check_src(os.path.join(ROOT, 'results/stage2', sid, 'bands.out'), SEC71[sid]['bands_out'], need_list=False,
                   role=f'{sid} bands.out')
    pe = check_src(os.path.join(ROOT, 'results/stage2', sid, 'band_edges.json'), SEC71[sid]['edges'],
                   need_list=False, role=f'{sid} band_edges.json')
    K, E = parse_bands_out(pb)
    ed = json.load(open(pe))
    vbm, cbm, gap = ed['union']['VBM_eV'], ed['union']['CBM_eV'], ed['union']['gap_eV']
    nocc = ed['nocc']
    rec.update({'nk': len(K), 'nbnd': E.shape[1], 'VBM': vbm, 'gap': gap, 'gap_row': rv(GAPROW[sid]),
                'gap_check': f'{cbm - vbm:.4f}' == rv(GAPROW[sid]) and f'{gap:.4f}' == rv(GAPROW[sid])})
    if not rec['gap_check']:
        fail(f'{sid} gap {gap} vs L{GAPROW[sid]}')
    rec['path_vbm_minus_union'] = float(E[:, :nocc].max() - vbm)
    rec['path_cbm_minus_union'] = float(E[:, nocc:].min() - vbm)
    # own path coordinate: segments from the path string (commas = jumps), indices from n_to_next
    bp = json.load(open(os.path.join(ROOT, 'systems', sid, 'system_info.json')))['qe']['electronic']['band_path']
    labs = re.findall(r'[A-Z][a-z]?\d?', bp['path'].replace(',', ' , '))
    toks = re.findall(r'(?:[A-Z]\d?|,)', bp['path'])
    pts = bp['points']
    assert [t for t in toks if t != ','] == [p['label'] for p in pts], (toks, [p['label'] for p in pts])
    kidx = [0]
    for p in pts[:-1]:
        kidx.append(kidx[-1] + p['n_to_next'])
    assert kidx[-1] == len(K) - 1, (kidx[-1], len(K))
    jumps_after = []
    c = 0
    for t in toks:
        if t == ',':
            jumps_after.append(kidx[c - 1])
        else:
            c += 1
    x = [0.0]
    for i in range(1, len(K)):
        x.append(x[-1] + (0.0 if (i - 1) in jumps_after else float(np.linalg.norm(K[i] - K[i - 1]))))
    x = np.array(x)
    rec['jumps_after_k'] = jumps_after
    rec['segment_lengths'] = [round(float(x[kidx[i + 1]] - x[kidx[i]]), 5) for i in range(len(kidx) - 1)]
    # compare with the drawn band lines
    figd, axi = BAX[sid]
    ax = figd['axes'][axi]
    bl = [l for l in ax['lines'] if len(l['x']) > 10]
    dmax_y, dmax_x, nb_drawn = 0.0, 0.0, 0
    for l in bl:
        xd = np.array(l['x'], float)
        yd = np.array(l['y'], float)
        good = ~np.isnan(xd)
        xd, yd = xd[good], yd[good]
        if len(xd) != len(K):
            fail(f'{sid}: drawn band has {len(xd)} points, nk {len(K)}')
            continue
        dmax_x = max(dmax_x, float(np.max(np.abs(xd / xd[-1] - x / x[-1]))))
        # which band: nearest in E
        bi = int(np.argmin([np.max(np.abs(yd - (E[:, b] - vbm))) for b in range(E.shape[1])]))
        dmax_y = max(dmax_y, float(np.max(np.abs(yd - (E[:, bi] - vbm)))))
        nb_drawn += 1
    # bands within the window that must be drawn
    ylo, yhi = ax['ylim']
    need = int(sum(1 for b in range(E.shape[1]) if not ((E[:, b] - vbm).max() < ylo - 0.5 or (E[:, b] - vbm).min() > yhi + 0.5)))
    rec.update({'drawn_bands': nb_drawn, 'bands_in_window': need, 'max_dE_drawn_vs_bands_out': dmax_y,
                'max_dx_rel_drawn_vs_own_path': dmax_x})
    if nb_drawn != need or dmax_y > 6e-5 or dmax_x > 1e-4:
        fail(f'{sid}: drawn bands {nb_drawn}/{need}, dE {dmax_y}, dx {dmax_x}')
    # vertical lines at the high-symmetry points (interior)
    vx = sorted({round(l['x'][0] / x[-1] * xd[-1], 6) for l in ax['lines'] if len(l['x']) == 2 and l['x'][0] == l['x'][1]})
    rec['tick_labels'] = [t for t in ax['xticklabels']]
    # PDOS shift and drawn PDOS curves
    vdos = ed['per_file'][f'results/stage2/{sid}/nscf_dos.out']['VBM_eV']
    rec['pdos_shift'] = vdos - vbm
    cp = os.path.join(ROOT, 'analysis/s2_20261202/pdos/out/curves', f'{sid}_fragment_pdos.dat')
    lst = {}
    for line in open(os.path.join(ROOT, 'analysis/s2_20261202/pdos/out/curves/MD5SUMS')):
        m_, f_ = line.split()
        lst[f_] = m_
    got = md5f(cp)
    if got != lst[f'{sid}_fragment_pdos.dat']:
        fail(f'{sid} pdos curve md5')
    MD5LOG.append({'role': f'{sid} pdos curves', 'path': cp, 'md5': got, 'lists': [('pdos/out/curves/MD5SUMS', lst[f'{sid}_fragment_pdos.dat'])], 'ok': True})
    hdr = [ln for ln in open(cp) if ln.startswith('# E_minus_VBM_eV')][0][1:].split()
    C = np.loadtxt(cp, comments='#')
    col = {h: C[:, i] for i, h in enumerate(hdr)}
    m0 = re.search(r'DOS-set VBM ([0-9.]+) eV', open(cp).read())
    if abs(float(m0.group(1)) - vdos) > 6e-5:
        fail(f'{sid}: curve header VBM {m0.group(1)} vs band_edges per_file {vdos}')
    pax = figd['axes'][axi + 1]
    eplot = col['E_minus_VBM_eV'] + (vdos - vbm)
    cl = [l for l in pax['lines'] if l['label'] == 'cation'][0]
    al = [l for l in pax['lines'] if len(l['x']) > 10 and l['label'] != 'cation'][0]
    yc = np.array(cl['y'])
    ii = np.array([int(np.argmin(np.abs(eplot - v))) for v in yc])
    rec['pdos_dE'] = float(np.max(np.abs(eplot[ii] - yc)))
    rec['pdos_cation_diff'] = float(np.max(np.abs(np.array(cl['x']) - col['cation'][ii])))
    rec['pdos_anion_diff'] = float(np.max(np.abs(np.array(al['x']) - col['anion'][ii])))
    rec['anion_colour'] = al['color']
    if rec['pdos_dE'] > 1e-9 or rec['pdos_cation_diff'] > 1e-12 or rec['pdos_anion_diff'] > 1e-12:
        fail(f'{sid} drawn PDOS differs {rec["pdos_dE"]} {rec["pdos_cation_diff"]} {rec["pdos_anion_diff"]}')
    # total DOS polygon max equals dos_total max in window
    tp = pax['polys'][0]['paths'][0]
    tmax = max(v[0] for v in tp)
    sel = (eplot >= pax['ylim'][0] - 0.2) & (eplot <= pax['ylim'][1] + 0.2)
    rec['total_dos_poly_max_vs_curve'] = float(tmax - col['dos_total'][sel].max())
    RES['bands'].append(rec)
    print('bands', sid, {k_: rec[k_] for k_ in ('nk', 'gap', 'gap_row', 'path_vbm_minus_union', 'path_cbm_minus_union',
                                                'drawn_bands', 'bands_in_window', 'max_dE_drawn_vs_bands_out',
                                                'max_dx_rel_drawn_vs_own_path', 'pdos_shift')})

# ------------------------------------------------------------------ Fig. 5: drawn values = rows
fig5 = json.load(open(os.path.join(DUMP, 'fig5_local_fields.json')))
ax = fig5['axes'][0]
pts5 = [(l['x'][0], l['y'][0], l['marker'], l['mfc'], l['mec']) for l in ax['lines'] if len(l['x']) == 1]
F5 = {'SA_NO3': (799, 807, 815, 823), 'SA_H2PO4': (800, 808, 816, 824), 'SA_ClO4': (801, 809, 817, 825),
      'SA_Cl': (802, 810, 818, 826), 'SA_SO4': (803, 811, 819, 827), 'KDP_a_Fdd2': (796, 804, 812, 820),
      'KDP_b_ice': (797, 805, 813, 821)}
need = sorted(float(rv(L)) for t in F5.values() for L in t)
have = sorted(p[0] for p in pts5 if p[0] == p[0])
RES['fig5a'] = {'n_points': len(pts5), 'values_match_rows': have[:len(need)] == need or sorted(have) == need}
# per system: y position ordering matches ORDER; marker fill encodes scissor
bad5 = []
for yi, sid in enumerate(ORDER):
    for kind, L in zip(('dn_hse', 'dn_s0', 'eps_hse', 'eps_s0'), F5[sid]):
        if row(L)[0] != sid or row(L)[3] != '%':
            bad5.append(f'L{L} identity')
        v = float(rv(L))
        cand = [p for p in pts5 if abs(p[0] - v) < 1e-12 and abs(p[1] - yi) < 0.45]
        if len(cand) != 1:
            bad5.append(f'{sid} {kind} L{L} {v}: {len(cand)} markers')
            continue
        p = cand[0]
        filled = p[3] != '#ffffff' and p[3].lower() != 'none'
        if filled != kind.endswith('hse'):
            bad5.append(f'{sid} {kind}: fill {p[3]}')
        if (p[2] == 'o') != kind.startswith('dn'):
            bad5.append(f'{sid} {kind}: marker {p[2]}')
        RES.setdefault('fig5_colours', {}).setdefault(sid, set()).add(p[4])
RES['fig5a']['problems'] = bad5
for b in bad5:
    fail('fig5a ' + b)
RES['fig5_colours'] = {k: sorted(v) for k, v in RES.get('fig5_colours', {}).items()}
# (b) bars
bars = [p for p in fig5['axes'][1]['patches'] if p['type'] == 'Rectangle' and p.get('w', 0) < 1.5]
hv = [round(p['h'], 4) for p in bars]
want = [float(v) for v in rv(620).split('/')] + [float(v) for v in rv(521).split('/')] + \
    [float(v) for v in rv(519).split('/')]
RES['fig5b'] = {'bar_heights': hv, 'rows_L620_L521_L519': want, 'hatches': [p['hatch'] for p in bars],
                'match': hv == want}
if hv != want:
    fail(f'fig5b bars {hv} vs {want}')
bars_c = [round(p['h'], 4) for p in fig5['axes'][2]['patches'] if p['type'] == 'Rectangle' and p.get('w', 0) < 1.5]
RES['fig5c'] = {'bars': bars_c, 'rows': [float(rv(618)), float(rv(520))],
                'T_text': [t['s'] for t in fig5['axes'][2]['texts']], 'T_full': float(rv(618)) / float(rv(520))}
if bars_c != [float(rv(618)), float(rv(520))] or '%.4f' % (float(rv(618)) / float(rv(520))) != rv(619):
    fail('fig5c')
print('fig5', RES['fig5a'], RES['fig5b']['match'], RES['fig5c'])

# ------------------------------------------------------------------ colour consistency
EXPECT = {'SA_NO3': '#d55e00', 'SA_H2PO4': '#0072b2', 'SA_ClO4': '#009e73', 'SA_Cl': '#882255', 'SA_SO4': '#e69f00',
          'KDP_a_Fdd2': '#000000', 'KDP_b_ice': '#7f7f7f'}
cc = []
for r_ in RES['fig3']:
    cc.append(('fig3', r_['system'], r_['drawn_colour'], r_['dn_colour']))
for k, (sid, _) in enumerate(PAN):
    for fg, nm_ in ((fig4, 'fig4'), (figS1, 'figS1')):
        dl_ = [l for l in fg['axes'][k]['lines'] if len(l['x']) > 10]
        cc.append((nm_, sid, dl_[0]['color'], dl_[-2]['color'] + '/' + dl_[-1]['color']))
for r_ in RES['bands']:
    cc.append(('fig2/S3 anion', r_['system'], r_['anion_colour'], ''))
for sid, cols in RES['fig5_colours'].items():
    cc.append(('fig5a', sid, cols[0], ''))
# the KDP anion PDOS of Fig. S3 is drawn in the gray of its legend swatch, '0.45' (QA langsi-31, FIG-05)
EXPECT_ANION_KDP = '#737373'
badc = [c for c in cc if c[2] != (EXPECT_ANION_KDP if c[0] == 'fig2/S3 anion' and c[1].startswith('KDP')
                                  else EXPECT[c[1]])]
RES['colours'] = cc
for c in badc:
    fail(f'colour {c}')
print('colour checks', len(cc), 'bad', len(badc))

RES['md5_checked'] = len(MD5LOG)
RES['md5_failed'] = [m for m in MD5LOG if not m['ok']]
RES['md5_log'] = MD5LOG
json.dump(RES, open(OUTJ, 'w'), indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
print('md5 files checked', len(MD5LOG), 'failed', len(RES['md5_failed']))
print('FAILURES', len(RES['fail']))
for f_ in RES['fail']:
    print('  ', f_)
