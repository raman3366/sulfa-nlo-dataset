"""Independent re-derivation of the numbers in proposed_rows.csv (SA_NO3 QE ph.x eps_inf set), standard library only:
own line-by-line parse of the three outputs (no shared regex with eps_no3.py), analytic diagonalisation of the xz block
(lambda = (xx+zz)/2 +- sqrt(((xx-zz)/2)^2 + xz^2); yy is the y = b eigenvalue since xy = yz = 0), Delta n, the LF /
xc / Hartree changes and the ABINIT comparisons recomputed from the summary.csv rows and eps_inf_lf_vs_ipa.json.
Every value column and the key note numbers of proposed_rows.csv must agree at the printed precision.
usage: python -I indep_no3.py ARCHIVE_DIR SUMMARY_CSV LF_VS_IPA_JSON PROPOSED_ROWS_CSV"""
import csv, json, math, os, re, sys

arc, summ, lfj, prop = sys.argv[1:5]


def tensor(fn):
    L = open(fn).read().splitlines()
    idx = [i for i, l in enumerate(L) if 'dielectric constant in cartesian axis' in l.lower()]
    assert len(idx) == 1, (fn, idx)
    rows = [l for l in L[idx[0] + 1: idx[0] + 6] if l.strip().startswith('(')]
    assert len(rows) == 3
    return [[float(x) for x in r.replace('(', ' ').replace(')', ' ').split()] for r in rows]


def eig(T):
    xx, yy, zz = T[0][0], T[1][1], T[2][2]
    xz = 0.5 * (T[0][2] + T[2][0])
    assert max(abs(T[0][1]), abs(T[1][0]), abs(T[1][2]), abs(T[2][1])) < 1e-12
    m, h = 0.5 * (xx + zz), math.hypot(0.5 * (xx - zz), xz)
    lo, hi = m - h, m + h
    # eigenvector of lo: (xz, lo - xx) or (lo - zz, xz); angle from +x towards +z folded to (-90, 90]
    t = math.degrees(math.atan2(lo - xx, xz)) if abs(xz) > 1e-14 else 0.0
    t = (t + 90.0) % 180.0 - 90.0
    srt = sorted([lo, yy, hi])
    return dict(comp=[xx, yy, zz, xz], axis=[lo, yy, hi], sorted=srt, n=[math.sqrt(x) for x in srt],
                dn=math.sqrt(srt[-1]) - math.sqrt(srt[0]), ang_low=t if t > -90 else 90.0, avg=(xx + yy + zz) / 3)


R = {v: eig(tensor(os.path.join(arc, f'ph_eps_{v}.out'))) for v in ('full', 'lrpa', 'lnoloc')}
pct = lambda a, b: 100 * (a - b) / b
sr = {r['quantity']: r for r in csv.DictReader(open(summ)) if r['system'] == 'SA_NO3'}
ab = [float(x) for x in sr['eps_inf_DFPT_xx_yy_zz_xz_sciss0']['value'].split('/')]
case = [c for c in json.load(open(lfj))['cases'] if c['case'] == 'sciss0'][0]
ipa = case['ipa']['eps_cart']
IPA = eig([[ipa['xx'], 0, ipa['xz']], [0, ipa['yy'], 0], [ipa['xz'], 0, ipa['zz']]])
AB = eig([[ab[0], 0, ab[3]], [0, ab[1], 0], [ab[3], 0, ab[2]]])
P = {r[1]: r for r in csv.reader(open(prop))}
f5 = lambda xs: '/'.join('%.5f' % x for x in xs)
res, fails = {}, []


def chk(name, got, want):
    res[name] = dict(recomputed=got, row=want, ok=got == want)
    if got != want:
        fails.append(name)


for v in ('full', 'lrpa', 'lnoloc'):
    chk(f'value eps_inf_QE_ph_{v}', f5(R[v]['comp']), P[f'eps_inf_QE_ph_{v}_xx_yy_zz_xz'][2])
    note = P[f'eps_inf_QE_ph_{v}_xx_yy_zz_xz'][8] + ' ' + P['Delta_n_static_QE_ph_full'][8]
    chk(f'principal eps sorted {v}', ' '.join('%.5f' % x for x in R[v]['sorted']) in note, True)
    chk(f'principal n sorted {v}', ' '.join('%.5f' % x for x in R[v]['n']) in note, True)
chk('value Delta_n_static_QE_ph_full', '%.5f' % R['full']['dn'], P['Delta_n_static_QE_ph_full'][2])
lf = pct(R['full']['dn'], R['lnoloc']['dn'])
chk('value Delta_n_static_QE_ph_LF_change', '%.2f' % lf, P['Delta_n_static_QE_ph_LF_change'][2])
n5 = P['Delta_n_static_QE_ph_LF_change'][8]
chk('Delta n full/lrpa/lnoloc in LF note', 'Delta n full %.5f / lrpa %.5f / lnoloc %.5f' %
    (R['full']['dn'], R['lrpa']['dn'], R['lnoloc']['dn']) in n5, True)
chk('xc kernel', 'xc kernel (full vs lrpa) %+.2f %%' % pct(R['full']['dn'], R['lrpa']['dn']) in n5, True)
chk('Hartree only', 'Hartree only (lrpa vs lnoloc) %+.2f %%' % pct(R['lrpa']['dn'], R['lnoloc']['dn']) in n5, True)
chk('LF by axis', '/'.join('%+.2f' % pct(a, b) for a, b in zip(R['full']['axis'], R['lnoloc']['axis'])) in n5, True)
chk('LF mean eps', 'mean eps %+.2f %%' % pct(R['full']['avg'], R['lnoloc']['avg']) in n5, True)
chk('ABINIT LF Delta n', 'Delta n %+.2f %%' % pct(AB['dn'], IPA['dn']) in n5, True)
chk('QE - ABINIT pp', 'QE - ABINIT %+.2f percentage points' % (lf - pct(AB['dn'], IPA['dn'])) in n5, True)
nf = P['eps_inf_QE_ph_full_xx_yy_zz_xz'][8]
chk('full vs ABINIT components', '/'.join('%+.2f' % pct(a, b) for a, b in zip(R['full']['comp'][:3], ab[:3])) in nf, True)
chk('full vs ABINIT xz', 'xz %+.2f %%' % pct(R['full']['comp'][3], ab[3]) in nf, True)
chk('full lowest-n axis angle', 'lowest-n axis at %.1f deg from x' % R['full']['ang_low'] in nf, True)
nd = P['Delta_n_static_QE_ph_full'][8]
chk('Delta n vs ABINIT', 'QE %+.2f %%' % pct(R['full']['dn'], float(sr['Delta_n_static_DFPT_sciss0']['value'])) in nd, True)
nl = P['eps_inf_QE_ph_lnoloc_xx_yy_zz_xz'][8]
chk('lnoloc vs IPA components', '/'.join('%+.2f' % pct(a, b) for a, b in zip(R['lnoloc']['comp'][:3], IPA['comp'][:3])) in nl, True)
chk('lnoloc vs IPA Delta n', 'QE %+.2f %%' % pct(R['lnoloc']['dn'], IPA['dn']) in nl, True)
nr = P['eps_inf_QE_ph_lrpa_xx_yy_zz_xz'][8]
chk('lrpa by axis', 'ac-low / b / ac-high ' + f5(R['lrpa']['axis']) in nr, True)
chk('lrpa y largest', R['lrpa']['axis'][1] > R['lrpa']['axis'][2], True)
chk('full/lnoloc y middle', all(R[v]['axis'][0] < R[v]['axis'][1] < R[v]['axis'][2] for v in ('full', 'lnoloc')), True)
out = dict(script='indep_no3.py', checks=res, n_checks=len(res), fails=fails, verdict='PASS' if not fails else 'FAIL')
print(json.dumps(out, indent=1))
sys.exit(0 if not fails else 1)
