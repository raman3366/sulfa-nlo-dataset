"""Independent re-derivation of the SA_ClO4 QE lrpa/lnoloc numbers (verifier, 20 Nov 2026).
usage: python -I indep_lf.py LF_DIR FULL_DIR LF_VS_IPA_JSON
Own parser: takes the three lines of '( a b c )' after the single line containing 'cartesian axis' that follows
'End of electric fields calculation'; analytic 2x2 xz-block diagonalisation (y = b is a symmetry axis).
"""
import hashlib, json, math, re, sys

lf, full, abj = sys.argv[1:4]
md5 = lambda f: hashlib.md5(open(f, 'rb').read()).hexdigest()


def eps(fn):
    L = open(fn).read().splitlines()
    i = [k for k, l in enumerate(L) if 'End of electric fields calculation' in l]
    assert len(i) == 1, fn
    j = [k for k in range(i[0], len(L)) if 'cartesian axis' in L[k]][0]
    heading = L[j].strip()
    rows = [l for l in L[j + 1:j + 6] if l.strip().startswith('(')]
    M = [[float(x) for x in r.strip()[1:-1].split()] for r in rows[:3]]
    return heading, M


def analyse(M):
    xx, yy, zz = M[0][0], M[1][1], M[2][2]
    xz = 0.5 * (M[0][2] + M[2][0])
    assert M[0][1] == M[1][0] == M[1][2] == M[2][1] == 0.0
    tr, det = xx + zz, xx * zz - xz * xz
    disc = math.sqrt((xx - zz) ** 2 / 4 + xz * xz)
    lo, hi = tr / 2 - disc, tr / 2 + disc
    assert lo < yy < hi
    # eigenvector of hi: (xz, hi - xx) ; angle from +x towards +z
    vx, vz = xz, hi - xx
    if vx < 0:
        vx, vz = -vx, -vz
    ang = math.degrees(math.atan2(vz, vx))
    p = [lo, yy, hi]
    n = [math.sqrt(v) for v in p]
    return dict(comp=[xx, yy, zz, xz], asym=abs(M[0][2] - M[2][0]), p=p, n=n, dn=n[2] - n[0], ang=ang,
                avg=(xx + yy + zz) / 3)


def cell(fn):
    t = open(fn).read()
    m = re.search(r'CELL_PARAMETERS\s+angstrom\s*\n(.*)\n(.*)\n(.*)\n', t)
    return [[float(x) for x in m.group(k).split()] for k in (1, 2, 3)]


C = cell(lf + '/scf_ph.in')
a, c = C[0], C[2]
c_ang = math.degrees(math.atan2(c[2], c[0]))
beta = math.degrees(math.acos(sum(x * y for x, y in zip(a, c)) / math.hypot(*a) / math.hypot(*c)))
R = dict(files={}, c_axis_from_x_deg=c_ang, beta=beta, a_vec=a, c_vec=c)
V = {}
for k, f in (('full', full + '/ph_eps_full.out'), ('lrpa', lf + '/ph_eps_lrpa.out'), ('lnoloc', lf + '/ph_eps_lnoloc.out')):
    R['files'][k] = dict(path=f, md5=md5(f))
    h, M = eps(f)
    V[k] = analyse(M)
    V[k]['heading'] = h
    V[k]['eps_max_axis_to_c'] = abs((V[k]['ang'] % 180) - c_ang)
R['variants'] = V
F = V['full']
pc = lambda x, y: 100 * (x - y) / y
for k in ('lrpa', 'lnoloc'):
    v = V[k]
    v['ratio_comp'] = [x / y for x, y in zip(v['comp'], F['comp'])]
    v['ratio_p'] = [x / y for x, y in zip(v['p'], F['p'])]
    v['ratio_dn'] = v['dn'] / F['dn']
    v['ratio_avg'] = v['avg'] / F['avg']
    v['rot_vs_full'] = v['ang'] - F['ang']
N = V['lnoloc']
R['LF_full_vs_lnoloc'] = dict(dn=pc(F['dn'], N['dn']), p=[pc(x, y) for x, y in zip(F['p'], N['p'])],
                              n=[pc(x, y) for x, y in zip(F['n'], N['n'])], avg=pc(F['avg'], N['avg']),
                              em1=pc(F['avg'] - 1, N['avg'] - 1), rot_lnoloc_to_full=F['ang'] - N['ang'])
R['xc_full_vs_lrpa'] = dict(dn=pc(F['dn'], V['lrpa']['dn']))
R['hartree_lrpa_vs_lnoloc'] = dict(dn=pc(V['lrpa']['dn'], N['dn']))
# ABINIT from the committed json (raw tensors; principal values recomputed here)
J = json.load(open(abj))
cs = [x for x in J['cases'] if x['case'] == 'sciss0'][0]
def ab(e):
    M = [[e['xx'], e['xy'], e['xz']], [e['xy'], e['yy'], e['yz']], [e['xz'], e['yz'], e['zz']]]
    M = [[0.0 if x == 0 else x for x in r] for r in M]
    return analyse(M)
IPA, DF = ab(cs['ipa']['eps_cart']), ab(cs['dfpt']['eps_cart'])
for X in (IPA, DF):
    X['eps_max_axis_to_c'] = abs((X['ang'] % 180) - c_ang)
R['abinit'] = dict(ipa=IPA, dfpt=DF, lf_dn=pc(DF['dn'], IPA['dn']), lf_p=[pc(x, y) for x, y in zip(DF['p'], IPA['p'])],
                   lf_avg=pc(DF['avg'], IPA['avg']), rot=DF['ang'] - IPA['ang'], ipa_E=cs['ipa']['E_eV'],
                   nband_sum=cs['ipa']['nband_sum'], json_lf_dn=cs['lf_change_pct']['delta_n'])
R['qe_lnoloc_vs_ipa'] = dict(comp=[pc(x, y) for x, y in zip(N['comp'], IPA['comp'])],
                             p=[pc(x, y) for x, y in zip(N['p'], IPA['p'])], dn=pc(N['dn'], IPA['dn']))
R['qe_minus_abinit_lf_dn_pts'] = R['LF_full_vs_lnoloc']['dn'] - R['abinit']['lf_dn']
R['qe_minus_abinit_lf_p_pts'] = [x - y for x, y in zip(R['LF_full_vs_lnoloc']['p'], R['abinit']['lf_p'])]
# timing / convergence from the .time and .out files
for k in ('lrpa', 'lnoloc'):
    t = open(f'{lf}/ph_eps_{k}.seg0.time').read()
    o = open(f'{lf}/ph_eps_{k}.out').read()
    ef = o.split('Electric Fields Calculation')[1].split('End of electric fields calculation')[0]
    its = re.findall(r'iter #\s*(\d+)', ef)
    dd = re.findall(r'\|ddv_scf\|\^2\s*=\s*(\S+)', ef)
    st = json.load(open(f'{lf}/_queue/SA_ClO4-ph_eps_{k}/status.json'))
    R['variants'][k]['run'] = dict(wall=re.search(r'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)', t).group(1),
                                   exit=re.search(r'Exit status: (\d+)', t).group(1),
                                   rss=re.search(r'Maximum resident set size \(kbytes\): (\d+)', t).group(1),
                                   iters=len(its), last_it=its[-1], last_dd=dd[-1],
                                   status=dict((x, st.get(x)) for x in ('state', 'last_rc', 'segment', 'restarts',
                                                                        'started_at', 'ended_at', 'elapsed_s')))
print(json.dumps(R, indent=1))
