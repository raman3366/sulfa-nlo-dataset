"""SA_NO3 QE ph.x eps_inf set (s7, 20 Nov 2026): parse the dielectric tensors of ph_eps_full, ph_eps_lrpa and
ph_eps_lnoloc, symmetrise, diagonalise, and give the local-field ratios and changes in the project frame
(x||a, y||b, z = x cross y; Cc, point group m; calculation cell = primitive cell written in that frame), with the
ABINIT comparisons: QE full vs ABINIT 10.0.3 DFPT sciss0 (row eps_inf_DFPT_xx_yy_zz_xz_sciss0) and QE lnoloc vs
ABINIT 10.8.3 optic IPA (PBE, no scissor; results/stage5/SA_NO3/eps_inf_lf_vs_ipa.json, case sciss0).
Same definitions as eps_clo4.py / eps_clo4_lf.py (SA_ClO4). Nothing fitted; prints JSON.

Difference from the SA_ClO4 scripts: in SA_NO3 the y = b principal value is nearly degenerate with the larger
ac-plane value (ABINIT DFPT 2.79976 vs 2.80796), so the sorted order of the principal values need not be the same
axes in every run. Principal values are therefore also given BY AXIS: ac_low (smaller ac-plane eigenvalue),
b (y), ac_high (larger ac-plane eigenvalue); ratios and changes of principal values are by axis. Delta n is always
n_max - n_min of the sorted values (whatever axes they are), as in every Delta n row.

usage: python -I eps_no3.py FULL_OUT LRPA_OUT LNOLOC_OUT SCF_PH_IN SUMMARY_CSV LF_VS_IPA_JSON
Definitions (as the SA_H2PO4 / SA_ClO4 / KDP rows of results/summary.csv):
  local fields (full vs lnoloc)  = 100 (X_full - X_lnoloc) / X_lnoloc
  xc kernel    (full vs lrpa)    = 100 (X_full - X_lrpa)   / X_lrpa
  Hartree only (lrpa vs lnoloc)  = 100 (X_lrpa - X_lnoloc) / X_lnoloc
  ratio vs full                  = X_variant / X_full
Angles: in the xz (= ac) plane, from +x towards +z, folded to (-90, 90] (axes are lines); the ABINIT SA_NO3 rows quote
the lowest-n axis this way ("-44.5 deg from x, angle positive toward z").
"""
import csv, hashlib, json, math, re, sys
import numpy as np

full_out, lrpa_out, lnoloc_out, scf_in, summ, lfjson = sys.argv[1:7]
OUTS = dict(full=full_out, lrpa=lrpa_out, lnoloc=lnoloc_out)
# each variant prints its own heading (QE 7.5 ph.x); exactly one dielectric heading per file
HEAD = dict(full=r'Dielectric constant in cartesian axis[ \t]*\n',
            lrpa=r'RPA dielectric constant in cartesian axis \(DV_xc=0\)[ \t]*\n',
            lnoloc=r'Dielectric constant in cartesian axis \(DV_Hxc=0\)[ \t]*\n')
md5 = lambda f: hashlib.md5(open(f, 'rb').read()).hexdigest()


def tensor(fn, head):
    txt = open(fn).read()
    nhead = len(re.findall(r'dielectric constant in cartesian axis', txt, re.I))
    assert nhead == 1, (fn, nhead)
    blocks = re.findall(head + r'\s*\n((?:\s*\(.*\)\s*\n){3})', txt)
    assert len(blocks) == 1, (fn, len(blocks))
    E = np.array([[float(x) for x in re.findall(r'-?\d+\.\d+', ln)] for ln in blocks[0].strip().splitlines()])
    assert E.shape == (3, 3), E.shape
    return E


fold = lambda t: (t + 90.0) % 180.0 - 90.0 if (t + 90.0) % 180.0 != 0 else 90.0   # line angle in (-90, 90]


def xz_angle(e):  # angle of an eigenvector lying in the xz plane, from +x towards +z, folded to (-90, 90]
    return fold(math.degrees(math.atan2(e[2], e[0])))


# cell: frame check (conventional a = a1 + a2 along x, b = a2 - a1 along y, c = a3 in the xz plane; system_info frame
# P_inverse rows [[1,1,0],[-1,1,0],[0,0,1]]) and the c direction
cp = open(scf_in).read()
cell = np.array([[float(x) for x in l.split()] for l in
                 re.search(r'CELL_PARAMETERS angstrom\n((?:.*\n){3})', cp).group(1).splitlines()])
a_conv, b_conv, c_conv = cell[0] + cell[1], cell[1] - cell[0], cell[2]
frame_check = dict(a_conv=a_conv.tolist(), b_conv=b_conv.tolist(), c_conv=c_conv.tolist(),
                   a_off_x_max=float(max(abs(a_conv[1]), abs(a_conv[2]))),
                   b_off_y_max=float(max(abs(b_conv[0]), abs(b_conv[2]))), c_y=float(abs(c_conv[1])))
assert frame_check['a_off_x_max'] < 1e-9 and frame_check['b_off_y_max'] < 1e-9 and frame_check['c_y'] < 1e-9, frame_check
c_deg = math.degrees(math.atan2(c_conv[2], c_conv[0]))          # 107.04 deg from +x towards +z
beta = math.degrees(math.acos(a_conv @ c_conv / np.linalg.norm(a_conv) / np.linalg.norm(c_conv)))


def analyse(E):
    asym = float(np.max(np.abs(E - E.T)))
    S = 0.5 * (E + E.T)
    w, v = np.linalg.eigh(S)
    ky = int(np.argmax(np.abs(v[1, :])))
    kac = [k for k in range(3) if k != ky]                     # the two ac-plane axes, ascending eigenvalue
    lo, hi = kac[0], kac[1]
    by_axis = dict(ac_low=float(w[lo]), b=float(w[ky]), ac_high=float(w[hi]))
    n_sorted = np.sqrt(w)
    order = ['ac_low' if k == lo else 'b' if k == ky else 'ac_high' for k in range(3)]   # axis of each sorted value
    a_lo, a_hi = xz_angle(v[:, lo]), xz_angle(v[:, hi])
    to_c = lambda t: abs(fold(t - c_deg))
    return dict(raw_tensor=E.tolist(), max_asym=asym,
                sym_tensor_xx_yy_zz_xz=[S[0, 0], S[1, 1], S[2, 2], S[0, 2]],
                xy_yz_abs_max=float(max(abs(S[0, 1]), abs(S[1, 2]))),
                principal_eps=w.tolist(), principal_n=n_sorted.tolist(), sorted_axes=order,
                delta_n=float(n_sorted[-1] - n_sorted[0]),
                principal_eps_by_axis=by_axis, principal_n_by_axis={k: math.sqrt(x) for k, x in by_axis.items()},
                y_axis_alignment=float(abs(v[1, ky])), y_is_middle=bool(ky == 1),
                eps_ac_high_minus_b=by_axis['ac_high'] - by_axis['b'],
                eps_avg=float(np.trace(S) / 3),
                ac_low_axis_angle_from_x_deg=a_lo, ac_high_axis_angle_from_x_deg=a_hi,
                ac_low_axis_to_c_deg=to_c(a_lo), ac_high_axis_to_c_deg=to_c(a_hi)), S, by_axis


AX = ('ac_low', 'b', 'ac_high')
res = dict(script='eps_no3.py', frame='x||a, y||b, z = x cross y (Cc, point group m)',
           inputs={k: dict(path=v, md5=md5(v)) for k, v in
                   dict(full_out=full_out, lrpa_out=lrpa_out, lnoloc_out=lnoloc_out, scf_ph_in=scf_in,
                        summary_csv=summ, lf_vs_ipa_json=lfjson).items()},
           frame_check=frame_check, c_axis_angle_from_x_deg=c_deg, beta_deg=beta, variants={})
S, B = {}, {}
for k in ('full', 'lrpa', 'lnoloc'):
    r, S[k], B[k] = analyse(tensor(OUTS[k], HEAD[k]))
    res['variants'][k] = r
res['sorted_order_same_axes_in_all_runs'] = len({tuple(res['variants'][k]['sorted_axes']) for k in S}) == 1
res['ac_axis_rotation_vs_full_deg'] = {k: fold(res['variants'][k]['ac_low_axis_angle_from_x_deg']
                                               - res['variants']['full']['ac_low_axis_angle_from_x_deg'])
                                       for k in ('lrpa', 'lnoloc')}

comp = {k: np.array(res['variants'][k]['sym_tensor_xx_yy_zz_xz']) for k in S}
pa = {k: np.array([B[k][a] for a in AX]) for k in S}           # principal eps by axis (ac_low, b, ac_high)
na = {k: np.sqrt(pa[k]) for k in S}
dn = {k: res['variants'][k]['delta_n'] for k in S}
avg = {k: res['variants'][k]['eps_avg'] for k in S}
res['ratio_vs_full'] = {k: dict(components_xx_yy_zz_xz=(comp[k] / comp['full']).tolist(),
                                principal_eps_by_axis_low_b_high=(pa[k] / pa['full']).tolist(),
                                principal_n_by_axis_low_b_high=(na[k] / na['full']).tolist(),
                                delta_n=dn[k] / dn['full'], eps_avg=avg[k] / avg['full'],
                                eps_minus_1_avg=(avg[k] - 1) / (avg['full'] - 1)) for k in ('lrpa', 'lnoloc')}


def change(a, b):  # 100 (a - b) / b, the lf_change_pct definitions of eps_inf_lf_vs_ipa.json; principal values by axis
    return dict(delta_n=100 * (dn[a] - dn[b]) / dn[b],
                principal_eps_by_axis_low_b_high=(100 * (pa[a] - pa[b]) / pa[b]).tolist(),
                principal_n_by_axis_low_b_high=(100 * (na[a] - na[b]) / na[b]).tolist(),
                mean_eps=100 * (avg[a] - avg[b]) / avg[b],
                eps_minus_1_mean=100 * ((avg[a] - 1) - (avg[b] - 1)) / (avg[b] - 1),
                diag_eps=dict(xx=100 * (comp[a][0] - comp[b][0]) / comp[b][0],
                              yy=100 * (comp[a][1] - comp[b][1]) / comp[b][1],
                              zz=100 * (comp[a][2] - comp[b][2]) / comp[b][2]),
                xz=100 * (comp[a][3] - comp[b][3]) / comp[b][3])


res['change_pct'] = dict(local_fields_full_vs_lnoloc=change('full', 'lnoloc'),
                         xc_kernel_full_vs_lrpa=change('full', 'lrpa'),
                         hartree_only_lrpa_vs_lnoloc=change('lrpa', 'lnoloc'))


# ABINIT tensors in the same frame
def abinit_axes(M):
    w, v = np.linalg.eigh(M)
    ky = int(np.argmax(np.abs(v[1, :])))
    lo, hi = [k for k in range(3) if k != ky]
    return (np.array([w[lo], w[ky], w[hi]]), float(np.sqrt(w[-1]) - np.sqrt(w[0])),
            xz_angle(v[:, lo]), xz_angle(v[:, hi]), bool(ky == 1))


rows = {r['quantity']: r for r in csv.DictReader(open(summ)) if r['system'] == 'SA_NO3'}
ab = np.array([float(x) for x in rows['eps_inf_DFPT_xx_yy_zz_xz_sciss0']['value'].split('/')])
dn_ab_row = float(rows['Delta_n_static_DFPT_sciss0']['value'])
Mab = np.array([[ab[0], 0, ab[3]], [0, ab[1], 0], [ab[3], 0, ab[2]]])
pab, dnab, ab_lo, ab_hi, ab_ymid = abinit_axes(Mab)
res['qe_full_vs_abinit_dfpt_sciss0'] = dict(
    row='eps_inf_DFPT_xx_yy_zz_xz_sciss0', row_git_commit=rows['eps_inf_DFPT_xx_yy_zz_xz_sciss0']['git_commit'],
    abinit_xx_yy_zz_xz=ab.tolist(), abinit_principal_eps_by_axis_low_b_high=pab.tolist(),
    abinit_principal_n_by_axis_low_b_high=np.sqrt(pab).tolist(), abinit_delta_n=dnab, abinit_delta_n_row=dn_ab_row,
    abinit_y_is_middle=ab_ymid, abinit_eps_ac_high_minus_b=float(pab[2] - pab[1]),
    abinit_ac_low_axis_angle_from_x_deg=ab_lo, abinit_ac_high_axis_to_c_deg=abs(fold(ab_hi - c_deg)),
    rel_diff_pct_components=(100 * (comp['full'] - ab) / ab).tolist(),
    rel_diff_pct_principal_by_axis=(100 * (pa['full'] - pab) / pab).tolist(),
    rel_diff_pct_delta_n=100 * (dn['full'] - dn_ab_row) / dn_ab_row,
    eps_avg_qe=avg['full'], eps_avg_abinit=float(np.trace(Mab) / 3),
    rel_diff_pct_eps_avg=100 * (avg['full'] - np.trace(Mab) / 3) / (np.trace(Mab) / 3),
    ac_axis_angle_qe_minus_abinit_deg=fold(res['variants']['full']['ac_low_axis_angle_from_x_deg'] - ab_lo))

# ABINIT: DFPT sciss0 (local fields) vs IPA optic PBE no scissor (lowest omega 0.00816 eV)
lf = json.load(open(lfjson))
case = [c for c in lf['cases'] if c['case'] == 'sciss0'][0]
ipa = case['ipa']['eps_cart']
ipa_q = np.array([ipa['xx'], ipa['yy'], ipa['zz'], ipa['xz']])
mat = lambda c: np.array([[c['xx'], c['xy'], c['xz']], [c['xy'], c['yy'], c['yz']], [c['xz'], c['yz'], c['zz']]])
pipa, dnipa, ipa_lo, ipa_hi, ipa_ymid = abinit_axes(mat(ipa))
pdf, dndf, df_lo, df_hi, df_ymid = abinit_axes(mat(case['dfpt']['eps_cart']))
res['abinit_sciss0_vs_ipa'] = dict(label=case['ipa']['label'], E_eV=case['ipa']['E_eV'],
                                   nband_sum=case['ipa']['nband_sum'], lf_change_pct=case['lf_change_pct'],
                                   ipa_xx_yy_zz_xz=ipa_q.tolist(), ipa_principal_eps_by_axis_low_b_high=pipa.tolist(),
                                   ipa_principal_eps_json=case['ipa']['principal']['eps'],
                                   ipa_delta_n=case['ipa']['principal']['delta_n'], ipa_delta_n_recomputed=dnipa,
                                   ipa_y_is_middle=ipa_ymid, ipa_eps_ac_high_minus_b=float(pipa[2] - pipa[1]),
                                   dfpt_delta_n=case['dfpt']['principal']['delta_n'],
                                   dfpt_principal_eps_by_axis_low_b_high=pdf.tolist(),
                                   ipa_ac_low_axis_angle_from_x_deg=ipa_lo, dfpt_ac_low_axis_angle_from_x_deg=df_lo,
                                   ipa_ac_high_axis_to_c_deg=abs(fold(ipa_hi - c_deg)),
                                   dfpt_ac_high_axis_to_c_deg=abs(fold(df_hi - c_deg)),
                                   ac_axis_rotation_ipa_to_dfpt_deg=fold(df_lo - ipa_lo),
                                   lf_change_pct_by_axis_low_b_high=(100 * (pdf - pipa) / pipa).tolist(),
                                   dfpt_matches_row=bool(np.max(np.abs(np.round([case['dfpt']['eps_cart'][c] for c in
                                                                                 ('xx', 'yy', 'zz', 'xz')], 5) - ab)) < 1e-9))
assert res['abinit_sciss0_vs_ipa']['dfpt_matches_row'], 'eps_inf_lf_vs_ipa.json DFPT sciss0 != summary.csv row'
res['qe_lnoloc_vs_abinit_ipa_pct'] = dict(
    note='different methods: QE ph.x static DFPT without local fields (k 3x3x3, 10 k, occupied bands, Sternheimer) vs '
         'ABINIT optic IPA sum over states (k 5x5x4, nband_sum 924, at 0.00816 eV); both PBE, no scissor',
    components_xx_yy_zz_xz=(100 * (comp['lnoloc'] - ipa_q) / ipa_q).tolist(),
    principal_eps_by_axis_low_b_high=(100 * (pa['lnoloc'] - pipa) / pipa).tolist(),
    delta_n=100 * (dn['lnoloc'] - case['ipa']['principal']['delta_n']) / case['ipa']['principal']['delta_n'],
    ac_axis_angle_qe_minus_abinit_deg=fold(res['variants']['lnoloc']['ac_low_axis_angle_from_x_deg'] - ipa_lo))
L = res['change_pct']['local_fields_full_vs_lnoloc']
res['lf_effect_qe_minus_abinit_pct_points'] = dict(
    delta_n=L['delta_n'] - case['lf_change_pct']['delta_n'],
    mean_eps=L['mean_eps'] - case['lf_change_pct']['mean_eps'],
    principal_eps_by_axis_low_b_high=(np.array(L['principal_eps_by_axis_low_b_high'])
                                      - np.array(res['abinit_sciss0_vs_ipa']['lf_change_pct_by_axis_low_b_high'])).tolist())
print(json.dumps(res, indent=1))
