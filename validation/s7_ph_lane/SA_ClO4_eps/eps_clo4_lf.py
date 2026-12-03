"""SA_ClO4 QE ph.x eps_inf local-field variants (s7, 20 Nov 2026): parse the dielectric tensors of ph_eps_full,
ph_eps_lrpa and ph_eps_lnoloc, symmetrise, diagonalise (as eps_clo4.py), and give the local-field ratios vs the full
run in the same frame (x||a, y||b, z = x cross y; P2_1, point group 2). The LF effect is compared with ABINIT DFPT
sciss0 vs IPA optic (PBE, no scissor; results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.json, case sciss0), using the same
definitions as that file (lf_change_pct). Nothing fitted; prints JSON.

usage: python -I eps_clo4_lf.py FULL_OUT LRPA_OUT LNOLOC_OUT SUMMARY_CSV LF_VS_IPA_JSON LNOLOC_TENSORS_XML
       (scf_ph.in must sit next to FULL_OUT and next to LRPA_OUT, with identical text)
Definitions (as the SA_H2PO4 / KDP rows of results/summary.csv):
  local fields (full vs lnoloc)  = 100 (X_full - X_lnoloc) / X_lnoloc
  xc kernel    (full vs lrpa)    = 100 (X_full - X_lrpa)   / X_lrpa
  Hartree only (lrpa vs lnoloc)  = 100 (X_lrpa - X_lnoloc) / X_lnoloc
  ratio vs full                  = X_variant / X_full
"""
import csv, hashlib, json, math, os, re, sys
import numpy as np

full_out, lrpa_out, lnoloc_out, summ, lfjson, txml = sys.argv[1:7]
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


def ang_max(S):  # angle of the xz-plane principal axis with the largest eps, from +x towards +z (deg), as eps_clo4.py
    w, v = np.linalg.eigh(S); e = v[:, np.argmax(w)]
    if e[0] < 0: e = -e
    return math.degrees(math.atan2(e[2], e[0]))


def ang_min(S):
    w, v = np.linalg.eigh(S); e = v[:, np.argmin(w)]
    if e[0] < 0: e = -e
    return math.degrees(math.atan2(e[2], e[0]))


# cell (for the angle of the eps_max axis to c), as eps_clo4.py; same scf_ph.in next to both outputs
cps = [open(os.path.join(os.path.dirname(f), 'scf_ph.in')).read() for f in (full_out, lrpa_out)]
assert cps[0] == cps[1], 'scf_ph.in differs between the full and lf archive folders'
cell = np.array([[float(x) for x in l.split()] for l in
                 re.search(r'CELL_PARAMETERS angstrom\n((?:.*\n){3})', cps[0]).group(1).splitlines()])
c_deg = math.degrees(math.atan2(cell[2, 2], cell[2, 0]))
beta = math.degrees(math.acos(cell[0] @ cell[2] / np.linalg.norm(cell[0]) / np.linalg.norm(cell[2])))
line = lambda t: (t % 180.0)


def analyse(E):
    asym = float(np.max(np.abs(E - E.T)))
    S = 0.5 * (E + E.T)
    w, v = np.linalg.eigh(S)
    n = np.sqrt(w)
    ky = int(np.argmax(np.abs(v[1, :])))
    a_max, a_min = ang_max(S), ang_min(S)
    return dict(raw_tensor=E.tolist(), max_asym=asym,
                sym_tensor_xx_yy_zz_xz=[S[0, 0], S[1, 1], S[2, 2], S[0, 2]],
                xy_yz_abs_max=float(max(abs(S[0, 1]), abs(S[1, 2]))),
                principal_eps=w.tolist(), principal_n=n.tolist(), delta_n=float(n[-1] - n[0]),
                y_principal_index=ky, y_axis_alignment=float(abs(v[1, ky])), y_is_middle=bool(ky == 1),
                eps_avg=float(np.trace(S) / 3),
                xz_axis_angle_deg_eps_max=a_max, xz_axis_angle_deg_eps_min=a_min,
                eps_max_axis_to_c_deg=abs(line(a_max) - c_deg)), S, w, n


res = dict(script='eps_clo4_lf.py', frame='x||a, y||b, z = x cross y (P2_1, point group 2)',
           inputs={k: dict(path=v, md5=md5(v)) for k, v in
                   dict(full_out=full_out, lrpa_out=lrpa_out, lnoloc_out=lnoloc_out, summary_csv=summ,
                        lf_vs_ipa_json=lfjson, lnoloc_tensors_xml=txml,
                        scf_ph_in=os.path.join(os.path.dirname(lrpa_out), 'scf_ph.in')).items()},
           c_axis_angle_from_x_deg=c_deg, beta_deg=beta, variants={})
S, W, N = {}, {}, {}
for k in ('full', 'lrpa', 'lnoloc'):
    r, S[k], W[k], N[k] = analyse(tensor(OUTS[k], HEAD[k]))
    res['variants'][k] = r
# sorted principal values belong to the same axes only if y = b is the middle eigenvalue in all three runs
assert all(res['variants'][k]['y_is_middle'] for k in S), 'y is not the middle principal axis in every run'
res['principal_order_same_axes'] = True
res['xz_axis_rotation_vs_full_deg'] = {k: res['variants'][k]['xz_axis_angle_deg_eps_max']
                                       - res['variants']['full']['xz_axis_angle_deg_eps_max'] for k in ('lrpa', 'lnoloc')}

comp = {k: np.array(res['variants'][k]['sym_tensor_xx_yy_zz_xz']) for k in S}
dn = {k: res['variants'][k]['delta_n'] for k in S}
avg = {k: res['variants'][k]['eps_avg'] for k in S}
res['ratio_vs_full'] = {k: dict(components_xx_yy_zz_xz=(comp[k] / comp['full']).tolist(),
                                principal_eps=(W[k] / W['full']).tolist(),
                                principal_n=(N[k] / N['full']).tolist(),
                                delta_n=dn[k] / dn['full'], eps_avg=avg[k] / avg['full'],
                                eps_minus_1_avg=(avg[k] - 1) / (avg['full'] - 1)) for k in ('lrpa', 'lnoloc')}


def change(a, b):  # 100 (a - b) / b for every quantity, the lf_change_pct definitions of eps_inf_lf_vs_ipa.json
    return dict(delta_n=100 * (dn[a] - dn[b]) / dn[b],
                principal_eps=(100 * (W[a] - W[b]) / W[b]).tolist(),
                principal_n=(100 * (N[a] - N[b]) / N[b]).tolist(),
                mean_eps=100 * (avg[a] - avg[b]) / avg[b],
                eps_minus_1_mean=100 * ((avg[a] - 1) - (avg[b] - 1)) / (avg[b] - 1),
                diag_eps=dict(xx=100 * (comp[a][0] - comp[b][0]) / comp[b][0],
                              yy=100 * (comp[a][1] - comp[b][1]) / comp[b][1],
                              zz=100 * (comp[a][2] - comp[b][2]) / comp[b][2]),
                xz=100 * (comp[a][3] - comp[b][3]) / comp[b][3])


res['change_pct'] = dict(local_fields_full_vs_lnoloc=change('full', 'lnoloc'),
                         xc_kernel_full_vs_lrpa=change('full', 'lrpa'),
                         hartree_only_lrpa_vs_lnoloc=change('lrpa', 'lnoloc'))

# ABINIT: DFPT sciss0 (local fields) vs IPA optic PBE no scissor (lowest omega 0.00816 eV)
lf = json.load(open(lfjson))
case = [c for c in lf['cases'] if c['case'] == 'sciss0'][0]
ipa = case['ipa']['eps_cart']
ipa_q = np.array([ipa['xx'], ipa['yy'], ipa['zz'], ipa['xz']])
ipa_p = np.array(case['ipa']['principal']['eps'])
res['abinit_sciss0_vs_ipa'] = dict(label=case['ipa']['label'], E_eV=case['ipa']['E_eV'],
                                   nband_sum=case['ipa']['nband_sum'], lf_change_pct=case['lf_change_pct'],
                                   ipa_xx_yy_zz_xz=ipa_q.tolist(), ipa_principal_eps=ipa_p.tolist(),
                                   ipa_delta_n=case['ipa']['principal']['delta_n'],
                                   dfpt_delta_n=case['dfpt']['principal']['delta_n'],
                                   dfpt_xz_angles_from_x_deg=case['dfpt']['principal']['xz_angles_from_x_deg'],
                                   ipa_xz_angles_from_x_deg=case['ipa']['principal']['xz_angles_from_x_deg'])
mat = lambda c: np.array([[c['xx'], c['xy'], c['xz']], [c['xy'], c['yy'], c['yz']], [c['xz'], c['yz'], c['zz']]])
a_ipa, a_dfpt = ang_max(mat(ipa)), ang_max(mat(case['dfpt']['eps_cart']))
res['abinit_sciss0_vs_ipa'].update(
    ipa_eps_max_axis_angle_deg=a_ipa, dfpt_eps_max_axis_angle_deg=a_dfpt,
    ipa_eps_max_axis_to_c_deg=abs(line(a_ipa) - c_deg), dfpt_eps_max_axis_to_c_deg=abs(line(a_dfpt) - c_deg),
    xz_axis_rotation_ipa_vs_dfpt_deg=a_ipa - a_dfpt)
res['qe_lnoloc_vs_abinit_ipa_pct'] = dict(
    note='different methods: QE ph.x static DFPT without local fields (16 k, occupied bands, Sternheimer) vs ABINIT '
         'optic IPA sum over states (k 7x3x4, nband_sum 1012, at 0.00816 eV); both PBE, no scissor',
    components_xx_yy_zz_xz=(100 * (comp['lnoloc'] - ipa_q) / ipa_q).tolist(),
    principal_eps=(100 * (W['lnoloc'] - ipa_p) / ipa_p).tolist(),
    delta_n=100 * (dn['lnoloc'] - case['ipa']['principal']['delta_n']) / case['ipa']['principal']['delta_n'])
res['lf_effect_qe_minus_abinit_pct_points'] = dict(
    delta_n=res['change_pct']['local_fields_full_vs_lnoloc']['delta_n'] - case['lf_change_pct']['delta_n'],
    mean_eps=res['change_pct']['local_fields_full_vs_lnoloc']['mean_eps'] - case['lf_change_pct']['mean_eps'],
    principal_eps=(np.array(res['change_pct']['local_fields_full_vs_lnoloc']['principal_eps'])
                   - np.array(case['lf_change_pct']['principal_eps'])).tolist())

# cross-checks: the full run reproduces its committed rows; lnoloc's tensors.xml equals the printed tensor
rows = {r['quantity']: r for r in csv.DictReader(open(summ)) if r['system'] == 'SA_ClO4'}
row_full = [float(x) for x in rows['eps_inf_QE_ph_full_xx_yy_zz_xz']['value'].split('/')]
row_dn = float(rows['Delta_n_static_QE_ph_full']['value'])
res['check_full_vs_committed_rows'] = dict(
    row_xx_yy_zz_xz=row_full, max_abs_diff=float(np.max(np.abs(np.round(comp['full'], 5) - np.array(row_full)))),
    row_delta_n=row_dn, delta_n_diff=round(dn['full'], 5) - row_dn)
assert res['check_full_vs_committed_rows']['max_abs_diff'] < 1e-9 and abs(res['check_full_vs_committed_rows']['delta_n_diff']) < 1e-9
tx = open(txml).read()
T = np.array([float(x) for x in re.search(r'<DIELECTRIC_CONSTANT>(.*?)</DIELECTRIC_CONSTANT>', tx, re.S).group(1).split()]).reshape(3, 3)
E_ln = np.array(res['variants']['lnoloc']['raw_tensor'])
res['check_lnoloc_tensors_xml_vs_printed'] = dict(max_abs_diff=float(np.max(np.abs(T.T - E_ln))),
                                                  max_abs_diff_untransposed=float(np.max(np.abs(T - E_ln))))
res['abinit_dfpt_sciss0_row'] = [float(x) for x in rows['eps_inf_DFPT_xx_yy_zz_xz_sciss0']['value'].split('/')]
print(json.dumps(res, indent=1))
