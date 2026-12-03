"""Write proposed_rows_lf.csv (the 9 summary.csv columns, no header) from eps_clo4_lf.json and verify_lf.json.
Formatting only, no computation beyond rounding. usage: python3 -I make_rows_lf.py DIR GIT_COMMIT"""
import csv, json, os, sys

d, commit = sys.argv[1], sys.argv[2]
E = json.load(open(os.path.join(d, 'eps_clo4_lf.json')))
V = json.load(open(os.path.join(d, 'verify_lf.json')))
assert V['verdict'] == 'PASS'
v, R, C, A, Q = E['variants'], E['ratio_vs_full'], E['change_pct'], E['abinit_sciss0_vs_ipa'], E['qe_lnoloc_vs_abinit_ipa_pct']
f5 = lambda x: '%.5f' % x
sl = lambda xs, f=f5: '/'.join(f(x) for x in xs)
sp = lambda xs, f=f5: ' '.join(f(x) for x in xs)
pc = lambda x, n=2: ('%+.' + str(n) + 'f') % x
md5s = {k: E['inputs'][k]['md5'][:8] for k in E['inputs']}
LOT = ("QE 7.5 ph.x epsil (PBE; SSSP 1.3 efficiency PBE pseudopotentials; ecutwfc 70 / ecutrho 560 Ry; k 5x2x3 unshifted "
       "with symmetry, 16 k; 92 bands (occupied); no scissor; geometry PBE-D3(BJ) relaxed); frame x||a, y||b, z = x cross y "
       "(P2_1, point group 2); ")
ARC = '/root/sulfa-nlo-archive/skdt3/s7/runs/SA_ClO4/'
mlf, mfull = V['archive_lf']['md5_of_MD5SUMS'][:8], V['archive_full']['md5_of_MD5SUMS'][:8]
src = lambda var: (f"{ARC}04_phonons_lf_20261120/ph_eps_{var}.out (md5 {md5s[var + '_out']}; "
                   f"snlo-s7:/data/runs/SA_ClO4/04_phonons; archive MD5SUMS {mlf})")
rows = []
for var, lot in (('lrpa', 'lrpa (Hartree local fields only, DV_xc=0)'), ('lnoloc', 'lnoloc (no local fields, DV_Hxc=0)')):
    x, r, q = v[var], R[var], V[var]
    note = (f"trans=.false.; one fresh segment ({q['queue']['elapsed_s'] / 3600:.2f} h, {q['efield_iterations']} E-field "
            f"iterations), check_fresh --eps-only PASS (s7 and archive copy); principal eps {sp(x['principal_eps'])} "
            f"(y = b principal; eps_max axis in the ac plane {x['eps_max_axis_to_c_deg']:.1f} deg from c, "
            f"{E['xz_axis_rotation_vs_full_deg'][var]:+.2f} deg vs full), n {sp(x['principal_n'])}, Delta n {f5(x['delta_n'])}; "
            f"ratio to full (row eps_inf_QE_ph_full_xx_yy_zz_xz) {sl(r['components_xx_yy_zz_xz'][:3], lambda t: '%.4f' % t)}, "
            f"xz {r['components_xx_yy_zz_xz'][3]:.4f}; principal eps {sl(r['principal_eps'], lambda t: '%.4f' % t)}; "
            f"Delta n {r['delta_n']:.4f}")
    if var == 'lrpa':
        note += f" (xc kernel: full vs lrpa Delta n {pc(C['xc_kernel_full_vs_lrpa']['delta_n'], 1)} %)"
    else:
        note += (f"; vs ABINIT 10.0.3 optic IPA (PBE, no scissor, nband_sum 1012, {A['E_eV']:.5f} eV; "
                 f"results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.json) {sl(A['ipa_xx_yy_zz_xz'])}: "
                 f"{'/'.join(pc(t) for t in Q['components_xx_yy_zz_xz'][:3])} %, xz {pc(Q['components_xx_yy_zz_xz'][3])} %; "
                 f"Delta n {f5(A['ipa_delta_n'])} (QE {pc(Q['delta_n'])} %); ABINIT IPA eps_max axis "
                 f"{A['ipa_eps_max_axis_to_c_deg']:.1f} deg from c")
    rows.append(['SA_ClO4', f'eps_inf_QE_ph_{var}_xx_yy_zz_xz', sl(x['sym_tensor_xx_yy_zz_xz']), '-', LOT + lot, src(var),
                 '2026-11-20', commit, note])
L = C['local_fields_full_vs_lnoloc']
note = (f"100 (Delta n_full - Delta n_lnoloc) / Delta n_lnoloc; Delta n full {f5(v['full']['delta_n'])} / lrpa "
        f"{f5(v['lrpa']['delta_n'])} / lnoloc {f5(v['lnoloc']['delta_n'])}; xc kernel (full vs lrpa) "
        f"{pc(C['xc_kernel_full_vs_lrpa']['delta_n'])} %, Hartree only (lrpa vs lnoloc) "
        f"{pc(C['hartree_only_lrpa_vs_lnoloc']['delta_n'])} %; local fields change the principal eps by "
        f"{'/'.join(pc(t) for t in L['principal_eps'])} % (mean eps {pc(L['mean_eps'])} %, eps-1 {pc(L['eps_minus_1_mean'])} %), "
        f"principal n {'/'.join(pc(t) for t in L['principal_n'])} %, and rotate the eps_max axis by "
        f"{-E['xz_axis_rotation_vs_full_deg']['lnoloc']:+.1f} deg (lnoloc -> full); ABINIT 10.0.3 DFPT sciss0 vs IPA optic "
        f"(PBE, no scissor; row Delta_n_static_DFPT_sciss0, results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.json): Delta n "
        f"{pc(A['lf_change_pct']['delta_n'])} %, principal eps {'/'.join(pc(t) for t in A['lf_change_pct']['principal_eps'])} %, "
        f"axis {-A['xz_axis_rotation_ipa_vs_dfpt_deg']:+.1f} deg; QE - ABINIT "
        f"{pc(E['lf_effect_qe_minus_abinit_pct_points']['delta_n'])} percentage points on Delta n; SA_H2PO4 in QE -27.5 %, "
        f"KDP models -11.2 / +1.6 / +0.1 % (row Delta_n_static_QE_ph_full of SA_H2PO4); completes row "
        f"Delta_n_static_QE_ph_full of SA_ClO4 (its note: lrpa / lnoloc pending)")
rows.append(['SA_ClO4', 'Delta_n_static_QE_ph_LF_change', '%.2f' % L['delta_n'], '%',
             LOT + 'full RPA+xc local fields vs lnoloc (no local fields, DV_Hxc=0); lrpa (Hartree only, DV_xc=0) for the xc kernel',
             f"{ARC}04_phonons_lf_20261120/ph_eps_{{lrpa,lnoloc}}.out (md5 {md5s['lrpa_out']} / {md5s['lnoloc_out']}; archive "
             f"MD5SUMS {mlf}) and {ARC}04_phonons_20261120/ph_eps_full.out (md5 {md5s['full_out']}; archive MD5SUMS {mfull}); "
             f"snlo-s7:/data/runs/SA_ClO4/04_phonons; validation/s7_ph_lane/SA_ClO4_eps/eps_clo4_lf.json (eps_clo4_lf.py on msi)",
             '2026-11-20', commit, note])
with open(os.path.join(d, 'proposed_rows_lf.csv'), 'w', newline='') as fh:
    csv.writer(fh, lineterminator='\n').writerows(rows)
print(open(os.path.join(d, 'proposed_rows_lf.csv')).read())
