"""Write proposed_rows.csv (the 9 summary.csv columns, no header) for the SA_NO3 QE ph.x eps_inf set from eps_no3.json
and verify_no3.json. Formatting only, no computation beyond rounding and unit conversion (s -> h).
Rows as the SA_ClO4 set (validation/s7_ph_lane/SA_ClO4_eps): eps_inf_QE_ph_full_xx_yy_zz_xz, Delta_n_static_QE_ph_full,
eps_inf_QE_ph_lrpa_xx_yy_zz_xz, eps_inf_QE_ph_lnoloc_xx_yy_zz_xz, Delta_n_static_QE_ph_LF_change.
usage: python3 -I make_rows_no3.py DIR GIT_COMMIT"""
import csv, json, os, sys

d, commit = sys.argv[1], sys.argv[2]
E = json.load(open(os.path.join(d, 'eps_no3.json')))
V = json.load(open(os.path.join(d, 'verify_no3.json')))
assert V['verdict'] == 'PASS'
assert all(c['verdict'] == 'PASS' for c in V['check_fresh'])
v, R, C = E['variants'], E['ratio_vs_full'], E['change_pct']
A, Q, F = E['abinit_sciss0_vs_ipa'], E['qe_lnoloc_vs_abinit_ipa_pct'], E['qe_full_vs_abinit_dfpt_sciss0']
f5 = lambda x: '%.5f' % x
f4 = lambda x: '%.4f' % x
sl = lambda xs, f=f5: '/'.join(f(x) for x in xs)
sp = lambda xs, f=f5: ' '.join(f(x) for x in xs)
pc = lambda x, n=2: ('%+.' + str(n) + 'f') % x
md5s = {k: E['inputs'][k]['md5'][:8] for k in ('full_out', 'lrpa_out', 'lnoloc_out')}
LOT = ("QE 7.5 ph.x epsil (PBE; SSSP 1.3 efficiency PBE pseudopotentials; ecutwfc 70 / ecutrho 560 Ry; k 3x3x3 unshifted "
       "with symmetry, 10 k; 84 bands (occupied); no scissor; geometry PBE-D3(BJ) relaxed); frame x||a, y||b, z = x cross y "
       "(Cc, point group m); ")
ARC = '/root/sulfa-nlo-archive/skdt3/s7/runs/SA_NO3/04_phonons_20261120/'
marc, msnap = V['archive']['md5_of_MD5SUMS'][:8], V['archive']['md5_of_snapshot_MD5SUMS'][:8]
src = lambda var: (f"{ARC}ph_eps_{var}.out (md5 {md5s[var + '_out']}; snlo-s7:/data/runs/SA_NO3/04_phonons; archive "
                   f"MD5SUMS {marc}, copied from the s7 hold snapshot hold_20261120, MD5SUMS {msnap})")
ax = lambda var: [v[var]['principal_eps_by_axis'][k] for k in ('ac_low', 'b', 'ac_high')]
hrs = lambda var: V[var]['queue']['elapsed_s'] / 3600
CHK = 'check_fresh --eps-only PASS (archive copy, on msi and on the Pi)'
rows = []

# full
x = v['full']
note = (f"lane 2 item 6; trans=.false.; one fresh segment ({hrs('full'):.2f} h, {V['full']['efield_iterations']} E-field "
        f"iterations), {CHK}; vs ABINIT DFPT sciss0 {sl(F['abinit_xx_yy_zz_xz'])}: "
        f"{'/'.join(pc(t) for t in F['rel_diff_pct_components'][:3])} %, xz {pc(F['rel_diff_pct_components'][3])} % (same sign); "
        f"principal eps {sp(x['principal_eps'])} (y = b principal, the middle value, {x['eps_ac_high_minus_b']:.5f} below the "
        f"larger ac-plane value; ABINIT {F['abinit_eps_ac_high_minus_b']:.5f}); ac-plane axes rotated: lowest-n axis at "
        f"{x['ac_low_axis_angle_from_x_deg']:.1f} deg from x, angle positive toward z (ABINIT "
        f"{F['abinit_ac_low_axis_angle_from_x_deg']:.1f} deg); calculation cell primitive (48 atoms), structure identical "
        f"to the ABINIT DFPT input")
rows.append(['SA_NO3', 'eps_inf_QE_ph_full_xx_yy_zz_xz', sl(x['sym_tensor_xx_yy_zz_xz']), '-',
             LOT + 'full RPA+xc local fields', src('full'), '2026-11-20', commit, note])
L = C['local_fields_full_vs_lnoloc']
note = (f"principal n {sp(x['principal_n'])} (n_max - n_min); ABINIT DFPT sciss0 Delta n {f5(F['abinit_delta_n_row'])} "
        f"(QE {pc(F['rel_diff_pct_delta_n'])} %); lrpa {f5(v['lrpa']['delta_n'])}, lnoloc {f5(v['lnoloc']['delta_n'])}: "
        f"local fields change Delta n by {pc(L['delta_n'], 1)} % (xc kernel {pc(C['xc_kernel_full_vs_lrpa']['delta_n'], 1)} %; "
        f"row Delta_n_static_QE_ph_LF_change); ABINIT DFPT sciss0 vs IPA optic (PBE, no scissor): "
        f"{pc(A['lf_change_pct']['delta_n'], 1)} % (row Delta_n_static_DFPT_sciss0)")
rows.append(['SA_NO3', 'Delta_n_static_QE_ph_full', f5(x['delta_n']), '-', LOT + 'full RPA+xc local fields', src('full'),
             '2026-11-20', commit, note])

# lrpa
x, r = v['lrpa'], R['lrpa']
assert x['sorted_axes'] == ['ac_low', 'ac_high', 'b'] and not x['y_is_middle']
note = (f"trans=.false.; one fresh segment ({hrs('lrpa'):.2f} h, {V['lrpa']['efield_iterations']} E-field iterations), "
        f"{CHK}; principal eps {sp(x['principal_eps'])} (sorted; here y = b is the largest value, "
        f"{-x['eps_ac_high_minus_b']:.5f} above the larger ac-plane value, so the sorted order is not that of full; by axis "
        f"ac-low / b / ac-high {sl(ax('lrpa'))}); lowest-n axis at {x['ac_low_axis_angle_from_x_deg']:.1f} deg from x "
        f"({E['ac_axis_rotation_vs_full_deg']['lrpa']:+.2f} deg vs full), n {sp(x['principal_n'])}, Delta n "
        f"{f5(x['delta_n'])} (n_b - n_ac-low); ratio to full (row eps_inf_QE_ph_full_xx_yy_zz_xz) "
        f"{sl(r['components_xx_yy_zz_xz'][:3], f4)}, xz {f4(r['components_xx_yy_zz_xz'][3])}; principal eps by axis "
        f"(ac-low/b/ac-high) {sl(r['principal_eps_by_axis_low_b_high'], f4)}; Delta n {f4(r['delta_n'])} (xc kernel: full vs "
        f"lrpa Delta n {pc(C['xc_kernel_full_vs_lrpa']['delta_n'], 1)} %)")
rows.append(['SA_NO3', 'eps_inf_QE_ph_lrpa_xx_yy_zz_xz', sl(x['sym_tensor_xx_yy_zz_xz']), '-',
             LOT + 'lrpa (Hartree local fields only, DV_xc=0)', src('lrpa'), '2026-11-20', commit, note])

# lnoloc
x, r = v['lnoloc'], R['lnoloc']
assert x['y_is_middle']
note = (f"trans=.false.; one fresh segment ({hrs('lnoloc'):.2f} h, {V['lnoloc']['efield_iterations']} E-field iterations), "
        f"{CHK}; principal eps {sp(x['principal_eps'])} (y = b principal, the middle value; lowest-n axis at "
        f"{x['ac_low_axis_angle_from_x_deg']:.1f} deg from x, {E['ac_axis_rotation_vs_full_deg']['lnoloc']:+.2f} deg vs full), "
        f"n {sp(x['principal_n'])}, Delta n {f5(x['delta_n'])}; ratio to full (row eps_inf_QE_ph_full_xx_yy_zz_xz) "
        f"{sl(r['components_xx_yy_zz_xz'][:3], f4)}, xz {f4(r['components_xx_yy_zz_xz'][3])}; principal eps by axis "
        f"(ac-low/b/ac-high) {sl(r['principal_eps_by_axis_low_b_high'], f4)}; Delta n {f4(r['delta_n'])}; vs ABINIT 10.8.3 "
        f"optic IPA (PBE, no scissor, nband_sum {A['nband_sum']}, {A['E_eV']:.5f} eV; results/stage5/SA_NO3/eps_inf_lf_vs_ipa.json) "
        f"{sl(A['ipa_xx_yy_zz_xz'])}: {'/'.join(pc(t) for t in Q['components_xx_yy_zz_xz'][:3])} %, xz "
        f"{pc(Q['components_xx_yy_zz_xz'][3])} %; Delta n {f5(A['ipa_delta_n'])} (QE {pc(Q['delta_n'])} %); ABINIT IPA "
        f"lowest-n axis at {A['ipa_ac_low_axis_angle_from_x_deg']:.1f} deg from x")
rows.append(['SA_NO3', 'eps_inf_QE_ph_lnoloc_xx_yy_zz_xz', sl(x['sym_tensor_xx_yy_zz_xz']), '-',
             LOT + 'lnoloc (no local fields, DV_Hxc=0)', src('lnoloc'), '2026-11-20', commit, note])

# LF change
note = (f"100 (Delta n_full - Delta n_lnoloc) / Delta n_lnoloc; Delta n full {f5(v['full']['delta_n'])} / lrpa "
        f"{f5(v['lrpa']['delta_n'])} / lnoloc {f5(v['lnoloc']['delta_n'])}; xc kernel (full vs lrpa) "
        f"{pc(C['xc_kernel_full_vs_lrpa']['delta_n'])} %, Hartree only (lrpa vs lnoloc) "
        f"{pc(C['hartree_only_lrpa_vs_lnoloc']['delta_n'])} %; local fields change the principal eps by axis "
        f"(ac-low/b/ac-high) by {'/'.join(pc(t) for t in L['principal_eps_by_axis_low_b_high'])} % (mean eps "
        f"{pc(L['mean_eps'])} %, eps-1 {pc(L['eps_minus_1_mean'])} %), principal n "
        f"{'/'.join(pc(t) for t in L['principal_n_by_axis_low_b_high'])} %, and rotate the ac-plane axes by "
        f"{-E['ac_axis_rotation_vs_full_deg']['lnoloc']:+.2f} deg (lnoloc -> full); ABINIT 10.0.3 DFPT sciss0 vs 10.8.3 IPA "
        f"optic (PBE, no scissor; row Delta_n_static_DFPT_sciss0, results/stage5/SA_NO3/eps_inf_lf_vs_ipa.json): Delta n "
        f"{pc(A['lf_change_pct']['delta_n'])} %, principal eps {'/'.join(pc(t) for t in A['lf_change_pct_by_axis_low_b_high'])} %, "
        f"axes {A['ac_axis_rotation_ipa_to_dfpt_deg']:+.2f} deg; QE - ABINIT "
        f"{pc(E['lf_effect_qe_minus_abinit_pct_points']['delta_n'])} percentage points on Delta n; in QE SA_H2PO4 -27.5 %, "
        f"SA_ClO4 -4.25 %, KDP models -11.2 / +1.6 / +0.1 %; in lrpa y = b and the larger ac-plane value swap order "
        f"(near-degenerate), principal values compared by axis")
rows.append(['SA_NO3', 'Delta_n_static_QE_ph_LF_change', '%.2f' % L['delta_n'], '%',
             LOT + 'full RPA+xc local fields vs lnoloc (no local fields, DV_Hxc=0); lrpa (Hartree only, DV_xc=0) for the xc kernel',
             f"{ARC}ph_eps_{{full,lrpa,lnoloc}}.out (md5 {md5s['full_out']} / {md5s['lrpa_out']} / {md5s['lnoloc_out']}; "
             f"archive MD5SUMS {marc}, copied from the s7 hold snapshot hold_20261120, MD5SUMS {msnap}); "
             f"snlo-s7:/data/runs/SA_NO3/04_phonons; validation/s7_ph_lane/SA_NO3_eps/eps_no3.json (eps_no3.py on msi)",
             '2026-11-20', commit, note])
with open(os.path.join(d, 'proposed_rows.csv'), 'w', newline='') as fh:
    csv.writer(fh, lineterminator='\n').writerows(rows)
print(open(os.path.join(d, 'proposed_rows.csv')).read())
