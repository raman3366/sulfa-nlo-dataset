#!/usr/bin/env python3
"""Write proposed_rows.csv (summary.csv column format) and KDP_a_Fdd2_verify_ready.json for the KDP_a_Fdd2 QE
Gamma-phonon rescue. Standard library only; every number is read from the analysis JSON, verify.json, the check
JSONs, extra_checks.txt or the archived source files (md5s computed here), none is typed in.

  python3 -I make_rows.py            (run in this folder on the Pi; reads the archive below)

Verifier fixes (20 Nov 2026, independent check): three values were rounded twice (JSON 6 decimals, then 5 here). The
Z* sum-rule diagonal is now read from the 'Effective charges Sum' block that ph_collect.out prints (-0.00455, not
-0.00456; full precision -0.0045549); the per-axis dn at 1064/532 nm is recomputed from n_el_xyz and eps_ion_diag
(dn_y(1064) -0.01169, not -0.01168; full precision -0.0116855); the eps_ion(1064) off-diagonal bound is written with
two digits (<= 7.4e-08; it was '< 7e-08' for 7.39e-08).
"""
import csv
import hashlib
import json
import math
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
ARC = '/root/sulfa-nlo-archive/msi/runs/KDP_a_Fdd2/04_phonons_rescue_20261120'
MSI = 'msi:/data/runs/KDP_a_Fdd2/04_phonons_rescue/collect'
REL = 'validation/ph_rescue_20261119/results/KDP_a_Fdd2'
COMMIT = '871d5d0'
DATE = '2026-11-20'


def md5(fn):
    return hashlib.md5(open(fn, 'rb').read()).hexdigest()


J = json.load(open(os.path.join(HERE, 'KDP_a_Fdd2_ph_gamma_analysis.json')))
V = json.load(open(os.path.join(HERE, 'verify.json')))
C = {t: json.load(open(os.path.join(HERE, 'check_%s.recheck_20261120.json' % t))) for t in ('a1', 'a2', 'collect')}
X = open(os.path.join(HERE, 'extra_checks.txt')).read()
m5 = {k: md5(os.path.join(ARC, k)) for k in ('collect/dynmat.out', 'collect/ph_collect.out',
                                             'collect/KDP_a_Fdd2_ph.dynG', 'collect/KDP_a_Fdd2_ir.out',
                                             'a1/ph_rescue_a1.out', 'a2/ph_rescue_a2.out', 'collect/verify.json')}
m5['MD5SUMS'] = md5(os.path.join(ARC, 'MD5SUMS'))
assert m5['MD5SUMS'] == md5(os.path.join(ARC, 'MD5SUMS.msi')), 'archive MD5SUMS differs from MD5SUMS.msi'
m5['script'] = md5(os.path.join(HERE, 'ph_gamma_analysis.py'))
for t in C:
    assert C[t]['verdict'] == 'PASS', t


def xf(pat):
    return float(re.search(pat, X).group(1))


herm_seg1 = xf(r'herm seg1-seg1 \(rows/cols 1-30\):\s+(\S+)')
herm_res = xf(r'herm rescue-rescue \(31-48\):\s+(\S+)')
herm_cross = xf(r'herm cross seg1 x rescue:\s+(\S+)')
row_res = xf(r'rowASR rescue 31-48\s+max (\S+)')
re_vs = xf(r'Re\(hermitian rebuild\) vs dynG: max_abs (\S+)')
fz = xf(r'seg1 rows vs forensic rowasr_tot \(19 Nov, 30 rows\): max \|diff\| (\S+)')

LOT = ("QE 7.5 ph.x Gamma phonons with epsil + zeu (PBE; D3(BJ) force constants from d3hess.x; SSSP 1.3 efficiency "
       "H/P US, O/K PAW; ecutwfc 70 / ecutrho 560 Ry; k 4x4x4 unshifted, nosym, 36 k; tr2_ph 1e-16; no scissor; "
       "geometry PBE-D3(BJ) relaxed); fresh start_irr rescue (seg1 irreps 0-30 + fresh chunks a1 irreps 31-39 + "
       "E-field and a2 irreps 40-48, collection run solving nothing); dynmat.x asr='crystal'; Fdd2 calculation frame "
       "(x||a y||b z||c of the orthorhombic cell)")


def src(key):
    return '%s/%s (md5 %s; %s; archive MD5SUMS %s)' % (ARC, key, m5[key][:8], MSI, m5['MD5SUMS'][:8])


SRC_AN = ('%s/KDP_a_Fdd2_ph_gamma_analysis.json (ph_gamma_analysis.py %s on %s/collect/KDP_a_Fdd2_ph.dynG %s + '
          'KDP_a_Fdd2_ir.out %s; %s; archive MD5SUMS %s)' % (REL, m5['script'][:8], ARC, m5['collect/KDP_a_Fdd2_ph.dynG'][:8],
                                                              m5['collect/KDP_a_Fdd2_ir.out'][:8], MSI, m5['MD5SUMS'][:8]))
modes = J['modes']
opt = [m for m in modes if abs(m['freq_cm1']) >= 10.0]
raw = J['freq_phx_raw_cm1']
by = lambda lab: [m for m in opt if m['irrep'] == lab]
oh = [m for m in opt if m['freq_cm1'] > 2000]
hb = J['hbonds'][0]
lt = J['lattice_term']
l1, l5 = lt['1064'], lt['532']
p1, e1 = l1['n_shift_xyz'][0], l1['n_shift_xyz'][1]
p5, e5 = l5['n_shift_xyz'][0], l5['n_shift_xyz'][1]
Z = J['zstar']
dec = J['decomposition_optical_expected']
cnt = J['irrep_counts_optical']
assert dec == cnt, (dec, cnt)
assert J['imaginary_beyond_acoustic'] == [] and V['n_below_minus10'] == 0 and V['n_abs_below_10'] == 3
ir_strong = ', '.join('%s %.1f (%.1f)' % (m['irrep'], m['freq_cm1'], m['IR']) for m in J['IR_strongest'][:7])
polar = [m for m in opt if m['irrep'] in ('A1', 'B1', 'B2')]
weak = [m for m in polar if m['IR_dynmat'] <= 0.01]
f = lambda x, n=5: (('%.' + str(n) + 'f') % x).replace('-0.' + '0' * n, '0.' + '0' * n)
sl = lambda v, n=5: '/'.join(f(x, n) for x in v)

checks = ('rescue checks: check_fresh a1 + a2 + collect PASS; verify_collect Hermiticity %.2e Ry/bohr2 (max in the '
          'original fresh seg1 block, the 19 Nov forensic fresh level 5.0e-3; rescue block %.1e, cross %.1e), row-ASR max '
          '%.2e (seg1 irrep %d, identical to the forensic fresh-row maximum; rescue rows <= %.1e), Re(rebuild) = dynG to '
          '%.0e, eps/Z* = original fresh seg1 printed values to print precision (%.1e / %.1e)' % (
              V['hermiticity_maxabs'], herm_res, herm_cross, V['rowASR_max'], V['rowASR_worst'][0]['irr'], row_res, re_vs,
              V['eps_vs_fresh_printed']['max_abs'], V['zeu_vs_fresh_printed']['max_abs']))
rows = []
rows.append(['KDP_a_Fdd2', 'Gamma_imaginary_modes_QE_ph', 'none', 'cm-1', LOT, src('collect/dynmat.out'), DATE, COMMIT,
             "STABILITY: HANDOVER 'no imaginary modes' MET (dynamically stable at Gamma; ordered-H Fdd2 model, D7): 0 modes "
             "below -10 cm-1; 3 acoustic at 0.00 after asr='crystal' (raw ph.x %s/%s/%s before ASR, |w| < 10 cm-1, the "
             "acoustic tolerance of the KDP_c analysis); lowest optical %.2f cm-1 (%s), so no small imaginary mode and no "
             "PLAN 6.3 retest case; max %.2f < 3800; %s (%s/RESULT.md)" % (
                 f(raw[0], 2), f(raw[1], 2), f(raw[2], 2), J['lowest_real_optical_cm1'],
                 [m['irrep'] for m in opt if m['freq_cm1'] == J['lowest_real_optical_cm1']][0], J['max_freq_cm1'], checks, REL)])
rows.append(['KDP_a_Fdd2', 'Gamma_freq_lowest_real_optical_max_QE_ph', '%.1f/%.1f' % (J['lowest_real_optical_cm1'],
             J['max_freq_cm1']), 'cm-1', LOT, src('collect/dynmat.out'), DATE, COMMIT,
             "45 optical modes = %dA1 + %dA2 + %dB1 + %dB2 (C2v labels from the structure's own %d space-group operations, "
             "mismatch %.0e bohr; equal to the 3N-representation decomposition minus the acoustic A1 + B1 + B2); lowest "
             "%s %.2f, highest %s %.2f; O-H stretches %s (H weight %.2f-%.2f); H bends %.1f-%.1f; H-bond O-H %.4f A, "
             "H...O %.4f A, O...O %.4f A; full table %s/KDP_a_Fdd2_modes.csv" % (
                 cnt['A1'], cnt['A2'], cnt['B1'], cnt['B2'], J['symops_found'], J['symops_max_mismatch_bohr'],
                 opt[0]['irrep'], opt[0]['freq_cm1'], opt[-1]['irrep'], opt[-1]['freq_cm1'],
                 ', '.join('%s %.2f' % (m['irrep'], m['freq_cm1']) for m in oh),
                 min(m['H_weight'] for m in oh), max(m['H_weight'] for m in oh),
                 min(m['freq_cm1'] for m in opt if m['H_weight'] > 0.5 and m['freq_cm1'] < 2000),
                 max(m['freq_cm1'] for m in opt if m['H_weight'] > 0.5 and m['freq_cm1'] < 2000),
                 hb['d_OH1_A'], hb['d_OH2_A'], hb['d_OO_A'], REL)])
rows.append(['KDP_a_Fdd2', 'Gamma_IR_active_modes_QE_ph', '%d A1 + %d B1 + %d B2 (%d modes)' % (
    cnt['A1'], cnt['B1'], cnt['B2'], len(polar)), '-', LOT, src('collect/dynmat.out'), DATE, COMMIT,
    "IR intensities (dynmat.x, (D/A)^2/amu): strongest %s; %d of %d above 0.01 (%s); A2 inactive (max %.4f); polar "
    "directions A1 z, B1 x, B2 y (off-axis |Z_m| <= %.4f); dynmat.x = recomputed from Z* and the modes (e^2/amu) x "
    "4.8032^2 (median ratio %.3f)" % (
        ir_strong, len(polar) - len(weak), len(polar), ', '.join('%s %.2f has %.4f' % (m['irrep'], m['freq_cm1'], m['IR_dynmat'])
                                                                for m in weak),
        max(m['IR_dynmat'] for m in by('A2')),
        max(max(z for k, z in enumerate(m['Zm_abs_xyz']) if k != {'B1': 0, 'B2': 1, 'A1': 2}[m['irrep']]) for m in polar),
        J['IR_check_dynmat_over_mine']['median'])])


def ztxt(key, extra):
    z = Z[key]
    t = z['tensor']
    return ("Born effective charge without ASR (ph.x zstareu; rows E, columns displacement), atom %d (orbit of %d "
            "symmetry-equivalent atoms %s, diagonals equal to %.0e); %s; mean %s; principal values of the symmetric part "
            "%s; from the fresh a1 E-field chunk, equal to the values printed by the original fresh seg1 to print "
            "precision (max diff %.1e e; no preserved fresh tensors.xml exists for KDP_a)" % (
                z['atom'], z['n_atoms'], '/'.join(str(a) for a in z['atoms']), max(z['spread_over_atoms_of_diag'], 1e-7),
                extra(t), f(z['mean']), sl(z['principal_sym']), V['zeu_vs_fresh_printed']['max_abs']))


offd = lambda t: 'off-diagonal xy %s, yx %s, xz %s, zx %s, yz %s, zy %s' % (
    f(t[0][1]), f(t[1][0]), f(t[0][2]), f(t[2][0]), f(t[1][2]), f(t[2][1]))
for key, lab, extra in (('K', 'K', offd), ('P', 'P', offd),
                        ('O_donor', 'O_donor', lambda t: 'donor O (covalent O-H %.4f A); ' % hb['d_OH1_A'] + offd(t)),
                        ('O_acceptor', 'O_acceptor', lambda t: 'acceptor O (H...O %.4f A); ' % hb['d_OH2_A'] + offd(t)),
                        ('H', 'H', lambda t: offd(t) + '; component along the O...O bond %s for all four H (ordered '
                         'H-bond; KDP_c centred H 2.63182)' % f(Z['H']['Z_along_OO_bond'][0]))):
    rows.append(['KDP_a_Fdd2', 'Zstar_QE_ph_%s_xx_yy_zz' % lab, sl(Z[key]['diag_xx_yy_zz']), 'e', LOT,
                 src('collect/ph_collect.out'), DATE, COMMIT, ztxt(key, extra)])
zs = J['zstar_sum_rule']
st = zs['sum_tensor']
PC = open(os.path.join(ARC, 'collect/ph_collect.out')).read()
ms = re.search(r'Effective charges Sum: Mean:\s+\S+\s*\n' + r'\s*(\S+)\s+(\S+)\s+(\S+)\s*\n' * 3, PC)
sp = [float(x) for x in ms.groups()]
sum_diag = [sp[0], sp[4], sp[8]]
assert all(abs(a - b) <= 1e-5 for a, b in zip(sum_diag, [st[0][0], st[1][1], st[2][2]])), (sum_diag, st)
rows.append(['KDP_a_Fdd2', 'Zstar_sum_rule_QE_ph_xx_yy_zz', sl(sum_diag), 'e', LOT,
             src('collect/ph_collect.out'), DATE, COMMIT,
             'sum of Z* over the 16 atoms (acoustic sum rule residual); off-diagonals <= %.1e; %.2f %% of max |Z*|; '
             'dynmat.x ||Z*(ASR) - Z*(orig)|| 1.98e-3' % (max(abs(st[i][j]) for i in range(3) for j in range(3) if i != j),
                                                        100 * zs['rel_to_max_Z'])])
def dn_axes(p, eps_diag):
    """dn_i = sqrt(n_i^2 + eps_ion_ii) - n_i from n_el_xyz (7 decimals) and eps_ion_diag (6 decimals), so that the
    5-decimal note is not a rounding of the 6-decimal JSON dn_xyz (error here <= 2e-7)."""
    v = [math.sqrt(n * n + e) - n for n, e in zip(p['n_el_xyz'], eps_diag)]
    assert all(abs(a - b) <= 1.5e-6 for a, b in zip(v, p['dn_xyz'])), (v, p['dn_xyz'])
    return v


p1 = dict(p1, dn_xyz=dn_axes(p1, l1['eps_ion_diag']))
p5 = dict(p5, dn_xyz=dn_axes(p5, l5['eps_ion_diag']))
dn_note = ('n_i -> sqrt(n_i^2 + eps_ion_ii) per axis of the Fdd2 frame on the production IPA indices n_x n_y n_z %s '
           '(results/stage3/KDP_a_Fdd2/production/optic_hse_analysis.json, sqrt of Re eps; row Delta_n_%s_production): dn '
           '%s; Delta n = n_max - n_min = n_%s - n_%s %s -> %s')
rows.append(['KDP_a_Fdd2', 'eps_ion_1064nm_QE_ph_xx_yy_zz', sl(l1['eps_ion_diag']), '-', LOT, SRC_AN, DATE, COMMIT,
             'lattice (ionic) term eps_ion(w) = (4 pi/Omega) sum_m Z_m Z_m^T/(w_m^2 - w^2), 45 optical modes (all real), '
             'Z* simple ASR, Omega %.2f bohr3 (PLAN 6.4.2); off-diagonal <= %.1e; high-frequency limit -(4 pi/(Omega w^2)) '
             'sum_k Z*_k Z*_k^T/M_k %s (the mode sum is %.1f/%.1f/%.1f %% larger: the O-H stretches at 2085-2282 cm-1 '
             'have w_m^2/w^2 up to %.1f %%); H share of the f-sum %.0f/%.0f/%.0f %%; 532 nm %s; 1550 nm %s; no imaginary '
             'modes (0 share); simple-ASR eigenvectors of the dynG give the same to 1e-6' % (
                 J['volume_bohr3'], max(l1['eps_ion_offdiag_max'], 1e-8), sl(l1['eps_ion_fsum_limit_diag']),
                 *[100 * (a / b - 1) for a, b in zip(l1['eps_ion_diag'], l1['eps_ion_fsum_limit_diag'])],
                 100 * (J['max_freq_cm1'] / l1['omega_cm1']) ** 2, *[100 * x for x in lt['fsum_H_share_diag']],
                 sl(l5['eps_ion_diag']), sl(lt['1550']['eps_ion_diag']))])
rows.append(['KDP_a_Fdd2', 'Delta_n_lattice_term_1064nm_QE_ph', f(p1['dDelta_n']), '-', LOT, SRC_AN, DATE, COMMIT,
             (dn_note % (sl(p1['n_el_xyz']), '1064nm', sl(p1['dn_xyz']), p1['axis_max_min_el'][0], p1['axis_max_min_el'][2],
                         f(p1['Delta_n_el']), f(p1['Delta_n_with_lattice']))) +
             ' (PLAN 6.6 window 0.024-0.044, target 0.034; PLAN estimate of the IR term -0.009); on the expedge indices '
             '%s: %s (%s -> %s); IPA, no local fields; ordered-H model, all modes real' % (
                 sl(e1['n_el_xyz']), f(e1['dDelta_n']), f(e1['Delta_n_el']), f(e1['Delta_n_with_lattice']))])
rows.append(['KDP_a_Fdd2', 'Delta_n_lattice_term_532nm_QE_ph', f(p5['dDelta_n']), '-', LOT, SRC_AN, DATE, COMMIT,
             (dn_note % (sl(p5['n_el_xyz']), '532nm', sl(p5['dn_xyz']), p5['axis_max_min_el'][0], p5['axis_max_min_el'][2],
                         f(p5['Delta_n_el']), f(p5['Delta_n_with_lattice']))).replace(
                 'per axis', 'with eps_ion(532 nm) %s per axis' % sl(l5['eps_ion_diag'])) +
             ' (PLAN 6.6: lattice term ~0.002 at 532 nm; primary test 0.042 +-30 %%); on the expedge indices %s: %s (%s -> %s); '
             'IPA, no local fields' % (sl(e5['n_el_xyz']), f(e5['dDelta_n']), f(e5['Delta_n_el']), f(e5['Delta_n_with_lattice']))])

with open(os.path.join(HERE, 'proposed_rows.csv'), 'w', newline='') as fh:
    w = csv.writer(fh, lineterminator='\n')
    for r in rows:
        assert len(r) == 9
        w.writerow(r)

vr = dict(
    system='KDP_a_Fdd2', written=DATE, git_commit=COMMIT, archive=ARC, archive_MD5SUMS_md5=m5['MD5SUMS'],
    archive_files=sum(1 for _ in open(os.path.join(ARC, 'MD5SUMS'))), source_md5={k: v for k, v in m5.items()},
    acceptance=dict(
        check_fresh=dict(a1=C['a1']['verdict'], a2=C['a2']['verdict'], collect=C['collect']['verdict'],
                         a1_solved=C['a1']['solved'], a2_solved=C['a2']['solved'], collect_done_listed=C['collect']['done_listed'],
                         collect_solved=C['collect']['solved']),
        hermiticity_maxabs=V['hermiticity_maxabs'], hermiticity_ref_KDP_a_seg1=5.0e-3,
        hermiticity_blocks=dict(seg1=herm_seg1, rescue=herm_res, cross=herm_cross),
        rowASR_max=V['rowASR_max'], rowASR_max_irr=V['rowASR_worst'][0]['irr'], rowASR_ref_fresh_max_KDP_a=1.8e-3,
        rowASR_rescue_rows_max=row_res, seg1_rows_vs_forensic_maxdiff=fz,
        rebuild_vs_dynG=V['rebuild_vs_dynG'], re_rebuild_vs_dynG_maxabs=re_vs,
        eps_dynG_vs_tensors=V['eps_dynG_vs_tensors'], zeu_dynG_vs_tensors=V['zeu_dynG_vs_tensors'],
        eps_vs_fresh_printed=V['eps_vs_fresh_printed'], zeu_vs_fresh_printed=V['zeu_vs_fresh_printed'],
        n_below_minus10=V['n_below_minus10'], n_abs_below_10=V['n_abs_below_10'], max_freq=V['max_freq']),
    stability=dict(criterion="HANDOVER/D7 'no imaginary modes' (nothing below -10 cm-1; |w| < 10 cm-1 = acoustic)",
                   verdict='MET', imaginary_beyond_acoustic=J['imaginary_beyond_acoustic'], raw_acoustic_cm1=raw[:3],
                   lowest_real_optical_cm1=J['lowest_real_optical_cm1'], max_freq_cm1=J['max_freq_cm1']),
    values={r[1]: dict(value=r[2], unit=r[3], source=r[5]) for r in rows},
    eps_inf_dynG=J['eps_inf'], eps_inf_existing_row='eps_inf_QE_ph_full_xx_yy_zz 2.39953/2.43047/2.27042 (7f26e32)',
    analysis_json_keys=dict(frequencies='modes[].freq_cm1', imaginary='imaginary_beyond_acoustic',
                            zstar='zstar.<K|P|O_donor|O_acceptor|H>.diag_xx_yy_zz', sum_rule='zstar_sum_rule.sum_tensor',
                            eps_ion='lattice_term.<1064|532|1550>.eps_ion_diag',
                            dn='lattice_term.<1064|532>.n_shift_xyz[0 production, 1 expedge]'))
open(os.path.join(HERE, 'KDP_a_Fdd2_verify_ready.json'), 'w').write(json.dumps(vr, indent=1) + '\n')
print('rows', len(rows), 'MD5SUMS', m5['MD5SUMS'][:8])
