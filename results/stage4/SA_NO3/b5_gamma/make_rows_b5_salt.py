#!/usr/bin/env python3
"""Candidate summary.csv rows for the B5 Gamma phonons of SA_NO3 or SA_H2PO4 (stdlib; Pi).

  make_rows_b5_salt.py OUT_CSV            (run from the copy in results/stage4/<ID>/b5_gamma/; ID = that folder)

The same file (same md5) sits in results/stage4/SA_NO3/b5_gamma/ and results/stage4/SA_H2PO4/b5_gamma/; the system is
the folder the file is run from. Derived from results/stage4/SA_ClO4/b5_gamma/make_rows_SA_ClO4.py (79de6f6e +
ruling-1A note, commit 7faac87): the same 17-type row set and quantity names, the anion-specific Born-charge names for
the nitrate and the dihydrogen phosphate (Zstar_QE_ph_N_nitrate / O_nitrate; Zstar_QE_ph_P / O_phosphate_terminal /
O_phosphate_hydroxyl / H_phosphate) in place of Cl / O_perchlorate.
Every value is copied from a file of record, never retyped:
  * <ID>_ph_gamma_analysis.json (ph_gamma_analysis_v3.py 66c8f42b on the md5-checked archive collect folder);
  * <ID>_integrity_diag.json, <ID>_symblocks.json (verify_symblocks.py 7f18d8e6), <ID>_rebuild_real_sym.json,
    <ID>_lowest_mode_bracket.json, <ID>_verify_pi.json (= msi verify.json), <ID>_d3hess_gamma_asym.json (SA_NO3 only);
  * the archive files (md5 computed here), the c01 check JSONs and the recheck JSONs;
  * the KDP fresh reference levels from the recorded rescue verify.json files of KDP_a/b/c
    (validation/ph_rescue_20261119/results/KDP_*/verify.json);
  * the level of theory: the system's eps_inf_QE_ph_full_xx_yy_zz_xz row of results/summary.csv (same ground state and
    k set), plus the B5 settings read from the c01 input/output and the dynmat.x input.
Header and column order = results/summary.csv; csv.writer(lineterminator='\\r\\n'). Nothing is appended to
results/summary.csv. Acceptance marker: every note starts with '[Accepted, ...]' only if items 1-2 hold under ruling R1
(Anantha, 29 Nov 2026, reports/decisions/2026-11-29_DECISIONS.md, extending ruling 1A: the REAL part of the
symmetry-allowed blocks at or below the largest recorded KDP fresh level, Hermiticity and row ASR; the literal values and
the lowest-mode frequency bracket are stated in the note) and items 3-5 hold; otherwise with '[PENDING: ...]'
(tools/append_rows.py refuses those).
"""
import csv
import hashlib
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ID = os.path.basename(os.path.dirname(HERE))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..'))
DATE = '2026-11-29'
COMMIT = subprocess.run(['git', '-C', REPO, 'rev-parse', '--short', 'HEAD'], capture_output=True, text=True).stdout.strip()

CFG = {
    'SA_NO3': dict(
        arch='/root/sulfa-nlo-archive/rit-hpc/runs/SA_NO3/b5_ownhw_20261124',
        col='/root/sulfa-nlo-archive/rit-hpc/runs/SA_NO3/b5_ownhw_20261124/04_phonons_b5/collect',
        c01='/root/sulfa-nlo-archive/rit-hpc/runs/SA_NO3/b5_ownhw_20261124/04_phonons_b5/c01',
        x17='/root/sulfa-nlo-archive/rit-hpc/runs/SA_NO3/b5_ownhw_20261124/04_phonons_b5/x17',
        md5sums=['/root/sulfa-nlo-archive/rit-hpc/runs/SA_NO3/b5_ownhw_20261124/MD5SUMS',
                 '/root/sulfa-nlo-archive/msi/runs/SA_NO3/b5_ownhw_20261124/MD5SUMS'],
        remote='rit-hpc:/data/runs/SA_NO3/04_phonons_b5/collect',
        sg='Cc', chunks_file='validation/b5_own_hw_20261124/CHUNKS_msi.json',
        anion_label='nitrate',
        single=[('Zstar_QE_ph_N_nitrate_xx_yy_zz', 'N[O,O,O]', 'nitrate N'),
                ('Zstar_QE_ph_S_xx_yy_zz', 'S[C,N,O,O]', 'sulfonyl S'),
                ('Zstar_QE_ph_N_ammonium_xx_yy_zz', 'N[C,H,H,H]', 'ammonium N of NH3+'),
                ('Zstar_QE_ph_N_sulfonamide_xx_yy_zz', 'N[H,H,S]', 'sulfonamide N of SO2NH2')],
        groups=[('Zstar_QE_ph_O_nitrate_xx_yy_zz', 'O[N]', 'nitrate O (role O[N])'),
                ('Zstar_QE_ph_O_sulfonyl_xx_yy_zz', 'O[S]', 'sulfonyl O (role O[S])')],
        hgroups=[('Zstar_QE_ph_H_ammonium_xx_yy_zz', 'H on N[C,H,H,H]', 'H of NH3+'),
                 ('Zstar_QE_ph_H_sulfonamide_xx_yy_zz', 'H on N[H,H,S]', 'H of SO2NH2'),
                 ('Zstar_QE_ph_H_aromatic_xx_yy_zz', 'H on C[C,C,H]', 'aromatic H (C-H)')],
        donors=[('H on N[C,H,H,H]', 'N-H stretches of NH3+'), ('H on N[H,H,S]', 'N-H stretches of SO2NH2'),
                ('H on C[C,C,H]', 'aromatic C-H stretches')],
        optic=[('/production_ar1083/', 'production_ar1083', 'Delta_n_1064nm_production_ar1083',
                'Delta_n_532nm_production_ar1083'),
               ('/expedge_ar1083/', 'expedge_ar1083 (RAR2)', 'Delta_n_1064nm_expedge_RAR2', 'Delta_n_532nm_expedge_RAR2')]),
    'SA_H2PO4': dict(
        arch='/root/sulfa-nlo-archive/skdt3/s7/runs/SA_H2PO4',
        col='/root/sulfa-nlo-archive/skdt3/s7/runs/SA_H2PO4/04_phonons_b5_final/collect',
        c01='/root/sulfa-nlo-archive/skdt3/s7/runs/SA_H2PO4/04_phonons_b5/c01',
        x17=None,
        md5sums=['/root/sulfa-nlo-archive/skdt3/s7/runs/SA_H2PO4/04_phonons_b5_final/MD5SUMS.pull'] +
                ['/root/sulfa-nlo-archive/skdt3/s7/runs/SA_H2PO4/04_phonons_b5/MD5SUMS.c%02d' % i for i in range(1, 11)],
        remote='snlo-s7:/data/runs/SA_H2PO4/04_phonons_b5/collect',
        sg='Pc', chunks_file='validation/s7_ph_lane/b5_gamma/CHUNKS.json',
        anion_label='dihydrogen phosphate',
        single=[('Zstar_QE_ph_P_xx_yy_zz', 'P[O,O,O,O]', 'phosphate P'),
                ('Zstar_QE_ph_S_xx_yy_zz', 'S[C,N,O,O]', 'sulfonyl S'),
                ('Zstar_QE_ph_N_ammonium_xx_yy_zz', 'N[C,H,H,H]', 'ammonium N of NH3+'),
                ('Zstar_QE_ph_N_sulfonamide_xx_yy_zz', 'N[H,H,S]', 'sulfonamide N of SO2NH2')],
        groups=[('Zstar_QE_ph_O_phosphate_terminal_xx_yy_zz', 'O[P]', 'terminal phosphate O (P-O, role O[P])'),
                ('Zstar_QE_ph_O_phosphate_hydroxyl_xx_yy_zz', 'O[H,P]', 'hydroxyl phosphate O (P-O-H, role O[H,P])'),
                ('Zstar_QE_ph_O_sulfonyl_xx_yy_zz', 'O[S]', 'sulfonyl O (role O[S])')],
        hgroups=[('Zstar_QE_ph_H_phosphate_xx_yy_zz', 'H on O[H,P]', 'H of P-O-H'),
                 ('Zstar_QE_ph_H_ammonium_xx_yy_zz', 'H on N[C,H,H,H]', 'H of NH3+'),
                 ('Zstar_QE_ph_H_sulfonamide_xx_yy_zz', 'H on N[H,H,S]', 'H of SO2NH2'),
                 ('Zstar_QE_ph_H_aromatic_xx_yy_zz', 'H on C[C,C,H]', 'aromatic H (C-H)')],
        donors=[('H on O[H,P]', 'O-H stretches of H2PO4-'), ('H on N[C,H,H,H]', 'N-H stretches of NH3+'),
                ('H on N[H,H,S]', 'N-H stretches of SO2NH2'), ('H on C[C,C,H]', 'aromatic C-H stretches')],
        optic=[('/production/', 'production', 'Delta_n_1064nm_production', 'Delta_n_532nm_production'),
               ('/production_ar1083/', 'production_ar1083', 'Delta_n_1064nm_production_ar1083',
                'Delta_n_532nm_production_ar1083'),
               ('/nb14_ar1083/', 'nb14_ar1083 nbs1288', 'Delta_n_1064nm_nbs1288_nb14_ar1083', None)]),
}


def md5(fn, n=8):
    return hashlib.md5(open(fn, 'rb').read()).hexdigest()[:n]


def j(name):
    return json.load(open(os.path.join(HERE, name)))


def f6(x):
    return '%.6f' % x


def main():
    out_csv = sys.argv[1]
    C = CFG[ID]
    COL, C01 = C['col'], C['c01']
    PRE = ID + '_ph'
    A = j(ID + '_ph_gamma_analysis.json')
    I = j(ID + '_integrity_diag.json')
    V = j(ID + '_verify_pi.json')
    VM = j(ID + '_verify_msi.json')
    VS = j(ID + '_symblocks.json')
    RR = j(ID + '_rebuild_real_sym.json')
    LB = j(ID + '_lowest_mode_bracket.json')
    H3 = j(ID + '_d3hess_gamma_asym.json') if os.path.exists(os.path.join(HERE, ID + '_d3hess_gamma_asym.json')) else None
    eps_par = json.load(open(os.path.join(HERE, 'recheck_pi', [f for f in os.listdir(os.path.join(HERE, 'recheck_pi'))
                                                               if f.startswith('check_eps_parity')][0])))
    rech = {f: json.load(open(os.path.join(HERE, 'recheck_pi', f))) for f in os.listdir(os.path.join(HERE, 'recheck_pi'))
            if f.startswith('check_c') or f.startswith('check_collect')}
    irr0 = json.load(open(C01 + '/check_irr0.json'))
    kdp = {k: json.load(open(os.path.join(REPO, 'validation', 'ph_rescue_20261119', 'results', k, 'verify.json')))
           for k in ('KDP_a_Fdd2', 'KDP_b_ice', 'KDP_c_midH')}
    kdp_h = max(v['hermiticity_maxabs'] for v in kdp.values())
    kdp_r = max(v['rowASR_max'] for v in kdp.values())
    if ID == 'SA_NO3':
        arch_md5 = 'MD5SUMS %s; c01-c03 = msi archive %s MD5SUMS %s' % (
            md5(C['md5sums'][0]), os.path.dirname(C['md5sums'][1]), md5(C['md5sums'][1]))
    else:
        arch_md5 = 'MD5SUMS.pull %s (c11-c14 + collect); MD5SUMS.c01..c10 %s (c01-c10)' % (
            md5(C['md5sums'][0]), '/'.join(md5(f) for f in C['md5sums'][1:]))
    vdiff = num_maxrel(V, VM)
    assert vdiff <= 1e-10, vdiff
    m_dyn, m_dyng, m_irout, m_col = (md5(COL + '/dynmat.out'), md5(COL + '/%s.dynG' % PRE),
                                      md5(COL + '/%s_ir.out' % ID), md5(COL + '/ph_collect.out'))
    m_ana, m_v3 = md5(os.path.join(HERE, ID + '_ph_gamma_analysis.json')), md5(
        os.path.join(REPO, 'results', 'stage4', 'SA_ClO4', 'b5_gamma', 'ph_gamma_analysis_v3.py'))
    header = next(csv.reader(open(os.path.join(REPO, 'results', 'summary.csv'), newline='')))
    assert header == ['system', 'quantity', 'value', 'unit', 'level_of_theory', 'source_file', 'date', 'git_commit',
                      'note'], header
    summ = list(csv.reader(open(os.path.join(REPO, 'results', 'summary.csv'), newline='')))
    mine = {r[1]: r for r in summ if r and r[0] == ID}
    kdpb = {r[1]: r[2] for r in summ if r and r[0] == 'KDP_b_ice'}
    for q in ('Gamma_imaginary_modes_QE_ph', 'Zstar_sum_rule_QE_ph_xx_yy_zz', 'eps_ion_1064nm_QE_ph_xx_yy_zz_xz'):
        assert q not in mine, 'row %s already in summary.csv for %s' % (q, ID)

    # level of theory: the eps_inf_QE_ph_full row (same ground state, k set and bands) + B5 settings from the files
    lot_eps = mine['eps_inf_QE_ph_full_xx_yy_zz_xz'][4]
    m = re.match(r'QE 7\.5 ph\.x epsil \(PBE; SSSP 1\.3 efficiency PBE pseudopotentials; (.*?); no scissor; geometry '
                 r'PBE-D3\(BJ\) relaxed\); frame (.*?) \((\S+), point group (\S+)\); full RPA\+xc local fields$', lot_eps)
    assert m, lot_eps
    numeric, frame, sg, pgsym = m.groups()
    assert sg == C['sg']
    c01_in = open(C01 + '/ph_rescue_c01.in').read()
    c01_out = open(C01 + '/ph_rescue_c01.out').read()
    tr2 = re.search(r'tr2_ph\s*=\s*(\S+)', c01_in).group(1).replace('d', 'e').replace('1.0e', '1e')
    assert re.search(r"dftd3_hess\s*=\s*'%s\.hess'" % PRE, c01_in) and re.search(r'epsil\s*=\s*\.true\.', c01_in)
    pp = list(dict.fromkeys(re.findall(r'PseudoPot\. #\s*\d+ for (\S+)\s+read from file:.*?\n.*?Pseudo is ([^,]+),',
                                       c01_out, re.S)))
    nk = int(re.search(r'number of k points=\s*(\d+)', c01_out).group(1))
    assert re.search(r'with symmetry, %d k;' % nk, numeric), (nk, numeric)
    us = [s for s, t in pp if t.startswith('Ultrasoft')]
    paw = [s for s, t in pp if t.startswith('Projector')]
    assert len(us) + len(paw) == len(pp)
    asr = re.search(r"asr\s*=\s*'(\S+)'", open(COL + '/dynmat.in').read()).group(1)
    ch = json.load(open(os.path.join(REPO, C['chunks_file'])))['systems'][ID]['chunks']
    nirr = V['nirr']
    nmodes = 3 * V['nat']
    split = '%d fresh start_irr chunks (c01 irreps 0-%d + E-field ... %s %d-%d; %d irreps, %d modes)' % (
        len(ch), ch[0]['irr'][1], ch[-1]['tag'], ch[-1]['irr'][0], ch[-1]['irr'][1], nirr, nmodes)
    if ID == 'SA_NO3':
        xc = json.load(open(C['x17'] + '/check_xcmp.json'))
        machine = ('machines msi (c01-c03, 2 ranks) and rit-hpc (c04-c07, collect, dynmat.x; 8 ranks per chunk), both '
                   'x86-64 QE 7.5 build h19104ac_2 = the build of record (rit-hpc build validation PASS 25 Nov, '
                   'validation/rit-hpc_20261125/RESULT.md); merge of the two machines\' partials approved by Anantha 26 Nov '
                   '(PROGRESS 19:34 IST): one ground state and D3 Hessian (msi\'s, copied byte for byte; save md5 list %s, '
                   'hess %s), one pattern set %s, x17 cross-check (irrep 17 recomputed fresh on rit-hpc vs msi c02) '
                   'rel %.1e (tol %.0e, %d elements)' % (V_save(C01), irr0['hess']['md5'][:8], VS['files']['patterns.1.xml'][:8],
                                                       xc['rel'], xc['tol'], xc['n']))
    else:
        machine = ('machine snlo-s7 (gcp-skdt-3; 4 ranks per chunk; QE 7.5 build of record, conda env qe); ground state '
                   'save md5 list %s, D3 Hessian %s (on s7\'s data disk only), one pattern set %s'
                   % (V_save(C01), irr0['hess']['md5'][:8], VS['files']['patterns.1.xml'][:8]))
    lot = ("QE 7.5 ph.x Gamma phonons with epsil + zeu (PBE; D3(BJ) two-body force constants from d3hess.x; SSSP 1.3 "
           "efficiency %s US, %s PAW; %s; tr2_ph %s; no scissor; geometry PBE-D3(BJ) relaxed); B5: %s and a collection "
           "run solving nothing (validation/ph_rescue_20261119 procedure, no ph.x recover); %s; dynmat.x asr='%s'; frame %s "
           "(%s, point group %s)" % ('/'.join(us), '/'.join(paw), numeric, tr2, split, machine, asr, frame, sg, pgsym))
    src_dyn = '%s/dynmat.out (md5 %s; %s; archive %s)' % (COL, m_dyn, C['remote'], arch_md5)
    src_col = ('%s/ph_collect.out (md5 %s) and %s.dynG (md5 %s) (%s; archive %s); orbit/group values: results/stage4/%s/'
               'b5_gamma/%s_ph_gamma_analysis.json (md5 %s; ph_gamma_analysis_v3.py %s)'
               % (COL, m_col, PRE, m_dyng, C['remote'], arch_md5, ID, ID, m_ana, m_v3))
    src_ana = ('results/stage4/%s/b5_gamma/%s_ph_gamma_analysis.json (md5 %s; ph_gamma_analysis_v3.py %s on %s/%s.dynG %s + '
               '%s_ir.out %s + dynmat.out %s; %s; archive %s)' % (ID, ID, m_ana, m_v3, COL, PRE, m_dyng, ID, m_irout, m_dyn,
                                                                 C['remote'], arch_md5))

    # acceptance: ruling R1 (Anantha, 29 Nov 2026, reports/decisions/2026-11-29_DECISIONS.md; extends ruling 1A): items 1-2
    # judged on the REAL part of the symmetry-allowed blocks; the literal values and the frequency bracket go in the note
    al, fb, fu = VS['allowed_blocks'], VS['forbidden_blocks'], VS['full']
    h_al, r_al = al['total']['cart_herm'], al['total']['rowASR_max']
    h_re, r_re = al['total']['cart_herm_real'], al['total']['rowASR_real_max']
    item12 = h_re <= kdp_h and r_re <= kdp_r
    item3 = RR['Re_rebuild_sym_vs_dynG']['rel'] <= 1e-8 and RR['dynG_max_abs_imag'] == 0.0 and V['n_symops_used'] == 2
    item4 = (V['eps_dynG_vs_tensors']['rel'] < 1e-10 and V['zeu_dynG_vs_tensors']['rel'] < 1e-10
             and eps_par['verdict'] == 'PASS')
    item5 = (A['n_acoustic_abs_below_tol'] == 3 and A['imaginary_beyond_acoustic'] == [] and A['max_freq_cm1'] < 3800
             and V['n_below_minus10'] == 0)
    assert all(v['verdict'] == 'PASS' for v in rech.values()) and irr0['verdict'] == 'PASS'
    assert item3 and item4 and item5
    low = LB['crystal_asr']['lowest_optical'][0]
    lowtxt = ('lowest optical mode bracket +/-%.2f cm-1 (crystal-ASR upper/average/lower-triangle test of rulings 1A/R1: '
              '%.2f/%.2f/%.2f; largest over all optical modes %.2f at %.2f)'
              % (low['dev_cm1'], low['upper_cm1'], low['average_cm1'], low['lower_cm1'],
                 LB['crystal_asr']['max_dev_over_optical']['dev_cm1'], LB['crystal_asr']['max_dev_over_optical']['at_average_cm1']))
    real_txt = ('real parts (the part ph.x keeps): Hermiticity %.2e (allowed blocks %.2e, of which linear response %.2e), '
                'row-ASR %.2e (allowed blocks %.2e)' % (fu['total']['cart_herm_real'], al['total']['cart_herm_real'],
                                                         al['linear_response']['cart_herm_real'],
                                                         fu['total']['rowASR_real_max'], al['total']['rowASR_real_max']))
    lit_txt = ('literal values (verify_collect, complex, all blocks) hermiticity %.2e, row-ASR %.2e Ry/bohr^2 (%.2fx / %.2fx '
               'the KDP levels; allowed blocks complex %.2e / %.2e); the excess is the imaginary part (allowed blocks max '
               '|Im T| %.1e, forbidden %.1e), which ph.x\'s time-reversal operation (q -> -q+G) removes (dynG real); item 3 '
               'passed on the real part: Re(symmetrised rebuild) = dynG to %.1e rel (KDP_a precedent, 20 Nov)'
               % (V['hermiticity_maxabs'], V['rowASR_max'], V['hermiticity_maxabs'] / kdp_h, V['rowASR_max'] / kdp_r, h_al,
                  r_al, al['max_abs_imag'], fb['max_abs_imag'], RR['Re_rebuild_sym_vs_dynG']['rel']))
    if item12:
        PENDING = ('[Accepted, Anantha ruling R1, 29 Nov 2026 (reports/decisions/2026-11-29_DECISIONS.md; extends ruling 1A): '
                   'B5 items 1-2 judged on the real part of the symmetry-allowed (A\'-A\', A\'\'-A\'\') pattern blocks: '
                   'hermiticity %.2e, row-ASR %.2e Ry/bohr^2, at or below the largest recorded KDP fresh levels (%.2e / %.2e); '
                   '%s; %s; validation/b5_own_hw_20261124/%s_RESULT.md section 1] '
                   % (h_re, r_re, kdp_h, kdp_r, lit_txt, lowtxt, ID))
    else:
        PENDING = ('[PENDING: B5 acceptance items 1-2 NOT met under ruling R1 (29 Nov 2026, real part of the symmetry-allowed '
                   'A\'-A\'/A\'\'-A\'\' pattern blocks): hermiticity %.2e, row-ASR %.2e Ry/bohr^2 vs the largest recorded KDP '
                   'fresh levels %.2e / %.2e (%.2fx / %.2fx); %s; %s; %s; validation/b5_own_hw_20261124/%s_RESULT.md section 1] '
                   % (h_re, r_re, kdp_h, kdp_r, h_re / kdp_h, r_re / kdp_r, lit_txt, real_txt, lowtxt, ID))
    rows = []

    def row(q, v, u, src, note):
        rows.append([ID, q, v, u, lot, src, DATE, COMMIT, PENDING + note])

    modes = {mm['mode']: mm for mm in A['modes']}
    mrw = {mm['mode']: mm for mm in A['mode_role_weights']}
    key = [k for k in A['modes'][0] if k.startswith('irrep_') and k != 'irrep_phx'][0]
    raw = A['freq_phx_raw_cm1'][:3]
    sp = I['split']
    fe = I['frequency_effect_of_nonhermiticity']
    assert A['phx_labels_disagree_modes'] == [1, 2, 3]
    cnt = A['irrep_counts_optical']
    lab = sorted(cnt)                      # ["A'", "A''"]
    d3txt = ('%.2e = the d3hess.x D3 Hessian Gamma sum asymmetry %.2e (hess %s = the file c01 read; subtracting it leaves '
             'irrep 0 symmetric to %.1e)' % (sp['irrep0_D0']['cart_herm_real_maxabs'], H3['gamma_sum_asym_maxabs'],
                                             H3['md5'][:8], H3['d0']['remainder_as_stored_asym_maxabs'])) if H3 else (
        '(dynmat0 incl. the D3 Hessian) %.2e; the D3 Hessian (%s) is on s7\'s disk only, so its share was not checked'
        % (sp['irrep0_D0']['cart_herm_real_maxabs'], irr0['hess']['md5'][:8]))
    # 1. stability
    row('Gamma_imaginary_modes_QE_ph', 'none', 'cm-1', src_dyn,
        "STABILITY: HANDOVER 'no imaginary modes' MET (%s dynamically stable at Gamma): no mode below -10 cm-1; "
        "3 acoustic %.2f/%.2f/%.2f after asr crystal (raw ph.x %.1f/%.1f/%.1f before ASR); lowest optical %s %.2f; max %.2f; "
        "B5 checks: check_fresh c01-%s%s + collect PASS (rechecked on the Pi = job checks), check_irr0 PASS, "
        "epscheck c01 vs s7 eps_full PASS (eps %.1e, Z* %.1e e); verify_collect (9f0b757a; Pi run = msi verify.json to %.0e rel): "
        "Hermiticity %.2e Ry/bohr2 complex (real part %.2e: irrep 0 %s; linear response %.2e (allowed blocks %.2e); "
        "real part of the mirror-forbidden pattern blocks max %.1e, zeroed by ph.x; imaginary part %.2e), "
        "row-ASR max %.2e complex (real part %.2e); symmetrised rebuild vs dynG %.2e rel as verify_collect computes it "
        "(complex; n_symops_used %d), Re(symmetrised rebuild) = dynG to %.1e rel (the KDP_a precedent of 20 Nov: ph.x's "
        "time reversal drops the imaginary part; dynG max |Im| %.1f); eps/Z* dynG = c01 tensors.xml %.1e/%.1e rel; "
        "symmetry blocks (verify_symblocks.py 7f18d8e6): imaginary part max |Im T| %.1e in the mirror-allowed blocks, %.1e in "
        "the forbidden blocks; allowed blocks only: Hermiticity %.2e (real %.2e), row-ASR max %.2e (real %.2e); frequency "
        "effect of the whole real asymmetry <= %.2f cm-1 with the simple ASR, <= %.2f cm-1 (at %.2f) with the crystal ASR "
        "(results/stage4/%s/b5_gamma/%s_symblocks.json md5 %s; validation/b5_own_hw_20261124/%s_RESULT.md)"
        % (ID, modes[1]['freq_cm1'], modes[2]['freq_cm1'], modes[3]['freq_cm1'], raw[0], raw[1], raw[2],
           modes[4][key], A['lowest_real_optical_cm1'], A['max_freq_cm1'], ch[-1]['tag'],
           ' + x17' if ID == 'SA_NO3' else '', eps_par['eps_max_abs_diff'],
           eps_par['zeu_max_abs_diff'], max(vdiff, 1e-16), V['hermiticity_maxabs'], sp['total']['cart_herm_real_maxabs'], d3txt,
           sp['linear_response_k_ge_1']['cart_herm_real_maxabs'], al['linear_response']['cart_herm_real'], fb['max_abs_real'],
           sp['total']['cart_herm_imag_maxabs'], V['rowASR_max'],
           I['rowASR_split']['real_max'], V['rebuild_sym_vs_dynG']['rel'], V['n_symops_used'],
           RR['Re_rebuild_sym_vs_dynG']['rel'], RR['dynG_max_abs_imag'], V['eps_dynG_vs_tensors']['rel'],
           V['zeu_dynG_vs_tensors']['rel'], al['max_abs_imag'], fb['max_abs_imag'], h_al, al['total']['cart_herm_real'],
           r_al, al['total']['rowASR_real_max'], fe['optical_max_abs_shift_cm1'],
           VS['frequency_effect_of_real_asymmetry']['crystal_asr']['max_dev_vs_average_cm1'],
           VS['frequency_effect_of_real_asymmetry']['crystal_asr']['at_cm1'], ID, ID, md5(os.path.join(HERE, ID + '_symblocks.json')),
           ID))

    # 2. frequency range and assignments (from the role weights)
    def hw(i, k_):
        return dict(mrw[i]['H_by_donor']).get(k_, 0.0)

    def dom(i):
        d = sorted(mrw[i]['H_by_donor'], key=lambda x: -x[1])
        return d[0] if d else (None, 0.0)
    hi = [i for i in modes if modes[i]['freq_cm1'] > 2000]
    parts = []
    MIX = 0.7      # a mode is listed under one donor when that donor carries more than 0.7 of the H weight
    mixed = [i for i in hi if dom(i)[1] <= MIX]
    for dk, dl in C['donors']:
        sel = [i for i in hi if dom(i)[0] == dk and i not in mixed]
        if not sel:
            continue
        fs = [modes[i]['freq_cm1'] for i in sel]
        ws = [hw(i, dk) for i in sel]
        parts.append('%s %.2f-%.2f (%d modes; H weight on that donor %.2f-%.2f)' % (dl, min(fs), max(fs), len(sel),
                                                                                  min(ws), max(ws)))
    if mixed:
        parts.append('mixed (no donor above %.1f) %.2f-%.2f (%d modes: %s)' % (
            MIX, min(modes[i]['freq_cm1'] for i in mixed), max(modes[i]['freq_cm1'] for i in mixed), len(mixed),
            ', '.join('%.2f %s' % (modes[i]['freq_cm1'], ' + '.join('%s %.2f' % (k_.replace('H on ', 'H/'), w_) for k_, w_ in
                                                                  sorted(mrw[i]['H_by_donor'], key=lambda x: -x[1])[:2]))
                      for i in mixed)))
    assert sum(len([i for i in hi if dom(i)[0] == dk]) for dk, _ in C['donors']) == len(hi)
    m4 = mrw[4]
    row('Gamma_freq_lowest_real_optical_max_QE_ph', '%.1f/%.1f' % (A['lowest_real_optical_cm1'], A['max_freq_cm1']),
        'cm-1', src_dyn,
        "%d optical modes = %d %s + %d %s (Cs labels from the structure's own 2 operations, mirror normal to y = b; characters "
        "of all optical modes match the table to %.1e; ph.x C_s labels agree for all optical modes: %d of %d modes agree, "
        "the 3 that differ are the zero-frequency acoustic triplet); lowest optical %s %.2f (IR %.4f; eigenvector weight %s), %s; "
        "modes above 2000 cm-1 by dominant H donor: %s; simple ASR on the dynG reproduces dynmat.x to %.2f cm-1; harmonic "
        "PBE-D3(BJ); full table results/stage4/%s/b5_gamma/%s_modes.csv"
        % (sum(cnt.values()), cnt[lab[0]], lab[0], cnt[lab[1]], lab[1], A['character_maxdev_optical'], A['phx_labels_agree'],
           nmodes, modes[4][key], modes[4]['freq_cm1'], modes[4]['IR_dynmat'],
           ', '.join('%s %.2f' % (r_, w_) for r_, w_ in m4['top_roles'][:3]), lowtxt, '; '.join(parts),
           A['freq_simpleASR_vs_dynmat_maxdiff_cm1'], ID, ID))

    # 3. IR
    def desc(i):
        w_ = [(r_, w) for r_, w in mrw[i]['top_roles'] if not r_.startswith('H[')] + [tuple(x) for x in mrw[i]['H_by_donor']]
        w_.sort(key=lambda x: -x[1])
        top = ', '.join('%s %.2f' % (r_, w) for r_, w in w_[:2])
        return '%s %.2f (%.1f; %s)' % (modes[i][key], modes[i]['freq_cm1'], modes[i]['IR_dynmat'], top)
    irc = A['IR_check_dynmat_over_mine']
    row('Gamma_IR_active_modes_QE_ph', '%d %s + %d %s (%d modes)' % (cnt[lab[0]], lab[0], cnt[lab[1]], lab[1],
                                                                    sum(cnt.values())), '-', src_dyn,
        "point group m: every optical mode is IR- and Raman-active (ph.x 'I+R'); %s polarised in the xz (ac) plane, %s "
        "along y (b); %d of %d above 0.01 (D/A)^2/amu; strongest (dynmat.x, (D/A)^2/amu; eigenvector weight by bonding "
        "role, role = species[bonded species], H by donor role): %s; dynmat.x IR = recomputed from Z* and the modes "
        "(e^2/amu) x 4.8032^2 (median %.3f, range %.2f-%.2f)"
        % (lab[0], lab[1], A['IR_active_count_gt_0.01'], sum(cnt.values()),
           '; '.join(desc(mm['mode']) for mm in A['IR_strongest'][:10]), irc['median'], irc['min'], irc['max']))

    # 4. Born effective charges
    dyn_txt = open(COL + '/dynmat.out').read()
    zasr = re.search(r'\|\| Z\*\(ASR\) - Z\*\(orig\)\|\| =\s*(\S+)', dyn_txt).group(1)
    zg = A['zstar_groups']
    orb_by_role = {}
    for o in A['zstar_orbits']:
        orb_by_role.setdefault(o['role'], []).append(o)
    orb = {o['atoms'][0]: o for o in A['zstar_orbits']}
    common = 'Born effective charge without ASR (ph.x zstareu; rows E, columns displacement); '

    def grp_note(g, label):
        G = zg[g]
        return ("%s: mean over %d orbits (%d atoms, representatives %s); mean xz %.5f, zx %.5f; isotropic mean %.5f "
                "(orbits %.5f to %.5f); diagonal ranges xx %.5f to %.5f, yy %.5f to %.5f, zz %.5f to %.5f; mean principal "
                "values %.5f/%.5f/%.5f"
                % (label, G['n_orbits'], G['n_atoms'], '/'.join(map(str, G['representative_atoms'])), G['mean_xz_zx'][0],
                   G['mean_xz_zx'][1], G['mean_iso'], G['iso_min_max'][0], G['iso_min_max'][1], G['diag_min'][0],
                   G['diag_max'][0], G['diag_min'][1], G['diag_max'][1], G['diag_min'][2], G['diag_max'][2],
                   *G['mean_principal_sym']))

    def zrow(q, g, extra):
        d = zg[g]['mean_diag_xx_yy_zz']
        row(q, '%.5f/%.5f/%.5f' % tuple(d), 'e', src_col, common + extra)
    for q, role, labl in C['single']:
        assert len(orb_by_role[role]) == 1, role
        o = orb_by_role[role][0]
        at = o['atoms'][0]
        row(q, '%.5f/%.5f/%.5f' % tuple(o['diag_xx_yy_zz']), 'e', src_col,
            common + "%s (role %s), one orbit, atoms %s (atom %d tensor; the mirror partner has the same diagonal and "
            "xz/zx, xy/yx/yz/zy change sign; equivariance %.1e); xz %.5f, zx %.5f; mean %.5f; principal values of the "
            "symmetric part %.5f/%.5f/%.5f" % (labl, role, '/'.join(map(str, o['atoms'])), at,
                                              A['zstar_equivariance_maxdev'], o['xz_zx'][0], o['xz_zx'][1], o['mean'],
                                              *o['principal_sym']))
    for q, g, labl in C['groups']:
        zrow(q, g, grp_note(g, labl))
    for q, g, labl in C['hgroups']:
        G = zg[g]
        per = '; '.join('H%d along D-H %.5f (d(D-H) %.4f A, H...%s %.4f A, angle %.1f deg)' % (
            r_, orb[r_]['Z_along_DH_bond'], orb[r_]['d_DH_A'], orb[r_]['acceptor_role'], orb[r_]['d_HA_A'],
            orb[r_]['angle_DHA_deg']) for r_ in G['representative_atoms'])
        zrow(q, g, grp_note(g, labl) + '; component along the D-H bond: mean %.5f (%.5f to %.5f); %s'
             % (G['Z_along_DH_bond_mean_min_max'][0], G['Z_along_DH_bond_mean_min_max'][1],
                G['Z_along_DH_bond_mean_min_max'][2], per))
    roles_c = [r_ for r_ in zg if r_.startswith('C[')]
    zrow('Zstar_QE_ph_C_ring_mean_xx_yy_zz', 'C (all)', grp_note('C (all)', 'all %d ring C' % zg['C (all)']['n_atoms'])
         + '; by role: ' + '; '.join('%s iso %.5f (diag %s)' % (r_, zg[r_]['mean_iso'], '/'.join(
             '%.5f' % x for x in zg[r_]['mean_diag_xx_yy_zz'])) for r_ in roles_c))
    zs = A['zstar_sum_rule']['sum_tensor']
    imax = max(range(len(A['zstar_orbits'])), key=lambda k: max(abs(x) for x in A['zstar_orbits'][k]['diag_xx_yy_zz']))
    row('Zstar_sum_rule_QE_ph_xx_yy_zz', '%s/%s/%s' % (f6(zs[0][0]), f6(zs[1][1]), f6(zs[2][2])), 'e', src_col,
        "sum of Z* over the %d atoms (acoustic sum rule residual); xz %s, zx %s, xy = yx = yz = zy = 0; %.2f %% of max "
        "|Z*| (%s); dynmat.x ||Z*(ASR) - Z*(orig)|| %s (dynmat.out); KDP_b sum rule %s e (summary.csv)"
        % (V['nat'], f6(zs[0][2]), f6(zs[2][0]), 100 * A['zstar_sum_rule']['rel_to_max_Z'],
           A['zstar_orbits'][imax]['role'], zasr, kdpb['Zstar_sum_rule_QE_ph_xx_yy_zz']))

    # 5. lattice term
    L = A['lattice_term']
    F = A['lattice_term_full']
    t = F['eps_ion_1064']['tensor']
    fs = F['eps_ion_1064']['fsum_limit']
    pct = [100 * (t[k][k] / fs[k][k] - 1) for k in range(3)]
    hi_rng = '%.2f-%.2f' % (min(modes[i]['freq_cm1'] for i in hi), max(modes[i]['freq_cm1'] for i in hi))
    row('eps_ion_1064nm_QE_ph_xx_yy_zz_xz', '%s/%s/%s/%s' % (f6(t[0][0]), f6(t[1][1]), f6(t[2][2]), f6(t[0][2])), '-',
        src_ana,
        "lattice (ionic) term eps_ion(w) = (4 pi/Omega) sum_m Z_m Z_m^T/(w_m^2 - w^2), %d optical modes, Z* simple ASR, "
        "Omega %.2f bohr3 (%.2f A3) (PLAN 6.4.2); xy = yz = 0 (point group m), tensor symmetric (asym %.1e); %.1f/%.1f/%.1f "
        "%% larger in magnitude than the high-frequency limit -(4 pi/(Omega w^2)) sum_k Z*_k Z*_k^T/M_k = %s/%s/%s, xz %s "
        "(X-H stretches %s cm-1); H share of the f-sum %.1f/%.1f/%.1f %% (xx/yy/zz); 532 nm %s/%s/%s/%s; "
        "1550 nm %s/%s/%s/%s; no imaginary modes; simple-ASR dynG eigenvectors give the same diagonal (%s); static "
        "eps0 = eps_inf + eps_ion(0) principal %s (eps_inf principal %s; JSON lattice_term_full)"
        % (sum(cnt.values()), A['volume_bohr3'], A['volume_A3'], F['eps_ion_1064']['asym_max'], pct[0], pct[1], pct[2],
           f6(fs[0][0]), f6(fs[1][1]), f6(fs[2][2]), f6(fs[0][2]), hi_rng, *[100 * x for x in L['fsum_H_share_diag']],
           *[f6(x) for x in (F['eps_ion_532']['tensor'][0][0], F['eps_ion_532']['tensor'][1][1],
                             F['eps_ion_532']['tensor'][2][2], F['eps_ion_532']['tensor'][0][2],
                             F['eps_ion_1550']['tensor'][0][0], F['eps_ion_1550']['tensor'][1][1],
                             F['eps_ion_1550']['tensor'][2][2], F['eps_ion_1550']['tensor'][0][2])],
           '/'.join(f6(x) for x in L['simpleASR_eigvecs_eps_ion_diag_1064']),
           '/'.join('%.5f' % x for x in F['eps0_total_principal']), '/'.join('%.5f' % x for x in F['eps_inf_principal'])))
    assert L['simpleASR_eigvecs_eps_ion_diag_1064'] == L['1064']['eps_ion_diag']
    nsp = F['n_shift_principal']

    def pick(tag, lam):
        r_ = [x for x in nsp if tag in x['optic_json'] and x['wavelength_nm'] == lam]
        assert len(r_) == 1, (tag, lam)
        return r_[0]
    for lam, q, idx in ((1064.0, 'Delta_n_lattice_term_1064nm_QE_ph', 2), (532.0, 'Delta_n_lattice_term_532nm_QE_ph', 3)):
        kref = kdpb[q]
        p = pick(C['optic'][0][0], lam)
        rowname = C['optic'][0][idx]
        assert abs(float(mine[rowname][2]) - p['Delta_n_el']) <= 5e-6, (rowname, mine[rowname][2], p['Delta_n_el'])
        others = []
        for tag, labl, r1064, r532 in C['optic'][1:]:
            o = pick(tag, lam)
            others.append('%s (%s md5 %s): %s -> %s (%s)' % (labl, o['optic_json'].split('results/stage3/')[1],
                                                           o['optic_json_md5'][:8], f6(o['Delta_n_el']),
                                                           f6(o['Delta_n_with_lattice']), f6(o['dDelta_n'])))
        row(q, f6(p['dDelta_n']), '-', src_ana + '; electronic tensors from results/stage3/%s/{%s}' % (
            ID, ','.join(t_.strip('/') for t_, _, _, _ in C['optic'])),
            "principal indices of eps_el + eps_ion (full tensors incl. xz, the definition of the %s Delta n rows) on the "
            "%s IPA tensor (results/stage3/%s md5 %s, row %s %s): principal n %s -> %s (dn %s); Delta n %s -> %s "
            "(JSON delta_n reproduced %s); eps_max axis %.2f -> %.2f deg from z; %s; the lattice term is nearly isotropic, "
            "so Delta n barely changes (KDP_b, same row: %s); IPA, no local fields"
            % (ID, C['optic'][0][1], p['optic_json'].split('results/stage3/')[1], p['optic_json_md5'][:8], rowname,
               mine[rowname][2], '/'.join(f6(x) for x in p['n_el_principal']),
               '/'.join(f6(x) for x in p['n_with_lattice_principal']), '/'.join(f6(x) for x in p['dn_principal']),
               f6(p['Delta_n_el']), f6(p['Delta_n_with_lattice']),
               ('to %.1e' % p['Delta_n_el_vs_json']) if p['Delta_n_el_vs_json'] else 'exactly',
               p['eps_max_axis_angle_from_z_deg_el'], p['eps_max_axis_angle_from_z_deg_with_lattice'], '; '.join(others),
               kref))
    with open(out_csv, 'w', newline='') as fh:
        w = csv.writer(fh, lineterminator='\r\n')
        w.writerow(header)
        for r_ in rows:
            assert len(r_) == len(header)
            w.writerow(r_)
    print('%d rows -> %s (items 1-2 under ruling R1 %s)' % (len(rows), out_csv, 'MET' if item12 else 'NOT MET'))


def num_maxrel(a, b):
    """max relative difference of all numbers in two JSON trees of the same shape (non-numbers must be equal)"""
    if isinstance(a, dict):
        assert sorted(a) == sorted(b)
        return max([num_maxrel(a[k], b[k]) for k in a] + [0.0])
    if isinstance(a, list):
        assert len(a) == len(b)
        return max([num_maxrel(x, y) for x, y in zip(a, b)] + [0.0])
    if isinstance(a, float) or isinstance(b, float):
        return abs(a - b) / max(abs(a), abs(b), 1e-300)
    assert a == b, (a, b)
    return 0.0


def V_save(c01):
    s = open(c01 + '/STAGE_OK').read()
    return re.search(r'save_md5_list_md5=(\w+)', s).group(1)[:8]


if __name__ == '__main__':
    main()
