#!/usr/bin/env python3
"""Candidate summary.csv rows for the SA_ClO4 B5 Gamma phonons (stdlib; Pi).

  make_rows_SA_ClO4.py OUT_CSV

Every value is copied from a file of record, never retyped:
  * SA_ClO4_ph_gamma_analysis.json (ph_gamma_analysis_v3.py on the md5-checked archive collect folder);
  * SA_ClO4_integrity_diag.json, SA_ClO4_d3hess_gamma_asym.json, SA_ClO4_verify_pi.json (= msi verify.json);
  * the archive files (md5 computed here) and the c01 check JSONs.
Header and column order = results/summary.csv; csv.writer(lineterminator='\\r\\n'). Nothing is appended to
results/summary.csv: the lead appends after the independent verifier.
"""
import csv
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..'))
ARCH = '/root/sulfa-nlo-archive/rit-hpc/runs/SA_ClO4/b5_ownhw_20261124'
COL = ARCH + '/04_phonons_b5/collect'
DATE = '2026-11-29'
COMMIT = __import__('subprocess').run(['git','-C',REPO,'rev-parse','--short','HEAD'],capture_output=True,text=True).stdout.strip()   # analysis + generator committed before the rows are made
PENDING = ('[Accepted, Anantha ruling 1A, 29 Nov 2026: B5 items 1-2 judged on the symmetry-allowed (A-A, B-B) pattern blocks: '
           'hermiticity 1.37e-3, row-ASR 2.43e-4 Ry/bohr^2, at or below the KDP fresh levels; the excess of the literal complex measure '
           'sits in C2-forbidden A-B blocks that ph.x zeroes; lowest optical mode carries a +/-1.7 cm-1 bracket; '
           'validation/b5_own_hw_20261124/SA_ClO4_RESULT.md section 1] ')


def md5(fn, n=8):
    return hashlib.md5(open(fn, 'rb').read()).hexdigest()[:n]


def j(name):
    return json.load(open(os.path.join(HERE, name)))


def f6(x):
    return '%.6f' % x


def main():
    out_csv = sys.argv[1]
    A = j('SA_ClO4_ph_gamma_analysis.json')
    I = j('SA_ClO4_integrity_diag.json')
    H3 = j('SA_ClO4_d3hess_gamma_asym.json')
    V = j('SA_ClO4_verify_pi.json')
    VS = j('verifier_20261127/SA_ClO4_symblocks.json')   # independent verifier, 27 Nov (verify_symblocks.py)
    m_vs = md5(os.path.join(HERE, 'verifier_20261127', 'SA_ClO4_symblocks.json'))
    eps_par = json.load(open(ARCH + '/04_phonons_b5/c01/check_eps_parity.json'))
    arch_md5 = md5(ARCH + '/MD5SUMS')
    m_dyn, m_dyng, m_irout, m_col = (md5(COL + '/dynmat.out'), md5(COL + '/SA_ClO4_ph.dynG'),
                                      md5(COL + '/SA_ClO4_ir.out'), md5(COL + '/ph_collect.out'))
    m_ana, m_v3 = md5(os.path.join(HERE, 'SA_ClO4_ph_gamma_analysis.json')), md5(os.path.join(HERE, 'ph_gamma_analysis_v3.py'))
    header = next(csv.reader(open(os.path.join(REPO, 'results', 'summary.csv'), newline='')))
    assert header == ['system', 'quantity', 'value', 'unit', 'level_of_theory', 'source_file', 'date', 'git_commit',
                      'note'], header

    lot = ("QE 7.5 ph.x Gamma phonons with epsil + zeu (PBE; D3(BJ) two-body force constants from d3hess.x; SSSP 1.3 "
           "efficiency H/N/S/Cl US, C/O PAW; ecutwfc 70 / ecutrho 560 Ry; k 5x2x3 unshifted with symmetry, 16 k; "
           "92 bands (occupied); tr2_ph 1e-16; no scissor; geometry PBE-D3(BJ) relaxed); B5 on own hardware: 13 fresh "
           "start_irr chunks (c01 irreps 0-6 + E-field ... c13 138-149; 149 irreps, 150 modes) and a collection run "
           "solving nothing (validation/ph_rescue_20261119 procedure, no ph.x recover); machine rit-hpc (8 ranks per "
           "chunk; x86-64 QE 7.5 build h19104ac_2 = the build of record; rit-hpc build validation PASS 25 Nov, "
           "validation/rit-hpc_20261125/RESULT.md); dynmat.x asr='crystal'; frame x||a, y||b, z = x cross y "
           "(P2_1, point group 2)")
    src_dyn = ('%s/dynmat.out (md5 %s; rit-hpc:/data/runs/SA_ClO4/04_phonons_b5/collect; archive MD5SUMS %s)'
               % (COL, m_dyn, arch_md5))
    src_col = ('%s/ph_collect.out (md5 %s) and SA_ClO4_ph.dynG (md5 %s) (rit-hpc:/data/runs/SA_ClO4/04_phonons_b5/'
               'collect; archive MD5SUMS %s); orbit/group values: results/stage4/SA_ClO4/b5_gamma/'
               'SA_ClO4_ph_gamma_analysis.json (md5 %s; ph_gamma_analysis_v3.py %s)'
               % (COL, m_col, m_dyng, arch_md5, m_ana, m_v3))
    src_ana = ('results/stage4/SA_ClO4/b5_gamma/SA_ClO4_ph_gamma_analysis.json (md5 %s; ph_gamma_analysis_v3.py %s on '
               '%s/SA_ClO4_ph.dynG %s + SA_ClO4_ir.out %s + dynmat.out %s; rit-hpc:/data/runs/SA_ClO4/04_phonons_b5/'
               'collect; archive MD5SUMS %s)' % (m_ana, m_v3, COL, m_dyng, m_irout, m_dyn, arch_md5))
    rows = []

    def row(q, v, u, src, note):
        rows.append(['SA_ClO4', q, v, u, lot, src, DATE, COMMIT, PENDING + note])

    modes = {m['mode']: m for m in A['modes']}
    mrw = {m['mode']: m for m in A['mode_role_weights']}
    raw = A['freq_phx_raw_cm1'][:3]
    vr = I['verify_collect_reproduced']
    sp = I['split']
    ra = I['rowASR_split']
    fe = I['frequency_effect_of_nonhermiticity']
    assert A['imaginary_beyond_acoustic'] == [] and A['n_acoustic_abs_below_tol'] == 3
    # 1. stability
    row('Gamma_imaginary_modes_QE_ph', 'none', 'cm-1', src_dyn,
        "STABILITY: HANDOVER 'no imaginary modes' MET (SA_ClO4 dynamically stable at Gamma): no mode below -10 cm-1; "
        "3 acoustic %.2f/%.2f/%.2f after asr crystal (raw ph.x %.1f/%.1f/%.1f before ASR); lowest optical %s %.1f; "
        "B5 checks: check_fresh c01-c13 + collect PASS (rechecked on the Pi = job checks), check_irr0 PASS, "
        "epscheck vs s7 eps_full PASS (eps %.1e, Z* %.1e e); verify_collect (9f0b757a; Pi run = msi verify.json): "
        "symmetrised rebuild = dynG %.2e rel (n_symops_used %d), eps/Z* dynG = c01 tensors.xml %.1e/%.1e rel; "
        "Hermiticity %.2e Ry/bohr2 complex (real part %.2e, of which the d3hess.x D3 Hessian Gamma sum asymmetry %.2e, "
        "linear-response real part %.2e; imaginary part %.2e, removed by the Hermitian average + C2 symmetrisation as in ph.x: "
        "symmetrised rebuild = real dynG to %.1e abs), row-ASR max "
        "%.2e complex (real part %.2e); frequency effect of the whole real asymmetry <= %.2f cm-1 with the simple ASR, "
        "<= %.2f cm-1 (at the %.1f cm-1 mode) with the crystal ASR of dynmat.x "
        "(validation/b5_own_hw_20261124/SA_ClO4_RESULT.md); verifier 27 Nov: the imaginary part lies entirely in the "
        "C2-forbidden A-B pattern blocks (max |Im| %.1e there, %.1e in the allowed A-A/B-B blocks); allowed blocks only: "
        "Hermiticity %.2e Ry/bohr2 Cartesian (linear response %.2e), row-ASR max %.2e "
        "(results/stage4/SA_ClO4/b5_gamma/verifier_20261127/SA_ClO4_symblocks.json md5 %s)"
        % (modes[1]['freq_cm1'], modes[2]['freq_cm1'], modes[3]['freq_cm1'], raw[0], raw[1], raw[2],
           modes[4]['irrep_C2'], A['lowest_real_optical_cm1'], eps_par['eps_max_abs_diff'], eps_par['zeu_max_abs_diff'],
           V['rebuild_sym_vs_dynG']['rel'], V['n_symops_used'], V['eps_dynG_vs_tensors']['rel'],
           V['zeu_dynG_vs_tensors']['rel'], vr['hermiticity_maxabs'], sp['total']['cart_herm_real_maxabs'],
           H3['gamma_sum_asym_maxabs'], sp['linear_response_k_ge_1']['cart_herm_real_maxabs'],
           sp['total']['cart_herm_imag_maxabs'], V['rebuild_sym_vs_dynG']['max_abs'], vr['rowASR_max'], ra['real_max'], fe['optical_max_abs_shift_cm1'],
           VS['frequency_effect_of_real_asymmetry']['crystal_asr']['max_dev_vs_average_cm1'],
           VS['frequency_effect_of_real_asymmetry']['crystal_asr']['at_cm1'],
           VS['forbidden_blocks']['max_abs_imag'], VS['allowed_blocks']['max_abs_imag'],
           VS['allowed_blocks']['total']['cart_herm'], VS['allowed_blocks']['linear_response']['cart_herm'],
           VS['allowed_blocks']['total']['rowASR_max'], m_vs[:8]))

    # 2. frequency range and assignments (from the role weights)
    def rng(sel):
        fs = [modes[i]['freq_cm1'] for i in sel]
        return '%.2f-%.2f (%d modes)' % (min(fs), max(fs), len(sel))

    def hw(i, key):
        return dict(mrw[i]['H_by_donor']).get(key, 0.0)
    hi = [i for i in modes if modes[i]['freq_cm1'] > 2500]
    nh3 = [i for i in hi if hw(i, 'H on N[C,H,H,H]') > 0.5]
    nh2 = [i for i in hi if hw(i, 'H on N[H,H,S]') > 0.5]
    ch = [i for i in hi if hw(i, 'H on C[C,C,H]') > 0.5]
    assert sorted(nh3 + nh2 + ch) == sorted(hi)
    cnt = A['irrep_counts_optical']
    row('Gamma_freq_lowest_real_optical_max_QE_ph', '%.1f/%.1f' % (A['lowest_real_optical_cm1'], A['max_freq_cm1']),
        'cm-1', src_dyn,
        "%d optical modes = %d A + %d B (C2 labels from the structure's own 2 operations, C2 || y = b; characters of all "
        "optical modes match the table to %.1e; ph.x C_2 labels agree for all optical modes, %d/150 incl. the "
        "zero-frequency acoustic triplet); lowest optical %s %.1f (IR %.3f; eigenvector weight on perchlorate O %.2f); "
        "N-H stretches of NH3+ %s, H weight on the NH3+ H %.2f-%.2f; N-H stretches of SO2NH2 %s; aromatic C-H "
        "stretches %s; simple ASR on the dynG reproduces dynmat.x to %.2f cm-1; harmonic PBE-D3(BJ); full table "
        "results/stage4/SA_ClO4/b5_gamma/SA_ClO4_modes.csv"
        % (sum(cnt.values()), cnt['A'], cnt['B'], A['character_maxdev_optical'], A['phx_labels_agree'],
           modes[4]['irrep_C2'], modes[4]['freq_cm1'], modes[4]['IR_dynmat'], dict(mrw[4]['top_roles']).get('O[Cl]', 0.0),
           rng(nh3), min(hw(i, 'H on N[C,H,H,H]') for i in nh3), max(hw(i, 'H on N[C,H,H,H]') for i in nh3),
           rng(nh2), rng(ch), A['freq_simpleASR_vs_dynmat_maxdiff_cm1']))

    # 3. IR
    def desc(i):
        # heavy-atom roles from top_roles, H split by donor role
        w_ = [(r, w) for r, w in mrw[i]['top_roles'] if not r.startswith('H[')] + [tuple(x) for x in mrw[i]['H_by_donor']]
        w_.sort(key=lambda x: -x[1])
        top = ', '.join('%s %.2f' % (r, w) for r, w in w_[:2])
        return '%s %.2f (%.1f; %s)' % (modes[i]['irrep_C2'], modes[i]['freq_cm1'], modes[i]['IR_dynmat'], top)
    irc = A['IR_check_dynmat_over_mine']
    row('Gamma_IR_active_modes_QE_ph', '%d A + %d B (%d modes)' % (cnt['A'], cnt['B'], cnt['A'] + cnt['B']), '-', src_dyn,
        "point group 2: every optical mode is IR- and Raman-active (ph.x 'I+R'); A polarised along y (b), B in the xz "
        "(ac) plane; %d of %d above 0.01 (D/A)^2/amu; strongest (dynmat.x, (D/A)^2/amu; eigenvector weight by bonding "
        "role, role = species[bonded species], H by donor role): %s; dynmat.x IR = recomputed from Z* and the modes (e^2/amu) x "
        "4.8032^2 (median %.3f, range %.2f-%.2f)"
        % (A['IR_active_count_gt_0.01'], cnt['A'] + cnt['B'], '; '.join(desc(m['mode']) for m in A['IR_strongest'][:10]),
           irc['median'], irc['min'], irc['max']))

    # references from files of record
    import re
    dyn_txt = open(COL + '/dynmat.out').read()
    zasr = re.search(r'\|\| Z\*\(ASR\) - Z\*\(orig\)\|\| =\s*(\S+)', dyn_txt).group(1)
    summ = list(csv.reader(open(os.path.join(REPO, 'results', 'summary.csv'), newline='')))
    kdpb = {r[1]: r[2] for r in summ if r and r[0] == 'KDP_b_ice'}
    hi_rng = '%.2f-%.2f' % (min(modes[i]['freq_cm1'] for i in hi), max(modes[i]['freq_cm1'] for i in hi))
    # 4. Born effective charges
    zg = A['zstar_groups']
    orb = {o['atoms'][0]: o for o in A['zstar_orbits']}
    zsrc = src_col
    common = 'Born effective charge without ASR (ph.x zstareu; rows E, columns displacement); '

    def zrow(q, g, extra):
        d = zg[g]['mean_diag_xx_yy_zz']
        row(q, '%.5f/%.5f/%.5f' % tuple(d), 'e', zsrc, common + extra)
    for sp_, at in (('Cl', 39), ('S', 49)):
        o = orb[at]
        row('Zstar_QE_ph_%s_xx_yy_zz' % sp_, '%.5f/%.5f/%.5f' % tuple(o['diag_xx_yy_zz']), 'e', zsrc,
            common + "%s, one orbit, atoms %s (atom %d tensor; the C2 partner has the same diagonal and xz/zx, xy/yx/yz/zy "
            "change sign; equivariance %.1e); xz %.5f, zx %.5f; mean %.5f; principal values of the symmetric part "
            "%.5f/%.5f/%.5f" % (o['role'], '/'.join(map(str, o['atoms'])), at, A['zstar_equivariance_maxdev'],
                               o['xz_zx'][0], o['xz_zx'][1], o['mean'], *o['principal_sym']))

    def grp_note(g, label):
        G = zg[g]
        return ("%s: mean over %d orbits (%d atoms, representatives %s); mean xz %.5f, zx %.5f; isotropic mean %.5f "
                "(orbits %.5f to %.5f); diagonal ranges xx %.5f to %.5f, yy %.5f to %.5f, zz %.5f to %.5f; mean principal "
                "values %.5f/%.5f/%.5f"
                % (label, G['n_orbits'], G['n_atoms'], '/'.join(map(str, G['representative_atoms'])), G['mean_xz_zx'][0],
                   G['mean_xz_zx'][1], G['mean_iso'], G['iso_min_max'][0], G['iso_min_max'][1], G['diag_min'][0],
                   G['diag_max'][0], G['diag_min'][1], G['diag_max'][1], G['diag_min'][2], G['diag_max'][2],
                   *G['mean_principal_sym']))
    zrow('Zstar_QE_ph_O_perchlorate_xx_yy_zz', 'O[Cl]', grp_note('O[Cl]', 'perchlorate O (role O[Cl])'))
    zrow('Zstar_QE_ph_O_sulfonyl_xx_yy_zz', 'O[S]', grp_note('O[S]', 'sulfonyl O (role O[S])'))
    for q, at, lab in (('Zstar_QE_ph_N_ammonium_xx_yy_zz', 23, 'ammonium N of NH3+'),
                       ('Zstar_QE_ph_N_sulfonamide_xx_yy_zz', 21, 'sulfonamide N of SO2NH2')):
        o = orb[at]
        row(q, '%.5f/%.5f/%.5f' % tuple(o['diag_xx_yy_zz']), 'e', zsrc,
            common + "%s (role %s), one orbit, atoms %s (atom %d tensor); xz %.5f, zx %.5f; mean %.5f; principal values "
            "%.5f/%.5f/%.5f" % (lab, o['role'], '/'.join(map(str, o['atoms'])), at, o['xz_zx'][0], o['xz_zx'][1],
                                o['mean'], *o['principal_sym']))
    for q, g, lab in (('Zstar_QE_ph_H_ammonium_xx_yy_zz', 'H on N[C,H,H,H]', 'H of NH3+'),
                      ('Zstar_QE_ph_H_sulfonamide_xx_yy_zz', 'H on N[H,H,S]', 'H of SO2NH2'),
                      ('Zstar_QE_ph_H_aromatic_xx_yy_zz', 'H on C[C,C,H]', 'aromatic H (C-H)')):
        G = zg[g]
        per = '; '.join('H%d along D-H %.5f (d(D-H) %.4f A, H...%s %.4f A, angle %.1f deg)' % (
            r, orb[r]['Z_along_DH_bond'], orb[r]['d_DH_A'], orb[r]['acceptor_role'], orb[r]['d_HA_A'],
            orb[r]['angle_DHA_deg']) for r in G['representative_atoms'])
        zrow(q, g, grp_note(g, lab) + '; component along the D-H bond: mean %.5f (%.5f to %.5f); %s'
             % (G['Z_along_DH_bond_mean_min_max'][0], G['Z_along_DH_bond_mean_min_max'][1],
                G['Z_along_DH_bond_mean_min_max'][2], per))
    roles_c = [r for r in zg if r.startswith('C[')]
    zrow('Zstar_QE_ph_C_ring_mean_xx_yy_zz', 'C (all)', grp_note('C (all)', 'all 12 ring C') + '; by role: ' + '; '.join(
        '%s iso %.5f (diag %s)' % (r, zg[r]['mean_iso'], '/'.join('%.5f' % x for x in zg[r]['mean_diag_xx_yy_zz']))
        for r in roles_c))
    zs = A['zstar_sum_rule']['sum_tensor']
    row('Zstar_sum_rule_QE_ph_xx_yy_zz', '%s/%s/%s' % (f6(zs[0][0]), f6(zs[1][1]), f6(zs[2][2])), 'e', src_col,
        "sum of Z* over the 50 atoms (acoustic sum rule residual); xz %s, zx %s, xy = yx = yz = zy = 0; %.2f %% of max "
        "|Z*| (Cl zz); dynmat.x ||Z*(ASR) - Z*(orig)|| %s (dynmat.out); KDP_b sum rule %s e (summary.csv)"
        % (f6(zs[0][2]), f6(zs[2][0]), 100 * A['zstar_sum_rule']['rel_to_max_Z'], zasr,
           kdpb['Zstar_sum_rule_QE_ph_xx_yy_zz']))

    # 5. lattice term
    L = A['lattice_term']
    F = A['lattice_term_full']
    t = F['eps_ion_1064']['tensor']
    fs = F['eps_ion_1064']['fsum_limit']
    pct = [100 * (t[k][k] / fs[k][k] - 1) for k in range(3)]
    row('eps_ion_1064nm_QE_ph_xx_yy_zz_xz', '%s/%s/%s/%s' % (f6(t[0][0]), f6(t[1][1]), f6(t[2][2]), f6(t[0][2])), '-',
        src_ana,
        "lattice (ionic) term eps_ion(w) = (4 pi/Omega) sum_m Z_m Z_m^T/(w_m^2 - w^2), %d optical modes, Z* simple ASR, "
        "Omega %.2f bohr3 (%.2f A3) (PLAN 6.4.2); xy = yz = 0 (point group 2), tensor symmetric (asym %.1e); %.1f/%.1f/%.1f "
        "%% larger in magnitude than the high-frequency limit -(4 pi/(Omega w^2)) sum_k Z*_k Z*_k^T/M_k = %s/%s/%s, xz %s "
        "(N-H/C-H stretches %s cm-1); H share of the f-sum %.1f/%.1f/%.1f %% (xx/yy/zz); 532 nm %s/%s/%s/%s; "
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
        r = [x for x in nsp if tag in x['optic_json'] and x['wavelength_nm'] == lam]
        assert len(r) == 1
        return r[0]
    for lam, q, rowname in ((1064.0, 'Delta_n_lattice_term_1064nm_QE_ph', 'Delta_n_1064nm_production'),
                            (532.0, 'Delta_n_lattice_term_532nm_QE_ph', 'Delta_n_532nm_production')):
        kref = kdpb[q]
        p = pick('/production/', lam)
        ar = pick('/production_ar1083/', lam)
        a8 = pick('/a8_ar1083/', lam)
        assert p['dDelta_n'] == ar['dDelta_n'] or abs(p['dDelta_n'] - ar['dDelta_n']) <= 2e-6
        row(q, f6(p['dDelta_n']), '-', src_ana + '; electronic tensors from results/stage3/SA_ClO4/{production,'
            'production_ar1083,a8_ar1083}', "principal indices of eps_el + eps_ion (full tensors incl. xz, the definition "
            "of the SA_ClO4 Delta n rows) on the production IPA tensor (results/stage3/SA_ClO4/production/"
            "optic_hse_analysis.json md5 %s, row %s): principal n %s -> %s (dn %s); Delta n %s -> %s (JSON delta_n "
            "reproduced %s); eps_max axis %.2f -> %.2f deg from z; ar1083 (production_ar1083 md5 %s): %s -> %s "
            "(%s); A8 nbs2024 (a8_ar1083/optic_hse_nbs2024_analysis.json md5 %s): %s -> %s (%s); the lattice term is "
            "nearly isotropic, so Delta n barely changes (KDP_b, same row: %s); IPA, no local fields"
            % (p['optic_json_md5'][:8], rowname, '/'.join(f6(x) for x in p['n_el_principal']),
               '/'.join(f6(x) for x in p['n_with_lattice_principal']), '/'.join(f6(x) for x in p['dn_principal']),
               f6(p['Delta_n_el']), f6(p['Delta_n_with_lattice']),
               ('to %.1e' % p['Delta_n_el_vs_json']) if p['Delta_n_el_vs_json'] else 'exactly',
               p['eps_max_axis_angle_from_z_deg_el'], p['eps_max_axis_angle_from_z_deg_with_lattice'],
               ar['optic_json_md5'][:8], f6(ar['Delta_n_el']), f6(ar['Delta_n_with_lattice']), f6(ar['dDelta_n']),
               a8['optic_json_md5'][:8], f6(a8['Delta_n_el']), f6(a8['Delta_n_with_lattice']), f6(a8['dDelta_n']),
               kref))
    with open(out_csv, 'w', newline='') as fh:
        w = csv.writer(fh, lineterminator='\r\n')
        w.writerow(header)
        for r in rows:
            assert len(r) == len(header)
            w.writerow(r)
    print('%d rows -> %s' % (len(rows), out_csv))


if __name__ == '__main__':
    main()
