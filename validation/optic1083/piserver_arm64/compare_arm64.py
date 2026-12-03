#!/usr/bin/env python3
"""P5 (plan 16 Nov 2026): compare the piserver ARM64 ABINIT 10.8.3 optic runs with the msi x86 10.8.3 runs and the
10.0.3 references, with the checks of validation/optic1083/RESULT.md. Pure Python (no numpy); reads only optic text
outputs. Prints a report and writes a JSON file.

usage: python3 -I compare_arm64.py ARM REFS OUT.json
  ARM  = piserver run folder (AlP_k6/{v1083_T_nb38,v1083_F_nb38,v1083_F_nb38_np2}, KDP_c_nb160)
  REFS = folder holding  msi/AlP_k6/{v1083_T_nb38,v1083_F_nb38}, msi/KDP_c_nb160   (msi x86 10.8.3)
                         v1003/AlP_k6/{optic_k6_T_nb38,optic_k6_F_nb38}              (10.0.3, msi)
                         v1003/KDP_c/{optic_hse_nb160_T,optic_hse_nb160_F}            (10.0.3, piserver ARM, D5)

Definitions (as RESULT.md, compare_kdpc.py, spectrum_diff.py): column 1 = hbar*omega (eV), column 3 = chi(2) in pm/V;
d = chi/2; 'static' = first grid point (0.008163 eV); 1550 / 1064 nm by linear interpolation on the omega grid;
spectrum-wide difference = max_w |a - b| / max_w |b| (b = the reference). File comparison: all numeric rows, every value
column, max |a - b| / max |b| per column (the worst column reported), plus the count of rows identical as printed.
"""
import filecmp
import glob
import json
import os
import sys

HC = 1239.84198
POINTS = [('static', None), ('1550 nm', HC / 1550.0), ('1064 nm', HC / 1064.0)]


def isnum(t):
    try:
        float(t)
        return True
    except ValueError:
        return False


def rows(path, blocks=False):
    """numeric rows; with blocks=True each row is prefixed by its block index (a block ends at a non-numeric line)"""
    out, blk, prev_num = [], 0, False
    for line in open(path):
        s = line.split()
        if s and not s[0].startswith('#') and all(isnum(t) for t in s):
            out.append([blk] + s if blocks else s)
            prev_num = True
        elif prev_num:
            blk += 1
            prev_num = False
    return out


def file_cmp(a, b):
    """column 0 = energy (eV): max abs difference; value columns: max |a-b| / max |b| per block and column (linopt has
    7 blocks: Im eps, Re eps, |eps|, kappa, n, R, alpha), worst reported; rows identical as printed with and without
    the energy column"""
    ra, rb = rows(a, True), rows(b, True)
    res = dict(file=os.path.basename(a), bytes_identical=filecmp.cmp(a, b, shallow=False), rows=[len(ra), len(rb)])
    if len(ra) != len(rb) or any(len(x) != len(y) or x[0] != y[0] for x, y in zip(ra, rb)):
        res['note'] = 'row, block or column counts differ'
        res['max_rel'] = None
        return res
    res['identical_rows'] = sum(x[1:] == y[1:] for x, y in zip(ra, rb))
    res['identical_value_rows'] = sum(x[2:] == y[2:] for x, y in zip(ra, rb))
    res['energy_max_abs_eV'] = max(abs(float(x[1]) - float(y[1])) for x, y in zip(ra, rb))
    worst, where = 0.0, None
    for blk in sorted(set(x[0] for x in ra)):
        A_ = [x for x in ra if x[0] == blk]
        B_ = [y for y in rb if y[0] == blk]
        for j in range(2, len(A_[0])):
            xa = [float(r[j]) for r in A_]
            xb = [float(r[j]) for r in B_]
            d = max(abs(p - q) for p, q in zip(xa, xb))
            m = max(abs(q) for q in xb)
            r = d / m if m > 0 else (0.0 if d == 0 else float('inf'))
            if r > worst:
                worst, where = r, dict(block=blk, column=j - 1)
    res['max_rel'] = worst
    res['max_rel_at'] = where
    return res


def dir_cmp(da, db, stem_a, stem_b, label):
    """every output file of run A against the same-suffix file of run B (logs, time files excluded)"""
    fa = sorted(glob.glob(os.path.join(da, stem_a + '_0*.out')))
    out = []
    for f in fa:
        suf = os.path.basename(f)[len(stem_a):]
        g = os.path.join(db, stem_b + suf)
        if os.path.isfile(g):
            out.append(file_cmp(f, g))
        else:
            out.append(dict(file=os.path.basename(f), missing_in_ref=True))
    n = len(out)
    nb = sum(1 for r in out if r.get('bytes_identical'))
    nrow = sum(1 for r in out if r.get('identical_rows') == r.get('rows', [None])[0])
    nval = sum(1 for r in out if r.get('identical_value_rows') == r.get('rows', [None])[0])
    mx = max((r['max_rel'] for r in out if r.get('max_rel') is not None), default=None)
    de = max((r['energy_max_abs_eV'] for r in out if 'energy_max_abs_eV' in r), default=None)
    summ = dict(label=label, files=n, bytes_identical=nb, all_rows_identical_as_printed=nrow,
                all_value_columns_identical_as_printed=nval, energy_max_abs_eV=de, worst_max_rel=mx,
                missing=[r['file'] for r in out if r.get('missing_in_ref')])
    return summ, out


def load_chi(path):
    r = rows(path)
    return [float(x[0]) for x in r], [float(x[2]) for x in r]


def interp(E, y, e0):
    for i in range(len(E) - 1):
        if E[i] <= e0 <= E[i + 1]:
            t = (e0 - E[i]) / (E[i + 1] - E[i])
            return y[i] + t * (y[i + 1] - y[i])
    return None


def points(re_path):
    E, re_ = load_chi(re_path)
    _, im_ = load_chi(re_path.replace('TotRe', 'TotIm'))
    out = {}
    for name, e0 in POINTS:
        if e0 is None:
            out[name] = [re_[0] / 2, im_[0] / 2]
        else:
            out[name] = [interp(E, re_, e0) / 2, interp(E, im_, e0) / 2]
    return out


def spec(a_re, b_re, emax=1e9):
    res = {}
    for part, (pa, pb) in (('Re', (a_re, b_re)), ('Im', (a_re.replace('TotRe', 'TotIm'), b_re.replace('TotRe', 'TotIm')))):
        Ea, ya = load_chi(pa)
        Eb, yb = load_chi(pb)
        assert len(Ea) == len(Eb) and all(abs(x - y) < 1e-5 for x, y in zip(Ea, Eb)), (pa, pb)
        sel = [(e, x, y) for e, x, y in zip(Ea, ya, yb) if e <= emax]
        m = max(abs(y) for _, _, y in sel)
        dd, ed = max((abs(x - y), e) for e, x, y in sel)
        res[part] = dict(max_abs_diff_pm_V=dd, at_eV=ed, max_abs_ref_pm_V=m, ratio=dd / m, n=len(sel))
    return res


def main(arm, refs, js):
    J = dict(alp={}, kdpc={})
    A = lambda *p: os.path.join(arm, *p)  # noqa: E731
    Rf = lambda *p: os.path.join(refs, *p)  # noqa: E731
    say = print

    # ---------------- Validation 1: AlP ----------------
    say('=== Validation 1: AlP k6, nband_sum 38 (piserver ARM64 10.8.3 vs msi x86 10.8.3 and 10.0.3) ===')
    for lab, (da, sa, db, sb) in {
        'T: ARM 10.8.3 vs x86 10.8.3 (all files)': (A('AlP_k6/v1083_T_nb38'), 'v1083_T_nb38', Rf('msi/AlP_k6/v1083_T_nb38'), 'v1083_T_nb38'),
        'F: ARM 10.8.3 vs x86 10.8.3 (all files)': (A('AlP_k6/v1083_F_nb38'), 'v1083_F_nb38', Rf('msi/AlP_k6/v1083_F_nb38'), 'v1083_F_nb38'),
        'T: ARM 10.8.3 vs 10.0.3 T (all files)': (A('AlP_k6/v1083_T_nb38'), 'v1083_T_nb38', Rf('v1003/AlP_k6/optic_k6_T_nb38'), 'optic_k6_T_nb38'),
    }.items():
        s, det = dir_cmp(da, db, sa, sb, lab)
        J['alp'][lab] = dict(summary=s, files=det)
        say('%-43s files %2d, bytes-identical %2d, all rows identical %2d, all value columns identical %2d, '
            'max|dE| %.1e eV, worst max|d|/max %.2e, missing %s'
            % (lab, s['files'], s['bytes_identical'], s['all_rows_identical_as_printed'],
               s['all_value_columns_identical_as_printed'], s['energy_max_abs_eV'], s['worst_max_rel'], s['missing']))
    # the RESULT.md table rows
    tab = [
        ('10.8.3 nlinopt .TRUE. vs 10.0.3 nlinopt', A('AlP_k6/v1083_T_nb38/v1083_T_nb38_0001_0002_0003-ChiTotRe.out'),
         Rf('v1003/AlP_k6/optic_k6_T_nb38/optic_k6_T_nb38_0001_0002_0003-ChiTotRe.out')),
        ('10.8.3 nonlin2 .TRUE. vs 10.0.3 nonlin2 .TRUE.', A('AlP_k6/v1083_T_nb38/v1083_T_nb38_0001_0002_0003-ChiSHGTotRe.out'),
         Rf('v1003/AlP_k6/optic_k6_T_nb38/optic_k6_T_nb38_0001_0002_0003-ChiSHGTotRe.out')),
        ('10.8.3 nonlin2 .FALSE. vs 10.0.3 nonlin2 .FALSE.', A('AlP_k6/v1083_F_nb38/v1083_F_nb38_0001_0002_0003-ChiSHGTotRe.out'),
         Rf('v1003/AlP_k6/optic_k6_F_nb38/optic_k6_F_nb38_0001_0002_0003-ChiSHGTotRe.out')),
        ('10.8.3 nlinopt .FALSE. vs 10.0.3 nonlin2 .FALSE.', A('AlP_k6/v1083_F_nb38/v1083_F_nb38_0001_0002_0003-ChiTotRe.out'),
         Rf('v1003/AlP_k6/optic_k6_F_nb38/optic_k6_F_nb38_0001_0002_0003-ChiSHGTotRe.out')),
        ('ARM nlinopt .TRUE. vs x86 nlinopt .TRUE.', A('AlP_k6/v1083_T_nb38/v1083_T_nb38_0001_0002_0003-ChiTotRe.out'),
         Rf('msi/AlP_k6/v1083_T_nb38/v1083_T_nb38_0001_0002_0003-ChiTotRe.out')),
        ('ARM nonlin2 .TRUE. vs x86 nonlin2 .TRUE.', A('AlP_k6/v1083_T_nb38/v1083_T_nb38_0001_0002_0003-ChiSHGTotRe.out'),
         Rf('msi/AlP_k6/v1083_T_nb38/v1083_T_nb38_0001_0002_0003-ChiSHGTotRe.out')),
        ('ARM nlinopt .FALSE. vs x86 nlinopt .FALSE.', A('AlP_k6/v1083_F_nb38/v1083_F_nb38_0001_0002_0003-ChiTotRe.out'),
         Rf('msi/AlP_k6/v1083_F_nb38/v1083_F_nb38_0001_0002_0003-ChiTotRe.out')),
        ('ARM nonlin2 .FALSE. vs x86 nonlin2 .FALSE.', A('AlP_k6/v1083_F_nb38/v1083_F_nb38_0001_0002_0003-ChiSHGTotRe.out'),
         Rf('msi/AlP_k6/v1083_F_nb38/v1083_F_nb38_0001_0002_0003-ChiSHGTotRe.out')),
    ]
    J['alp']['table'] = {}
    say('\n%-50s %12s %12s   first point Re chi (a vs b)' % ('comparison (999 frequencies)', 'Re max|d|/max', 'Im max|d|/max'))
    for lab, a, b in tab:
        s = spec(a, b)
        Ea, ya = load_chi(a)
        Eb, yb = load_chi(b)
        J['alp']['table'][lab] = dict(spec=s, first=[Ea[0], ya[0], yb[0]])
        say('%-50s %12.2e %12.2e   %.6f vs %.6f (%.3f eV)' % (lab, s['Re']['ratio'], s['Im']['ratio'], ya[0], yb[0], Ea[0]))
    lin = file_cmp(A('AlP_k6/v1083_T_nb38/v1083_T_nb38_0001_0001-linopt.out'),
                   Rf('v1003/AlP_k6/optic_k6_T_nb38/optic_k6_T_nb38_0001_0001-linopt.out'))
    J['alp']['linopt_vs_1003'] = lin
    say('linopt (eps_xx) ARM 10.8.3 vs 10.0.3: bytes identical %s, rows identical %s/%s, value rows identical %s/%s, '
        'max|dE| %.1e eV, max rel %.2e at %s'
        % (lin['bytes_identical'], lin.get('identical_rows'), lin['rows'][0], lin.get('identical_value_rows'),
           lin['rows'][0], lin['energy_max_abs_eV'], lin['max_rel'], lin['max_rel_at']))
    for lab, a, b in (('ARM vs x86 10.8.3 (T)', 'AlP_k6/v1083_T_nb38/v1083_T_nb38_0001_0001-linopt.out', 'msi/AlP_k6/v1083_T_nb38/v1083_T_nb38_0001_0001-linopt.out'),
                      ('ARM vs x86 10.8.3 (F)', 'AlP_k6/v1083_F_nb38/v1083_F_nb38_0001_0001-linopt.out', 'msi/AlP_k6/v1083_F_nb38/v1083_F_nb38_0001_0001-linopt.out'),
                      ('ARM 2 ranks vs ARM 1 rank (F)', 'AlP_k6/v1083_F_nb38_np2/v1083_F_nb38_0001_0001-linopt.out', 'AlP_k6/v1083_F_nb38/v1083_F_nb38_0001_0001-linopt.out'),
                      ('ARM 2 ranks vs x86 1 rank (F)', 'AlP_k6/v1083_F_nb38_np2/v1083_F_nb38_0001_0001-linopt.out', 'msi/AlP_k6/v1083_F_nb38/v1083_F_nb38_0001_0001-linopt.out')):
        bb = Rf(b) if b.startswith('msi/') else A(b)
        r = file_cmp(A(a), bb)
        J['alp']['linopt ' + lab] = r
        say('linopt %-30s bytes identical %s, rows identical %s/%s, max|dE| %.1e eV, max rel %.2e at %s'
            % (lab, r['bytes_identical'], r.get('identical_rows'), r['rows'][0], r['energy_max_abs_eV'], r['max_rel'], r['max_rel_at']))
    # (R+AR)/R in 10.8.3 nlinopt at the first points
    _, rT = load_chi(A('AlP_k6/v1083_T_nb38/v1083_T_nb38_0001_0002_0003-ChiTotRe.out'))
    _, rF = load_chi(A('AlP_k6/v1083_F_nb38/v1083_F_nb38_0001_0002_0003-ChiTotRe.out'))
    J['alp']['RAR_over_R_first3'] = [rF[i] / rT[i] for i in range(3)]
    say('(R+AR)/R, 10.8.3 nlinopt ARM, first three points: %s' % ' / '.join('%.4f' % x for x in J['alp']['RAR_over_R_first3']))
    # MPI: 2 ranks vs 1 rank, byte for byte
    s, det = dir_cmp(A('AlP_k6/v1083_F_nb38_np2'), A('AlP_k6/v1083_F_nb38'), 'v1083_F_nb38', 'v1083_F_nb38', 'np2 vs np1')
    J['alp']['np2_vs_np1'] = dict(summary=s, files=det)
    say('MPI AlP .FALSE. 2 ranks vs 1 rank (ARM): %d of %d files byte-identical' % (s['bytes_identical'], s['files']))

    # ---------------- Validation 2: KDP_c nb160 ----------------
    say('\n=== Validation 2: KDP_c_midH, nband_sum 160, HSE scissor 0.0669227 Ha, xyz (d14) and zxy (d36) ===')
    for lab, (da, sa, db, sb) in {
        'T: ARM 10.8.3 vs x86 10.8.3 (all files)': (A('KDP_c_nb160'), 'v1083_T', Rf('msi/KDP_c_nb160'), 'v1083_T'),
        'Fn: ARM 10.8.3 vs x86 10.8.3 (all files)': (A('KDP_c_nb160'), 'v1083_Fn', Rf('msi/KDP_c_nb160'), 'v1083_Fn'),
        'T: ARM 10.8.3 vs ARM 10.0.3 T (all files)': (A('KDP_c_nb160'), 'v1083_T', Rf('v1003/KDP_c/optic_hse_nb160_T'), 'optic_hse_nb160_T'),
    }.items():
        s, det = dir_cmp(da, db, sa, sb, lab)
        J['kdpc'][lab] = dict(summary=s, files=det)
        say('%-43s files %2d, bytes-identical %2d, all rows identical %2d, all value columns identical %2d, '
            'max|dE| %.1e eV, worst max|d|/max %.2e, missing %s'
            % (lab, s['files'], s['bytes_identical'], s['all_rows_identical_as_printed'],
               s['all_value_columns_identical_as_printed'], s['energy_max_abs_eV'], s['worst_max_rel'], s['missing']))
    comps = {'xyz (d14)': '0001_0002_0003', 'zxy (d36)': '0003_0001_0002'}
    J['kdpc']['points'] = {}
    for cn, tag in comps.items():
        P = dict(
            arm_T_nlin=points(A('KDP_c_nb160', 'v1083_T_%s-ChiTotRe.out' % tag)),
            arm_T_nonlin2=points(A('KDP_c_nb160', 'v1083_T_%s-ChiSHGTotRe.out' % tag)),
            arm_Fn_nlin=points(A('KDP_c_nb160', 'v1083_Fn_%s-ChiTotRe.out' % tag)),
            x86_T_nlin=points(Rf('msi/KDP_c_nb160', 'v1083_T_%s-ChiTotRe.out' % tag)),
            x86_Fn_nlin=points(Rf('msi/KDP_c_nb160', 'v1083_Fn_%s-ChiTotRe.out' % tag)),
            v1003_T_nlin=points(Rf('v1003/KDP_c/optic_hse_nb160_T', 'optic_hse_nb160_T_%s-ChiTotRe.out' % tag)),
            v1003_F_nonlin2=points(Rf('v1003/KDP_c/optic_hse_nb160_F', 'optic_hse_nb160_F_%s-ChiSHGTotRe.out' % tag)),
        )
        Q = {}
        for p, _ in POINTS:
            Q[p] = dict(
                d_arm_T=P['arm_T_nlin'][p], d_arm_Fn_half=[P['arm_Fn_nlin'][p][0] / 2, P['arm_Fn_nlin'][p][1] / 2],
                armFn_over_x86Fn_minus1=P['arm_Fn_nlin'][p][0] / P['x86_Fn_nlin'][p][0] - 1,
                armT_over_x86T_minus1=P['arm_T_nlin'][p][0] / P['x86_T_nlin'][p][0] - 1,
                armT_over_1003T_minus1=P['arm_T_nlin'][p][0] / P['v1003_T_nlin'][p][0] - 1,
                armFn_over_1003F=P['arm_Fn_nlin'][p][0] / P['v1003_F_nonlin2'][p][0],
                x86Fn_over_1003F=P['x86_Fn_nlin'][p][0] / P['v1003_F_nonlin2'][p][0],
                RAR_over_R_arm=P['arm_Fn_nlin'][p][0] / P['arm_T_nlin'][p][0],
                RAR_over_R_x86=P['x86_Fn_nlin'][p][0] / P['x86_T_nlin'][p][0])
        J['kdpc']['points'][cn] = dict(raw=P, derived=Q)
        say('\n-- %s' % cn)
        say('%-44s' % '' + ''.join('%16s' % p for p, _ in POINTS))
        for key, fmt in (('d_arm_T', 'Re d .TRUE. ARM (pm/V)'), ('d_arm_Fn_half', 'Re d true = Fn/2 ARM (pm/V)')):
            say('%-44s' % fmt + ''.join('%16.6f' % Q[p][key][0] for p, _ in POINTS))
        for key, fmt, f in (('armT_over_x86T_minus1', 'ARM/x86 - 1, .TRUE. nlinopt', '%16.1e'),
                            ('armT_over_1003T_minus1', 'ARM 10.8.3/10.0.3 - 1, .TRUE. nlinopt', '%16.1e'),
                            ('armFn_over_x86Fn_minus1', 'ARM/x86 - 1, .FALSE. nlinopt', '%16.1e'),
                            ('armFn_over_1003F', 'ARM nlinopt .F. / 10.0.3 nonlin2 .F.', '%16.5f'),
                            ('x86Fn_over_1003F', 'x86 nlinopt .F. / 10.0.3 nonlin2 .F.', '%16.5f'),
                            ('RAR_over_R_arm', '(R+AR)/R ARM 10.8.3', '%16.4f'),
                            ('RAR_over_R_x86', '(R+AR)/R x86 10.8.3', '%16.4f')):
            say('%-44s' % fmt + ''.join(f % Q[p][key] for p, _ in POINTS))
        sp_all = spec(A('KDP_c_nb160', 'v1083_Fn_%s-ChiTotRe.out' % tag),
                      Rf('v1003/KDP_c/optic_hse_nb160_F', 'optic_hse_nb160_F_%s-ChiSHGTotRe.out' % tag))
        sp_low = spec(A('KDP_c_nb160', 'v1083_Fn_%s-ChiTotRe.out' % tag),
                      Rf('v1003/KDP_c/optic_hse_nb160_F', 'optic_hse_nb160_F_%s-ChiSHGTotRe.out' % tag), 3.5)
        sp_x86 = spec(A('KDP_c_nb160', 'v1083_Fn_%s-ChiTotRe.out' % tag),
                      Rf('msi/KDP_c_nb160', 'v1083_Fn_%s-ChiTotRe.out' % tag))
        sp_T1003 = spec(A('KDP_c_nb160', 'v1083_T_%s-ChiTotRe.out' % tag),
                        Rf('v1003/KDP_c/optic_hse_nb160_T', 'optic_hse_nb160_T_%s-ChiTotRe.out' % tag))
        J['kdpc']['points'][cn]['spectrum'] = dict(Fn_vs_1003F_all=sp_all, Fn_vs_1003F_below3p5=sp_low,
                                                   Fn_arm_vs_x86=sp_x86, T_arm_vs_1003T=sp_T1003)
        say('spectrum, ARM nlinopt .F. vs 10.0.3 nonlin2 .F.: Re %.2e (at %.2f eV), Im %.2e; for E < 3.5 eV: Re %.2e, Im %.2e'
            % (sp_all['Re']['ratio'], sp_all['Re']['at_eV'], sp_all['Im']['ratio'], sp_low['Re']['ratio'], sp_low['Im']['ratio']))
        say('spectrum, ARM vs x86 nlinopt .F.: Re %.2e, Im %.2e; ARM 10.8.3 vs 10.0.3 nlinopt .T.: Re %.2e, Im %.2e'
            % (sp_x86['Re']['ratio'], sp_x86['Im']['ratio'], sp_T1003['Re']['ratio'], sp_T1003['Im']['ratio']))
    json.dump(J, open(js, 'w'), indent=1)


if __name__ == '__main__':
    main(*sys.argv[1:4])
