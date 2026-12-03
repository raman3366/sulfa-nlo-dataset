#!/usr/bin/env python3
"""optic inputs of the M1 validations of the ABINIT 10.8.3 msi build (PLAN_2026-11-16_decisions.md §3, items (a), (b),
(d), (e)), each a scripted copy of a recorded input with only the edits listed below (no number typed by hand except
the component lists, which are the point-group-allowed subsets printed by optic_analysis.projector from gs.abi).

usage (repo root): python3 validation/optic1083/m1/make_m1_inputs.py
writes validation/optic1083/m1/inputs/<case>.in, MD5SUMS.txt and DIFFS.txt (unified diff source -> each input).

Cases (source -> edits):
  a1_kdpc_nb440_T   validation/optic_antiresonant/inputs/optic_hse_evk_KDP_c.in (= production optic_hse.in, EVK file
                    names; checked here) -> lin_comp 11,33; nonlin_comp 123,312 (default route, no do_antiresonant)
  a2_kdpa_nb160_T   validation/optic_antiresonant/inputs/KDP_a_Fdd2/optic_kdpa_hse_nb160_T.in byte for byte
  b1_kdpc_nb240_Fn  validation/optic1083/KDP_c_nb160/v1083_Fn.in -> nband_sum 240
  b1_kdpc_nb240_Tn  the same with do_antiresonant .TRUE. (the nlinopt-only twin)
  b2_kdpa_nb160_Fn  a2 input -> do_antiresonant .FALSE., no nonlin2 components (as v1083_T.in -> v1083_Fn.in)
  b3_kdpc_nb440_Fn_zxy  validation/optic_antiresonant/inputs/optic_hse_arF_zxy.in (P2) -> its nonlin2 component 312
                    moved to nlinopt (num_nonlin_comp 1, nonlin_comp 312; num_nonlin2_comp 0)
  d1_clo4_nbs253_Fn results/stage3/SA_ClO4/production/optic_hse_nbs253.in -> do_antiresonant .FALSE.; nonlin_comp =
                    the 8 components allowed in point group 2 (P2_1)
  d2_h2po4_nbs253_Fn results/stage3/SA_H2PO4/production/optic_hse_nbs253.in -> EVK/GSR file names;
                    do_antiresonant .FALSE.; nonlin_comp = the 10 components allowed in point group m (Pc)
"""
import difflib, hashlib, os, re, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
OUT = os.path.join(ROOT, 'validation/optic1083/m1/inputs')
PROD_KDPC = 'results/stage3/KDP_c_midH/production/optic_hse.in'
ALLOWED = {  # optic_analysis.point_group + projector on systems/<ID>/03_abinit_optics/gs.abi (symprec 1e-3 A)
    'SA_ClO4': '123,112,211,222,233,213,323,312',
    'SA_H2PO4': '111,122,133,113,223,212,311,322,333,313',
}


def die(m):
    sys.exit('make_m1_inputs: ' + m)


def rd(f):
    with open(os.path.join(ROOT, f)) as fh:
        return fh.read()


def sub1(pat, rep, s, n=1, flags=re.M):
    t, k = re.subn(pat, rep, s, flags=flags)
    if k != n:
        die(f'pattern {pat!r}: {k} matches, expected {n}')
    return t


def to_evk(s):
    s = sub1(r"'ddk_([xyz])o_1WF\d+'", r"'ddk_\1o_EVK.nc'", s, 3)
    return sub1(r"'nscf_fullbzo_WFK'", "'nscf_fullbzo_GSR.nc'", s)


def in_prod_order(allowed, prod_list):
    a = set(allowed.split(','))
    out = [c for c in prod_list if c in a]
    if len(out) != len(a):
        die(f'allowed list {allowed} not a subset of {prod_list}')
    return out


def set_nonlin(s, comps):
    return sub1(r'^ num_nonlin_comp = \d+,\n nonlin_comp = [0-9,]+\n',
                ' num_nonlin_comp = %d,\n nonlin_comp = %s,\n' % (len(comps), ','.join(comps)), s)


def add_ar(s, flag):
    return sub1(r'^( nband_sum  = \d+\n)', r'\g<1> do_antiresonant = %s,\n' % flag, s)


cases = {}
# (a1)
evk_c = rd('validation/optic_antiresonant/inputs/optic_hse_evk_KDP_c.in')
if to_evk(rd(PROD_KDPC)) != evk_c:
    die('optic_hse_evk_KDP_c.in is not the production KDP_c input with EVK file names')
t = sub1(r'^ num_lin_comp = 6,\n lin_comp = 11,22,33,23,13,12,\n', ' num_lin_comp = 2,\n lin_comp = 11,33,\n', evk_c)
cases['a1_kdpc_nb440_T'] = ('validation/optic_antiresonant/inputs/optic_hse_evk_KDP_c.in', set_nonlin(t, ['123', '312']))
# (a2)
a2src = 'validation/optic_antiresonant/inputs/KDP_a_Fdd2/optic_kdpa_hse_nb160_T.in'
cases['a2_kdpa_nb160_T'] = (a2src, rd(a2src))
# (b1)
fn = rd('validation/optic1083/KDP_c_nb160/v1083_Fn.in')
t = sub1(r'^( nband_sum  = )160\n', r'\g<1>240\n', fn)
cases['b1_kdpc_nb240_Fn'] = ('validation/optic1083/KDP_c_nb160/v1083_Fn.in', t)
cases['b1_kdpc_nb240_Tn'] = ('validation/optic1083/KDP_c_nb160/v1083_Fn.in',
                             sub1(r'^ do_antiresonant = \.FALSE\.,\n', ' do_antiresonant = .TRUE.,\n', t))
# (b2)
t = sub1(r'^ do_antiresonant = \.TRUE\.,\n', ' do_antiresonant = .FALSE.,\n', rd(a2src))
t = sub1(r'^ num_nonlin2_comp = 5,\n nonlin2_comp = [0-9,]+\n', ' num_nonlin2_comp = 0,\n', t)
cases['b2_kdpa_nb160_Fn'] = (a2src, t)
# (b3)
p2 = 'validation/optic_antiresonant/inputs/optic_hse_arF_zxy.in'
t = sub1(r'^ num_nonlin_comp = 0,\n', ' num_nonlin_comp = 1,\n nonlin_comp = 312,\n', rd(p2))
t = sub1(r'^ num_nonlin2_comp = 1,\n nonlin2_comp = 312,\n', ' num_nonlin2_comp = 0,\n', t)
cases['b3_kdpc_nb440_Fn_zxy'] = (p2, t)
# (d1), (d2)
for case, sid, src, evk in (('d1_clo4_nbs253_Fn', 'SA_ClO4', 'results/stage3/SA_ClO4/production/optic_hse_nbs253.in', False),
                            ('d2_h2po4_nbs253_Fn', 'SA_H2PO4', 'results/stage3/SA_H2PO4/production/optic_hse_nbs253.in', True)):
    s = rd(src)
    if evk:
        s = to_evk(s)
    prod_list = re.search(r'^ nonlin_comp = ([0-9,]+)\n', s, re.M).group(1).rstrip(',').split(',')
    if len(prod_list) != 18:
        die(f'{src}: expected the 18-component production list')
    s = set_nonlin(add_ar(s, '.FALSE.'), in_prod_order(ALLOWED[sid], prod_list))
    cases[case] = (src, s)

os.makedirs(OUT, exist_ok=True)
md5s, diffs = [], []
for case, (src, text) in cases.items():
    with open(os.path.join(OUT, case + '.in'), 'w') as fh:
        fh.write(text)
    md5s.append(f'{hashlib.md5(text.encode()).hexdigest()}  {case}.in')
    srctext = rd(src)
    diffs.append(f'### {case}.in  (source {src}, md5 {hashlib.md5(srctext.encode()).hexdigest()})\n' +
                 ''.join(difflib.unified_diff(srctext.splitlines(True), text.splitlines(True), src, case + '.in')))
with open(os.path.join(OUT, 'MD5SUMS.txt'), 'w') as fh:
    fh.write('\n'.join(md5s) + '\n')
with open(os.path.join(OUT, 'DIFFS.txt'), 'w') as fh:
    fh.write('\n'.join(diffs))
print('\n'.join(md5s))
