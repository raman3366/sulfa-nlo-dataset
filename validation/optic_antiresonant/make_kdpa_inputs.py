#!/usr/bin/env python3
"""optic inputs of the anti-resonant (AR) factor test for KDP_a_Fdd2 (D5, KDP_a item), made from the production input
by the same edits that turned the KDP_c_midH production input into inputs/optic_hse_nb160_{T,F}.in.

usage (repo root): python3 validation/optic_antiresonant/make_kdpa_inputs.py [NBAND_SUM]   (default 160)

Step A, production -> EVK route: results/stage3/KDP_a_Fdd2/production/optic_hse.in with only the four file names
  changed (ddk_?o_1WF4x -> ddk_?o_EVK.nc, nscf_fullbzo_WFK -> nscf_fullbzo_GSR.nc); must equal
  validation/optic_evk_rerun/KDP_a_Fdd2/optic_hse_evk.in byte for byte (the 132/132-identical EVK rerun).
Step B, EVK input -> AR test inputs (function ar_inputs): nband_sum; do_antiresonant .TRUE./.FALSE.; num_lin_comp 0
  (lin_comp line dropped); nonlin_comp = the SHG list (T) or none (F); nonlin2_comp = the SHG list.
  Self-check: step B applied to inputs/optic_hse_evk_KDP_c.in with KDP_c's list 123,312 reproduces
  inputs/optic_hse_nb160_T.in and _F.in byte for byte, so the KDP_a inputs differ from production exactly as KDP_c's.
SHG list: the symmetry-allowed components of the production analysis (results/stage3/KDP_a_Fdd2/production/
  optic_hse_analysis.json, chi2 'computed' minus 'forbidden', point group mm2 from gs.abi), written with the indices
  of the production nonlin_comp list (x=1, y=2, z=3 of the calculation frame x || a, y || b, z || c of the Fdd2 cell).
Writes validation/optic_antiresonant/inputs/KDP_a_Fdd2/: optic_kdpa_hse_nb<N>_{T,F}.in, MD5SUMS.txt (all such inputs present) and
  diff_vs_production.txt (N = 160) or diff_vs_production_nb<N>.txt (unified diffs production -> each input, and KDP_c
  production(EVK) -> KDP_c nb160 inputs)."""
import difflib, hashlib, json, os, re, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
P = lambda *a: os.path.join(ROOT, *a)
NB = int(sys.argv[1]) if len(sys.argv) > 1 else 160
PROD = 'results/stage3/KDP_a_Fdd2/production/optic_hse.in'
EVK = 'validation/optic_evk_rerun/KDP_a_Fdd2/optic_hse_evk.in'
AJ = 'results/stage3/KDP_a_Fdd2/production/optic_hse_analysis.json'
KC = 'validation/optic_antiresonant/inputs/'
OUT = 'validation/optic_antiresonant/inputs/KDP_a_Fdd2/'
IDX = {'x': '1', 'y': '2', 'z': '3'}


def die(m):
    sys.exit('make_kdpa_inputs: ' + m)


def sub1(pat, rep, s, n=1, flags=0):
    t, k = re.subn(pat, rep, s, flags=flags)
    if k != n:
        die(f'pattern {pat!r}: {k} matches, expected {n}')
    return t


def to_evk(s):
    s = sub1(r"'ddk_([xyz])o_1WF\d+'", r"'ddk_\1o_EVK.nc'", s, 3)
    return sub1(r"'nscf_fullbzo_WFK'", "'nscf_fullbzo_GSR.nc'", s)


def ar_inputs(s, comps, nb):
    """the KDP_c edits: returns {'T': text, 'F': text}"""
    lst = ','.join(comps) + ','
    s = sub1(r'^( nband_sum  = )\d+\n', r'\g<1>%d\n' % nb, s, flags=re.M)
    s = sub1(r'^ num_lin_comp = \d+,\n lin_comp = [0-9,]+\n', ' num_lin_comp = 0,\n', s, flags=re.M)
    s = sub1(r'^ num_nonlin2_comp = 0,\n', ' num_nonlin2_comp = %d,\n nonlin2_comp = %s\n' % (len(comps), lst), s,
             flags=re.M)
    out = {}
    for tag, flag in (('T', '.TRUE.'), ('F', '.FALSE.')):
        t = sub1(r'^( nband_sum  = \d+\n)', r'\g<1> do_antiresonant = %s,\n' % flag, s, flags=re.M)
        nl = (' num_nonlin_comp = %d,\n nonlin_comp = %s\n' % (len(comps), lst)) if tag == 'T' else \
            ' num_nonlin_comp = 0,\n'
        out[tag] = sub1(r'^ num_nonlin_comp = \d+,\n nonlin_comp = [0-9,]+\n', nl, t, flags=re.M)
    return out


def md5(s):
    return hashlib.md5(s.encode()).hexdigest()


rd = lambda f: open(P(f)).read()
# self-check of step B on KDP_c (its EVK input -> its nb160 inputs)
kc = ar_inputs(rd(KC + 'optic_hse_evk_KDP_c.in'), ['123', '312'], 160)
for tag in 'TF':
    if kc[tag] != rd(KC + f'optic_hse_nb160_{tag}.in'):
        die(f'step B does not reproduce {KC}optic_hse_nb160_{tag}.in')
# step A
prod = rd(PROD)
evk = to_evk(prod)
if evk != rd(EVK):
    die(f'step A does not reproduce {EVK}')
# SHG components from the production analysis
r = json.load(open(P(AJ)))['results'][0]
sy = r['chi2']['at']['1064']['symmetry']
allowed = [c for c in sy['computed'] if c not in sy['forbidden']]
if r['symmetry']['pointgroup'] != 'mm2' or len(allowed) != sy['n_allowed'] or sy['missing']:
    die(f'unexpected symmetry record: {r["symmetry"]}, {allowed}')
prodlist = re.search(r'^ nonlin_comp = ([0-9,]+)\n', prod, re.M).group(1).strip(',').split(',')
comps = [''.join(IDX[a] for a in c) for c in allowed]
if any(c not in prodlist for c in comps):
    die(f'{comps} not all in the production nonlin_comp list')
ka = ar_inputs(evk, comps, NB)
os.makedirs(P(OUT), exist_ok=True)
names = {tag: f'optic_kdpa_hse_nb{NB}_{tag}.in' for tag in 'TF'}
for tag in 'TF':
    open(P(OUT + names[tag]), 'w').write(ka[tag])
with open(P(OUT + 'MD5SUMS.txt'), 'w') as f:          # every optic_kdpa_hse_nb*_{T,F}.in present, then the sources
    allin = sorted((n for n in os.listdir(P(OUT)) if re.fullmatch(r'optic_kdpa_hse_nb\d+_[TF]\.in', n)),
                   key=lambda n: (int(re.search(r'nb(\d+)', n).group(1)), n[-4]))
    for n in allin:
        f.write(f'{md5(open(P(OUT + n)).read())}  {n}\n')
    f.write(f'{md5(prod)}  ../../../../{PROD}\n{md5(evk)}  ../../../../{EVK}\n')
with open(P(OUT + ('diff_vs_production.txt' if NB == 160 else f'diff_vs_production_nb{NB}.txt')), 'w') as f:
    f.write(f'# made by make_kdpa_inputs.py {NB}; SHG components {",".join(comps)} = {", ".join(allowed)} '
            f'(calculation frame; Voigt d15 d24 d31 d32 d33)\n# checks passed: step A = {EVK}; step B on KDP_c '
            f'reproduces {KC}optic_hse_nb160_T.in and _F.in\n')
    for tag in 'TF':
        f.writelines(difflib.unified_diff(prod.splitlines(True), ka[tag].splitlines(True), PROD, OUT + names[tag]))
    for tag in 'TF':
        f.writelines(difflib.unified_diff(rd(KC + 'optic_hse_evk_KDP_c.in').splitlines(True), kc[tag].splitlines(True),
                                          KC + 'optic_hse_evk_KDP_c.in', KC + f'optic_hse_nb160_{tag}.in'))
print('components', comps, allowed)
for tag in 'TF':
    print(md5(ka[tag]), OUT + names[tag])
