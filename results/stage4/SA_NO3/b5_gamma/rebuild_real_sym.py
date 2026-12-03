#!/usr/bin/env python3
"""Real part of the symmetrised raw rebuild vs the dynG (numpy; Pi, light: one 3nat x 3nat rebuild).

  rebuild_real_sym.py COLLECT_DIR PREFIX [--json F]

Item 3 of the B5 acceptance ("the symmetrised rebuild = the dynG") as verify_collect.py check (9f0b757a) computes it,
plus the comparison of record for a real dynG: the KDP_a precedent of 20 Nov 2026
(validation/ph_rescue_20261119/results/KDP_a_Fdd2/rebuild_real.py e515a009, RESULT.md "Rebuild vs dynG: all of it is the
imaginary part, which the time-reversal symmetrisation drops (the dynG is real). Re(rebuild) vs dynG: 5.0e-9").
At q = Gamma ph.x symmetrises with the small group of q AND the time-reversal operation q -> -q+G (ph.x prints
"N Sym.Ops. (with q -> -q+G)"), which for real patterns keeps the real part only. verify_collect.py applies the
Hermitian average and the spatial operations but not the time reversal, so any imaginary part that the spatial
operations do not remove (imaginary parts in symmetry-allowed pattern blocks) shows up in its rebuild_sym_vs_dynG.
This script uses verify_collect.py's own readers, find_symops and symmetrize (md5 checked at start) and reports:
  * rebuild_sym_vs_dynG exactly as verify_collect.py (complex);
  * Re(symmetrised rebuild) vs dynG (the time-reversal-symmetrised rebuild), and max |Im| of the symmetrised rebuild;
  * dynG max |Im|.
Units: Ry/bohr^2.
"""
import argparse
import hashlib
import importlib.util
import json
import os
import re

import numpy as np

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..', '..'))
VC = os.path.join(REPO, 'validation', 'ph_rescue_20261119', 'verify_collect.py')
VC_MD5 = '9f0b757a5c01e0bd8783f46f667ba613'


def md5(fn):
    return hashlib.md5(open(fn, 'rb').read()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('dir')
    ap.add_argument('prefix')
    ap.add_argument('--json')
    a = ap.parse_args()
    assert md5(VC) == VC_MD5, 'verify_collect.py md5 changed'
    spec = importlib.util.spec_from_file_location('vc', VC)
    vc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(vc)
    D = os.path.abspath(a.dir)
    ph = os.path.join(D, 'tmp', '_ph0', a.prefix + '.phsave')
    dyfn = os.path.join(D, a.prefix + '.dynG')
    dy = vc.read_dyng(dyfn)
    nat = dy['nat']
    n3 = 3 * nat
    nirr, npert, u = vc.read_patterns(os.path.join(ph, 'patterns.1.xml'))
    T = sum(vc.read_partial(os.path.join(ph, 'dynmat.1.%d.xml' % k), n3) for k in range(0, nirr + 1))
    phi = u @ T @ u.conj().T
    ph_h = 0.5 * (phi + phi.conj().T)
    nsym = None
    pc = os.path.join(D, 'ph_collect.out')
    if os.path.isfile(pc):
        m = re.search(r'(\d+) Sym\.Ops\.', open(pc).read())
        nsym = int(m.group(1)) if m else None
    ops = vc.find_symops(dy['at'], dy['tau'], dy['ityp']) if (nsym or 0) > 2 and dy['at'] is not None else []
    ph_s = vc.symmetrize(ph_h, ops, nat) if ops else ph_h
    ref = dy['phi']
    out = dict(dir=D, prefix=a.prefix, nat=nat, nirr=nirr, phx_sym_ops=nsym, n_symops_used=len(ops),
               files={'patterns.1.xml': md5(os.path.join(ph, 'patterns.1.xml')), 'dynG': md5(dyfn),
                      'verify_collect.py': VC_MD5, 'rebuild_real_sym.py': md5(os.path.abspath(__file__))},
               dynG_max_abs_imag=float(np.abs(ref.imag).max()),
               rebuild_sym_vs_dynG_as_verify_collect=vc.stats(ph_s, ref),
               rebuild_sym_max_abs_imag=float(np.abs(ph_s.imag).max()),
               Re_rebuild_sym_vs_dynG=vc.stats(ph_s.real, ref.real),
               Re_rebuild_unsym_vs_dynG=vc.stats(ph_h.real, ref.real))
    s = json.dumps(out, indent=1)
    print(s)
    if a.json:
        open(a.json, 'w').write(s + '\n')


if __name__ == '__main__':
    main()
