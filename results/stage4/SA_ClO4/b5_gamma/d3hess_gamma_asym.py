#!/usr/bin/env python3
"""Gamma sum of a QE d3hess.x Hessian file and its asymmetry (numpy; streaming, ~1 matrix in memory).

  d3hess_gamma_asym.py HESS_FILE NAT [--d0 COLLECT_DIR PREFIX] [--json F]

The file (QE 7.5 d3hess.x, formatted) holds, per replica cell R, one (3 nat) x (3 nat) block after a
'Replica cell: irep= jrep= krep=' line (the R = 0 block is headed 'Unit cell: ...'). At q = Gamma ph.x (d2ionq_dispd3) uses the sum over R of these blocks. This
script sums the blocks as they are stored and reports max |H - H^T| of the sum, its location, max |H|, and the number of
blocks. The asymmetry measure does not depend on whether the blocks are stored row- or column-major.
Units: those of the file (as read by ph.x).
With --d0, the irrep-0 partial dynmat.1.0.xml of the collected phsave (Ewald, US/PAW, NLCC and D3 terms of dynmat0) is
rebuilt in Cartesian axes with the readers of verify_collect.py (9f0b757a) and the D3 Gamma sum is subtracted, as stored
and transposed: the asymmetry of the remainder shows whether the D0 asymmetry is the D3 Hessian's.
"""
import argparse
import hashlib
import json
import os

import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('hess')
    ap.add_argument('nat', type=int)
    ap.add_argument('--d0', nargs=2, metavar=('COLLECT_DIR', 'PREFIX'))
    ap.add_argument('--json')
    a = ap.parse_args()
    n3 = 3 * a.nat
    S = np.zeros((n3, n3))
    blk = None
    nblk, row, header = 0, 0, []
    h = hashlib.md5()
    with open(a.hess, 'rb') as fh:
        for raw in fh:
            h.update(raw)
            line = raw.decode()
            if line.startswith('Replica cell') or line.startswith('Unit cell'):
                if blk is not None:
                    assert row == n3, (nblk, row)
                    S += blk
                blk = np.zeros((n3, n3))
                nblk += 1
                row = 0
                continue
            if blk is None:
                header.append(line.strip())
                continue
            v = np.array(line.split(), float)
            assert v.size == n3, (nblk, row, v.size)
            blk[row] = v
            row += 1
    assert row == n3
    S += blk
    A = np.abs(S - S.T)
    i, j = np.unravel_index(A.argmax(), A.shape)
    out = dict(file=os.path.abspath(a.hess), md5=h.hexdigest(), size_bytes=os.path.getsize(a.hess), header=header,
               n_blocks=nblk, nat=a.nat, gamma_sum_max_abs=float(np.abs(S).max()),
               gamma_sum_asym_maxabs=float(A.max()),
               gamma_sum_asym_at=dict(i=int(i), j=int(j), atom_i_if_atom_major=int(i // 3 + 1), dir_i='xyz'[i % 3],
                                      atom_j_if_atom_major=int(j // 3 + 1), dir_j='xyz'[j % 3],
                                      H_ij=float(S[i, j]), H_ji=float(S[j, i])),
               gamma_sum_asym_median=float(np.median(A)),
               gamma_sum_rowsum_max=float(np.abs(S.reshape(a.nat, 3, a.nat, 3).sum(axis=2)).max()))
    if a.d0:
        import importlib.util
        vcp = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..', 'validation',
                           'ph_rescue_20261119', 'verify_collect.py')
        assert hashlib.md5(open(vcp, 'rb').read()).hexdigest() == '9f0b757a5c01e0bd8783f46f667ba613'
        spec = importlib.util.spec_from_file_location('vc', vcp)
        vc = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(vc)
        ph = os.path.join(os.path.abspath(a.d0[0]), 'tmp', '_ph0', a.d0[1] + '.phsave')
        nirr, npert, u = vc.read_patterns(os.path.join(ph, 'patterns.1.xml'))
        D0 = u @ vc.read_partial(os.path.join(ph, 'dynmat.1.0.xml'), n3) @ u.conj().T
        out['d0'] = dict(phsave=ph, D0_asym_real_maxabs=float(np.abs(D0.real - D0.real.T).max()),
                         D0_max_abs_imag=float(np.abs(D0.imag).max()))
        for name, M in (('as_stored', S), ('transposed', S.T)):
            R = D0.real - M
            out['d0']['remainder_' + name + '_asym_maxabs'] = float(np.abs(R - R.T).max())
    s = json.dumps(out, indent=1)
    print(s)
    if a.json:
        open(a.json, 'w').write(s + '\n')


if __name__ == '__main__':
    main()
