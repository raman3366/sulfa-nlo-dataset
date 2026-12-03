#!/usr/bin/env python3
"""Own Gamma sum of a d3hess.x formatted Hessian; compare the antisymmetric part with irrep 0 of the collect.
d3sum.py HESS NAT COLLECT PREFIX"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from indep_b5 import parse_partial, parse_patterns  # noqa: E402

hess, nat, col, prefix = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
n = 3 * nat
S = np.zeros((n, n))
buf = []
nb = 0


def flush():
    global S, buf, nb
    if buf:
        M = np.array(' '.join(buf).split(), float).reshape(n, n)
        S += M
        nb += 1
    buf = []


with open(hess) as fh:
    started = False
    for line in fh:
        if line.startswith('Replica cell') or line.startswith('Unit cell'):
            flush()
            started = True
            continue
        if started:
            buf.append(line)
flush()
ph = os.path.join(col, 'tmp', '_ph0', prefix + '.phsave')
nirr, U, owner = parse_patterns(os.path.join(ph, 'patterns.1.xml'))
D0 = parse_partial(os.path.join(ph, 'dynmat.1.0.xml'), n)
p0 = (U @ D0 @ U.conj().T).real
aS = S - S.T
a0 = p0 - p0.T
print('blocks', nb, 'max|H|', np.abs(S).max(), 'asym(H)', np.abs(aS).max(), 'asym(Re D0)', np.abs(a0).max(),
      'asym(Re D0 - H)', np.abs(a0 - aS).max(), 'asym(Re D0 - H^T)', np.abs(a0 + aS).max(),
      'rowsum(H) max', np.abs(S.reshape(n, nat, 3).sum(axis=1)).max())
