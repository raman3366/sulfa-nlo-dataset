"""KDP_a_Fdd2: Hermitian part of the raw rebuild vs the dynG (derived from results/KDP_c_midH/rebuild_real.py).

  rebuild_real.py COLLECT_DIR [PREFIX]
"""
import importlib.util
import sys

import numpy as np

spec = importlib.util.spec_from_file_location('vc', '/data/runs/ph_rescue_20261119/tools/verify_collect.py')
vc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(vc)
D = sys.argv[1]
pre = sys.argv[2] if len(sys.argv) > 2 else 'KDP_a_Fdd2_ph'
ph = D + '/tmp/_ph0/' + pre + '.phsave'
dy = vc.read_dyng(D + '/' + pre + '.dynG')
n3 = 3 * dy['nat']
nirr, npert, u = vc.read_patterns(ph + '/patterns.1.xml')
Dp = sum(vc.read_partial(ph + f'/dynmat.1.{k}.xml', n3) for k in range(0, nirr + 1))
phi = u @ Dp @ u.conj().T
h = 0.5 * (phi + phi.conj().T)
print('dynG max |imag| %.2e' % np.abs(dy['phi'].imag).max())
print('max |Im(hermitian rebuild)| %.3e' % np.abs(h.imag).max())
print('Re(hermitian rebuild) vs dynG: max_abs %.3e  rel %.3e' % (
    np.abs(h.real - dy['phi'].real).max(), np.abs(h.real - dy['phi'].real).max() / np.abs(dy['phi']).max()))
