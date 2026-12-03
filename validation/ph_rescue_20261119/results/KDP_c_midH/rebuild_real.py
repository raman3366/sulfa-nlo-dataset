import sys, re, numpy as np, importlib.util
spec = importlib.util.spec_from_file_location('vc', '/data/runs/ph_rescue_20261119/tools/verify_collect.py')
vc = importlib.util.module_from_spec(spec); spec.loader.exec_module(vc)
D = sys.argv[1]; ph = D + '/tmp/_ph0/KDP_c_midH_ph.phsave'
dy = vc.read_dyng(D + '/KDP_c_midH_ph.dynG'); n3 = 48
nirr, npert, u = vc.read_patterns(ph + '/patterns.1.xml')
Dp = sum(vc.read_partial(ph + f'/dynmat.1.{k}.xml', n3) for k in range(0, nirr + 1))
phi = u @ Dp @ u.conj().T
h = 0.5 * (phi + phi.conj().T)
print('dynG max |imag| %.2e' % np.abs(dy['phi'].imag).max())
print('max |Im(hermitian rebuild)| %.3e' % np.abs(h.imag).max())
print('Re(hermitian rebuild) vs dynG: max_abs %.3e  rel %.3e' % (np.abs(h.real - dy['phi'].real).max(), np.abs(h.real - dy['phi'].real).max() / np.abs(dy['phi']).max()))
