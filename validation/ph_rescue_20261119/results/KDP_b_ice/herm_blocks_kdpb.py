"""Extra integrity checks of the KDP_b_ice collected phsave (msi py env, -I):
  herm_blocks_kdpb.py COLLECT_DIR
Pattern basis (as the 19 Nov forensics, phdiag_20261119/source/blocks.py): T = sum_k D_k (k = 0..96); blocks
seg0 = irreps 1-52 (original fresh segment), b1 = 53-74, b2 = 75-96 (rescue chunks).
Reports block Hermiticity max |T - T^H|, per-block row acoustic-sum residuals (verify_collect definition), the
Cartesian rebuild phi = u T u^H, and the symmetrised rebuild (4 D2 operations, as verify_collect) against the dynG,
real part separately (ph.x also applies time reversal at Gamma, so its dynG is real)."""
import importlib.util
import os
import sys

import numpy as np

spec = importlib.util.spec_from_file_location('vc', '/data/runs/ph_rescue_20261119/tools/verify_collect.py')
vc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(vc)
D = os.path.abspath(sys.argv[1])
pre = 'KDP_b_ice_ph'
ph = os.path.join(D, 'tmp', '_ph0', pre + '.phsave')
dy = vc.read_dyng(os.path.join(D, pre + '.dynG'))
nat = dy['nat']
n3 = 3 * nat
nirr, npert, u = vc.read_patterns(os.path.join(ph, 'patterns.1.xml'))
assert nirr == 96 and max(npert) == 1
print('patterns unitary: max |u^H u - 1| = %.2e' % np.abs(u.conj().T @ u - np.eye(n3)).max())
T = sum(vc.read_partial(os.path.join(ph, f'dynmat.1.{k}.xml'), n3) for k in range(0, nirr + 1))
H = np.abs(T - T.conj().T)
blk = dict(seg0=np.arange(0, 52), b1=np.arange(52, 74), b2=np.arange(74, 96), rescue=np.arange(52, 96))
print('pattern basis, max |T - T^H| by block (Ry/bohr^2):')
for a, b in (('seg0', 'seg0'), ('b1', 'b1'), ('b2', 'b2'), ('rescue', 'rescue'), ('seg0', 'b1'), ('seg0', 'b2'),
             ('b1', 'b2'), ('seg0', 'rescue')):
    sub = H[np.ix_(blk[a], blk[b])]
    print('  %-6s x %-6s max %.3e  median %.2e' % (a, b, sub.max(), np.median(sub)))
i, j = np.unravel_index(H.argmax(), H.shape)
print('  global max at irreps (%d, %d): %.3e; T_ij %s, T_ji %s; max |T| %.4f' % (
    i + 1, j + 1, H.max(), np.round(T[i, j], 6), np.round(T[j, i], 6), np.abs(T).max()))
# split into the real-symmetric part (kept by ph.x: time reversal at Gamma makes the dynG real) and the imaginary part
print('patterns real: max |Im u| = %.2e' % np.abs(u.imag).max())
Hr = np.abs(T.real - T.real.T)
Hi = np.abs(T.imag + T.imag.T)
print('pattern basis, real part max |Re T - Re T^T| / imaginary part max |Im T + Im T^T| / max |Im T| by block:')
for a, b in (('seg0', 'seg0'), ('rescue', 'rescue'), ('b1', 'b1'), ('b2', 'b2'), ('seg0', 'rescue'), ('b1', 'b2')):
    ix = np.ix_(blk[a], blk[b])
    print('  %-6s x %-6s Re %.3e  Im %.3e  max|Im T| rows %s %.3e' % (
        a, b, Hr[ix].max(), Hi[ix].max(), a, np.abs(T.imag[ix]).max()))
# row acoustic-sum residual (verify_collect.cmd_check definition)
t = np.zeros((n3, 3))
for at in range(nat):
    for al in range(3):
        t[3 * at + al, al] = 1.0 / np.sqrt(nat)
rowasr = np.abs(T @ (u.conj().T @ t)).max(axis=1)
print('row ASR residual by block (Ry/bohr^2): ' + '; '.join(
    '%s max %.2e (irrep %d) median %.2e' % (k, rowasr[v].max(), v[np.argmax(rowasr[v])] + 1, np.median(rowasr[v]))
    for k, v in blk.items()))
phi = u @ T @ u.conj().T
Hc = np.abs(phi - phi.conj().T)
i, j = np.unravel_index(Hc.argmax(), Hc.shape)
print('Cartesian rebuild max |phi - phi^H| %.3e at (atom %d dir %d, atom %d dir %d)' % (
    Hc.max(), i // 3 + 1, i % 3 + 1, j // 3 + 1, j % 3 + 1))
h = 0.5 * (phi + phi.conj().T)
ops = vc.find_symops(dy['at'], dy['tau'], dy['ityp'])
print('structure operations found: %d; rotations (diagonals): %s' % (len(ops), [np.diag(R).astype(int).tolist() for R, _ in ops]))
hs = vc.symmetrize(h, ops, nat)
print('dynG max |imag| %.2e' % np.abs(dy['phi'].imag).max())
print('symmetrised rebuild max |imag| %.3e' % np.abs(hs.imag).max())
d = np.abs(hs.real - dy['phi'].real)
print('Re(symmetrised rebuild) vs dynG: max_abs %.3e rel %.3e (max |dynG| %.4f)' % (
    d.max(), d.max() / np.abs(dy['phi']).max(), np.abs(dy['phi']).max()))
d0 = np.abs(h.real - dy['phi'].real)
print('Re(unsymmetrised Hermitian rebuild) vs dynG: max_abs %.3e rel %.3e' % (d0.max(), d0.max() / np.abs(dy['phi']).max()))
