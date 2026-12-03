#!/usr/bin/env python3
"""Independent verifier check (27 Nov 2026) of the d3hess.x D3 Hessian Gamma sum against the irrep-0 partial.

  d3hess_check.py HESS_FILE COLLECT_DIR PREFIX [--json F]

Streams the formatted QE 7.5 d3hess.x file (blocks after 'Replica cell'/'Unit cell' lines, (3 nat)^2 numbers each),
sums the blocks as stored, and reports: asymmetry max |S - S^T| and location, row and column sums (per atom and
direction), the row sums of the Hermitian average (S + S^T)/2 (the ASR violation ph.x's average carries into the
dynG), and the asymmetry of Re(U D_0 U^H) - S (as stored and transposed), D_0 = dynmat.1.0.xml of the collected phsave.
Units: Ry/bohr^2 (as read by ph.x).
"""
import argparse, hashlib, json, os, xml.etree.ElementTree as ET
import numpy as np

ap = argparse.ArgumentParser(); ap.add_argument('hess'); ap.add_argument('dir'); ap.add_argument('prefix'); ap.add_argument('--json')
a = ap.parse_args()
ph = os.path.join(os.path.abspath(a.dir), 'tmp', '_ph0', a.prefix + '.phsave')
info = ET.parse(os.path.join(ph, 'patterns.1.xml')).getroot().find('IRREPS_INFO')
U = []
for k in range(1, int(info.find('NUMBER_IRR_REP').text) + 1):
    rep = info.find('REPRESENTION.%d' % k)
    for p in range(1, int(rep.find('NUMBER_OF_PERTURBATIONS').text) + 1):
        v = np.array(rep.find('PERTURBATION.%d' % p).find('DISPLACEMENT_PATTERN').text.split(), float); U.append(v[0::2] + 1j * v[1::2])
U = np.array(U).T; n = U.shape[0]; nat = n // 3
S = np.zeros((n, n)); cur = []; nblk = 0; h = hashlib.md5()
def flush():
    global cur, nblk
    if cur:
        B = np.array(' '.join(cur).split(), float); assert B.size == n * n, B.size
        S[:] += B.reshape(n, n); nblk += 1; cur = []
with open(a.hess, 'rb') as f:
    for raw in f:
        h.update(raw)
        if raw.startswith(b'Replica cell') or raw.startswith(b'Unit cell'):
            flush(); continue
        if raw.startswith(b'Hessian') or raw.startswith(b'System'):
            continue
        cur.append(raw.decode())
flush()
Asym = np.abs(S - S.T); i, j = np.unravel_index(Asym.argmax(), Asym.shape)
v = np.array(ET.parse(os.path.join(ph, 'dynmat.1.0.xml')).getroot().find('PARTIAL_MATRIX').find('PARTIAL_DYN').text.split(), float)
idx = np.arange(n * n); D0 = np.zeros((n, n), complex); D0[idx % n, idx // n] = v[0::2] + 1j * v[1::2]
D0c = (U @ D0 @ U.conj().T).real
S4 = S.reshape(nat, 3, nat, 3); Sh = 0.5 * (S + S.T)
out = dict(hess=os.path.abspath(a.hess), md5=h.hexdigest(), n_blocks=nblk, max_abs=float(np.abs(S).max()),
           asym_max=float(Asym.max()), asym_at=dict(i='%d%s' % (i // 3 + 1, 'xyz'[i % 3]), j='%d%s' % (j // 3 + 1, 'xyz'[j % 3]),
           S_ij=float(S[i, j]), S_ji=float(S[j, i])),
           row_sums_max=float(np.abs(S4.sum(axis=2)).max()), col_sums_max=float(np.abs(S4.sum(axis=0)).max()),
           hermitian_average_row_sums_max=float(np.abs(Sh.reshape(nat, 3, nat, 3).sum(axis=2)).max()),
           D0_cart_asym=float(np.abs(D0c - D0c.T).max()),
           D0_minus_S_asym_as_stored=float(np.abs((D0c - S) - (D0c - S).T).max()),
           D0_minus_S_asym_transposed=float(np.abs((D0c - S.T) - (D0c - S.T).T).max()),
           script_md5=hashlib.md5(open(os.path.abspath(__file__), 'rb').read()).hexdigest())
s = json.dumps(out, indent=1); print(s)
if a.json: open(a.json, 'w').write(s + '\n')
