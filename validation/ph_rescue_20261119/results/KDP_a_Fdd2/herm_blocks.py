"""KDP_a_Fdd2 block checks of the collected phsave (derived from results/KDP_c_midH/herm_blocks.py).

  herm_blocks.py PHSAVE [FORENSIC_PER_IRREP_CSV]

Hermiticity |D - D^H| of the raw rebuild u (sum_k D_k) u^H by block: original fresh seg1 irreps 1-30, rescue chunk a1
(31-39), rescue chunk a2 (40-48); the per-row acoustic-sum residual (verify_collect.py definition) by block; with the
19 Nov forensic per-irrep CSV, the seg1 rows are compared with the forensic rowasr_tot values (same md5-checked
partials, so they must agree to rounding).
"""
import csv
import re
import sys

import numpy as np

ph = sys.argv[1]
n3 = 48


def xb(t, tag):
    m = re.search(r'<%s[^>]*>(.*?)</%s>' % (tag, tag), t, re.S)
    return m.group(1)


def part(k):
    v = np.array(xb(open(f'{ph}/dynmat.1.{k}.xml').read(), 'PARTIAL_DYN').split(), float)
    return (v[0::2] + 1j * v[1::2]).reshape((n3, n3), order='F')


t = open(f'{ph}/patterns.1.xml').read()
cols = []
for irr in range(1, 49):
    rep = xb(t, 'REPRESENTION.%d' % irr)
    v = np.array(xb(xb(rep, 'PERTURBATION.1'), 'DISPLACEMENT_PATTERN').split(), float)
    cols.append(v[0::2] + 1j * v[1::2])
u = np.array(cols).T
print('patterns are unit Cartesian:', np.allclose(np.abs(u), np.eye(n3)), 'max offdiag',
      np.abs(u - np.diag(np.diag(u))).max())
Dp = sum(part(k) for k in range(0, 49))
phi = u @ Dp @ u.conj().T
H = np.abs(phi - phi.conj().T)
s1, a1, a2, rs = slice(0, 30), slice(30, 39), slice(39, 48), slice(30, 48)
print('herm seg1-seg1 (rows/cols 1-30):  %.3e' % H[s1, s1].max())
print('herm a1-a1 (31-39):               %.3e' % H[a1, a1].max())
print('herm a2-a2 (40-48):               %.3e' % H[a2, a2].max())
print('herm rescue-rescue (31-48):       %.3e' % H[rs, rs].max())
print('herm a1 x a2:                     %.3e' % H[a1, a2].max())
print('herm cross seg1 x rescue:         %.3e' % H[s1, rs].max())
i, j = np.unravel_index(H.argmax(), H.shape)
print('global max at', i + 1, j + 1, '%.3e' % H.max(), 'entry', phi[i, j], phi[j, i])
print('max |phi| %.4f' % np.abs(phi).max(), ' median |phi_ij-phi_ji| seg1/cross/rescue: %.2e %.2e %.2e' % (
    np.median(H[s1, s1]), np.median(H[s1, rs]), np.median(H[rs, rs])))
# row acoustic-sum residual, verify_collect.py definition (pattern basis, rigid translations / sqrt(nat))
nat = n3 // 3
tr = np.zeros((n3, 3))
for at in range(nat):
    for al in range(3):
        tr[3 * at + al, al] = 1.0 / np.sqrt(nat)
row = np.abs(Dp @ (u.conj().T @ tr)).max(axis=1)
for name, sl in (('seg1 1-30', s1), ('a1 31-39', a1), ('a2 40-48', a2), ('rescue 31-48', rs)):
    r = row[sl]
    k = int(np.argmax(r)) + sl.start + 1
    print('rowASR %-13s max %.3e (irrep %d)  median %.3e' % (name, r.max(), k, np.median(r)))
if len(sys.argv) > 2:
    ref = {}
    with open(sys.argv[2]) as fh:
        for rw in csv.DictReader(fh):
            ref[int(rw['irr'])] = (int(rw['seg']), float(rw['rowasr_tot']))
    d = [abs(row[k - 1] - ref[k][1]) for k in range(1, 31) if ref[k][0] == 1]
    print('seg1 rows vs forensic rowasr_tot (19 Nov, %d rows): max |diff| %.2e' % (len(d), max(d)))
    rec = [ref[k][1] for k in range(31, 49)]
    print('forensic recovered rows 31-48 (bad, for scale): max %.3e median %.3e' % (max(rec), float(np.median(rec))))
