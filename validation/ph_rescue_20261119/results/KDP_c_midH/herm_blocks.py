import sys, re, numpy as np
ph = sys.argv[1]; n3 = 48
def xb(t, tag):
    m = re.search(r'<%s[^>]*>(.*?)</%s>' % (tag, tag), t, re.S); return m.group(1)
def part(k):
    v = np.array(xb(open(f'{ph}/dynmat.1.{k}.xml').read(), 'PARTIAL_DYN').split(), float)
    return (v[0::2] + 1j*v[1::2]).reshape((n3, n3), order='F')
t = open(f'{ph}/patterns.1.xml').read()
cols = []
for irr in range(1, 49):
    rep = xb(t, 'REPRESENTION.%d' % irr)
    v = np.array(xb(xb(rep, 'PERTURBATION.1'), 'DISPLACEMENT_PATTERN').split(), float)
    cols.append(v[0::2] + 1j*v[1::2])
u = np.array(cols).T
print('patterns are unit Cartesian:', np.allclose(np.abs(u), np.eye(n3)) , 'max offdiag', np.abs(u - np.diag(np.diag(u))).max())
Dp = sum(part(k) for k in range(0, 49))
D0 = part(0)
phi = u @ Dp @ u.conj().T
H = np.abs(phi - phi.conj().T)
a = slice(0, 36); b = slice(36, 48)
print('herm seg1-seg1 (rows/cols 1-36): %.3e' % H[a, a].max())
print('herm rescue-rescue (37-48):      %.3e' % H[b, b].max())
print('herm cross seg1 x rescue:        %.3e' % H[a, b].max())
i, j = np.unravel_index(H.argmax(), H.shape); print('global max at', i+1, j+1, '%.3e' % H.max(), 'entry', phi[i, j], phi[j, i])
# relative to entry size
print('max |phi| %.4f' % np.abs(phi).max(), ' median |phi_ij-phi_ji| seg1/cross/rescue: %.2e %.2e %.2e' % (np.median(H[a,a]), np.median(H[a,b]), np.median(H[b,b])))
