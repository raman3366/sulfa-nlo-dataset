#!/usr/bin/env python3
"""Independent process checks of a B5 collection. proc_b5.py B5DIR_FOR_CHUNKS(comma list of chunk dirs) COLLECT PREFIX EPSREF_OUT"""
import glob
import hashlib
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from indep_b5 import parse_partial, parse_patterns, parse_printed, md5  # own readers  # noqa: E402

chunks = sys.argv[1].split(',')
col, prefix, epsref = sys.argv[2], sys.argv[3], sys.argv[4]
ph = lambda d: os.path.join(d, 'tmp', '_ph0', prefix + '.phsave')
nirr, U, owner = parse_patterns(os.path.join(ph(col), 'patterns.1.xml'))
n = U.shape[0]
nat = n // 3
pat_md5 = md5(os.path.join(ph(col), 'patterns.1.xml'))
print('collect patterns', pat_md5[:8], 'nirr', nirr)
irr_of_chunk = {}
seen = {}
for c in chunks:
    name = os.path.basename(c.rstrip('/'))
    lst = {}
    for l in open(os.path.join(c, 'PARTIALS.md5')):
        h, f = l.split()
        lst[os.path.basename(f)] = h
    pm = md5(os.path.join(ph(c), 'patterns.1.xml'))
    sc = open(os.path.join(c, 'save_copy.md5')).read()
    st = open(os.path.join(c, 'STAGE_OK')).read()
    m = re.search(r'save_md5_list_md5=(\w+)', st)
    ks = sorted(int(re.match(r'dynmat\.1\.(\d+)\.xml', f).group(1)) for f in lst)
    ok = all(md5(os.path.join(ph(col), f)) == h for f, h in lst.items())
    own = all(md5(os.path.join(ph(c), f)) == h for f, h in lst.items() if os.path.exists(os.path.join(ph(c), f)))
    for k in ks:
        seen.setdefault(k, []).append(name)
    irr_of_chunk[name] = [k for k in ks if k >= 1]
    print(name, 'irreps %d-%d (%d files)' % (ks[0], ks[-1], len(ks)), 'collect==list', ok, 'own==list', own,
          'patterns', pm[:8], 'save_copy.md5 md5', hashlib.md5(sc.encode()).hexdigest()[:8], 'STAGE_OK save list', m.group(1)[:8] if m else None)
print('irreps covered', sorted(seen) == list(range(nirr + 1)), 'dups', [k for k, v in seen.items() if len(v) > 1])
# collect save list md5
st = open(os.path.join(col, 'STAGE_OK')).read()
print('collect STAGE_OK', re.search(r'save_md5_list_md5=(\w+)', st).group(1)[:8], 'save_copy.md5 md5', md5(os.path.join(col, 'save_copy.md5'))[:8])
# within/cross chunk imaginary non-Hermiticity in the pattern basis
T = sum(parse_partial(os.path.join(ph(col), 'dynmat.1.%d.xml' % k), n) for k in range(nirr + 1))
chunk_of_irr = {k: name for name, ks in irr_of_chunk.items() for k in ks}
cid = np.array([chunk_of_irr[o] for o in owner])
H = np.abs((T - T.conj().T).imag)
same = np.equal.outer(cid, cid)
for name in irr_of_chunk:
    msk = np.outer(cid == name, cid == name)
    print('within', name, '%.3e' % H[msk].max())
print('cross-chunk max %.3e' % H[~same].max(), 'within max %.3e' % H[same].max())
i, j = np.unravel_index(np.argmax(np.abs(T.imag)), T.shape)
print('max |Im T| at patterns (1-based) %d,%d: T_ij = %s, T_ji = %s, |T|max %.4f' % (i + 1, j + 1, np.round(T[i, j], 5), np.round(T[j, i], 5), np.abs(T).max()))
# eps / Z* parity c01 printed vs reference printed
c01 = [c for c in chunks if c.rstrip('/').endswith('c01')][0]
e1, z1 = parse_printed(os.path.join(c01, 'ph_rescue_c01.out'), nat)
e2, z2 = parse_printed(epsref, nat)
print('eps c01 vs ref max abs %.3e ; Z* max abs %.3e' % (np.abs(e1 - e2).max(), np.abs(z1 - z2).max()))
