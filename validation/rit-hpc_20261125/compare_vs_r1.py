#!/usr/bin/env python3
"""Leaf-by-leaf comparison of the rit-hpc vm/validate JSON with the reference records (r1 = vm_snlo-r1_20261028, n2 =
n2_20261116), as done inline for s3/s7. Numeric leaves only (strings: paths, times, hosts are skipped).
usage: python3 -I compare_vs_r1.py REF_DIR [--json OUT]"""
import json, os, sys
ref = sys.argv[1]; here = os.path.dirname(os.path.abspath(__file__))
SKIP = ('time', 'wall', 'seconds', 'elapsed', '_s', 'date', 'utc')
def leaves(o, p=''):
    if isinstance(o, dict):
        for k, v in o.items(): yield from leaves(v, f'{p}/{k}')
    elif isinstance(o, list):
        for i, v in enumerate(o): yield from leaves(v, f'{p}[{i}]')
    elif isinstance(o, (int, float)) and not isinstance(o, bool):
        yield p, float(o)
out, tot_n, tot_max = {}, 0, 0.0
for sub in ('qe_testsuite', 'qe_ph_d3hess', 'abinit_toptic'):
    for fn in sorted(os.listdir(os.path.join(here, sub))):
        a, b = os.path.join(here, sub, fn), os.path.join(ref, sub, fn)
        if not fn.endswith('.json') or not os.path.isfile(b):
            continue
        A = dict(leaves(json.load(open(a)))); B = dict(leaves(json.load(open(b))))
        keys = [k for k in A if k in B and not any(s in k.lower() for s in SKIP)]
        d = {k: abs(A[k] - B[k]) for k in keys}
        nz = {k: v for k, v in d.items() if v != 0}
        mx = max(d.values(), default=0.0)
        out[f'{sub}/{fn}'] = dict(n=len(keys), max_abs_diff=mx, nonzero=dict(sorted(nz.items(), key=lambda x: -x[1])[:5]))
        tot_n += len(keys); tot_max = max(tot_max, mx)
        print(f'{sub}/{fn}: {len(keys)} numeric leaves, max |diff| {mx:.3g}, nonzero {len(nz)}' +
              ('' if not nz else ' e.g. ' + ', '.join(f'{k}={v:.3g}' for k, v in list(nz.items())[:3])))
print(f'TOTAL {tot_n} numeric leaves vs {os.path.basename(os.path.normpath(ref))}: max |diff| {tot_max:.3g}')
if '--json' in sys.argv:
    json.dump(dict(ref=ref, total_leaves=tot_n, max_abs_diff=tot_max, files=out), open(sys.argv[sys.argv.index('--json') + 1], 'w'), indent=1)
