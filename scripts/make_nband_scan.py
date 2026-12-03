#!/usr/bin/env python3
"""Write the optic nband_sum scan inputs of PLAN 6.3 ("Large-band NSCF ... Then an optic nband_sum scan"; accept when
max |d| at 1064 nm changes < 5 % over the last doubling and the Kleinman pairs agree within 5 % at omega -> 0).

Each scan input is the production optic input with only the nband_sum line changed (checked line by line); it is named
<stem>_nbs<N>.in, so optic writes its outputs under that prefix next to the production ones. nband_sum must stay within
the converged bands: nband - nbdbuf of the NSCF/DDK inputs (the buffer bands are not converged to tolwfr).
usage: python3 scripts/make_nband_scan.py [--ddk-abi PATH] OPTIC_INPUT N1 [N2 ...]
(--ddk-abi: the DDK input that sets nband/nbdbuf; default ddk_x.abi next to OPTIC_INPUT)"""
import hashlib
import os
import re
import sys

args = sys.argv[1:]
ddk_abi = None
if args[0] == "--ddk-abi":
    ddk_abi, args = args[1], args[2:]
src, values = args[0], [int(v) for v in args[1:]]
d = os.path.dirname(src)
ddk_abi = ddk_abi or f"{d}/ddk_x.abi"
stem = os.path.basename(src)[:-3]


def var(path, name):
    m = re.search(rf"^\s*{name}\s+(\d+)\s*$", open(path).read(), re.M)
    return int(m.group(1)) if m else 0


nband, nbdbuf = var(ddk_abi, "nband"), var(ddk_abi, "nbdbuf")
lines = open(src).read().splitlines(keepends=True)
idx = [i for i, l in enumerate(lines) if re.match(r"^\s*nband_sum\s*=", l)]
assert len(idx) == 1, "expected exactly one nband_sum line"
prod = int(re.search(r"=\s*(\d+)", lines[idx[0]]).group(1))
print(f"{src}: production nband_sum {prod}; nband {nband}, nbdbuf {nbdbuf}, converged bands {nband - nbdbuf}")
for n in values:
    assert 0 < n <= nband - nbdbuf, f"nband_sum {n} is outside the converged bands (1..{nband - nbdbuf})"
    out = list(lines)
    out[idx[0]] = re.sub(r"=\s*\d+", f"= {n}", lines[idx[0]])
    assert sum(a != b for a, b in zip(lines, out)) == 1
    dst = f"{d}/{stem}_nbs{n}.in"
    open(dst, "w").write("".join(out))
    print(dst, hashlib.md5("".join(out).encode()).hexdigest())
