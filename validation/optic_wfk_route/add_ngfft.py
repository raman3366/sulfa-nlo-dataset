#!/usr/bin/env python3
"""Diagnostic variant of a test's inputs with an explicit FFT grid commensurate with the non-symmorphic translations.

usage: python3 add_ngfft.py SRC_INPUTS DST_INPUTS N
Copies every file of SRC_INPUTS to DST_INPUTS; into every ABINIT input (*.abi) it inserts one line 'ngfft N N N'
before the first variable line (after the leading comment block). Optic inputs (*.in) and other files are copied
unchanged. Why: the automatic grids (KDP_a 90^3 at ecut 42 Ha, Si 30^3 at ecut 20 Ha) are not multiples of 4, while
the glide/screw translations tnons are +-1/4, so the sampled potential breaks those symmetries slightly and a
kptopt-3 NSCF gives eigenvalues at symmetry-equivalent k that differ by ~1e-9 to 1e-8 Ha. With N a multiple of 4 the
grid maps onto itself under every operation.
"""
import os
import re
import shutil
import sys

src, dst, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
assert n % 4 == 0
os.makedirs(dst, exist_ok=True)
for f in sorted(os.listdir(src)):
    a, b = os.path.join(src, f), os.path.join(dst, f)
    if not f.endswith(".abi") or f in ("toptic_1.abi", "v8_t59.abi"):
        shutil.copyfile(a, b)
        continue
    t = open(a).read()
    assert not re.search(r"^\s*ngfft\b", t, re.M), f
    lines = t.splitlines(keepends=True)
    i = next(k for k, l in enumerate(lines) if l.strip() and not l.lstrip().startswith("#"))
    lines.insert(i, f"ngfft {n} {n} {n}      # diagnostic variant: FFT grid commensurate with tnons (add_ngfft.py)\n")
    open(b, "w").write("".join(lines))
print("written", dst)
