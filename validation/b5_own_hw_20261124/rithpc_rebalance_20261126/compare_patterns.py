#!/usr/bin/env python3
"""compare_patterns.py A B: numerical comparison of two QE patterns.1.xml files (same system, two machines): max |du| over
all displacement patterns, how many perturbations differ, sign flips, and whether everything outside the patterns is
identical. Stdlib only; read-only. Used for README section 2 (26 Nov 2026)."""
import re
import sys
def rd(fn):
    t = open(fn).read()
    n = int(re.search(r'<NUMBER_IRR_REP>\s*(\d+)', t).group(1))
    reps = []
    for i in range(1, n + 1):
        b = re.search(r'<REPRESENTION.%d>(.*?)</REPRESENTION.%d>' % (i, i), t, re.S).group(1)
        pats = re.findall(r'<DISPLACEMENT_PATTERN>(.*?)</DISPLACEMENT_PATTERN>', b, re.S)
        reps.append([[float(x) for x in p.split()] for p in pats])
    rest = re.sub(r'<IRREPS_INFO>.*</IRREPS_INFO>', '', t, flags=re.S)
    return reps, rest
a, ra = rd(sys.argv[1]); b, rb = rd(sys.argv[2])
assert len(a) == len(b)
mx = 0; sign = 0; nd = 0; worst = None
for i, (x, y) in enumerate(zip(a, b), 1):
    assert len(x) == len(y), i
    for p, q in zip(x, y):
        d = max(abs(u - v) for u, v in zip(p, q))
        s = max(abs(u + v) for u, v in zip(p, q))
        if d > mx: mx, worst = d, i
        if s < d: sign += 1
        if d > 0: nd += 1
print(f"irreps {len(a)}; max |du| {mx:.3e} (irrep {worst}); perturbations differing {nd}; sign-flipped {sign}; non-pattern part equal: {ra == rb}")
