import numpy as np, sys
W = "/data/validate/toptic/"
def load(p):
    rows = []
    for line in open(p):
        s = line.split()
        if not s or s[0].startswith("#"): continue
        try: rows.append([float(x) for x in s])
        except ValueError: continue
    return np.array(rows)
tol = {"toptic_2_0001_0001-linopt.out": (1e-10, 1e-10), "toptic_2_0001_0002_0003-ChiTotRe.out": (7e-4, 7e-4),
       "toptic_2_0001_0002_0003-ChiTotIm.out": (4e-4, 2e-4)}
ok = True
for f, (ta, tr) in tol.items():
    a, b = load(W + f), load(W + "refs/" + f)
    n = min(len(a), len(b))
    d = np.abs(a[:n] - b[:n]); rel = d / np.maximum(np.abs(b[:n]), 1e-12)
    bad = ((d > ta) & (rel > tr)).sum()
    print(f"{f}: rows {len(a)} vs {len(b)}; max abs diff {d.max():.3e}; points beyond (abs {ta}, rel {tr}): {bad}")
    if len(a) != len(b) or bad > 16: ok = False
print("OPTIC VALIDATION", "PASS" if ok else "FAIL")
