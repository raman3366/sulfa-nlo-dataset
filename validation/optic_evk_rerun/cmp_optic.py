"""Compare optic outputs of a rerun (prefix NEW) with an archived run (prefix REF) file by file.
Usage: python cmp_optic.py REFDIR REFPREFIX NEWDIR NEWPREFIX
Exact byte compare first; for differing text files, max abs and max rel difference of all numeric columns."""
import sys, os, filecmp, re
refdir, refp, newdir, newp = sys.argv[1:5]
pat = re.compile(re.escape(refp) + r"_(\d{4}_\d{4}(_\d{4})?-\w+\.out)$")
n = same = 0; worst = (0.0, None); missing = []; diffs = []
for f in sorted(os.listdir(refdir)):
    m = pat.match(f)
    if not m: continue
    n += 1
    g = os.path.join(newdir, f"{newp}_{m.group(1)}")
    if not os.path.exists(g): missing.append(os.path.basename(g)); continue
    a = os.path.join(refdir, f)
    if filecmp.cmp(a, g, shallow=False): same += 1; continue
    ra = [l for l in open(a) if l.strip() and not l.lstrip().startswith('#')]
    rb = [l for l in open(g) if l.strip() and not l.lstrip().startswith('#')]
    if len(ra) != len(rb): diffs.append((f, 'rows', len(ra), len(rb))); continue
    mx = 0.0; mrel = 0.0
    for la, lb in zip(ra, rb):
        for x, y in zip(la.split(), lb.split()):
            x, y = float(x), float(y); d = abs(x - y); mx = max(mx, d)
            if abs(x) > 1e-8: mrel = max(mrel, d / abs(x))
    diffs.append((f, 'num', mx, mrel))
    if mx > worst[0]: worst = (mx, f)
print(f"reference files: {n}; byte-identical: {same}; differ: {len(diffs)}; missing: {len(missing)}")
for d in diffs[:40]: print("DIFF", *d)
for m in missing[:20]: print("MISSING", m)
print("worst abs diff:", worst)
