import re, sys, os, glob
NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?")
def nums(p):
    out=[]
    for l in open(p, errors="replace"):
        if l.lstrip().startswith("#"): continue
        out += [float(x.replace("D","E")) for x in NUM.findall(l)]
    return out
refd, pi, msi = sys.argv[1:4]
for f in ["toptic_2_0001_0001-linopt.out", "toptic_2_0001_0002_0003-ChiTotRe.out", "toptic_2_0001_0002_0003-ChiTotIm.out"]:
    r = nums(os.path.join(refd, f))
    for lab, d in (("pi", pi), ("msi", msi)):
        a = nums(os.path.join(d, f))
        scale = max(abs(x) for x in r)
        dif = [abs(x-y) for x, y in zip(a, r)]
        rel = [abs(x-y)/abs(y) for x, y in zip(a, r) if abs(y) > 1e-3*scale]
        nl = sum(1 for la, lr in zip(open(os.path.join(d, f)), open(os.path.join(refd, f))) if la != lr)
        print(f"{f} {lab} vs ABINIT ref: n {len(a)}/{len(r)} lines differing {nl} max|d| {max(dif):.3g} (max|v| {scale:.3g}) max rel {max(rel):.3g}")
