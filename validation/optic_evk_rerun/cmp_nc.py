"""Max abs / relative difference of numeric variables between two ncdump -v outputs (one variable each).
Usage: python cmp_nc.py A.cdl B.cdl"""
import sys, re
def vals(p):
    t = open(p).read().split("data:", 1)[1]
    t = t.split("=", 1)[1]
    return [float(x) for x in re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", t.rsplit(";", 1)[0])]
a, b = vals(sys.argv[1]), vals(sys.argv[2])
assert len(a) == len(b), (len(a), len(b))
amax = max(abs(x) for x in a)
dabs = max(abs(x - y) for x, y in zip(a, b))
# relative to the array's maximum magnitude (spectra pass through zero, so pointwise relative errors are meaningless)
print(f"n={len(a)} max|ref|={amax:.6e} max|diff|={dabs:.3e} max|diff|/max|ref|={dabs/amax:.3e}")
