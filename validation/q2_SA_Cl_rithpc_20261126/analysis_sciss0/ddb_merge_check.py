"""Exact check that a merged eps DDB is the union of the lane E-field DDBs (string-equal 2nd-derivative elements)."""
import re, sys
def blk(path):
    L = open(path).read().splitlines()
    title = next((l.strip() for l in L[:8] if "dfpt_sciss" in l), "")
    natom = int(next(l.split()[1] for l in L if l.split()[:1] == ["natom"]))
    nkpt = int(next(l.split()[1] for l in L if l.split()[:1] == ["nkpt"]))
    i0 = next(i for i, l in enumerate(L) if l.strip().startswith("2nd derivatives"))
    n = int(re.search(r"# elements\s*:\s*(\d+)", L[i0]).group(1))
    el = {}
    for l in L[i0 + 2:i0 + 2 + n]:
        t = l.split()
        el[tuple(int(x) for x in t[:4])] = (t[4], t[5])
    return dict(title=title, natom=natom, nkpt=nkpt, n=n, header=L[i0].strip(), el=el)
merged = blk(sys.argv[1]); lanes = [blk(p) for p in sys.argv[2:]]
print("merged:", sys.argv[1], "|", merged["title"], "|", merged["header"], "| natom", merged["natom"], "nkpt", merged["nkpt"])
union = {}
for p, b in zip(sys.argv[2:], lanes):
    ie = b["natom"] + 2
    ee = sorted(k for k in b["el"] if k[1] == ie and k[3] == ie)
    print("lane:", p, "| title:", repr(b["title"]), "|", b["header"], "| E-E elements", [(k[0], k[2]) for k in ee])
    union.update(b["el"])  # mrgddb: a later input DDB's element replaces an earlier one (input order x, y, z)
same = union == merged["el"]
ie = merged["natom"] + 2
diag_src = []
for d, (p, b) in enumerate(zip(sys.argv[2:], lanes), start=1):
    k = (d, ie, d, ie)
    diag_src.append(k in b["el"] and b["el"][k] == merged["el"][k])
print("merged elements", len(merged["el"]), "| sequential overwrite of lanes", len(union), "| string-identical:", same)
print("E-E diagonal d of the merged DDB = lane d's own element (x->1, y->2, z->3):", diag_src)
print("merged title carries dfpt_sciss 0:", bool(re.search(r"dfpt_sciss\s+0\.0+\s*Ha", merged["title"])))
print("MERGE_CHECK", "PASS" if same and all(diag_src) else "FAIL")
