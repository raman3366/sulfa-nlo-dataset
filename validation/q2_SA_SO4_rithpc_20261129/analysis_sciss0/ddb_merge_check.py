"""Exact check that a merged eps DDB is the union of the lane E-field DDBs (string-equal 2nd-derivative elements),
and that the DFPT scissor is the expected one in the merged title (mrgddb input) and in every DDB header.

usage: python3 -I ddb_merge_check.py --sciss-from ABI MERGED_DDB LANE_DDB_x LANE_DDB_y LANE_DDB_z
  ABI: an E-field input of the case; its 'dfpt_sciss <value>' line is the expected scissor (no typed number).
Copied unchanged in its logic from validation/q2_SA_Cl_rithpc_20261126/analysis_hse/ddb_merge_check.py (30 Nov 2026,
the SA_Cl hse checker, which also passes on SA_Cl sciss0); only this docstring differs. Used here for SA_SO4 sciss0
(1 Dec 2026) and usable unchanged for the SA_SO4 hse case."""
import argparse, re
ap = argparse.ArgumentParser()
ap.add_argument("--sciss-from", required=True)
ap.add_argument("merged"); ap.add_argument("lanes", nargs=3)
A = ap.parse_args()
ff = lambda s: float(s.replace("D", "E").replace("d", "e"))
m = re.search(r"^dfpt_sciss\s+([0-9.Ee+-]+)", open(A.sciss_from).read(), flags=re.M)
expect = ff(m.group(1))
def blk(path):
    L = open(path).read().splitlines()
    title = next((l.strip() for l in L[:8] if "dfpt_sciss" in l), "")
    mt = re.search(r"dfpt_sciss\s+([0-9.Ee+-]+)\s*Ha", title)
    hv = [ff(l.split()[1]) for l in L if l.split()[:1] == ["dfpt_sciss"]]
    natom = int(next(l.split()[1] for l in L if l.split()[:1] == ["natom"]))
    nkpt = int(next(l.split()[1] for l in L if l.split()[:1] == ["nkpt"]))
    i0 = next(i for i, l in enumerate(L) if l.strip().startswith("2nd derivatives"))
    n = int(re.search(r"# elements\s*:\s*(\d+)", L[i0]).group(1))
    el = {}
    for l in L[i0 + 2:i0 + 2 + n]:
        t = l.split()
        el[tuple(int(x) for x in t[:4])] = (t[4], t[5])
    return dict(title=title, title_sciss=ff(mt.group(1)) if mt else None, header_sciss=hv, natom=natom, nkpt=nkpt,
                n=n, header=L[i0].strip(), el=el)
merged = blk(A.merged); lanes = [blk(p) for p in A.lanes]
print("expected dfpt_sciss", repr(m.group(1)), "Ha from", A.sciss_from)
print("merged:", A.merged, "|", merged["title"], "|", merged["header"], "| natom", merged["natom"], "nkpt", merged["nkpt"],
      "| header dfpt_sciss", merged["header_sciss"])
union = {}
for p, b in zip(A.lanes, lanes):
    ie = b["natom"] + 2
    ee = sorted(k for k in b["el"] if k[1] == ie and k[3] == ie)
    print("lane:", p, "| title:", repr(b["title"]), "|", b["header"], "| E-E elements", [(k[0], k[2]) for k in ee],
          "| header dfpt_sciss", b["header_sciss"])
    union.update(b["el"])  # mrgddb: a later input DDB's element replaces an earlier one (input order x, y, z)
same = union == merged["el"]
ie = merged["natom"] + 2
diag_src = []
for d, (p, b) in enumerate(zip(A.lanes, lanes), start=1):
    k = (d, ie, d, ie)
    diag_src.append(k in b["el"] and b["el"][k] == merged["el"][k])
print("merged elements", len(merged["el"]), "| sequential overwrite of lanes", len(union), "| string-identical:", same)
print("E-E diagonal d of the merged DDB = lane d's own element (x->1, y->2, z->3):", diag_src)
sc = [merged["title_sciss"]] + merged["header_sciss"] + [v for b in lanes for v in b["header_sciss"]]
dmax = max(abs(v - expect) for v in sc) if None not in sc else None
ok_sc = dmax is not None and dmax == 0.0 and len(merged["header_sciss"]) == 1 and all(len(b["header_sciss"]) == 1 for b in lanes)
print(f"dfpt_sciss: merged title {merged['title_sciss']!r}, merged header {merged['header_sciss']}, lane headers "
      f"{[b['header_sciss'] for b in lanes]}; max |value - expected| {dmax!r} (exact equality required)")
# E-E off-diagonal elements present in more than one lane: the merged DDB keeps the last lane's value. Size of those
# elements (reduced coordinates) and the largest change of eps_ij if another lane's value had been kept:
# eps = 1 - (4 pi / Omega) M d2 M^T, M = rprimd / (2 pi) (the formula of scripts/dfpt_eps_lf.py)
import math
def cell(path):
    L = open(path).read().splitlines()
    acell = rprim = None
    for i, l in enumerate(L):
        t = l.split()
        if t[:1] == ["acell"] and acell is None:
            acell = [ff(x) for x in t[1:4]]
        if t[:1] == ["rprim"] and rprim is None:
            v = [ff(x) for x in t[1:]]; j = i + 1
            while len(v) < 9:
                v += [ff(x) for x in L[j].split()]; j += 1
            rprim = v[:9]
    vec = [[rprim[3 * r + c] * acell[r] for c in range(3)] for r in range(3)]  # rows = primitive vectors (bohr)
    om = abs(vec[0][0] * (vec[1][1] * vec[2][2] - vec[1][2] * vec[2][1]) - vec[0][1] * (vec[1][0] * vec[2][2] - vec[1][2] * vec[2][0])
             + vec[0][2] * (vec[1][0] * vec[2][1] - vec[1][1] * vec[2][0]))
    M = [[vec[c][r] / (2 * math.pi) for c in range(3)] for r in range(3)]  # M = vecs^T / 2 pi
    return M, om
M, om = cell(A.merged)
offk = sorted(k for k in merged["el"] if k[1] == ie and k[3] == ie and k[0] != k[2])
shared, spread_eps, offmax = 0, 0.0, 0.0
for k in offk:
    vals = [ff(b["el"][k][0]) for b in lanes if k in b["el"]]
    offmax = max([offmax] + [abs(v) for v in vals])
    if len(vals) > 1:
        shared += 1
        keep = ff(merged["el"][k][0])
        for v in vals:
            dd = v - keep  # change of d2red[i][j] alone
            i, j = k[0] - 1, k[2] - 1
            for a in range(3):
                for b2 in range(3):
                    spread_eps = max(spread_eps, abs(4 * math.pi / om * M[a][i] * dd * M[b2][j]))
print(f"E-E off-diagonal elements: {len(offk)} in the merged DDB, {shared} present in more than one lane; "
      f"max |element| over lanes {offmax:.1e} (reduced); largest change of any eps_ij if another lane's value were kept "
      f"{spread_eps:.1e}")
print("MERGE_CHECK", "PASS" if same and all(diag_src) and ok_sc else "FAIL")
