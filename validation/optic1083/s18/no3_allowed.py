#!/usr/bin/env python3
"""SA_NO3 point-group-allowed chi(2) components for S1-8 (make_ar1083_inputs.py s18), the way M4 did it (m4/h2po4_allowed.py): scripts/optic_analysis.py
point_group() + projector() on systems/SA_NO3/03_abinit_optics/gs.abi, symprec 1e-3 A (as the production analysis).
Cross-checks: structures/expected_cells.csv gives Cc (point group m); ABINIT's own symrel (nsym 2) and R(1..3) from the
V2 ddk_x.abo (skdt2 s3), turned Cartesian the same way and projected, must give the same allowed list.
usage: python -I no3_allowed.py BUNDLE OUT.json DDK_X_ABO"""
import json, os, sys
import numpy as np
B, OUT, ABO = sys.argv[1], sys.argv[2], sys.argv[3]
sys.path.insert(0, os.path.join(B, "scripts"))
import optic_analysis as oa  # noqa: E402
code = lambda c: "".join(str(x + 1) for x in c)
gs = os.path.join(B, "systems/SA_NO3/03_abinit_optics/gs.abi")
lat, xred, numbers, unit = oa.read_abinit_structure(gs)
sp = 1e-3 * (1.8897259886 if unit.startswith("bohr") else 1.0)
pg, sg, rots = oa.point_group(lat, xred, numbers, sp)
M = oa.projector(rots, 3)
r = int((np.linalg.svd(M, compute_uv=False) > 1e-8).sum())
allowed = [code(c) for i, c in enumerate(oa.COMP3) if np.abs(M[i]).max() > 1e-8]
forbidden = [code(c) for i, c in enumerate(oa.COMP3) if np.abs(M[i]).max() <= 1e-8]
abo = open(ABO).read().split("\n")
nsym = int(next(l.split()[1] for l in abo if l.split()[:1] == ["nsym"] and l.split()[1].isdigit()))   # input echo
i = next(i for i, l in enumerate(abo) if l.split()[:1] == ["symrel"])
ints = []
for l in abo[i:]:
    t = l.split()
    if ints and (not t or not t[0].lstrip("-").isdigit()):
        break
    ints += [int(x) for x in (t[1:] if t[0] == "symrel" else t)]
assert len(ints) == 9 * nsym, (len(ints), nsym)
W = [np.array(ints[9 * k:9 * k + 9]).reshape(3, 3, order="F") for k in range(nsym)]   # Fortran symrel(3,3,nsym)
i = next(i for i, l in enumerate(abo) if "space primitive vectors, cartesian coordinates" in l)
Lt = np.array([[float(x) for x in abo[i + 1 + r].split()[1:4]] for r in range(3)]).T   # columns R(1..3), bohr
rots_ab = [Lt @ w @ np.linalg.inv(Lt) for w in W]
Mab = oa.projector(rots_ab, 3)
allowed_ab = [code(c) for i, c in enumerate(oa.COMP3) if np.abs(Mab[i]).max() > 1e-8]
spg_line = next((l.strip() for l in abo if "Symmetries : space group" in l), "")
res = dict(gs_abi="systems/SA_NO3/03_abinit_optics/gs.abi", unit=unit, symprec_A=1e-3, pointgroup=pg, spacegroup=sg,
           n_rotations=len(rots), rotations=[np.round(R, 6).tolist() for R in rots], n_independent=r,
           allowed=allowed, forbidden=forbidden, expected_cells_csv="Cc (point group m)",
           abinit_abo=os.path.basename(ABO), abinit_spacegroup_line=spg_line, abinit_nsym=nsym,
           abinit_cart_rotations=[np.round(R, 6).tolist() for R in rots_ab], abinit_allowed=allowed_ab,
           equals_abinit=sorted(allowed) == sorted(allowed_ab), equals_expected_pg=pg == "m")
json.dump(res, open(OUT, "w"), indent=1)
print(json.dumps({k: v for k, v in res.items() if k not in ("rotations", "abinit_cart_rotations")}))
