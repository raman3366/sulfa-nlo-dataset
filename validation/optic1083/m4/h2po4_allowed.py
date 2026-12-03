#!/usr/bin/env python3
"""SA_H2PO4 point-group-allowed chi(2) components for M4 (make_ar1083_inputs.py m4): scripts/optic_analysis.py
point_group() + projector() on systems/SA_H2PO4/03_abinit_optics/gs.abi, symprec 1e-3 A (as the production analysis).
usage: python -I h2po4_allowed.py BUNDLE OUT.json"""
import json, os, sys
import numpy as np
B, OUT = sys.argv[1], sys.argv[2]
sys.path.insert(0, os.path.join(B, "scripts"))
import optic_analysis as oa  # noqa: E402
code = lambda c: "".join(str(x + 1) for x in c)
gs = os.path.join(B, "systems/SA_H2PO4/03_abinit_optics/gs.abi")
lat, xred, numbers, unit = oa.read_abinit_structure(gs)
sp = 1e-3 * (1.8897259886 if unit.startswith("bohr") else 1.0)
pg, sg, rots = oa.point_group(lat, xred, numbers, sp)
M = oa.projector(rots, 3)
r = int((np.linalg.svd(M, compute_uv=False) > 1e-8).sum())
allowed = [code(c) for i, c in enumerate(oa.COMP3) if np.abs(M[i]).max() > 1e-8]
forbidden = [code(c) for i, c in enumerate(oa.COMP3) if np.abs(M[i]).max() <= 1e-8]
m1 = "111,122,133,113,223,212,311,322,333,313".split(",")
res = dict(gs_abi="systems/SA_H2PO4/03_abinit_optics/gs.abi", unit=unit, symprec_A=1e-3, pointgroup=pg, spacegroup=sg,
           n_rotations=len(rots), rotations=[np.round(R, 6).tolist() for R in rots], n_independent=r,
           allowed=allowed, forbidden=forbidden, m1_d2_list=m1, equals_m1_d2=sorted(allowed) == sorted(m1))
json.dump(res, open(OUT, "w"), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != "rotations"}))
