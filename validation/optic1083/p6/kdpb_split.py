#!/usr/bin/env python3
"""KDP_b_ice component split for P6/P7 (reports/PLAN_2026-11-16_decisions.md §2 P6/P7: one optic job per component).
Jobs = the production component lists (results/stage3/KDP_b_ice/production/optic_*.in: 6 linear + 18 SHG), one job
each. Order inside the queue: linear and point-group-allowed SHG components first, the forbidden ones after them.
The classification is derived as in M1 (kdp_subset_check.py) and M4 (h2po4_allowed.py):
 1. scripts/optic_analysis.py point_group() + projector() on systems/KDP_b_ice/03_abinit_optics/gs.abi
    (symprec 1e-3 A, as the production analysis);
 2. the archived production 10.0.3 outputs (all 18 components): each forbidden component must be ~0 over the whole
    spectrum (max |chi| relative to the largest component of that run) and each allowed one nonzero.
usage: python -I kdpb_split.py BUNDLE OUT.json   (BUNDLE = folder with the repo-relative copies)"""
import glob
import json
import os
import sys

import numpy as np

B, OUT = sys.argv[1], sys.argv[2]
sys.path.insert(0, os.path.join(B, "scripts"))
import optic_analysis as oa  # noqa: E402

PROD = "results/stage3/KDP_b_ice/production"
RUNS = ("optic_pbe", "optic_hse", "optic_hse_plus300meV", "optic_hse_minus300meV")


def code(c):
    return "".join(str(x + 1) for x in c)


gs = os.path.join(B, "systems/KDP_b_ice/03_abinit_optics/gs.abi")
lat, xred, numbers, unit = oa.read_abinit_structure(gs)
sp = 1e-3 * (1.8897259886 if unit.startswith("bohr") else 1.0)
pg, sg, rots = oa.point_group(lat, xred, numbers, sp)
M = oa.projector(rots, 3)
r = int((np.linalg.svd(M, compute_uv=False) > 1e-8).sum())
allowed = [code(c) for i, c in enumerate(oa.COMP3) if np.abs(M[i]).max() > 1e-8]
forbidden = [code(c) for i, c in enumerate(oa.COMP3) if np.abs(M[i]).max() <= 1e-8]
res = dict(gs_abi="systems/KDP_b_ice/03_abinit_optics/gs.abi", unit=unit, symprec_A=1e-3, pointgroup=pg,
           spacegroup=sg, n_rotations=len(rots), rotations=[np.round(R, 6).tolist() for R in rots],
           n_independent=r, allowed=allowed, forbidden=forbidden, runs=[])
for root in RUNS:
    files = sorted(glob.glob(os.path.join(B, PROD, f"{root}_[0-9][0-9][0-9][0-9]_[0-9][0-9][0-9][0-9]_"
                                                   f"[0-9][0-9][0-9][0-9]-ChiTotRe.out")))
    mx, st = {}, {}
    for f in files:
        cr = oa.read_chi(f)
        ci = oa.read_chi(f[:-len("ChiTotRe.out")] + "ChiTotIm.out")
        z = cr["pm"] + 1j * ci["pm"]
        k = code(oa.canon3(*cr["comp"]))
        mx[k] = float(np.abs(z).max())
        st[k] = float(cr["pm"][0])
    top = max(mx.values())
    res["runs"].append(dict(dir=PROD, root=root, n_components=len(files),
                            forbidden_max_over_spectrum_rel=max(mx[k] for k in forbidden) / top,
                            allowed_min_over_spectrum_rel=min(mx[k] for k in allowed) / top,
                            allowed_max_rel={k: round(mx[k] / top, 6) for k in allowed},
                            static_Re_pm_V_10_0_3_route_R={k: st[k] for k in allowed},
                            forbidden_static_max_abs_pm_V=max(abs(st[k]) for k in forbidden)))
with open(OUT, "w") as fh:
    json.dump(res, fh, indent=1)
print(f"KDP_b_ice: {pg} ({sg}), {len(rots)} rotations, {r} independent; allowed {allowed}; forbidden {forbidden}")
for x in res["runs"]:
    print(f"  {x['root']}: {x['n_components']} comps; forbidden max {x['forbidden_max_over_spectrum_rel']:.2e} of "
          f"max|chi|; allowed min {x['allowed_min_over_spectrum_rel']:.3f}")
