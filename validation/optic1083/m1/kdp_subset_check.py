#!/usr/bin/env python3
"""Point-group-allowed chi(2) component sets for the KDP_c_midH and KDP_a_Fdd2 optic reruns (M2/M3,
scripts/make_ar1083_inputs.py --allowed-subsets), checked two ways:
 1. scripts/optic_analysis.py point_group() + projector() on the production gs.abi (the structure the production
    analysis states: KDP_c -42m / I-42d, KDP_a mm2 / Fdd2), symprec 1e-3 A as in the production analysis;
 2. the archived production 10.0.3 outputs (all 18 components computed): every forbidden component must be ~0 over the
    whole spectrum and every allowed one nonzero.
usage: python -I kdp_subset_check.py BUNDLE OUT.json   (BUNDLE = folder with the repo-relative copies)"""
import glob
import json
import os
import sys

import numpy as np

B, OUT = sys.argv[1], sys.argv[2]
sys.path.insert(0, os.path.join(B, "scripts"))
import optic_analysis as oa  # noqa: E402

SUBSET = {"KDP_c_midH": ["123", "213", "312"], "KDP_a_Fdd2": ["113", "223", "311", "322", "333"]}
RUNS = {"KDP_c_midH": [("results/stage3/KDP_c_midH/production", r) for r in
                       ("optic_pbe", "optic_hse", "optic_hse_plus300meV", "optic_hse_minus300meV")] +
                      [(f"results/conv/{s}/KDP_c_midH", r) for s, rs in
                       (("ecut48", ["optic_pbe"]), ("ecut52", ["optic_pbe"]), ("k45", ["optic_pbe"]),
                        ("broad", ["optic_pbe", "optic_pbe_b0p001", "optic_pbe_b0p004"]),
                        ("nb11", ["optic_pbe_nbs96", "optic_pbe_nbs160", "optic_pbe_nbs240", "optic_pbe_nbs320"]))
                       for r in rs],
        "KDP_a_Fdd2": [("results/stage3/KDP_a_Fdd2/production", r) for r in
                       ("optic_pbe", "optic_hse", "optic_hse_plus300meV", "optic_hse_minus300meV")]}


def code(c):
    return "".join(str(x + 1) for x in c)


res = {}
for sid in ("KDP_c_midH", "KDP_a_Fdd2"):
    gs = os.path.join(B, "systems", sid, "03_abinit_optics", "gs.abi")
    lat, xred, numbers, unit = oa.read_abinit_structure(gs)
    sp = 1e-3 * (1.8897259886 if unit.startswith("bohr") else 1.0)
    pg, sg, rots = oa.point_group(lat, xred, numbers, sp)
    M = oa.projector(rots, 3)
    S = np.linalg.svd(M, compute_uv=False)
    r = int((S > 1e-8).sum())
    allowed = [code(c) for i, c in enumerate(oa.COMP3) if np.abs(M[i]).max() > 1e-8]
    forbidden = [code(c) for i, c in enumerate(oa.COMP3) if np.abs(M[i]).max() <= 1e-8]
    # relations among the allowed components (rows of M restricted to them)
    rel = {code(oa.COMP3[i]): {code(oa.COMP3[j]): round(float(M[i, j]), 6) for j in range(18) if abs(M[i, j]) > 1e-8}
           for i in range(18) if code(oa.COMP3[i]) in allowed}
    e = dict(gs_abi=f"systems/{sid}/03_abinit_optics/gs.abi", unit=unit, pointgroup=pg, spacegroup=sg,
             n_rotations=len(rots), rotations=[np.round(R, 6).tolist() for R in rots],
             n_independent=r, allowed=allowed, forbidden=forbidden, projector_rows_allowed=rel,
             make_ar1083_subset=SUBSET[sid], subset_equals_allowed=sorted(SUBSET[sid]) == sorted(allowed),
             runs=[])
    # archived 10.0.3 outputs
    for d, root in RUNS[sid]:
        files = sorted(glob.glob(os.path.join(B, d, f"{root}_[0-9][0-9][0-9][0-9]_[0-9][0-9][0-9][0-9]_"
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
        fmax = max(mx[k] for k in forbidden)
        amin = min(mx[k] for k in allowed)
        e["runs"].append(dict(dir=d, root=root, n_components=len(files),
                              forbidden_max_over_spectrum_rel=fmax / top,
                              allowed_min_over_spectrum_rel=amin / top,
                              allowed_max_rel={k: round(mx[k] / top, 6) for k in allowed},
                              static_Re_pm_V={k: st[k] for k in allowed},
                              forbidden_static_max_abs_pm_V=max(abs(st[k]) for k in forbidden)))
    res[sid] = e
    print(f"{sid}: {pg} ({sg}), {len(rots)} rotations, {r} independent; allowed {allowed}; subset match "
          f"{e['subset_equals_allowed']}")
    for x in e["runs"]:
        print(f"  {x['dir']}/{x['root']}: {x['n_components']} comps; forbidden max {x['forbidden_max_over_spectrum_rel']:.2e}"
              f" of max|chi|; allowed min {x['allowed_min_over_spectrum_rel']:.3f}; static Re "
              + " ".join(f"{k} {v:.6f}" for k, v in x["static_Re_pm_V"].items()))
with open(OUT, "w") as fh:
    json.dump(res, fh, indent=1)
