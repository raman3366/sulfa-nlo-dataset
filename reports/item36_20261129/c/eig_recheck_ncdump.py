#!/usr/bin/env python3
"""Independent re-check of G5 (item 3.6) from the pulled EIG.nc files, without h5py.

    ncdump -p 9,17 -v Eigenvalues,Kptns nscf_ibzo_EIG.nc    > ibz.txt
    ncdump -p 9,17 -v Eigenvalues,Kptns nscf_fullbzo_EIG.nc > fbz.txt
    python eig_recheck_ncdump.py ibz.txt fbz.txt --nconv 924 --tol 1e-6 --json out.json

Same matching rule as stage_v2/eig_check.py (42d12416, not modified, not imported): each IBZ k-point is matched
to the full-BZ k-point whose reduced coordinates differ by < 1e-6 in every component; the lowest NCONV bands are
compared; PASS if every IBZ k-point matches exactly one full-BZ k-point and max |delta eps| <= TOL Ha.
It reads the CDL text that ncdump prints at 17 significant digits (exact round trip for IEEE doubles), so the
piserver `sulfa` venv (numpy only) can run it. Reads only; writes only --json.
"""
import argparse
import json
import re
import sys

import numpy as np


def cdl_var(text, name):
    m = re.search(r"\n\s*" + re.escape(name) + r"\s*=\s*(.*?);", text, re.S)
    if not m:
        sys.exit(f"variable {name} not found in the ncdump text")
    return np.array([float(x) for x in re.split(r"[,\s]+", m.group(1).strip()) if x])


def cdl_dim(text, name):
    m = re.search(r"\n\s*" + re.escape(name) + r"\s*=\s*(\d+)\s*;", text)
    if not m:
        sys.exit(f"dimension {name} not found in the ncdump text")
    return int(m.group(1))


def load(path):
    t = open(path).read()
    ns, nk, nb = cdl_dim(t, "nsppol"), cdl_dim(t, "nkpt"), cdl_dim(t, "mband")
    data = t.split("\ndata:", 1)[1]
    e = cdl_var(data, "Eigenvalues").reshape(ns, nk, nb)
    k = cdl_var(data, "Kptns").reshape(nk, 3)
    return e, k


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ibz")
    ap.add_argument("fullbz")
    ap.add_argument("--nconv", type=int, required=True)
    ap.add_argument("--tol", type=float, required=True)
    ap.add_argument("--json")
    a = ap.parse_args()
    ei, ki = load(a.ibz)
    ef, kf = load(a.fullbz)
    worst, where, matched, per_k = 0.0, None, 0, []
    for i, k in enumerate(ki):
        j = np.where(np.all(np.abs(kf - k) < 1e-6, axis=1))[0]
        if len(j) != 1:
            sys.exit(f"IBZ k-point {i} {k.tolist()} matches {len(j)} full-BZ k-points")
        j = int(j[0])
        d = np.abs(ei[:, i, :a.nconv] - ef[:, j, :a.nconv])
        m = float(d.max())
        per_k.append(m)
        matched += 1
        if m >= worst:
            s, b = np.unravel_index(int(d.argmax()), d.shape)
            worst, where = m, {"ibz_k": i, "fullbz_k": j, "kpt": k.tolist(), "spin": int(s), "band": int(b) + 1}
    ok = matched == len(ki) and worst <= a.tol
    out = {"ibz_shape": list(ei.shape), "fullbz_shape": list(ef.shape), "nconv": a.nconv,
           "ibz_kpoints": len(ki), "fullbz_kpoints": len(kf), "matched": matched,
           "max_abs_delta_Ha": worst, "at": where, "per_ibz_k_max_Ha": per_k, "tol_Ha": a.tol,
           "verdict": "PASS" if ok else "FAIL"}
    print(f"matched {matched}/{len(ki)} IBZ k-points in {len(kf)} full-BZ k-points; bands 1-{a.nconv}: "
          f"max |delta eps| = {worst:.3e} Ha at {where}")
    print(f"{out['verdict']} (tol {a.tol:.1e} Ha)")
    if a.json:
        with open(a.json, "w") as f:
            json.dump(out, f, indent=1)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
