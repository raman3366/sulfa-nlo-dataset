#!/usr/bin/env python3
"""Cross-check of a full-BZ NSCF against the IBZ NSCF it started from (V2 review, 16 Nov 2026).

    python eig_check.py IBZ_EIG.nc FULLBZ_EIG.nc --nconv 924 [--json OUT]

Reads the two ABINIT EIG.nc files (netCDF4/HDF5: `Eigenvalues` [spin, k, band] in Ha and `Kptns` [k, 3], reduced
coordinates; ABINIT 10.0.3 layout). Each IBZ k-point is matched to the full-BZ k-point with the same reduced
coordinates (difference < 1e-6, modulo nothing: both runs use the same ngkpt/shiftk grid, so the IBZ points are
in the full-BZ list as they are). Compares the lowest NCONV bands (nband - nbdbuf, the converged ones) and prints
the max |delta eps| in Ha, the k-point and band where it occurs, and how many IBZ k-points were matched.
Needs h5py and numpy (the VM's `py` env). Reads only; writes only --json.
Use: on the V2 VM, after SA_NO3-ab_nscf_fullbz is DONE, with the archived r3 C2D nscf_ibzo_EIG.nc
(Pi: /root/sulfa-nlo-archive/r3_c3rit_final/runs/SA_NO3/03_abinit_optics/nscf_ibzo_EIG.nc) and the new
nscf_fullbzo_EIG.nc; log the result in PROGRESS. Baseline: SA_H2PO4 IBZ vs full BZ, both on r3 (same machine),
in the PROGRESS row of 16 Nov that introduced this script.
Acceptance (fixed 16 Nov 2026 14:05 IST, before the SA_NO3 run finished): --tol 1e-6 Ha (0.027 meV) over the converged
bands at every IBZ k-point; all IBZ k-points must match. Prints PASS/FAIL and exits 1 on FAIL. Why 1e-6 Ha: the
same-machine baseline is 5.3e-14 Ha, so a C2D-vs-N2 floating-point difference should stay many orders below it, and
1e-6 Ha is still 4x below the 0.1 meV to which the scissors and band gaps are quoted.
"""
import argparse
import json
import sys

import h5py
import numpy as np


def load(path):
    with h5py.File(path, "r") as f:
        e = np.array(f["Eigenvalues"])                      # (nsppol, nkpt, mband), Ha
        k = np.array(f["Kptns"])                            # (nkpt, 3), reduced coordinates
    return e, k


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("ibz")
    ap.add_argument("fullbz")
    ap.add_argument("--nconv", type=int, required=True, help="converged bands compared (nband - nbdbuf)")
    ap.add_argument("--json")
    ap.add_argument("--tol", type=float, help="acceptance: PASS if max |delta eps| <= TOL Ha (V2 uses 1e-6)")
    a = ap.parse_args(argv)
    ei, ki = load(a.ibz)
    ef, kf = load(a.fullbz)
    if ei.shape[0] != ef.shape[0] or a.nconv > min(ei.shape[2], ef.shape[2]):
        sys.exit(f"shape mismatch: ibz {ei.shape}, fullbz {ef.shape}, nconv {a.nconv}")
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
    res = {"ibz": a.ibz, "fullbz": a.fullbz, "nconv": a.nconv, "ibz_kpoints": int(len(ki)),
           "fullbz_kpoints": int(len(kf)), "matched": matched, "max_abs_delta_Ha": worst, "at": where,
           "max_abs_delta_eV": worst * 27.211386245988, "per_ibz_k_max_Ha": per_k}
    if a.tol is not None:
        res["tol_Ha"] = a.tol
        res["verdict"] = "PASS" if (matched == len(ki) and worst <= a.tol) else "FAIL"
    print(f"matched {matched}/{len(ki)} IBZ k-points in {len(kf)} full-BZ k-points; bands 1-{a.nconv}: "
          f"max |delta eps| = {worst:.3e} Ha ({worst * 27.211386245988:.3e} eV) at {where}")
    if a.json:
        with open(a.json, "w") as f:
            json.dump(res, f, indent=1)
            f.write("\n")
    if a.tol is not None:
        print(f"{res['verdict']} (tol {a.tol:.1e} Ha)")
        if res["verdict"] != "PASS":
            sys.exit(1)


if __name__ == "__main__":
    main()
