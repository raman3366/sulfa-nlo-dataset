#!/usr/bin/env python3
"""SA_SO4 V4 msi reruns: check that the staged IBZ GSR is the one the guarded VM A3_prod legs read (stage_msi.sh
self-test; SA_Cl's SUBMIT.md records the same check for its GSR: "Its eigenvalues equal those in the reference OPTIC.nc
bit for bit").

  python3 -I check_gsr_ref.py GSR.nc REF_OPTIC.nc [REF_OPTIC.nc ...]      (needs numpy + h5py: msi env py)

PASS when, for every reference OPTIC.nc, the eigenvalues (number_of_spins, nkpt, mband) and the reduced k-point
coordinates equal the GSR's bit for bit. Also printed (information): nkpt, mband, the GSR residm. Last line
GSR_REF_CHECK PASS|FAIL; exit 0 PASS, 1 FAIL, 2 could not run.
"""
import sys

sys.dont_write_bytecode = True


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        print("GSR_REF_CHECK FAIL (usage)")
        return 2
    try:
        import h5py
        import numpy as np
        with h5py.File(argv[0], "r") as g:
            eg, kg = g["eigenvalues"][()], g["reduced_coordinates_of_kpoints"][()]
            resid = float(g["residm"][()]) if "residm" in g else float("nan")
        ok = True
        print(f"gsr {argv[0]}: eigenvalues {eg.shape}, nkpt {kg.shape[0]}, residm {resid:.3e}")
        for r in argv[1:]:
            with h5py.File(r, "r") as f:
                er, kr = f["eigenvalues"][()], f["reduced_coordinates_of_kpoints"][()]
            same_e = er.shape == eg.shape and bool(np.array_equal(er, eg))
            same_k = kr.shape == kg.shape and bool(np.array_equal(kr, kg))
            d = float(np.abs(er - eg).max()) if er.shape == eg.shape else float("nan")
            print(f"ref {r}: eigenvalues {er.shape} bitwise equal {same_e} (max |diff| {d:.1e} Ha), k-points equal {same_k}")
            ok = ok and same_e and same_k
    except Exception as e:                       # noqa: BLE001
        print(f"GSR_REF_CHECK FAIL (could not run: {type(e).__name__}: {e})")
        return 2
    print(f"GSR_REF_CHECK {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
