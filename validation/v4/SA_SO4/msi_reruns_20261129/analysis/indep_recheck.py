#!/usr/bin/env python3
"""Independent recheck of the SA_SO4 V4 n / Delta n (29 Nov 2026), outside scripts/optic_analysis.py.

The SA_Cl RESULT (§3 "Check") records an independent recomputation from the linopt text (Pi numpy, sqrt of the
interpolated Re eps_ii); no script for it was kept in the SA_Cl package, so this one is new (DIFFS_vs_SA_Cl.txt).
For each leg it reads the Re(eps(w)) block of the six *-linopt.out files of the Pi archive copy (md5 = the archive
MD5SUMS), interpolates linearly (numpy.interp) at hbar*omega = 1239.84198 eV nm / lambda for 1064, 532, 546 and 1550 nm
and takes the first grid energy as the lowest omega; n_i = sqrt(Re eps_ii) for i = x, y, z (the off-diagonal Re eps
blocks are checked to vanish, point group mmm), Delta n = max - min. It compares with band_check_linear.json (the
optic_analysis.py values) and prints the worst absolute difference. Also (information) the largest |difference| of the
Re eps blocks between the VM legs A3prod_gsr / A3prod_wfk / A3ref / A1ref and R, to show where the routes differ.
Light: numpy only, one process. usage: python3 indep_recheck.py BAND_CHECK_JSON MSI_RUN_DIR VM_RUN_DIR [--json OUT]
"""
import argparse
import json
import os

import numpy as np

HC = 1239.84198
LAM = {"1064": 1064.0, "532": 532.0, "546": 546.0, "1550": 1550.0}
COMP = {"xx": "0001_0001", "yy": "0002_0002", "zz": "0003_0003", "yz": "0002_0003", "xz": "0001_0003",
        "xy": "0001_0002"}


def re_block(path):
    E, Y, on = [], [], False
    for line in open(path):
        s = line.strip()
        if s.startswith("#"):
            on = "Re(eps(w))" in s
            continue
        if on and s:
            a, b = s.split()
            E.append(float(a))
            Y.append(float(b))
    return np.array(E), np.array(Y)


def leg_values(d, stem):
    blocks = {c: re_block(os.path.join(d, f"{stem}_{t}-linopt.out")) for c, t in COMP.items()}
    E0 = blocks["xx"][0][0]
    out = {}
    for key, e in [(k, HC / v) for k, v in LAM.items()] + [("lowest_omega", E0)]:
        eps = {c: float(np.interp(e, *blocks[c])) for c in COMP}
        n = sorted(np.sqrt([eps["xx"], eps["yy"], eps["zz"]]).tolist())
        out[key] = dict(E_eV=e, re_eps=eps, n=n, delta_n=n[-1] - n[0],
                        offdiag_max_abs=max(abs(eps[c]) for c in ("yz", "xz", "xy")))
    return out, blocks


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("band_check")
    ap.add_argument("msi_run")
    ap.add_argument("vm_run")
    ap.add_argument("--json")
    a = ap.parse_args()
    B = json.load(open(a.band_check))
    worst, rows, blk = 0.0, {}, {}
    for s in B["values"]:
        if s.startswith("vm_"):
            d, stem = a.vm_run, s[3:]
        else:
            d, stem = os.path.join(a.msi_run, s), s
        v, blk[s] = leg_values(d, stem)
        rows[s] = {}
        for key, t in v.items():
            ref = B["values"][s][key]
            dn = max(abs(t["n"][i] - ref["n_principal"][i]) for i in range(3))
            dd = abs(t["delta_n"] - ref["delta_n"])
            rows[s][key] = dict(n=t["n"], delta_n=t["delta_n"], max_abs_n_diff=dn, abs_delta_n_diff=dd,
                                offdiag_max_abs=t["offdiag_max_abs"])
            worst = max(worst, dn, dd)
    vmdiff = {}
    for s in ("vm_optic_A3prod_gsr", "vm_optic_A3prod_wfk", "vm_optic_A3ref", "vm_optic_A1ref"):
        vmdiff[s] = max(float(np.abs(blk[s][c][1] - blk["vm_optic_R"][c][1]).max()) for c in ("xx", "yy", "zz"))
    offd = max(r[k]["offdiag_max_abs"] for r in rows.values() for k in r)
    out = dict(script=os.path.basename(__file__), numpy=np.__version__, worst_abs_diff_vs_optic_analysis=worst,
               five_decimals=worst < 5e-6, offdiag_re_eps_max_abs=offd, vm_re_eps_block_max_abs_diff_vs_R=vmdiff,
               legs=rows)
    print(f"INDEP_RECHECK {len(rows)} legs x {len(LAM) + 1} points: worst |n| or |Delta n| difference vs "
          f"optic_analysis {worst:.2e} ({'within' if worst < 5e-6 else 'NOT within'} 5 decimals); off-diagonal Re eps "
          f"max |value| {offd:.1e}; numpy {np.__version__}")
    print("VM Re eps_ii blocks vs R, max |difference| over the 1333 rows (information): " +
          ", ".join(f"{k} {v:.2e}" for k, v in vmdiff.items()))
    if a.json:
        with open(a.json, "w") as f:
            json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
