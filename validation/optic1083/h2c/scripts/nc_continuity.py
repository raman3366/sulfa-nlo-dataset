#!/usr/bin/env python3
"""Full-precision continuity at nband_sum 1012: OPTIC.nc shg_chi2full and shg_chi2tot of each one-component nb14 SHG job
(raw/nb14_ar1083/optic_hse_nbs1012_shg<c>_OPTIC.nc) against the same component of the M4 production optic_hse_OPTIC.nc
(production EVK, 1116 bands). Metric: max over the whole wmesh of |nb14 - M4| / max |M4| (complex), per component.
usage: python -I nc_continuity.py RAWDIR M4_OPTIC_NC"""
import sys
import h5py
import numpy as np
PGM = ["111", "122", "133", "113", "223", "212", "311", "322", "333", "313"]


def rd(p):
    with h5py.File(p, "r") as f:
        g = lambda k: f[k][()][0, :, :, 0] + 1j * f[k][()][0, :, :, 1]  # noqa: E731
        return [int(x) for x in f["shg_components"][()]], f["wmesh"][()], g("shg_chi2full"), g("shg_chi2tot")


cm, wm, fm, tm = rd(sys.argv[2])
worst = 0.0
for c in PGM:
    cn, wn, fn, tn = rd(f"{sys.argv[1]}/optic_hse_nbs1012_shg{c}_OPTIC.nc")
    assert cn == [int(c)] and np.allclose(wn, wm, atol=0, rtol=0), c
    i = cm.index(int(c))
    df = float(np.abs(fn[0] - fm[i]).max() / np.abs(fm[i]).max())
    dt = float(np.abs(tn[0] - tm[i]).max() / np.abs(tm[i]).max())
    worst = max(worst, df, dt)
    print(f"{c}: full (R+AR) max|diff|/max {df:.2e}; tot (R) {dt:.2e}")
print(f"worst {worst:.2e} (10 components, whole wmesh)")
