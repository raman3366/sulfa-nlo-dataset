import glob, json, os, re, sys
import numpy as np, h5py
IN = sys.argv[1]
A8 = IN + "/root/sulfa-nlo-archive/skdt/s8/item36/final/item36/SA_NO3/optb88_ar1083"
P = IN + "/root/sulfa-nlo-archive/skdt/s1/ar1083/SA_NO3/production_ar1083"
out = {}
for lab, d, stem in (("O1", A8 + "/optic_hse", "optic_hse"), ("O2", A8 + "/optic_hse_prodsc", "optic_hse_prodsc"),
                     ("O3", A8 + "/optic_hse_nbs462", "optic_hse_nbs462"), ("PROD", P, "optic_hse")):
    with h5py.File(os.path.join(d, stem + "_OPTIC.nc"), "r") as f:
        comps = [int(x) for x in f["shg_components"][()]]
        g = lambda k: f[k][()][0, :, :, 0] + 1j * f[k][()][0, :, :, 1]
        Rr, full, w = g("shg_chi2tot"), g("shg_chi2full"), f["wmesh"][()]
        do_ar = int(f["do_antiresonant"][()])
    big = max(abs(2 * Rr[i, 1].real) for i in range(len(comps)))
    z = {c: abs(full[i, 0].real - 2 * Rr[i, 0].real) / big * 100 for i, c in enumerate(comps)}
    # ChiTot text vs OPTIC.nc full (column 2, 1e-7 esu)
    devs = {}
    for i, c in enumerate(comps):
        tag = "_".join(f"{int(x):04d}" for x in str(c))
        for part, fn in (("Re", np.real), ("Im", np.imag)):
            a = np.loadtxt(os.path.join(d, f"{stem}_{tag}-ChiTot{part}.out"), comments="#")
            idx = np.searchsorted(w, a[:, 0] - 1e-5)
            assert np.abs(w[idx] - a[:, 0]).max() <= 2e-5
            devs[f"{c}{part}"] = float(np.abs(fn(full[i, idx]) / 1e-7 - a[:, 1]).max() / np.abs(a[:, 1]).max())
    out[lab] = dict(comps=comps, do_ar=do_ar, w0=float(w[0]), static_omega0_worst_pct=max(z.values()),
                    worst_comp=max(z, key=z.get), text_vs_nc_max_rel=max(devs.values()))
print(json.dumps(out, indent=1))
