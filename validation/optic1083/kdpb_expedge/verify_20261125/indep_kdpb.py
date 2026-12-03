#!/usr/bin/env python3
"""Verifier's own minimal recomputation from the raw (unmerged) per-component optic outputs of KDP_b e712.
d_il = chi_scale * chi/2 with chi_scale 0.5 (10.8.3, do_antiresonant .FALSE.: ChiTot = R+AR); E = 1239.84198/lambda;
linear interpolation on the text grid; static = first text row. Delta n from Re eps (linopt) principal values.
Plan section 3: |Re full - 2 Re R| / max|2 Re R(E1)| at OPTIC.nc wmesh index 0 and 1 (R = shg_chi2tot, full = shg_chi2full)."""
import sys, os, re, json, math
import numpy as np
import h5py

R = sys.argv[1]
HC = 1239.84198
out = {}

def rows(p):
    a = [l.split() for l in open(p) if l.strip() and not l.lstrip().startswith("#")]
    return np.array(a, float)

def chi(stem, idx, part):
    x = rows(os.path.join(R, f"optic_expedge_shg{stem}_{idx}-ChiTot{part}.out"))
    r = x[:, 2] / x[:, 1]
    assert np.allclose(r[np.abs(x[:, 1]) > 1e-12], 4 * math.pi / 0.3, rtol=1e-4), "unit ratio"
    return x[:, 0], x[:, 2]

comps = {"d14": ("123", "0001_0002_0003"), "d25": ("213", "0002_0001_0003"), "d36": ("312", "0003_0001_0002")}
for name, (stem, idx) in comps.items():
    E, re_ = chi(stem, idx, "Re"); E2, im_ = chi(stem, idx, "Im")
    assert np.array_equal(E, E2)
    rec = {}
    for lam in (1064, 1550):
        e = HC / lam
        rec[f"{lam}nm"] = dict(E_eV=e, re=0.5 * np.interp(e, E, re_) / 2, im=0.5 * np.interp(e, E, im_) / 2)
    rec["lowest"] = dict(E_eV=E[0], re=0.5 * re_[0] / 2, im=0.5 * im_[0] / 2)
    # plan section 3 from OPTIC.nc
    with h5py.File(os.path.join(R, f"optic_expedge_shg{stem}_OPTIC.nc"), "r") as f:
        w = f["wmesh"][()]
        Rr = f["shg_chi2tot"][()][0, :, :, 0]; Fr = f["shg_chi2full"][()][0, :, :, 0]
        Fi = f["shg_chi2full"][()][0, :, :, 1]
        nccomps = [int(c) for c in f["shg_components"][()]]
        do_ar = int(f["do_antiresonant"][()]); ver = f.attrs["abinit_version"].decode()
    assert nccomps == [int(stem)], nccomps
    big = abs(2 * Rr[0, 1])
    rec["plan3"] = dict(w0=float(w[0]), w1=float(w[1]), omega0=abs(Fr[0, 0] - 2 * Rr[0, 0]) / big,
                        E1=abs(Fr[0, 1] - 2 * Rr[0, 1]) / big, ratio_full_over_R_E1=Fr[0, 1] / Rr[0, 1],
                        nc_version=ver, nc_do_ar=do_ar)
    # text vs nc full (column 2 = chi_esu/1e-7)
    idxs = np.searchsorted(w, E - 1e-5)
    assert np.abs(w[idxs] - E).max() < 2e-5
    t2 = rows(os.path.join(R, f"optic_expedge_shg{stem}_{idx}-ChiTotRe.out"))[:, 1]
    t2i = rows(os.path.join(R, f"optic_expedge_shg{stem}_{idx}-ChiTotIm.out"))[:, 1]
    rec["text_vs_nc_full"] = max(float(np.abs(Fr[0, idxs] / 1e-7 - t2).max() / np.abs(t2).max()),
                                 float(np.abs(Fi[0, idxs] / 1e-7 - t2i).max() / np.abs(t2i).max()))
    log = open(os.path.join(R, f"optic_expedge_shg{stem}.log")).read()
    rec["log"] = dict(version=(re.search(r"\.Version\s+(\S+)\s+of OPTIC", log) or [None, None])[1],
                      completed="Calculation completed" in log, noAR="Will not use the antiresonant approximation" in log)
    out[name] = rec

# linear
eps = {}
for c in ("11", "22", "33", "23", "13", "12"):
    p = os.path.join(R, f"optic_expedge_lin{c}_{int(c[0]):04d}_{int(c[1]):04d}-linopt.out")
    lines = open(p).read().splitlines()
    i0 = next(i for i, l in enumerate(lines) if "Re(eps(w))" in l)
    blk = []
    for l in lines[i0 + 1:]:
        if l.strip().startswith("#"): break
        if l.strip(): blk.append(l.split())
    eps[c] = np.array(blk, float)
lin = {}
for lam in (1064, 532):
    e = HC / lam
    M = np.zeros((3, 3))
    for c, x in eps.items():
        i, j = int(c[0]) - 1, int(c[1]) - 1
        M[i, j] = M[j, i] = np.interp(e, x[:, 0], x[:, 1])
    wv = np.linalg.eigvalsh(M); n = np.sqrt(wv)
    lin[f"{lam}nm"] = dict(E_eV=e, eps_diag=np.diag(M).tolist(), offdiag_max=float(np.abs(M - np.diag(np.diag(M))).max()),
                           n=n.tolist(), delta_n=float(n[-1] - n[0]))
out["linear"] = lin
d = out
kl = [d[k]["lowest"]["re"] for k in ("d14", "d25", "d36")]
out["kleinman_spread_lowest"] = (max(kl) - min(kl)) / max(abs(x) for x in kl)
for k in ("d14", "d25", "d36"):
    print(k, " ".join(f"{w}: {d[k][w]['re']:.6f} (+{d[k][w]['im']:.2e}i, E {d[k][w]['E_eV']:.6f})" for w in ("1064nm", "1550nm", "lowest")),
          f"| plan3 omega0 {100*d[k]['plan3']['omega0']:.4f} % E1 {100*d[k]['plan3']['E1']:.3f} % (w0 {d[k]['plan3']['w0']}, w1 {d[k]['plan3']['w1']:.6f} Ha); text-vs-nc {d[k]['text_vs_nc_full']:.1e}; nc {d[k]['plan3']['nc_version']} do_ar {d[k]['plan3']['nc_do_ar']}; log {d[k]['log']}")
print("|d36(1064)|/0.39 =", abs(complex(d['d36']['1064nm']['re'], d['d36']['1064nm']['im'])) / 0.39)
print("Kleinman spread lowest", out["kleinman_spread_lowest"])
for w, v in lin.items():
    print(w, "eps diag", [round(x, 5) for x in v["eps_diag"]], "offdiag max", v["offdiag_max"], "n", [round(x, 5) for x in v["n"]], "Delta n", round(v["delta_n"], 6))
json.dump(out, open(sys.argv[2], "w"), indent=1, default=float)
