#!/usr/bin/env python3
"""Principal refractive indices n(lambda) and birefringence Delta n(lambda), 400-2000 nm, from the production optic
linopt files (lane 1c, 17 Nov 2026; existing outputs only, IPA + NC HSE scissor, no local fields).

Method: Re eps_ij(hbar omega) of the six <root>_000i_000j-linopt.out files, linear interpolation on the optic omega grid
at hbar omega = 1239.84198 eV nm / lambda (optic_analysis.read_linopt / ev, the same interpolation as the recorded
analysis JSONs); the symmetric 3x3 Re eps diagonalised at each lambda: n_alpha <= n_beta <= n_gamma (sorted),
Delta n = n_gamma - n_alpha. Monoclinic cells (point groups m, 2; unique axis b || y): one principal axis stays || b,
the other two rotate in the a-c (x-z) plane; the angle psi of the in-plane principal axis with the larger n, from x || a
toward z, is reported against lambda (indicatrix rotation). Optic axial angle about the n_gamma (Z) axis:
tan V_Z = (n_gamma/n_alpha) sqrt((n_beta^2 - n_alpha^2)/(n_gamma^2 - n_beta^2)) (Born & Wolf; same relation as
validation/optic1083/s18/san_phase_matched.py), reported as 2V_Z; optical sign + when 2V_Z < 90 deg. Transparency: max Im eps_ii at lambda is reported (the IPA absorption edge with the
HSE scissor; no excitons). Sellmeier fit per sorted principal index over 400-2000 nm:
n^2 = A + B lambda^2/(lambda^2 - C) (lambda in um; scipy curve_fit), with the max |n_fit - n| (a compact description
of the computed curve, not an experimental Sellmeier).

Checks (stop on failure): n_principal and delta_n at 532, 546 and 1064 nm equal the recorded analysis JSON values
within 1e-9 (same interpolation); all six components present; Re eps positive definite over the range.

usage (msi py env, repo mirror root as cwd):
  python -I analysis/quality_2026-11-17/dispersion.py --data /data/runs/quality_2026-11-17/data \
      --outdir analysis/quality_2026-11-17
"""
import argparse
import csv
import glob
import hashlib
import json
import math
import os
import platform
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import optic_analysis as oa  # noqa: E402

# system: (data label, root, recorded analysis JSON, note)
PROD = {
    "SA_NO3": ("SA_NO3/production_ar1083", "optic_hse", "results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json",
               "production: NC HSE scissor 0.0597507 Ha, nband_sum 924 (band check passed)"),
    "SA_H2PO4": ("SA_H2PO4/production_ar1083", "optic_hse",
                 "results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json",
                 "production: NC HSE scissor 0.044926 Ha, nband_sum 1012 (506 -> 1012 band check pending, M4)"),
    "SA_ClO4": ("SA_ClO4/production_ar1083", "optic_hse", "results/stage3/SA_ClO4/production_ar1083/optic_hse_analysis.json",
                "nband_sum 1012, NC HSE scissor 0.0440294 Ha; SHG band check FAILED (-33 % over 506 -> 1012), "
                "Delta n(1064) changes -0.19 % over the same doubling (results/stage3/SA_ClO4/production_ar1083/"
                "nband_scan_summary.txt)"),
    "KDP_a_Fdd2": ("KDP_a_Fdd2/production_ar1083", "optic_hse",
                   "results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json",
                   "reference: NC HSE scissor 0.0665493 Ha, nband_sum 440; Fdd2 calculation frame"),
}
VARIANTS = [  # scissor sensitivity of n and Delta n (same nband_sum)
    ("SA_NO3", "SA_NO3/production_ar1083", "optic_pbe"),
    ("SA_NO3", "SA_NO3/production_ar1083", "optic_hse_minus300meV"),
    ("SA_NO3", "SA_NO3/production_ar1083", "optic_hse_plus300meV"),
    ("SA_H2PO4", "SA_H2PO4/production_ar1083", "optic_pbe"),
    ("SA_ClO4", "SA_ClO4/nbscan_ar1083", "optic_hse_nbs506"),
    ("KDP_a_Fdd2", "KDP_a_Fdd2/production_ar1083", "optic_pbe"),
    ("KDP_a_Fdd2", "KDP_a_Fdd2/production_ar1083", "optic_hse_minus300meV"),
    ("KDP_a_Fdd2", "KDP_a_Fdd2/production_ar1083", "optic_hse_plus300meV"),
    ("KDP_a_Fdd2", "KDP_a_Fdd2/expedge_ar1083", "optic_expedge"),
]
TABLE_NM = [400, 450, 500, 532, 546, 600, 650, 700, 800, 900, 1000, 1064, 1200, 1300, 1550, 1800, 2000]
GRID_NM = np.arange(400.0, 2000.0 + 1e-9, 5.0)
KEY_NM = [532, 546, 1064]   # also written to the CSVs (off the 5-nm grid)
MEASURED = dict(SA_NO3="apparent Delta n 0.112 at 546 nm on a plate of unstated orientation (Zhang et al., Chem. Sci. "
                       "2026, 17, 9930, doi:10.1039/d5sc09306f; as quoted in validation/optic1083/s18/SAN_PM_NOTE.md)")


def stop(msg):
    sys.exit(f"[dispersion] STOP: {msg}")


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def load_lin(ddir, root):
    files = sorted(glob.glob(os.path.join(ddir, f"{glob.escape(root)}_[0-9][0-9][0-9][0-9]_[0-9][0-9][0-9][0-9]-linopt.out")))
    lin = {}
    for f in files:
        L = oa.read_linopt(f)
        lin[tuple(sorted(L["comp"]))] = L
    if sorted(lin) != sorted(oa.COMP2):
        stop(f"{ddir}/{root}: linopt components {sorted(lin)} (all six expected)")
    return lin, {os.path.basename(f): md5(f) for f in files}


def eps_at(lin, e0, part="re"):
    M = np.zeros((3, 3))
    for (i, j), L in lin.items():
        if not (L["E"][0] <= e0 <= L["E"][-1]):
            stop(f"{e0} eV outside the linopt grid")
        M[i, j] = M[j, i] = np.interp(e0, L["E"], L[part])
    return M


def principal(M):
    w, V = np.linalg.eigh(M)
    if (w <= 0).any():
        stop("non-positive principal eps")
    return np.sqrt(w), V


def twoV_Z(n):
    a, b, g = n
    if g - b < 1e-12 or b - a < 1e-12:
        return 0.0
    tanVz = (g / a) * math.sqrt((b * b - a * a) / (g * g - b * b))
    return 2.0 * math.degrees(math.atan(tanVz))


def zernike_context():
    """KDP n_o, n_e from the Zernike (1964) Sellmeier as coded in san_phase_matched.zernike (same source)"""
    import importlib.util
    p = os.path.join(REPO, "validation", "optic1083", "s18", "san_phase_matched.py")
    spec = importlib.util.spec_from_file_location("san_phase_matched", p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    out = {}
    for lam in (532, 546, 1064):
        no, ne = m.zernike(lam / 1000.0)
        out[str(lam)] = dict(n_o=no, n_e=ne, n_e_minus_n_o=ne - no)
    return dict(source=m.ZERNIKE_SRC, via=f"{os.path.relpath(p, REPO)} (md5 {md5(p)})", values=out)


def row_at(lin, lam):
    e0 = oa.ev(lam)
    M = eps_at(lin, e0)
    n, V = principal(M)
    Mi = eps_at(lin, e0, "im")
    # in-plane (x-z) principal axes of a b-unique monoclinic or orthorhombic cell: the eigenvector with |v_y| ~ 1 is || b
    iy = int(np.argmax(np.abs(V[1, :])))
    inplane = [k for k in range(3) if k != iy]
    kbig = max(inplane, key=lambda k: n[k])
    v = V[:, kbig]
    psi = math.degrees(math.atan2(v[2], v[0])) % 180.0
    return dict(lam_nm=lam, E_eV=e0, n=n.tolist(), dn=float(n[2] - n[0]), n_b=float(n[iy]),
                b_axis_is=["alpha", "beta", "gamma"][iy], b_axis_purity=float(abs(V[1, iy])),
                psi_deg=psi, twoV_Z_deg=twoV_Z(n), im_eps_diag_max=float(np.max(np.abs(np.diag(Mi)))),
                eps={oa.cname(c): float(M[c]) for c in oa.COMP2})


def sellmeier_fit(lam_nm, n):
    from scipy.optimize import curve_fit
    x = lam_nm / 1000.0

    def f(x, A, B, C):
        return np.sqrt(A + B * x ** 2 / (x ** 2 - C))
    p0 = (1.0, n[-1] ** 2 - 1.0, 0.02)
    p, _ = curve_fit(f, x, n, p0=p0, maxfev=20000)
    res = f(x, *p) - n
    return dict(A=float(p[0]), B=float(p[1]), C_um2=float(p[2]), max_abs_resid=float(np.abs(res).max()),
                rms_resid=float(np.sqrt(np.mean(res ** 2))))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--outdir", required=True)
    A = ap.parse_args()
    out = dict(script="analysis/quality_2026-11-17/dispersion.py", script_md5=md5(os.path.abspath(__file__)),
               optic_analysis_md5=md5(oa.__file__), host=platform.node(), python=sys.version.split()[0],
               numpy=np.__version__, method=__doc__.split("Checks")[0].strip(), measured_context=MEASURED,
               systems={}, variants=[])
    L = ["Principal n(lambda) and Delta n(lambda), 400-2000 nm (lane 1c, 17 Nov 2026): IPA (ABINIT 10.8.3 optic linopt) "
         "+ NC HSE scissor, no local fields; calculation frame x || a, y || b, z = x cross y (KDP_a: Fdd2 frame)",
         "n_alpha <= n_beta <= n_gamma sorted at each lambda; psi = angle of the in-plane (a-c) principal axis with the "
         "larger n from x || a toward z; 2V_Z about the n_gamma axis; Im = max Im eps_ii (transparency check)", ""]
    for s, (label, root, js, note) in PROD.items():
        ddir = os.path.join(A.data, label)
        lin, md5s = load_lin(ddir, root)
        J = json.load(open(os.path.join(REPO, js)))["results"][0]["linear"]["at"]
        worst = 0.0
        for key in ("532", "546", "1064"):
            r = row_at(lin, float(key))
            worst = max(worst, max(abs(a - b) for a, b in zip(r["n"], J[key]["n_principal"])),
                        abs(r["dn"] - J[key]["delta_n"]))
        if worst > 1e-9:
            stop(f"{s}: n at 532/546/1064 differ from {js} by {worst:.1e}")
        grid = [row_at(lin, float(l)) for l in GRID_NM]
        table = [row_at(lin, float(l)) for l in TABLE_NM]
        nn = np.array([g["n"] for g in grid])
        fits = {lab: sellmeier_fit(GRID_NM, nn[:, k]) for k, lab in enumerate(("n_alpha", "n_beta", "n_gamma"))}
        dn = {r["lam_nm"]: r["dn"] for r in table}
        out["systems"][s] = dict(data=label, root=root, note=note, json=js, json_md5=md5(os.path.join(REPO, js)),
                                 regression_max_abs_dev=worst, linopt_md5=md5s, table=table, sellmeier=fits,
                                 dn_ratio_546_over_1064=dn[546] / dn[1064], dn_ratio_400_over_2000=dn[400] / dn[2000],
                                 psi_range_deg=[min(g["psi_deg"] for g in grid), max(g["psi_deg"] for g in grid)],
                                 twoV_range_deg=[min(g["twoV_Z_deg"] for g in grid), max(g["twoV_Z_deg"] for g in grid)],
                                 im_eps_max_400nm=table[0]["im_eps_diag_max"])
        with open(os.path.join(A.outdir, f"dispersion_{s}.csv"), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["lambda_nm", "E_eV", "n_alpha", "n_beta", "n_gamma", "delta_n", "n_along_b", "b_axis_is",
                        "psi_deg", "twoV_Z_deg", "im_eps_diag_max", "eps_xx", "eps_yy", "eps_zz", "eps_yz", "eps_xz",
                        "eps_xy", "row"])
            # the 5-nm grid plus the key wavelengths 532 / 546 / 1064 nm (off the grid; row = "key")
            rows = sorted([(g, "grid_5nm") for g in grid] + [(row_at(lin, float(l)), "key") for l in KEY_NM
                                                              if float(l) not in GRID_NM], key=lambda x: x[0]["lam_nm"])
            for g, kind in rows:
                w.writerow([f"{g['lam_nm']:.0f}", f"{g['E_eV']:.6f}"] + [f"{x:.6f}" for x in g["n"]] +
                           [f"{g['dn']:.6f}", f"{g['n_b']:.6f}", g["b_axis_is"], f"{g['psi_deg']:.3f}",
                            f"{g['twoV_Z_deg']:.3f}", f"{g['im_eps_diag_max']:.3e}"] +
                           [f"{g['eps'][k]:.6f}" for k in ("xx", "yy", "zz", "yz", "xz", "xy")] + [kind])
        L.append(f"== {s} ({note}); recorded-JSON regression {worst:.1e}")
        L.append("   lambda   n_alpha  n_beta   n_gamma  Delta_n  n(b)    b=   psi(deg) 2V_Z(deg) Im_eps_max")
        for r in table:
            L.append(f"   {r['lam_nm']:6.0f}  {r['n'][0]:.4f}  {r['n'][1]:.4f}  {r['n'][2]:.4f}  {r['dn']:.4f}  "
                     f"{r['n_b']:.4f}  {r['b_axis_is'][:1]}   {r['psi_deg']:7.2f}  {r['twoV_Z_deg']:7.2f}  "
                     f"{r['im_eps_diag_max']:.1e}")
        S = out["systems"][s]
        L.append(f"   Delta n(546)/Delta n(1064) = {S['dn_ratio_546_over_1064']:.4f}; Delta n(400)/Delta n(2000) = "
                 f"{S['dn_ratio_400_over_2000']:.4f}; psi over 400-2000 nm {S['psi_range_deg'][0]:.2f}-"
                 f"{S['psi_range_deg'][1]:.2f} deg; 2V_Z {S['twoV_range_deg'][0]:.1f}-{S['twoV_range_deg'][1]:.1f} deg")
        L.append("   Sellmeier fits n^2 = A + B l^2/(l^2 - C) (l um, 400-2000 nm): " + "; ".join(
            f"{k} A {v['A']:.4f} B {v['B']:.4f} C {v['C_um2']:.5f} (max resid {v['max_abs_resid']:.1e})"
            for k, v in fits.items()))
        L.append("")
    # variants: Delta n and n at the table wavelengths 532/546/1064
    L.append("Scissor / band sensitivity of n and Delta n (same files, other optic runs): Delta n at 546 / 1064 nm")
    for s, label, root in VARIANTS:
        lin, md5s = load_lin(os.path.join(A.data, label), root)
        inp = oa.read_optic_input(os.path.join(A.data, label, root + ".in"))
        rows = {lam: row_at(lin, float(lam)) for lam in (532, 546, 1064)}
        prod = {r["lam_nm"]: r for r in out["systems"][s]["table"]}
        rec = dict(system=s, data=label, root=root, scissor_Ha=inp["scissor"], nband_sum=inp["nband_sum"],
                   linopt_md5=md5s, at={str(k): dict(n=v["n"], dn=v["dn"],
                                                     dn_rel_change_vs_production=v["dn"] / prod[k]["dn"] - 1)
                                        for k, v in rows.items()})
        out["variants"].append(rec)
        L.append(f"  {s} {root:<22} scissor {inp['scissor']:.7f} nbs {inp['nband_sum']:>5}: Delta n 546 "
                 f"{rows[546]['dn']:.5f} ({100 * rec['at']['546']['dn_rel_change_vs_production']:+.2f} %), 1064 "
                 f"{rows[1064]['dn']:.5f} ({100 * rec['at']['1064']['dn_rel_change_vs_production']:+.2f} %)")
    L.append("")
    L.append("Context (measured): SA_NO3 " + MEASURED["SA_NO3"])
    z = zernike_context()
    out["kdp_zernike_context"] = z
    L.append("Context (measured): KDP n_e - n_o (Zernike Sellmeier, " + z["via"] + "): " + "; ".join(
        f"{k} nm {v['n_e_minus_n_o']:+.5f} (n_o {v['n_o']:.5f}, n_e {v['n_e']:.5f})" for k, v in z["values"].items()))
    json.dump(out, open(os.path.join(A.outdir, "dispersion.json"), "w"), indent=1)
    open(os.path.join(A.outdir, "dispersion.txt"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
