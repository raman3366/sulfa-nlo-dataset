#!/usr/bin/env python3
"""Phase-matching (PM) tables at 1064 nm for every polar salt with production indices and d, KDP references
(lane 1b, 17 Nov 2026; existing optic outputs only; INFORMATION ONLY: the go/no-go criteria are not changed).

Generalises validation/optic1083/s18/san_phase_matched.py (SA_NO3 only) to any sample: its functions (biaxial
eigenmodes from the impermeability at w and 2w, d_eff with unit E vectors, Fibonacci-sphere and meridian locus
integrals, summary() and ratio()) are imported unchanged from that file; the SA_NO3 and KDP reference numbers must
reproduce san_phase_matched.json (checked, stop on failure). Added here:
  1. Principal-plane PM table. Principal axes X, Y, Z of Re eps(1064 nm), n_X < n_Y < n_Z (Z = X cross Y); angles in
     the Dmitriev convention: theta from Z, phi from X toward Y. Planes XY (theta = 90, phi varies), XZ (phi = 0, theta
     from Z toward X), YZ (phi = 90, theta from Z toward Y). Every root in [0, 180) deg along the plane (directions
     related by the indicatrix mirror are listed separately: |d_eff| can differ in a polar crystal). Roots by a
     0.005-deg scan and 48 bisections on f_I = n_f(2w) - n_s(w) (type I, s + s -> f) and f_II = n_f(2w) -
     [n_s(w) + n_f(w)]/2 (type II, s + f -> f).
  2. Walk-off rho of each wave = angle between its E and D vectors (= angle between Poynting vector and k), at every
     principal-plane root and at the direction of max |d_eff| on each locus.
  3. PM cutoff: the shortest fundamental wavelength with type I (II) PM, from the full linopt Re eps(omega): bisection
     (1 nm) on min over the sphere of f (50,000 Fibonacci directions, then a local Nelder-Mead refinement of the 8
     lowest). Absorption limit: fundamental wavelength at which the largest Im eps_ii(2w) (IPA + scissor; no excitons)
     reaches 0.1. KDP_exp uses the Zernike Sellmeier (no absorption data).
  4. Non-PM context: <d_par^2> powder ratio to KDP_a (scripts/optics_tools.py powder(), Re d, as
     validation/optic1083/s18/san_powder_benchmark.py; SA_NO3 must reproduce its 1064-nm value).
d tensors are Re d (Voigt, pm/V) of the (R+AR)/2 route at 1064 nm from the optic_analysis JSONs; Im d enters only the
"with Im" variants of san_phase_matched. Each tensor stays in its own calculation frame (stated); the PM directions are
given as unit vectors s in that frame and as (theta, phi) in its own 1064-nm principal axes.

Samples: production runs (SA_NO3 nband_sum 924; SA_H2PO4 1012 (its 506 -> 1012 band check runs on msi, M4);
SA_ClO4 1012, whose band check FAILED: max|d|(1064) -33 % over 506 -> 1012, so its d_eff are shown with the 506 and
759 runs as the band range). Sensitivity: SA_NO3 scissor -/+0.3 eV and nband_sum 462. References as in
san_phase_matched: KDP_a_Fdd2 (as computed), KDP_a_42m (its -42m projection), KDP_exp (Zernike n, d36 = d14 = 0.39).
Ratios are LIKE-FOR-LIKE (project rule: SHG ratios to KDP from the same protocol): each sample is divided by the KDP_a
run of the same protocol. For the SA_NO3 scissor -/+0.3 eV runs that is KDP_a optic_hse_minus300meV / plus300meV
(the same NC scissor -/+0.3 eV; KDP_a_Fdd2_<v> as computed and KDP_a_42m_<v> its -42m projection); their non-PM ratios
must reproduce validation/optic1083/s18/san_powder_benchmark_<v>_vs_KDP_a_<v>.json (stop on failure). The
SAMPLE-ONLY variants (the sample's scissor shifted, production KDP_a kept; must reproduce
san_powder_benchmark_<v>.json) are kept in separate, explicitly labelled fields/columns. The band variants (SA_NO3
nband_sum 462, SA_ClO4 506/759) have no matched KDP_a run: their ratios are against production KDP_a and are labelled
sample-only. KDP_exp is experimental (no scissor): ratios of a scissor-shifted sample to it are sample-only by nature.
KDP_exp PM limits beyond 1500 nm lie outside the Zernike 1964 Sellmeier fit range (0.2-1.5 um) and are flagged as
extrapolated.

usage (msi py env, repo mirror root as cwd):
  python -I analysis/quality_2026-11-17/pm_tables.py --data /data/runs/quality_2026-11-17/data \
      --out-json analysis/quality_2026-11-17/pm_tables.json --out-txt analysis/quality_2026-11-17/pm_tables.txt \
      --out-csv analysis/quality_2026-11-17/pm_principal_planes.csv
"""
import argparse
import csv
import glob
import hashlib
import importlib.util
import json
import math
import os
import platform
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import optic_analysis as oa  # noqa: E402
from optics_tools import powder, tensor  # noqa: E402

SPM_PATH = os.path.join(REPO, "validation", "optic1083", "s18", "san_phase_matched.py")
_spec = importlib.util.spec_from_file_location("san_phase_matched", SPM_PATH)
spm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(spm)

S3 = "results/stage3"
SAMPLES = {  # name: (system, analysis JSON, data label, optic root, role)
    "SA_NO3": ("SA_NO3", f"{S3}/SA_NO3/production_ar1083/optic_hse_analysis.json", "SA_NO3/production_ar1083",
               "optic_hse", "production"),
    "SA_H2PO4": ("SA_H2PO4", f"{S3}/SA_H2PO4/production_ar1083/optic_hse_analysis.json", "SA_H2PO4/production_ar1083",
                 "optic_hse", "production (band check pending)"),
    "SA_ClO4": ("SA_ClO4", f"{S3}/SA_ClO4/production_ar1083/optic_hse_analysis.json", "SA_ClO4/production_ar1083",
                "optic_hse", "nband_sum 1012; band check FAILED (-33 %)"),
    "SA_NO3_minus300meV": ("SA_NO3", f"{S3}/SA_NO3/production_ar1083/optic_hse_minus300meV_analysis.json",
                           "SA_NO3/production_ar1083", "optic_hse_minus300meV", "sensitivity: scissor -0.3 eV"),
    "SA_NO3_plus300meV": ("SA_NO3", f"{S3}/SA_NO3/production_ar1083/optic_hse_plus300meV_analysis.json",
                          "SA_NO3/production_ar1083", "optic_hse_plus300meV", "sensitivity: scissor +0.3 eV"),
    "SA_NO3_nbs462": ("SA_NO3", f"{S3}/SA_NO3/production_ar1083/optic_hse_nbs462_analysis.json",
                      "SA_NO3/production_ar1083", "optic_hse_nbs462", "sensitivity: nband_sum 462"),
    "SA_ClO4_nbs506": ("SA_ClO4", f"{S3}/SA_ClO4/production_ar1083/optic_hse_nbs506_analysis.json",
                       "SA_ClO4/nbscan_ar1083", "optic_hse_nbs506", "band range: nband_sum 506"),
    "SA_ClO4_nbs759": ("SA_ClO4", f"{S3}/SA_ClO4/production_ar1083/optic_hse_nbs759_analysis.json",
                       "SA_ClO4/nbscan_ar1083", "optic_hse_nbs759", "band range: nband_sum 759"),
}
KDP_JSON = f"{S3}/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json"
KDP_DATA = ("KDP_a_Fdd2/production_ar1083", "optic_hse")
# matched KDP_a references (same protocol as the sample) for the samples that have one; tag -> (JSON, optic root, role)
KDP_REFS = {"": (KDP_JSON, "optic_hse", "production (NC scissor)"),
            "_minus300meV": (f"{S3}/KDP_a_Fdd2/production_ar1083/optic_hse_minus300meV_analysis.json",
                             "optic_hse_minus300meV", "NC scissor -0.3 eV (matched reference)"),
            "_plus300meV": (f"{S3}/KDP_a_Fdd2/production_ar1083/optic_hse_plus300meV_analysis.json",
                            "optic_hse_plus300meV", "NC scissor +0.3 eV (matched reference)")}
MATCH = {"SA_NO3_minus300meV": "_minus300meV", "SA_NO3_plus300meV": "_plus300meV"}   # sample -> KDP_REFS tag
BASIS = {"SA_NO3": "like-for-like (production vs production KDP_a, NC scissor each)",
         "SA_H2PO4": "like-for-like (production vs production KDP_a, NC scissor each)",
         "SA_ClO4": "like-for-like protocol (production vs production KDP_a); SA_ClO4 bands not converged",
         "SA_NO3_minus300meV": "like-for-like (both scissor -0.3 eV: vs KDP_a optic_hse_minus300meV)",
         "SA_NO3_plus300meV": "like-for-like (both scissor +0.3 eV: vs KDP_a optic_hse_plus300meV)",
         "SA_NO3_nbs462": "SAMPLE-ONLY (nband_sum 462 vs production KDP_a; no matched KDP_a band run)",
         "SA_ClO4_nbs506": "SAMPLE-ONLY (nband_sum 506 vs production KDP_a; no matched KDP_a band run)",
         "SA_ClO4_nbs759": "SAMPLE-ONLY (nband_sum 759 vs production KDP_a; no matched KDP_a band run)"}
NONPM_REF = {  # recorded non-PM ratios at 1064 nm the script must reproduce: (sample, basis) -> benchmark JSON
    ("SA_NO3", "like"): "validation/optic1083/s18/san_powder_benchmark.json",
    ("SA_NO3_minus300meV", "like"): "validation/optic1083/s18/san_powder_benchmark_minus300meV_vs_KDP_a_minus300meV.json",
    ("SA_NO3_plus300meV", "like"): "validation/optic1083/s18/san_powder_benchmark_plus300meV_vs_KDP_a_plus300meV.json",
    ("SA_NO3_minus300meV", "sample_only"): "validation/optic1083/s18/san_powder_benchmark_minus300meV.json",
    ("SA_NO3_plus300meV", "sample_only"): "validation/optic1083/s18/san_powder_benchmark_plus300meV.json"}
ZERNIKE_FIT_MAX_NM = 1500.0   # Zernike 1964 KDP Sellmeier fit range 0.2-1.5 um
FRAMES = {"SA_NO3": "calculation frame x || a, y || b, z = x cross y (Cc, point group m)",
          "SA_H2PO4": "calculation frame x || a, y || b, z = x cross y (Pc, point group m)",
          "SA_ClO4": "calculation frame x || a, y || b, z = x cross y (P2_1, point group 2)"}
IM_ABS = 0.1
PLANES = {"XY": ("X", "Y", "theta 90, phi from X toward Y"), "XZ": ("Z", "X", "phi 0, theta from Z toward X"),
          "YZ": ("Z", "Y", "phi 90, theta from Z toward Y")}


def stop(msg):
    sys.exit(f"[pm_tables] STOP: {msg}")


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def load(path, system):
    r = json.load(open(path))["results"][0]
    c = r["chi2"]
    if r["system"]["name"] != system or c["route"] != "(R+AR)/2" or c["chi_scale"] != 0.5:
        stop(f"{path}: not the {system} (R+AR)/2 analysis")
    L = r["linear"]["at"]
    if abs(L["532"]["E_eV"] - 2 * L["1064"]["E_eV"]) > 1e-6 or abs(c["at"]["1064"]["E_eV"] - L["1064"]["E_eV"]) > 1e-6:
        stop(f"{path}: 532/1064 energies not w/2w")
    return r


def axes(cr):
    return {"X": cr["X"], "Y": cr["Y"], "Z": cr["Z"]}


def angles(cr, s):
    """(theta from Z, phi from X toward Y) in the 1064-nm principal frame of the crystal, degrees"""
    x, y, z = float(s @ cr["X"]), float(s @ cr["Y"]), float(s @ cr["Z"])
    ph = math.degrees(math.atan2(y, x)) % 360.0
    if ph > 360.0 - 1e-6:
        ph = 0.0
    return math.degrees(math.acos(max(-1.0, min(1.0, z)))), ph


def wave_info(cr, s, t):
    """n, d_eff (E vectors; Re and Im) and walk-off of every wave for one direction s (3,) and PM type t"""
    S = s[None, :]
    nf1, ns1, Ef1, Es1 = spm.modes(cr["eta1"], S, True)
    _, _, Df1, Ds1 = spm.modes(cr["eta1"], S, False)
    nf2, ns2, Ef2, Es2 = spm.modes(cr["eta2"], S, True)
    _, _, Df2, Ds2 = spm.modes(cr["eta2"], S, False)

    def rho(E, D):
        return math.degrees(math.acos(min(1.0, abs(float(E[0] @ D[0])))))
    if t == "I":
        f = float(nf2[0] - ns1[0])
        d = float(spm.contract(cr["d"], Ef2, Es1, Es1)[0])
        di = float(spm.contract(cr["d_im"], Ef2, Es1, Es1)[0])
        waves = dict(w_slow=dict(n=float(ns1[0]), rho_deg=rho(Es1, Ds1), E=Es1[0].round(5).tolist()),
                     SH_fast=dict(n=float(nf2[0]), rho_deg=rho(Ef2, Df2), E=Ef2[0].round(5).tolist()))
    else:
        f = float(nf2[0] - 0.5 * (ns1[0] + nf1[0]))
        d = float(spm.contract(cr["d"], Ef2, Es1, Ef1)[0])
        di = float(spm.contract(cr["d_im"], Ef2, Es1, Ef1)[0])
        waves = dict(w_slow=dict(n=float(ns1[0]), rho_deg=rho(Es1, Ds1), E=Es1[0].round(5).tolist()),
                     w_fast=dict(n=float(nf1[0]), rho_deg=rho(Ef1, Df1), E=Ef1[0].round(5).tolist()),
                     SH_fast=dict(n=float(nf2[0]), rho_deg=rho(Ef2, Df2), E=Ef2[0].round(5).tolist()))
    th, ph = angles(cr, s)
    return dict(theta_deg=th, phi_deg=ph, s_calc_frame=[round(float(x), 5) for x in s],
                angle_to_frame_z_deg=math.degrees(math.acos(min(1.0, abs(float(s[2]))))), f=f, d_eff=d, d_eff_im=di,
                abs_d_eff=abs(d), waves=waves, rho_max_deg=max(w["rho_deg"] for w in waves.values()))


def principal_planes(cr, nstep=36000, iters=48):
    ax = axes(cr)
    out = []
    al = np.linspace(0.0, math.pi, nstep, endpoint=False)
    for pname, (a, b, conv) in PLANES.items():
        A, B = ax[a], ax[b]

        def s_of(alpha):
            alpha = np.atleast_1d(alpha)
            v = np.cos(alpha)[:, None] * A[None, :] + np.sin(alpha)[:, None] * B[None, :]
            return v / np.linalg.norm(v, axis=1)[:, None]
        ev = spm.evaluate(cr, s_of(al), True)
        for t in ("I", "II"):
            F = ev[t]["f"]
            idx = np.nonzero(np.sign(F) * np.sign(np.roll(F, -1)) < 0)[0]
            for k in idx:
                lo, hi = al[k], (al[k + 1] if k + 1 < nstep else math.pi)
                flo = F[k]
                for _ in range(iters):
                    mid = 0.5 * (lo + hi)
                    fm = spm.evaluate(cr, s_of(mid), True)[t]["f"][0]
                    if np.sign(fm) == np.sign(flo):
                        lo, flo = mid, fm
                    else:
                        hi = mid
                r = 0.5 * (lo + hi) % math.pi
                info = wave_info(cr, s_of(r)[0], t)
                info.update(plane=pname, convention=conv, angle_in_plane_deg=math.degrees(r), type=t)
                out.append(info)
    return out


def eps_from_lin(lin, e0, part="re"):
    M = np.zeros((3, 3))
    for (i, j), L in lin.items():
        M[i, j] = M[j, i] = np.interp(e0, L["E"], L[part])
    return M


def fmin_over_sphere(eta1, eta2, t, pts):
    cr = dict(eta1=eta1, eta2=eta2, d=np.zeros((3, 3, 3)), d_im=np.zeros((3, 3, 3)))

    def f(s):
        return spm.evaluate(cr, s, True)[t]["f"]
    F = f(pts)
    best = np.argsort(F)[:8]
    from scipy.optimize import minimize

    def g(x):
        th, ph = x
        s = np.array([[math.sin(th) * math.cos(ph), math.sin(th) * math.sin(ph), math.cos(th)]])
        return float(f(s)[0])
    vals = [float(F.min())]
    for k in best:
        s = pts[k]
        x0 = [math.acos(max(-1, min(1, s[2]))), math.atan2(s[1], s[0])]
        r = minimize(g, x0, method="Nelder-Mead", options=dict(xatol=1e-7, fatol=1e-10, maxiter=400))
        vals.append(float(r.fun))
    return min(vals), float(F.max())


def pm_cutoff(eps_of, im_of, label, lo_nm=300.0, hi_nm=2000.0, step_nm=25.0):
    """fundamental-wavelength range of type I / II PM, searched only where the SH is transparent: min over the sphere of
    f on a 25-nm grid from the absorption limit (or lo_nm) to hi_nm, every sign change refined by bisection to 0.5 nm;
    the interval containing 1064 nm gives the short (and long) PM limits; plus the IPA absorption limit"""
    pts = spm.fibonacci(30000, 0, 30000)
    out = {}
    lo = lo_nm
    if im_of is not None:
        lam_abs = None
        for lam in np.arange(hi_nm, lo_nm - 1e-9, -1.0):
            if im_of(lam / 2.0) >= IM_ABS:
                lam_abs = float(lam)
                break
        out["absorption_limit"] = dict(fundamental_nm=lam_abs, SH_nm=(lam_abs / 2.0 if lam_abs else None),
                                       criterion=f"max Im eps_ii(2w) >= {IM_ABS} (IPA + scissor, no excitons)")
        if lam_abs:
            lo = lam_abs + 1.0
    for t in ("I", "II"):
        def fm(lam):
            e1, e2 = eps_of(lam), eps_of(lam / 2.0)
            if (np.linalg.eigvalsh(e1) <= 0).any() or (np.linalg.eigvalsh(e2) <= 0).any():
                return math.inf
            v = fmin_over_sphere(np.linalg.inv(e1), np.linalg.inv(e2), t, pts)[0]
            return v if np.isfinite(v) else math.inf
        grid = sorted(set(np.round(np.arange(lo, hi_nm + 1e-9, step_nm), 3).tolist()) | {hi_nm, 1064.0})
        vals = [fm(l) for l in grid]
        edges = []
        for k in range(len(grid) - 1):
            if (vals[k] < 0) != (vals[k + 1] < 0):
                a, b, fa = grid[k], grid[k + 1], vals[k]
                while b - a > 0.5:
                    m = 0.5 * (a + b)
                    if (fm(m) < 0) == (fa < 0):
                        a = m
                    else:
                        b = m
                edges.append(round(0.5 * (a + b), 1))
        # PM intervals (f_min < 0) bounded by the edges and the scan ends
        bounds = [grid[0]] + edges + [grid[-1]]
        inside = [vals[0] < 0]
        for _ in edges:
            inside.append(not inside[-1])
        intervals = [[bounds[k], bounds[k + 1]] for k in range(len(bounds) - 1) if inside[k]]
        rec = dict(pm_intervals_nm=intervals, f_min_at_1064=vals[grid.index(1064.0)],
                   scan=dict(lo_nm=grid[0], hi_nm=grid[-1], step_nm=step_nm))
        cont = [iv for iv in intervals if iv[0] <= 1064.0 <= iv[1]]
        if not cont:
            rec.update(note=f"no type {t} PM at 1064 nm")
        else:
            a, b = cont[0]
            short_lim = "absorption" if (a == grid[0] and lo > lo_nm) else ("scan range" if a == grid[0] else "index")
            long_lim = "scan range" if b == grid[-1] else "index"
            rec.update(lambda_short_nm=a, SH_short_nm=round(a / 2.0, 1), short_limited_by=short_lim,
                       lambda_long_nm=b, long_limited_by=long_lim)
        out[t] = rec
    return out


def lin_funcs(ddir, root):
    files = sorted(glob.glob(os.path.join(ddir, f"{glob.escape(root)}_[0-9][0-9][0-9][0-9]_[0-9][0-9][0-9][0-9]-linopt.out")))
    lin = {}
    for f in files:
        L = oa.read_linopt(f)
        lin[tuple(sorted(L["comp"]))] = L
    if sorted(lin) != sorted(oa.COMP2):
        stop(f"{ddir}/{root}: six linopt components expected")

    def eps_of(lam):
        return eps_from_lin(lin, oa.ev(lam))

    def im_of(lam):
        return float(np.max(np.abs(np.diag(eps_from_lin(lin, oa.ev(lam), "im")))))
    return eps_of, im_of, {os.path.basename(f): md5(f) for f in files}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--out-txt", required=True)
    ap.add_argument("--out-csv", required=True)
    ap.add_argument("--nfib", type=int, default=2000000)
    ap.add_argument("--chunk", type=int, default=100000)
    ap.add_argument("--nphi", type=int, default=2880)
    A = ap.parse_args()
    t0 = time.time()
    st = spm.selftest(min(A.nfib, 1000000), A.chunk)
    if not st["ok"]:
        stop("san_phase_matched self-test failed")
    kref = {}
    for tag, (js, root, role) in KDP_REFS.items():
        Kt = load(os.path.join(REPO, js), "KDP_a_Fdd2")
        kref[tag] = dict(K=Kt, KL=Kt["linear"]["at"], dK=Kt["chi2"]["at"]["1064"]["d_pm_V"],
                         kt=Kt["chi2"]["at"]["1064"]["kdp"], json=js, root=root, role=role)
    no1, ne1 = spm.zernike(1.064)
    no2, ne2 = spm.zernike(0.532)

    def uni(e):
        o = 0.5 * (e[0, 0] + e[1, 1])
        return np.diag([o, o, e[2, 2]])
    crs, meta = {}, {}
    for name, (system, js, label, root, role) in SAMPLES.items():
        r = load(os.path.join(REPO, js), system)
        Lr = r["linear"]["at"]
        d = r["chi2"]["at"]["1064"]["d_pm_V"]
        crs[name] = spm.crystal(name, spm.eps_matrix(Lr["1064"]["re_eps"]), spm.eps_matrix(Lr["532"]["re_eps"]),
                                spm.d_from_voigt({k: v[0] for k, v in d.items()}),
                                spm.d_from_voigt({k: v[1] for k, v in d.items()}), frame=FRAMES[system],
                                note=f"{role}: scissor {r['optic_parameters']['scissor']} Ha, nband_sum "
                                     f"{r['optic_parameters']['nband_sum']}")
        meta[name] = dict(system=system, json=js, json_md5=md5(os.path.join(REPO, js)), data=label, root=root, role=role,
                          scissor_Ha=r["optic_parameters"]["scissor"], nband_sum=r["optic_parameters"]["nband_sum"],
                          max_abs_d_1064=r["chi2"]["at"]["1064"]["max_abs_d_pm_V"],
                          d_re_1064={k: v[0] for k, v in d.items() if v[0] != 0.0})
    for tag, kr in kref.items():
        epsK1, epsK2 = spm.eps_matrix(kr["KL"]["1064"]["re_eps"]), spm.eps_matrix(kr["KL"]["532"]["re_eps"])
        kt, dKt = kr["kt"], kr["dK"]
        d42 = spm.d_from_voigt({"d14": kt["d14_t"][0], "d25": kt["d25_t"][0], "d36": kt["d36_t"][0]})
        d42i = spm.d_from_voigt({"d14": kt["d14_t"][1], "d25": kt["d25_t"][1], "d36": kt["d36_t"][1]})
        extra = (f"; {kr['role']}: {kr['root']}, scissor {kr['K']['optic_parameters']['scissor']} Ha, nband_sum "
                 f"{kr['K']['optic_parameters']['nband_sum']}") if tag else ""
        crs[f"KDP_a_Fdd2{tag}"] = spm.crystal(f"KDP_a_Fdd2{tag}", epsK1, epsK2,
                                              spm.d_from_voigt({k: v[0] for k, v in dKt.items()}),
                                              spm.d_from_voigt({k: v[1] for k, v in dKt.items()}),
                                              frame="Fdd2 calculation frame x || a_o, y || b_o, z || c",
                                              note="as computed: mm2, biaxial n, full d incl. ordering components" + extra)
        crs[f"KDP_a_42m{tag}"] = spm.crystal(f"KDP_a_42m{tag}", uni(epsK1), uni(epsK2), d42, d42i,
                                             frame="KDP tetragonal frame x_t || a_t, y_t || b_t, z || c",
                                             note="KDP_a projected on -42m: eps_o = (eps_xx+eps_yy)/2, eps_e = eps_zz; "
                                                  "d36_t, d14_t = d25_t only" + extra)
        for nm in (f"KDP_a_Fdd2{tag}", f"KDP_a_42m{tag}"):
            meta[nm] = dict(system="KDP_a_Fdd2", json=kr["json"], json_md5=md5(os.path.join(REPO, kr["json"])),
                            data=KDP_DATA[0], root=kr["root"], role="reference: " + kr["role"],
                            scissor_Ha=kr["K"]["optic_parameters"]["scissor"],
                            nband_sum=kr["K"]["optic_parameters"]["nband_sum"])
    crs["KDP_exp"] = spm.crystal("KDP_exp", np.diag([no1 ** 2, no1 ** 2, ne1 ** 2]),
                                 np.diag([no2 ** 2, no2 ** 2, ne2 ** 2]),
                                 spm.d_from_voigt({"d14": spm.KDP_D36_EXP, "d25": spm.KDP_D36_EXP,
                                                   "d36": spm.KDP_D36_EXP}),
                                 frame="KDP tetragonal frame", note="experimental: d36 = d14 = 0.39 pm/V (Shoji 1997), "
                                                                    "Zernike n")
    res = {}
    for name, cr in crs.items():
        fib = spm.fib_integrals(cr, A.nfib, A.chunk, use_E=True)
        fibD = spm.fib_integrals(cr, A.nfib // 4, A.chunk, use_E=False)
        mer = spm.meridian(cr, nphi=A.nphi, use_E=True)
        S = spm.summary(cr, fib, mer, fibD)
        S["principal_planes"] = principal_planes(cr)
        S["X_Y_Z_axes_calc_frame"] = {k: [round(float(x), 5) for x in v] for k, v in axes(cr).items()}
        for t in ("I", "II"):
            mx = S[t]["max_abs_d"]
            if mx:
                s = spm.s_of(cr, np.array([math.radians(mx["theta_deg"])]), np.array([math.radians(mx["phi_deg"])]))[0]
                S[t]["max_abs_d_waves"] = wave_info(cr, s, t)
        res[name] = S
        print(f"{name}: done ({time.time() - t0:.0f} s)", flush=True)
    # regression against san_phase_matched.json (same functions, inputs and numerics)
    ref = json.load(open(os.path.join(REPO, "validation", "optic1083", "s18", "san_phase_matched.json")))
    reg = {}
    for name in ("SA_NO3", "KDP_a_Fdd2", "KDP_a_42m", "KDP_exp"):
        a, b = res[name], ref["crystals"][name]
        devs = [abs(a["S_PM"] / b["S_PM"] - 1)] + [abs(a[t]["J"] / b[t]["J"] - 1) for t in ("I", "II")] + \
               [abs(a[t]["max_abs_d"]["value"] / b[t]["max_abs_d"]["value"] - 1) for t in ("I", "II")]
        reg[name] = max(devs)
    if max(reg.values()) > 1e-9:
        stop(f"regression vs san_phase_matched.json failed: {reg}")
    # ratios (information only), as san_phase_matched.ratio: like-for-like against the matched KDP_a reference;
    # sample-only variants (vs production KDP_a) kept separately and labelled
    ratios = {}

    def pair(s, k):
        r = spm.ratio(res[s], res[k])
        ratios[f"{s}/{k}"] = {kk: r[kk] for kk in ("total", "type_I", "type_II", "total_meridian",
                                                   "total_D_vectors", "total_with_Im", "total_x_fresnel",
                                                   "factors_type_I", "factors_type_II", "type_I_share")}
    ratio_table = {}
    for s in SAMPLES:
        tag = MATCH.get(s, "")
        rF, r42 = f"KDP_a_Fdd2{tag}", f"KDP_a_42m{tag}"
        for k in (rF, r42, "KDP_exp"):
            pair(s, k)
        like = BASIS[s].startswith("like-for-like")
        rec = dict(basis=BASIS[s], reference_Fdd2=rF, reference_42m=r42,
                   reference_desc=f"KDP_a_Fdd2 {kref[tag]['root']} (scissor {kref[tag]['K']['optic_parameters']['scissor']}"
                                  f" Ha, {kref[tag]['role']})",
                   vs_KDP_a_Fdd2=ratios[f"{s}/{rF}"]["total"], vs_KDP_a_42m=ratios[f"{s}/{r42}"]["total"],
                   vs_KDP_exp=ratios[f"{s}/KDP_exp"]["total"],
                   vs_KDP_exp_label=("experimental KDP reference" if like and not tag else
                                     "SAMPLE-ONLY (experimental KDP has no scissor/band setting; only the sample changed)"),
                   sample_only_vs_production=None)
        if tag:
            for k in ("KDP_a_Fdd2", "KDP_a_42m"):
                pair(s, k)
            rec["sample_only_vs_production"] = dict(
                label="vs production KDP_a (sample-only scissor shift; NOT like-for-like)",
                vs_KDP_a_Fdd2=ratios[f"{s}/KDP_a_Fdd2"]["total"], vs_KDP_a_42m=ratios[f"{s}/KDP_a_42m"]["total"])
        ratio_table[s] = rec
    # non-PM powder context (optics_tools.powder, Re d): like-for-like vs the matched KDP_a; regressions against the
    # recorded san_powder_benchmark*.json values (like-for-like and sample-only)
    pk = {tag: powder(spm.d_from_voigt({k: v[0] for k, v in kr["dK"].items()}))[0] for tag, kr in kref.items()}
    nonpm = {}
    for s, (system, js, *_r) in SAMPLES.items():
        r = load(os.path.join(REPO, js), system)
        dd = tensor([f"{k}={v[0]!r}" for k, v in sorted(r["chi2"]["at"]["1064"]["d_pm_V"].items()) if v[0] != 0.0])
        p, _ = powder(dd)
        tag = MATCH.get(s, "")
        nonpm[s] = dict(d_par2=p, reference=f"KDP_a_Fdd2{tag}", KDP_a_d_par2=pk[tag], basis=BASIS[s],
                        ratio_to_KDP_a=p / pk[tag],
                        sample_only_ratio_vs_production_KDP_a=(p / pk[""] if tag else None))
    nonpm_reg = {}
    for (s, b), f in NONPM_REF.items():
        recd = json.load(open(os.path.join(REPO, f)))["points"]["1064"]["powder_ratio"]
        val = nonpm[s]["ratio_to_KDP_a"] if b == "like" else nonpm[s]["sample_only_ratio_vs_production_KDP_a"]
        nonpm_reg[f"{s} ({'like-for-like' if b == 'like' else 'sample-only'})"] = dict(
            file=f, file_md5=md5(os.path.join(REPO, f)), recorded=recd, computed=val, rel_dev=abs(val / recd - 1))
    nonpm_dev = max(v["rel_dev"] for v in nonpm_reg.values())
    if nonpm_dev > 1e-9:
        stop(f"non-PM ratios differ from the recorded san_powder_benchmark*.json values: {nonpm_reg}")
    # PM cutoff wavelengths
    cut = {}
    for name in ("SA_NO3", "SA_H2PO4", "SA_ClO4"):
        _, _, label, root, _ = SAMPLES[name]
        eps_of, im_of, lm = lin_funcs(os.path.join(A.data, label), root)
        cut[name] = pm_cutoff(eps_of, im_of, name)
        cut[name]["linopt_md5"] = lm
    eps_of, im_of, lm = lin_funcs(os.path.join(A.data, KDP_DATA[0]), KDP_DATA[1])
    cut["KDP_a_Fdd2"] = pm_cutoff(eps_of, im_of, "KDP_a_Fdd2")
    cut["KDP_a_Fdd2"]["linopt_md5"] = lm
    cut["KDP_a_42m"] = pm_cutoff(lambda lam: uni(eps_of(lam)), im_of, "KDP_a_42m")

    def eps_z(lam):
        no, ne = spm.zernike(lam / 1000.0)
        return np.diag([no ** 2, no ** 2, ne ** 2])
    cut["KDP_exp"] = pm_cutoff(eps_z, None, "KDP_exp", lo_nm=400.0)
    for t in ("I", "II"):
        c = cut["KDP_exp"][t]
        if (c.get("lambda_long_nm") or 0) > ZERNIKE_FIT_MAX_NM:
            c["long_note"] = (f"extrapolated: {c['lambda_long_nm']} nm lies beyond the Zernike 1964 Sellmeier fit range "
                              f"(0.2-1.5 um)")
    print(f"cutoffs done ({time.time() - t0:.0f} s)", flush=True)

    out = dict(script="analysis/quality_2026-11-17/pm_tables.py", script_md5=md5(os.path.abspath(__file__)),
               san_phase_matched=dict(path=os.path.relpath(SPM_PATH, REPO), md5=md5(SPM_PATH)),
               status="information only (PLAN 6.6 criterion unchanged)", method=__doc__.split("usage")[0].strip(),
               numerics=dict(nfib=A.nfib, nphi=A.nphi, host=platform.node(), python=sys.version.split()[0],
                             numpy=np.__version__, runtime_s=round(time.time() - t0, 1)),
               selftest=st, regression_vs_san_phase_matched=reg, nonpm_regression_vs_san_powder_benchmark=nonpm_dev,
               nonpm_regressions=nonpm_reg,
               ratio_note=("ratio_table: like-for-like ratios (sample / KDP_a run of the same protocol; the SA_NO3 "
                           "scissor -/+0.3 eV runs vs KDP_a optic_hse_minus300meV / plus300meV); 'sample_only_vs_"
                           "production' = the same samples vs production KDP_a (sample-only scissor shift, NOT "
                           "like-for-like); band variants are sample-only (no matched KDP_a run); 'ratios' holds every "
                           "computed pair with its factors"),
               inputs=meta, crystals=res, ratio_table=ratio_table, ratios=ratios, nonpm_powder_1064=nonpm,
               pm_cutoff=cut)
    json.dump(out, open(A.out_json, "w"), indent=1, default=float)
    with open(A.out_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["crystal", "type", "plane", "convention", "theta_deg", "phi_deg", "abs_d_eff_pm_V", "d_eff_im",
                    "n_w_slow", "n_w_fast", "n_SH", "rho_w_slow_deg", "rho_w_fast_deg", "rho_SH_deg", "s_calc_frame",
                    "frame"])
        for name, S in res.items():
            for p in S["principal_planes"]:
                wv = p["waves"]
                w.writerow([name, p["type"], p["plane"], p["convention"], f"{p['theta_deg']:.3f}", f"{p['phi_deg']:.3f}",
                            f"{p['abs_d_eff']:.5f}", f"{p['d_eff_im']:.2e}", f"{wv['w_slow']['n']:.5f}",
                            f"{wv['w_fast']['n']:.5f}" if "w_fast" in wv else "", f"{wv['SH_fast']['n']:.5f}",
                            f"{wv['w_slow']['rho_deg']:.3f}",
                            f"{wv['w_fast']['rho_deg']:.3f}" if "w_fast" in wv else "",
                            f"{wv['SH_fast']['rho_deg']:.3f}", " ".join(f"{x:+.5f}" for x in p["s_calc_frame"]),
                            S["frame"]])
    with open(A.out_csv.replace("pm_principal_planes", "pm_summary"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["crystal", "role", "scissor_Ha", "nband_sum", "type", "pm_at_1064", "max_abs_d_eff_pm_V",
                    "theta_deg", "phi_deg", "rho_max_deg", "d_PM_rms_pm_V", "acceptance_A", "J", "S_PM",
                    "ratio_basis", "KDP_a_reference", "ratio_vs_KDP_a_Fdd2_ref", "ratio_vs_KDP_a_42m_ref",
                    "ratio_vs_KDP_exp", "ratio_vs_KDP_exp_label", "nonPM_ratio_vs_KDP_a_ref",
                    "SAMPLE_ONLY_ratio_vs_production_KDP_a_Fdd2", "SAMPLE_ONLY_ratio_vs_production_KDP_a_42m",
                    "SAMPLE_ONLY_nonPM_ratio_vs_production_KDP_a",
                    "pm_short_nm", "pm_short_limited_by", "pm_long_nm", "pm_long_note",
                    "absorption_limit_fundamental_nm", "frame"])
        for name, S in res.items():
            m = meta.get(name, {})
            rt = ratio_table.get(name)
            so = (rt or {}).get("sample_only_vs_production")
            for t in ("I", "II"):
                q = S[t]
                mw = q.get("max_abs_d_waves") or {}
                c = cut.get(name, {}).get(t, {})
                w.writerow([name, m.get("role", "reference"), m.get("scissor_Ha", ""), m.get("nband_sum", ""), t,
                            bool(q["pm"] and q["J"]),
                            f"{q['max_abs_d']['value']:.5f}" if q["max_abs_d"] else "",
                            f"{mw.get('theta_deg', float('nan')):.2f}", f"{mw.get('phi_deg', float('nan')):.2f}",
                            f"{mw.get('rho_max_deg', float('nan')):.3f}", f"{q['d_PM_rms']:.5f}", f"{q['A']:.4f}",
                            f"{q['J']:.5e}", f"{S['S_PM']:.5e}",
                            rt["basis"] if rt else "", rt["reference_desc"] if rt else "",
                            f"{rt['vs_KDP_a_Fdd2']:.4f}" if rt else "", f"{rt['vs_KDP_a_42m']:.4f}" if rt else "",
                            f"{rt['vs_KDP_exp']:.4f}" if rt else "", rt["vs_KDP_exp_label"] if rt else "",
                            f"{nonpm[name]['ratio_to_KDP_a']:.4f}" if name in nonpm else "",
                            f"{so['vs_KDP_a_Fdd2']:.4f}" if so else "", f"{so['vs_KDP_a_42m']:.4f}" if so else "",
                            (f"{nonpm[name]['sample_only_ratio_vs_production_KDP_a']:.4f}"
                             if so and name in nonpm else ""),
                            c.get("lambda_short_nm", ""), c.get("short_limited_by", ""), c.get("lambda_long_nm", ""),
                            c.get("long_note", ""),
                            (cut.get(name, {}).get("absorption_limit") or {}).get("fundamental_nm", ""), S["frame"]])
    # ------------- text
    L = ["Phase-matching tables at 1064 nm (lane 1b, 17 Nov 2026; INFORMATION ONLY, PLAN 6.6 criterion unchanged)",
         "IPA indices (no local fields) and d(1064) of the (R+AR)/2 production optic runs; biaxial eigenmodes at w and 2w "
         "(axis dispersion included); d_eff with unit E vectors (Roberts 1992); walk-off rho = angle(E, D) of each wave",
         f"angles: theta from Z, phi from X toward Y, in each crystal's own 1064-nm principal axes (n_X < n_Y < n_Z); "
         f"s = propagation unit vector in the stated calculation frame",
         f"self-test (san_phase_matched): KDP Zernike type I theta {st['theta_I_deg']:.2f} deg, type II "
         f"{st['theta_II_deg']:.2f} deg, J max dev {st['max_rel_dev']:.1e} PASS; regression vs san_phase_matched.json "
         f"max {max(reg.values()):.1e}; non-PM ratios vs the recorded san_powder_benchmark*.json values (SA_NO3 "
         f"production; -/+0.3 eV like-for-like and sample-only) max {nonpm_dev:.1e}",
         "ratios: LIKE-FOR-LIKE = sample / KDP_a run of the same protocol (SA_NO3 -/+0.3 eV vs KDP_a "
         "optic_hse_minus300meV / plus300meV); SAMPLE-ONLY = only the sample changed (vs production KDP_a), labelled "
         "where given",
         f"numerics: Fibonacci {A.nfib}, meridian nphi {A.nphi}; principal planes 0.005-deg scan + 48 bisections; "
         f"{out['numerics']['runtime_s']} s on {platform.node()}", ""]
    for name, S in res.items():
        L.append(f"== {name}: {S['note']}")
        L.append(f"   frame: {S['frame']}; n(1064) X/Y/Z {', '.join(f'{x:.4f}' for x in S['n_principal_1064'])}; "
                 f"n(532) {', '.join(f'{x:.4f}' for x in S['n_principal_532'])}; dn(1064) {S['delta_n_1064']:.4f}; "
                 f"2V_X {S['two_VX_deg_1064']:.1f} deg; axes X {S['X_Y_Z_axes_calc_frame']['X']} "
                 f"Y {S['X_Y_Z_axes_calc_frame']['Y']} Z {S['X_Y_Z_axes_calc_frame']['Z']}")
        for t in ("I", "II"):
            q = S[t]
            if not q["pm"] or not q["J"]:
                L.append(f"   type {t}: no phase matching at 1064 nm")
                continue
            mw = q.get("max_abs_d_waves")
            L.append(f"   type {t}: max|d_eff| on locus {q['max_abs_d']['value']:.4f} pm/V at theta {mw['theta_deg']:.1f}, "
                     f"phi {mw['phi_deg']:.1f} (s {mw['s_calc_frame']}; walk-off " + ", ".join(
                         f"{k} {v['rho_deg']:.2f}" for k, v in mw["waves"].items()) + " deg); locus d_PM rms "
                     f"{q['d_PM_rms']:.4f}, min|d_eff| {q['min_abs_d_on_locus']:.4f}; acceptance A {q['A']:.3f}; J "
                     f"{q['J']:.4e}")
            pp = [p for p in S["principal_planes"] if p["type"] == t]
            if name.startswith("KDP_") and pp:
                L.append(f"      angle of the PM directions from c (frame z): " + ", ".join(
                    sorted({f"{p['angle_to_frame_z_deg']:.2f}" for p in pp})) + " deg (Zernike KDP type I: "
                    f"{st['theta_I_deg']:.2f}, type II: {st['theta_II_deg']:.2f})")
            for p in pp:
                L.append(f"      {p['plane']}: theta {p['theta_deg']:6.2f} phi {p['phi_deg']:6.2f}  |d_eff| "
                         f"{p['abs_d_eff']:.4f} pm/V  walk-off " + ", ".join(
                             f"{k} {v['rho_deg']:.2f}" for k, v in p["waves"].items()) + " deg  n " + "/".join(
                             f"{v['n']:.4f}" for v in p["waves"].values()))
            if not pp:
                L.append("      no PM direction in the principal planes")
        L.append(f"   S_PM = 3/8 J_I + 1/2 J_II = {S['S_PM']:.4e}")
        if name in cut:
            c = cut[name]
            L.append("   PM range of the fundamental (interval containing 1064 nm): " + "; ".join(
                (f"type {t} {c[t]['lambda_short_nm']:.1f} nm ({c[t]['short_limited_by']}-limited; SH "
                 f"{c[t]['SH_short_nm']:.1f} nm) to {c[t]['lambda_long_nm']:.1f} nm ({c[t]['long_limited_by']}"
                 + (f"; {c[t]['long_note']}" if c[t].get("long_note") else "") + ")"
                 if c[t].get("lambda_short_nm") else f"type {t}: {c[t]['note']}") for t in ("I", "II"))
                     + (f"; absorption limit (max Im eps(2w) >= {IM_ABS}): fundamental "
                        f"{c['absorption_limit']['fundamental_nm']} nm" if "absorption_limit" in c else ""))
        L.append("")
    L.append("PM powder ratios S_PM(sample)/S_PM(KDP ref) (large-particle limit; information only) and non-PM "
             "<d_par^2> ratio to KDP_a (context); each line names its basis and KDP_a reference")
    for s in SAMPLES:
        rt = ratio_table[s]
        L.append(f"  {s:<20} [{rt['basis']}; ref {rt['reference_desc']}]")
        L.append(f"  {'':<20}   vs {rt['reference_Fdd2']} {rt['vs_KDP_a_Fdd2']:.3f}, vs {rt['reference_42m']} "
                 f"{rt['vs_KDP_a_42m']:.3f}, vs KDP_exp {rt['vs_KDP_exp']:.3f} ({rt['vs_KDP_exp_label']}); type-I "
                 f"share {ratios[s + '/' + rt['reference_Fdd2']]['type_I_share']['sample']:.2f}; non-PM <d_par^2> "
                 f"ratio {nonpm[s]['ratio_to_KDP_a']:.3f} (vs {nonpm[s]['reference']})")
        so = rt["sample_only_vs_production"]
        if so:
            L.append(f"  {'':<20}   SAMPLE-ONLY, {so['label']}: vs KDP_a_Fdd2 {so['vs_KDP_a_Fdd2']:.3f}, vs KDP_a_42m "
                     f"{so['vs_KDP_a_42m']:.3f}; non-PM {nonpm[s]['sample_only_ratio_vs_production_KDP_a']:.3f}")
    L.append("  non-PM regressions (1064 nm): " + "; ".join(
        f"{k} {v['computed']:.4f} = {os.path.basename(v['file'])} {v['recorded']:.4f}" for k, v in nonpm_reg.items()))
    open(A.out_txt, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
