#!/usr/bin/env python3
"""Term-resolved SHG chi(2) of the production optic runs, and a Kleinman diagnosis built on it (lane 1a, 17 Nov 2026).
Existing optic outputs only: no ABINIT run.

What the files hold (ABINIT 10.8.3, src/67_common/m_optic_tools.F90, nlinopt, do_antiresonant .FALSE. branch,
lines 1929-1937 of the msi build tree /data/build/abinit1083/abinit-10.8.3):
  <root>_ijk-ChiReDec.out / -ChiImDec.out  columns "Energy(eV) Chi(w) Eta(w) Sigma(w)", in 1e-7 esu:
      Chi   = inter2w + inter1w (+ their AR twins)   = chi_inter, the pure interband term
      Eta   = intra2w + intra1w (+ AR)               = chi_intra, intraband modulation of the interband polarisation
      Sigma = intra1wS (+ AR)                         = chi_mod,  modification of the intraband motion by interband
    (Sharma, Dewhurst & Ambrosch-Draxl, Phys. Rev. B 67, 165332 (2003), eqs. A4-A11; Hughes & Sipe, Phys. Rev. B
    53, 10751 (1996)); Chi + Eta + Sigma = ChiTotRe/Im column 2 (checked below for every row).
  <root>_ijk-ChiRe.out / -ChiIm.out  columns "Inter(2w) inter(1w) intra(2w) intra(1w)" (1e-7 esu): the 2w/1w
    resonance split; the last column holds intra1w + intra1wS.
Units and route: column values x 4 pi/0.3 = pm/V (optic_analysis.ESU_TO_PM_FACTOR, as ChiTotRe column 3); the SHG
route is read with optic_analysis.optic_route (input flag + optic log + OPTIC.nc): (R+AR)/2 -> chi_scale 0.5 on every
term, as on the total. Points: "static" = lowest omega of the grid (as optic_analysis chi2.static), "1064" = linear
interpolation at hbar omega = 1239.84198/1064 eV (optic_analysis.interp). d = chi/2 (Voigt).

Kleinman diagnosis (static point, Re part): for each Kleinman set of optic_analysis.KLEINMAN_SETS whose members are
all computed: member values per term; Delta_t = t(member k) - t(member 0); shares Delta_t / Delta_total (they sum to
1); per-term spread (max-min)/max|.| over the set. Whole-tensor measure: K(T) = mean of T over the 6 index
permutations; violation V = ||T - K(T)|| / ||T|| (Frobenius, 27 components); per-term share
<t - K(t), T - K(T)> / ||T - K(T)||^2 (sums to 1). Series: nband_sum (same scissor) and scissor (same nband_sum).
KDP_a also in the tetragonal frame (d_t = R R R d_o, R from system_info; d14_t vs d36_t is its -42m Kleinman pair).

Checks (the script stops on failure): term sum = ChiTot column 2 within 3e-6 of the largest term or total in that row;
energy grids identical; header component = file name; totals at static and 1064 nm = the recorded analysis JSON
chi_pm_V (results/stage3/...) within 1e-6 relative, for every run that has one.

usage (msi py env, repo mirror root as cwd):
  python -I analysis/quality_2026-11-17/shg_terms.py --data /data/runs/quality_2026-11-17/data \
      --out-json analysis/quality_2026-11-17/shg_terms.json --out-txt analysis/quality_2026-11-17/shg_terms.txt \
      --out-csv-prefix analysis/quality_2026-11-17/shg_terms
"""
import argparse
import csv
import glob
import hashlib
import itertools
import json
import os
import platform
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import optic_analysis as oa  # noqa: E402

ARCHIVE = {  # data label -> archive directory on the Pi (/root/sulfa-nlo-archive/...) and the original machine path
    "SA_NO3/production_ar1083": "skdt/s1/ar1083/SA_NO3/production_ar1083 (snlo-s1:/data/runs/ar1083/SA_NO3/production_ar1083)",
    "SA_H2PO4/production_ar1083": "msi/ar1083/SA_H2PO4/production_ar1083 (msi:/data/runs/ar1083/SA_H2PO4/production_ar1083)",
    "KDP_a_Fdd2/production_ar1083": "piserver/ar1083/KDP_a_Fdd2/production_ar1083 (piserver:/data/runs/ar1083/KDP_a_Fdd2/production_ar1083)",
    "KDP_a_Fdd2/expedge_ar1083": "piserver/ar1083/KDP_a_Fdd2/expedge_ar1083 (piserver:/data/runs/ar1083/KDP_a_Fdd2/expedge_ar1083)",
    "SA_ClO4/production_ar1083": "skdt/s1/ar1083/SA_ClO4/production_ar1083 (snlo-s1:/data/runs/ar1083/SA_ClO4/production_ar1083)",
    "SA_ClO4/nbscan_ar1083": "msi/ar1083/SA_ClO4/production_ar1083 (msi:/data/runs/ar1083/SA_ClO4/production_ar1083)",
}
RUNS = [  # (system, data label, optic root, recorded analysis JSON or None)
    ("SA_NO3", "SA_NO3/production_ar1083", "optic_hse", "results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json"),
    ("SA_NO3", "SA_NO3/production_ar1083", "optic_hse_nbs231", "results/stage3/SA_NO3/production_ar1083/optic_hse_nbs231_analysis.json"),
    ("SA_NO3", "SA_NO3/production_ar1083", "optic_hse_nbs462", "results/stage3/SA_NO3/production_ar1083/optic_hse_nbs462_analysis.json"),
    ("SA_NO3", "SA_NO3/production_ar1083", "optic_hse_nbs693", "results/stage3/SA_NO3/production_ar1083/optic_hse_nbs693_analysis.json"),
    ("SA_NO3", "SA_NO3/production_ar1083", "optic_pbe", "results/stage3/SA_NO3/production_ar1083/optic_pbe_analysis.json"),
    ("SA_NO3", "SA_NO3/production_ar1083", "optic_hse_minus300meV", "results/stage3/SA_NO3/production_ar1083/optic_hse_minus300meV_analysis.json"),
    ("SA_NO3", "SA_NO3/production_ar1083", "optic_hse_plus300meV", "results/stage3/SA_NO3/production_ar1083/optic_hse_plus300meV_analysis.json"),
    ("SA_H2PO4", "SA_H2PO4/production_ar1083", "optic_hse", "results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json"),
    ("SA_H2PO4", "SA_H2PO4/production_ar1083", "optic_pbe", "results/stage3/SA_H2PO4/production_ar1083/optic_pbe_analysis.json"),
    ("SA_ClO4", "SA_ClO4/nbscan_ar1083", "optic_hse_nbs253", "results/stage3/SA_ClO4/production_ar1083/optic_hse_nbs253_analysis.json"),
    ("SA_ClO4", "SA_ClO4/nbscan_ar1083", "optic_hse_nbs506", "results/stage3/SA_ClO4/production_ar1083/optic_hse_nbs506_analysis.json"),
    ("SA_ClO4", "SA_ClO4/nbscan_ar1083", "optic_hse_nbs759", "results/stage3/SA_ClO4/production_ar1083/optic_hse_nbs759_analysis.json"),
    ("SA_ClO4", "SA_ClO4/production_ar1083", "optic_hse", "results/stage3/SA_ClO4/production_ar1083/optic_hse_analysis.json"),
    ("KDP_a_Fdd2", "KDP_a_Fdd2/production_ar1083", "optic_pbe", None),
    ("KDP_a_Fdd2", "KDP_a_Fdd2/production_ar1083", "optic_hse_minus300meV", "results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_minus300meV_analysis.json"),
    ("KDP_a_Fdd2", "KDP_a_Fdd2/production_ar1083", "optic_hse", "results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json"),
    ("KDP_a_Fdd2", "KDP_a_Fdd2/production_ar1083", "optic_hse_plus300meV", "results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_plus300meV_analysis.json"),
    ("KDP_a_Fdd2", "KDP_a_Fdd2/expedge_ar1083", "optic_expedge", None),
]
PRODUCTION = {"SA_NO3": "optic_hse", "SA_H2PO4": "optic_hse", "SA_ClO4": "optic_hse", "KDP_a_Fdd2": "optic_hse"}
# Conclusion of the Kleinman diagnosis (lead's wording after the 17 Nov verification; the band-extrapolation numbers
# below are computed from the runs and checked against it: the script stops if they no longer support it)
CONCLUSION = ("V falls with nband_sum and is carried entirely by the intra/mod terms, which largely cancel; the interband "
              "term is Kleinman-symmetric and converged. Whether V vanishes at full band count is not established: the "
              "SA_NO3 series extrapolates to about 5–7 % (power-law/Aitken) unless it falls as 1/N.")
KLEINMAN_UNITS = "chi (not d) in pm/V, Re part, route (R+AR)/2 (chi_scale 0.5); d = chi/2"
TERMS = ("inter", "intra", "mod")
SPLIT = ("inter2w", "inter1w", "intra2w", "intra1w_S")
SUM_TOL = 3e-6
JSON_TOL = 1e-6


def stop(msg):
    sys.exit(f"[shg_terms] STOP: {msg}")


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def read_cols(path, ncol, header_key):
    head, rows = [], []
    with open(path) as f:
        for line in f:
            if line.lstrip().startswith("#"):
                head.append(line.rstrip("\n"))
            elif line.strip():
                rows.append([float(x) for x in line.split()])
    if not any(header_key in h for h in head):
        stop(f"{path}: header '{header_key}' not found: unknown format")
    m = next((re.search(r"component:\s*(\d)\s+(\d)\s+(\d)", h) for h in head if "component" in h), None)
    a = np.array(rows, float)
    if not m or a.ndim != 2 or a.shape[1] != ncol:
        stop(f"{path}: component line or {ncol} columns expected")
    comp = tuple(int(x) - 1 for x in m.groups())
    idx = tuple(int(x) - 1 for x in re.findall(r"_(\d{4})", os.path.basename(path))[-3:])
    if idx != comp:
        stop(f"{path}: header component {comp} differs from the file name {idx}")
    return comp, a


def kleinman_sym(T):
    return sum(np.transpose(T, p) for p in itertools.permutations(range(3))) / 6.0


def to_tensor(vals):
    """{(i,j,k) canonical: value} -> 3x3x3 (j<->k symmetric); absent comps = 0 (zero by point group, checked)"""
    T = np.zeros((3, 3, 3), complex)
    for (i, j, k), v in vals.items():
        T[i, j, k] = T[i, k, j] = v
    return T


def analyse_run(system, data_dir, root, info, rots, chi_scale_expected=0.5):
    inp_path = os.path.join(data_dir, root + ".in")
    inp = oa.read_optic_input(inp_path)
    route = oa.optic_route(data_dir, root, inp)
    nc = route.pop("_nc", None)
    if route["route"] != oa.ROUTE_RAR2 or route["chi_scale"] != chi_scale_expected:
        stop(f"{system} {root}: route {route['route']} (chi_scale {route['chi_scale']}), (R+AR)/2 expected")
    scale = route["chi_scale"] * oa.ESU_TO_PM_FACTOR          # 1e-7 esu column -> pm/V, route-normalised
    files = sorted(glob.glob(os.path.join(data_dir, f"{glob.escape(root)}_[0-9][0-9][0-9][0-9]_[0-9][0-9][0-9][0-9]_"
                                                    f"[0-9][0-9][0-9][0-9]-ChiTotRe.out")))
    if not files:
        stop(f"{system} {root}: no ChiTotRe files in {data_dir}")
    curves, checks, md5s = {}, {}, {}
    for fre in files:
        stem = fre[:-len("ChiTotRe.out")]
        paths = {k: stem + k + ".out" for k in ("ChiTotRe", "ChiTotIm", "ChiReDec", "ChiImDec", "ChiRe", "ChiIm")}
        for k, p in paths.items():
            if not os.path.isfile(p):
                stop(f"{p}: missing")
            md5s[os.path.basename(p)] = md5(p)
        tr, ti = oa.read_chi(paths["ChiTotRe"]), oa.read_chi(paths["ChiTotIm"])
        c = tr["comp"]
        cd_r, dr = read_cols(paths["ChiReDec"], 4, "Chi(w) Eta(w) Sigma(w)")
        cd_i, di = read_cols(paths["ChiImDec"], 4, "Chi(w) Eta(w) Sigma(w)")
        cs_r, sr = read_cols(paths["ChiRe"], 5, "Inter(2w) inter(1w) intra(2w) intra(1w)")
        cs_i, si = read_cols(paths["ChiIm"], 5, "Inter(2w) inter(1w) intra(2w) intra(1w)")
        if len({c, cd_r, cd_i, cs_r, cs_i, ti["comp"]}) != 1:
            stop(f"{stem}: component headers differ between the files")
        E = tr["E"]
        for a in (ti["E"], dr[:, 0], di[:, 0], sr[:, 0], si[:, 0]):
            if a.shape != E.shape or np.abs(a - E).max() > 1e-9:
                stop(f"{stem}: energy grids differ between the files")
        ck = {}
        for lab, tot, dec in (("ReDec", tr["esu7"], dr[:, 1:]), ("ImDec", ti["esu7"], di[:, 1:]),
                              ("Re", tr["esu7"], sr[:, 1:]), ("Im", ti["esu7"], si[:, 1:])):
            ref = np.maximum(np.abs(dec).max(axis=1), np.abs(tot))
            ref = np.maximum(ref, 1e-12 * np.abs(tot).max())
            dev = float((np.abs(dec.sum(axis=1) - tot) / ref).max())
            if dev > SUM_TOL:
                stop(f"{stem}: {lab} terms do not sum to ChiTot (max rel dev {dev:.1e} > {SUM_TOL:g})")
            ck[lab] = dev
        checks[oa.cname(oa.canon3(*c))] = ck
        cc = oa.canon3(*c)
        if cc in curves:
            stop(f"{stem}: component {oa.cname(cc)} given twice")
        curves[cc] = dict(E=E,
                          total=route["chi_scale"] * (tr["pm"] + 1j * ti["pm"]),      # as optic_analysis (column 3)
                          inter=scale * (dr[:, 1] + 1j * di[:, 1]), intra=scale * (dr[:, 2] + 1j * di[:, 2]),
                          mod=scale * (dr[:, 3] + 1j * di[:, 3]),
                          inter2w=scale * (sr[:, 1] + 1j * si[:, 1]), inter1w=scale * (sr[:, 2] + 1j * si[:, 2]),
                          intra2w=scale * (sr[:, 3] + 1j * si[:, 3]), intra1w_S=scale * (sr[:, 4] + 1j * si[:, 4]),
                          scissor_header=tr["scissor"])
        if abs(tr["scissor"] - inp["scissor"]) > 5e-7:
            stop(f"{stem}: scissor {tr['scissor']} in the header, {inp['scissor']} in {inp_path}")
    # point-group completeness: the computed set must fix the full tensor (forbidden comps zero)
    E0 = min(float(v["E"][0]) for v in curves.values())
    vals0 = {c: complex(v["total"][0]) for c, v in curves.items()}
    full, sym = oa.symmetry_fill(vals0, rots, 3)
    if sym["missing"] or any(abs(full[c]) > 1e-6 * max(abs(x) for x in vals0.values())
                             for c in full if c not in curves):
        stop(f"{system} {root}: computed components do not cover the symmetry-allowed set ({sym})")
    points = {"static": E0, "1064": oa.ev(1064.0)}
    out_pts = {}
    for pname, e0 in points.items():
        comp_rec, tens = {}, {k: {} for k in ("total",) + TERMS + SPLIT}
        for c, v in curves.items():
            r = {}
            for k in ("total",) + TERMS + SPLIT:
                z = complex(v[k][0]) if pname == "static" else oa.interp(v["E"], v[k], e0)
                if z is None:
                    stop(f"{system} {root}: {pname} outside the energy grid")
                r[k] = z
                tens[k][c] = z
            tot = r["total"].real
            r["dec_sum_minus_total_re"] = sum(r[t].real for t in TERMS) - tot
            r["shares_re"] = {t: (r[t].real / tot if tot else None) for t in TERMS}
            r["cancellation_index"] = (sum(abs(r[t].real) for t in TERMS) / abs(tot)) if tot else None
            comp_rec[oa.cname(c)] = dict(voigt=oa.voigt(c), **{k: [r[k].real, r[k].imag] for k in ("total",) + TERMS + SPLIT},
                                         d_total_re=tot / 2, dec_sum_minus_total_re=r["dec_sum_minus_total_re"],
                                         shares_re=r["shares_re"], cancellation_index=r["cancellation_index"])
        T = {k: to_tensor(tens[k]) for k in ("total",) + TERMS}
        viol = {k: T[k] - kleinman_sym(T[k]) for k in T}
        nT, nV = np.linalg.norm(T["total"].real), np.linalg.norm(viol["total"].real)
        kv = dict(V_total=nV / nT, V_term_over_normT={t: np.linalg.norm(viol[t].real) / nT for t in TERMS},
                  violation_share={t: float(np.sum(viol[t].real * viol["total"].real) / nV ** 2) if nV else None
                                   for t in TERMS},
                  term_norm_over_normT={t: np.linalg.norm(T[t].real) / nT for t in TERMS},
                  term_projection_on_total={t: float(np.sum(T[t].real * T["total"].real) / nT ** 2) for t in TERMS})
        rec = dict(E_eV=e0, components=comp_rec, kleinman_tensor=kv)
        # Kleinman sets (computed members only)
        ksets = []
        for s in oa.KLEINMAN_SETS:
            cs = [oa.canon3(*(oa.AX.index(ch) for ch in n)) for n in s]
            if not all(c in curves for c in cs):
                continue
            vals = {k: [tens[k][c].real for c in cs] for k in ("total",) + TERMS}
            big = max(abs(x) for x in vals["total"])
            if big < 1e-6 * max(abs(x.real) for x in tens["total"].values()):
                continue
            spread = (max(vals["total"]) - min(vals["total"])) / big
            deltas = []
            for m in range(1, len(cs)):
                dt = vals["total"][m] - vals["total"][0]
                dd = {t: vals[t][m] - vals[t][0] for t in TERMS}
                deltas.append(dict(pair=f"{oa.voigt(cs[m])}-{oa.voigt(cs[0])}", delta_total=dt, delta_terms=dd,
                                   shares={t: (dd[t] / dt if dt else None) for t in TERMS},
                                   dominant=max(TERMS, key=lambda t: abs(dd[t]))))
            tspread = {}
            for t in TERMS:
                bt = max(abs(x) for x in vals[t])
                tspread[t] = (max(vals[t]) - min(vals[t])) / bt if bt else None
            ksets.append(dict(set="/".join(s), voigt="/".join(oa.voigt(c) for c in cs), values=vals,
                              spread_total=spread, relative_size=big / max(abs(x.real) for x in tens["total"].values()),
                              deltas=deltas, term_spreads=tspread))
        rec["kleinman_sets"] = ksets
        # KDP_a: tetragonal frame
        if system.startswith("KDP_a"):
            R = np.array(info["frame"]["rotation_to_reference_frame"]["R"], float)
            kt = {}
            for k in ("total",) + TERMS:
                Tt = oa.rotate3(to_tensor(tens[k]) / 2.0, R)            # d_t (pm/V)
                kt[k] = dict(d36_t=Tt[2, 0, 1].real, d14_t=Tt[0, 1, 2].real, d25_t=Tt[1, 0, 2].real,
                             d31_t=Tt[2, 0, 0].real, d33_t=Tt[2, 2, 2].real, d15_t=Tt[0, 0, 2].real)
            d36, d14 = kt["total"]["d36_t"], kt["total"]["d14_t"]
            kt["kleinman_d14_d36"] = dict(
                spread_total=abs(d36 - d14) / max(abs(d36), abs(d14)),
                delta_terms={t: kt[t]["d14_t"] - kt[t]["d36_t"] for t in TERMS}, delta_total=d14 - d36,
                shares={t: (kt[t]["d14_t"] - kt[t]["d36_t"]) / (d14 - d36) if d14 != d36 else None for t in TERMS})
            rec["kdp_tetragonal"] = kt
        out_pts[pname] = rec
    return dict(system=system, root=root, optic_input=inp_path, scissor_Ha=inp["scissor"],
                nband_sum=inp["nband_sum"], broadening_Ha=inp["broadening"],
                route=dict(route=route["route"], chi_scale=route["chi_scale"], optic_version=route["optic_version"],
                           evidence=route["evidence"],
                           nc_check=(oa.check_against_nc({c: (v["E"], v["total"] / route["chi_scale"] /
                                                               oa.ESU_TO_PM_FACTOR) for c, v in curves.items()},
                                                          nc, route["route"]) if nc and nc.get("shg") else None)),
                n_components=len(curves), term_sum_checks_max_rel=checks, file_md5=md5s, points=out_pts,
                symmetry=dict(n_allowed=sym["n_allowed"], computed=sym["computed"]))


def regress(run, js_path):
    """totals at static and 1064 nm against the recorded analysis JSON (chi_pm_V, complex, route-normalised)"""
    r = json.load(open(js_path))["results"][0]
    if r["chi2"]["route"] != oa.ROUTE_RAR2 or abs(r["optic_parameters"]["scissor"] - run["scissor_Ha"]) > 1e-9 \
            or r["optic_parameters"]["nband_sum"] != run["nband_sum"]:
        stop(f"{js_path}: not the same run (route/scissor/nband_sum)")
    worst = 0.0
    for pname, key in (("static", "static"), ("1064", "1064")):
        ref = r["chi2"]["static"] if key == "static" else r["chi2"]["at"]["1064"]
        mx = max(abs(complex(*v)) for v in ref["chi_pm_V"].values())
        for cn, rec in run["points"][pname]["components"].items():
            z = complex(*rec["total"])
            zr = complex(*ref["chi_pm_V"][cn])
            worst = max(worst, abs(z - zr) / mx)
    if worst > JSON_TOL:
        stop(f"{run['system']} {run['root']}: totals differ from {js_path} by {worst:.1e} of max |chi|")
    return dict(json=js_path, md5=md5(js_path), max_rel_dev=worst)


def fmt(x, w=8, p=4):
    return f"{x:{w}.{p}f}" if x is not None else " " * (w - 3) + "n/a"


def band_extrapolation(N, V):
    """Large-N limit of the static Kleinman violation V(nband_sum) from the recorded band series (fractions):
    free-exponent power law V_inf + a N^-p exactly through the last three points; least-squares power law through all
    points; Aitken delta^2 on the last three (equally spaced N); V_inf + a/N least squares on the last three and on all
    points, with the residual at each point; successive steps."""
    from scipy.optimize import brentq, curve_fit
    N, V = np.asarray(N, float), np.asarray(V, float)
    out = dict(nband_sum=N.tolist(), V=V.tolist(), steps=np.diff(V).tolist())
    n1, n2, n3 = N[-3:]
    v1, v2, v3 = V[-3:]

    def g(p):
        return (n1 ** -p - n2 ** -p) / (n2 ** -p - n3 ** -p) - (v1 - v2) / (v2 - v3)
    try:
        p = brentq(g, 0.05, 20.0)
        a = (v2 - v3) / (n2 ** -p - n3 ** -p)
        out["power_law_3pt"] = dict(points=[n1, n2, n3], p=p, V_inf=v3 - a * n3 ** -p)
    except ValueError:
        out["power_law_3pt"] = None
    p3 = out["power_law_3pt"]
    p0 = ((p3["V_inf"], (v2 - v3) / (n2 ** -p3["p"] - n3 ** -p3["p"]), p3["p"]) if p3 else (V[-1] * 0.8, V[0] * N[0], 1.0))
    try:
        (vi, a4, p4), _ = curve_fit(lambda x, vi, a, p: vi + a * x ** -p, N, V, p0=p0, maxfev=20000)
        out["power_law_lsq_all"] = dict(points=N.tolist(), p=float(p4), V_inf=float(vi))
    except RuntimeError:
        out["power_law_lsq_all"] = None
    eq = abs((n3 - n2) - (n2 - n1)) < 1e-9
    den = (v3 - v2) - (v2 - v1)
    out["aitken_3pt"] = (dict(points=[n1, n2, n3], V_inf=v3 - (v3 - v2) ** 2 / den) if eq and den else None)
    for lab, sl in (("inv_N_lsq_last3", slice(-3, None)), ("inv_N_lsq_all", slice(None))):
        x, y = 1.0 / N[sl], V[sl]
        A = np.vstack([np.ones_like(x), x]).T
        (vi, a), *_ = np.linalg.lstsq(A, y, rcond=None)
        out[lab] = dict(points=N[sl].tolist(), V_inf=float(vi), residual_at_points=(y - (vi + a * x)).tolist())
    a2 = (v1 - v3) / (1.0 / n1 - 1.0 / n3)          # V_inf + a/N exactly through the outer two of the last three
    out["inv_N_2pt_outer"] = dict(points=[n1, n3], V_inf=v3 - a2 / n3,
                                  miss_at_middle=v2 - (v3 - a2 / n3 + a2 / n2), middle=n2)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--out-txt", required=True)
    ap.add_argument("--out-csv-prefix", required=True)
    A = ap.parse_args()
    infos, rots = {}, {}
    for s in {r[0] for r in RUNS}:
        si = os.path.join(REPO, "systems", s, "system_info.json")
        infos[s] = json.load(open(si))
        lat, xred, num, unit = oa.read_abinit_structure(os.path.join(REPO, "systems", s, "03_abinit_optics", "gs.abi"))
        sp = 1e-3 * (1.8897259886 if unit.startswith("bohr") else 1.0)
        pg, sg, R = oa.point_group(lat, xred, num, sp)
        rots[s] = R
        infos[s]["_pg"] = (pg, sg)
    runs = []
    for system, label, root, js in RUNS:
        run = analyse_run(system, os.path.join(A.data, label), root, infos[system], rots[system])
        run["data_label"] = label
        run["archive"] = ARCHIVE[label]
        run["point_group"] = infos[system]["_pg"][0]
        run["space_group"] = infos[system]["_pg"][1]
        run["frame"] = infos[system]["frame"]["definition"]
        run["frame_short"] = (f"calculation frame x || a, y || b, z = x cross y ({run['space_group']}, point group "
                              f"{run['point_group']})" + ("; KDP tetragonal values d_t = R R R d (R from system_info)"
                                                          if system.startswith("KDP_a") else ""))
        run["regression"] = regress(run, os.path.join(REPO, js)) if js else None
        runs.append(run)
        print(f"{system} {root}: {run['n_components']} comps, scissor {run['scissor_Ha']}, nband_sum {run['nband_sum']}"
              + (f", JSON dev {run['regression']['max_rel_dev']:.1e}" if run["regression"] else ""), flush=True)
    # per-term convergence along the nband_sum series (same scissor) and the scissor series (same nband_sum)
    def tensors(run, pname):
        comps = run["points"][pname]["components"]
        out_t = {}
        for k in ("total",) + TERMS:
            T = np.zeros((3, 3, 3))
            for cn, c in comps.items():
                i, j, kk = (oa.AX.index(ch) for ch in cn)
                T[i, j, kk] = T[i, kk, j] = c[k][0]
            out_t[k] = T
        return out_t

    series = []
    for s in ("SA_NO3", "SA_H2PO4", "SA_ClO4", "KDP_a_Fdd2"):
        prod = next(r for r in runs if r["system"] == s and r["root"] == PRODUCTION[s])
        groups = (("nband_sum", [r for r in runs if r["system"] == s and r["scissor_Ha"] == prod["scissor_Ha"]],
                   "nband_sum"),
                  ("scissor", [r for r in runs if r["system"] == s and r["nband_sum"] == prod["nband_sum"]], "scissor_Ha"))
        for gname, rr, key in groups:
            rr = sorted(rr, key=lambda r: r[key])
            if len(rr) < 2:
                continue
            for pname in ("static", "1064"):
                ref = tensors(prod, pname)
                nref = np.linalg.norm(ref["total"])
                rows = []
                for r in rr:
                    T = tensors(r, pname)
                    rows.append(dict(root=r["root"], value=r[key],
                                     rel_diff_to_production={k: float(np.linalg.norm(T[k] - ref[k]) / nref)
                                                             for k in ("total",) + TERMS},
                                     norm_over_production_total={k: float(np.linalg.norm(T[k]) / nref)
                                                                 for k in ("total",) + TERMS},
                                     cancellation_index_tensor=float(sum(np.linalg.norm(T[t]) for t in TERMS)
                                                                     / np.linalg.norm(T["total"]))))
                series.append(dict(system=s, series=gname, point=pname, production=prod["root"], rows=rows))
    out_series_note = ("rel_diff_to_production = ||t(run) - t(production)||_F / ||chi_total(production)||_F per term "
                       "(Re, 27 components); cancellation_index_tensor = sum_t ||t|| / ||chi_total||")
    L_series = ["", "Per-term convergence: ||t(run) - t(production)|| / ||chi(production)|| (Re, Frobenius); "
                "C = sum_t ||t|| / ||chi|| (tensor cancellation index)"]
    for S in series:
        L_series.append(f"  {S['system']} {S['series']} series, {S['point']} (production {S['production']}):")
        for row in S["rows"]:
            d = row["rel_diff_to_production"]
            L_series.append(f"    {S['series']} {row['value']:<10g} total {100 * d['total']:6.2f} %  inter "
                            f"{100 * d['inter']:6.2f} %  intra {100 * d['intra']:6.2f} %  mod {100 * d['mod']:6.2f} %"
                            f"   C {row['cancellation_index_tensor']:.2f}")

    # conclusion: band extrapolation of the static V, interband shares; checks that the numbers support the wording
    def v_series(s):
        prod = next(r for r in runs if r["system"] == s and r["root"] == PRODUCTION[s])
        rr = sorted([r for r in runs if r["system"] == s and r["scissor_Ha"] == prod["scissor_Ha"]],
                    key=lambda r: r["nband_sum"])
        return [r["nband_sum"] for r in rr], [r["points"]["static"]["kleinman_tensor"]["V_total"] for r in rr]
    ext = {"SA_NO3": band_extrapolation(*v_series("SA_NO3"))}
    nc, vc = v_series("SA_ClO4")      # still falling linearly: steps only (power-law/Aitken fits are meaningless here)
    ext["SA_ClO4"] = dict(nband_sum=[float(n) for n in nc], V=vc, steps=np.diff(vc).tolist(),
                          note="V falls by about the same step per band increment: no large-N limit can be inferred")
    share = {p: {f"{r['system']} {r['root']}": r["points"][p]["kleinman_tensor"]["violation_share"]["inter"]
                 for r in runs} for p in ("static", "1064")}
    inter_conv = {S["system"]: S["rows"][-2]["rel_diff_to_production"]["inter"] for S in series
                  if S["series"] == "nband_sum" and S["point"] == "static" and S["system"] in ext}
    n_reg = sum(1 for r in runs if r["regression"])
    e = ext["SA_NO3"]
    lims = [x["V_inf"] for x in (e["power_law_3pt"], e["power_law_lsq_all"], e["aitken_3pt"]) if x]
    checks = dict(V_falls_with_nband_sum=all(all(d < 0 for d in ext[s]["steps"]) for s in ext),
                  static_interband_share_max_abs=max(abs(x) for x in share["static"].values()),
                  interband_rel_change_last_band_step=inter_conv,
                  SA_NO3_power_law_aitken_V_inf=lims,
                  SA_NO3_inv_N_V_inf=[e["inv_N_lsq_last3"]["V_inf"], e["inv_N_2pt_outer"]["V_inf"],
                                      e["inv_N_lsq_all"]["V_inf"]])
    if not (checks["V_falls_with_nband_sum"] and checks["static_interband_share_max_abs"] <= 0.05
            and all(v < 0.01 for v in inter_conv.values()) and len(lims) == 3 and all(0.04 <= v <= 0.08 for v in lims)):
        stop(f"the band-series numbers no longer support the stated conclusion: {checks}")
    conclusion = dict(
        text=CONCLUSION,
        scope=("static point (lowest omega of the grid), Re part; at 1064 nm Kleinman symmetry need not hold and the "
               "interband share of the violation is not small (interband_violation_share['1064'])"),
        band_extrapolation=ext, interband_violation_share=share, checks=checks,
        SA_ClO4_note=("SA_ClO4 V is still falling about linearly with nband_sum (steps "
                      + "/".join(f"{100 * d:+.1f}" for d in ext["SA_ClO4"]["steps"]) + " pp): no limit can be inferred"),
        runs_regressed_against_recorded_json=f"{n_reg} of {len(runs)}",
        superseded_wording=("17 Nov lane report headline 'the static-limit Kleinman spreads are a band-truncation "
                            "artefact' is withdrawn: not established by the band series"))
    out = dict(script="analysis/quality_2026-11-17/shg_terms.py", script_md5=md5(os.path.abspath(__file__)),
               conclusion=conclusion, kleinman_units=KLEINMAN_UNITS,
               series=series, series_note=out_series_note,
               optic_analysis_md5=md5(oa.__file__), host=platform.node(), python=sys.version.split()[0],
               numpy=np.__version__, definitions=__doc__.split("Checks")[0].strip(),
               units="chi in pm/V after chi_scale (route (R+AR)/2: 0.5); d = chi/2; static = lowest omega of the grid",
               runs=runs)
    json.dump(out, open(A.out_json, "w"), indent=1, default=float)

    # ---------------- CSV tables
    with open(A.out_csv_prefix + "_components.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["system", "root", "nband_sum", "scissor_Ha", "point", "E_eV", "comp", "voigt", "chi_total_re",
                    "chi_inter_re", "chi_intra_re", "chi_mod_re", "share_inter", "share_intra", "share_mod",
                    "cancellation_index", "chi_inter2w_re", "chi_inter1w_re", "chi_intra2w_re", "chi_intra1w_S_re",
                    "chi_total_im", "chi_inter_im", "chi_intra_im", "chi_mod_im", "frame"])
        for r in runs:
            for p, rec in r["points"].items():
                for cn, c in rec["components"].items():
                    w.writerow([r["system"], r["root"], r["nband_sum"], r["scissor_Ha"], p, f"{rec['E_eV']:.6f}", cn,
                                c["voigt"]] + [f"{c[k][0]:.6g}" for k in ("total",) + TERMS] +
                               [("" if c["shares_re"][t] is None else f"{c['shares_re'][t]:.4f}") for t in TERMS] +
                               [("" if c["cancellation_index"] is None else f"{c['cancellation_index']:.3f}")] +
                               [f"{c[k][0]:.6g}" for k in SPLIT] + [f"{c[k][1]:.4g}" for k in ("total",) + TERMS] +
                               [r["frame_short"]])
    with open(A.out_csv_prefix + "_kleinman.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["system", "root", "nband_sum", "scissor_Ha", "point", "set", "voigt", "values_total",
                    "spread_total_pct", "relative_size", "pair", "delta_total", "delta_inter", "delta_intra",
                    "delta_mod", "share_inter", "share_intra", "share_mod", "dominant", "spread_inter_pct",
                    "spread_intra_pct", "spread_mod_pct", "units", "frame"])
        for r in runs:
            for p, rec in r["points"].items():
                for k in rec["kleinman_sets"]:
                    for d in k["deltas"]:
                        w.writerow([r["system"], r["root"], r["nband_sum"], r["scissor_Ha"], p, k["set"], k["voigt"],
                                    "/".join(f"{x:.5f}" for x in k["values"]["total"]), f"{100 * k['spread_total']:.2f}",
                                    f"{k['relative_size']:.3f}", d["pair"], f"{d['delta_total']:.5f}"] +
                                   [f"{d['delta_terms'][t]:.5f}" for t in TERMS] +
                                   [("" if d["shares"][t] is None else f"{d['shares'][t]:.3f}") for t in TERMS] +
                                   [d["dominant"]] +
                                   [("" if k["term_spreads"][t] is None else f"{100 * k['term_spreads'][t]:.1f}")
                                    for t in TERMS] + [KLEINMAN_UNITS, r["frame_short"]])

    # ---------------- text report
    L = ["Term-resolved SHG chi(2) and Kleinman diagnosis (lane 1a, 17 Nov 2026; existing optic outputs only)",
         "terms: inter = Chi(w) (pure interband), intra = Eta(w) (intraband), mod = Sigma(w) (modulation) of "
         "-ChiReDec/-ChiImDec (ABINIT 10.8.3 m_optic_tools.F90 nlinopt; Sharma et al. PRB 67, 165332 (2003)); "
         "route (R+AR)/2, chi_scale 0.5 on every term; chi in pm/V (d = chi/2); Re parts unless stated",
         f"checks: term sums = ChiTot within {SUM_TOL:g} (every row, every file); totals = recorded analysis JSONs "
         f"within {JSON_TOL:g} ({conclusion['runs_regressed_against_recorded_json']} runs have a recorded JSON and are "
         f"regressed); point-group completeness (symmetry_fill)", ""]
    ns, cs = ext["SA_NO3"], ext["SA_ClO4"]
    pl, pa, ai = ns["power_law_3pt"], ns["power_law_lsq_all"], ns["aitken_3pt"]
    i3, ia, i2 = ns["inv_N_lsq_last3"], ns["inv_N_lsq_all"], ns["inv_N_2pt_outer"]
    prod_runs = [f"{s} {PRODUCTION[s]}" for s in PRODUCTION]
    L += ["CONCLUSION (Kleinman diagnosis, static point): " + CONCLUSION,
          "  SA_NO3 static V at nband_sum " + "/".join(f"{n:.0f}" for n in ns["nband_sum"]) + ": "
          + "/".join(f"{100 * v:.2f}" for v in ns["V"]) + " %. Large-N limit: power law through "
          + "/".join(f"{n:.0f}" for n in pl["points"]) + f" p {pl['p']:.2f}, V_inf {100 * pl['V_inf']:.2f} %; "
          f"least-squares power law (all {len(pa['points'])} points) p {pa['p']:.2f}, V_inf {100 * pa['V_inf']:.2f} %; "
          f"Aitken {100 * ai['V_inf']:.2f} % (power-law/Aitken: about 5-7 %). Only V_inf + a/N gives a small limit: "
          f"{100 * i3['V_inf']:.2f} % (least squares on the last 3; residuals "
          + "/".join(f"{n:.0f} {100 * x:+.2f}" for n, x in zip(i3["points"], i3["residual_at_points"]))
          + f" pp), {100 * i2['V_inf']:.2f} % (through {i2['points'][0]:.0f} and {i2['points'][1]:.0f}; the fit lies "
          f"{100 * abs(i2['miss_at_middle']):.2f} pp {'above' if i2['miss_at_middle'] < 0 else 'below'} V("
          f"{i2['middle']:.0f})), {100 * ia['V_inf']:.2f} % (all 4 points: "
          "unphysical; residuals " + "/".join(f"{100 * x:+.2f}" for x in ia["residual_at_points"]) + " pp)",
          "  SA_ClO4 static V at nband_sum " + "/".join(f"{n:.0f}" for n in cs["nband_sum"]) + ": "
          + "/".join(f"{100 * v:.1f}" for v in cs["V"]) + " % (steps " + "/".join(f"{100 * d:+.1f}" for d in cs["steps"])
          + " pp): still falling about linearly; no limit can be inferred",
          "  interband share of the violation AT THE STATIC POINT: "
          f"{min(share['static'].values()):+.2f} to {max(share['static'].values()):+.2f} over all {len(runs)} runs; "
          "at 1064 nm (production runs; Kleinman symmetry need not hold at finite omega): "
          + ", ".join(f"{k.split()[0]} {share['1064'][k]:+.2f}" for k in prod_runs)
          + "; interband change over the last band step (static): "
          + ", ".join(f"{k} {100 * v:.2f} %" for k, v in inter_conv.items()),
          f"  Kleinman pair values and deltas below are {KLEINMAN_UNITS}; the KDP tetragonal lines and the 1064-nm "
          "d columns are d", ""]
    for r in runs:
        st, hi = r["points"]["static"], r["points"]["1064"]
        reg = r["regression"]
        L.append(f"== {r['system']} {r['root']} (scissor {r['scissor_Ha']} Ha, nband_sum {r['nband_sum']}, "
                 f"{r['space_group']}/{r['point_group']}; archive {r['archive'].split(' ')[0]})")
        L.append(f"   frame: {r['frame_short']}")
        L.append(f"   route {r['route']['route']} optic {r['route']['optic_version']}; max term-sum dev "
                 f"{max(max(v.values()) for v in r['term_sum_checks_max_rel'].values()):.1e}; "
                 + (f"JSON regression {reg['max_rel_dev']:.1e}" if reg else "no recorded JSON (not regressed)"))
        for pname, rec in (("static", st), ("1064", hi)):
            L.append(f"   {pname} ({rec['E_eV']:.4f} eV): comp  voigt    total    inter    intra      mod   "
                     f"inter2w  inter1w  intra2w intra1wS  canc.idx")
            for cn, c in rec["components"].items():
                L.append(f"      {cn:>4} {c['voigt']:>5} " + " ".join(fmt(c[k][0]) for k in ("total",) + TERMS) + " " +
                         " ".join(fmt(c[k][0]) for k in SPLIT) + "  " + fmt(c["cancellation_index"], 7, 2))
            kv = rec["kleinman_tensor"]
            L.append(f"      tensor Kleinman violation V = {100 * kv['V_total']:.1f} % of ||chi||; shares of the "
                     f"violation: " + ", ".join(f"{t} {fmt(kv['violation_share'][t], 6, 2)}" for t in TERMS)
                     + "; ||term||/||chi||: " + ", ".join(f"{t} {kv['term_norm_over_normT'][t]:.2f}" for t in TERMS))
            if pname == "static":
                for k in rec["kleinman_sets"]:
                    L.append(f"      Kleinman {k['voigt']} (chi, pm/V): total "
                             + "/".join(f"{x:+.4f}" for x in k["values"]["total"])
                             + f" spread {100 * k['spread_total']:.1f} % (size {k['relative_size']:.2f}); "
                             + "; ".join(f"{d['pair']} = {d['delta_total']:+.4f} = " + " + ".join(
                                 f"{t} {d['delta_terms'][t]:+.4f}" for t in TERMS) + f" (dominant {d['dominant']})"
                                 for d in k["deltas"])
                             + "; term spreads " + ", ".join(
                                 f"{t} {fmt(None if k['term_spreads'][t] is None else 100 * k['term_spreads'][t], 5, 0)} %"
                                 for t in TERMS))
            if "kdp_tetragonal" in rec:
                kt = rec["kdp_tetragonal"]
                L.append("      KDP tetragonal frame d (pm/V): " + "; ".join(
                    f"{k} d36_t {kt[k]['d36_t']:+.4f} d14_t {kt[k]['d14_t']:+.4f}" for k in ("total",) + TERMS)
                         + f"; d14_t-d36_t = {kt['kleinman_d14_d36']['delta_total']:+.4f} = " + " + ".join(
                    f"{t} {kt['kleinman_d14_d36']['delta_terms'][t]:+.4f}" for t in TERMS)
                         + f" (spread {100 * kt['kleinman_d14_d36']['spread_total']:.1f} %)")
        L.append("")
    # series summary
    L.append("Series summary (static point): tensor Kleinman violation V and its term shares; max set spread")
    for s in ("SA_NO3", "SA_H2PO4", "SA_ClO4", "KDP_a_Fdd2"):
        L.append(f"  {s}:")
        for r in sorted([r for r in runs if r["system"] == s], key=lambda r: (r["scissor_Ha"], r["nband_sum"])):
            kv = r["points"]["static"]["kleinman_tensor"]
            ks = r["points"]["static"]["kleinman_sets"]
            mx = max(ks, key=lambda k: k["spread_total"]) if ks else None
            L.append(f"    {r['root']:<22} sciss {r['scissor_Ha']:.7f} nbs {r['nband_sum']:>5}: V {100 * kv['V_total']:5.1f} %"
                     f" (shares inter {kv['violation_share']['inter']:+.2f}, intra {kv['violation_share']['intra']:+.2f}, "
                     f"mod {kv['violation_share']['mod']:+.2f})"
                     + (f"; worst set {mx['voigt']} {100 * mx['spread_total']:.1f} %" if mx else ""))
    L += L_series
    open(A.out_txt, "w").write("\n".join(L) + "\n")
    print("\n".join(L[-60:]))


if __name__ == "__main__":
    main()
