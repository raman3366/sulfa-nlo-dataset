#!/usr/bin/env python3
"""Comparisons and verdicts of the M1 validations of the ABINIT 10.8.3 msi optic build against the plan's thresholds
(reports/PLAN_2026-11-16_decisions.md §3, items (a), (b), (d), (e)). Reads only optic output files, OPTIC.nc (h5py)
and the recorded reference files; prints a report and writes m1_compare.json.

usage (msi, py env): python -I compare_m1.py --runs RUNS --repo REPO --kdpa-ref DIR [--out FILE] CASE ...
  CASE: a1 a2 b1 b2 b3 d1 d2 e (any subset; a case whose run is missing is reported as 'not run')
  RUNS     folder with one subfolder per M1 run (run_m1.sh)
  REPO     repo copy with scripts/, systems/, results/stage3/{KDP_c_midH,SA_ClO4,SA_H2PO4}/production/ and
           validation/optic_antiresonant/{runs/KDP_c_midH/optic_hse_nb240_F,runs/KDP_c_midH/optic_hse_arF_zxy,
           kdpc_compare_all.json,kdpa_compare.json}
  KDPA_REF msi:/data/runs/validation/antiresonant_kdpa (the 10.0.3 D5 runs nb160_T, nb160_F)

Definitions: d = chi(2)/2 from column 3 (pm/V); 'static' = the first grid point (0.008163 eV); 1550/1064 nm by linear
interpolation on the omega grid (as optic_analysis.py); f = F/T with F the R+AR run and T the resonant run.
Thresholds (§3): (a) every file within 1e-6 of its maximum, energies within 2e-6 eV, optic_analysis d (static, 1550,
1064 nm) within 1e-5 relative; (b) Re chi within 0.5 % per component at static/1550/1064 nm, within 1 % of the
spectrum maximum for 2 hbar w below the optic gap, f within 0.3 % of the D5 10.0.3 factor, t(F)/t(T) <= 2.1;
(d) R (OPTIC.nc shg_chi2tot) within 1e-6 of the maximum of the archived 10.0.3 ChiTotRe/Im, static
|(R+AR) - 2R| <= 0.4 % of max|2R| for every component, optic_analysis static Re d_il on the (R+AR)/2 route within
0.4 % of max|d| of the archived 10.0.3 static d_il (all 18, Voigt mapping); (e) byte-identical outputs at 1 vs 2 ranks.
"""
import argparse
import contextlib
import filecmp
import glob
import io
import json
import os
import re
import sys

import numpy as np

HA2EV = 27.21138344  # m_optic_tools ha2ev = 2 * 13.60569172


def args():
    ap = argparse.ArgumentParser()
    ap.add_argument("cases", nargs="+")
    ap.add_argument("--runs", required=True)
    ap.add_argument("--repo", required=True)
    ap.add_argument("--kdpa-ref", required=True)
    ap.add_argument("--out", default="m1_compare.json")
    return ap.parse_args()


A = args()
sys.path.insert(0, os.path.join(A.repo, "scripts"))
import optic_analysis as oa  # noqa: E402

R = lambda *p: os.path.join(A.repo, *p)  # noqa: E731
RUN = lambda *p: os.path.join(A.runs, *p)  # noqa: E731
LAM = {"static": None, "1550 nm": 1550.0, "1064 nm": 1064.0}


def numrows(path):
    out = []
    for l in open(path):
        s = l.strip()
        if s and not s.startswith("#"):
            out.append(s.split())
    return out


def file_cmp(a, b):
    """text rows of two optic output files: identical rows, max |diff| per column / max |col| of b"""
    ra, rb = numrows(a), numrows(b)
    if len(ra) != len(rb):
        return dict(a=a, b=b, rows=(len(ra), len(rb)), ok=False, note="row counts differ")
    same = sum(x == y for x, y in zip(ra, rb))
    same_v = sum(x[1:] == y[1:] for x, y in zip(ra, rb))          # value columns as printed (energy excluded)
    xa, xb = np.array(ra, float), np.array(rb, float)
    col = [float(np.abs(xa[:, j] - xb[:, j]).max() / max(np.abs(xb[:, j]).max(), 1e-300)) for j in range(1, xa.shape[1])]
    de = float(np.abs(xa[:, 0] - xb[:, 0]).max())
    nz = np.abs(xb[:, 0]) > 0
    der = float(np.abs(xa[nz, 0] / xb[nz, 0] - 1).max()) if nz.any() else 0.0
    return dict(a=os.path.basename(a), b=b, rows=len(ra), identical_rows=same, identical_value_rows=same_v,
                energy_max_abs_eV=de, energy_max_rel=der,
                max_rel_to_file_max=max(col) if col else 0.0, ok=bool(de <= 2e-6 and (max(col) if col else 0) <= 1e-6))


def chi(path):
    r = oa.read_chi(path)
    return r["E"], r["pm"]


def dvals(re_path, im_path=None):
    E, re_ = chi(re_path)
    im = chi(im_path)[1] if im_path and os.path.isfile(im_path) else np.zeros_like(re_)
    y = (re_ + 1j * im) / 2
    out = {}
    for k, lam in LAM.items():
        out[k] = complex(y[0]) if lam is None else oa.interp(E, y, oa.HC_EV_NM / lam)
    return out, E, re_ / 2


def comp_tag(c):
    return "_".join(f"{int(x):04d}" for x in c)


def optic_gap_eV(log):
    t = open(log).read()
    g = float(re.search(r"Fundamental gap:\s*([\d.]+)", t).group(1))
    sc = float(re.search(r"^\s*scissors shift:\s*([-\dEe.+]+)\s*Hartree", t, re.M).group(1))
    return g + sc * HA2EV


def wall_s(case):
    t = open(RUN(case, case + ".time")).read()
    w = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", t).group(1).split(":")
    return sum(float(x) * 60 ** i for i, x in enumerate(reversed(w)))


def comp_times(case, stem, kind="ChiTotRe"):
    """seconds per nonlinear component from the output-file mtimes (start = optic log start_datetime)"""
    import datetime
    log = open(RUN(case, case + ".log")).read()
    t0 = datetime.datetime.strptime(re.search(r"start_datetime:\s*(.+)", log).group(1).strip(),
                                    "%a %b %d %H:%M:%S %Y").timestamp()
    fs = sorted(glob.glob(RUN(case, f"{stem}_*-{kind}.out")), key=os.path.getmtime)
    ts, prev = {}, t0
    for f in fs:
        m = os.path.getmtime(f)
        ts[re.search(r"_(\d{4}_\d{4}_\d{4})-", f).group(1)] = round(m - prev, 1)
        prev = m
    return ts


def meta(case):
    p = RUN(case, "run_meta.txt")
    return open(p).read().strip().splitlines()[-2:] if os.path.isfile(p) else None


def analysis(path, sid, **kw):
    with contextlib.redirect_stdout(io.StringIO()):
        return oa.analyse(path, system_info=R("systems", sid, "system_info.json"),
                          structure_abi=R("systems", sid, "03_abinit_optics", "gs.abi"), **kw)


def ref_factor(js, F, T, name):
    """f = Re d(F) / Re d(T) per point from a D5 compare JSON"""
    return {p: js[F][name][p]["d_pm_V"][0] / js[T][name][p]["d_pm_V"][0] for p in LAM}


def ar_compare(case, stem, comps, ref_dir, ref_stem, ref_kind, tcase, tstem, fref, gap_log, rdiag=None):
    """(b): 10.8.3 nlinopt .FALSE. (R+AR) vs 10.0.3 nonlin2 .FALSE., and f = F/T vs the D5 factor.
    rdiag (diagnostic only, no verdict): (js, nlinopt key, nonlin2 .TRUE. key) of the D5 10.0.3 runs; the resonant
    parts of the two 10.0.3 routines differ by their tolerance cuts, R_nlinopt/R_nonlin2 - 1, and 'unexplained' is
    (F_1083/F_1003)/(R_nlinopt/R_nonlin2) - 1"""
    out = dict(components={}, ok=True)
    gap = optic_gap_eV(gap_log)
    for c, name in comps:
        tag = comp_tag(c)
        dF, E, reF = dvals(RUN(case, f"{stem}_{tag}-ChiTotRe.out"), RUN(case, f"{stem}_{tag}-ChiTotIm.out"))
        d0, E0, re0 = dvals(os.path.join(ref_dir, f"{ref_stem}_{tag}-{ref_kind}TotRe.out"),
                            os.path.join(ref_dir, f"{ref_stem}_{tag}-{ref_kind}TotIm.out"))
        dT, _, _ = dvals(RUN(tcase, f"{tstem}_{tag}-ChiTotRe.out"), RUN(tcase, f"{tstem}_{tag}-ChiTotIm.out"))
        if not np.allclose(E, E0):
            out["ok"] = False
            out["components"][name] = "energy grids differ"
            continue
        rel = {p: dF[p].real / d0[p].real - 1 for p in LAM}
        below = E < gap / 2
        bg = float(np.abs(reF[below] - re0[below]).max() / np.abs(re0).max())
        f = {p: dF[p].real / dT[p].real for p in LAM}
        fr = fref.get(name)
        fdev = {p: f[p] / fr[p] - 1 for p in LAM} if fr else None
        ok = all(abs(v) <= 0.005 for v in rel.values()) and bg <= 0.01 and \
            (fdev is None or all(abs(v) <= 0.003 for v in fdev.values()))
        diag = None
        if rdiag:
            js, kn, k2 = rdiag
            rr = {p: js[kn][name][p]["d_pm_V"][0] / js[k2][name][p]["d_pm_V"][0] - 1 for p in LAM}
            diag = dict(R_nlinopt_over_R_nonlin2_1003_minus_1=rr,
                        unexplained={p: (1 + rel[p]) / (1 + rr[p]) - 1 for p in LAM}, keys=[kn, k2])
        out["components"][name] = dict(
            d_RAR_1083={p: dF[p].real for p in LAM}, d_RAR_1003_nonlin2={p: d0[p].real for p in LAM},
            rel_diff=rel, below_gap_max_diff_of_spectrum_max=bg, below_gap_limit_eV=gap / 2,
            f_1083=f, f_ref=fr, f_rel_diff=fdev, routine_offset_diagnostic=diag, ok=ok)
        out["ok"] &= ok
    return out


res = {}
cases = A.cases if A.cases != ["all"] else ["a1", "a2", "b1", "b2", "b3", "d1", "d2", "e"]

# ---------------------------------------------------------------- (a1) KDP_c 440 bands, default route vs production
if "a1" in cases and os.path.isfile(RUN("a1_kdpc_nb440_T", "a1_kdpc_nb440_T.log")):
    c, P = "a1_kdpc_nb440_T", R("results", "stage3", "KDP_c_midH", "production")
    files = [file_cmp(RUN(c, f"{c}_{s}.out"), os.path.join(P, f"optic_hse_{s}.out"))
             for s in ("0001_0001-linopt", "0003_0003-linopt", "0001_0002_0003-ChiTotRe", "0001_0002_0003-ChiTotIm",
                       "0003_0001_0002-ChiTotRe", "0003_0001_0002-ChiTotIm")]
    a_new = analysis(RUN(c, c + ".in"), "KDP_c_midH")
    a_ref = analysis(os.path.join(P, "optic_hse.in"), "KDP_c_midH")
    dd = {}
    for p, key in (("static", "static"), ("1550 nm", "1550"), ("1064 nm", "1064")):
        bn = a_new["chi2"]["static"] if key == "static" else a_new["chi2"]["at"][key]
        br = a_ref["chi2"]["static"] if key == "static" else a_ref["chi2"]["at"][key]
        for v in ("d14", "d36"):
            x, y = complex(bn["d_pm_V"][v]), complex(br["d_pm_V"][v])
            dd[f"{v} {p}"] = dict(new=[x.real, x.imag], production=[y.real, y.imag], rel=abs(x - y) / abs(y))
    ok_d = all(v["rel"] <= 1e-5 for v in dd.values())
    res["a1"] = dict(files=files, optic_analysis_d=dd, route=a_new["shg_normalisation"]["route"],
                     component_s=comp_times(c, c), wall_s=wall_s(c), meta=meta(c),
                     ok=all(f["ok"] for f in files) and ok_d,
                     identical_to_printed_digits=all(f.get("identical_value_rows") == f["rows"] for f in files))

# ---------------------------------------------------------------- (a2) KDP_a nb160_T, byte for byte input
if "a2" in cases and os.path.isfile(RUN("a2_kdpa_nb160_T", "a2_kdpa_nb160_T.log")):
    c, ref = "a2_kdpa_nb160_T", os.path.join(A.kdpa_ref, "nb160_T")
    files = []
    for f in sorted(glob.glob(os.path.join(ref, "optic_kdpa_hse_nb160_T_*-Chi*Tot*.out"))):
        s = os.path.basename(f)[len("optic_kdpa_hse_nb160_T_"):]
        if "Abs" in s:
            continue
        files.append(file_cmp(RUN(c, f"{c}_{s}"), f))
    res["a2"] = dict(files=files, n_files=len(files), component_s=comp_times(c, c), wall_s=wall_s(c), meta=meta(c),
                     ok=len(files) == 20 and all(f["ok"] for f in files),
                     identical_to_printed_digits=all(f.get("identical_value_rows") == f["rows"] for f in files))

kdpc_js = json.load(open(R("validation", "optic_antiresonant", "kdpc_compare_all.json")))
kdpa_js = json.load(open(R("validation", "optic_antiresonant", "kdpa_compare.json")))
KDPC_COMPS = [((1, 2, 3), "xyz (d14)"), ((3, 1, 2), "zxy (d36)")]
ARR = R("validation", "optic_antiresonant", "runs", "KDP_c_midH")

# ---------------------------------------------------------------- (b1) KDP_c 240 bands
if "b1" in cases and all(os.path.isfile(RUN(c, c + ".log")) for c in ("b1_kdpc_nb240_Fn", "b1_kdpc_nb240_Tn")):
    fref = {n: ref_factor(kdpc_js, "hse nonlin2 F 240", "hse nonlin2 T 240", n) for _, n in KDPC_COMPS}
    r = ar_compare("b1_kdpc_nb240_Fn", "b1_kdpc_nb240_Fn", KDPC_COMPS, os.path.join(ARR, "optic_hse_nb240_F"),
                   "optic_hse_nb240_F", "ChiSHG", "b1_kdpc_nb240_Tn", "b1_kdpc_nb240_Tn", fref,
                   RUN("b1_kdpc_nb240_Fn", "b1_kdpc_nb240_Fn.log"),
                   rdiag=(kdpc_js, "hse nlinopt 240", "hse nonlin2 T 240"))
    tF, tT = wall_s("b1_kdpc_nb240_Fn"), wall_s("b1_kdpc_nb240_Tn")
    r.update(wall_F_s=tF, wall_T_s=tT, t_ratio=tF / tT, meta_F=meta("b1_kdpc_nb240_Fn"), meta_T=meta("b1_kdpc_nb240_Tn"))
    r["ok"] = r["ok"] and tF / tT <= 2.1
    res["b1"] = r

# ---------------------------------------------------------------- (b2) KDP_a 160 bands, 5 components
if "b2" in cases and os.path.isfile(RUN("b2_kdpa_nb160_Fn", "b2_kdpa_nb160_Fn.log")):
    names = {(1, 1, 3): "d15 (xxz)", (2, 2, 3): "d24 (yyz)", (3, 1, 1): "d31 (zxx)", (3, 2, 2): "d32 (zyy)",
             (3, 3, 3): "d33 (zzz)"}
    comps = list(names.items())
    fref = {n: ref_factor(kdpa_js, "hse nonlin2 F 160", "hse nonlin2 T 160", n) for _, n in comps}
    r = ar_compare("b2_kdpa_nb160_Fn", "b2_kdpa_nb160_Fn", comps, os.path.join(A.kdpa_ref, "nb160_F"),
                   "optic_kdpa_hse_nb160_F", "ChiSHG", "a2_kdpa_nb160_T", "a2_kdpa_nb160_T", fref,
                   RUN("b2_kdpa_nb160_Fn", "b2_kdpa_nb160_Fn.log"),
                   rdiag=(kdpa_js, "hse nlinopt 160", "hse nonlin2 T 160"))
    # tetragonal-frame combinations d36_t = (d31 - d32)/2, d14_t = (d15 - d24)/2 (structures/ordered/README.md)
    cc = r["components"]
    for t, (a, b) in (("d36_t", ("d31 (zxx)", "d32 (zyy)")), ("d14_t", ("d15 (xxz)", "d24 (yyz)"))):
        F = {p: (cc[a]["d_RAR_1083"][p] - cc[b]["d_RAR_1083"][p]) / 2 for p in LAM}
        T = {p: (cc[a]["d_RAR_1083"][p] / cc[a]["f_1083"][p] - cc[b]["d_RAR_1083"][p] / cc[b]["f_1083"][p]) / 2
             for p in LAM}
        fr = ref_factor(kdpa_js, "hse nonlin2 F 160", "hse nonlin2 T 160", t)
        f = {p: F[p] / T[p] for p in LAM}
        dev = {p: f[p] / fr[p] - 1 for p in LAM}
        r["components"][t] = dict(f_1083=f, f_ref=fr, f_rel_diff=dev, ok=all(abs(v) <= 0.003 for v in dev.values()))
        r["ok"] &= r["components"][t]["ok"]
    tF = comp_times("b2_kdpa_nb160_Fn", "b2_kdpa_nb160_Fn")
    tT = comp_times("a2_kdpa_nb160_T", "a2_kdpa_nb160_T")          # nlinopt components of the .TRUE. run
    r.update(component_s_F=tF, component_s_T_nlinopt=tT, t_ratio=sum(tF.values()) / sum(tT.values()),
             wall_F_s=wall_s("b2_kdpa_nb160_Fn"), meta_F=meta("b2_kdpa_nb160_Fn"))
    r["ok"] = r["ok"] and r["t_ratio"] <= 2.1
    res["b2"] = r

# ---------------------------------------------------------------- (b3) KDP_c 440 d36 vs P2 optic_hse_arF_zxy
if "b3" in cases and os.path.isfile(RUN("b3_kdpc_nb440_Fn_zxy", "b3_kdpc_nb440_Fn_zxy.log")) and \
        os.path.isfile(RUN("a1_kdpc_nb440_T", "a1_kdpc_nb440_T.log")):
    T440 = "hse nonlin2 T 440" if "zxy (d36)" in kdpc_js.get("hse nonlin2 T 440", {}) else "hse nlinopt 440"
    fref = {"zxy (d36)": ref_factor(kdpc_js, "hse nonlin2 F 440", T440, "zxy (d36)")}
    r = ar_compare("b3_kdpc_nb440_Fn_zxy", "b3_kdpc_nb440_Fn_zxy", [((3, 1, 2), "zxy (d36)")],
                   os.path.join(ARR, "optic_hse_arF_zxy"), "optic_hse_arF_zxy", "ChiSHG", "a1_kdpc_nb440_T",
                   "a1_kdpc_nb440_T", fref, RUN("b3_kdpc_nb440_Fn_zxy", "b3_kdpc_nb440_Fn_zxy.log"),
                   rdiag=(kdpc_js, "hse nlinopt 440", "hse nonlin2 T 440"))
    tF = wall_s("b3_kdpc_nb440_Fn_zxy")
    tT = comp_times("a1_kdpc_nb440_T", "a1_kdpc_nb440_T").get("0003_0001_0002")
    r.update(f_ref_T_run=T440, wall_F_s=tF, component_s_T=tT, t_ratio=(tF / tT if tT else None),
             meta_F=meta("b3_kdpc_nb440_Fn_zxy"),
             note="t(T) = the 312 component of a1 from file mtimes (a1 also computes linopt and 123 before it); "
                  "t(F) = b3 wall incl. the EVK read")
    res["b3"] = r


# ---------------------------------------------------------------- (d) salts, point groups 2 and m
def nc_read(path):
    import h5py
    with h5py.File(path, "r") as f:
        comps = [int(x) for x in f["shg_components"][()]]
        g = lambda k: f[k][()][0, :, :, 0] + 1j * f[k][()][0, :, :, 1]  # noqa: E731
        return dict(version=f.attrs["abinit_version"].decode(), do_ar=int(f["do_antiresonant"][()]), comps=comps,
                    w=f["wmesh"][()], R=g("shg_chi2tot"), full=g("shg_chi2full"))


def salt(case, sid, arch_stem):
    P = R("results", "stage3", sid, "production")
    nc = nc_read(RUN(case, f"{case}_OPTIC.nc"))
    out = dict(optic_nc=dict(version=nc["version"], do_antiresonant=nc["do_ar"], components=nc["comps"]))
    # R vs archived 10.0.3 ChiTotRe/Im (column 2 = chi_esu / 1e-7)
    rchk, ok_r = {}, True
    for i, c in enumerate(nc["comps"]):
        tag = "_".join(f"{int(x):04d}" for x in str(c))
        for part, fn in (("Re", np.real), ("Im", np.imag)):
            rows = np.array(numrows(os.path.join(P, f"{arch_stem}_{tag}-ChiTot{part}.out")), float)
            idx = np.searchsorted(nc["w"], rows[:, 0] - 1e-5)
            if np.abs(nc["w"][idx] - rows[:, 0]).max() > 2e-5:
                raise SystemExit(f"{case}: wmesh does not match the archived energies")
            dev = float(np.abs(fn(nc["R"][i, idx]) / 1e-7 - rows[:, 1]).max() / np.abs(rows[:, 1]).max())
            rchk[f"{c} {part}"] = dev
            ok_r &= dev <= 1e-6
    out["R_vs_archive_10.0.3"] = dict(max_rel_to_file_max=rchk, worst=max(rchk.values()), ok=ok_r)
    # static (first text-grid point = wmesh index 1): (R+AR) - 2R
    i1 = 1
    twoR = {c: 2 * nc["R"][i, i1].real for i, c in enumerate(nc["comps"])}
    full = {c: nc["full"][i, i1].real for i, c in enumerate(nc["comps"])}
    big = max(abs(v) for v in twoR.values())
    st = {str(c): dict(R_plus_AR=full[c], two_R=twoR[c], diff_of_max_2R=abs(full[c] - twoR[c]) / big,
                       ratio=(full[c] / (twoR[c] / 2) if twoR[c] else None)) for c in nc["comps"]}
    out["static_RAR_minus_2R"] = dict(E_eV=float(nc["w"][i1]), components=st,
                                      worst=max(v["diff_of_max_2R"] for v in st.values()),
                                      ok=all(v["diff_of_max_2R"] <= 0.004 for v in st.values()))
    # linopt (first rerun per system keeps the linear part: must equal the archive)
    lin = [file_cmp(f, os.path.join(P, f"{arch_stem}_" + os.path.basename(f)[len(case) + 1:]))
           for f in sorted(glob.glob(RUN(case, f"{case}_*-linopt.out")))]
    out["linopt_vs_archive"] = dict(files=lin, ok=len(lin) == 6 and all(f["ok"] for f in lin),
                                    identical=all(f.get("identical_value_rows") == f["rows"] for f in lin))
    # optic_analysis chi_scale check: static Re d_il, (R+AR)/2 route vs the archived 10.0.3 run (route R)
    an = analysis(RUN(case, case + ".in"), sid)
    ar = analysis(os.path.join(P, arch_stem + ".in"), sid)
    dn = {k: complex(v).real for k, v in an["chi2"]["static"]["d_pm_V"].items()}
    dr = {k: complex(v).real for k, v in ar["chi2"]["static"]["d_pm_V"].items()}
    mx = max(abs(v) for v in dr.values())
    dev = {k: abs(dn[k] - dr[k]) / mx for k in dr}
    out["chi_scale_check"] = dict(
        route=an["shg_normalisation"]["route"], chi_scale=an["shg_normalisation"]["chi_scale"],
        optic_version=an["shg_normalisation"]["optic_version"], optic_nc_check=an["shg_normalisation"].get("optic_nc_check"),
        archive_route=ar["shg_normalisation"]["route"], d_new=dn, d_archive=dr, max_abs_d_archive=mx,
        dev_of_max=dev, worst=max(dev.values()), worst_component=max(dev, key=dev.get),
        inferred_from_symmetry=an["chi2"]["static"]["symmetry"]["inferred_from_symmetry"],
        archive_forbidden_computed_max_rel=ar["chi2"]["static"]["symmetry"]["forbidden_computed_max_rel"],
        pointgroup=an["symmetry"]["pointgroup"],
        ok=an["shg_normalisation"]["chi_scale"] == 0.5 and max(dev.values()) <= 0.004)
    out.update(wall_s=wall_s(case), component_s=comp_times(case, case), meta=meta(case))
    out["ok"] = out["R_vs_archive_10.0.3"]["ok"] and out["static_RAR_minus_2R"]["ok"] and out["chi_scale_check"]["ok"]
    return out


if "d1" in cases and os.path.isfile(RUN("d1_clo4_nbs253_Fn", "d1_clo4_nbs253_Fn_OPTIC.nc")):
    res["d1"] = salt("d1_clo4_nbs253_Fn", "SA_ClO4", "optic_hse_nbs253")
if "d2" in cases and os.path.isfile(RUN("d2_h2po4_nbs253_Fn", "d2_h2po4_nbs253_Fn_OPTIC.nc")):
    res["d2"] = salt("d2_h2po4_nbs253_Fn", "SA_H2PO4", "optic_hse_nbs253")

# ---------------------------------------------------------------- (e) 1 vs 2 ranks
if "e" in cases:
    for one, two in (("d2_h2po4_nbs253_Fn", "e_h2po4_nbs253_Fn_np2"), ("d1_clo4_nbs253_Fn", "e_clo4_nbs253_Fn_np2")):
        if not os.path.isfile(RUN(two, two + ".log")):
            continue
        fa = sorted(os.path.basename(f)[len(one):] for f in glob.glob(RUN(one, one + "_*.out")))
        fb = sorted(os.path.basename(f)[len(two):] for f in glob.glob(RUN(two, two + "_*.out")))
        same = [s for s in fa if s in fb and filecmp.cmp(RUN(one, one + s), RUN(two, two + s), shallow=False)]
        n1, n2 = nc_read(RUN(one, one + "_OPTIC.nc")), nc_read(RUN(two, two + "_OPTIC.nc"))
        ncsame = bool(np.array_equal(n1["R"], n2["R"]) and np.array_equal(n1["full"], n2["full"]))
        res["e"] = dict(pair=[one, two], files_1rank=len(fa), files_2rank=len(fb), byte_identical=len(same),
                        differing=[s for s in fa if s not in same], optic_nc_arrays_identical=ncsame,
                        wall_1rank_s=wall_s(one), wall_2rank_s=wall_s(two), meta_2rank=meta(two),
                        ok=len(fa) == len(fb) == len(same) and ncsame)


def jsonable(x):
    if isinstance(x, complex):
        return [x.real, x.imag]
    if isinstance(x, dict):
        return {str(k): jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jsonable(v) for v in x]
    if isinstance(x, (np.floating, np.integer, np.bool_)):
        return x.item()
    return x


json.dump(jsonable(res), open(A.out, "w"), indent=1)
for k, v in res.items():
    print(f"== ({k}) {'PASS' if v.get('ok') else 'FAIL'}")
    if k in ("a1", "a2"):
        for f in v["files"]:
            print(f"   {f['a']}: rows {f['rows']}, identical rows {f.get('identical_rows')} (values {f.get('identical_value_rows')}), max rel {f.get('max_rel_to_file_max', 0):.1e}, "
                  f"dE {f.get('energy_max_abs_eV', 0):.1e} (rel {f.get('energy_max_rel', 0):.2e})")
        if k == "a1":
            for n, d in v["optic_analysis_d"].items():
                print(f"   {n}: {d['new'][0]:.6f} vs {d['production'][0]:.6f} (rel {d['rel']:.1e})")
        print(f"   per-component s {v['component_s']}; wall {v['wall_s']:.0f} s; {v['meta']}")
    elif k.startswith("b"):
        for n, c in v["components"].items():
            if "rel_diff" in c:
                print(f"   {n}: RAR 1083/1003 - 1 = " + ", ".join(f"{p} {100 * x:+.3f} %" for p, x in c["rel_diff"].items()) +
                      f"; below gap {100 * c['below_gap_max_diff_of_spectrum_max']:.3f} % of max")
            if c.get("routine_offset_diagnostic"):
                g = c["routine_offset_diagnostic"]
                print(f"   {n}: 10.0.3 R_nlinopt/R_nonlin2 - 1 = " + ", ".join(f"{100 * x:+.3f} %" for x in
                      g["R_nlinopt_over_R_nonlin2_1003_minus_1"].values()) + "; unexplained " +
                      ", ".join(f"{100 * x:+.3f} %" for x in g["unexplained"].values()))
            if c.get("f_rel_diff"):
                print(f"   {n}: f 1083 " + ", ".join(f"{p} {x:.4f}" for p, x in c["f_1083"].items()) + " | ref " +
                      ", ".join(f"{x:.4f}" for x in c["f_ref"].values()) + " | " +
                      ", ".join(f"{100 * x:+.3f} %" for x in c["f_rel_diff"].values()))
        print(f"   t ratio {v.get('t_ratio')}")
    elif k.startswith("d"):
        print(f"   R vs archive worst {v['R_vs_archive_10.0.3']['worst']:.1e} of max; static |(R+AR)-2R| worst "
              f"{100 * v['static_RAR_minus_2R']['worst']:.3f} % of max|2R|; linopt identical {v['linopt_vs_archive']['identical']}")
        cs = v["chi_scale_check"]
        print(f"   chi_scale {cs['chi_scale']} ({cs['route']}, optic {cs['optic_version']}): static Re d worst "
              f"{100 * cs['worst']:.3f} % of max|d| ({cs['worst_component']}); point group {cs['pointgroup']}; archive "
              f"forbidden max {cs['archive_forbidden_computed_max_rel']:.1e}; wall {v['wall_s']:.0f} s; {v['meta']}")
        for n, s in v["static_RAR_minus_2R"]["components"].items():
            print(f"     {n}: (R+AR)/R {s['ratio']:.4f}, |(R+AR)-2R| {100 * s['diff_of_max_2R']:.3f} % of max|2R|")
    elif k == "e":
        print(f"   {v['pair']}: {v['byte_identical']}/{v['files_1rank']} files byte-identical, OPTIC.nc arrays "
              f"identical {v['optic_nc_arrays_identical']}; wall {v['wall_1rank_s']:.0f} / {v['wall_2rank_s']:.0f} s")
