#!/usr/bin/env python3
"""Phase-matched d_eff and powder ratios at 1064 nm for the SA_H2PO4 H2C nb14 band points (644 / 1012 / 1288),
INFORMATION ONLY, with the functions of analysis/quality_2026-11-17/pm_tables.py and
validation/optic1083/s18/san_phase_matched.py imported unchanged and the same numerics (Fibonacci 2,000,000, chunk
100,000, meridian nphi 2880, D-vector Fibonacci 500,000). Each sample: Re eps(1064), Re eps(532) and complex d(1064)
from its optic_analysis JSON, as pm_tables.main builds them.
Regression first (stop on failure): the M4 production SA_H2PO4 (nband_sum 1012, production EVK) and KDP_a_Fdd2 rows must
reproduce analysis/quality_2026-11-17/pm_tables.json (S_PM, J and max|d_eff| type I/II, the ratio to KDP_a_Fdd2, the
non-PM powder ratio) to 1e-9.
Ratios: band variants vs production KDP_a (no matched KDP_a band run) = SAMPLE-ONLY, as pm_tables labels SA_NO3_nbs462.

usage (work-copy root as cwd): python -I h2c_pm.py --nb14 DIR --json OUT > OUT.txt
"""
import argparse
import importlib.util
import json
import math
import os
import sys
import time

import numpy as np

ROOT = os.getcwd()
spec = importlib.util.spec_from_file_location("pm_tables", os.path.join(ROOT, "analysis/quality_2026-11-17/pm_tables.py"))
pt = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pt)
spm = pt.spm
NFIB, CHUNK, NPHI = 2000000, 100000, 2880


def build(name, r, frame, note):
    L = r["linear"]["at"]
    d = r["chi2"]["at"]["1064"]["d_pm_V"]
    return spm.crystal(name, spm.eps_matrix(L["1064"]["re_eps"]), spm.eps_matrix(L["532"]["re_eps"]),
                       spm.d_from_voigt({k: v[0] for k, v in d.items()}),
                       spm.d_from_voigt({k: v[1] for k, v in d.items()}), frame=frame, note=note)


def solve(cr):
    fib = spm.fib_integrals(cr, NFIB, CHUNK, use_E=True)
    fibD = spm.fib_integrals(cr, NFIB // 4, CHUNK, use_E=False)
    mer = spm.meridian(cr, nphi=NPHI, use_E=True)
    return spm.summary(cr, fib, mer, fibD)


def powder_of(r):
    dd = pt.tensor([f"{k}={v[0]!r}" for k, v in sorted(r["chi2"]["at"]["1064"]["d_pm_V"].items()) if v[0] != 0.0])
    return pt.powder(dd)[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nb14", required=True)
    ap.add_argument("--json", required=True)
    A = ap.parse_args()
    t0 = time.time()
    ref = json.load(open(os.path.join(ROOT, "analysis/quality_2026-11-17/pm_tables.json")))
    K = pt.load(os.path.join(ROOT, pt.KDP_JSON), "KDP_a_Fdd2")
    dK = K["chi2"]["at"]["1064"]["d_pm_V"]
    kt = K["chi2"]["at"]["1064"]["kdp"]
    KL = K["linear"]["at"]
    epsK1, epsK2 = spm.eps_matrix(KL["1064"]["re_eps"]), spm.eps_matrix(KL["532"]["re_eps"])

    def uni(e):
        o = 0.5 * (e[0, 0] + e[1, 1])
        return np.diag([o, o, e[2, 2]])
    crs = {"KDP_a_Fdd2": spm.crystal("KDP_a_Fdd2", epsK1, epsK2, spm.d_from_voigt({k: v[0] for k, v in dK.items()}),
                                     spm.d_from_voigt({k: v[1] for k, v in dK.items()}),
                                     frame="Fdd2 calculation frame x || a_o, y || b_o, z || c", note="as computed"),
           "KDP_a_42m": spm.crystal("KDP_a_42m", uni(epsK1), uni(epsK2),
                                    spm.d_from_voigt({"d14": kt["d14_t"][0], "d25": kt["d25_t"][0], "d36": kt["d36_t"][0]}),
                                    spm.d_from_voigt({"d14": kt["d14_t"][1], "d25": kt["d25_t"][1], "d36": kt["d36_t"][1]}),
                                    frame="KDP tetragonal frame x_t || a_t, y_t || b_t, z || c", note="-42m projection")}
    no1, ne1 = spm.zernike(1.064)
    no2, ne2 = spm.zernike(0.532)
    crs["KDP_exp"] = spm.crystal("KDP_exp", np.diag([no1 ** 2, no1 ** 2, ne1 ** 2]), np.diag([no2 ** 2, no2 ** 2, ne2 ** 2]),
                                 spm.d_from_voigt({"d14": spm.KDP_D36_EXP, "d25": spm.KDP_D36_EXP, "d36": spm.KDP_D36_EXP}),
                                 frame="KDP tetragonal frame", note="experimental")
    fr = pt.FRAMES["SA_H2PO4"]
    samples = {"SA_H2PO4": (pt.load(os.path.join(ROOT, pt.SAMPLES["SA_H2PO4"][1]), "SA_H2PO4"),
                            "M4 production EVK (1116 bands), nband_sum 1012")}
    for n in (644, 1012, 1288):
        samples[f"SA_H2PO4_nb14_nbs{n}"] = (pt.load(os.path.join(A.nb14, f"optic_hse_nbs{n}_analysis.json"), "SA_H2PO4"),
                                            f"nb14 EVK (1420 bands), nband_sum {n}")
    for s, (r, note) in samples.items():
        crs[s] = build(s, r, fr, note)
    res = {}
    for name, cr in crs.items():
        res[name] = solve(cr)
        print(f"# {name}: done ({time.time() - t0:.0f} s)", flush=True)
    # regression vs pm_tables.json
    reg = {}
    for name in ("SA_H2PO4", "KDP_a_Fdd2", "KDP_a_42m", "KDP_exp"):
        a, b = res[name], ref["crystals"][name]
        reg[name] = max([abs(a["S_PM"] / b["S_PM"] - 1)] + [abs(a[t]["J"] / b[t]["J"] - 1) for t in ("I", "II")] +
                        [abs(a[t]["max_abs_d"]["value"] / b[t]["max_abs_d"]["value"] - 1) for t in ("I", "II")])
    rt = spm.ratio(res["SA_H2PO4"], res["KDP_a_Fdd2"])["total"]
    reg["SA_H2PO4/KDP_a_Fdd2 ratio"] = abs(rt / ref["ratio_table"]["SA_H2PO4"]["vs_KDP_a_Fdd2"] - 1)
    pk = powder_of(K)
    reg["SA_H2PO4 non-PM ratio"] = abs((powder_of(samples["SA_H2PO4"][0]) / pk) /
                                       ref["nonpm_powder_1064"]["SA_H2PO4"]["ratio_to_KDP_a"] - 1)
    if max(reg.values()) > 1e-9:
        sys.exit(f"[h2c_pm] STOP: regression vs pm_tables.json failed: {reg}")
    out = {}
    for s, (r, note) in samples.items():
        S = res[s]
        row = dict(note=note, nband_sum=r["optic_parameters"]["nband_sum"], max_abs_d_1064=r["chi2"]["at"]["1064"]["max_abs_d_pm_V"],
                   S_PM=S["S_PM"], delta_n_1064=S["delta_n_1064"])
        for t in ("I", "II"):
            mx = S[t]["max_abs_d"]
            row[f"type_{t}"] = dict(pm=S[t]["pm"], max_abs_d_eff=mx["value"] if mx else None,
                                    theta_deg=mx["theta_deg"] if mx else None, phi_deg=mx["phi_deg"] if mx else None,
                                    s_calc_frame=mx["s_calc_frame"] if mx else None, d_PM_rms=S[t]["d_PM_rms"],
                                    J=S[t]["J"], A=S[t]["A"])
        for k in ("KDP_a_Fdd2", "KDP_a_42m", "KDP_exp"):
            row[f"PM_ratio_vs_{k}"] = spm.ratio(S, res[k])["total"]
        row["nonPM_powder_ratio_vs_KDP_a"] = powder_of(r) / pk
        row["ratio_basis"] = ("like-for-like (production vs production KDP_a, NC scissor each)" if s == "SA_H2PO4" else
                              "SAMPLE-ONLY (nb14 band variant vs production KDP_a; no matched KDP_a band run)")
        out[s] = row
    P = print
    P("SA_H2PO4 H2C: phase matching at 1064 nm, IPA indices, d(1064) of the (R+AR)/2 route, NC scissor 0.044926 Ha; "
      f"frame {fr}; INFORMATION ONLY")
    P(f"regression vs analysis/quality_2026-11-17/pm_tables.json (M4 SA_H2PO4, KDP refs): max rel dev "
      f"{max(reg.values()):.1e} PASS; numerics Fibonacci {NFIB}, meridian nphi {NPHI}; {time.time() - t0:.0f} s")
    P(f"{'sample':>22} {'nbs':>5} {'max|d|':>7} {'I max|deff|':>11} {'I d_PM_rms':>10} {'II max|deff|':>12} "
      f"{'II d_PM_rms':>11} {'PM/KDPa':>8} {'PM/KDP42m':>9} {'PM/KDPexp':>9} {'nonPM/KDPa':>10}")
    for s, w in out.items():
        P(f"{s:>22} {w['nband_sum']:>5} {w['max_abs_d_1064']:>7.4f} {w['type_I']['max_abs_d_eff']:>11.4f} "
          f"{w['type_I']['d_PM_rms']:>10.4f} {w['type_II']['max_abs_d_eff']:>12.4f} {w['type_II']['d_PM_rms']:>11.4f} "
          f"{w['PM_ratio_vs_KDP_a_Fdd2']:>8.4f} {w['PM_ratio_vs_KDP_a_42m']:>9.4f} {w['PM_ratio_vs_KDP_exp']:>9.4f} "
          f"{w['nonPM_powder_ratio_vs_KDP_a']:>10.4f}")
    for s, w in out.items():
        P(f"  {s}: type I max at theta {w['type_I']['theta_deg']:.2f} phi {w['type_I']['phi_deg']:.2f}; type II at "
          f"theta {w['type_II']['theta_deg']:.2f} phi {w['type_II']['phi_deg']:.2f} ({w['ratio_basis']})")

    def ch(a, b, f):
        return (f(out[b]) - f(out[a])) / f(out[b])
    keys = {"type I max|d_eff|": lambda w: w["type_I"]["max_abs_d_eff"],
            "type II max|d_eff|": lambda w: w["type_II"]["max_abs_d_eff"],
            "type I d_PM_rms": lambda w: w["type_I"]["d_PM_rms"], "type II d_PM_rms": lambda w: w["type_II"]["d_PM_rms"],
            "PM ratio vs KDP_a_Fdd2": lambda w: w["PM_ratio_vs_KDP_a_Fdd2"],
            "non-PM ratio vs KDP_a": lambda w: w["nonPM_powder_ratio_vs_KDP_a"]}
    steps = {}
    for a, b in (("SA_H2PO4_nb14_nbs644", "SA_H2PO4_nb14_nbs1288"), ("SA_H2PO4_nb14_nbs1012", "SA_H2PO4_nb14_nbs1288"),
                 ("SA_H2PO4", "SA_H2PO4_nb14_nbs1012"), ("SA_H2PO4", "SA_H2PO4_nb14_nbs1288")):
        steps[f"{a} -> {b}"] = {k: ch(a, b, f) for k, f in keys.items()}
        P(f"step {a} -> {b}: " + ", ".join(f"{k} {100 * v:+.2f} %" for k, v in steps[f'{a} -> {b}'].items()))
    json.dump(dict(script="h2c_pm.py", imports=dict(pm_tables=pt.md5(os.path.join(ROOT, "analysis/quality_2026-11-17/pm_tables.py")),
                                                    san_phase_matched=pt.md5(pt.SPM_PATH)),
                   numerics=dict(nfib=NFIB, chunk=CHUNK, nphi=NPHI), regression=reg, samples=out,
                   steps=steps, runtime_s=time.time() - t0), open(A.json, "w"), indent=1)


if __name__ == "__main__":
    main()
