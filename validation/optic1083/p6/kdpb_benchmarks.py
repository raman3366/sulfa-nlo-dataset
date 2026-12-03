#!/usr/bin/env python3
"""KDP_b_ice (P2_12_12_1 ice-rule model, plan 6.6 model (b)) on the 10.8.3 (R+AR)/2 route: benchmarks and ratios.

Inputs: the merged P6/P7 analyses results/stage3/KDP_b_ice/production_ar1083/optic_hse{,_plus300meV,_minus300meV}
_analysis.json (NC scissor 0.0642709 Ha -/+ 0.3 eV, nband_sum 880, one-component jobs merged as p6/SPLIT.md), with
KDP_a_Fdd2 (M6), SA_NO3 (S1-8) and SA_H2PO4 (M4) analyses of the same route (results/stage3/<ID>/production_ar1083/).
Every value is read from those JSONs; nothing is fitted.

1. KDP benchmarks (HANDOVER go/no-go: "KDP d36 within a factor of 2 of 0.39 pm/V and Delta n within +-30 %"; PLAN 6.6:
   d36 0.39 pm/V (literature 0.38-0.41), Delta n primary test at 532 nm 0.042 +-30 %): Re d36 in the KDP tetragonal
   frame (KDP_b: = calculation frame, R = 1; KDP_a: R (45 deg about c) x Fdd2 frame), Delta n = n_max - n_min (IPA).
2. "max|d| x KDP" (PLAN 6.6 / D7: "ratio >= 0.3 x KDP" must pass against the ordered models (a) and (b)): max|d| (the
   modulus of the complex d, sample calculation frame) / Re d36_t of KDP at the same point, as the summary.csv ratio
   rows and validation/optic1083/s18/san_powder_benchmark.py (max_abs_d_over_d36). Like-for-like: production vs
   production (NC scissors), and both scissors shifted by the same -/+0.3 eV; SAMPLE-ONLY: the sample shifted, KDP at
   its NC scissor (labelled).
3. SAN powder ratio against KDP_b: <d_par^2>(SA_NO3) / <d_par^2>(KDP), Re d, with block(), dtensor(), MEASURED,
   FACTOR and POINTS of validation/optic1083/s18/san_powder_benchmark.py and powder()/tensor() of
   scripts/optics_tools.py, all imported unchanged (that script's main() accepts only KDP_a_Fdd2 as the reference, so
   it is not called). Regression first: the same code path against KDP_a must reproduce san_powder_benchmark.json and
   the four +-0.3 eV files exactly (stop otherwise). SA_H2PO4 powder ratios are given for information (HANDOVER
   go/no-go column "powder SHG x computed KDP").

usage (msi py env; repo mirror root as cwd):
  python -I validation/optic1083/p6/kdpb_benchmarks.py --out-json validation/optic1083/p6/kdpb_benchmarks.json \
      --out-txt validation/optic1083/p6/kdpb_benchmarks.txt
"""
import argparse
import hashlib
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
SPB_PATH = os.path.join(REPO, "validation", "optic1083", "s18", "san_powder_benchmark.py")
_spec = importlib.util.spec_from_file_location("san_powder_benchmark", SPB_PATH)
spb = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(spb)   # imports scripts/optics_tools.py powder(), tensor() unchanged

S3 = "results/stage3"
VARIANTS = {"": "NC scissor (production)", "_plus300meV": "NC + 0.3 eV", "_minus300meV": "NC - 0.3 eV"}
JS = {sys_: {v: f"{S3}/{sys_}/production_ar1083/optic_hse{v}_analysis.json" for v in VARIANTS}
      for sys_ in ("KDP_b_ice", "KDP_a_Fdd2", "SA_NO3", "SA_H2PO4")}
FRAMES = {"KDP_b_ice": "KDP tetragonal frame = calculation frame (P2_12_12_1 ice-rule model, R = 1)",
          "KDP_a_Fdd2": "KDP tetragonal frame = R (45 deg about c) x Fdd2 calculation frame",
          "SA_NO3": "calculation frame x || a, y || b, z = x cross y (Cc, point group m)",
          "SA_H2PO4": "calculation frame x || a, y || b, z = x cross y (Pc, point group m)"}
S18 = "validation/optic1083/s18"
SPB_REF = {("", ""): f"{S18}/san_powder_benchmark.json",
           ("_plus300meV", ""): f"{S18}/san_powder_benchmark_plus300meV.json",
           ("_minus300meV", ""): f"{S18}/san_powder_benchmark_minus300meV.json",
           ("_plus300meV", "_plus300meV"): f"{S18}/san_powder_benchmark_plus300meV_vs_KDP_a_plus300meV.json",
           ("_minus300meV", "_minus300meV"): f"{S18}/san_powder_benchmark_minus300meV_vs_KDP_a_minus300meV.json"}
D36_EXP, D36_LIT = 0.39, (0.38, 0.41)     # pm/V, PLAN 6.6
DN532_EXP, DN_TOL = 0.042, 0.30            # PLAN 6.6 primary Delta n test (Zernike 1964), +-30 %
RULE = 0.3                                 # PLAN 6.6 / D7, HANDOVER go/no-go ">= 0.3 x KDP"
KEYS = [k for k, _ in spb.POINTS]          # 1064, 1550, static


def md5(p):
    return hashlib.md5(open(os.path.join(REPO, p), "rb").read()).hexdigest()


def load(path, want):
    r = json.load(open(os.path.join(REPO, path)))["results"][0]
    if r["system"]["name"] != want or r["chi2"]["route"] != "(R+AR)/2" or r["chi2"]["chi_scale"] != 0.5:
        sys.exit(f"[kdpb_benchmarks] STOP: {path} is not the {want} (R+AR)/2 analysis")
    return r


def d36(r, key):
    return spb.block(r, key)["kdp"]["d36_t"]


def powder_re(r, key):
    return spb.powder(spb.dtensor(spb.block(r, key)["d_pm_V"], 0))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--out-txt", required=True)
    A = ap.parse_args()
    R = {s: {v: load(p, s) for v, p in vs.items()} for s, vs in JS.items()}
    out = dict(script="validation/optic1083/p6/kdpb_benchmarks.py",
               imported=dict(san_powder_benchmark=dict(path=SPB_PATH[len(REPO) + 1:], md5=md5(SPB_PATH[len(REPO) + 1:])),
                             optics_tools=dict(path="scripts/optics_tools.py", md5=md5("scripts/optics_tools.py"))),
               inputs={s: {v or "NC": dict(json=p, md5=md5(p), scissor_Ha=R[s][v]["optic_parameters"]["scissor"],
                                           nband_sum=R[s][v]["optic_parameters"]["nband_sum"])
                           for v, p in vs.items()} for s, vs in JS.items()},
               frames=FRAMES)
    L = ["KDP_b_ice on the 10.8.3 (R+AR)/2 route: benchmarks and ratios (validation/optic1083/p6/kdpb_benchmarks.py)",
         "inputs (results/stage3/<ID>/production_ar1083/optic_hse{,_plus300meV,_minus300meV}_analysis.json):"]
    for s in JS:
        L.append(f"  {s}: " + "; ".join(f"{v or 'NC'} scissor {out['inputs'][s][v or 'NC']['scissor_Ha']} Ha, "
                                        f"nband_sum {out['inputs'][s][v or 'NC']['nband_sum']}, md5 "
                                        f"{out['inputs'][s][v or 'NC']['md5'][:8]}" for v in VARIANTS))
        L.append(f"     frame: {FRAMES[s]}")

    # ---- 0. regression of the imported powder code path against the recorded SAN vs KDP_a files (exact)
    reg = {}
    for (vs, vk), ref in SPB_REF.items():
        rj = json.load(open(os.path.join(REPO, ref)))["points"]
        for key in KEYS:
            ps, _ = powder_re(R["SA_NO3"][vs], key)
            pk, _ = powder_re(R["KDP_a_Fdd2"][vk], key)
            mine = (ps / pk, spb.block(R["SA_NO3"][vs], key)["max_abs_d_pm_V"] / d36(R["KDP_a_Fdd2"][vk], key)[0])
            theirs = (rj[key]["powder_ratio"], rj[key]["max_abs_d_over_d36"])
            reg[f"{ref}:{key}"] = dict(powder_ratio=[mine[0], theirs[0]], max_abs_d_over_d36=[mine[1], theirs[1]],
                                       equal=mine == theirs)
    if not all(x["equal"] for x in reg.values()):
        sys.exit(f"[kdpb_benchmarks] STOP: regression vs the s18 SAN files failed: {reg}")
    out["regression_vs_s18"] = dict(files=sorted(set(SPB_REF.values())), n_values=2 * len(reg), all_equal=True,
                                    detail=reg)
    L += ["", f"regression: the imported powder code against KDP_a reproduces the {len(SPB_REF)} s18 SAN files exactly "
              f"({2 * len(reg)} values: powder_ratio and max_abs_d_over_d36 at 1064 nm, 1550 nm, static): PASS"]

    # ---- 1. KDP benchmarks
    bm = {}
    L += ["", "1. KDP benchmarks (Re d36 in the KDP tetragonal frame, pm/V; Delta n = n_max - n_min, IPA, no lattice term)"]
    for s in ("KDP_b_ice", "KDP_a_Fdd2"):
        for v in VARIANTS:
            r = R[s][v]
            row = {}
            for key in KEYS:
                d = d36(r, key)
                b = spb.block(r, key)
                row[key] = dict(d36_t=d, d14_t=b["kdp"]["d14_t"], d25_t=b["kdp"]["d25_t"],
                                d36_over_0p39=d[0] / D36_EXP, abs_d36_over_0p39=abs(complex(*d)) / D36_EXP,
                                within_factor_2=D36_EXP / 2 <= d[0] <= 2 * D36_EXP,
                                in_literature_range=D36_LIT[0] <= d[0] <= D36_LIT[1])
            lin = r["linear"]["at"]
            dn = {k: lin[k]["delta_n"] for k in ("1064", "532", "546", "lowest_omega")}
            row["delta_n"] = dn
            row["delta_n_532_vs_0p042"] = dict(rel=dn["532"] / DN532_EXP - 1,
                                               within_30pct=abs(dn["532"] / DN532_EXP - 1) <= DN_TOL)
            bm[f"{s}{v}"] = row
            L.append(f"  {s}{v or ''} ({VARIANTS[v]}): " + "; ".join(
                f"{k} d36 {row[k]['d36_t'][0]:.4f} (d14 {row[k]['d14_t'][0]:.4f}, d25 {row[k]['d25_t'][0]:.4f}), "
                f"/0.39 = {row[k]['d36_over_0p39']:.3f}" for k in KEYS))
            L.append(f"      factor-2 window 0.195-0.78 at 1064 nm: {'PASS' if row['1064']['within_factor_2'] else 'FAIL'}"
                     f"; literature range 0.38-0.41: {'inside' if row['1064']['in_literature_range'] else 'outside'}"
                     f"; Delta n 1064 {dn['1064']:.5f}, 532 {dn['532']:.5f} ({100 * row['delta_n_532_vs_0p042']['rel']:+.1f} "
                     f"% vs 0.042: {'PASS' if row['delta_n_532_vs_0p042']['within_30pct'] else 'FAIL'} +-30 %), "
                     f"static {dn['lowest_omega']:.5f}")
    out["kdp_benchmarks"] = bm
    kb, ka = bm["KDP_b_ice"], bm["KDP_a_Fdd2"]
    out["KDP_b_over_KDP_a_d36"] = {k: kb[k]["d36_t"][0] / ka[k]["d36_t"][0] for k in KEYS}
    L.append("  KDP_b / KDP_a d36 (NC each): " + ", ".join(f"{k} {out['KDP_b_over_KDP_a_d36'][k]:.4f}" for k in KEYS))

    # ---- 2. max|d| / d36 ratios (rule >= 0.3 x KDP against (a) and (b))
    rat = {}
    L += ["", "2. max|d| (modulus of complex d) / Re d36_t(KDP), same protocol (10.8.3 (R+AR)/2); rule >= 0.3 x KDP"]
    for s in ("SA_NO3", "SA_H2PO4"):
        for vs in VARIANTS:
            for kdp in ("KDP_b_ice", "KDP_a_Fdd2"):
                for vk, basis in (((vs, "like-for-like"),) if vs == "" else ((vs, "like-for-like (both shifted)"),
                                                                            ("", "SAMPLE-ONLY (sample shifted, KDP at NC)"))):
                    row = {}
                    for key in KEYS:
                        b = spb.block(R[s][vs], key)
                        dk = d36(R[kdp][vk], key)[0]
                        row[key] = dict(max_abs_d=b["max_abs_d_pm_V"], component=b["max_abs_d_component"], d36_t=dk,
                                        ratio=b["max_abs_d_pm_V"] / dk, ge_0p3=b["max_abs_d_pm_V"] / dk >= RULE)
                    rat[f"{s}{vs}/{kdp}{vk}"] = dict(basis=basis, points=row)
                    L.append(f"  {s}{vs} / {kdp}{vk} [{basis}]: " + "; ".join(
                        f"{k} {row[k]['max_abs_d']:.4f} ({row[k]['component']}) / {row[k]['d36_t']:.4f} = "
                        f"{row[k]['ratio']:.3f}" for k in KEYS) + f"; >= 0.3: "
                        f"{'PASS' if all(row[k]['ge_0p3'] for k in KEYS) else 'FAIL'}")
    out["max_abs_d_over_d36"] = rat

    # ---- 3. powder <d_par^2> ratios against KDP_b (SAN benchmark; SA_H2PO4 information)
    pw = {}
    L += ["", "3. powder <d_par^2> ratio (Re d; scripts/optics_tools.py powder(), as s18/san_powder_benchmark.py); "
              f"SAN measured {spb.MEASURED} x KDP (Chem. Sci. 2026 Fig. 5c), window {spb.MEASURED / spb.FACTOR}-"
              f"{spb.MEASURED * spb.FACTOR}"]
    for s in ("SA_NO3", "SA_H2PO4"):
        for vs in VARIANTS:
            for kdp in ("KDP_b_ice", "KDP_a_Fdd2"):
                for vk, basis in (((vs, "like-for-like"),) if vs == "" else ((vs, "like-for-like (both shifted)"),
                                                                            ("", "SAMPLE-ONLY (sample shifted, KDP at NC)"))):
                    row = {}
                    for key in KEYS:
                        ps, pps = powder_re(R[s][vs], key)
                        pk, ppk = powder_re(R[kdp][vk], key)
                        psi, _ = spb.powder(spb.dtensor(spb.block(R[s][vs], key)["d_pm_V"], 1))
                        pki, _ = spb.powder(spb.dtensor(spb.block(R[kdp][vk], key)["d_pm_V"], 1))
                        row[key] = dict(d_par2_sample=ps, d_par2_kdp=pk, d_eff_rms_sample=ps ** 0.5, d_eff_rms_kdp=pk ** 0.5,
                                        powder_ratio=ps / pk, powder_ratio_with_Im=(ps + psi) / (pk + pki),
                                        powder_ratio_perp=pps / ppk)
                        if s == "SA_NO3":
                            row[key].update(ratio_to_measured=ps / pk / spb.MEASURED,
                                            within_factor_2=spb.MEASURED / spb.FACTOR <= ps / pk <= spb.MEASURED * spb.FACTOR)
                        else:
                            row[key].update(ge_0p3=ps / pk >= RULE)
                    pw[f"{s}{vs}/{kdp}{vk}"] = dict(basis=basis, points=row)
                    tail = (f"; SAN window at 1064 nm: {'inside' if row['1064']['within_factor_2'] else 'OUTSIDE'} "
                            f"(x{row['1064']['ratio_to_measured']:.2f} of 2.5)") if s == "SA_NO3" else \
                        f"; >= 0.3: {'PASS' if all(row[k]['ge_0p3'] for k in KEYS) else 'FAIL'}"
                    L.append(f"  {s}{vs} / {kdp}{vk} [{basis}]: " + "; ".join(
                        f"{k} {row[k]['powder_ratio']:.3f}" for k in KEYS) +
                        f" (1064 nm: with Im {row['1064']['powder_ratio_with_Im']:.3f}, perp "
                        f"{row['1064']['powder_ratio_perp']:.3f}; <d_par^2> {row['1064']['d_par2_sample']:.5f} / "
                        f"{row['1064']['d_par2_kdp']:.5f})" + tail)
    out["powder_ratio"] = pw
    out["kdp_powder_d_par2"] = {f"{k}{v}": {key: powder_re(R[k][v], key)[0] for key in KEYS}
                                for k in ("KDP_b_ice", "KDP_a_Fdd2") for v in VARIANTS}
    L.append("  KDP <d_par^2> (pm/V)^2: " + "; ".join(
        f"{k} " + ", ".join(f"{key} {val:.5f}" for key, val in d.items()) for k, d in out["kdp_powder_d_par2"].items()))
    json.dump(out, open(A.out_json, "w"), indent=1)
    open(A.out_txt, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
