#!/usr/bin/env python3
"""powder_kdpb.py -- item 3.6 step C.1: SAN powder SHG ratio <d_par^2>(SA_NO3) / <d_par^2>(KDP) against KDP_b_ice
(and, as a cross-check of the code path, against KDP_a_Fdd2) for the optB88-geometry runs O1 and O2.

Why a wrapper: validation/optic1083/s18/san_powder_benchmark.py (efd951c4) accepts only KDP_a_Fdd2 as the reference
in its main(). As validation/optic1083/p6/kdpb_benchmarks.py did for production, its block(), dtensor(), MEASURED,
FACTOR and POINTS and scripts/optics_tools.py powder()/tensor() (1196a3fe; 40,000 Fibonacci-sphere field directions,
non-phase-matched <d_par^2> of the full Re d tensor, pm/V) are imported unchanged; main() is not called.

Regression first (STOP above 1e-12 relative; the largest deviation is recorded): the same code path on the production SA_NO3
analysis (results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json, 81730d4e) must reproduce
validation/optic1083/p6/kdpb_benchmarks.json powder_ratio['SA_NO3/KDP_b_ice'] (production 6.3807 at 1064 nm) and
validation/optic1083/s18/san_powder_benchmark.json (vs KDP_a: 5.9995) at 1064 nm, 1550 nm and the lowest omega; and
for every sample given, the KDP_a ratio must equal that of the san_powder_benchmark.py CLI output given with --cli.

Frames: each tensor in its own calculation frame (SA_NO3: x || a, y || b, z = x cross y, Cc, point group m;
KDP_b_ice: P2_12_12_1 ice-rule model, calculation frame = tetragonal frame; KDP_a_Fdd2: Fdd2 calculation frame); the
powder average is rotation-invariant. KDP keeps its production PBE-D3(BJ) geometry (KDP is not re-relaxed with
optB88), so a x KDP ratio of the optB88 SA_NO3 mixes geometries; the absolute <d_par^2> of SA_NO3 is same-protocol.

usage (repo mirror root as cwd):
  python -I reports/item36_20261129/c/powder_kdpb.py --sample O1 JSON CLI_JSON [--sample O2 ...] --out-json J --out-txt T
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
KEYS = [k for k, _ in spb.POINTS]
PROD = "results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json"
KDPB = "results/stage3/KDP_b_ice/production_ar1083/optic_hse_analysis.json"
KDPA = "results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json"
REF_KDPB = "validation/optic1083/p6/kdpb_benchmarks.json"
REF_KDPA = "validation/optic1083/s18/san_powder_benchmark.json"


def md5(p):
    return hashlib.md5(open(os.path.join(REPO, p), "rb").read()).hexdigest()


def load(path, want):
    r = json.load(open(os.path.join(REPO, path)))["results"][0]
    if r["system"]["name"] != want or r["chi2"]["route"] != "(R+AR)/2" or r["chi2"]["chi_scale"] != 0.5:
        sys.exit(f"[powder_kdpb] STOP: {path} is not the {want} (R+AR)/2 analysis")
    return r


def point(S, K, key, measured=True):
    bs, bk = spb.block(S, key), spb.block(K, key)
    ps, pps = spb.powder(spb.dtensor(bs["d_pm_V"], 0))
    pk, ppk = spb.powder(spb.dtensor(bk["d_pm_V"], 0))
    psi, _ = spb.powder(spb.dtensor(bs["d_pm_V"], 1))
    pki, _ = spb.powder(spb.dtensor(bk["d_pm_V"], 1))
    d36 = bk["kdp"]["d36_t"][0]
    r = ps / pk
    return dict(E_eV=bs["E_eV"], d_par2_sample=ps, d_par2_kdp=pk, d_perp2_sample=pps, d_perp2_kdp=ppk,
                d_eff_rms_sample=ps ** 0.5, d_eff_rms_kdp=pk ** 0.5, powder_ratio=r,
                powder_ratio_with_Im=(ps + psi) / (pk + pki), powder_ratio_perp=pps / ppk,
                ratio_to_measured=r / spb.MEASURED,
                within_factor_2=spb.MEASURED / spb.FACTOR <= r <= spb.MEASURED * spb.FACTOR,
                max_abs_d_sample=bs["max_abs_d_pm_V"], max_abs_d_component=bs["max_abs_d_component"], d36_t_Re_kdp=d36,
                max_abs_d_over_d36=bs["max_abs_d_pm_V"] / d36)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", nargs=3, action="append", required=True, metavar=("LABEL", "JSON", "CLI_JSON"))
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--out-txt", required=True)
    A = ap.parse_args()
    KB, KA, P = load(KDPB, "KDP_b_ice"), load(KDPA, "KDP_a_Fdd2"), load(PROD, "SA_NO3")
    rb = json.load(open(os.path.join(REPO, REF_KDPB)))["powder_ratio"]["SA_NO3/KDP_b_ice"]["points"]
    ra = json.load(open(os.path.join(REPO, REF_KDPA)))["points"]
    reg = {}
    for key in KEYS:
        pb, pa = point(P, KB, key), point(P, KA, key)
        reg[key] = dict(kdpb=[pb["powder_ratio"], rb[key]["powder_ratio"]], kdpa=[pa["powder_ratio"], ra[key]["powder_ratio"]],
                        kdpa_max_d_over_d36=[pa["max_abs_d_over_d36"], ra[key]["max_abs_d_over_d36"]])
    # exact on the machine that wrote the references (msi); here (piserver, aarch64) a summation-order difference
    # of the last bit is possible, so the limit is 1e-12 relative and the largest deviation is recorded
    regdev = max(abs(v[0] / v[1] - 1) for x in reg.values() for v in x.values())
    if regdev > 1e-12:
        sys.exit(f"[powder_kdpb] STOP: regression vs {REF_KDPB} / {REF_KDPA} failed (max rel dev {regdev}): {reg}")
    out = dict(script="reports/item36_20261129/c/powder_kdpb.py",
               imported=dict(san_powder_benchmark=dict(path="validation/optic1083/s18/san_powder_benchmark.py",
                                                       md5=md5("validation/optic1083/s18/san_powder_benchmark.py")),
                             optics_tools=dict(path="scripts/optics_tools.py", md5=md5("scripts/optics_tools.py"))),
               formula="<d_par^2> over 40,000 Fibonacci-sphere field directions of the full Re d tensor (pm/V)^2 "
                       "(scripts/optics_tools.py powder()); ratio = <d_par^2>(SA_NO3)/<d_par^2>(KDP); non-phase-matched",
               measured=dict(value=spb.MEASURED, window=[spb.MEASURED / spb.FACTOR, spb.MEASURED * spb.FACTOR],
                             source="Zhang et al., Chem. Sci. 2026, 17, 9930, Fig. 5c"),
               kdp=dict(KDP_b_ice=dict(json=KDPB, md5=md5(KDPB), scissor_Ha=KB["optic_parameters"]["scissor"],
                                       nband_sum=KB["optic_parameters"]["nband_sum"],
                                       frame="KDP tetragonal frame = calculation frame (P2_12_12_1, R = 1)"),
                        KDP_a_Fdd2=dict(json=KDPA, md5=md5(KDPA), scissor_Ha=KA["optic_parameters"]["scissor"],
                                        nband_sum=KA["optic_parameters"]["nband_sum"],
                                        frame="Fdd2 calculation frame; d36 in the tetragonal frame"),
                        geometry_note="KDP keeps its production PBE-D3(BJ) geometry: the x KDP ratios of the optB88 "
                                      "SA_NO3 mix geometries"),
               regression=dict(production_json=PROD, production_md5=md5(PROD), ref_kdpb=REF_KDPB, ref_kdpb_md5=md5(REF_KDPB),
                               ref_kdpa=REF_KDPA, ref_kdpa_md5=md5(REF_KDPA), values=reg, max_rel_dev=regdev, limit=1e-12),
               samples={})
    L = ["SAN powder SHG <d_par^2> ratio vs KDP_b_ice and KDP_a_Fdd2 (non-PM, 40,000 directions; Re d; each tensor in its "
         "own calculation frame; SA_NO3 frame x || a, y || b, z = x cross y, Cc, point group m)",
         f"regression: production SA_NO3 ({md5(PROD)[:8]}) vs KDP_b = {REF_KDPB} ({md5(REF_KDPB)[:8]}): " +
         ", ".join(f"{k} {reg[k]['kdpb'][0]!r}" for k in KEYS) + f"; vs KDP_a = {REF_KDPA} ({md5(REF_KDPA)[:8]}): " +
         ", ".join(f"{k} {reg[k]['kdpa'][0]!r}" for k in KEYS) + f": PASS (max rel dev {regdev:.1e}, limit 1e-12)",
         f"KDP_b_ice {KDPB} ({md5(KDPB)[:8]}, scissor {KB['optic_parameters']['scissor']} Ha, nband_sum "
         f"{KB['optic_parameters']['nband_sum']}); KDP_a_Fdd2 {KDPA} ({md5(KDPA)[:8]}); KDP geometry = production "
         f"PBE-D3(BJ) (mixed-geometry ratio for the optB88 sample)", ""]
    for lab, js, cli in A.sample:
        S = load(js, "SA_NO3")
        C = json.load(open(os.path.join(REPO, cli)))["points"]
        rec = dict(json=js, md5=md5(js), scissor_Ha=S["optic_parameters"]["scissor"],
                   nband_sum=S["optic_parameters"]["nband_sum"], cli_json=cli, cli_md5=md5(cli), vs_KDP_b_ice={},
                   vs_KDP_a_Fdd2={})
        for key in KEYS:
            rec["vs_KDP_b_ice"][key] = point(S, KB, key)
            pa = point(S, KA, key)
            if (pa["powder_ratio"], pa["max_abs_d_over_d36"]) != (C[key]["powder_ratio"], C[key]["max_abs_d_over_d36"]):
                sys.exit(f"[powder_kdpb] STOP: {lab} {key}: KDP_a code path differs from the CLI output {cli}")
            rec["vs_KDP_a_Fdd2"][key] = pa
        out["samples"][lab] = rec
        L.append(f"{lab}: {js} ({md5(js)[:8]}; scissor {rec['scissor_Ha']} Ha, nband_sum {rec['nband_sum']}); KDP_a code "
                 f"path = CLI {cli} ({md5(cli)[:8]}) exactly")
        for kdp in ("vs_KDP_b_ice", "vs_KDP_a_Fdd2"):
            L.append(f"  {kdp}: " + "; ".join(
                f"{k} {rec[kdp][k]['powder_ratio']:.4f} (<d_par^2> {rec[kdp][k]['d_par2_sample']:.5f}/"
                f"{rec[kdp][k]['d_par2_kdp']:.5f}; with Im {rec[kdp][k]['powder_ratio_with_Im']:.4f}; perp "
                f"{rec[kdp][k]['powder_ratio_perp']:.4f}; x{rec[kdp][k]['ratio_to_measured']:.3f} of 2.5; window "
                f"{'inside' if rec[kdp][k]['within_factor_2'] else 'OUTSIDE'}; max|d|/d36 {rec[kdp][k]['max_abs_d_over_d36']:.4f})"
                for k in KEYS))
    json.dump(out, open(A.out_json, "w"), indent=1)
    open(A.out_txt, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
