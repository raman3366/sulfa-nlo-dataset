#!/usr/bin/env python3
"""SAN benchmark (PLAN.md 6.6, HANDOVER Stage 3): predicted powder SHG of SA_NO3 relative to KDP computed with the
same protocol, compared with the measured 2.5 x KDP (Zhang et al., Chem. Sci. 2026, 17, 9930, doi:10.1039/d5sc09306f,
Fig. 5c: modified Kurtz-Perry, 1064 nm, 150-200 um).

Powder formula: scripts/optics_tools.py powder() and tensor(), imported unchanged: the orientational average
<d_par^2> = <(e . d : e e)^2> over 40,000 field directions e (Fibonacci sphere) of the full d tensor (Voigt d_il,
pm/V; components not given = 0), i.e. d_eff^2 of a non-phase-matched powder. Ratio = <d_par^2>(SA_NO3) /
<d_par^2>(KDP), the "x KDP" of optics_tools.py powder --ref. The average is rotation-invariant, so each tensor is used
in its own calculation frame (SA_NO3: x || a, y || b, z = x cross y, Cc; KDP_a: Fdd2 calculation frame).

d = Re d from the optic_analysis.py JSONs ((R+AR)/2 route, chi_scale 0.5), as validation/optic_wfk_route/cmp_routes.py
does; the Im d contribution (<|d_par|^2> = <Re^2> + <Im^2>) is reported for information. Points: 1064 nm (the
measurement wavelength), 1550 nm and the lowest optic energy 0.008163 eV ("static"). Also max|d|(SA_NO3) /
d36(KDP_a, tetragonal frame, Re), as the summary.csv ratio rows.

usage (msi py env; repo root as cwd):
  python -I validation/optic1083/s18/san_powder_benchmark.py SA_NO3_ANALYSIS.json KDP_ANALYSIS.json --out-json J --out-txt T
"""
import argparse
import json
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
sys.path.insert(0, os.path.join(REPO, "scripts"))
from optics_tools import powder, tensor  # noqa: E402

MEASURED = 2.5          # x KDP, Chem. Sci. 2026 Fig. 5c (150-200 um, 1064 nm)
FACTOR = 2.0            # HANDOVER Stage 3: "nitrate powder SHG within a factor of 2 of experiment"
POINTS = [("1064", "1064 nm"), ("1550", "1550 nm"), ("static", "lowest omega 0.008163 eV")]


def block(res, key):
    c = res["chi2"]
    return c["static"] if key == "static" else c["at"][key]


def dtensor(dpm, part):
    return tensor([f"{k}={v[part]!r}" for k, v in sorted(dpm.items()) if v[part] != 0.0])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("san")
    ap.add_argument("kdp")
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--out-txt", required=True)
    A = ap.parse_args()
    # self-test of the imported formula (optics_tools.py selftest): KDP-type 12/35, d33-only 1/7
    p, _ = powder(tensor(["d14=1", "d25=1", "d36=1"]))
    q, _ = powder(tensor(["d33=1"]))
    selftest = dict(kdp_type=p, kdp_type_exact=12 / 35, d33_only=q, d33_only_exact=1 / 7,
                    ok=abs(p - 12 / 35) < 1e-3 and abs(q - 1 / 7) < 1e-3)
    if not selftest["ok"]:
        raise SystemExit("optics_tools powder self-test failed")
    S = json.load(open(A.san))["results"][0]
    K = json.load(open(A.kdp))["results"][0]
    for r, want in ((S, "SA_NO3"), (K, "KDP_a_Fdd2")):
        if r["system"]["name"] != want or r["chi2"]["route"] != "(R+AR)/2" or r["chi2"]["chi_scale"] != 0.5:
            raise SystemExit(f"{want}: not the (R+AR)/2 route analysis: {r['system']['name']} {r['chi2']['route']}")
    out = dict(script="validation/optic1083/s18/san_powder_benchmark.py",
               formula="scripts/optics_tools.py powder(): <d_par^2> over 40,000 Fibonacci-sphere field directions of "
                       "the full Re d tensor (pm/V)^2; ratio = <d_par^2>(SA_NO3)/<d_par^2>(KDP_a)",
               selftest=selftest,
               inputs=dict(SA_NO3=dict(json=A.san, root=S["root"], scissor_Ha=S["optic_parameters"]["scissor"],
                                       nband_sum=S["optic_parameters"]["nband_sum"],
                                       frame="calculation frame x || a, y || b, z = x cross y (Cc, point group m)"),
                           KDP=dict(json=A.kdp, system="KDP_a_Fdd2", root=K["root"],
                                    scissor_Ha=K["optic_parameters"]["scissor"],
                                    nband_sum=K["optic_parameters"]["nband_sum"],
                                    frame="Fdd2 calculation frame (powder average is rotation-invariant); d36 in the "
                                          "tetragonal frame")),
               measured=dict(value=MEASURED, source="Zhang et al., Chem. Sci. 2026, 17, 9930-9937, "
                                                    "doi:10.1039/d5sc09306f, Fig. 5c and abstract (modified Kurtz-Perry, "
                                                    "1064 nm, 150-200 um, phase-matchable)",
                             window=[MEASURED / FACTOR, MEASURED * FACTOR],
                             criterion="HANDOVER Stage 3: within a factor of 2 of experiment"),
               points={})
    L = ["SAN powder SHG benchmark (PLAN 6.6; HANDOVER Stage 3)",
         f"formula: {out['formula']} (self-test KDP-type {p:.5f} vs {12 / 35:.5f}, d33-only {q:.5f} vs {1 / 7:.5f}: PASS)",
         f"SA_NO3: {A.san} (scissor {S['optic_parameters']['scissor']} Ha, nband_sum {S['optic_parameters']['nband_sum']})",
         f"KDP   : {A.kdp} (KDP_a_Fdd2, scissor {K['optic_parameters']['scissor']} Ha, nband_sum "
         f"{K['optic_parameters']['nband_sum']})",
         f"measured: {MEASURED} x KDP (Chem. Sci. 2026 Fig. 5c); window x/{FACTOR:g}: {MEASURED / FACTOR}-{MEASURED * FACTOR}",
         ""]
    for key, label in POINTS:
        bs, bk = block(S, key), block(K, key)
        ps, ps_perp = powder(dtensor(bs["d_pm_V"], 0))
        pk, pk_perp = powder(dtensor(bk["d_pm_V"], 0))
        ps_im, _ = powder(dtensor(bs["d_pm_V"], 1))
        pk_im, _ = powder(dtensor(bk["d_pm_V"], 1))
        d36 = bk["kdp"]["d36_t"][0]
        ratio = ps / pk
        pt = dict(E_eV_SA_NO3=bs["E_eV"], E_eV_KDP=bk["E_eV"],
                  SA_NO3=dict(d_par2=ps, d_perp2=ps_perp, d_eff_rms=ps ** 0.5, d_par2_Im_part=ps_im,
                              max_abs_d=bs["max_abs_d_pm_V"], max_abs_d_component=bs["max_abs_d_component"]),
                  KDP_a=dict(d_par2=pk, d_perp2=pk_perp, d_eff_rms=pk ** 0.5, d_par2_Im_part=pk_im, d36_t_Re=d36),
                  powder_ratio=ratio,
                  powder_ratio_complex=(ps + ps_im) / (pk + pk_im),
                  powder_ratio_perp=ps_perp / pk_perp,
                  ratio_to_measured=ratio / MEASURED,
                  within_factor_2=MEASURED / FACTOR <= ratio <= MEASURED * FACTOR,
                  max_abs_d_over_d36=bs["max_abs_d_pm_V"] / d36)
        out["points"][key] = pt
        L += [f"{label} (SA_NO3 {bs['E_eV']:.5f} eV, KDP {bk['E_eV']:.5f} eV):",
              f"  SA_NO3 <d_par^2> {ps:.5f} (pm/V)^2 (d_eff rms {ps ** 0.5:.4f} pm/V); <d_perp^2> {ps_perp:.5f}; "
              f"Im part {ps_im:.2e}",
              f"  KDP_a  <d_par^2> {pk:.5f} (pm/V)^2 (d_eff rms {pk ** 0.5:.4f} pm/V); <d_perp^2> {pk_perp:.5f}; "
              f"Im part {pk_im:.2e}; d36_t {d36:.4f} pm/V",
              f"  powder ratio <d_par^2>(SA_NO3)/<d_par^2>(KDP_a) = {ratio:.3f}  (with Im: {pt['powder_ratio_complex']:.3f}; "
              f"perp: {pt['powder_ratio_perp']:.3f})",
              f"  vs measured 2.5: x{ratio / MEASURED:.3f}; within a factor of 2: {'yes' if pt['within_factor_2'] else 'NO'}",
              f"  max|d| {bs['max_abs_d_pm_V']:.4f} ({bs['max_abs_d_component']}) / d36(KDP_a) {d36:.4f} = "
              f"{pt['max_abs_d_over_d36']:.3f}", ""]
    json.dump(out, open(A.out_json, "w"), indent=1)
    open(A.out_txt, "w").write("\n".join(L))
    print("\n".join(L))


if __name__ == "__main__":
    main()
