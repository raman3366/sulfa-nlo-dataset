#!/usr/bin/env python3
"""Candidate results/summary.csv rows for the LF chi(2) pilot step 1, KDP_a (information rows; not appended here).

  python3 -I make_step1_rows_candidate.py OUT.csv

Reads validation/lf_chi2_pilot/RESULT_step1_KDPa_mm2.json (apply_g4_mm2_step1.py) and RESULT_step1_KDPa.json
(analyse_step1.py) from the repo; every value is formatted from those files. Header and column order are taken from
results/summary.csv; csv.writer with lineterminator '\\r\\n'; git_commit = current short HEAD.
Verifier fixes (29 Nov 2026): notes carry the per-component band trend (rows 3 and 5), the component behind G10's
cross-component 'largest |d_IPA|', the tetragonal polar-part sign flip beside d36/d14 (row 1), and DECISION.md's record
wording ("explained ABINIT usepead-0 artefact; allowed components unchanged"). No value changed.
Ruling R3 (Anantha, 29 Nov 2026, reports/decisions/2026-11-29_DECISIONS.md) applied to the notes: R_LF,KP = 0.6999
(powder) is the salt-part reference (row 2), the ~20 % test is on the d ratio (not intensity), d36/d14 are shown beside
it (rows 1-2); G11 is kept as implemented with the sign flips stated (rows 1 and 3). No value changed.
"""
import csv
import json
import os
import subprocess
import sys

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
P = "validation/lf_chi2_pilot"


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    mm = json.load(open(os.path.join(REPO, P, "RESULT_step1_KDPa_mm2.json")))
    res = json.load(open(os.path.join(REPO, P, "RESULT_step1_KDPa.json")))
    with open(os.path.join(REPO, "results", "summary.csv"), newline="") as f:
        header = next(csv.reader(f))
    head = subprocess.run(["git", "-C", REPO, "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                          check=True).stdout.strip()
    rec = mm["R_LF_of_record"]
    b440 = mm["R_LF"]["440"]["full_mm2_projected"]
    pc, tv = b440["per_component_Fdd2"], b440["tetragonal_voigt"]
    g4 = mm["G4_record"]
    g10 = res["gates"]["G10_ipa_bands_reported"]
    pead = mm["R_LF"]["440"]["pead"]
    tr = rec["band_trend_220_330_440"]
    date = "2026-11-29"
    lot = ("ABINIT 10.0.3; LDA PW92 (ixc -1012) on both sides; PseudoDojo NC-SR LDA v0.4 (commit ed48f671); KDP_a "
           "PBE+D3(BJ) fixed-cell geometry; ecut 42 Ha; k 6x6x6 Gamma (112 half-BZ / 216 full-BZ); ngfft 96; no "
           "scissor; numerator full DFPT (usepead 0) projected onto mm2; denominator IPA optic 10.0.3 A1 route, "
           "nband_sum 440, static (R+AR)/2 = 2 chi(w1) - chi(2 w1)")
    src = (f"{P}/RESULT_step1_KDPa_mm2.json (apply_g4_mm2_step1.py on {P}/RESULT_step1_KDPa.json; inputs "
           "/root/sulfa-nlo-archive/lf_step1_KDPa_20261124/runs/main/dfpt/step1_k6.abo [snlo-s5:/data/runs/validation/"
           "lf_chi2_pilot/step1/main/dfpt] and /root/sulfa-nlo-archive/piserver/runs/validation/lf_chi2_pilot/step1/"
           "ipa/run/optic_ipa_nbs440_*-ChiTotRe.out [piserver:/data/runs/validation/lf_chi2_pilot/step1/ipa/run]; "
           "analysis msi:/data/runs/validation/lf_chi2_pilot/step1_analysis_20261129)")
    proj = (f"G4 decision 25 Nov (Anantha): full-route mm2-forbidden part {g4['k6_full_forbidden_rel']:.1e} of the "
            f"largest at 6^3 ({100 * g4['k6_forbidden_over_allowed']['113']:.3f} % of d15, "
            f"{100 * g4['k6_forbidden_over_allowed']['223']:.3f} % of d24, "
            f"{100 * g4['k6_forbidden_over_allowed']['333']:.2f} % of d33) projected out; G4 FAIL as written; "
            "explained ABINIT usepead-0 artefact; allowed components unchanged by the projection "
            f"(<= {g4['projection_allowed_change_max_abs_all_runs']:.1e} pm/V)")
    info = "INFORMATION (PLAN 6.5 LF pilot step 1; diagnostic at the LDA gap, not a go/no-go or production number)"
    # verifier 29 Nov: G10's 'largest |d_IPA|' is a max over components; name the component at each nband_sum
    vl = {"113": "d15", "223": "d24", "311": "d31", "322": "d32", "333": "d33"}
    ipa_nb = {n: res["ipa"]["optic"][n]["d_static"] for n in ("220", "330", "440")}
    big_c = [vl[max(vl, key=lambda c: abs(ipa_nb[n][c]))] for n in ("220", "330", "440")]
    bands = (f"G10 (reported): largest |d_IPA| ({'/'.join(big_c)} at nband_sum 220/330/440) "
             f"{100 * g10['change_220_to_440']:+.2f} % from nband_sum 220 to 440, "
             f"{100 * g10['change_330_to_440']:+.2f} % from 330 to 440")
    btc = rec["band_trend_per_component"]
    comp_trend = "nband_sum 220/330/440 per component: " + ", ".join(
        f"{vl[c]} " + "/".join(f"{x:.4f}" for x in btc[c]) for c in ("113", "311", "223", "322"))
    ipa_trend = "nband_sum 220/330/440 per component: " + ", ".join(
        f"{vl[c]} " + "/".join(f"{ipa_nb[n][c]:.6f}" for n in ("220", "330", "440"))
        for c in ("113", "311", "223", "322", "333")) + " pm/V"
    R3 = "Anantha ruling R3, 29 Nov 2026, reports/decisions/2026-11-29_DECISIONS.md"
    kp = f"{rec['R_LF_KP']:.4f}"
    assert kp == "0.6999", kp          # the value R3 names as the salt-part reference
    polar = ("tetragonal polar part DFPT/IPA: d31_t " f"{tv['d31']['d_num']:+.6f}/{tv['d31']['d_IPA']:+.6f}, d15_t "
             f"{tv['d15']['d_num']:+.6f}/{tv['d15']['d_IPA']:+.6f}, d33 {tv['d33']['d_num']:+.6f}/"
             f"{tv['d33']['d_IPA']:+.6f} pm/V, opposite signs (sign flips stated beside R_LF; G11 kept as implemented, {R3})")
    ref_kp = (f"REFERENCE for the salt part ({R3}): R_LF,KP {kp} (powder, frame-free) is the KDP_a reference of the Q3 "
              f"SA_NO3 salt part; the ~20 % test (PLAN 6.5) is on the d ratio T = R_LF,KP(SA_NO3)/R_LF,KP(KDP_a), not on the "
              f"intensity (T^2; KDP_a intensity ratio {b440['dpar2_num'] / b440['dpar2_IPA']:.4f}, information); d36/d14 "
              f"{rec['R_LF_d36']:.4f}/{rec['R_LF_d14']:.4f} shown beside it (row R_LF_static_LDA_d36_d14); PLAN 6.5 LF pilot "
              "step 1, at the LDA gap (no scissor)")
    fr_t = "tetragonal frame = R (-45 deg about c) x Fdd2 calculation frame (x||a_o y||b_o z||c)"
    fr_o = "Fdd2 calculation frame x||a_o y||b_o z||c (polar axis z)"
    rows = [
        ["KDP_a_Fdd2", "R_LF_static_LDA_d36_d14", f"{rec['R_LF_d36']:.4f}/{rec['R_LF_d14']:.4f}", "-", lot + "; " + fr_t,
         src, date, head,
         f"{info}; shown beside the salt-part reference R_LF,KP {kp} (powder; {R3}); R_LF = d_DFPT/d_IPA; d36 {tv['d36']['d_num']:.6f}/{tv['d36']['d_IPA']:.6f} pm/V, d14 "
         f"{tv['d14']['d_num']:.6f}/{tv['d14']['d_IPA']:.6f} pm/V (DFPT/IPA); nband_sum 220/330/440: d36 "
         + "/".join(f"{x:.4f}" for x in tr["R_LF_d36"]) + ", d14 " + "/".join(f"{x:.4f}" for x in tr["R_LF_d14"])
         + f"; PEAD numerator (R4): {pead['R_LF_d36']:.4f}/{pead['R_LF_d14']:.4f}; {polar}; {proj}"],
        ["KDP_a_Fdd2", "R_LF_static_LDA_KP_powder", f"{rec['R_LF_KP']:.4f}", "-", lot + "; powder average "
         "(scripts/optics_tools.powder, frame-independent)", src, date, head,
         f"{ref_kp}; R_LF,KP = (<d_par^2>_DFPT/<d_par^2>_IPA)^1/2, <d_par^2> {b440['dpar2_num']:.6f}/"
         f"{b440['dpar2_IPA']:.6f} (pm/V)^2; nband_sum 220/330/440: " + "/".join(f"{x:.4f}" for x in tr["R_LF_KP"])
         + f"; PEAD numerator (R4): {pead['R_LF_KP']:.4f}; {bands}; {proj}"],
        ["KDP_a_Fdd2", "R_LF_static_LDA_d15_d31_d24_d32",
         "/".join(f"{pc[c]['R_LF']:.4f}" for c in ("113", "311", "223", "322")), "-", lot + "; " + fr_o, src, date,
         head,
         f"{info}; per component d113/d311/d223/d322 (components >= 10 % of the largest DFPT |d|); d33 "
         f"({100 * pc['333']['num_rel_to_num_largest']:.1f} % of the largest DFPT |d|, outside the set): DFPT {pc['333']['d_num']:+.6f}, IPA {pc['333']['d_IPA']:+.6f} pm/V, "
         f"opposite signs; G11 kept as implemented ({R3}): signs of the four components PASS; sign flips stated: d33 (above) and the "
         f"tetragonal polar part (row R_LF_static_LDA_d36_d14); {comp_trend}; {bands}; {proj}"],
        ["KDP_a_Fdd2", "d_static_DFPT_LDA_full_mm2proj_d15_d24_d33",
         "/".join(f"{pc[c]['d_num']:.6f}" for c in ("113", "223", "333")), "pm/V",
         "ABINIT 10.0.3 nonlinear DFPT (optdriver 5, usepead 0, E-field triple); LDA PW92 (ixc -1012); PseudoDojo "
         "NC-SR LDA v0.4 (ed48f671); KDP_a PBE+D3(BJ) fixed-cell geometry; ecut 42 Ha; k 6x6x6 Gamma half BZ "
         "(kptopt 2, 112 k); ngfft 96; nband nocc (40); no scissor; " + fr_o, src, date, head,
         f"{info}; d15 = d31, d24 = d32 (permutation-symmetric by construction); {proj}; G8 4^3->6^3 and G9 42->48 Ha "
         "PASS; PEAD (DS8) " + "/".join(f"{pead['per_component_Fdd2'][c]['d_num']:.6f}" for c in ("113", "223", "333"))],
        ["KDP_a_Fdd2", "d_static_IPA_LDA_nbs440_d15_d31_d24_d32_d33",
         "/".join(f"{pc[c]['d_IPA']:.6f}" for c in ("113", "311", "223", "322", "333")), "pm/V",
         "ABINIT 10.0.3 optic (IPA, length gauge; A1 wfk_optics_fullbz route); LDA PW92 (ixc -1012); PseudoDojo NC-SR "
         "LDA v0.4 (ed48f671); KDP_a PBE+D3(BJ) fixed-cell geometry; ecut 42 Ha; k 6x6x6 Gamma (216 full-BZ); ngfft 96; "
         "nband_sum 440; scissor 0; static d = (2 chi(w1) - chi(2 w1))/2, w1 = "
         f"{mm['ipa_reparse']['440']['row_energies_eV'][0]:.6f} eV; run on piserver (ARM64, ARMCHK-T1A1 PASS 24 Nov); "
         + fr_o, src, date, head,
         f"{info}; d113/d311/d223/d322/d333; mm2-forbidden elements exactly 0 (all 18 computed); Kleinman d15/d31 "
         f"{res['reported']['R3_IPA_Kleinman_static']['440']['d15/d31 = d113/d311']:.4f}, d24/d32 "
         f"{res['reported']['R3_IPA_Kleinman_static']['440']['d24/d32 = d223/d322']:.4f}; {ipa_trend}; {bands}"],
    ]
    with open(sys.argv[1], "w", newline="") as f:
        w = csv.writer(f, lineterminator="\r\n")
        w.writerow(header)
        for r in rows:
            assert len(r) == len(header), (len(r), len(header))
            w.writerow(r)
    print(f"wrote {len(rows)} rows (+ header) to {sys.argv[1]}; git_commit {head}")


if __name__ == "__main__":
    main()
