#!/usr/bin/env python3
"""make_rows.py -- S2 track 'derived2' (3 Dec 2026): candidate results/summary.csv rows from derived2_values.json.
Stdlib only. No arithmetic beyond formatting: every value is a full-precision field of derived2_values.json (written by
compute_derived2.py on piserver), rounded once here; the value string must equal the one that independent_check.py
computed by its own route and rounding (independent_check.json "expected_row_values"), or the script stops.

Rows (39): the T^2 set (item 1), the Zhang 2026 frame-invariant set (item 2), the error-budget rows that the budget
table would otherwise print without a row (item 3; budget_map.md maps every budget entry), then the three rows added
after VERIFY.md (#37 the linear analogue of T at the HSE scissor, #38 max |d_par| over directions, #39 the SA_H2PO4
powder-ratio step 1012 -> 1288 on the nb14 EVK). Item 4 made no rows.

Writes, in this folder: candidate_rows.csv (header = results/summary.csv line 1; csv.writer(lineterminator='\\r\\n');
ASCII; date 2026-12-03; git_commit PENDING_COMMIT), candidate_rows_map.json (row -> derived2 fields and input rows) and
the row table between the ROWS markers of README.md.

Checks (every mode): md5 of derived2_values.json, independent_check.json, compute_derived2.py, independent_check.py;
results/summary.csv first 1099 lines md5 ee8449aa...; header; every row complete and ASCII, note without '[PENDING';
(system, quantity) unique, not anywhere in results/summary.csv and not in another analysis/s2_20261203/*/candidate_rows.csv;
independent_check.json all PASS and its expected value strings equal to the rows (same key set).

usage (paths resolved from this file):
  python3 -I make_rows.py              write candidate_rows.csv (PENDING_COMMIT), candidate_rows_map.json, README rows
  python3 -I make_rows.py --check      regenerate in memory; compare byte for byte with candidate_rows.csv (with the
                                       git_commit it carries), candidate_rows_map.json and the README row table
  python3 -I make_rows.py --commit H   --check, then verify that commit H holds every cited repository file with its
                                       md5 (this folder's generators and outputs, every input of derived2_values.json,
                                       results/summary.csv first 1099 lines), then stamp git_commit = H
"""
import argparse
import csv
import glob
import hashlib
import io
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
REL = "analysis/s2_20261203/derived2"
F_VAL, F_IC, F_COMP, F_ICPY, F_GEN = ("derived2_values.json", "independent_check.json", "compute_derived2.py",
                                      "independent_check.py", "make_rows.py")
F_CSV, F_MAP, F_README = "candidate_rows.csv", "candidate_rows_map.json", "README.md"
PINS = {F_VAL: "d45fe774ad843dec248926c065f593b6", F_IC: "5ea62fe8f3e8df08f4c2d3f3106ae8a6",
        F_COMP: "90a59bd8fe86f31d9eb23bf8e6e09de3", F_ICPY: "97604ec636a04beb9abb46c5f4a24fb9"}
DATE, PENDING = "2026-12-03", "PENDING_COMMIT"
SUMMARY, SUMMARY_LINES, SUMMARY_MD5 = "results/summary.csv", 1099, "e9da6ff2addd8b5ff142fc9621ddac94"
BEGIN = "<!-- ROWS:BEGIN (written by make_rows.py; do not edit by hand) -->"
END = "<!-- ROWS:END -->"


def stop(msg):
    sys.exit("STOP: " + msg)


def md5b(b):
    return hashlib.md5(b).hexdigest()


def md5f(path):
    with open(path, "rb") as fh:
        return md5b(fh.read())


def read_csv_text(text):
    return list(csv.reader(io.StringIO(text, newline="")))


for fn, m in PINS.items():
    if md5f(os.path.join(HERE, fn)) != m:
        stop(f"{fn}: md5 {md5f(os.path.join(HERE, fn))} != pinned {m}")
V = json.load(open(os.path.join(HERE, F_VAL)))
IC = json.load(open(os.path.join(HERE, F_IC)))
if IC["n_fail"] != 0 or IC["values_file"]["md5"] != PINS[F_VAL]:
    stop("independent_check.json: failures, or it checked another derived2_values.json")
if V["summary_csv"]["md5"] != SUMMARY_MD5 or IC["summary_csv"]["md5"] != SUMMARY_MD5:
    stop("summary.csv pin differs between the generator files")
GEN_MD5 = md5f(os.path.join(HERE, F_GEN))
IN = V["inputs"]


def m8(key):
    return IN[key]["md5"][:8]


def fx(x, n):
    return format(x, f".{n}f")


def sg(x, n):
    return format(x, f"+.{n}f")


ORIGIN = {
    "NO3": "snlo-s1:/data/runs/ar1083/SA_NO3/production_ar1083, optic c038e3cd; archive "
           "/root/sulfa-nlo-archive/skdt/s1/ar1083/SA_NO3/production_ar1083",
    "H2PO4": "msi:/data/runs/ar1083/SA_H2PO4/production_ar1083, optic c038e3cd; archive "
             "/root/sulfa-nlo-archive/msi/ar1083/SA_H2PO4/production_ar1083",
    "H2PO4_nb14": "snlo-s2:/data/runs/ar1083/SA_H2PO4/nb14_ar1083, one component per job, optic c038e3cd, merged by "
                  "validation/optic1083/h2c/MERGE_MAP_*.tsv; archive /root/sulfa-nlo-archive/skdt/s2/runs/ar1083/"
                  "SA_H2PO4/nb14_ar1083",
    "ClO4": "snlo-s4:/data/runs/conv/nb22/SA_ClO4/a8/runs, optic c038e3cd; archive "
            "/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs",
    "KDP_a": "piserver:/data/runs/ar1083/KDP_a_Fdd2/production_ar1083, ARM64 optic f311c739; archive "
             "/root/sulfa-nlo-archive/piserver/ar1083/KDP_a_Fdd2/production_ar1083",
    "KDP_b": "piserver:/data/runs/ar1083/KDP_b_ice/production_ar1083, ARM64 optic f311c739; archive "
             "/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083",
    "Q3": "analyse_q3.py 4332acf5 on msi; archive /root/sulfa-nlo-archive/msi/q3_analysis_ruling_20261201, runs "
          "/root/sulfa-nlo-archive/skdt3/s6/q3_SA_NO3/runs",
    "STEP1": "apply_g4_mm2_step1.py; runs /root/sulfa-nlo-archive/lf_step1_KDPa_20261124 and "
             "/root/sulfa-nlo-archive/piserver/runs/validation/lf_chi2_pilot/step1",
    "S18": "validation/optic1083/s18/san_powder_benchmark.py on msi, from the SA_NO3 and KDP_a_Fdd2 production "
           "optic JSONs",
    "P6": "validation/optic1083/p6/kdpb_benchmarks.py on msi, from the SA_NO3 and KDP_b_ice production optic JSONs",
    "KCONV": "route R, snlo-r5:/data/runs/conv/k45/SA_H2PO4 and results/stage3/SA_H2PO4/pbe_nosciss_nb2.4",
    "LFMAP": "analysis/s2_20261202/lf/make_lf_rows.py c25c2adf, the QE - ABINIT points of rows L844-L847, L305, "
             "L311 against L804-L809",
    "SHGV": "analysis/s2_20261202/shg/compute_shg.py 21f1177b on piserver (rows L694-L696)",
}


def src(key, origin_key=None, name=None):
    o = ORIGIN[origin_key or key]
    return f"{IN[key]['path'] if name is None else name} (md5 {m8(key)}; {o})"


def triple_src(key):
    """-0.3 eV / 0 / +0.3 eV optic JSONs of one system, each with its md5, then the run origin"""
    parts = [f"{IN[k]['path']} (md5 {m8(k)})" for k in (key + "_m", key, key + "_p")]
    return ", ".join(parts) + f" ({ORIGIN[key]})"


SUMMARY_SRC = f"results/summary.csv (first {SUMMARY_LINES} lines md5 {SUMMARY_MD5[:8]})"
PROV = None  # filled in build()


def build(commit):
    T, Z, SC, SP, B, K, Q = V["T"], V["zhang"], V["sciss"], V["spread"], V["band"], V["kconv"], V["qeab"]
    nic = IC["n_checks"]
    prov = (f"DERIVED ROW (S2-1 and the S2 follow-up row batch: reports/decisions/2026-12-02_S2_start.md, "
            f"reports/s2_20261202/ROW_BUILD_RULINGS.md): post-processing of archived files and summary.csv rows, no new "
            f"compute; value from full-precision JSON fields, rounded once; generator {REL}/{F_COMP} (md5 "
            f"{PINS[F_COMP][:8]}; piserver, numpy {V['numpy']}) -> {REL}/{F_VAL} (md5 {PINS[F_VAL][:8]}); rows "
            f"{REL}/{F_GEN} (md5 {GEN_MD5[:8]}); independent check {REL}/{F_ICPY} (md5 {PINS[F_ICPY][:8]}; stdlib: "
            f"exact pairing-sum powder average, explicit formulas, values printed in notes / RESULT files / the lf README "
            f"table / GONOGO_TABLE.md) -> {REL}/{F_IC} (md5 {PINS[F_IC][:8]}): {nic} checks PASS")
    rows, rmap = [], []

    def add(system, quantity, value, unit, lot, source, note, fields, inrows):
        rows.append([system, quantity, value, unit, lot, source, DATE, commit, note + "; " + prov])
        rmap.append({"system": system, "quantity": quantity, "value": value, "unit": unit,
                     "derived2_fields": fields, "input_rows": inrows})

    # ------------------------------------------------------------------ item 1: T^2 set (SA_NO3, vs KDP_a only)
    tv = T["variants_information"]
    t2v = {k: v ** 2 for k, v in tv["T_matched_band_fractions"].items()}
    lot_T = ("ABINIT 10.0.3; LDA PW92 (ixc -1012) on both sides; PseudoDojo NC-SR LDA v0.4; no scissor; static; "
             "numerator full nonlinear DFPT (usepead 0) projected onto the point group (m for SA_NO3, mm2 for "
             "KDP_a_Fdd2); denominator IPA optic 10.0.3 A1 route, static (R+AR)/2, nband_sum 924 / 440; "
             "R_LF,KP = (<d_par^2>_DFPT / <d_par^2>_IPA)^1/2 (powder average, frame-independent); "
             "T = R_LF,KP(SA_NO3) / R_LF,KP(KDP_a_Fdd2) (row L619); PBE+D3(BJ) fixed-cell geometries")
    src_T = "; ".join([src("Q3"), src("STEP1")])
    add("SA_NO3", "R_LF_static_LDA_KP_ratio_T_squared_to_KDP_a", fx(T["T_squared"], 4), "-",
        lot_T + "; this row: T^2", src_T,
        f"INFORMATION (PLAN 6.5 local-field pilot; diagnostic at the LDA gap, not a go/no-go or production number); "
        f"T^2 = (R_LF,KP(SA_NO3) / R_LF,KP(KDP_a))^2 = ({T['R_LF_SA_NO3']:.6f} / {T['R_LF_KDP_a']:.6f})^2 = "
        f"{T['T']:.6f}^2 = {T['T_squared']:.6f} (rows L618, L520, L619; RESULT_q3_SA_NO3.json "
        f"R8_section_6_5_test.T_KP_squared_powder_intensity_factor reproduced to 1e-15); the factor by which the "
        f"static LDA local fields change the SA_NO3 / KDP_a powder intensity ratio <d_par^2> (intensity is quadratic "
        f"in d; T is the d-amplitude ratio, on which the PLAN 6.5 test is made, Anantha ruling R3: |T - 1| = "
        f"{T['abs_T_minus_1']:.4f}); against KDP_a_Fdd2 only (no KDP_b local-field chi(2) exists); printed so far in "
        f"the L619 note ('T^2 = 0.5645'); variants (information): T at matched band fractions 693/330 and 462/220 "
        f"{tv['T_matched_band_fractions']['693/330']:.4f} / {tv['T_matched_band_fractions']['462/220']:.4f} "
        f"(T^2 {t2v['693/330']:.4f} / {t2v['462/220']:.4f}), T with both PEAD numerators {tv['T_PEAD_both']:.4f} "
        f"(T^2 {tv['T_PEAD_both'] ** 2:.4f})",
        ["T.T_squared", "T.T", "T.R_LF_SA_NO3", "T.R_LF_KDP_a"], [618, 520, 619])
    est_name = "powder_SHG_x_KDP_1064nm_LF_static_T2_scaled_estimate_production_ar1083"
    lot_est = ("ESTIMATE: IPA powder ratio <d_par^2>(SA_NO3) / <d_par^2>(KDP_a_Fdd2) at 1064 nm (row L187: ABINIT "
               "10.8.3 optic (IPA), do_antiresonant .FALSE., SHG = (R+AR)/2; NC HSE scissors 0.0597507 / 0.0665493 "
               "Ha; nband_sum 924 / 440; scripts/optics_tools.py powder(), 40,000 Fibonacci directions of the full "
               "Re d tensor; rotation-invariant) multiplied by T^2 (static LDA local-field ratio of the nonlinear "
               "DFPT pilot, ABINIT 10.0.3, no scissor; rows L619 and R_LF_static_LDA_KP_ratio_T_squared_to_KDP_a); "
               "PBE+D3(BJ) fixed-cell geometries")
    src_est = "; ".join([src("S18"), src("Q3"), src("NO3", "NO3"), src("KDP_a", "KDP_a")])
    add("SA_NO3", est_name, fx(T["T2_scaled_vs_KDP_a"], 2), "x KDP", lot_est, src_est,
        f"ESTIMATE, not a local-field chi(2) calculation at 1064 nm: value = P_IPA x T^2 = "
        f"{T['powder_ratio_IPA_vs_KDP_a_1064']:.6f} x {T['T_squared']:.6f} = {T['T2_scaled_vs_KDP_a']:.6f} "
        f"(P_IPA = san_powder_benchmark.json points.1064.powder_ratio, the L187 source, recomputed from the archived "
        f"optic JSONs to 1e-12; T^2 from RESULT_q3_SA_NO3.json); assumptions: (1) the static, no-scissor LDA "
        f"local-field factor applies unchanged at 1064 nm and with the HSE scissor (the pilot has neither; for the "
        f"frequency, see the static-point variant below; for the gap, the linear evidence: rows "
        f"R_LF_static_LDA_KP_ratio_T_indicative_gap_bound_R1_xx_yy_zz (the about 3 % indicative bound) and "
        f"R_LF_linear_PBE_ratio_T_lin_to_KDP_a_rel_change_sciss0_to_HSE_xx_yy_zz, where the linear analogue of T "
        f"rises by {min(T['R7_T_lin'][a]['rel_change_pct'] for a in ('xx', 'yy', 'zz')):.1f} to "
        f"{max(T['R7_T_lin'][a]['rel_change_pct'] for a in ('xx', 'yy', 'zz')):.1f} % at the HSE scissor; if the "
        f"chi(2) factor followed it, T and this estimate would be larger, not smaller; that transfer is not "
        f"computed); (2) one uniform factor for the whole tensor (the powder-level T is the only frame-free choice; "
        f"the per-component R_LF differ and d11 changes sign, row L620); (3) the 10.0.3 LDA pilot transfers to the "
        f"10.8.3 PBE production protocol (RESULT_q3 R6: every linear LDA vs PBE difference <= 3 %, no transfer limit "
        f"stated); (4) against KDP_a_Fdd2 only (no KDP_b local-field chi(2), so no T^2-scaled ratio vs KDP_b is "
        f"made); the computed quantity is the non-phase-matched <d_par^2> ratio while the measurement is "
        f"phase-matchable (L188; the phase-matched rows L688, L215, L216 are other quantities); variants "
        f"(information, same formula): T at matched band fractions 693/330 and 462/220 give "
        f"{tv['T2_scaled_matched_band_fractions']['693/330']:.3f} / "
        f"{tv['T2_scaled_matched_band_fractions']['462/220']:.3f}, T with both PEAD numerators "
        f"{tv['T2_scaled_PEAD_both']:.3f}; static-point variant (both factors static: P_IPA at the lowest omega "
        f"{tv['static_point_E_eV']} eV, {tv['powder_ratio_IPA_vs_KDP_a_static_point']:.6f} (san_powder_benchmark.json "
        f"points.static; L187 note 'lowest omega 5.02'), x T^2) {tv['T2_scaled_static_point']:.3f}; the IPA ratio "
        f"itself is L187 (6.00); no benchmark verdict is drawn from "
        f"this estimate (go/no-go Q1, reports/decisions/2026-11-29_DECISIONS.md, stands)",
        ["T.T2_scaled_vs_KDP_a", "T.powder_ratio_IPA_vs_KDP_a_1064", "T.T_squared",
         "T.variants_information", "T.R7_T_lin"], [187, 618, 520, 619, 620, 188])
    add("SA_NO3", "powder_SHG_x_KDP_1064nm_LF_static_T2_scaled_estimate_over_measured_production_ar1083",
        fx(T["T2_scaled_vs_KDP_a_over_measured"], 2), "-",
        f"ratio of the estimate (row {est_name}) to the measured powder SHG 2.5 x KDP (row L188; Zhang et al., "
        f"Chem. Sci. 2026, 17, 9930, modified Kurtz-Perry, 1064 nm, 150-200 um)", src_est + "; " + SUMMARY_SRC + " L188",
        f"ESTIMATE / measurement = {T['T2_scaled_vs_KDP_a']:.6f} / {T['measured']} = "
        f"{T['T2_scaled_vs_KDP_a_over_measured']:.6f}; the assumptions of the estimate row apply (static LDA T^2 as "
        f"one uniform factor; against KDP_a_Fdd2 only; a non-phase-matched average against a phase-matchable "
        f"measurement); the IPA ratio over the measurement is row powder_SHG_x_KDP_1064nm_over_measured_production_"
        f"ar1083 (2.40); no benchmark verdict is drawn (go/no-go Q1 stands)",
        ["T.T2_scaled_vs_KDP_a_over_measured", "T.measured"], [187, 188, 619])
    add("SA_NO3", "powder_SHG_x_KDP_1064nm_over_measured_production_ar1083",
        fx(T["IPA_vs_KDP_a_over_measured"], 2), "-",
        "ratio of the IPA powder ratio vs KDP_a_Fdd2 at 1064 nm (row L187; ABINIT 10.8.3 optic (IPA), "
        "do_antiresonant .FALSE., SHG = (R+AR)/2; NC HSE scissors; nband_sum 924 / 440; <d_par^2> by "
        "scripts/optics_tools.py powder()) to the measured 2.5 x KDP (row L188)",
        src("S18") + "; " + SUMMARY_SRC + " L188",
        f"P_IPA / 2.5 = {T['powder_ratio_IPA_vs_KDP_a_1064']:.6f} / {T['measured']} = "
        f"{T['IPA_vs_KDP_a_over_measured']:.6f} (san_powder_benchmark.json points.1064.ratio_to_measured, "
        f"reproduced); printed so far in the L187 note ('computed / measured = 2.40') and in "
        f"reports/gonogo/GONOGO_TABLE.md (md5 2b52a6af; '2.40 x measured'); IPA, no local fields; a non-phase-matched "
        f"average against a phase-matchable measurement; the go/no-go verdict is L187's (Q1)",
        ["T.IPA_vs_KDP_a_over_measured"], [187, 188])
    add("SA_NO3", "powder_SHG_x_KDP_b_1064nm_over_measured_production_ar1083",
        fx(T["IPA_vs_KDP_b_over_measured"], 2), "-",
        "ratio of the IPA powder ratio vs KDP_b_ice at 1064 nm (row L203; ABINIT 10.8.3 optic (IPA), "
        "do_antiresonant .FALSE., SHG = (R+AR)/2; NC HSE scissors 0.0597507 / 0.0642709 Ha; nband_sum 924 / 880; "
        "<d_par^2> by scripts/optics_tools.py powder()) to the measured 2.5 x KDP (row L188)",
        src("P6") + "; " + SUMMARY_SRC + " L188",
        f"P_IPA(KDP_b) / 2.5 = {T['powder_ratio_IPA_vs_KDP_b_1064']:.6f} / {T['measured']} = "
        f"{T['IPA_vs_KDP_b_over_measured']:.6f} (kdpb_benchmarks.json powder_ratio['SA_NO3/KDP_b_ice']"
        f".points.1064.ratio_to_measured, reproduced); printed so far in reports/gonogo/GONOGO_TABLE.md (md5 "
        f"2b52a6af; '2.55 x measured'); IPA, no local fields; a non-phase-matched average against a phase-matchable "
        f"measurement",
        ["T.IPA_vs_KDP_b_over_measured"], [203, 188])
    r7 = T["R7_indicative_gap_bound_R1_difference_pct"]
    rs_, rk_ = T["R7_change_rel_SA_NO3_pct"], T["R7_change_rel_KDP_a_pct"]
    tl = T["R7_T_lin"]
    AX = ("xx", "yy", "zz")
    lot_R7 = ("linear evidence (PBE, ABINIT 10.0.3 DFPT eps_inf and IPA optic): R1 = (eps_IPA(w1) - 1)/(eps_DFPT - 1), "
              "IPA over local-field (R1 > 1; the linear analogue of R_LF is 1/R1), at the NC HSE scissor against "
              "scissor 0 (RESULT_q3_SA_NO3.json R7 statement; w1 = 0.008163 eV), for SA_NO3 (results/stage5/SA_NO3/"
              "eps_inf_lf_vs_ipa.json) and KDP_a_Fdd2 (results/stage5/KDP_a_Fdd2/s5_nc/eps_inf_lf_vs_ipa.json); "
              "diagonal components xx/yy/zz, each in its crystal's calculation frame (SA_NO3 x||a, y||b, z = x cross "
              "y, Cc; KDP_a Fdd2 x||a_o, y||b_o, z||c)")
    add("SA_NO3", "R_LF_static_LDA_KP_ratio_T_indicative_gap_bound_R1_xx_yy_zz",
        "/".join(fx(r7[a], 2) for a in AX), "%/%/%",
        lot_R7 + "; this row: the difference of the relative changes of R1, SA_NO3 minus KDP_a", src("Q3"),
        f"INDICATIVE GAP BOUND on T (the wording of RESULT_q3 R7 and of the L619 note), not T computed with the "
        f"scissor (the third-order DFPT term carries no scissor in ABINIT): value per axis label = 100 "
        f"[(R1_hse/R1_sciss0 - 1)(SA_NO3) - (R1_hse/R1_sciss0 - 1)(KDP_a)] = "
        + " / ".join(f"({rs_[a]:.2f} - ({rk_[a]:.2f}))" for a in AX) +
        " %; R1 is IPA over local-field, so the negative sign is the sign of the R1 difference, NOT the direction of "
        "T: R1 falls at the HSE scissor on both sides, more in SA_NO3, i.e. the linear local-field reduction weakens "
        "more in SA_NO3 than in KDP_a, and the linear analogue of T rises (row R_LF_linear_PBE_ratio_T_lin_to_KDP_a_"
        "rel_change_sciss0_to_HSE_xx_yy_zz, " + "/".join(sg(tl[a]["rel_change_pct"], 2) for a in AX) + " %); the "
        "magnitude (about 3 %) is the indicative bound that RESULT_q3 R7 and DESIGN_Q3_SA_NO3.md R7 attach to the "
        "scissor-0 T ('the salt's scissor-0 R_LF carries a few % more gap uncertainty'); whether the chi(2) "
        "local-field factor follows the linear one is not computed; the labels pair components of two different "
        "crystal frames, so the triple is a range, not a tensor; RESULT_q3_SA_NO3.json R7_gap_evidence_linear."
        "indicative_bound_on_T_rel; printed so far in the L619 note ('R7 indicative gap bound on T ... "
        "-3.33/-3.67/-2.90 %'); read with T (L619) and T^2 (row R_LF_static_LDA_KP_ratio_T_squared_to_KDP_a); "
        "renamed after analysis/s2_20261203/derived2/VERIFY.md (md5 c902f8ce) fix F-1 (earlier candidate name "
        "R_LF_static_LDA_KP_ratio_T_indicative_scissor_change_xx_yy_zz, same value)",
        ["T.R7_indicative_gap_bound_R1_difference_pct", "T.R7_change_rel_SA_NO3_pct", "T.R7_change_rel_KDP_a_pct"],
        [619])

    # ------------------------------------------------------------------ item 2: Zhang 2026 invariants (SA_NO3)
    zi, oi = Z["invariants"], Z["ours"]["invariants"]
    rr, rng, rrng = Z["ratios_zhang_over_ours"], Z["rounding_range_5pow6_grid"], Z["ratio_rounding_range"]
    var = Z["ratios_zhang_over_ours_variants"]
    comps = ", ".join(f"{c} {v[1]:+.2f}" for c, v in Z["components_rows"].items())
    lot_Z = ("derived from literature values: Zhang et al. 2026 (Chem. Sci. 17, 9930-9937, doi:10.1039/d5sc09306f) "
             "computed SA_NO3 d_il at 1064 nm (ABINIT, 'density functional perturbation theory and Sharma's sum "
             "formalism', ESI p. S6; Cartesian frame not stated), rows L1082-L1087; Kleinman completion for point "
             "group m with the mirror normal along y (y || b inferred, reports/s2_20261202/literature/"
             "L1_zhang2026_san.md section 2.2): d26 = d12, d35 = d13, d31 = d15, d32 = d24; D = Kleinman "
             "symmetrisation (here the completed tensor itself), t_i = sum_j D_ijj; |D1| = sqrt(3/5) |t| (l = 1, "
             "vector part); |D3|^2 = |D|^2 - |D1|^2 (l = 3, septor part); <d_par^2> = (2 |D|^2 + 3 |t|^2)/35 exactly; "
             "the definitions of rows L694-L696; rotation-invariant: independent of the unknown in-plane axes, the "
             "axis senses and the absolute structure")
    src_Z = f"{SUMMARY_SRC} L1082-L1087 (literature rows; analysis/s2_20261202/literature/lit_values.json md5 {m8('LITV')})"
    zcav = ("computed by us from literature values (Zhang et al.'s six printed components " + comps + " pm/V), not our "
            "calculation of the tensor and not a value printed by Zhang et al.; frame-invariant comparison only "
            "(default D-4); assumption: their six numbers are the Kleinman-independent set of point group m in a "
            "Cartesian frame with y || b (the only frame consistent with the set, L1 section 2.2); if they did not "
            "impose Kleinman symmetry and printed only first members (ABINIT 111, 122, 133, 113, 223, 333; L1 item "
            "3), the completion is an assumption (see the Kleinman-member variant rows)")

    def zrng(key, n):
        return f"input-rounding range (each printed component +/-0.005 pm/V, 5^6 grid) {fx(rng[key][0], n)} to " \
               f"{fx(rng[key][1], n)}"

    ZS = "_1064nm_calc_Zhang2026_Kleinman_completed"
    add("SA_NO3", "d_par_sq_powder" + ZS, fx(zi["powder_par_exact"], 5), "(pm/V)^2", lot_Z + "; this row: <d_par^2>",
        src_Z,
        f"{zcav}; |D|^2 = {zi['norm_D'] ** 2:.6f}, |t|^2 = {sum(x * x for x in zi['t']):.6f} (pm/V)^2; <d_par^2> = "
        f"{zi['powder_par_exact']:.6f} (40,000-direction Fibonacci average {zi['powder_par_fib']:.6f}); "
        f"{zrng('powder_par_exact', 5)}; ours (L694) 0.37325; ratio row d_par_sq_powder_1064nm_ratio_Zhang2026_over_"
        f"production_ar1083",
        ["zhang.invariants.powder_par_exact", "zhang.rounding_range_5pow6_grid.powder_par_exact"],
        [1082, 1083, 1084, 1085, 1086, 1087, 694])
    add("SA_NO3", "d_eff_rms_par_powder" + ZS, fx(Z["d_eff_rms_par"], 4), "pm/V",
        lot_Z + "; this row: d_eff,rms = <d_par^2>^1/2", src_Z,
        f"{zcav}; sqrt({zi['powder_par_exact']:.6f}) = {Z['d_eff_rms_par']:.6f} pm/V; {zrng('d_eff_rms', 4)}; ours "
        f"(L635) 0.6109; Zhang et al. print d_eff 0.94 pm/V (L1088), which is not this quantity (their d_eff formula "
        f"is not stated)",
        ["zhang.d_eff_rms_par", "zhang.rounding_range_5pow6_grid.d_eff_rms"], [1082, 1083, 1084, 1085, 1086, 1087, 635,
                                                                             1088])
    add("SA_NO3", "d_Kleinman_sym_vector_part_norm" + ZS, fx(zi["norm_vector_part"], 4), "pm/V",
        lot_Z + "; this row: |D1|", src_Z,
        f"{zcav}; t = ({zi['t'][0]:.4f}, 0, {zi['t'][2]:.4f}) pm/V in their frame (t_x = d11 + d12 + d13, t_z = d15 + "
        f"d24 + d33 under the completion); |D1| = sqrt(3/5) |t| = {zi['norm_vector_part']:.6f}; "
        f"{zrng('norm_vector_part', 4)}; ours (L695) 0.6080",
        ["zhang.invariants.norm_vector_part", "zhang.invariants.t"], [1082, 1083, 1084, 1085, 1086, 1087, 695])
    add("SA_NO3", "d_Kleinman_sym_septor_part_norm" + ZS, fx(zi["norm_septor_part"], 4), "pm/V",
        lot_Z + "; this row: |D3|", src_Z,
        f"{zcav}; |D| = {zi['norm_D']:.6f}, |D3| = sqrt(|D|^2 - |D1|^2) = {zi['norm_septor_part']:.6f}; "
        f"{zrng('norm_septor_part', 4)}; ours (L696) 2.2887; equal septor norms do not imply equal septor parts "
        f"(a norm is one number of the l = 3 part)",
        ["zhang.invariants.norm_septor_part", "zhang.invariants.norm_D"], [1082, 1083, 1084, 1085, 1086, 1087, 696])
    add("SA_NO3", "d_Kleinman_sym_vector_to_septor_norm_ratio" + ZS, fx(zi["vector_to_septor"], 3), "-",
        lot_Z + "; this row: |D1| / |D3|", src_Z,
        f"{zcav}; {zi['norm_vector_part']:.6f} / {zi['norm_septor_part']:.6f} = {zi['vector_to_septor']:.6f}; a "
        f"scale-free shape invariant: unchanged by any rotation, axis inversion or absolute-structure change and by "
        f"any uniform factor (for example chi vs d, a factor 2); ours row d_Kleinman_sym_vector_to_septor_norm_ratio_"
        f"1064nm_production_ar1083",
        ["zhang.invariants.vector_to_septor"], [1082, 1083, 1084, 1085, 1086, 1087])
    lot_O = ("ABINIT 10.8.3 optic (IPA, length gauge), do_antiresonant .FALSE., SHG = (R+AR)/2 (chi_scale 0.5); NC HSE "
             "scissor 0.0597507 Ha; nband_sum 924; k 5x5x4; PBE+D3(BJ) fixed-cell geometry at the X-ray cell (COD "
             "1577091); calculation frame x||a, y||b, z = x cross y (Cc, point group m); Re d at 1064 nm, all 10 "
             "m-allowed components; D, |D1|, |D3| as rows L694-L696")
    add("SA_NO3", "d_Kleinman_sym_vector_to_septor_norm_ratio_1064nm_production_ar1083", fx(oi["vector_to_septor"], 3),
        "-", lot_O + "; this row: |D1| / |D3|", src("NO3") + "; " + src("SHGV", name=IN["SHGV"]["path"]),
        f"{oi['norm_vector_part']:.6f} / {oi['norm_septor_part']:.6f} = {oi['vector_to_septor']:.6f} (rows L695 / "
        f"L696, recomputed from the archived optic JSON and checked against shg_values.json to 1e-12); a scale-free "
        f"shape invariant (rotation-, sense- and scale-independent); Kleinman-member variants (information): "
        f"{Z['ours']['variant_first_members']['vector_to_septor']:.3f} (first members) / "
        f"{Z['ours']['variant_second_members']['vector_to_septor']:.3f} (second members); Zhang 2026 counterpart: row "
        f"d_Kleinman_sym_vector_to_septor_norm_ratio{ZS}",
        ["zhang.ours.invariants.vector_to_septor"], [694, 695, 696])
    lot_R = ("ratio of frame-invariant quantities, Zhang et al. 2026 components (rows L1082-L1087, Kleinman-completed "
             "as in the rows ..." + ZS + ") over our production tensor (" + lot_O + "); the same definitions on both "
             "sides")
    src_R = src_Z + "; " + src("NO3")
    for q, key, rk, lrow, ours_row, n_ in (
            ("d_par_sq_powder", "powder_par_exact", "d_par_sq", 694, "0.37325", 5),
            ("d_Kleinman_sym_vector_part_norm", "norm_vector_part", "vector", 695, "0.6080", 4),
            ("d_Kleinman_sym_septor_part_norm", "norm_septor_part", "septor", 696, "2.2887", 4)):
        extra = {
            "d_par_sq": f"; the 40,000-direction Fibonacci ratio is {rr['d_par_sq_fib']:.6f}",
            "vector": "; a change of frame (any rotation, axis inversion or absolute-structure change) leaves both "
                      "norms unchanged and so cannot bring this ratio to 1; a uniform factor (for example chi vs d) "
                      "would scale the vector and septor norms alike, while the septor ratio is "
                      f"{rr['septor']:.3f} (row d_Kleinman_sym_septor_part_norm_1064nm_ratio_Zhang2026_over_"
                      f"production_ar1083)",
            "septor": "; the norms agree within the input rounding while the vector-part norms differ (row "
                      "d_Kleinman_sym_vector_part_norm_1064nm_ratio_Zhang2026_over_production_ar1083); equal norms do "
                      "not imply equal l = 3 parts",
        }[rk]
        add("SA_NO3", f"{q}_1064nm_ratio_Zhang2026_over_production_ar1083", fx(rr[rk], 3), "-",
            lot_R + "; this row: " + q, src_R,
            f"{zcav}; {zi[key]:.6f} / {oi[key]:.6f} = {rr[rk]:.6f} (ours = row L{lrow}, {ours_row}); "
            f"input-rounding range of the ratio (5^6 grid) {fx(rrng[rk][0], 3)} to {fx(rrng[rk][1], 3)}{extra}",
            [f"zhang.ratios_zhang_over_ours.{rk}", f"zhang.ratio_rounding_range.{rk}"],
            [1082, 1083, 1084, 1085, 1086, 1087, lrow])
    VS = "_1064nm_ratio_Zhang2026_over_production_Kleinman_member_variants_ar1083"
    for q, rk in (("d_par_sq_powder", "d_par_sq"), ("d_Kleinman_sym_vector_part_norm", "vector"),
                  ("d_Kleinman_sym_septor_part_norm", "septor")):
        add("SA_NO3", q + VS, fx(var["first_members"][rk], 3) + "/" + fx(var["second_members"][rk], 3), "-/-",
            lot_R + "; this row: " + q + " with our tensor Kleinman-completed from its first members (d26 = d12, d35 "
            "= d13, d31 = d15, d32 = d24) / from its second members (d12 = d26, d13 = d35, d15 = d31, d24 = d32)",
            src_R + "; " + src("SHGV", name=IN["SHGV"]["path"]),
            f"{zcav}; first / second = {var['first_members'][rk]:.6f} / {var['second_members'][rk]:.6f} (our variant "
            f"values = shg_values.json variant_first_members_d12_d13_d15_d24 / variant_second_members_d26_d35_d31_d32, "
            f"reproduced to 1e-12); the first-member variant is the like-for-like comparison if Zhang et al. printed "
            f"the first members of a non-Kleinman tensor in a frame with x || a (an assumption: the member split "
            f"depends on the in-plane axes, unlike the of-record ratio row {q}_1064nm_ratio_Zhang2026_over_"
            f"production_ar1083)",
            [f"zhang.ratios_zhang_over_ours_variants.first_members.{rk}",
             f"zhang.ratios_zhang_over_ours_variants.second_members.{rk}"],
            [1082, 1083, 1084, 1085, 1086, 1087])

    # ------------------------------------------------------------------ item 3: error budget
    SAL = {"NO3": ("SA_NO3", "production_ar1083", 924, "0.0487259 / 0.0597507 / 0.0707755", "L189", "Cc"),
           "H2PO4": ("SA_H2PO4", "production_ar1083", 1012, "0.0339012 / 0.044926 / 0.0559508", "L195", "Pc"),
           "ClO4": ("SA_ClO4", "a8_ar1083", 2024, "0.0330046 / 0.0440294 / 0.0550542", "L330", "P2_1")}
    KD = {"KDP_a": ("KDP_a_Fdd2", 440, "0.0555246 / 0.0665493 / 0.0775741", "L190",
                    "tetragonal frame = R (45 deg about c) x Fdd2 calculation frame"),
          "KDP_b": ("KDP_b_ice", 880, "0.0532461 / 0.0642709 / 0.0752957", "L202",
                    "tetragonal frame = calculation frame (P2_12_12_1 ice-rule model)")}
    xchk = {("NO3", "KDP_a", "p"): "; cross-check: the L189 note prints the ratios 6.716 / 5.999 / 5.420 and the L192 "
                                   "note '-9.7/+11.9 % like-for-like' (the same numbers in the order (+0.3 eV)/(-0.3 "
                                   "eV)): reproduced",
            ("NO3", "KDP_b", "m"): "; cross-check: the L204 note prints 'like-for-like (both shifted) 2.376 / 2.206': "
                                   "reproduced",
            ("NO3", "KDP_b", "p"): "; cross-check: the L203 note prints 'like-for-like (both shifted) 7.167 / 5.755' "
                                   "and kdpb_benchmarks.json holds the same pair: reproduced",
            ("H2PO4", "KDP_b", "m"): "; cross-check: the L205 note prints 'like-for-like (both shifted) 2.065 / "
                                     "2.016': reproduced"}
    for s, (sysn, suf, nbs, scs, salone, sg_) in SAL.items():
        for kk, (kname, knbs, kscs, kalone, kframe) in KD.items():
            e = SC[f"{s}/{kk}"]
            for kind in ("m", "p"):
                if kind == "m":
                    q = ("max_abs_d_over_KDP_a_d36_1064nm" if kk == "KDP_a" else "max_abs_d_over_KDP_b_d36_1064nm")
                    base = "maxd_over_d36"
                    what = (f"max|d| = largest complex modulus |d_il| of {sysn} at 1064 nm over |Re d36_t| of {kname} "
                            f"in its {kframe}")
                    comp = "; max|d| component " + " / ".join(e["salt_maxd_component"][k] for k in ("_m", "_0", "_p"))
                    alone = f"; {sysn} alone {salone}, {kname} alone {kalone}"
                else:
                    q = ("powder_SHG_x_KDP_1064nm" if kk == "KDP_a" else "powder_SHG_x_KDP_b_1064nm")
                    base = "powder_ratio"
                    what = (f"<d_par^2>({sysn}) / <d_par^2>({kname}) at 1064 nm, scripts/optics_tools.py powder() "
                            f"(40,000 Fibonacci directions) of the full Re d tensors, called as scripts/gonogo_table.py "
                            f"powder_par(); rotation-invariant")
                    comp, alone = "", ""
                lot = (f"{sysn} and {kname} on the same protocol with both NC HSE scissors shifted by the same -/+0.3 "
                       f"eV (like-for-like): ABINIT 10.8.3 optic (IPA), do_antiresonant .FALSE., SHG = (R+AR)/2; "
                       f"scissor -0.3 / 0 / +0.3 eV: {sysn} {scs} Ha, {kname} {kscs} Ha (results/stage2/*/"
                       f"scissor_nc.json); nband_sum {nbs} / {knbs}; the same DDK/EVK files, inputs differ only in the "
                       f"scissor; ratio = {what}; {sysn} calculation frame x||a, y||b, z = x cross y ({sg_}); PBE+D3(BJ) "
                       f"fixed-cell geometries")
                srcs = "; ".join([triple_src(s), triple_src(kk)])
                add(sysn, f"{q}_scissor_sensitivity_like_for_like_{suf}",
                    sg(e[base + "_change_minus300_pct"], 1) + "/" + sg(e[base + "_change_plus300_pct"], 1), "%", lot, srcs,
                    f"error-budget term (scissor +/-0.3 eV, like-for-like): value = 100 (r(-0.3 eV)/r(0) - 1) / "
                    f"100 (r(+0.3 eV)/r(0) - 1), in the order (-0.3 eV)/(+0.3 eV) as L189; r = "
                    f"{e[base + '_m']:.4f} / {e[base]:.4f} / {e[base + '_p']:.4f} at -0.3 / 0 / +0.3 eV; full precision "
                    f"{e[base + '_change_minus300_pct']:+.4f} / {e[base + '_change_plus300_pct']:+.4f} %{comp}{alone}"
                    f"{xchk.get((s, kk, kind), '')}"
                    + ("; NOT BAND-CONVERGED SHG (SA_ClO4, L322, option A)" if s == "ClO4" else ""),
                    [f"sciss.{s}/{kk}.{base}_change_minus300_pct", f"sciss.{s}/{kk}.{base}_change_plus300_pct"],
                    [])
    lot_sp = ("ratio of any salt's IPA ratio to KDP_b_ice over its ratio to KDP_a_Fdd2 on the same protocol (ABINIT "
              "10.8.3 optic (IPA), do_antiresonant .FALSE., SHG = (R+AR)/2; NC HSE scissors 0.0665493 / 0.0642709 Ha; "
              "nband_sum 440 / 880); salt-independent by construction")
    src_sp = "; ".join([src("KDP_a"), src("KDP_b")])
    add("KDP_b_ice", "salt_max_abs_d_over_d36_ratio_rel_change_KDP_b_vs_KDP_a_1064nm_production_ar1083",
        fx(SP["maxd_ratio_b_over_a_minus_1_pct"], 2), "%",
        lot_sp + "; this row: max|d|/d36, i.e. 100 (|d36|(KDP_a) / |d36|(KDP_b) - 1), d36 in each model's tetragonal "
                 "frame (KDP_a: R = 45 deg about c x Fdd2 calculation frame; KDP_b: the calculation frame)", src_sp,
        f"error-budget term (ordered-KDP model spread, a vs b): 100 ({SP['d36_KDP_a']:.6f} / {SP['d36_KDP_b']:.6f} - 1) "
        f"= {SP['maxd_ratio_b_over_a_minus_1_pct']:.4f} % (d36 rows L164, L197); the same for SA_NO3, SA_H2PO4 and "
        f"SA_ClO4 to 1e-10 (rows L625/L204, L626/L205, L627/L628); KDP_b d36 is "
        f"{SP['kdp_b_d36_over_kdp_a_minus_1_pct']:.2f} % larger while its <d_par^2> is "
        f"{-SP['kdp_b_powder_over_kdp_a_minus_1_pct']:.2f} % smaller (KDP_a carries its proton-ordering polar "
        f"components, L187 note), so the two ratio types move in opposite directions (powder row salt_powder_SHG_"
        f"ratio_rel_change_KDP_b_vs_KDP_a_1064nm_production_ar1083); KDP_c_midH (SI only) not included",
        ["spread.maxd_ratio_b_over_a_minus_1_pct", "spread.per_salt"], [164, 197, 625, 204, 626, 205, 627, 628])
    add("KDP_b_ice", "salt_powder_SHG_ratio_rel_change_KDP_b_vs_KDP_a_1064nm_production_ar1083",
        fx(SP["powder_ratio_b_over_a_minus_1_pct"], 2), "%",
        lot_sp + "; this row: the powder <d_par^2> ratio, i.e. 100 (<d_par^2>(KDP_a) / <d_par^2>(KDP_b) - 1), "
                 "scripts/optics_tools.py powder() (40,000 Fibonacci directions) of the full Re d tensors, "
                 "rotation-invariant", src_sp,
        f"error-budget term (ordered-KDP model spread, a vs b): 100 ({SP['powder_KDP_a']:.6f} / "
        f"{SP['powder_KDP_b']:.6f} - 1) = {SP['powder_ratio_b_over_a_minus_1_pct']:.4f} % (the squares of the d_eff,rms "
        f"rows L633, L634); the same for SA_NO3, SA_H2PO4 and SA_ClO4 to 1e-10 (rows L187/L203, L629/L630, L631/L632); "
        f"opposite in sign to the max|d|/d36 spread (row salt_max_abs_d_over_d36_ratio_rel_change_KDP_b_vs_KDP_a_"
        f"1064nm_production_ar1083); KDP_c_midH (SI only) not included",
        ["spread.powder_ratio_b_over_a_minus_1_pct", "spread.per_salt"], [633, 634, 187, 203, 629, 630, 631, 632])
    qa = Q["qe_minus_abinit_points"]
    add("KDP_b_ice", "Delta_n_static_LF_change_QE_ph_minus_ABINIT_DFPT_sciss0_max_abs_6_systems", fx(Q["max_abs"], 2),
        "%",
        "difference, in percentage points, of the local-field change of the static Delta n (100 (Delta n_LF - "
        "Delta n_noLF) / Delta n_noLF; Delta n = n_max - n_min of the principal values) between QE 7.5 ph.x (PBE, "
        "SSSP US/PAW, no scissor; full RPA+xc vs lnoloc; rows Delta_n_static_QE_ph_LF_change) and ABINIT 10.0.3 DFPT "
        "eps_inf without scissor vs ABINIT 10.8.3 IPA (rows Delta_n_static_DFPT_sciss0_LF_change); maximum of "
        "|QE - ABINIT| over the six systems with both (KDP_a_Fdd2, KDP_b_ice, KDP_c_midH, SA_NO3, SA_H2PO4, SA_ClO4)",
        f"{IN['LFMAP']['path']} (md5 {m8('LFMAP')}; {ORIGIN['LFMAP']}); {SUMMARY_SRC} L305, L311, L804-L809, "
        f"L844-L847",
        f"error-budget term (code cross-check without the scissor, default D-5): max |QE - ABINIT| = "
        f"{Q['max_abs']:.6f} points at {Q['max_abs_system']} (QE +1.65 % L845, ABINIT +2.87 % L805); per system "
        f"(QE - ABINIT, points): " + ", ".join(f"{s} {v:+.2f}" for s, v in qa.items()) +
        f"; maximum over the three salts {Q['max_abs_salts_only']:.2f} ({Q['max_abs_salts_only_system']}); without "
        f"KDP_c_midH (SI only) the maximum is unchanged; the codes, pseudopotentials (SSSP US/PAW vs PseudoDojo NC) and "
        f"k meshes differ, PBE without scissor in both; candidate_rows_map.json qe_minus_abinit_points; printed so far "
        f"in analysis/s2_20261202/lf/README.md ('agree within 1.22 percentage points') and "
        f"reports/s2_20261202/ROW_BUILD_RULINGS.md, now a row (ruling 'QE ph.x vs ABINIT, no scissor')",
        ["qeab.max_abs", "qeab.qe_minus_abinit_points"], [844, 845, 846, 847, 305, 311, 804, 805, 806, 807, 808, 809])
    add("SA_H2PO4", "conv_k_d31_rel_change_63_250", fx(K["d31_rel_change_abs_pct"], 2), "%",
        "PBE optic NO scissor (route R, as row L67); 2.4 x nocc bands; ecut 42 Ha; k 7x3x3 -> 10x5x5 (k45); "
        "calculation frame x||a, y||b, z = x cross y (Pc, point group m); d31 = d_311 at 1064 nm",
        f"{IN['KCONV']['path']} (md5 {m8('KCONV')}; {ORIGIN['KCONV']})",
        f"error-budget term (k mesh, route R; default D-11: not redone on the ar1083 route): 100 (|d31|(k250) - "
        f"|d31|(k63)) / |d31|(k63), complex moduli, = {K['d31_rel_change_abs_pct']:.4f} % (Re d31 "
        f"{K['d31_Re_k63']:.4f} -> {K['d31_Re_k250']:.4f} pm/V, Re-only change {K['d31_rel_change_Re_pct']:.2f} %); "
        f"|d31| is {100 * K['d31_abs_rel_to_maxd_k63']:.1f} % of max|d| at k63; the largest change among the "
        f"components above 10 % of max|d| (compare_SA_H2PO4_k.json verdict 'each |d_il| > 10 % of max' "
        f"{K['verdict_each_component_value']:.5f}, FAIL against 0.05); max|d| (d11) moves 0.46 % (L67); the other "
        f"components above 10 % of max|d| move at most "
        f"{max(abs(v) for c, v in K['component_changes_abs_pct_above_10pct_of_max'].items() if c != 'd31'):.2f} %; "
        f"printed so far in the L67 note (+14.6 %), now a row; the absolute route-R d (resonant-only optic 10.0.3) "
        f"carry the extra factor of the L149 note (2/f), which cancels in this relative change between the two k "
        f"meshes, the only quantity used here",
        ["kconv.d31_rel_change_abs_pct", "kconv.component_changes_abs_pct_above_10pct_of_max"], [67])
    lot_b = ("SA_H2PO4 and KDP_a_Fdd2 on the same protocol: ABINIT 10.8.3 optic (IPA), do_antiresonant .FALSE., SHG = "
             "(R+AR)/2; NC HSE scissors 0.044926 / 0.0665493 Ha; nband_sum {a} -> 1012 / 440 (scan inputs differ only "
             "in nband_sum; the same EVK files); scripts/optics_tools.py powder() (40,000 Fibonacci directions) of the "
             "full Re d tensor, called as scripts/gonogo_table.py powder_par(); ratio <d_par^2>(SA_H2PO4) / "
             "<d_par^2>(KDP_a_Fdd2) at 1064 nm; change relative to the larger nband_sum (as L192); SA_H2PO4 frame "
             "x||a, y||b, z = x cross y (Pc, point group m); PBE+D3(BJ) fixed-cell geometry")
    pb, pbb = B["powder_ratio_vs_KDP_a"], B["powder_ratio_vs_KDP_b"]
    src_b = "; ".join([src("H2PO4_506", "H2PO4"), src("H2PO4_759", "H2PO4"), src("H2PO4", "H2PO4"), src("KDP_a")])
    add("SA_H2PO4", "powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_ar1083", fx(B["rel_change_506_1012_pct"], 2),
        "%", lot_b.format(a=506), src_b,
        f"error-budget term (band convergence of the powder ratio, the doubling 506 -> 1012): ({pb['1012']:.6f} - "
        f"{pb['506']:.6f}) / {pb['1012']:.6f} = {B['rel_change_506_1012_pct']:+.4f} %; identical against KDP_b_ice "
        f"({pbb['506']:.6f} -> {pbb['1012']:.6f}); 506 -> 759 {B['rel_change_506_759_pct']:+.2f} %, 759 -> 1012 "
        f"{B['rel_change_759_1012_pct']:+.2f} % (row powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_759_1012_"
        f"ar1083): the steps are not monotone; max|d| on the doubling +4.05 % (L196, criterion < 5 % MET); the "
        f"production powder ratio is L629 (2.341); KDP_a_Fdd2 band convergence not tested on the 10.8.3 route "
        f"(nband_sum 440, L57/L68)",
        ["band.rel_change_506_1012_pct", "band.powder_ratio_vs_KDP_a", "band.powder_ratio_vs_KDP_b"], [196, 629, 630])
    add("SA_H2PO4", "powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_759_1012_ar1083",
        fx(B["rel_change_759_1012_pct"], 2), "%", lot_b.format(a=759), src_b,
        f"error-budget term (band convergence of the powder ratio, the last x1.333 step 759 -> 1012): "
        f"({pb['1012']:.6f} - {pb['759']:.6f}) / {pb['1012']:.6f} = {B['rel_change_759_1012_pct']:+.4f} %; identical "
        f"against KDP_b_ice ({pbb['759']:.6f} -> {pbb['1012']:.6f}); the doubling 506 -> 1012 is row "
        f"powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_ar1083 ({B['rel_change_506_1012_pct']:+.2f} %); max|d| "
        f"{B['maxd']['759']:.4f} -> {B['maxd']['1012']:.4f} pm/V on this step; KDP_a_Fdd2 band convergence not tested "
        f"on the 10.8.3 route (nband_sum 440, L57/L68)",
        ["band.rel_change_759_1012_pct", "band.powder_ratio_vs_KDP_a", "band.maxd"], [196, 629])

    # ------------------------------------------------------------------ added after VERIFY.md (md5 c902f8ce)
    add("SA_NO3", "R_LF_linear_PBE_ratio_T_lin_to_KDP_a_rel_change_sciss0_to_HSE_xx_yy_zz",
        "/".join(sg(tl[a]["rel_change_pct"], 2) for a in AX), "%/%/%",
        lot_R7 + "; T_lin = (1/R1)(SA_NO3) / (1/R1)(KDP_a_Fdd2) = R1(KDP_a_Fdd2) / R1(SA_NO3), the linear (eps_inf) "
        "analogue of T = R_LF,KP(SA_NO3) / R_LF,KP(KDP_a_Fdd2) (row L619), per diagonal axis label; this row: "
        "100 (T_lin(HSE scissor) / T_lin(scissor 0) - 1)", src("Q3"),
        f"INDICATIVE, linear evidence only: not T (static LDA chi(2), no scissor) and not a chi(2) calculation with "
        f"the scissor; T_lin at scissor 0 " + "/".join(f"{tl[a]['sciss0']:.4f}" for a in AX) + ", at the HSE scissor "
        + "/".join(f"{tl[a]['hse']:.4f}" for a in AX) + " (xx/yy/zz); change = 100 [(1 + c_KDP_a)/(1 + c_SA_NO3) - 1] "
        f"with c = R1_hse/R1_sciss0 - 1 (RESULT_q3 R7 change_rel: SA_NO3 "
        + "/".join(f"{rs_[a]:.2f}" for a in AX) + " %, KDP_a " + "/".join(f"{rk_[a]:.2f}" for a in AX) +
        " %) = " + "/".join(f"{tl[a]['rel_change_pct']:+.4f}" for a in AX) + " %; sign: R1 (IPA over local-field) "
        "falls at the HSE scissor on both sides, more in SA_NO3, so the linear local-field reduction of SA_NO3 "
        "relative to KDP_a weakens and T_lin rises; if the chi(2) local-field factor followed the linear one, T, T^2 "
        "(row R_LF_static_LDA_KP_ratio_T_squared_to_KDP_a) and the T^2-scaled estimate (row powder_SHG_x_KDP_1064nm_"
        "LF_static_T2_scaled_estimate_production_ar1083) would be larger at the HSE scissor, not smaller; that "
        "transfer is not computed (the third-order DFPT term carries no scissor in ABINIT); to first order this is "
        "minus the gap-bound row R_LF_static_LDA_KP_ratio_T_indicative_gap_bound_R1_xx_yy_zz; the labels pair "
        "components of two crystal frames, so the triple is a range, not a tensor; arithmetic on RESULT_q3_SA_NO3.json "
        "R7 fields (R1_PBE_sciss0, R1_PBE_hse); the verifier's own arithmetic (analysis/s2_20261203/derived2/VERIFY.md "
        "md5 c902f8ce, fix F-1) gives the same values",
        ["T.R7_T_lin"], [619])
    ZM = V["zhang_max_d_par"]
    zo = ZM["ours_Re_d_1064"]
    dn = zo["direction"]
    add("SA_NO3", "max_abs_d_par_over_directions_1064nm_production_ar1083", fx(zo["max_abs_d_par"], 4), "pm/V",
        lot_O.replace("; D, |D1|, |D3| as rows L694-L696", "") + "; this row: max over all unit vectors n of "
        "|d_par(n)| = |sum_ijk n_i n_j n_k Re d_ijk| (only the Kleinman-symmetric part of d enters d_par; no Kleinman "
        "assumption is made), i.e. the largest |d_11'| obtainable in any Cartesian frame",
        src("NO3"),
        f"frame-free bound, no Kleinman assumption: in any rotated, inverted or absolute-structure-reversed Cartesian "
        f"frame, d11' = d_x'x'x' = d_par along the new x axis, so |d11'| <= max |d_par| = {zo['max_abs_d_par']:.6f} "
        f"pm/V; reached along n = ({dn[0]:.4f}, {abs(dn[1]):.4f}, {dn[2]:.4f}) in the calculation frame (the ac mirror "
        f"plane; signed d_par {zo['d_par_signed']:.4f}); found on 400,000 Fibonacci directions plus Nelder-Mead "
        f"(stationarity residual {zo['stationarity_residual']:.0e}) and, independently, by a one-dimensional "
        f"reduction for point group m (independent_check.py); the two agree to 1e-9 relative; it is "
        f"{ZM['ours_max_abs_d_par_over_max_abs_d_il']:.3f} x our max|d_il| (L180, d11 0.9578 pm/V); with Im d, "
        f"|d_par| along the same direction is {ZM['ours_complex_abs_d_par_along_the_same_direction']:.4f}; Zhang et "
        f"al. 2026 print |d11| = {ZM['zhang_abs_d11']:.2f} pm/V (L1082), {ZM['zhang_abs_d11_over_ours_max_abs_d_par']:.3f} "
        f"x this bound, so no change of frame alone (rotation, axis inversion or absolute-structure change) of our "
        f"tensor gives their d11, whatever their unprinted components are (unlike the rows ..."
        f"_1064nm_calc_Zhang2026_Kleinman_completed, this needs no completion assumption); it does not exclude a "
        f"change of frame combined with a uniform factor >= {ZM['zhang_abs_d11_over_ours_max_abs_d_par']:.3f} (for "
        f"example chi vs d, a factor 2); under the Kleinman completion that case is excluded by the vector-to-septor "
        f"norm ratio rows (Zhang 2026 vs ours); the verifier's frame scan (analysis/s2_20261203/verify_derived2/"
        f"frame_scan_check.py md5 6ef60879, frame_scan_out.json md5 fd3dd128) gives the same maximum and direction",
        ["zhang_max_d_par.ours_Re_d_1064", "zhang_max_d_par.zhang_abs_d11_over_ours_max_abs_d_par"], [1082, 180])
    nb = B["nb14"]
    pn, pnb = nb["powder_ratio_vs_KDP_a"], nb["powder_ratio_vs_KDP_b"]
    add("SA_H2PO4", "powder_SHG_x_KDP_1064nm_nband_sum_rel_change_nb14_1012_1288_ar1083",
        fx(nb["rel_change_1012_1288_pct"], 2), "%",
        "SA_H2PO4 and KDP_a_Fdd2 on the same protocol: ABINIT 10.8.3 optic (IPA), do_antiresonant .FALSE., SHG = "
        "(R+AR)/2; NC HSE scissors 0.044926 / 0.0665493 Ha; SA_H2PO4 on the nb14 EVK (r2_final conv nb14, nband "
        "1420, converged 1288; k 7x3x3; ecut 42 Ha; broadening 0.002 Ha; one component per job), nband_sum 1012 -> "
        "1288; KDP_a_Fdd2 nband_sum 440; scripts/optics_tools.py powder() (40,000 Fibonacci directions) of the full "
        "Re d tensor, called as scripts/gonogo_table.py powder_par(); ratio <d_par^2>(SA_H2PO4) / <d_par^2>(KDP_a_Fdd2) "
        "at 1064 nm; change relative to the larger nband_sum (as L192, L242); SA_H2PO4 frame x||a, y||b, z = x cross y "
        "(Pc, point group m); PBE+D3(BJ) fixed-cell geometry",
        "; ".join([src("H2PO4_nb14_1012", "H2PO4_nb14"), src("H2PO4_nb14_1288", "H2PO4_nb14"), src("KDP_a")]),
        f"error-budget term (band convergence of the powder ratio beyond the production nband_sum 1012, on the "
        f"larger nb14 EVK): ({pn['1288']:.6f} - {pn['1012']:.6f}) / {pn['1288']:.6f} = "
        f"{nb['rel_change_1012_1288_pct']:+.4f} %; identical against KDP_b_ice ({pnb['1012']:.6f} -> "
        f"{pnb['1288']:.6f}); the nb14 1012 tensor equals the production 1012 tensor at 1064 nm to 1e-12 for every "
        f"component (checked here; validation/optic1083/h2c/nc_continuity.txt), so P(1012) is the production ratio "
        f"L629 (2.341); max|d| (d11) on the same step {nb['maxd_rel_change_1012_1288_pct']:+.2f} % (L242, reproduced "
        f"from the same JSONs), so on this step the powder ratio and max|d| move in opposite directions (the other "
        f"components move; L242 note: d31 +0.4106 -> +0.4514 pm/V, every component change <= 4.8 % of max|d|); the "
        f"production-EVK steps are rows powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_ar1083 (506 -> 1012, "
        f"{B['rel_change_506_1012_pct']:+.2f} %) and powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_759_1012_ar1083 "
        f"(759 -> 1012, {B['rel_change_759_1012_pct']:+.2f} %); KDP_a_Fdd2 band convergence not tested on the 10.8.3 "
        f"route (nband_sum 440, L57/L68); added after VERIFY.md (md5 c902f8ce) minor note 8",
        ["band.nb14.rel_change_1012_1288_pct", "band.nb14.powder_ratio_vs_KDP_a", "band.nb14.powder_ratio_vs_KDP_b",
         "band.nb14.maxd_rel_change_1012_1288_pct"], [242, 629, 196])
    return rows, rmap


def summary():
    raw = open(os.path.join(REPO, SUMMARY), "rb").read()
    lines = raw.splitlines(keepends=True)
    if len(lines) < SUMMARY_LINES or md5b(b"".join(lines[:SUMMARY_LINES])) != SUMMARY_MD5:
        stop(f"{SUMMARY}: first {SUMMARY_LINES} lines do not have md5 {SUMMARY_MD5}")
    allrows = read_csv_text(raw.decode())
    return allrows[0], {(r[0], r[1]) for r in allrows[1:] if len(r) >= 2}


def render(commit):
    hdr, have = summary()
    rows, rmap = build(commit)
    exp = IC["expected_row_values"]
    keys = set()
    for r in rows:
        k = (r[0], r[1])
        if len(r) != len(hdr) or any(not x for x in r):
            stop(f"incomplete row {k}")
        if any(ord(ch) > 127 for x in r for ch in x):
            bad = sorted({ch for x in r for ch in x if ord(ch) > 127})
            stop(f"non-ASCII in {k}: {bad}")
        if "[PENDING" in r[8]:
            stop(f"pending marker in {k}")
        if k in keys:
            stop(f"duplicate candidate {k}")
        keys.add(k)
        if k in have:
            stop(f"{k} already in {SUMMARY}")
        if exp.get(f"{r[0]}|{r[1]}") != r[2]:
            stop(f"{k}: value {r[2]!r} != independent_check.json {exp.get(f'{r[0]}|{r[1]}')!r}")
    if {f"{s}|{q}" for s, q in keys} != set(exp):
        stop("candidate rows and independent_check.json expected_row_values have different key sets")
    for other in sorted(glob.glob(os.path.join(REPO, "analysis", "s2_20261203", "*", F_CSV))):
        if os.path.dirname(os.path.abspath(other)) == HERE:
            continue
        for r in read_csv_text(open(other, newline="").read())[1:]:
            if len(r) >= 2 and (r[0], r[1]) in keys:
                stop(f"{(r[0], r[1])} is also a candidate in {os.path.relpath(other, REPO)}")
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\r\n")
    w.writerow(hdr)
    for r in rows:
        w.writerow(r)
    csv_text = buf.getvalue()
    for i, m in enumerate(rmap, 1):
        m["candidate_index"] = i
    map_text = json.dumps({"generator": f"{REL}/{F_GEN}", "generator_md5": GEN_MD5, "values": f"{REL}/{F_VAL}",
                           "values_md5": PINS[F_VAL], "independent_check": f"{REL}/{F_IC}",
                           "independent_check_md5": PINS[F_IC], "summary_csv": {"lines": SUMMARY_LINES,
                                                                                "md5": SUMMARY_MD5},
                           "rows": rmap}, indent=1, sort_keys=True) + "\n"
    tab = ["| # | system | quantity | value | unit | input rows |", "|---|---|---|---|---|---|"]
    for i, (r, m) in enumerate(zip(rows, rmap), 1):
        tab.append(f"| {i} | {r[0]} | {r[1]} | {r[2]} | {r[3]} | "
                   f"{', '.join('L' + str(n) for n in m['input_rows']) or 'archived optic JSONs'} |")
    block = BEGIN + "\n" + "\n".join(tab) + "\n" + END
    return csv_text, map_text, block, rows


def readme_with(block):
    p = os.path.join(HERE, F_README)
    text = open(p, encoding="utf-8").read() if os.path.isfile(p) else ""
    i, j = text.find(BEGIN), text.find(END)
    if i < 0 or j < 0:
        stop(f"{F_README}: ROWS markers missing")
    return text, text[:i] + block + text[j + len(END):]


def current_commit_field():
    p = os.path.join(HERE, F_CSV)
    if not os.path.isfile(p):
        stop(f"{F_CSV} missing")
    vals = {r[7] for r in read_csv_text(open(p, newline="").read())[1:]}
    if len(vals) != 1:
        stop(f"{F_CSV}: git_commit is not one value: {sorted(vals)}")
    c = vals.pop()
    if c != PENDING and not re.fullmatch(r"[0-9a-f]{7,40}", c):
        stop(f"{F_CSV}: git_commit {c!r} is neither {PENDING} nor a hash")
    return c


def check():
    c = current_commit_field()
    csv_text, map_text, block, rows = render(c)
    bad = []
    if open(os.path.join(HERE, F_CSV), "rb").read() != csv_text.encode():
        bad.append(f"{F_CSV} differs from the regeneration (git_commit {c})")
    if open(os.path.join(HERE, F_MAP), "rb").read() != map_text.encode():
        bad.append(f"{F_MAP} differs from the regeneration")
    old, new = readme_with(block)
    if old != new:
        bad.append(f"{F_README}: row table differs from the regeneration")
    if bad:
        stop("check FAILED:\n" + "\n".join(bad))
    print(f"check OK: {F_CSV} ({len(rows)} rows, git_commit {c}), {F_MAP} and the {F_README} row table equal the "
          f"regeneration")


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--check", action="store_true")
    g.add_argument("--commit", metavar="HASH")
    a = ap.parse_args()
    if a.check:
        check()
        return
    if a.commit:
        check()
        h = a.commit
        if not re.fullmatch(r"[0-9a-f]{7,40}", h):
            stop(f"{h!r} is not a hex commit hash")
        if subprocess.run(["git", "-C", REPO, "cat-file", "-e", f"{h}^{{commit}}"]).returncode:
            stop(f"unknown commit {h}")
        want = {f"{REL}/{fn}": md5f(os.path.join(HERE, fn)) for fn in (F_VAL, F_IC, F_COMP, F_ICPY, F_GEN, F_MAP)}
        for k, v in V["inputs"].items():
            want[v["path"]] = v["md5"]
        for k, v in IC["inputs"].items():
            want[v["path"]] = v["md5"]
        errs = []
        for path, m in sorted(want.items()):
            q = subprocess.run(["git", "-C", REPO, "show", f"{h}:{path}"], capture_output=True)
            if q.returncode:
                errs.append(f"{path}: not in {h}")
            elif md5b(q.stdout) != m:
                errs.append(f"{path}: md5 in {h} {md5b(q.stdout)} != {m}")
        q = subprocess.run(["git", "-C", REPO, "show", f"{h}:{SUMMARY}"], capture_output=True)
        if q.returncode or md5b(b"".join(q.stdout.splitlines(keepends=True)[:SUMMARY_LINES])) != SUMMARY_MD5:
            errs.append(f"{SUMMARY}: first {SUMMARY_LINES} lines differ in {h}")
        if errs:
            stop("commit check FAILED:\n" + "\n".join(errs))
        csv_text, _, _, rows = render(h)
        with open(os.path.join(HERE, F_CSV), "w", newline="") as fh:
            fh.write(csv_text)
        print(f"commit {h} holds the {len(want)} cited files with their current md5; stamped git_commit = {h} in "
              f"{F_CSV} ({len(rows)} rows)")
        return
    csv_text, map_text, block, rows = render(PENDING)
    with open(os.path.join(HERE, F_CSV), "w", newline="") as fh:
        fh.write(csv_text)
    with open(os.path.join(HERE, F_MAP), "w") as fh:
        fh.write(map_text)
    old, new = readme_with(block)
    with open(os.path.join(HERE, F_README), "w", encoding="utf-8") as fh:
        fh.write(new)
    print(f"wrote {F_CSV} ({len(rows)} rows, git_commit {PENDING}, md5 {md5b(csv_text.encode())}), {F_MAP} and the "
          f"{F_README} row table")
    for i, r in enumerate(rows, 1):
        print(f"{i:3d} {r[0]:10s} {r[1]:96s} {r[2]:>14s} {r[3]}")


if __name__ == "__main__":
    main()
