#!/usr/bin/env python3
"""make_rows.py -- S2 track 'derived3' (3 Dec 2026): candidate results/summary.csv rows that the internal referee R1
asked for (paper/manuscript/review/R1_referee.md; paper/manuscript/FINAL_CHECK.md section 7 items 1-5, 7-9, 11, 12).
Stdlib only. No arithmetic beyond formatting: every value is a full-precision field of derived3_values.json (written by
compute_derived3.py on piserver), rounded once here; the value string must equal the one that independent_check.py
computed by its own route and rounding (independent_check.json "expected_row_values"), or the script stops.

Rows (50): M1 the pilot local-field factor on max|d| / d36 (3); M2 the T variants, |T - 1| and the static-point powder
ratio with its T^2-scaled estimate (5); M3 the AlP normalisation test and its literature anchor (12); M4 the
total-power (parallel + perpendicular) powder averages (14); M5 the Kleinman spread normalised by max|d| (5); M9 the
largest |d_par| over directions (2); M11 the Gamma spread of the HSE06 - PBE shift near the SA_NO3 band edges (4);
m2 R1 in LDA and PBE (3); m20 the KDP_a static LDA d36 / d14 in the tetragonal frame (2). The PLAN 6.5 criterion
itself is a row of the S2 track 'protocol' (all|protocol_lf_pilot_T_minus_1_limit), not repeated here.

Writes, in this folder: candidate_rows.csv (header = results/summary.csv line 1; csv.writer(lineterminator='\\r\\n');
ASCII; date 2026-12-03; git_commit PENDING_COMMIT), candidate_rows_map.json (row -> derived3 fields and input rows) and
the row table between the ROWS markers of README.md.

Checks (every mode): md5 of derived3_values.json, independent_check.json, compute_derived3.py, independent_check.py,
lit_anchor.json and of the fixed documents cited in notes (DOCS); a string of each living document cited (LIVING);
results/summary.csv first 1333 lines md5 42d4c4f7...; header; every row complete and ASCII, note without '[PENDING';
(system, quantity) unique, not anywhere in results/summary.csv and not in another analysis/s2_20261203/*/candidate_rows.csv;
independent_check.json all PASS and its expected value strings equal to the rows (same key set).

usage (paths resolved from this file):
  python3 -I make_rows.py              write candidate_rows.csv (PENDING_COMMIT), candidate_rows_map.json, README rows
  python3 -I make_rows.py --check      regenerate in memory; compare byte for byte with candidate_rows.csv (with the
                                       git_commit it carries), candidate_rows_map.json and the README row table
  python3 -I make_rows.py --commit H   --check, then verify that commit H holds every cited repository file with its
                                       md5 (this folder's generators and outputs, every input of derived3_values.json
                                       and of independent_check.json, the DOCS, results/summary.csv first 1333 lines),
                                       then stamp git_commit = H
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
REL = "analysis/s2_20261203/derived3"
F_VAL, F_IC, F_COMP, F_ICPY, F_GEN, F_LIT = ("derived3_values.json", "independent_check.json", "compute_derived3.py",
                                             "independent_check.py", "make_rows.py", "lit_anchor.json")
F_CSV, F_MAP, F_README = "candidate_rows.csv", "candidate_rows_map.json", "README.md"
PINS = {F_VAL: "e5d8b076eb6150e38681b4f80ad3105f", F_IC: "21e1376661abd4d659386f491b9133be",
        F_COMP: "73b32b2ed020392ec6206df028865e9f", F_ICPY: "dad97ed804debb15ce0f005172959219",
        F_LIT: "954d9777fc867b30e5ad375d3832ed22"}
DOCS = {"R1": ("paper/manuscript/review/R1_referee.md", "7772f9ad217233f649f01011120927c5"),
        "DESIGN": ("validation/lf_chi2_pilot/DESIGN.md", "f5a8d961e400277bab4b50eb4bf3c68e")}
DOC_STRINGS = {"DESIGN": "**LDA only.** Allowed: `ixc` 0, 3, 7, 8, or a negative libxc LDA. PBE (ixc 11 or -101130) is "
                         "rejected",
               "R1": "*Row needed:* SA_NO3 factor on max|d|/d36 from the pilot"}
LIVING = {"reports/s2_20261202/S2_DEFAULTS.md": "window 0.5 eV from the VBM / CBM (0.2 and 1.0 eV as sensitivity)"}
DATE, PENDING = "2026-12-03", "PENDING_COMMIT"
SUMMARY, SUMMARY_LINES, SUMMARY_MD5 = "results/summary.csv", 1333, "b44959d4fbe66f85c48209e461465c1a"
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
for k, (p, m) in DOCS.items():
    if md5f(os.path.join(REPO, p)) != m:
        stop(f"{p}: md5 {md5f(os.path.join(REPO, p))} != pinned {m}")
    if DOC_STRINGS[k] not in open(os.path.join(REPO, p), encoding="utf-8").read():
        stop(f"{p}: cited text not found")
for p, s in LIVING.items():
    if s not in open(os.path.join(REPO, p), encoding="utf-8").read():
        stop(f"{p}: cited text not found (living file changed?)")
V = json.load(open(os.path.join(HERE, F_VAL)))
IC = json.load(open(os.path.join(HERE, F_IC)))
if IC["n_fail"] != 0 or IC["values_file"]["md5"] != PINS[F_VAL]:
    stop("independent_check.json: failures, or it checked another derived3_values.json")
if V["summary_csv"]["md5"] != SUMMARY_MD5 or IC["summary_csv"]["md5"] != SUMMARY_MD5:
    stop("summary.csv pin differs between the generator files")
GEN_MD5 = md5f(os.path.join(HERE, F_GEN))
IN = dict(V["inputs"])
for k, v in IC["inputs"].items():
    if k in IN and IN[k] != v:
        stop(f"input {k} differs between derived3_values.json and independent_check.json")
    IN[k] = v
if IN["LIT"]["md5"] != PINS[F_LIT]:
    stop("lit_anchor.json md5 differs from the one the generators used")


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
    "H2PO4_nb14_1288": "snlo-s2:/data/runs/ar1083/SA_H2PO4/nb14_ar1083, one component per job, optic c038e3cd, "
                       "merged by validation/optic1083/h2c/MERGE_MAP_*.tsv; archive /root/sulfa-nlo-archive/skdt/s2/"
                       "runs/ar1083/SA_H2PO4/nb14_ar1083",
    "ClO4": "snlo-s4:/data/runs/conv/nb22/SA_ClO4/a8/runs, optic c038e3cd; archive "
            "/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs",
    "KDP_a": "piserver:/data/runs/ar1083/KDP_a_Fdd2/production_ar1083, ARM64 optic f311c739; archive "
             "/root/sulfa-nlo-archive/piserver/ar1083/KDP_a_Fdd2/production_ar1083",
    "KDP_b": "piserver:/data/runs/ar1083/KDP_b_ice/production_ar1083, ARM64 optic f311c739; archive "
             "/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083",
    "Q3": "analyse_q3.py 4332acf5 on msi; archive /root/sulfa-nlo-archive/msi/q3_analysis_ruling_20261201, runs "
          "/root/sulfa-nlo-archive/skdt3/s6/q3_SA_NO3/runs",
    "Q3MD": "repo; the Q3 result report",
    "STEP1": "apply_g4_mm2_step1.py; runs /root/sulfa-nlo-archive/lf_step1_KDPa_20261124 and "
             "/root/sulfa-nlo-archive/piserver/runs/validation/lf_chi2_pilot/step1",
    "S18": "validation/optic1083/s18/san_powder_benchmark.py on msi, from the SA_NO3 and KDP_a_Fdd2 production "
           "optic JSONs",
    "PLAN": "repo; section 6.5",
    "DQ3": "repo; the Q3 design, section 'The 6.5 test'",
    "DEC": "repo; Anantha ruling R3, 29 Nov 2026",
    "ALP": "validation/optic_antiresonant/normalisation/analyse_norm.py on the AlP runs of "
           "msi:/data/runs/validation/optic_normalisation (ABINIT 10.0.3, 1 rank, 15-16 Nov 2026); run copies without "
           "wavefunctions in validation/optic_antiresonant/normalisation/runs (runs/MD5SUMS.txt md5 8cfe8845, 478 files)",
    "ALP_MD5": "repo; md5 list of the AlP run copies, every entry verified",
    "ALP_RES": "repo; AlP normalisation test report, independent review 16 Nov 2026 CONFIRMED",
    "ALP_TAB": "repo; written by analyse_norm.py",
    "LIT": "this folder; values copied from open arXiv preprints, fetched 3 Dec 2026 with a generic client; the "
           "versions of record were not read",
    "HSE": "piserver:/data/runs/stage2_nc/SA_NO3, QE 7.5 pw.x (linux-aarch64), 2 MPI ranks, 16 Nov 2026; pulled with "
           "md5 (validation/hse_nc_crosscheck/SA_NO3/MD5SUMS)",
    "HSE_RES": "repo; NC HSE06 cross-check report",
    "SC_NO3": "from the NC HSE06 run of validation/hse_nc_crosscheck/SA_NO3",
    "A6": "repo; S2 inventory, section 7",
    "EPS5": "scripts/dfpt_eps_lf.py; DFPT snlo-s2:/data/runs/SA_NO3/05_abinit_dfpt_eps (archive "
            "/root/sulfa-nlo-archive/skdt/s2/runs/SA_NO3/05_abinit_dfpt_eps_nc); IPA "
            "results/stage3/SA_NO3/production_ar1083/optic_pbe_analysis.json (md5 268a8910)",
    "optics_tools": "repo",
}


def src(key, origin_key=None):
    return f"{IN[key]['path']} (md5 {m8(key)}; {ORIGIN[origin_key or key]})"


def srcs(*keys):
    return "; ".join(src(k) for k in keys)


def doc(k):
    return f"{DOCS[k][0]} (md5 {DOCS[k][1][:8]})"


SUMMARY_SRC = f"results/summary.csv (first {SUMMARY_LINES} lines md5 {SUMMARY_MD5[:8]})"

# ----------------------------------------------------------------------------------------- level-of-theory blocks
LOT_PILOT_NO3 = ("ABINIT 10.0.3; LDA PW92 (ixc -1012) on both sides; PseudoDojo NC-SR LDA v0.4 (commit ed48f671; H, C, "
                 "N, O, S); SA_NO3 PBE+D3(BJ) production geometry; ecut 42 Ha; k 5x5x4 Gamma (51 half-BZ / 100 "
                 "full-BZ); ngfft 96; no scissor; numerator full DFPT (usepead 0) projected onto m; denominator IPA "
                 "optic 10.0.3 A1 route, nband_sum 924, static (R+AR)/2 = 2 chi(w1) - chi(2 w1) (optic scissor 1e-10 "
                 "Ha guard, 0 of record)")
LOT_PILOT_KDP = ("KDP_a_Fdd2 on the same pilot protocol (ABINIT 10.0.3, LDA PW92, PseudoDojo NC-SR LDA v0.4; KDP_a "
                 "PBE+D3(BJ) fixed-cell geometry; ecut 42 Ha; k 6x6x6 Gamma; no scissor; numerator full DFPT "
                 "(usepead 0) projected onto mm2; denominator IPA optic 10.0.3 A1 route, nband_sum 440, static (R+AR)/2)")
LOT_PROD = {
    "NO3": "ABINIT 10.8.3 optic (IPA, length gauge), do_antiresonant .FALSE., SHG = (R+AR)/2 (chi_scale 0.5); NC HSE "
           "scissor 0.0597507 Ha (1.6259 eV); nband_sum 924 (11 x nocc 84); k 5x5x4; ecut 42.0 Ha; broadening 0.002 "
           "Ha; PBE+D3(BJ) fixed-cell geometry at the X-ray cell (COD 1577091); calculation frame x||a, y||b, z = x "
           "cross y (Cc, point group m)",
    "H2PO4": "ABINIT 10.8.3 optic (IPA, length gauge), do_antiresonant .FALSE., SHG = (R+AR)/2 (chi_scale 0.5); NC HSE "
             "scissor 0.044926 Ha (1.2225 eV); nband_sum 1012 (11 x nocc 92); k 7x3x3; ecut 42.0 Ha; broadening 0.002 "
             "Ha; PBE+D3(BJ) vc-relaxed geometry; calculation frame x||a, y||b, z = x cross y (Pc, point group m)",
    "ClO4": "ABINIT 10.8.3 optic (IPA, length gauge), do_antiresonant .FALSE., SHG = (R+AR)/2 (chi_scale 0.5); A8 on the "
            "D2-A2 EVKs; NC HSE scissor 0.0440294 Ha; nband_sum 2024 (22 x nocc 92; NOT BAND-CONVERGED SHG, option A, "
            "as row L323); k 7x3x4; ecut 42.0 Ha; broadening 0.002 Ha; PBE+D3(BJ) vc-relaxed geometry; 8 "
            "point-group-2 allowed components; calculation frame x||a, y||b (2-fold axis), z = x cross y (P2_1, "
            "point group 2)",
    "KDP_a": "ABINIT 10.8.3 optic (IPA, length gauge), do_antiresonant .FALSE., SHG = (R+AR)/2 (chi_scale 0.5); NC HSE "
             "scissor 0.0665493 Ha (1.8109 eV); nband_sum 440 (11 x nocc 40); k 6x6x6; ecut 42 Ha; broadening 0.002 "
             "Ha; PBE+D3(BJ) geometry; mm2 allowed components 113, 223, 311, 322, 333; Fdd2 calculation frame x||a_o, "
             "y||b_o, z||c",
    "KDP_b": "ABINIT 10.8.3 optic (IPA, length gauge), do_antiresonant .FALSE., SHG = (R+AR)/2 (chi_scale 0.5); NC HSE "
             "scissor 0.0642709 Ha (1.7489 eV); nband_sum 880; k 5x5x5; ecut 42 Ha; broadening 0.002 Ha; PBE+D3(BJ) "
             "geometry; point-group-222 allowed components 123, 213, 312, one optic job per component; KDP tetragonal "
             "frame = calculation frame (P2_12_12_1 ice-rule model)",
}
SYSN = {"NO3": "SA_NO3", "H2PO4": "SA_H2PO4", "ClO4": "SA_ClO4", "KDP_a": "KDP_a_Fdd2", "KDP_b": "KDP_b_ice"}
TAG = {"NO3": "production", "H2PO4": "production", "ClO4": "a8", "KDP_a": "production", "KDP_b": "production"}
F_AVG = ("isotropic orientation averages of the full Re d tensor (P_i = d_ijk e_j e_k for a unit field direction e): "
         "<d_par^2> = <(P.e)^2> = (2|D|^2 + 3|t|^2)/35 (D = full permutation (Kleinman) symmetrisation of d, t_i = "
         "D_ijj); <|P|^2> = (|u|^2 + 2|d|^2)/15 (u_i = d_ijj; d symmetric in jk only, no Kleinman assumption); "
         "<d_perp^2> = (<|P|^2> - <d_par^2>)/2 per transverse direction (= scripts/optics_tools.py powder()[1]); "
         "total power = <d_par^2> + <d_perp^2> (second-harmonic power polarised parallel and perpendicular to the "
         "fundamental field, both transverse to its propagation, detection without analyser); a lone d33 gives "
         "15/105 + 3/105 = 18/105")


def build(commit):
    MX, TV, AL, KP, KL, DP, GM, R1, KD = (V["maxd"], V["Tvar"], V["alp"], V["kp"], V["kl"], V["dpar"], V["gam"],
                                          V["r1"], V["kdpd"])
    nic = IC["n_checks"]
    gen = (f"generator {REL}/{F_COMP} (md5 {PINS[F_COMP][:8]}; piserver, Python {V['python']}, numpy {V['numpy']}) -> "
           f"{REL}/{F_VAL} (md5 {PINS[F_VAL][:8]}); rows {REL}/{F_GEN} (md5 {GEN_MD5[:8]}); independent check "
           f"{REL}/{F_ICPY} (md5 {PINS[F_ICPY][:8]}; stdlib, separate routes: per-component loops, raw AlP outputs, "
           f"product-rule quadrature, rebuilt Kleinman sets, one-dimensional d_par reductions, regex parse of the QE "
           f"output, values printed in notes and RESULT files) -> {REL}/{F_IC} (md5 {PINS[F_IC][:8]}): {nic} checks "
           f"PASS; sources, formulas, the fixes after the independent verification (VERIFY.md) and the sentence each "
           f"row is meant for: {REL}/{F_README}")
    prov = (f"DERIVED ROW (S2 track derived3; requested by internal referee R1, {doc('R1')}; S2-1 and the S2 row "
            f"rules: reports/decisions/2026-12-02_S2_start.md, reports/s2_20261202/ROW_BUILD_RULINGS.md): "
            f"post-processing of archived files, project documents and summary.csv rows, no new compute; value from "
            f"full-precision JSON fields, rounded once; " + gen)
    prov_lit = (f"LITERATURE ROW (S2 track derived3; requested by internal referee R1 item M3, {doc('R1')}): value "
                f"copied as printed, recorded in {REL}/{F_LIT} (md5 {PINS[F_LIT][:8]}); cross-checked against the "
                f"quotation in validation/optic_antiresonant/normalisation/RESULT.md section 3 by {REL}/{F_ICPY}")
    rows, rmap = [], []

    def add(system, quantity, value, unit, lot, source, note, fields, inrows, item, lit=False):
        rows.append([system, quantity, value, unit, lot, source, DATE, commit,
                     f"R1 {item}: " + note + "; " + (prov_lit if lit else prov)])
        rmap.append({"system": system, "quantity": quantity, "value": value, "unit": unit, "R1_item": item,
                     "derived3_fields": fields, "input_rows": inrows})

    # ================================================================== M1
    p9 = MX["pairs"]["924/440"]
    p6, p4 = MX["pairs"]["693/330"], MX["pairs"]["462/220"]
    pe = MX["pead"]
    pl = MX["production_largest"]
    lot_m1 = (LOT_PILOT_NO3 + "; " + LOT_PILOT_KDP + "; KDP_a d36 in the tetragonal frame = R (-45 deg about c) x Fdd2 "
              "calculation frame; SA_NO3 calculation frame x||a, y||b, z = x cross y (Cc, point group m)")
    src_m1 = srcs("Q3", "STEP1")
    add("SA_NO3", "R_LF_static_LDA_max_abs_d_DFPT_over_max_abs_d_IPA", fx(p9["ratio_SA_NO3"], 4), "-",
        lot_m1 + "; this row: max|d_DFPT| / max|d_IPA| of SA_NO3, each over its own 10 m-allowed components",
        src_m1,
        f"INFORMATION (PLAN 6.5 local-field pilot; diagnostic at the LDA gap, not a go/no-go or production number); "
        f"max|d_DFPT| = |d12| = |d26| = {p9['max_abs_d_DFPT']:.6f} pm/V (L621; equal by construction, the DFPT "
        f"tensor is permutation-symmetric) over max|d_IPA| = |d33| = {p9['max_abs_d_IPA']:.6f} pm/V (L622; IPA |d11| "
        f"{MX['variant_IPA_d11']['abs_d11_IPA']:.6f} is {100 * MX['IPA_d11_over_d33_924']:.2f} % of it) = "
        f"{p9['ratio_SA_NO3']:.6f}; the largest component changes identity with local fields: d33 (IPA, nband_sum "
        f"924 and 693; d12 at 462) -> d12 = d26 (DFPT), while the production tensor (10.8.3, HSE scissor) has d11 "
        f"largest (L180 {pl['1064']['abs_d']:.4f} pm/V at 1064 nm, |d33| {pl['1064']['d33_abs_d']:.4f} (modulus; Re "
        f"d33 {pl['1064']['d33_re_d']:.4f}, the value in the L180 note); lowest omega |d11| "
        f"{pl['lowest_omega']['abs_d']:.4f}, L182); with the IPA side at d11 the ratio is "
        f"{MX['variant_IPA_d11']['ratio_SA_NO3']:.4f}; band trend 693 / 462: {p6['ratio_SA_NO3']:.4f} / "
        f"{p4['ratio_SA_NO3']:.4f}; PEAD numerator (max |d| d12 = d26 {pe['924/440']['max_abs_d_PEAD']:.6f}): "
        f"{pe['924/440']['ratio_SA_NO3']:.4f}",
        ["maxd.pairs.924/440.ratio_SA_NO3", "maxd.pairs.924/440.max_abs_d_DFPT", "maxd.pairs.924/440.max_abs_d_IPA"],
        [621, 622, 180, 182], "M1")
    add("SA_NO3", "R_LF_static_LDA_max_abs_d_factor_to_KDP_a_d36", fx(p9["factor"], 4), "-",
        lot_m1 + "; this row: (max|d_DFPT| / d36_DFPT) / (max|d_IPA| / d36_IPA) = (max|d_DFPT| / max|d_IPA|)(SA_NO3) "
        "/ R_LF(d36, KDP_a_Fdd2), nband_sum 924 / 440", src_m1,
        f"INFORMATION (PLAN 6.5 local-field pilot; diagnostic at the LDA gap, not a go/no-go or production number); "
        f"the factor by which the static LDA local fields of the pilot change the largest-component ratio max|d| / "
        f"d36 of SA_NO3 against KDP_a_Fdd2: {p9['ratio_SA_NO3']:.6f} / {p9['KDP_a_R_LF_d36']:.6f} (L519) = "
        f"{p9['factor']:.6f}; the largest component is not the same on the two sides (DFPT d12 = d26, IPA d33; row "
        f"R_LF_static_LDA_max_abs_d_DFPT_over_max_abs_d_IPA), so this is a factor on the ratio of the largest "
        f"components, not on one component; variants: matched band fractions 693/330 {p6['factor']:.4f}, 462/220 "
        f"{p4['factor']:.4f}; both PEAD numerators {pe['924/440']['factor']:.4f} / {pe['693/330']['factor']:.4f} / "
        f"{pe['462/220']['factor']:.4f} (924/440, 693/330, 462/220); IPA side at d11 (the production largest "
        f"component) {MX['variant_IPA_d11']['factor']:.4f}; |factor - 1| = {abs(p9['factor'] - 1):.4f}, against the "
        f"powder T = {TV['T']:.4f} (L619, |T - 1| {TV['abs_T_minus_1']:.4f}): the max|d| ratio is changed less than "
        f"the powder ratio; applies to the static, no-scissor LDA pilot, not to the production 1064 nm ratio L625 "
        f"(no local-field calculation at 1064 nm exists)",
        ["maxd.pairs.924/440.factor", "maxd.pairs.924/440.KDP_a_R_LF_d36", "maxd.pairs.693/330.factor",
         "maxd.pairs.462/220.factor", "maxd.pead", "maxd.variant_IPA_d11.factor"], [519, 619, 621, 622, 625], "M1")
    tc, rl = MX["T_per_component_d12_d26"], MX["R_LF_d12_d26"]
    add("SA_NO3", "R_LF_static_LDA_ratio_T_d12_d26_to_KDP_a_d36", fx(tc["d12"], 4) + "/" + fx(tc["d26"], 4), "-/-",
        lot_m1 + "; this row: T_il = R_LF(d_il, SA_NO3) / R_LF(d36, KDP_a_Fdd2) for d12 and d26, the largest DFPT "
                 "components", src_m1,
        f"INFORMATION (PLAN 6.5 local-field pilot; diagnostic at the LDA gap, not a go/no-go or production number); "
        f"R_LF(d12) {rl['d12']:.6f}, R_LF(d26) {rl['d26']:.6f} (L620) over R_LF(d36, KDP_a) "
        f"{p9['KDP_a_R_LF_d36']:.6f} (L519) = {tc['d12']:.6f} / {tc['d26']:.6f}; printed so far in the L619 note "
        f"(T_max) and RESULT_q3.md; both above 1: for these single components the ratio to KDP rises with local "
        f"fields, while the powder T (L619) falls; d12 and d26 have the same DFPT value (permutation-symmetric) and "
        f"differ only through the IPA Kleinman asymmetry (IPA d12/d26 1.1627, L622 note), so their two T values "
        f"differ only because of the IPA side (R1 M5)",
        ["maxd.T_per_component_d12_d26", "maxd.R_LF_d12_d26"], [519, 619, 620, 622], "M1")

    # ================================================================== M2 and M13 (FIXES item 8)
    tm = TV["T_matched_band_fractions"]
    bs, bk = TV["R_LF_KP_SA_NO3_band_trend"], TV["R_LF_KP_KDP_a_band_trend"]
    lot_T = (LOT_PILOT_NO3 + "; " + LOT_PILOT_KDP + "; R_LF,KP = (<d_par^2>_DFPT / <d_par^2>_IPA)^1/2 (powder "
             "average, frame-independent); T = R_LF,KP(SA_NO3) / R_LF,KP(KDP_a_Fdd2) (row L619)")
    add("SA_NO3", "R_LF_static_LDA_KP_ratio_T_to_KDP_a_matched_band_fractions_924_440_693_330_462_220",
        "/".join(fx(tm[k], 4) for k in ("924/440", "693/330", "462/220")), "-/-/-",
        lot_T + "; this row: T at matched fractions of the occupied bands, nband_sum 11, 8.25 and 5.5 x nocc on both "
                "sides (SA_NO3 nocc 84: 924 / 693 / 462; KDP_a nocc 40: 440 / 330 / 220)", src_m1,
        f"INFORMATION (PLAN 6.5 local-field pilot); robustness of T: R_LF,KP(SA_NO3) {bs['924']:.4f} / "
        f"{bs['693']:.4f} / {bs['462']:.4f} (L618 note) over R_LF,KP(KDP_a) {bk['440']:.4f} / {bk['330']:.4f} / "
        f"{bk['220']:.4f} = {tm['924/440']:.6f} / {tm['693/330']:.6f} / {tm['462/220']:.6f}; the first value is T of "
        f"record (L619); |T - 1| {TV['abs_T_minus_1_matched']['924/440']:.4f} / "
        f"{TV['abs_T_minus_1_matched']['693/330']:.4f} / {TV['abs_T_minus_1_matched']['462/220']:.4f}, every one "
        f"above 0.20 (the PLAN 6.5 test, protocol row all|protocol_lf_pilot_T_minus_1_limit of the S2 track "
        f"'protocol'); printed so far only in the L619 note and RESULT_q3.md (R8)",
        ["Tvar.T_matched_band_fractions", "Tvar.R_LF_KP_SA_NO3_band_trend", "Tvar.R_LF_KP_KDP_a_band_trend"],
        [520, 618, 619], "M2")
    rp = TV["R_LF_KP_PEAD"]
    add("SA_NO3", "R_LF_static_LDA_KP_ratio_T_to_KDP_a_PEAD_numerators", fx(TV["T_PEAD_both"], 4), "-",
        lot_T + "; this row: both numerators from the PEAD third-order DFPT route (usepead 1) instead of the full "
                "route (usepead 0), nband_sum 924 / 440", src_m1,
        f"INFORMATION (PLAN 6.5 local-field pilot); robustness of T: R_LF,KP with PEAD numerators "
        f"{rp['SA_NO3_924']:.6f} (SA_NO3) / {rp['KDP_a_440']:.6f} (KDP_a) = {TV['T_PEAD_both']:.6f}, against "
        f"{TV['T']:.6f} with the full route (L619); |T - 1| = {TV['abs_T_minus_1_PEAD']:.4f}; printed so far only in "
        f"the L619 note and RESULT_q3.md (R8)",
        ["Tvar.T_PEAD_both", "Tvar.R_LF_KP_PEAD"], [619], "M2")
    add("SA_NO3", "R_LF_static_LDA_KP_ratio_T_abs_T_minus_1", fx(TV["abs_T_minus_1"], 4), "-",
        lot_T + "; this row: |T - 1|", srcs("Q3", "STEP1", "PLAN", "DQ3", "DEC"),
        f"INFORMATION (PLAN 6.5 local-field pilot); |T - 1| = |{TV['T']:.6f} - 1| = {TV['abs_T_minus_1']:.6f}; the "
        f"PLAN 6.5 test (PLAN.md 6.5: 'if R_LF differs between the salts and KDP by more than ~20 %, ratios to KDP do "
        f"not cancel local fields'; DESIGN_Q3_SA_NO3.md: 'If |T - 1| > 0.20, ratios to KDP do not cancel local "
        f"fields'; Anantha ruling R3, 29 Nov 2026: 'the 20 % test on the d ratio (not intensity)'; the limit is "
        f"the protocol row all|protocol_lf_pilot_T_minus_1_limit of the S2 track 'protocol') is exceeded: "
        f"{TV['abs_T_minus_1']:.4f} > 0.20; variants: matched band fractions "
        f"{TV['abs_T_minus_1_matched']['693/330']:.4f} / {TV['abs_T_minus_1_matched']['462/220']:.4f}, PEAD "
        f"{TV['abs_T_minus_1_PEAD']:.4f}, total-power average {KP['pilot']['abs_T_total_minus_1']:.4f} (row "
        f"R_LF_static_LDA_total_power_ratio_T_to_KDP_a); printed so far in the L619 note",
        ["Tvar.abs_T_minus_1", "Tvar.abs_T_minus_1_matched", "Tvar.abs_T_minus_1_PEAD", "Tvar.criterion_text"],
        [619], "M2")
    lot_pst = ("SA_NO3 and KDP_a_Fdd2 on the same protocol: ABINIT 10.8.3 optic (IPA), do_antiresonant .FALSE., SHG = "
               "(R+AR)/2; NC HSE scissors 0.0597507 / 0.0665493 Ha; nband_sum 924 / 440; powder formula "
               "scripts/optics_tools.py powder(): <d_par^2> over 40,000 field directions (Fibonacci sphere) of the "
               "full Re d tensor (non-phase-matched powder d_eff^2); ratio = <d_par^2>(SA_NO3) / <d_par^2>(KDP_a_Fdd2) "
               f"at the lowest optic energy {TV['static_point_E_eV']} eV (the static point of the production grid); "
               "rotation-invariant (each tensor in its own calculation frame)")
    add("SA_NO3", "powder_SHG_x_KDP_lowest_omega_production_ar1083", fx(TV["powder_ratio_static_point_SA_NO3_KDP_a"], 3),
        "x KDP", lot_pst, srcs("S18", "NO3", "KDP_a"),
        f"san_powder_benchmark.json points.static.powder_ratio = {TV['powder_ratio_static_point_SA_NO3_KDP_a']:.6f} "
        f"(recomputed here from the archived optic JSONs with optics_tools.powder() to 1e-12; exact pairing-sum "
        f"average {TV['powder_ratio_static_point_exact']:.6f}); printed so far only in the L187 note ('lowest omega "
        f"5.02'); the 1064 nm value is L187 ({TV['powder_ratio_1064_L187_source']:.6f}); Re d at the same point: "
        f"L642 (SA_NO3), L166 (KDP_a d36); the static-consistent input of the T^2-scaled estimate (row "
        f"powder_SHG_x_KDP_lowest_omega_LF_static_T2_scaled_estimate_production_ar1083)",
        ["Tvar.powder_ratio_static_point_SA_NO3_KDP_a", "Tvar.powder_ratio_static_point_exact"],
        [187, 642, 166], "M13 (FIXES item 8)")
    add("SA_NO3", "powder_SHG_x_KDP_lowest_omega_LF_static_T2_scaled_estimate_production_ar1083",
        fx(TV["both_static_T2_estimate"], 3), "x KDP",
        "ESTIMATE: IPA powder ratio <d_par^2>(SA_NO3) / <d_par^2>(KDP_a_Fdd2) at the lowest optic energy 0.008163 eV "
        "(row powder_SHG_x_KDP_lowest_omega_production_ar1083: ABINIT 10.8.3 optic (IPA), do_antiresonant .FALSE., "
        "SHG = (R+AR)/2; NC HSE scissors 0.0597507 / 0.0665493 Ha; nband_sum 924 / 440; scripts/optics_tools.py "
        "powder()) multiplied by T^2 (static LDA local-field ratio of the nonlinear DFPT pilot, ABINIT 10.0.3, no "
        "scissor; rows L619 and L1119); PBE+D3(BJ) fixed-cell geometries",
        srcs("S18", "Q3", "STEP1"),
        f"ESTIMATE, not a local-field chi(2) calculation: value = P_IPA(static point) x T^2 = "
        f"{TV['powder_ratio_static_point_SA_NO3_KDP_a']:.6f} x {TV['T_squared']:.6f} = "
        f"{TV['both_static_T2_estimate']:.6f} (with the exact average {TV['both_static_T2_estimate_exact']:.6f}); "
        f"the static-consistent variant of L1120 (1064 nm IPA ratio x T^2 = 3.39): here both factors are static, so "
        f"assumption (1) of L1120 drops for the frequency, not for the gap (the pilot has no scissor, the IPA ratio "
        f"has the HSE scissor); assumptions (2) one uniform factor for the whole tensor, (3) the LDA pilot transfers "
        f"to PBE (row R1_linear_LDA_vs_PBE_sciss0_rel_diff_xx_yy_zz) and (4) against KDP_a_Fdd2 only remain; the "
        f"two variants span {TV['both_static_T2_estimate']:.3f} to 3.39, a measure of how much the estimate depends "
        f"on assumption (1); a non-phase-matched average, while the measured sample (2.5 x KDP, L187 note) is "
        f"phase-matchable",
        ["Tvar.both_static_T2_estimate", "Tvar.powder_ratio_static_point_SA_NO3_KDP_a", "Tvar.T_squared"],
        [187, 619, 1119, 1120], "M13 (FIXES item 8)")

    # ================================================================== M3 AlP
    e = AL["runs"]["e30k6/58"]
    K3 = ("k6/38", "k8/38", "k12/38")
    an, li = AL["anchor"], AL["literature"]
    lot_alp_dfpt = ("ABINIT 10.0.3 nonlinear DFPT (2n+1 theorem; static; local fields and the LDA kernel included; mrgddb "
                    "+ anaddb nlflag 3); LDA PW92 (pspxc -1012), PseudoDojo NC-SR 0.4 LDA Al.psp8 / P.psp8; AlP zinc "
                    "blende of the ABINIT tutorial 'nlo' (tnlo_2 / tnlo_6 of the 10.0.3 tag) at its ecut-30 lattice "
                    "constant (acell 7.2511099467 bohr with the FCC rprim: a0 = 10.255 bohr); ecut 30 Ha; k 6x6x6 x 4 "
                    "shifts; only electric-field perturbations; msi, 1 rank, 15-16 Nov 2026; d14 = anaddb Voigt d14 = "
                    "abinit d_123 (Cartesian, P at 1/4 1/4 1/4)")
    lot_alp_opt = ("AlP normalisation test (validation/optic_antiresonant/normalisation): optic of ABINIT 10.0.3 at "
                   "scissor 0 (IPA, length gauge; broadening 0.002 Ha, domega 0.0003 Ha, tolerance 0.002 Ha; NSCF full "
                   "BZ, kptopt 3; 3 DDK) against the nonlinear DFPT d14 of the same crystal, pseudopotentials, ecut and "
                   "k-mesh (" + lot_alp_dfpt + "); R = nlinopt (resonant-only, the 10.0.3 production routine), R+AR = "
                   "nonlin2 with do_antiresonant .FALSE.; static optic d = Re chi_xyz(omega -> 0)/2, with both R and "
                   "R+AR linearly extrapolated to omega = 0 from the first two grid rows (0.008163 and 0.016327 eV; "
                   "norm_summary.json chi_w0, as in the RESULT.md section 5 table)")
    src_alp = srcs("ALP", "ALP_RES") + "; raw outputs under validation/optic_antiresonant/normalisation/runs " \
                                       f"(checked against runs/MD5SUMS.txt md5 {m8('ALP_MD5')})"
    add("AlP_zincblende", "d14_static_LDA_DFPT_full_ecut30_k6_normalisation_test", fx(e["dfpt_full"], 2), "pm/V",
        lot_alp_dfpt + "; full third-order route (DS7, usepead 0)", src_alp,
        f"test system of the optic normalisation check, not a system of the paper; d14 = {e['dfpt_full']:.6f} pm/V "
        f"(anaddb; abinit-printed d_123 the same to 1e-6); the ecut-2.8 tutorial runs reproduce ABINIT's reference "
        f"({AL['runs']['k6/38']['dfpt_full']:.6f} vs tnlo_6 9.318199 pm/V, RESULT.md section 3); eps_inf (DFPT) "
        f"{e['eps_inf_dfpt']:.4f}; the "
        f"literature anchor is the row d14_static_LDA_DFPT_ecut30_k6_over_DalCorso1996_half_chi2_and_Veithen2005_d123",
        ["alp.runs.e30k6/58.dfpt_full", "alp.runs.e30k6/58.eps_inf_dfpt"], [149], "M3")
    add("AlP_zincblende", "d14_static_LDA_DFPT_PEAD_ecut30_k6_normalisation_test", fx(e["dfpt_pead"], 2), "pm/V",
        lot_alp_dfpt + "; PEAD third-order route (DS8, usepead 1)", src_alp,
        f"test system of the optic normalisation check, not a system of the paper; PEAD d14 = {e['dfpt_pead']:.6f} "
        f"pm/V, {100 * (e['dfpt_pead'] / e['dfpt_full'] - 1):+.2f} % from the full route at this k-mesh (the PEAD "
        f"route converges onto the full one with k: " + " / ".join(f"{AL['runs'][r]['dfpt_pead']:.3f}" for r in K3) +
        " vs " + " / ".join(f"{AL['runs'][r]['dfpt_full']:.3f}" for r in K3) + " pm/V at ecut 2.8, k6 / k8 / k12)",
        ["alp.runs.e30k6/58.dfpt_pead"], [], "M3")
    add("AlP_zincblende", "optic_R_over_DFPT_static_d14_ecut30_k6_nbs58", fx(e["R_over_DFPT"], 3), "-",
        lot_alp_opt + "; nband_sum 58 (nband 60, nbdbuf 2); this row: optic R / DFPT (full)", src_alp,
        f"optic R d14 = {e['optic_R']:.4f} pm/V over DFPT {e['dfpt_full']:.4f} pm/V = {e['R_over_DFPT']:.6f}: the "
        f"resonant-only optic route, whose overall factor 2 stands in for the anti-resonant terms at omega -> 0, "
        f"exceeds the local-field DFPT value by the size expected for IPA vs local fields + LDA kernel (the linear "
        f"response at the same settings: row eps_minus_1_IPA_over_DFPT_static_ecut30_k6_nbs58); with the "
        f"anti-resonant terms added and no factor 1/2 it would be 2.3 x DFPT (row "
        f"optic_RAR_over_DFPT_static_d14_ecut30_k6_nbs58); so chi_IPA = (R + AR)/2 in optic's normalisation, the "
        f"SHG route of the paper; the L149 note prints '1.15-1.16' (ecut 2.8 k12 and ecut 30); the range over "
        f"all 10 runs is the row optic_R_over_DFPT_static_d14_min_max_10_runs",
        ["alp.runs.e30k6/58.R_over_DFPT", "alp.runs.e30k6/58.optic_R"], [149], "M3")
    add("AlP_zincblende", "optic_RAR_over_DFPT_static_d14_ecut30_k6_nbs58", fx(e["RAR_over_DFPT"], 3), "-",
        lot_alp_opt + "; nband_sum 58 (nband 60, nbdbuf 2); this row: optic R+AR (nonlin2 .FALSE.) / DFPT (full)",
        src_alp,
        f"optic R+AR d14 = {e['optic_RAR']:.4f} pm/V over DFPT {e['dfpt_full']:.4f} pm/V = {e['RAR_over_DFPT']:.6f}; "
        f"R+AR is even in omega, so it may also be taken at the first grid row (0.008163 eV; RESULT.md section 4 calls "
        f"that row static): {e['optic_RAR_first_row']:.4f} pm/V, ratio {e['RAR_first_row_over_DFPT']:.4f}, which "
        f"rounds to {e['RAR_first_row_over_DFPT']:.3f} instead of {e['RAR_over_DFPT']:.3f} (this row follows the "
        f"linear extrapolation of the RESULT.md section 5 table; the L149 note prints 2.30); "
        f"taken without the factor 1/2 it would need local fields + LDA kernel to remove 57 % of chi(2) while they "
        f"remove about 10 % of eps - 1 (RESULT.md section 6); the production SHG route divides it by 2 "
        f"(SHG = (R+AR)/2, chi_scale 0.5)",
        ["alp.runs.e30k6/58.RAR_over_DFPT", "alp.runs.e30k6/58.optic_RAR", "alp.runs.e30k6/58.RAR_first_row_over_DFPT"],
        [149], "M3")
    add("AlP_zincblende", "optic_RAR_over_R_static_d14_ecut30_k6_nbs58", fx(e["RAR_over_R_nonlin2"], 3), "-",
        lot_alp_opt + "; nband_sum 58; this row: (R+AR)/R at omega -> 0 with both from nonlin2 (do_antiresonant "
                      ".FALSE. / .TRUE.)", src_alp,
        f"(R+AR)/R = {e['RAR_over_R_nonlin2']:.7f} (nonlin2 .TRUE. as R); every one of the 10 runs gives "
        f"{AL['RAR_over_R_nonlin2_min_max'][0]:.7f} to {AL['RAR_over_R_nonlin2_min_max'][1]:.7f}: at omega -> 0 the "
        f"anti-resonant part equals the resonant one, as time-reversal symmetry requires; with R from nlinopt "
        f"{e['RAR_over_R_nlinopt']:.4f}; with R+AR at the first grid row (R extrapolated) "
        f"{e['RAR_first_row_over_R_nonlin2']:.6f} (10 runs {AL['RAR_first_row_over_R_nonlin2_min_max'][0]:.6f} to "
        f"{AL['RAR_first_row_over_R_nonlin2_min_max'][1]:.6f}), the same row value",
        ["alp.runs.e30k6/58.RAR_over_R_nonlin2", "alp.RAR_over_R_nonlin2_min_max",
         "alp.runs.e30k6/58.RAR_first_row_over_R_nonlin2"], [], "M3")
    rr, ra = AL["R_over_DFPT_min_max"], AL["RAR_over_DFPT_min_max"]
    runs_txt = ("ecut 2.8 Ha: k6 nband_sum 12 / 24 / 38, k6c 46, k8 24 / 38, k12 38; ecut 30 Ha: k6 24 / 38 / 58")
    add("AlP_zincblende", "optic_R_over_DFPT_static_d14_min_max_10_runs", fx(rr[0], 3) + "/" + fx(rr[1], 3), "-/-",
        lot_alp_opt + "; ecut 2.8 (tutorial) and 30 Ha; this row: min / max of optic R / DFPT over the 10 runs (" +
        runs_txt + ")", src_alp,
        f"min at k6 nband_sum 12 (ecut 2.8), max at k6c nband_sum 46 (ecut 2.8): the ratio rises with the optic band "
        f"count and is converged in k (" + " / ".join(f"{AL['runs'][r]['R_over_DFPT']:.3f}" for r in K3) +
        " at k6 / k8 / k12, ecut 2.8, 38 bands); RESULT.md prints the range as 1.10-1.21",
        ["alp.R_over_DFPT_min_max", "alp.runs"], [149], "M3")
    add("AlP_zincblende", "optic_RAR_over_DFPT_static_d14_min_max_10_runs", fx(ra[0], 3) + "/" + fx(ra[1], 3), "-/-",
        lot_alp_opt + "; ecut 2.8 (tutorial) and 30 Ha; this row: min / max of optic (R+AR) / DFPT over the 10 runs (" +
        runs_txt + ")", src_alp,
        "min at k6 nband_sum 12, max at k6c nband_sum 46 (both ecut 2.8); twice the R / DFPT range in every run; "
        "RESULT.md prints it as 2.19-2.41; with R+AR at the first grid row instead of extrapolated: "
        f"{AL['RAR_first_row_over_DFPT_min_max'][0]:.4f} / {AL['RAR_first_row_over_DFPT_min_max'][1]:.4f}, the "
        "same row value",
        ["alp.RAR_over_DFPT_min_max", "alp.RAR_first_row_over_DFPT_min_max", "alp.runs"], [149], "M3")
    ec = AL["epsm1_ecut28_k6_k8_k12_nb38"]
    add("AlP_zincblende", "eps_minus_1_IPA_over_DFPT_static_ecut30_k6_nbs58", fx(e["epsm1_IPA_over_DFPT"], 3), "-",
        "AlP normalisation test, linear response at the same settings: optic linopt Re eps_xx (IPA, scissor 0, "
        "omega 0.008163 eV, nband_sum 58) against the DFPT eps_inf (local fields + LDA kernel) of " + lot_alp_dfpt +
        "; this row: (eps_IPA - 1)/(eps_DFPT - 1)", src_alp,
        f"({e['eps_linopt']:.6f} - 1) / ({e['eps_inf_dfpt']:.6f} - 1) = {e['epsm1_IPA_over_DFPT']:.6f}; at ecut 2.8 "
        f"(k6 / k8 / k12, 38 bands) {ec[0]:.4f} / {ec[1]:.4f} / {ec[2]:.4f}; the linear IPA / local-field ratio "
        f"against which the size of optic R / DFPT (row optic_R_over_DFPT_static_d14_ecut30_k6_nbs58) is judged; "
        f"linopt carries no unexplained factor (RESULT.md section 6)",
        ["alp.runs.e30k6/58.epsm1_IPA_over_DFPT", "alp.epsm1_ecut28_k6_k8_k12_nb38"], [], "M3")
    L = json.load(open(os.path.join(HERE, F_LIT)))
    ls, lv = L["sources"], L["values"]
    dc, vt, vd = (lv["AlP_chi2_static_LDA_DalCorso1996"], lv["AlP_d123_static_LDA_Veithen2005_present"],
                  lv["AlP_d123_static_LDA_DalCorso1996_as_tabulated_Veithen2005"])
    if (dc["value"], vt["value"], vd["value"]) != (li["DalCorso1996_chi2"], li["Veithen2005_d123"],
                                                   li["Veithen2005_tabulated_DalCorso_d123"]):
        stop("lit_anchor.json values differ from derived3_values.json alp.literature")

    def lsrc(key):
        s = ls[key]
        return (f"{s['citation']}; read in {s['read_in']} (open preprint, PDF md5 {s['pdf_md5_as_fetched'][:8]}, "
                f"not committed); version of record not read; recorded in {REL}/{F_LIT} (md5 {PINS[F_LIT][:8]})")
    add("AlP_zincblende", "chi2_static_LDA_calc_DalCorso1996", str(dc["value"]), "pm/V",
        "literature calculation: Dal Corso, Mauri, Rubio 1996: " + dc["context"] + "; 28 special k-points; chi(2) in "
        "the chi = 2 d14 convention (validation/optic_antiresonant/normalisation/RESULT.md section 3)",
        lsrc("DalCorso1996") + f"; {dc['where']}",
        f"literature value, not our calculation; printed row: '{dc['row_AlP_as_printed']}' ({dc['columns']}); d = "
        f"chi/2 = 19.5 pm/V (row d14_static_LDA_DFPT_ecut30_k6_over_DalCorso1996_half_chi2_and_Veithen2005_d123)",
        ["alp.literature.DalCorso1996_chi2"], [], "M3", lit=True)
    add("AlP_zincblende", "d123_static_LDA_calc_Veithen2005", str(vt["value"]), "pm/V",
        "literature calculation: Veithen, Gonze, Ghosez 2005: " + vt["context"],
        lsrc("Veithen2005") + f"; {vt['where']}",
        "literature value, not our calculation; the reference value of the ABINIT tutorial 'nlo' for the converged "
        "AlP d36 (doc/tutorial/nlo.md, quoted in RESULT.md section 3); the same code family as ours (ABINIT "
        "nonlinear DFPT), so it checks the setup, not the code; d123 = d14 = d36 for zinc blende",
        ["alp.literature.Veithen2005_d123"], [], "M3", lit=True)
    add("AlP_zincblende", "d123_static_LDA_calc_DalCorso1996_as_tabulated_Veithen2005", str(vd["value"]), "pm/V",
        "literature calculation: Dal Corso, Mauri, Rubio 1996 (LDA, 2n+1 theorem, local fields included) as "
        "tabulated by Veithen, Gonze, Ghosez 2005, Table I",
        lsrc("Veithen2005") + f"; {vd['where']}",
        f"literature value, not our calculation; {vd['context']}; Dal Corso's printed chi(2) 39 pm/V / 2 = 19.5 "
        f"pm/V, which Veithen's table prints as 19 (presumably from Dal Corso's unrounded value; half-up rounding of "
        f"19.5 would give 20); independent of ABINIT",
        ["alp.literature.Veithen2005_tabulated_DalCorso_d123"], [], "M3", lit=True)
    add("AlP_zincblende", "d14_static_LDA_DFPT_ecut30_k6_over_DalCorso1996_half_chi2_and_Veithen2005_d123",
        fx(an["DFPT_over_half_chi2_DalCorso"], 3) + "/" + fx(an["DFPT_over_Veithen_d123"], 3), "-/-",
        lot_alp_dfpt + "; full route; this row: our d14 over d = chi(2)/2 of Dal Corso et al. 1996 (39/2 = 19.5 "
        "pm/V) and over d123 of Veithen et al. 2005 (21 pm/V)",
        src_alp + f"; {REL}/{F_LIT} (md5 {PINS[F_LIT][:8]}; literature values as rows "
                  "chi2_static_LDA_calc_DalCorso1996 and d123_static_LDA_calc_Veithen2005)",
        f"{e['dfpt_full']:.6f} / 19.5 = {an['DFPT_over_half_chi2_DalCorso']:.6f}; {e['dfpt_full']:.6f} / 21 = "
        f"{an['DFPT_over_Veithen_d123']:.6f}: ABINIT's DFPT d is d = chi/2 in the standard convention, with no "
        f"hidden factor 2 (if d equalled chi the first ratio would be {an['DFPT_over_half_chi2_if_d_equalled_chi_information']:.3f}); "
        f"together with the optic / DFPT ratios this fixes the absolute scale of the IPA SHG route; caveats: "
        f"Dal Corso et al. at a0 = 10.19 bohr (ours 10.255) with 28 special k-points, Veithen et al. with "
        f"Troullier-Martins pseudopotentials, 10 Ha and 16x16x16 k; both read in arXiv preprints, the versions of "
        f"record not read",
        ["alp.anchor", "alp.literature"], [], "M3")

    # ================================================================== M4 total-power averages
    S = KP["systems"]
    for k in ("NO3", "H2PO4", "ClO4", "KDP_a", "KDP_b"):
        s = SYSN[k]
        a = S[s]
        add(s, f"d_sq_powder_total_power_par_plus_perp_1064nm_{TAG[k]}_ar1083", fx(a["total"], 5), "(pm/V)^2",
            LOT_PROD[k] + "; this row: Re d at 1064 nm (hbar omega 1.16527 eV), " + F_AVG,
            src(k),
            f"total-power powder average (Eq. (2) of the paper is the longitudinal average <d_par^2>, not the total "
            f"power); <d_par^2> {a['par']:.6f} + <d_perp^2> {a['perp']:.6f} = {a['total']:.6f} (pm/V)^2 "
            f"(perp / par {a['perp_over_par']:.4f}); the closed forms agree with the "
            f"40,000-direction Fibonacci average of optics_tools.powder() to 2e-4 and, in independent_check.py, with "
            f"an exact Gauss-Legendre x uniform-phi product rule to 1e-12; rotation-invariant; unlike <d_par^2>, the "
            f"perpendicular part also sees the non-Kleinman part of d; other conventions (not used for rows): the "
            f"coefficient set printed as the Kurtz-Perry average by Cheng et al. (arXiv:1803.00748, SI Eq. 10: "
            f"19/105, 13/105, 44/105, 13/105, 5/7, cross term over the three cyclic (a, b, c) as printed; Kurtz & "
            f"Perry, J. Appl. Phys. 39 (1968) 3798, not read here) on the Kleinman-symmetrised D gives "
            f"{a['kp_cheng_cyclic_on_D']:.6f} (pm/V)^2, which equals (11/12)<d_par^2> + (7/4)<d_perp^2> of D (D "
            f"perpendicular average {a['perp_D']:.6f}; checked to 1e-12, rotation-invariant; lone d33 19/105 against "
            f"18/105 here); the reading of that cross term over all six orderings (Cheng's mm2 Eq. 11) is not "
            f"rotation-invariant and is not given; dipole-integrated <|P|^2> = <d_par^2> + 2 <d_perp^2> = "
            f"{a['P2']:.6f} (pm/V)^2"
            + ("; NOT BAND-CONVERGED tensor (option A, L323)" if k == "ClO4" else ""),
            [f"kp.systems.{s}.total", f"kp.systems.{s}.par", f"kp.systems.{s}.perp",
             f"kp.systems.{s}.kp_cheng_cyclic_on_D", f"kp.systems.{s}.P2"],
            {"NO3": [694], "H2PO4": [], "ClO4": [323], "KDP_a": [], "KDP_b": []}[k], "M4")
    RT = KP["ratios"]
    par_rows = {("NO3", "KDP_a"): ("L187", 187), ("NO3", "KDP_b"): ("L203", 203), ("H2PO4", "KDP_a"): ("L629", 629),
                ("H2PO4", "KDP_b"): ("L630", 630), ("ClO4", "KDP_a"): ("L631", 631), ("ClO4", "KDP_b"): ("L632", 632)}
    for k in ("NO3", "H2PO4", "ClO4"):
        for kk, lab in (("KDP_a", "KDP"), ("KDP_b", "KDP_b")):
            s, sk = SYSN[k], SYSN[kk]
            x = RT[f"{s}/{sk}"]
            pr = par_rows[(k, kk)]
            add(s, f"powder_SHG_total_power_x_{lab}_1064nm_{TAG[k]}_ar1083", fx(x["total"], 3), "x KDP",
                f"{s} and {sk} on the same protocol (ABINIT 10.8.3 optic (IPA), do_antiresonant .FALSE., SHG = "
                f"(R+AR)/2, NC HSE scissors; settings as their production rows); Re d at 1064 nm; ratio of the "
                f"total-power powder averages (<d_par^2> + <d_perp^2>)({s}) / (<d_par^2> + <d_perp^2>)({sk}); " + F_AVG,
                srcs(k, kk),
                f"total-power variant of the parallel-average ratio {pr[0]}: "
                f"{S[s]['total']:.6f} / {S[sk]['total']:.6f} = {x['total']:.6f}, against the parallel ratio "
                f"{x['par']:.6f} ({pr[0]}; total / parallel {x['total_over_par_ratio']:.4f}); perpendicular-only "
                f"ratio {x['perp']:.4f}; other conventions (not used for rows): the coefficient set printed as "
                f"Kurtz-Perry by Cheng et al., cross term cyclic as printed (= (11/12)<d_par^2> + (7/4)<d_perp^2> of "
                f"the Kleinman-symmetrised tensors) {x['kp_cheng_cyclic_on_D']:.4f}, the dipole-integrated "
                f"<|P|^2> = <d_par^2> + 2 <d_perp^2> {x['P2']:.4f}; rotation-invariant; non-phase-matched averages"
                + ("; NOT BAND-CONVERGED SA_ClO4 tensor (option A, L323)" if k == "ClO4" else ""),
                [f"kp.ratios.{s}/{sk}.total", f"kp.ratios.{s}/{sk}.par", f"kp.ratios.{s}/{sk}.kp_cheng_cyclic_on_D",
                 f"kp.ratios.{s}/{sk}.P2"],
                [pr[1]], "M4")
    PI = KP["pilot"]
    lot_pil = (" ; this row: R_LF,tot = (A_DFPT / A_IPA)^1/2 with A = <d_par^2> + <d_perp^2> of the static pilot "
               "tensors (DFPT numerator and IPA denominator, every allowed component); " + F_AVG)
    for s, lot0, keyp, inr in (("SA_NO3", LOT_PILOT_NO3, "SA_NO3", [618, 621, 622]),
                               ("KDP_a_Fdd2", LOT_PILOT_KDP, "KDP_a_Fdd2", [520, 522, 523])):
        P = PI[keyp]
        add(s, "R_LF_static_LDA_total_power_powder", fx(P["R_LF_total"], 4), "-", lot0 + lot_pil.lstrip(" "),
            src("Q3" if s == "SA_NO3" else "STEP1"),
            f"INFORMATION (PLAN 6.5 local-field pilot; diagnostic at the LDA gap); total-power variant of R_LF,KP: "
            f"A_DFPT {P['DFPT']['total']:.6f} / A_IPA {P['IPA']['total']:.6f} (pm/V)^2 -> "
            f"{P['R_LF_total']:.6f}; parallel only {P['R_LF_par']:.6f} (the row of record, "
            f"{'L618' if s == 'SA_NO3' else 'L520'}), perpendicular only {P['R_LF_perp']:.6f}; the DFPT tensor is "
            f"permutation-symmetric by construction, the IPA tensor is not (static Kleinman asymmetry, a numerical "
            f"incompleteness, R1 M5); the perpendicular average also contains the non-Kleinman part of the IPA "
            f"tensor, which the parallel R_LF,KP does not see; other conventions (not used for rows): the "
            f"coefficient set of Cheng et al., cross term cyclic as printed (= (11/12)<d_par^2> + (7/4)<d_perp^2> "
            f"of the Kleinman-symmetrised tensors) {P['R_LF_kp_cheng_cyclic_on_D']:.4f}, the dipole-integrated "
            f"<|P|^2> {P['R_LF_P2']:.4f}",
            [f"kp.pilot.{keyp}.R_LF_total", f"kp.pilot.{keyp}.R_LF_par", f"kp.pilot.{keyp}.R_LF_perp"], inr, "M4")
    add("SA_NO3", "R_LF_static_LDA_total_power_ratio_T_to_KDP_a", fx(PI["T_total"], 4), "-",
        LOT_PILOT_NO3 + "; " + LOT_PILOT_KDP + "; this row: T_tot = R_LF,tot(SA_NO3) / R_LF,tot(KDP_a_Fdd2), R_LF,tot "
        "from the total-power averages <d_par^2> + <d_perp^2> (" + F_AVG + ")",
        srcs("Q3", "STEP1"),
        f"INFORMATION (PLAN 6.5 local-field pilot; diagnostic at the LDA gap); total-power variant of T: "
        f"{PI['SA_NO3']['R_LF_total']:.6f} / {PI['KDP_a_Fdd2']['R_LF_total']:.6f} = {PI['T_total']:.6f} (T_tot^2 "
        f"{PI['T_total_squared']:.4f}); |T_tot - 1| = {PI['abs_T_total_minus_1']:.4f}, also above 0.20; T with the "
        f"exact parallel average {PI['T_par_exact']:.6f} (the Fibonacci value of record {TV['T']:.6f}, L619 "
        f"0.7514); other conventions (not used for rows): the coefficient set of Cheng et al., cross term cyclic "
        f"as printed, {PI['T_kp_cheng_cyclic_on_D']:.4f}, the dipole-integrated <|P|^2> {PI['T_P2']:.4f}; unlike "
        f"T, T_tot "
        f"also contains the non-Kleinman part of the static IPA tensors (row R_LF_static_LDA_total_power_powder)",
        ["kp.pilot.T_total", "kp.pilot.abs_T_total_minus_1", "kp.pilot.T_par_exact"], [619], "M4")

    # ================================================================== M5 normalised Kleinman spread
    KLR = {"NO3": (186, "L186"), "H2PO4": (175, "L175"), "ClO4": (329, "L329"), "KDP_a": (690, "L690"),
           "KDP_b": (691, "L691")}
    for k in ("NO3", "H2PO4", "ClO4", "KDP_a", "KDP_b"):
        s = SYSN[k]
        q = KL[k]
        n, ln = KLR[k]
        sets = "; ".join(f"{st} Re chi {x['re_chi'][0]:.4f}/{x['re_chi'][1]:.4f}"
                         + (f"/{x['re_chi'][2]:.4f}" if len(x["re_chi"]) > 2 else "")
                         + f" pm/V: {100 * x['norm_spread']:.2f} % (set-normalised {100 * x['spread']:.1f} %)"
                         for st, x in q["sets"].items())
        extra = ""
        if k == "H2PO4":
            q14 = KL["H2PO4_nb14_1288"]
            extra = (f"; on the nb14 EVK at nband_sum 1288 (L245) the largest normalised spread falls to "
                     f"{100 * q14['norm_spread_max']:.1f} % ({q14['norm_spread_max_set']}): the static spread "
                     f"decreases as bands are added (numerical incompleteness)")
        if k == "ClO4":
            extra = "; NOT BAND-CONVERGED tensor (option A, L323)"
        add(s, f"Kleinman_spread_lowest_omega_normalised_by_max_abs_d_{TAG[k]}_ar1083",
            fx(100 * q["norm_spread_max"], 1), "%",
            LOT_PROD[k] + "; this row: largest over the Kleinman sets (members present in the computed components) of "
            "(max - min) of Re chi over the set divided by max |Re chi| over all computed SHG components, at the "
            "lowest optic energy 0.008163 eV (= the L-row spread times optic_analysis.py's relative_size)",
            src(k),
            f"spread normalised by the largest |d| of the tensor instead of within the set ({ln} "
            f"{100 * q['spread_max']:.1f} %, set {q['spread_max_set_L_row']}); max |Re chi| "
            f"{q['max_abs_re_chi_computed']:.6f} pm/V ({q['static_max_abs_d_component']}, |d| = "
            f"{q['max_abs_re_d']:.6f} pm/V); largest normalised set {q['norm_spread_max_set']}; every set: {sets}; "
            f"at omega -> 0 a lossless chi(2) is permutation-symmetric, so the static spread measures the "
            f"incompleteness of the IPA sum (bands, k), not a physical breakdown of Kleinman symmetry" + extra,
            [f"kl.{k}.norm_spread_max", f"kl.{k}.norm_spread_max_set", f"kl.{k}.sets"],
            [n] + ([245] if k == "H2PO4" else []), "M5")

    # ================================================================== M9 max |d_par| over directions
    for k, n_il, ln, frame_txt, route in (
            ("H2PO4", 169, "L169", "the ac mirror plane", "the derived2 one-dimensional reduction for point group m"),
            ("ClO4", 323, "L323", "a general direction (point group 2: no plane is singled out)",
             "a one-dimensional reduction for point group 2 (axis y: d_par = c (D_yyy c^2 + 3 (1 - c^2) q), q the "
             "in-plane quadratic form, maximised for each q in its eigenvalue range)")):
        s = SYSN[k]
        q = DP[s]
        dn = q["direction"]
        add(s, f"max_abs_d_par_over_directions_1064nm_{TAG[k]}_ar1083", fx(q["max_abs_d_par"], 4), "pm/V",
            LOT_PROD[k] + "; Re d at 1064 nm, all allowed components; this row: max over all unit vectors n of "
            "|d_par(n)| = |sum_ijk n_i n_j n_k Re d_ijk| (only the Kleinman-symmetric part of d enters d_par; no "
            "Kleinman assumption is made), i.e. the largest |d_11'| obtainable in any Cartesian frame",
            src(k),
            f"frame-free bound (the SA_NO3 row is L1156, 1.4992 pm/V, same code): |d11'| <= max |d_par| = "
            f"{q['max_abs_d_par']:.6f} pm/V in any rotated, inverted or absolute-structure-reversed frame; reached "
            f"along n = ({dn[0]:.4f}, {dn[1]:.4f}, {dn[2]:.4f}) in the calculation frame, {frame_txt} (signed d_par "
            f"{q['d_par_signed']:.4f}); found on 400,000 Fibonacci directions plus Nelder-Mead (stationarity "
            f"residual {q['stationarity_residual']:.0e}) and, independently, by {route} (independent_check.py; "
            f"agreement to 1e-9 relative); {q['ratio_to_max_abs_d_il']:.3f} x max|d_il| in the paper's frame "
            f"({q['max_abs_d_il_component']} {q['max_abs_d_il_modulus']:.4f} pm/V, {ln})"
            + ("; NOT BAND-CONVERGED tensor (option A, L323)" if k == "ClO4" else ""),
            [f"dpar.{s}.max_abs_d_par", f"dpar.{s}.direction", f"dpar.{s}.ratio_to_max_abs_d_il"],
            [n_il, 1156], "M9")

    # ================================================================== M11 Gamma spread of the HSE06 - PBE shift
    lot_g = ("QE 7.5 pw.x HSE06 (EXX fraction 0.25), PseudoDojo NC-SR v0.4.1 PBE standard, ecutwfc 90 / ecutrho 360 "
             "Ry, Gamma only (K_POINTS 1 1 1; nqx 1x1x1; Gygi-Baldereschi), nbnd 100 (nocc 84), SA_NO3 PBE+D3(BJ) "
             "fixed-cell geometry (the NC run of record of the SA_NO3 scissor, L153); eigenvalues at Gamma of the first "
             f"PBE SCF (eigenvalue header at output line {GM['pbe_eig_header_line']}, after 'End of self-consistent "
             f"calculation' at line {GM['pbe_block_line']}) and of the final HSE06 cycle (header at line "
             f"{GM['hse_eig_header_line']}, after line {GM['hse_block_line']}, before 'EXX self-consistency "
             f"reached'); shift s_n = e_n(HSE06) - e_n(PBE) per band index n (rank "
             f"matching, no state tracking); window W from the Gamma PBE edges: VB bands with e_n >= E_VBM(Gamma) - "
             f"W, CB bands with e_n <= E_CBM(Gamma) + W (S2 default D-12 windows, reports/s2_20261202/S2_DEFAULTS.md)")
    src_g = srcs("HSE", "SC_NO3")
    for W in ("0.5", "1.0"):
        w = GM["windows"][W]
        vb, cb = w["vb_bands_1based"], w["cb_bands_1based"]
        band_txt = (f"VB bands {vb[0]}-{vb[-1]} at " + "/".join(f"{x:.4f}" for x in w["vb_pbe_below_vbm"]) +
                    f" eV below the Gamma VBM, shifts " + "/".join(f"{x:.4f}" for x in w["vb_shifts"]) +
                    f" eV; CB bands {cb[0]}-{cb[-1]} at " + "/".join(f"{x:.4f}" for x in w["cb_pbe_above_cbm"]) +
                    " eV above the Gamma CBM, shifts " + "/".join(f"{x:.4f}" for x in w["cb_shifts"]) + " eV")
        w2 = GM["windows"]["0.2"]
        common = (f"Delta_HSE = s_85 - s_84 = {GM['Delta_HSE']:.4f} eV (L153; Gamma gaps {GM['gap_pbe_Gamma']:.4f} / "
                  f"{GM['gap_hse_Gamma']:.4f} eV); no band within 0.02 eV of the window edges; rank matching by band "
                  f"index is a proxy (no HSE projections, A6_pdos_inputs.md section 7, md5 {m8('A6')}, where the "
                  f"top-10 VB / bottom-10 CB spreads {GM['top10_vb_shift_spread_A6']:.3f} / "
                  f"{GM['bottom10_cb_shift_spread_A6']:.3f} eV are listed as diagnostics); 0.2 eV window (bands 83-84 "
                  f"/ 85-86): {w2['vb_shift_spread']:.4f} / {w2['cb_shift_spread']:.4f} eV, pair deviations "
                  f"{w2['pair_minus_Delta_min']:+.4f} to {w2['pair_minus_Delta_max']:+.4f} eV; Gamma-only HSE06 for "
                  f"the salts against k-mesh HSE06 with q = Gamma for KDP: equal gap errors on the two sides "
                  f"are assumed, not shown")
        add("SA_NO3", f"Delta_HSE_shift_spread_VB_top_CB_bottom_{W}eV_Gamma_NC_rank_matched",
            fx(w["vb_shift_spread"], 4) + "/" + fx(w["cb_shift_spread"], 4), "eV/eV",
            lot_g + f"; this row: W = {W} eV, max - min of s_n over the VB bands / over the CB bands", src_g,
            f"INFORMATION (state dependence of the hybrid correction); {band_txt}; against the +/-0.3 eV "
            f"scissor step of the sensitivity rows: "
            + ("both spreads below 0.3 eV" if max(w["vb_shift_spread"], w["cb_shift_spread"]) < 0.3
               else "the VB spread exceeds 0.3 eV, the CB spread does not") + "; " + common,
            [f"gam.windows.{W}.vb_shift_spread", f"gam.windows.{W}.cb_shift_spread", f"gam.windows.{W}.vb_shifts",
             f"gam.windows.{W}.cb_shifts"], [153], "M11")
        add("SA_NO3", f"Delta_HSE_pair_correction_minus_Delta_HSE_min_max_VB_top_CB_bottom_{W}eV_Gamma_NC_rank_matched",
            sg(w["pair_minus_Delta_min"], 4) + "/" + sg(w["pair_minus_Delta_max"], 4), "eV/eV",
            lot_g + f"; this row: W = {W} eV, min / max over every VB-CB pair (v, c) in the window of (s_c - s_v) - "
                    f"Delta_HSE, the error of the rigid scissor Delta_HSE for the Gamma transition v -> c (negative: "
                    f"the rigid scissor opens that transition more than HSE06 does)", src_g,
            f"INFORMATION; min at (v, c) = ({w['pair_min_bands_v_c'][0]}, {w['pair_min_bands_v_c'][1]}), "
            f"max at ({w['pair_max_bands_v_c'][0]}, {w['pair_max_bands_v_c'][1]}); {band_txt}; against the "
            f"+/-0.3 eV scissor step: "
            + ("every pair deviation within 0.3 eV" if max(abs(w["pair_minus_Delta_min"]),
                                                          abs(w["pair_minus_Delta_max"])) < 0.3
               else "the largest |deviation| exceeds 0.3 eV") + "; " + common,
            [f"gam.windows.{W}.pair_minus_Delta_min", f"gam.windows.{W}.pair_minus_Delta_max",
             f"gam.windows.{W}.pair_min_bands_v_c", f"gam.windows.{W}.pair_max_bands_v_c"], [153], "M11")

    # ================================================================== m2 R1 LDA vs PBE
    AX = ("xx", "yy", "zz")
    lot_r1 = ("SA_NO3, static linear local-field factor R1 = (eps_IPA - 1)/(eps_LF - 1), diagonal xx / yy / zz in the "
              "calculation frame x||a, y||b, z = x cross y (Cc, point group m), no scissor, PBE+D3(BJ) production "
              "geometry, k 5x5x4, ecut 42 Ha; ")
    lot_lda = ("LDA: ABINIT 10.0.3, LDA PW92 (ixc -1012), PseudoDojo NC-SR LDA v0.4; eps_LF = DFPT eps_inf of the "
               "pilot (DS4); eps_IPA = pilot IPA optic Re eps at omega1 = 0.008163 eV, nband_sum 924 (scissor 1e-10 Ha "
               "guard, 0 of record)")
    lot_pbe = ("PBE: ABINIT 10.0.3 DFPT eps_inf (PBE, dfpt_sciss 0; row L206) and ABINIT 10.8.3 optic PBE Re eps at "
               "0.008163 eV, no scissor, nband_sum 924 (optic_pbe_analysis.json md5 268a8910)")
    add("SA_NO3", "R1_linear_IPA_over_LF_LDA_sciss0_xx_yy_zz", "/".join(fx(R1["R1_LDA"][a], 4) for a in AX), "-/-/-",
        lot_r1 + lot_lda, src("Q3"),
        "INFORMATION (PLAN 6.5 local-field pilot); RESULT_q3 R6 (R1_LDA) = (" +
        ", ".join(f"{a} {R1['R1_LDA'][a]:.6f}" for a in AX) + "); recomputed from R6.eps_IPA_LDA_w1 and "
        "R5.eps_LDA_DS4 to 1e-14; printed so far only in RESULT_q3.md",
        ["r1.R1_LDA"], [], "m2")
    add("SA_NO3", "R1_linear_IPA_over_LF_PBE_sciss0_xx_yy_zz", "/".join(fx(R1["R1_PBE_sciss0"][a], 4) for a in AX),
        "-/-/-", lot_r1 + lot_pbe, srcs("Q3", "EPS5"),
        "INFORMATION; RESULT_q3 R6 (R1_PBE_sciss0) = (" +
        ", ".join(f"{a} {R1['R1_PBE_sciss0'][a]:.6f}" for a in AX) + "); independent_check.py recomputes it from "
        "eps_inf_lf_vs_ipa.json cases.sciss0 (DFPT eps 2.53539 / 2.79976 / 2.54434, L206; IPA eps 3.080551 / "
        "3.414678 / 3.071376) to 1e-12; printed so far only in RESULT_q3.md",
        ["r1.R1_PBE_sciss0"], [206], "m2")
    add("SA_NO3", "R1_linear_LDA_vs_PBE_sciss0_rel_diff_xx_yy_zz",
        "/".join(sg(R1["diff_rel_pct"][a], 2) for a in AX), "%/%/%",
        lot_r1 + lot_lda + "; " + lot_pbe + "; this row: 100 (R1_LDA / R1_PBE - 1)", srcs("Q3", "EPS5"),
        "INFORMATION (support for assumption (iii) of the T^2 estimate, the transfer of the LDA pilot to "
        "PBE); " + ", ".join(f"{a} {R1['diff_rel_pct'][a]:+.4f} %" for a in AX) + " (RESULT_q3.md R6: 'The "
        "differences are +0.49 / +0.60 / +0.64 %'); a linear-response check only, no chi(2) in PBE exists: the "
        f"third-order DFPT of ABINIT accepts the LDA only ({doc('DESIGN')}, XC functional row: PBE rejected by "
        "chkinp, also in 10.2.7-10.8.3), which is why the pilot is in LDA",
        ["r1.diff_rel_pct", "r1.R1_LDA", "r1.R1_PBE_sciss0"], [206], "m2")

    # ================================================================== m20 KDP_a absolute static LDA d36 / d14
    lot_k = ("KDP_a_Fdd2 PBE+D3(BJ) fixed-cell geometry; ABINIT 10.0.3; LDA PW92 (ixc -1012); PseudoDojo NC-SR LDA v0.4 "
             "(ed48f671); ecut 42 Ha; k 6x6x6 Gamma; ngfft 96; no scissor; static; tetragonal frame = R (-45 deg about "
             "c) x Fdd2 calculation frame (x||a_o y||b_o z||c): d36_t = (d31 - d32)/2, d14_t = (d15 - d24)/2 of the "
             "Fdd2 components")
    add("KDP_a_Fdd2", "d_static_DFPT_LDA_full_mm2proj_d36_d14_tetragonal_frame",
        fx(KD["DFPT_d36_t"], 6) + "/" + fx(KD["DFPT_d14_t"], 6), "pm/V",
        "ABINIT 10.0.3 nonlinear DFPT (optdriver 5, usepead 0, E-field triple; local fields and the LDA kernel "
        "included) projected onto mm2; " + lot_k, src("STEP1"),
        f"INFORMATION (PLAN 6.5 LF pilot step 1; diagnostic at the LDA gap, not a production number); d36_t = d14_t "
        f"= {KD['DFPT_d36_t']:.10f} pm/V from the Fdd2 components of L522 (d15 = d31, d24 = d32 by construction); "
        f"printed so far only in the L519 note; the absolute local-field d36 of the pilot, for comparison with "
        f"published DFPT or CPKS values of KDP (no such literature value is a row yet); the production "
        f"KDP_a d36 (IPA, HSE scissor, 1064 nm) is L164, a different level of theory",
        ["kdpd.DFPT_d36_t", "kdpd.DFPT_d14_t"], [519, 522, 164], "m20")
    add("KDP_a_Fdd2", "d_static_IPA_LDA_nbs440_d36_d14_tetragonal_frame",
        fx(KD["IPA_d36_t"], 6) + "/" + fx(KD["IPA_d14_t"], 6), "pm/V",
        "ABINIT 10.0.3 optic (IPA, length gauge; A1 wfk_optics_fullbz route), nband_sum 440, scissor 0, static d = "
        "(2 chi(w1) - chi(2 w1))/2, w1 = 0.008163 eV; " + lot_k, src("STEP1"),
        f"INFORMATION (PLAN 6.5 LF pilot step 1); d36_t {KD['IPA_d36_t']:.8f}, d14_t {KD['IPA_d14_t']:.8f} pm/V from "
        f"the Fdd2 components of L523; R_LF = DFPT / IPA = {KD['R_LF_d36']:.4f} / {KD['R_LF_d14']:.4f} (L519); "
        f"printed so far only in the L519 note",
        ["kdpd.IPA_d36_t", "kdpd.IPA_d14_t", "kdpd.R_LF_d36", "kdpd.R_LF_d14"], [519, 523], "m20")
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
    tab = ["| # | R1 item | system | quantity | value | unit | input rows |", "|---|---|---|---|---|---|---|"]
    for i, (r, m) in enumerate(zip(rows, rmap), 1):
        tab.append(f"| {i} | {m['R1_item']} | {r[0]} | {r[1]} | {r[2]} | {r[3]} | "
                   f"{', '.join('L' + str(n) for n in m['input_rows']) or '-'} |")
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
        want = {f"{REL}/{fn}": md5f(os.path.join(HERE, fn)) for fn in (F_VAL, F_IC, F_COMP, F_ICPY, F_GEN, F_MAP,
                                                                        F_LIT)}
        for k, v in IN.items():
            want[v["path"]] = v["md5"]
        for k, (p, m) in DOCS.items():
            want[p] = m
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
        print(f"{i:3d} {r[0]:14s} {r[1]:100s} {r[2]:>22s} {r[3]}")


if __name__ == "__main__":
    main()
