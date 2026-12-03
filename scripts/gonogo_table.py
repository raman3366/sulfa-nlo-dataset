#!/usr/bin/env python3
"""gonogo_table.py: the HANDOVER Stage-3 go/no-go table, built only from results/summary.csv and candidate-row CSVs.

usage (repo root as cwd, Pi venv):
  /root/.venvs/sulfa/bin/python -I scripts/gonogo_table.py            -> reports/gonogo/GONOGO_TABLE.{md,csv}
  /root/.venvs/sulfa/bin/python -I scripts/gonogo_table.py --selftest -> unit tests + live trace checks
  /root/.venvs/sulfa/bin/python -I scripts/gonogo_table.py --san-rows -> reports/gonogo/SAN_benchmark_rows_candidate.csv
  options: --summary PATH, --outdir DIR, --no-write (print only)

Owner decisions of 29 Nov 2026 (reports/decisions/2026-11-29_DECISIONS.md, parsed from its text; the script stops if
the wording is not found): Q1 SAN powder SHG benchmark accepted with stated caveats (verdict 'FAIL as written, accepted
by the owner 29 Nov with caveats'); Q2 SAN Delta n by the orientation range (0.112 within +-30 % of the span of apparent
values, smallest to largest principal-index difference at 546 nm); Q3 NC-recipe gap column (rows from candidate files
are PENDING-APPEND until the lead appends them); Q4 powder SHG is the '>= 0.3 x KDP' metric (max|d| / d36 shown for
information); Q5 the table is issued once SA_SO4 Delta n and SA_Cl eps_inf(LF) are rows, SA_SO4 eps_inf(LF) follows as
an addendum (status line).

What the table holds (HANDOVER.md "Go/no-go (end of week 3)"; PLAN.md 5, 6.6 and D7):
  HSE gap, UV edge, Delta n(1064), Delta n(532), max |d_ij|, powder SHG x computed KDP, for KDP and the five salts,
  benchmarks first (KDP d36 and Delta n; SA_NO3 powder SHG and Delta n), then the "proceed" rule. Supplementary
  columns (PLAN 6.4 cross-checks, not go/no-go criteria): PBE gap, eps_inf with local fields (DFPT), Gamma phonon
  stability, lattice term, phase-matching rows (information only).

Rules kept:
  - every value is a summary.csv row (TRACED, cited by line number, quantity and source file) or a candidate row not
    yet appended (PENDING-APPEND); nothing is typed by hand. Benchmark constants and thresholds are parsed from the text of
    HANDOVER.md and PLAN.md (the script stops if the wording is not found).
  - derived numbers are computed here from traced inputs with the formula shown: the NC-recipe HSE gap (plan
    2026-11-16 section 1, decision D1 b), the UV edge 1240 / E_g (HANDOVER Stage 2), ratios to KDP, and powder SHG
    <d_par^2>(salt) / <d_par^2>(KDP) with scripts/optics_tools.py powder() imported unchanged, on the full Re d
    tensor at 1064 nm read from the source JSON of the traced max|d| / d36 rows.
  - one protocol per ratio: ABINIT 10.8.3 optic, (R+AR)/2 route (D5 option i), NC HSE scissor (D1 option b), for
    the salt and for KDP_a_Fdd2 / KDP_b_ice (D7: both ordered models).
  - summary.csv is read only (append-only file; mixed LF/CRLF; line 118 has a stray quote): anomalies are reported.
Standard library + numpy (via optics_tools).
"""
import argparse
import csv
import datetime
import glob
import hashlib
import io
import json
import os
import re
import subprocess
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "scripts"))

HEADER = ["system", "quantity", "value", "unit", "level_of_theory", "source_file", "date", "git_commit", "note"]
SUMMARY = "results/summary.csv"
OUTDIR = "reports/gonogo"
SYSTEMS = ["KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH", "SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4"]
KDP = ["KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH"]
KDP_REFS = ["KDP_a_Fdd2", "KDP_b_ice"]        # PLAN D7: "'>= 0.3 x KDP' required against both ordered models"
POLAR_SALTS = ["SA_NO3", "SA_H2PO4", "SA_ClO4"]
GO_SALTS = ["SA_H2PO4", "SA_ClO4"]             # HANDOVER: "Proceed if SA_H2PO4 or SA_ClO4 reaches ..."
PROTOCOL = ("ABINIT 10.8.3 optic, IPA length gauge, do_antiresonant .FALSE., SHG = (R+AR)/2 (D5 option i, 16 Nov); "
            "NC HSE06 scissor (D1 option b, 16 Nov); k, ecut and nband_sum per system as in each row")
PA = "PENDING-APPEND"                          # a candidate row (not yet in summary.csv) feeds the cell
DECISIONS = "reports/decisions/2026-11-29_DECISIONS.md"
SAN_ROWS = "reports/gonogo/SAN_benchmark_rows_candidate.csv"
LITERATURE = "reference/plan_research_2026-10-28/plan_literature_result.json"
# Q5: the table is issued when these cells are rows; the addendum cells follow later (they do not block the issue)
ISSUE_NEEDS = [("SA_SO4", "dn1064"), ("SA_SO4", "dn532"), ("SA_Cl", "eps_lf")]
ADDENDUM = [("SA_SO4", "eps_lf")]


def is_nc_gap_quantity(q):
    """an NC-recipe HSE06 gap row (decision Q3): 'E_gap_HSE06...' with an 'NC' token (not the 30 Oct US-Delta
    'E_gap_HSE06_estimate' rows)."""
    return q.startswith("E_gap_HSE06") and re.search(r"(?:^|_)NC(?:_|$)", q, re.I) is not None


def is_uv_quantity(q):
    """a computed UV-edge row (not the measured cut-off)."""
    return re.match(r"(?:UV_edge|lambda_UV|UV_cutoff|lambda_edge)", q, re.I) is not None and "measured" not in q.lower()

# ---------------------------------------------------------------------------------------------------------------
# protocol of record: which summary.csv quantity feeds each cell (first name found wins; later rows supersede
# earlier rows of the same name). Names absent from summary.csv and from every candidate file give MISSING.
# ---------------------------------------------------------------------------------------------------------------
Q = {
    "eg_pbe": {s: ["E_gap_PBE_band_edges"] for s in SYSTEMS},
    "eg_hse_us": {s: ["E_gap_HSE06_estimate"] for s in SYSTEMS},
    "delta_hse_nc": {s: ["Delta_HSE_NC"] for s in SYSTEMS},
    "dn1064": {"KDP_a_Fdd2": ["Delta_n_1064nm_production_ar1083"], "KDP_b_ice": ["Delta_n_1064nm_production_ar1083"],
               "KDP_c_midH": ["Delta_n_1064nm_production_ar1083"], "SA_NO3": ["Delta_n_1064nm_production_ar1083"],
               "SA_H2PO4": ["Delta_n_1064nm_production_ar1083"], "SA_ClO4": ["Delta_n_1064nm_a8_ar1083"],
               "SA_Cl": ["Delta_n_1064nm_v4_ar1083"], "SA_SO4": ["Delta_n_1064nm_v4_ar1083"]},
    "dn532": {"KDP_a_Fdd2": ["Delta_n_532nm_production_ar1083"], "KDP_b_ice": ["Delta_n_532nm_production_ar1083"],
              "KDP_c_midH": ["Delta_n_532nm_production_ar1083"], "SA_NO3": ["Delta_n_532nm_production_ar1083"],
              "SA_H2PO4": ["Delta_n_532nm_production_ar1083"], "SA_ClO4": ["Delta_n_532nm_a8_ar1083"],
              "SA_Cl": ["Delta_n_532nm_v4_ar1083"], "SA_SO4": ["Delta_n_532nm_v4_ar1083"]},
    "shg": {"KDP_a_Fdd2": ["d36_1064nm_production_ar1083"], "KDP_b_ice": ["d36_1064nm_production_ar1083"],
            "KDP_c_midH": ["d36_1064nm_production_ar1083"], "SA_NO3": ["max_abs_d_1064nm_production_ar1083"],
            "SA_H2PO4": ["max_abs_d_1064nm_production_ar1083"], "SA_ClO4": ["max_abs_d_1064nm_a8_ar1083"]},
    "band_check": {"SA_NO3": ["nband_sum_scan_rel_change_max_abs_d_1064nm_ar1083"],
                   "SA_H2PO4": ["nband_sum_scan_rel_change_max_abs_d_1064nm_ar1083"],
                   "SA_ClO4": ["nband_sum_scan_rel_change_max_abs_d_1064nm_a8_ar1083"],
                   "SA_Cl": ["nband_sum_scan_abs_change_Delta_n_1064nm_816_1632_v4_ar1083"],
                   "SA_SO4": ["nband_sum_scan_abs_change_Delta_n_1064nm_912_1824_v4_ar1083"]},
    "kleinman": {"SA_NO3": ["Kleinman_spread_lowest_omega_production_ar1083"],
                 "SA_H2PO4": ["Kleinman_spread_lowest_omega_production_ar1083"],
                 "SA_ClO4": ["Kleinman_spread_lowest_omega_a8_ar1083"]},
    "scissor_sens": {"KDP_a_Fdd2": ["d36_1064nm_scissor_sensitivity_production_ar1083"],
                     "KDP_b_ice": ["d36_1064nm_scissor_sensitivity_production_ar1083"],
                     "SA_NO3": ["max_abs_d_1064nm_scissor_sensitivity_production_ar1083"],
                     "SA_H2PO4": ["max_abs_d_1064nm_scissor_sensitivity_production_ar1083"],
                     "SA_ClO4": ["max_abs_d_1064nm_scissor_sensitivity_a8_ar1083"]},
    "eps_lf": {"KDP_a_Fdd2": ["eps_inf_DFPT_xx_yy_zz_hse"], "KDP_b_ice": ["eps_inf_DFPT_xx_yy_zz_hse"],
               "KDP_c_midH": ["eps_inf_DFPT_xx_zz_hse"], "SA_NO3": ["eps_inf_DFPT_xx_yy_zz_xz_hse"],
               "SA_H2PO4": ["eps_inf_DFPT_xx_yy_zz_xz_hse_nc"], "SA_ClO4": ["eps_inf_DFPT_xx_yy_zz_xz_hse"],
               "SA_Cl": ["eps_inf_DFPT_xx_yy_zz_hse", "eps_inf_DFPT_xx_yy_zz_hse_nc"],
               "SA_SO4": ["eps_inf_DFPT_xx_yy_zz_hse", "eps_inf_DFPT_xx_yy_zz_hse_nc"]},
    "dn_lf": {"KDP_a_Fdd2": ["Delta_n_static_DFPT_hse"], "KDP_b_ice": ["Delta_n_static_DFPT_hse"],
              "KDP_c_midH": ["Delta_n_static_DFPT_hse"], "SA_NO3": ["Delta_n_static_DFPT_hse"],
              "SA_H2PO4": ["Delta_n_static_DFPT_hse_nc"], "SA_ClO4": ["Delta_n_static_DFPT_hse"],
              "SA_Cl": ["Delta_n_static_DFPT_hse", "Delta_n_static_DFPT_hse_nc"],
              "SA_SO4": ["Delta_n_static_DFPT_hse", "Delta_n_static_DFPT_hse_nc"]},
    "phonon": {s: ["Gamma_imaginary_modes_QE_ph"] for s in KDP + POLAR_SALTS},
    "phonon_freq": {s: ["Gamma_freq_lowest_real_optical_max_QE_ph"] for s in KDP + POLAR_SALTS},
    "lattice1064": {s: ["Delta_n_lattice_term_1064nm_QE_ph"] for s in KDP + POLAR_SALTS},
    "san_powder": {"KDP_a_Fdd2": ["powder_SHG_x_KDP_1064nm_production_ar1083"],
                   "KDP_b_ice": ["powder_SHG_x_KDP_b_1064nm_production_ar1083"]},
    "san_measured": ["powder_SHG_x_KDP_measured"],
    "san_dn_measured": ["Delta_n_546nm_measured"],
    "san_uv_measured": ["UV_cutoff_measured"],
    "san_dn_cuts": ["Delta_n_546nm_apparent_principal_cuts_production_ar1083"],
    "san_powder_band": ["powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_ar1083"],
    "pm_san": ["powder_SHG_PM_x_KDP_a_1064nm_LF_static_mul_ar1083", "powder_SHG_PM_x_KDP_a_1064nm_LF_static_add_ar1083"],
    "r_lf_kdp": ["R_LF_static_LDA_KP_powder"],
    # max|d| / d36, powder, d_eff,rms and Delta n + lattice rows in summary.csv (traced and recomputed here, not
    # re-derived, where they exist; the S2 rows L625-L637 and L768-L777 of 2 Dec 2026, decision S2-1)
    "ratio_row": {"KDP_a_Fdd2": ["max_abs_d_over_KDP_a_d36_1064nm_production_ar1083",
                                 "max_abs_d_over_KDP_a_d36_1064nm_a8_ar1083"],
                  "KDP_b_ice": ["max_abs_d_over_KDP_b_d36_1064nm_production_ar1083",
                                "max_abs_d_over_KDP_b_d36_1064nm_a8_ar1083"]},
    "powder_row": {"KDP_a_Fdd2": ["powder_SHG_x_KDP_1064nm_production_ar1083", "powder_SHG_x_KDP_1064nm_a8_ar1083"],
                   "KDP_b_ice": ["powder_SHG_x_KDP_b_1064nm_production_ar1083",
                                 "powder_SHG_x_KDP_b_1064nm_a8_ar1083"]},
    "deff_row": ["d_eff_rms_par_powder_1064nm_production_ar1083", "d_eff_rms_par_powder_1064nm_a8_ar1083"],
    "dn_lat_row": ["Delta_n_1064nm_with_lattice_term_production_ar1083", "Delta_n_1064nm_with_lattice_term_a8_ar1083"],
    "kdpc_pipeline": ["d36_lowest_omega_expedge_RAR2"],
    "dn_scissor_sens": {"SA_Cl": ["Delta_n_1064nm_scissor_sensitivity_v4_ar1083"],
                        "SA_SO4": ["Delta_n_1064nm_scissor_sensitivity_v4_ar1083"]},
    "pm_info": {"SA_NO3": ["powder_SHG_PM_x_KDP_a_1064nm_LF_static_mul_ar1083",
                           "powder_SHG_PM_x_KDP_a_1064nm_LF_static_add_ar1083"],
                "SA_H2PO4": ["powder_SHG_PM_x_KDP_a_1064nm_LF_static_mul_ar1083",
                             "powder_SHG_PM_x_KDP_a_1064nm_LF_static_add_ar1083",
                             "PM_max_abs_d_eff_typeI_1064nm_nbs1288_nb14_ar1083"]},
}

# What a non-traced cell waits for (job / ruling). Reviewed against PROGRESS.md 2026-11-29 10:55 IST and
# reports/decisions/2026-11-29_DECISIONS.md; the status itself (MISSING / PENDING-APPEND / TRACED) is computed.
WAITS_REVIEWED = "PROGRESS.md 2026-11-29 10:55 IST; reports/decisions/2026-11-29_DECISIONS.md"
WAITS = {
    ("SA_SO4", "dn"): "msi 10.8.3 linear-optic rerun chain of validation/v4/SA_SO4/RUNBOOK.md section 5 step 6 "
                      "submitted 29 Nov 09:03 IST (13 jobs, est. 3.3 h, msi:/data/runs/v4_reruns/SA_SO4; A3_prod "
                      "rerun accepted by the owner's full-precision rule, decision 'New limits' (2) of 29 Nov), then "
                      "optic_analysis, band check, candidate rows and the guarded append (tools/append_rows.py); "
                      "blocks the issue of the table (decision Q5)",
    ("SA_Cl", "eps_lf"): "SA_Cl Q2 (DFPT eps_inf chain) on rit-hpc: efield_x/y_sciss0 done (01:55/01:58 UTC 29 Nov), "
                         "efield_z_sciss0 + efield_x_hse running (PROGRESS 2026-11-29 09:42), then mrgddb/anaddb_sciss0, "
                         "efield_y/z_hse, mrgddb/anaddb_hse (validation/q2_SA_Cl_rithpc_20261126/ORDER.txt); then "
                         "analysis and rows; blocks the issue of the table (decision Q5)",
    ("SA_SO4", "eps_lf"): "SA_SO4 Q2 submitted on rit-hpc 29 Nov 09:42 IST (16 jobs, nscf_half running; est. end 3-6 "
                          "Dec, PROGRESS 2026-11-29 09:42); then analysis and rows; ADDENDUM to the issued table "
                          "(decision Q5), does not block the issue",
    ("SA_Cl", "eg_hse"): "decision Q3 (29 Nov): NC recipe; the NC-recipe term E_g(QE-US PBE, Gamma) of SA_Cl is not a "
                         "summary.csv row nor in a candidate file yet. Two records quote it from different files that "
                         "differ in the last printed digit: validation/hse_nc_crosscheck/SA_Cl/RESULT.md from "
                         "/root/sulfa-nlo-archive/v1_c3_final/runs/SA_Cl/02_qe_electronic/hse_gap.seg0.out, "
                         "reports/PLAN_2026-11-16_decisions.md section 1 from /root/sulfa-nlo-archive/v1_c2_hse_k111/"
                         "hse_gap.seg0.out; the NC-gap rows (track A) pick the source, the lead appends them",
    ("SA_NO3", "phonon"): "SA_NO3 B5 Gamma phonons complete (rit-hpc collect + dynmat) and pulled; ruling R1 decided "
                          "29 Nov (real part of the symmetry-allowed blocks); rows: candidate file, then the lead's "
                          "append",
    ("SA_H2PO4", "phonon"): "SA_H2PO4 B5 Gamma phonons complete (s7 c11-c14 + collect + dynmat) and pulled; ruling R1 "
                            "decided 29 Nov (real part of the symmetry-allowed blocks); rows: candidate file, then "
                            "the lead's append",
    ("KDP_c_midH", "dn"): "no compute: results/stage3/KDP_c_midH/production_ar1083/optic_hse_analysis.json exists "
                          "(cited in the note of summary.csv row Delta_n_static_DFPT_hse of KDP_c_midH) but no "
                          "production_ar1083 d36 / Delta n rows were appended; not needed for D7 (models a and b)",
    ("KDP_c_midH", "shg"): "as KDP_c_midH Delta n: rows not appended (no compute); KDP_c is the midpoint-H pipeline "
                           "check, not a D7 reference",
    ("SA_NO3", "san_rows"): "no compute: HANDOVER Stage 3 asks for the measured SAN birefringence (value, wavelength) "
                            "and UV edge as summary.csv rows with figure numbers; candidate rows from the recorded "
                            "literature reading: scripts/gonogo_table.py --san-rows -> " + SAN_ROWS + "; the lead "
                            "appends them (tools/append_rows.py)",
}
OWNER_QUESTIONS = []   # filled by build()
# KDP_c mid-H: pipeline check / reference saddle-point structure (Anantha, 24 Nov 2026), SI only; its rows are
# shown, but no derived cell is made for it (every printed number is a row, S2 default D-1).
PIPELINE_ONLY = ("KDP_c mid-H is the pipeline check / reference saddle-point structure (Anantha, 24 Nov 2026; SI "
                 "only): no derived cell, and no row for this quantity (S2 default D-6)")
# Issue of the table (decision Q5 and the S2 decisions): once ready, the status line reads ISSUED with this basis.
ISSUED = dict(date="2 Dec 2026",
              basis="Anantha, 2 Dec 2026: defaults 'All approved' (S2-5) and 'i take all decisions ... whatever i am "
                    "deciding is teams decision' (S2-9), reports/decisions/2026-12-02_S2_start.md; issued by the lead "
                    "after the S2-1 rows were appended, so that every cell is a row")


# ---------------------------------------------------------------------------------------------------------------
# parsing
# ---------------------------------------------------------------------------------------------------------------
class Row:
    __slots__ = ("line", "origin", "f")

    def __init__(self, line, fields, origin=SUMMARY):
        self.line, self.origin, self.f = line, origin, dict(zip(HEADER, fields))

    def __getattr__(self, k):
        try:
            return self.f[k]
        except KeyError:
            raise AttributeError(k)

    @property
    def ref(self):
        return f"L{self.line}" if self.origin == SUMMARY else f"{self.origin}:{self.line}"


def parse_csv_bytes(raw, origin=SUMMARY, has_header=True):
    """Parse an append-only summary-format CSV line by line. Returns (rows, anomalies, line_endings).
    Accepts LF and CRLF on any line; a record with more than 9 fields (unescaped quote inside a quoted note) keeps
    fields 1-8 and re-joins the rest with ',' as the note; fewer than 9 fields is padded and reported."""
    anomalies, rows = [], []
    if raw.startswith(b"\xef\xbb\xbf"):
        anomalies.append(dict(line=1, kind="bom", detail="UTF-8 byte-order mark at the start"))
        raw = raw[3:]
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as e:
        anomalies.append(dict(line=0, kind="encoding", detail=str(e)))
        text = raw.decode("utf-8", errors="replace")
    phys = text.split("\n")
    trailing_newline = phys[-1] == ""
    if trailing_newline:
        phys = phys[:-1]
    else:
        anomalies.append(dict(line=len(phys), kind="no_final_newline", detail="last line has no line ending"))
    ends = []
    for i, ln in enumerate(phys, 1):
        crlf = ln.endswith("\r")
        is_last_unterminated = (i == len(phys) and not trailing_newline)
        ends.append("none" if is_last_unterminated and not crlf else ("CRLF" if crlf else "LF"))
        body = ln[:-1] if crlf else ln
        if body.strip() == "":
            anomalies.append(dict(line=i, kind="blank_line", detail="empty line"))
            continue
        fields = next(csv.reader([body]))
        if i == 1 and has_header:
            if fields != HEADER:
                anomalies.append(dict(line=1, kind="header", detail=f"header differs: {fields}"))
            continue
        if len(fields) > len(HEADER):
            anomalies.append(dict(line=i, kind="extra_fields",
                                  detail=f"{len(fields)} fields (expected {len(HEADER)}): a stray/unescaped quote "
                                         f"inside the quoted note; fields 9-{len(fields)} re-joined with ',' "
                                         f"(quantity {fields[1]})"))
            fields = fields[:8] + [",".join(fields[8:])]
        elif len(fields) < len(HEADER):
            anomalies.append(dict(line=i, kind="missing_fields", detail=f"{len(fields)} fields; padded"))
            fields = fields + [""] * (len(HEADER) - len(fields))
        rows.append(Row(i, fields, origin))
    # whole-text parse must give the same record count (no multi-line records)
    whole = list(csv.reader(io.StringIO(text.replace("\r\n", "\n"))))
    whole = [r for r in whole if r]
    if len(whole) != len([ln for ln in phys if ln.strip()]):
        anomalies.append(dict(line=0, kind="record_count", detail=f"whole-file csv parse gives {len(whole)} records "
                                                                 f"for {len(phys)} physical lines"))
    return rows, anomalies, ends


def run_lengths(ends):
    out, start = [], 1
    for i in range(1, len(ends) + 1):
        if i == len(ends) or ends[i] != ends[i - 1]:
            out.append((ends[start - 1], start, i))
            start = i + 1
    return out


def row_checks(rows):
    """content anomalies: duplicates, date / commit format, vc-relaxed label (results/ERRATA.md)."""
    an, seen = [], {}
    for r in rows:
        seen.setdefault((r.system, r.quantity), []).append(r)
        if not re.fullmatch(r"\d{4}-\d{2}-\d{2}", r.date or ""):
            an.append(dict(line=r.line, kind="date_format", detail=f"date {r.date!r}"))
        if not re.fullmatch(r"[0-9a-f]{7,40}", r.git_commit or ""):
            an.append(dict(line=r.line, kind="commit_format", detail=f"git_commit {r.git_commit!r}"))
    for (s, q), rs in seen.items():
        if len(rs) > 1:
            same = len({x.value for x in rs}) == 1
            an.append(dict(line=rs[-1].line, kind="duplicate_key",
                           detail=f"{s} / {q} on lines {', '.join(str(x.line) for x in rs)} "
                                  f"({'same value' if same else 'DIFFERENT values'}; the last line is used)"))
    return an


def errata_vc_lines():
    """line numbers listed in results/ERRATA.md as mislabelled 'vc-relaxed' (27 Nov)."""
    p = os.path.join(REPO, "results", "ERRATA.md")
    if not os.path.exists(p):
        return set()
    txt = open(p, encoding="utf-8").read()
    m = re.search(r"\*\*Geometry label\.\*\*.*?lines ([\d–\-, and]+)\(", txt, re.S)
    out = set()
    for a, b in re.findall(r"(\d+)\s*[–-]\s*(\d+)", m.group(1) if m else ""):
        out.update(range(int(a), int(b) + 1))
    return out


def find_candidate_files():
    """every CSV in the repo (not .git, not summary.csv) whose header equals summary.csv's."""
    out = []
    for p in sorted(glob.glob(os.path.join(REPO, "**", "*.csv"), recursive=True)):
        rel = os.path.relpath(p, REPO)
        if rel.startswith((".git",)) or rel == SUMMARY:
            continue
        try:
            with open(p, "rb") as fh:
                first = fh.readline().decode("utf-8", errors="replace").strip("\r\n")
        except OSError:
            continue
        f1 = next(csv.reader([first]), [])
        if f1 == HEADER:
            out.append((rel, True))
        elif (len(f1) >= len(HEADER) and f1[0] in SYSTEMS + ["all"] and re.fullmatch(r"\d{4}-\d{2}-\d{2}", f1[6])
              and f1[7].strip()):
            out.append((rel, False))          # headerless file of summary-format rows (commit may be a placeholder)
    return out


def classify_candidates(summary_rows, cand_files):
    """for each candidate row: APPENDED (same system, quantity, value, unit in summary.csv), CONFLICT (same system and
    quantity, other value) or PENDING (system/quantity absent)."""
    have = {}
    for r in summary_rows:
        have.setdefault((r.system, r.quantity), []).append(r)
    files, pending = [], []
    for rel, hdr in cand_files:
        rows, an, _ = parse_csv_bytes(open(os.path.join(REPO, rel), "rb").read(), origin=rel, has_header=hdr)
        counts = dict(APPENDED=0, CONFLICT=0, PENDING=0)
        detail = []
        for r in rows:
            hits = have.get((r.system, r.quantity), [])
            if any(h.value == r.value and h.unit == r.unit for h in hits):
                st = "APPENDED"
            elif hits:
                st = "CONFLICT"
                detail.append(f"{r.system}/{r.quantity}: candidate {r.value!r} vs summary L{hits[-1].line} "
                              f"{hits[-1].value!r}")
            else:
                st = "PENDING"
                pending.append(r)
            counts[st] += 1
        files.append(dict(file=rel, header=hdr, rows=len(rows), md5=md5(os.path.join(REPO, rel)), anomalies=len(an),
                          conflicts=detail, **counts))
    return files, pending


def md5(path, n=None):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()[:n] if n else h.hexdigest()


def fnum(v):
    """leading float of a summary value ('1.8524 (0.0680757 Ha)' -> 1.8524), or None."""
    m = re.match(r"\s*([+-]?\d+(?:\.\d*)?(?:[eE][+-]?\d+)?)", v or "")
    return float(m.group(1)) if m else None


def decimals(v):
    m = re.match(r"\s*[+-]?\d+\.(\d+)", v or "")
    return len(m.group(1)) if m else 0


def frame_of(row):
    """the Cartesian-frame clause of a row's level_of_theory (else its note), as written there."""
    for txt in (row.level_of_theory, row.note):
        parts = re.split(r";", txt or "")
        for i, part in enumerate(parts):
            if "frame" in part:
                out = part
                while out.count("(") > out.count(")") and i + 1 < len(parts):   # keep a bracket that spans a ';'
                    i += 1
                    out += ";" + parts[i]
                return out.strip()
    return ""


def first_path(src):
    """first file path of a source_file field and the md5 prefix written right after it, if any."""
    m = re.match(r"\s*([^\s;(]+)(?:\s*\(md5 ([0-9a-f]{6,32})\))?", src or "")
    return (m.group(1), m.group(2)) if m else (None, None)


# ---------------------------------------------------------------------------------------------------------------
# acceptance constants, parsed from HANDOVER.md / PLAN.md text (never typed here)
# ---------------------------------------------------------------------------------------------------------------
def norm(t):
    return re.sub(r"\s+", " ", t)


def constants(repo=REPO):
    H = norm(open(os.path.join(repo, "HANDOVER.md"), encoding="utf-8").read())
    P = norm(open(os.path.join(repo, "PLAN.md"), encoding="utf-8").read())

    def grab(pat, txt, what):
        m = re.search(pat, txt)
        if not m:
            raise SystemExit(f"STOP: acceptance wording not found ({what}): /{pat}/")
        return m

    c = {}
    m = grab(r"KDP d36 within a factor of (\d+) of ([\d.]+) pm/V and Δn within ±(\d+) %; nitrate powder SHG "
             r"within a factor of (\d+) of experiment and Δn within ±(\d+) %", H, "HANDOVER benchmarks")
    c.update(kdp_d36_factor=float(m.group(1)), kdp_d36_ref=float(m.group(2)), kdp_dn_tol_pct=float(m.group(3)),
             san_powder_factor=float(m.group(4)), san_dn_tol_pct=float(m.group(5)),
             src_benchmarks="HANDOVER.md, Go/no-go: '" + m.group(0) + "'")
    m = grab(r"Proceed\*\* if SA_H2PO4 or SA_ClO4 reaches E_g\(HSE\) > (\d+(?:\.\d+)?) eV \*\*and\*\* powder SHG "
             r"≥ ([\d.]+) × KDP", H, "HANDOVER proceed rule")
    c.update(go_gap_eV=float(m.group(1)), go_powder=float(m.group(2)),
             src_proceed="HANDOVER.md, Go/no-go: '" + m.group(0).replace("**", "") + "'")
    m = grab(r"λ ≈ (\d+) / E_g\(HSE\) nm", H, "HANDOVER UV edge")
    c.update(uv_hc=float(m.group(1)), src_uv="HANDOVER.md Stage 2: '" + m.group(0) + "'")
    m = grab(r"Primary test at 532 nm: ([\d.]+), ±(\d+) %", P, "PLAN 6.6 KDP Δn 532")
    c.update(kdp_dn532_ref=float(m.group(1)), src_kdp_dn="PLAN.md 6.6: '" + m.group(0) + "'")
    m = grab(r"At 1064 nm: ([\d.]+) \(window ([\d.]+)–([\d.]+)\), with the ph.x lattice term added", P,
             "PLAN 6.6 KDP Δn 1064")
    c.update(kdp_dn1064_ref=float(m.group(1)), kdp_dn1064_lo=float(m.group(2)), kdp_dn1064_hi=float(m.group(3)),
             src_kdp_dn1064="PLAN.md 6.6: '" + m.group(0) + "'")
    m = grab(r"Δn ([\d.]+) at (\d+) nm, an apparent value, compared with n_max − n_min and the range over plate "
             r"orientations", P, "PLAN 6.6 SAN Δn")
    c.update(san_dn_ref=float(m.group(1)), san_dn_nm=m.group(2), src_san_dn="PLAN.md 6.6: '" + m.group(0) + "'")
    m = grab(r"UV cut-off (\d+) nm", P, "PLAN 6.6 SAN UV")
    c.update(san_uv_nm=float(m.group(1)), src_san_uv="PLAN.md 6.6: '" + m.group(0) + "'")
    m = grab(r"powder SHG ([\d.]+) × KDP, compared through d_eff² with the same powder formula", P, "PLAN 6.6 SAN SHG")
    c.update(san_powder_plan=float(m.group(1)), src_san_powder="PLAN.md 6.6: '" + m.group(0) + "'")
    m = grab(r"Jia 2020's ABINIT optic ([\d.]+) pm/V\. Our own geometry and scissor differ, so the tolerance is (\d+) %",
             P, "PLAN 6.6 KDP_c pipeline")
    c.update(jia_d36=float(m.group(1)), jia_tol_pct=float(m.group(2)), src_jia="PLAN.md 6.6: '" + m.group(0) + "'")
    m = grab(r"\"≥ 0\.3 × KDP\" must pass against \(a\) and \(b\)", P, "PLAN 6.6 D7 both models")
    c.update(src_d7="PLAN.md 6.6: '" + m.group(0) + "'")
    return c


def decisions(repo=REPO, path=DECISIONS, text=None):
    """the owner's go/no-go decisions Q1-Q5 of 29 Nov 2026, parsed from the decision record (never typed here).
    Stops if a row or its deciding phrase is not found. `text` replaces the file content (tests)."""
    raw = text if text is not None else open(os.path.join(repo, path), encoding="utf-8").read()
    hd = re.search(r"# Anantha's decisions, (\d+ \w+ \d{4})", raw)
    if not hd:
        raise SystemExit(f"STOP: decision record header not found in {path}")
    rows = {m.group(1): norm(m.group(2)).strip().replace("\\|", "|")       # markdown '\|' -> '|'
            for m in re.finditer(r"^\| Go/no-go (Q\d) \| (.*) \|[ \t]*$", raw, re.M)}
    need = {"Q1": r"\*\*accept with stated caveats\*\*", "Q2": r"\*\*orientation range\*\*",
            "Q3": r"\*\*NC recipe\*\*", "Q4": r"\*\*powder SHG\*\*", "Q5": r"\*\*Wait ~1 day\*\*"}
    d = dict(date=hd.group(1), src=path)
    for q, pat in need.items():
        if q not in rows or not re.search(pat, rows[q]):
            raise SystemExit(f"STOP: decision {q} wording not found in {path}: /{pat}/")
        d[q] = rows[q]
    m = re.search(r"within ±(\d+) % of the span of attainable apparent values, smallest to largest principal-index "
                  r"difference", d["Q2"])
    if not m:
        raise SystemExit("STOP: decision Q2 rule wording not found")
    d["q2_tol_pct"] = float(m.group(1))
    m = re.search(r"\(([^()]*?), ([^()]*?)\), then issue; (.*?) as an addendum", d["Q5"])
    if not m:
        raise SystemExit("STOP: decision Q5 wording not found")
    d["q5_wait"], d["q5_addendum"] = [m.group(1), m.group(2)], m.group(3)
    m = re.search(r"\((IPA without local fields, KDP pilot R_LF ([\d.]+)); (phase-matched measurement vs "
                  r"non-phase-matched computed average); (band sensitivity \+([\d.]+) %)\); (.*?adds evidence)", d["Q1"])
    if not m:
        raise SystemExit("STOP: decision Q1 caveat wording not found")
    d["q1_caveats"] = [m.group(1), m.group(3), m.group(4), m.group(6)]
    d["q1_rlf"], d["q1_band_pct"] = float(m.group(2)), float(m.group(5))
    short = re.sub(r"^(\d+) (\w{3})\w* \d{4}$", r"\1 \2", d["date"])          # '29 November 2026' -> '29 Nov'
    d["q1_verdict"] = f"FAIL as written, accepted by the owner {short} with caveats"
    return d


def san_literature(repo=REPO):
    """the SAN measured birefringence and UV cut-off as recorded from Zhang et al., Chem. Sci. 2026 (text of
    reference/plan_research_2026-10-28/plan_literature_result.json, key san_chem_sci_2026; never typed here)."""
    t = json.load(open(os.path.join(repo, LITERATURE), encoding="utf-8"))["san_chem_sci_2026"]
    t = norm(t if isinstance(t, str) else json.dumps(t, ensure_ascii=False))
    out = {}
    m = re.search(r"\(b\) Birefringence: ([\d.]+) at (\d+) nm\. Measured on (.*?): crystal thickness T = ([\d.]+) um, "
                  r"retardation ([\d.]+) nm, dn = R/T \((Fig\. [^,]+), (ESI p\. S\d+)\)\. (The orientation of the plate is "
                  r"not stated[^.]*)\.", t)
    if not m:
        raise SystemExit("STOP: SAN birefringence record not found in " + LITERATURE)
    out.update(dn=m.group(1), dn_nm=m.group(2), dn_method=m.group(3), T_um=float(m.group(4)), R_nm=float(m.group(5)),
               dn_fig=m.group(6), dn_esi=m.group(7), dn_orient=m.group(8)[0].lower() + m.group(8)[1:])
    m = re.search(r"\(c\) UV edge: cut-off at (\d+) nm from (the transmission spectrum of a crystal under 1 mm thick), "
                  r"quoted as an 'optical bandgap of ([\d.]+) eV' \((Fig\. \w+), (Fig\. S\d+)\)", t)
    if not m:
        raise SystemExit("STOP: SAN UV-edge record not found in " + LITERATURE)
    out.update(uv=m.group(1), uv_method=m.group(2), uv_eV=m.group(3), uv_fig=m.group(4), uv_esi=m.group(5))
    m = re.search(r"^Source: (Zhang), [^.]*?, (Chem\. Sci\. 2026, \d+, \d+-\d+), (doi:10\.1039/d5sc09306f)\.", t)
    if not m:
        raise SystemExit("STOP: SAN citation not found in " + LITERATURE)
    out["cite"] = f"{m.group(1)} et al., {m.group(2)}, {m.group(3)}"
    return out


# ---------------------------------------------------------------------------------------------------------------
# apparent birefringence of a plate (decision Q2: orientation range)
# ---------------------------------------------------------------------------------------------------------------
def plate_indices(eps, s):
    """the two refractive indices seen at normal incidence on a plate with unit normal s (light along s): 1/sqrt of
    the eigenvalues of the impermeability eta = eps^-1 restricted to the plane perpendicular to s (the central
    section of the index ellipsoid). eps: real symmetric 3x3 (Re eps at the wavelength). Returns (n_low, n_high)."""
    import numpy as np
    eps = np.asarray(eps, float)
    s = np.asarray(s, float)
    s = s / np.linalg.norm(s)
    a = np.array([1.0, 0, 0]) if abs(s[0]) < 0.9 else np.array([0, 1.0, 0])
    u = np.cross(s, a)
    u /= np.linalg.norm(u)
    v = np.cross(s, u)
    eta = np.linalg.inv(eps)
    B = np.array([[u @ eta @ u, u @ eta @ v], [v @ eta @ u, v @ eta @ v]])
    lam = np.linalg.eigvalsh(B)                              # ascending 1/n^2 -> n descending
    return float(1 / np.sqrt(lam[1])), float(1 / np.sqrt(lam[0]))


def plate_dn(eps, s):
    lo, hi = plate_indices(eps, s)
    return hi - lo


def apparent_dn_range(eps, n_dirs=20000):
    """principal indices n1 <= n2 <= n3, the apparent Delta n of plates cut normal to each principal axis, the
    sampled range over all plate normals (Fibonacci sphere, upper hemisphere is enough: Delta n(s) = Delta n(-s)) and
    the optic-axis angle V_z from the n3 axis (tan^2 V_z = (1/n1^2 - 1/n2^2) / (1/n2^2 - 1/n3^2))."""
    import numpy as np
    eps = np.asarray(eps, float)
    w, vec = np.linalg.eigh(eps)
    n = np.sqrt(w)
    cuts = {"normal || n1 axis: n3 - n2": plate_dn(eps, vec[:, 0]), "normal || n3 axis: n2 - n1": plate_dn(eps, vec[:, 2]),
            "normal || n2 axis: n3 - n1": plate_dn(eps, vec[:, 1])}
    i = np.arange(n_dirs) + 0.5
    z = i / n_dirs                                             # upper hemisphere, uniform in z
    phi = np.pi * (1 + 5 ** 0.5) * i
    r = np.sqrt(1 - z * z)
    dirs = np.stack([r * np.cos(phi), r * np.sin(phi), z], 1)
    vals = np.array([plate_dn(eps, d) for d in dirs])
    vz = float(np.degrees(np.arctan(np.sqrt((1 / n[0] ** 2 - 1 / n[1] ** 2) / (1 / n[1] ** 2 - 1 / n[2] ** 2)))))
    oa = vec[:, 2] * np.cos(np.radians(vz)) + vec[:, 0] * np.sin(np.radians(vz))
    return dict(n=[float(x) for x in n], axes=vec, cuts=cuts, span=(min(cuts.values()), max(cuts.values())),
                sampled=(float(vals.min()), float(vals.max())), n_dirs=n_dirs, Vz_deg=vz,
                optic_axis_dn=plate_dn(eps, oa))


def orientation_range_verdict(measured, span, tol_pct):
    """decision Q2 (29 Nov): pass if the measured value lies within +-tol % of the span of attainable apparent values,
    i.e. (1 - tol) * span_lo <= measured <= (1 + tol) * span_hi. Also returns the equivalent-in-spirit reading 'some
    attainable value within +-tol % of the measurement' (span meets [measured (1 - tol), measured (1 + tol)])."""
    t = tol_pct / 100
    lo, hi = (1 - t) * span[0], (1 + t) * span[1]
    ok = lo <= measured <= hi
    blo, bhi = measured * (1 - t), measured * (1 + t)
    ok2 = span[0] <= bhi and span[1] >= blo
    return dict(window=(lo, hi), ok=ok, inside_span=span[0] <= measured <= span[1], band=(blo, bhi), ok_alt=ok2)


# ---------------------------------------------------------------------------------------------------------------
# table
# ---------------------------------------------------------------------------------------------------------------
class Cell:
    def __init__(self, system, col, label, status, value=None, unit="", disp=None, rows=(), formula="", frame="",
                 flags=(), waits="", extra=None):
        self.system, self.col, self.label, self.status = system, col, label, status
        self.value, self.unit, self.rows, self.formula, self.frame = value, unit, list(rows), formula, frame
        self.flags, self.waits, self.extra = list(flags), waits, extra or {}
        self.disp = disp if disp is not None else ("" if value is None else str(value))

    def short(self):
        if self.status in ("MISSING", PA) and self.value is None and not self.disp:
            return self.status
        if self.status == "N/A":
            return "n/a"
        refs = ",".join(r.ref for r in self.rows if r.origin == SUMMARY)
        tag = {"TRACED": refs, "DERIVED": "D" + (":" + refs if refs else ""),
               PA: PA + (" + " + refs if refs else "")}.get(self.status, "")
        return f"{self.disp} [{tag}]" if tag else self.disp

    def candidate_files(self):
        return sorted({r.origin for r in self.rows if r.origin != SUMMARY})


class Book:
    def __init__(self, rows, pending):
        self.rows, self.pending = rows, pending
        self.by = {}
        for r in rows:
            self.by.setdefault((r.system, r.quantity), []).append(r)
        self.pby = {}
        for r in pending:
            self.pby.setdefault((r.system, r.quantity), []).append(r)

    def get(self, system, names):
        """(row, 'TRACED'|'PENDING-APPEND') of the first quantity name found; the last line of a duplicated key."""
        for n in names:
            if (system, n) in self.by:
                return self.by[(system, n)][-1], "TRACED"
        for n in names:
            if (system, n) in self.pby:
                return self.pby[(system, n)][-1], PA
        return None, "MISSING"

    def find(self, system, pred):
        """(row, status) of the last summary.csv row of `system` whose quantity satisfies pred, else of the last
        candidate row, else (None, 'MISSING')."""
        for pool, st in ((self.rows, "TRACED"), (self.pending, PA)):
            hits = [r for r in pool if r.system == system and pred(r.quantity)]
            if hits:
                return hits[-1], st
        return None, "MISSING"


def status_of(rows, derived=False):
    """PENDING-APPEND if any row is a candidate row, else DERIVED / TRACED."""
    if any(r.origin != SUMMARY for r in rows):
        return PA
    return "DERIVED" if derived else "TRACED"


def load_result(path):
    return json.load(open(os.path.join(REPO, path)))["results"][0]


def verify_json(row, kind, key):
    """recompute the row's value from its source JSON (first path in source_file) at the row's printed precision."""
    p, m5 = first_path(row.source_file)
    out = dict(path=p, md5_prefix_in_row=m5, exists=bool(p and os.path.exists(os.path.join(REPO, p))))
    if not out["exists"]:
        out["check"] = "source not in repo"
        return out
    full = md5(os.path.join(REPO, p))
    out["md5"] = full
    out["md5_match"] = (m5 is None) or full.startswith(m5)
    r = load_result(p)
    if kind == "dn":
        x = r["linear"]["at"][key]["delta_n"]
    elif kind == "maxd":
        x = r["chi2"]["at"][key]["max_abs_d_pm_V"]
        out["component"] = r["chi2"]["at"][key]["max_abs_d_component"]
    elif kind == "d36":
        x = abs(r["chi2"]["at"][key]["kdp"]["d36_t"][0])
    else:
        raise ValueError(kind)
    nd = decimals(row.value)
    out["recomputed"] = x
    out["check"] = "PASS" if round(x, nd) == round(fnum(row.value), nd) else "FAIL"
    out["system_in_json"] = r["system"]["name"]
    out["route"] = (r.get("chi2") or {}).get("route")
    out["scissor_Ha"] = r["optic_parameters"]["scissor"]
    out["nband_sum"] = r["optic_parameters"]["nband_sum"]
    return out


def powder_par(path, key="1064"):
    """<d_par^2> (pm/V)^2 and <d_perp^2> of the full Re d tensor at `key` (optics_tools.powder, unchanged)."""
    from optics_tools import powder, tensor
    b = load_result(path)["chi2"]["at"][key]
    d = tensor([f"{k}={v[0]!r}" for k, v in sorted(b["d_pm_V"].items()) if v[0] != 0.0])
    return powder(d)


def note_flag(row, pats):
    out = []
    for p in pats:
        m = re.search(p, row.note or "")
        if m:
            out.append(m.group(0).strip())
    return out


def cif_space_groups():
    """space group of the CIF setting per id, structures/expected_cells.csv (KDP models: none there per model)."""
    p = os.path.join(REPO, "structures", "expected_cells.csv")
    if not os.path.exists(p):
        return {}
    return {r["id"]: r["space_group"] for r in csv.DictReader(open(p, encoding="utf-8"))}


def sysinfo(sid):
    p = os.path.join(REPO, "systems", sid, "system_info.json")
    d = json.load(open(p))
    sg = d.get("conventional_cell", {}).get("spacegroup", "?")
    cif = cif_space_groups().get(sid)
    key = lambda t: re.sub(r"[()_\s]", "", t or "")
    # frames are stated in the CIF setting (e.g. SA_Cl Pbnb, spglib standard Pccn): show both when they differ
    disp = sg if not cif or key(cif) == key(sg) else f"{cif} (CIF setting; spglib {sg})"
    return dict(centro=d.get("centrosymmetric"), sg=sg, sg_disp=disp)


def eg_hse_nc(book, sid):
    """E_g(HSE06) by the NC recipe of reports/PLAN_2026-11-16_decisions.md section 1 (decision D1 b)."""
    pbe, s1 = book.get(sid, Q["eg_pbe"][sid])
    dnc, s2 = book.get(sid, Q["delta_hse_nc"][sid])
    used, missing = [x for x in (pbe, dnc) if x], []
    if not pbe:
        missing.append("E_gap_PBE_band_edges")
    if not dnc:
        missing.append("Delta_HSE_NC")
    if sid in KDP:
        off_row, s3 = book.get(sid, ["QE_minus_ABINIT_PBE_gap_same_k"])
        rec = "E_g = E_g^US(band edges) - [E_g^QE-US - E_g^ABINIT](k_opt) + Delta_HSE^NC"
        if off_row:
            used.append(off_row)
            off = -fnum(off_row.value)
        else:
            missing.append("QE_minus_ABINIT_PBE_gap_same_k")
    elif sid in POLAR_SALTS:
        sc, s3 = book.get(sid, ["optic_scissor"])
        dus, s4 = book.get(sid, ["Delta_HSE_Gamma", "Delta_HSE06_Gamma"])
        rec = ("E_g = E_g^US(band edges) - [optic_scissor^US - Delta_HSE^US(Gamma)] + Delta_HSE^NC, where "
               "optic_scissor^US - Delta_HSE^US = E_g^QE-US - E_g^ABINIT on k_opt (optic_scissor row's "
               "level_of_theory)")
        if sc and dus and "E_g^QE - E_g^ABINIT" in sc.level_of_theory:
            used += [sc, dus]
            off = -(fnum(sc.value) - fnum(dus.value))
        else:
            missing.append("optic_scissor / Delta_HSE_Gamma (US) with the k_opt offset")
    else:
        nc, s3 = book.get(sid, ["E_gap_Gamma_PBE_NC"])
        us, s4 = book.get(sid, ["E_gap_Gamma_PBE_US"])
        rec = "E_g = E_g^US(band edges) + [E_g^QE-NC - E_g^QE-US](Gamma) + Delta_HSE^NC"
        if nc and us:
            used += [nc, us]
            off = fnum(nc.value) - fnum(us.value)
        else:
            if nc:
                used.append(nc)
            missing.append("E_gap_Gamma_PBE_US" if nc else "E_gap_Gamma_PBE_NC / E_gap_Gamma_PBE_US")
    if missing:
        return None, used, rec, missing
    val = round(fnum(pbe.value) + off + fnum(dnc.value), 4)
    terms = f"{fnum(pbe.value):.4f} {'+' if off >= 0 else '-'} {abs(off):.4f} + {fnum(dnc.value):.4f} = {val:.4f}"
    return val, used, rec + " : " + terms, []


def issue_status(cells, extra_rows=()):
    """decision Q5: the rows it waits for are in when every ISSUE_NEEDS cell is a summary.csv row (TRACED); ADDENDUM
    cells follow. Ready to issue only when, in addition, no cell and no benchmark / caveat line (extra_rows) still uses
    a candidate row (project working rules: every reported value is a summary.csv row)."""
    wait_cells = [cells[k] for k in ISSUE_NEEDS if cells[k].status != "TRACED"]
    pa = sorted([c for c in cells.values() if c.status == PA], key=lambda c: (SYSTEMS.index(c.system), c.col))
    extra = sorted({r.origin for r in extra_rows if r is not None and r.origin != SUMMARY})
    return dict(ready=not wait_cells and not pa and not extra, compute_done=not wait_cells, waiting=wait_cells,
                addendum=[cells[k] for k in ADDENDUM], pa=pa, extra_files=extra)


def san_caveats(book, cells, D):
    """the caveats of decision Q1, each with the rows that carry it (text from the decision record; numbers from rows)."""
    out = []
    r, st = book.get("KDP_a_Fdd2", Q["r_lf_kdp"])
    if r is None:
        out.append(dict(text=D["q1_caveats"][0] + " (no R_LF row found)", rows=[]))
    else:
        v = fnum(r.value)
        same = round(v, 2) == D["q1_rlf"]
        out.append(dict(text=f"{D['q1_caveats'][0]}: IPA SHG has no local fields; the KDP_a local-field pilot gives "
                             f"R_LF,KP = {r.value} (static, LDA, powder; a d ratio, so the powder intensity factor is "
                             f"its square, {v * v:.3f}) [{r.ref}, {st}]"
                             + ("" if same else f" (decision quotes {D['q1_rlf']}: DIFFERS)")
                             + "; the SA_NO3 / KDP powder ratio changes by (R_LF,SA_NO3 / R_LF,KDP)^2, which needs "
                               "the SA_NO3 local-field step", rows=[r]))
    m, _ = book.get("SA_NO3", Q["san_measured"])
    pm = [x for x in (book.get("SA_NO3", [n])[0] for n in Q["pm_san"]) if x is not None]
    ph = (re.findall(r"intensity rises with particle size \(phase-matchable\)", m.level_of_theory or "") if m
          else [])
    psz = re.search(r"particle size ([\d.-]+ um)", m.level_of_theory or "") if m else None
    out.append(dict(text=f"{D['q1_caveats'][1]}: the measurement is a Kurtz-Perry powder signal "
                         f"{'at ' + psz.group(1) + ' ' if psz else ''}whose "
                         f"'{ph[0] if ph else '(phase-matching note not found)'}' [{m.ref if m else '?'}]; the computed "
                         f"value is the non-phase-matched <d_par^2> average; phase-matched ratios (information only, "
                         f"static LF approximations): " + ", ".join(f"{x.value} {x.unit} [{x.ref}]" for x in pm),
                    rows=([m] if m else []) + pm))
    b, bst = book.get("SA_NO3", Q["san_powder_band"])
    if b is not None:
        same = round(fnum(b.value), 1) == D["q1_band_pct"]
        out.append(dict(text=f"{D['q1_caveats'][2]}: the SA_NO3 powder ratio changes {fnum(b.value):+.2f} {b.unit} "
                             f"from 462 to 924 bands [{b.ref}]" + ("" if same else " (DIFFERS from the decision)"),
                        rows=[b]))
    else:
        out.append(dict(text=D["q1_caveats"][2] + " (row not found)", rows=[]))
    lf, lst = book.find("SA_NO3", lambda q: q.startswith("R_LF"))
    out.append(dict(text=f"{D['q1_caveats'][3]}: Q3 local-field chi(2) salt part on s6 (9 jobs submitted 29 Nov 10:08 "
                         f"IST, PROGRESS.md; validation/lf_chi2_pilot/DESIGN_Q3_SA_NO3.md); "
                         + (f"{lf.quantity} = {lf.value} [{lf.ref}, {lst}]" if lf is not None else
                            "no R_LF row of SA_NO3 yet (running)"), rows=[lf] if lf is not None else []))
    return out


def build(summary_path=SUMMARY):
    raw = open(os.path.join(REPO, summary_path), "rb").read()
    rows, anomalies, ends = parse_csv_bytes(raw)
    anomalies += row_checks(rows)
    err = errata_vc_lines()
    vc = [r.line for r in rows if "vc-relaxed" in (r.level_of_theory or "")]
    vc_new = [ln for ln in vc if ln not in err]
    cfiles = find_candidate_files()
    cinfo, pending = classify_candidates(rows, cfiles)
    book = Book(rows, pending)
    C = constants()
    cells, owner_q = {}, []

    def put(c):
        cells[(c.system, c.col)] = c
        return c

    si = {s: sysinfo(s) for s in SYSTEMS}

    # ---- gaps, UV edge ----------------------------------------------------------------------------------------
    for s in SYSTEMS:
        r, st = book.get(s, Q["eg_pbe"][s])
        if r:
            kind = (re.match(r"\s*(indirect|direct)", r.note or "") or [None, ""])[1]
            put(Cell(s, "eg_pbe", "E_g PBE (band edges)", st, fnum(r.value), "eV", f"{fnum(r.value):.2f} {kind}".strip(),
                     [r], extra=dict(gap_type=kind)))
        else:
            put(Cell(s, "eg_pbe", "E_g PBE (band edges)", "MISSING", waits="no E_gap_PBE_band_edges row"))
        val, used, rec, miss = eg_hse_nc(book, s)
        # decision Q3 (29 Nov): the NC recipe is the gap column; its rows (track A) are read from summary.csv or, until
        # the lead appends them, from their candidate file (PENDING-APPEND); the recipe is recomputed as the check
        grow, gst = book.find(s, is_nc_gap_quantity)
        lab = "E_g HSE06 (NC recipe, D1 b; decision Q3)"
        gcell = None
        if grow is not None:
            gv = fnum(grow.value)
            nd = decimals(grow.value)
            chk = ("" if val is None else
                   f"; recipe recomputed here {val:.4f} eV ({'= row' if round(val, nd) == round(gv, nd) else 'DIFFERS from row'}"
                   f" at {nd} decimals)")
            gcell = put(Cell(s, "eg_hse", lab, status_of([grow] + used), gv, "eV", f"{gv:.2f}", [grow] + used,
                             (rec if val is not None else "row value") + chk,
                             waits=("" if gst == "TRACED" else f"NC gap row {grow.quantity} in {grow.origin}: the lead "
                                    f"appends it (tools/append_rows.py)"),
                             extra=dict(row_reproduced=None if val is None else round(val, nd) == round(gv, nd),
                                        derived=val)))
        elif val is not None:
            st = status_of(used, derived=True)
            gcell = put(Cell(s, "eg_hse", lab, st, val, "eV", f"{val:.2f}", used, rec,
                             waits=("NC gap row not yet in summary.csv or in a candidate file (decision Q3: the NC gap "
                                    "rows are added; the value here is derived from the traced terms)"),
                             extra=dict(row_missing=True, derived=val)))
            if st == PA:
                gcell.waits = "an input term is a candidate row: " + ", ".join(gcell.candidate_files())
        else:
            put(Cell(s, "eg_hse", lab, "MISSING", rows=used,
                     formula=rec + " (missing: " + ", ".join(miss) + ")",
                     waits=WAITS.get((s, "eg_hse"), "missing input rows: " + ", ".join(miss))))
            put(Cell(s, "uv", "UV edge", "MISSING", rows=used,
                     formula=f"lambda = {C['uv_hc']:g} / E_g(HSE06)", waits="needs E_g HSE06 (NC recipe)"))
        if gcell is not None:
            g = gcell.value
            uv = C["uv_hc"] / g              # one rounding only, at display (234.515 must print 235, not 234.5 -> 234)
            urow, ust = book.find(s, is_uv_quantity)
            uform = f"lambda = {C['uv_hc']:g} / E_g(HSE06, NC recipe) = {C['uv_hc']:g} / {g:.4f} ({C['src_uv']})"
            if urow is not None:
                ok = round(uv, decimals(urow.value)) == round(fnum(urow.value), decimals(urow.value))
                put(Cell(s, "uv", "UV edge", status_of([urow] + gcell.rows), fnum(urow.value), "nm",
                         f"{fnum(urow.value):.0f}", [urow] + gcell.rows,
                         uform + f"; recomputed {uv:.3f} nm ({'= row' if ok else 'DIFFERS from row'})",
                         waits="" if ust == "TRACED" else f"UV-edge row in {urow.origin}: the lead appends it"))
            else:
                put(Cell(s, "uv", "UV edge", "DERIVED" if gcell.status != PA else PA, round(uv, 3), "nm", f"{uv:.0f}",
                         gcell.rows, uform, waits=gcell.waits if gcell.status == PA else ""))
        r, st = book.get(s, Q["eg_hse_us"][s])
        if r:
            put(Cell(s, "eg_hse_us", "E_g HSE06 (30 Oct US-Delta row)", st, fnum(r.value), "eV", f"{fnum(r.value):.2f}", [r],
                     formula=r.level_of_theory))
        else:
            put(Cell(s, "eg_hse_us", "E_g HSE06 (30 Oct US-Delta row)", "N/A",
                     waits="no E_gap_HSE06_estimate row (no finished US/PAW HSE run on the 30 Oct route for this "
                           "system); D1 b (NC Delta_HSE) is the protocol for every system"))

    # ---- linear optics ---------------------------------------------------------------------------------------
    jchecks = []
    for s in SYSTEMS:
        for col, w in (("dn1064", "1064"), ("dn532", "532")):
            r, st = book.get(s, Q[col][s])
            lab = f"Delta n {w} nm (IPA)"
            if r:
                fl = note_flag(r, [r"NOT BAND-CONVERGED \([^)]*\)", r"BAND-CONVERGED by[^;]*", r"band uncertainty [^;]*"])
                # display the row value as printed: re-rounding a 5-digit row to 4 digits can differ from the source
                # (KDP_b 532 nm: row 0.03925, source 0.039247 -> '0.0393' by double rounding)
                c = put(Cell(s, col, lab, st, fnum(r.value), "-", r.value.strip(), [r], frame=frame_of(r), flags=fl))
                vj = verify_json(r, "dn", w)
                c.extra["json"] = vj
                jchecks.append((s, col, r, vj))
            else:
                put(Cell(s, col, lab, "MISSING", waits=WAITS.get((s, "dn"), "no row on the protocol of record")))

    # ---- SHG --------------------------------------------------------------------------------------------------
    pw = {}
    for s in SYSTEMS:
        if si[s]["centro"]:
            for col in ("shg", "ratio_a", "ratio_b", "powder_a", "powder_b"):
                put(Cell(s, col, col, "N/A", waits=f"centrosymmetric ({si[s]['sg']}, systems/{s}/system_info.json): "
                                                   f"chi(2) = 0 by symmetry"))
            continue
        r, st = book.get(s, Q["shg"].get(s, []))
        if not r:
            put(Cell(s, "shg", "max|d| 1064 nm", "MISSING", waits=WAITS.get((s, "shg"), "no row")))
            continue
        kind = "d36" if s in KDP else "maxd"
        vj = verify_json(r, kind, "1064")
        comp = "d36 (tetragonal frame)" if kind == "d36" else vj.get("component", "?")
        fl = note_flag(r, [r"NOT BAND-CONVERGED \([^)]*\)", r"band uncertainty [\d.]+ %[^;(]*",
                           r"band convergence of KDP_\w+ not tested[^;]*"])
        c = put(Cell(s, "shg", "max|d_ij| 1064 nm (KDP: d36)", st, fnum(r.value), "pm/V",
                     f"{fnum(r.value):.4f} ({comp})", [r], frame=frame_of(r), flags=fl))
        c.extra["json"] = vj
        jchecks.append((s, "shg", r, vj))
        if vj.get("exists"):
            par, perp = powder_par(vj["path"])
            pw[s] = dict(par=par, perp=perp, path=vj["path"], row=r)

    for s in POLAR_SALTS:
        cs = cells.get((s, "shg"))
        for ref, col, pcol in (("KDP_a_Fdd2", "ratio_a", "powder_a"), ("KDP_b_ice", "ratio_b", "powder_b")):
            ck = cells.get((ref, "shg"))
            if not cs or cs.value is None or not ck or ck.value is None:
                put(Cell(s, col, f"max|d| / d36({ref})", "MISSING", waits="needs both SHG rows"))
                put(Cell(s, pcol, f"powder x {ref}", "MISSING", waits="needs both SHG rows"))
                continue
            st = PA if PA in (cs.status, ck.status) else "DERIVED"
            rr = cs.value / ck.value
            rrow, rst = book.get(s, Q["ratio_row"][ref])
            if rrow is not None:
                nd = decimals(rrow.value)
                ok = round(rr, nd) == round(fnum(rrow.value), nd)
                put(Cell(s, col, f"max|d| / d36({ref})", rst, fnum(rrow.value), "x KDP", rrow.value.strip(),
                         [rrow] + cs.rows + ck.rows,
                         f"max|d|({s}) / |d36|({ref}) = {cs.value:.4f} / {ck.value:.4f}; recomputed here {rr:.4f} "
                         f"({'= row' if ok else 'DIFFERS from row'})", frame=cs.frame, flags=cs.flags,
                         extra=dict(row_reproduced=ok, derived=rr)))
            else:
                put(Cell(s, col, f"max|d| / d36({ref})", st, round(rr, 3), "x KDP", f"{rr:.3f}", cs.rows + ck.rows,
                         f"max|d|({s}) / |d36|({ref}) = {cs.value:.4f} / {ck.value:.4f}", frame=cs.frame,
                         flags=cs.flags))
            if s in pw and ref in pw:
                ratio = pw[s]["par"] / pw[ref]["par"]
                rows_used = cs.rows + ck.rows
                trow, tst = book.get(s, Q["powder_row"][ref])
                formula = (f"<d_par^2>({s}) / <d_par^2>({ref}) = {pw[s]['par']:.5f} / {pw[ref]['par']:.5f} (pm/V)^2; "
                           f"scripts/optics_tools.py powder() (40,000 Fibonacci directions, full Re d tensor at 1064 nm "
                           f"from {pw[s]['path']} and {pw[ref]['path']}; rotation-invariant, each tensor in its own "
                           f"calculation frame)")
                extra = dict(d_eff_rms_salt=pw[s]["par"] ** 0.5, d_eff_rms_kdp=pw[ref]["par"] ** 0.5,
                             perp_ratio=pw[s]["perp"] / pw[ref]["perp"], derived=ratio)
                if trow is not None:
                    nd = decimals(trow.value)
                    ok = round(ratio, nd) == round(fnum(trow.value), nd)
                    extra["row_reproduced"] = ok
                    put(Cell(s, pcol, f"powder SHG x {ref}", tst, fnum(trow.value), "x KDP",
                             trow.value.strip(), [trow] + rows_used,
                             formula + f"; recomputed here {ratio:.4f} ({'= row' if ok else 'DIFFERS from row'})",
                             flags=cs.flags, extra=extra))
                else:
                    put(Cell(s, pcol, f"powder SHG x {ref}", st, round(ratio, 4), "x KDP", f"{ratio:.3f}", rows_used,
                             formula, flags=cs.flags, extra=extra))

    # d_eff,rms = sqrt(<d_par^2>): the S2 rows (L633-L637) where they exist, recomputed here as the check
    for s in SYSTEMS:
        if s not in pw:
            continue
        dv = pw[s]["par"] ** 0.5
        drow, dst = book.get(s, Q["deff_row"])
        if drow is None and s not in KDP_REFS and s not in POLAR_SALTS:
            put(Cell(s, "deff", "d_eff,rms 1064 nm", "N/A", waits=PIPELINE_ONLY))
            continue
        if drow is not None:
            nd = decimals(drow.value)
            ok = round(dv, nd) == round(fnum(drow.value), nd)
            put(Cell(s, "deff", "d_eff,rms 1064 nm", dst, fnum(drow.value), "pm/V", drow.value.strip(),
                     [drow, pw[s]["row"]],
                     f"sqrt(<d_par^2>) = sqrt({pw[s]['par']:.5f}); recomputed here {dv:.4f} "
                     f"({'= row' if ok else 'DIFFERS from row'})", extra=dict(row_reproduced=ok, derived=dv)))
        else:
            put(Cell(s, "deff", "d_eff,rms 1064 nm", status_of([pw[s]["row"]], derived=True), round(dv, 4), "pm/V",
                     f"{dv:.4f}", [pw[s]["row"]], f"sqrt(<d_par^2>) = sqrt({pw[s]['par']:.5f})"))

    # DECISION_SHG_REPORTING.md (option A): "every place it appears is marked 'not band-converged'", the SHG ratio
    # to KDP included -> label the cells themselves, not only the row's flag column
    for s in POLAR_SALTS:
        cs = cells.get((s, "shg"))
        if cs and any(f.startswith("NOT BAND-CONVERGED") for f in cs.flags):
            for col in ("shg", "ratio_a", "ratio_b", "powder_a", "powder_b", "deff"):
                c = cells.get((s, col))
                if c and c.value is not None:
                    c.disp += " (not band-converged)"

    # ---- flags (band convergence, Kleinman, scissor) ----------------------------------------------------------
    superseded = []
    for s in SYSTEMS:
        lin, shg, lrows, srows = [], [], [], []
        for key, fmt in (("band_check", "band check {v} % (last doubling){u}"), ("kleinman", "Kleinman spread (omega->0) {v} %"),
                         ("scissor_sens", "scissor -/+0.3 eV: {v} %")):
            r, st = book.get(s, Q[key].get(s, []))
            if not r:
                continue
            verdict = note_flag(r, [r"criterion < 5 %: (?:NOT )?MET[^;)]*"])
            u = (" (" + verdict[0] + ")") if verdict else ""
            if key == "band_check" and r.unit != "%":
                conv = [f for f in cells[(s, "dn1064")].flags if f.startswith("BAND-CONVERGED by")]
                unc = [f for f in cells[(s, "dn1064")].flags if f.startswith("band uncertainty")]
                lin.append(f"{conv[0] if conv else 'no band ruling in the Delta n row note'}; "
                           f"{unc[0] + '; ' if unc else ''}{'->'.join(re.findall(r'_(\d+)_(\d+)_v4', r.quantity)[0])} scan {r.value} fails the V4-draft limits, "
                           f"which were not adopted [{r.ref}]")
                lrows += [r] + cells[(s, "dn1064")].rows
                continue
            shg.append(fmt.format(v=r.value, u=u) + f" [{r.ref}]")
            srows.append(r)
            if key == "band_check":
                dn = note_flag(r, [r"Delta n\(1064\) [^;]*?converged\)?"])
                if dn:
                    lin.append(f"bands: {dn[0]} [{r.ref}]")
                    lrows.append(r)
                c = cells.get((s, "shg"))
                if c and c.rows:
                    m = re.search(r"band (?:check|convergence)[^;]*(?:pending|NOT TESTED)[^;]*", c.rows[0].note or "")
                    if m and r.line > c.rows[0].line:
                        superseded.append((c.rows[0].ref, m.group(0).strip(), r.ref))
        r, st = book.get(s, Q["dn_scissor_sens"].get(s, []))
        if r:
            lin.append(f"Delta n(1064) scissor -/+0.3 eV: {r.value} {r.unit} [{r.ref}]")
            lrows.append(r)
        put(Cell(s, "lin_flags", "linear-optics flags", "TRACED" if lin else "N/A", disp="; ".join(lin), rows=lrows,
                 flags=lin))
        put(Cell(s, "shg_flags", "SHG flags", "TRACED" if shg else "N/A", disp="; ".join(shg), rows=srows, flags=shg))

    # ---- supplementary: eps_inf LF, phonons, lattice term ------------------------------------------------------
    for s in SYSTEMS:
        r, st = book.get(s, Q["eps_lf"][s])
        if r:
            nc = "NC HSE scissor" in r.level_of_theory
            put(Cell(s, "eps_lf", "eps_inf DFPT with local fields (HSE scissor)", st, None, "-",
                     f"{r.quantity.replace('eps_inf_DFPT_', '')} = {r.value}", [r], frame=frame_of(r),
                     flags=[] if nc else ["level_of_theory does not say 'NC HSE scissor'"]))
        else:
            put(Cell(s, "eps_lf", "eps_inf DFPT with local fields (HSE scissor)", "MISSING",
                     waits=WAITS.get((s, "eps_lf"), "no row")))
        r, st = book.get(s, Q["dn_lf"][s])
        if r:
            put(Cell(s, "dn_lf", "Delta n static, DFPT with local fields", st, fnum(r.value), "-", r.value.strip(),
                     [r], frame=frame_of(r)))
        else:
            put(Cell(s, "dn_lf", "Delta n static, DFPT with local fields", "MISSING",
                     waits=WAITS.get((s, "eps_lf"), "no row")))
        if s in Q["phonon"]:
            r, st = book.get(s, Q["phonon"][s])
            rf, _ = book.get(s, Q["phonon_freq"][s])
            if r:
                fl = note_flag(r, [r"STABILITY: [^;(]*"])
                m = re.search(r"\[Accepted, Anantha ruling (\w+), (\d+ \w+ \d{4})", r.note or "")
                if m:
                    fl.append(f"accepted under Anantha's ruling {m.group(1)} ({m.group(2)}; symmetry-allowed blocks)")
                # ruling R1 (29 Nov): 'report the literal values and the frequency bracket'; the SA_ClO4 rows (1A) and
                # the SA_NO3 / SA_H2PO4 rows (R1) word the bracket differently
                fl += note_flag(r, [r"lowest optical mode (?:carries a [^;\]]*|bracket [+/\-\d.]+ cm-1)"])
                disp = f"imaginary: {r.value}" + (f"; lowest/max optical {rf.value} cm-1" if rf else "")
                put(Cell(s, "phonon", "Gamma phonons (QE ph.x)", st, None, "cm-1", disp, [r] + ([rf] if rf else []),
                         frame=frame_of(r), flags=fl))
            else:
                put(Cell(s, "phonon", "Gamma phonons (QE ph.x)", "MISSING", waits=WAITS.get((s, "phonon"), "no row")))
        else:
            put(Cell(s, "phonon", "Gamma phonons (QE ph.x)", "N/A",
                     waits="not required: HANDOVER Stage 5 and PLAN 6.4 item 2 ask for KDP and the three polar salts"))
        if s in Q["lattice1064"]:
            r, st = book.get(s, Q["lattice1064"][s])
            d = cells.get((s, "dn1064"))
            if r and d and d.value is not None:
                # one rounding only: the source-JSON Delta n (checked equal to the row at its printed digits) plus the
                # lattice term (SA_H2PO4: 0.143035 - 0.000495 = 0.14254, as its lattice row's note gives on this base;
                # the 5-digit row 0.14303 would give 0.14253)
                dj = d.extra.get("json", {}).get("recomputed", d.value)
                v = dj + fnum(r.value)
                lform = (f"Delta n_IPA(1064) + Delta(Delta n)_lattice(1064) = {dj:.6f} "
                         f"{'+' if fnum(r.value) >= 0 else '-'} {r.value.strip().lstrip('+-')} (source-JSON "
                         f"Delta n; the lattice row's own base indices are named in its note; "
                         f"approximation when the base differs)")
                lrow, lrst = book.get(s, Q["dn_lat_row"])
                if lrow is not None:
                    # S2 rows (decision S2-1, default D-2: one base, full-precision lattice term); the recomputation
                    # here uses the rounded lattice row, so the last digit may differ (KDP_b: 0.02952 vs 0.02953)
                    nd = decimals(lrow.value)
                    same = round(v, nd) == round(fnum(lrow.value), nd)
                    near = abs(round(v, nd) - fnum(lrow.value)) <= 1.01 * 10 ** -nd
                    chk = ("= row" if same else
                           "last digit differs: the row uses the full-precision lattice term on the ar1083/A8 base "
                           "(default D-2; its note), this check the rounded lattice row" if near else
                           "DIFFERS from row")
                    put(Cell(s, "dn1064_lat", "Delta n 1064 nm + lattice term (note)", lrst, fnum(lrow.value), "-",
                             lrow.value.strip(), [lrow] + d.rows + [r], lform + f"; recomputed here {v:.5f} ({chk})",
                             extra=dict(row_reproduced=same or near, derived=v)))
                elif s not in KDP_REFS and s not in POLAR_SALTS:
                    put(Cell(s, "dn1064_lat", "Delta n 1064 nm + lattice term (note)", "N/A", waits=PIPELINE_ONLY))
                else:
                    lst = status_of(d.rows + [r], derived=True)
                    put(Cell(s, "dn1064_lat", "Delta n 1064 nm + lattice term (note)", lst, round(v, 5), "-", f"{v:.5f}",
                             d.rows + [r], lform,
                             waits="" if lst != PA else f"lattice-term row {r.quantity} in {r.origin}: the lead appends it"))
            else:
                put(Cell(s, "dn1064_lat", "Delta n 1064 nm + lattice term (note)", "MISSING",
                         waits=(WAITS.get((s, "phonon"), "no lattice-term row") if not r else
                                WAITS.get((s, "dn"), "no Delta n(1064) row on the protocol of record"))))

    # ---- benchmarks -------------------------------------------------------------------------------------------
    bench = []
    for k in KDP_REFS:
        c = cells[(k, "shg")]
        if c.value is not None:
            # ratio from the source-JSON value (checked equal to the row at its printed digits): one rounding only
            rr = c.extra.get("json", {}).get("recomputed", c.value) / C["kdp_d36_ref"]
            ok = 1 / C["kdp_d36_factor"] <= rr <= C["kdp_d36_factor"]
            bench.append(dict(test=f"KDP d36 within x{C['kdp_d36_factor']:g} of {C['kdp_d36_ref']} pm/V", system=k,
                              value=f"{c.value:.4f} pm/V", ratio=f"{rr:.3f}", verdict="PASS" if ok else "FAIL",
                              rows=c.rows, src=C["src_benchmarks"]))
        c = cells[(k, "dn532")]
        if c.value is not None:
            # deviation from the source-JSON value (KDP_b: -6.55 % -> '-6.6 %' as the L201 note; the 5-digit row gives -6.5)
            dev = 100 * (c.extra.get("json", {}).get("recomputed", c.value) / C["kdp_dn532_ref"] - 1)
            ok = abs(dev) <= C["kdp_dn_tol_pct"]
            bench.append(dict(test=f"KDP Delta n(532) within +-{C['kdp_dn_tol_pct']:g} % of {C['kdp_dn532_ref']}",
                              system=k, value=f"{c.value:.5f}", ratio=f"{dev:+.1f} %", verdict="PASS" if ok else "FAIL",
                              rows=c.rows, src=C["src_kdp_dn"]))
        c = cells.get((k, "dn1064_lat"))
        if c and c.value is not None:
            ok = C["kdp_dn1064_lo"] <= c.value <= C["kdp_dn1064_hi"]
            bench.append(dict(test=f"KDP Delta n(1064) + lattice term in {C['kdp_dn1064_lo']}-{C['kdp_dn1064_hi']} "
                                   f"(target {C['kdp_dn1064_ref']}; secondary, PLAN 6.6)", system=k,
                              value=f"{c.value:.5f}", ratio=f"{100 * (c.value / C['kdp_dn1064_ref'] - 1):+.1f} %",
                              verdict="PASS" if ok else "FAIL", rows=c.rows, src=C["src_kdp_dn1064"]))
    r, _ = book.get("KDP_c_midH", Q["kdpc_pipeline"])
    if r:
        rr = fnum(r.value) / C["jia_d36"]
        bench.append(dict(test=f"KDP_c pipeline check vs Jia 2020 {C['jia_d36']} pm/V (+-{C['jia_tol_pct']:g} %; "
                               f"expedge route, lowest omega, as the row's note compares)", system="KDP_c_midH",
                          value=f"{fnum(r.value):.4f} pm/V", ratio=f"{100 * (rr - 1):+.1f} %",
                          verdict="PASS" if abs(rr - 1) * 100 <= C["jia_tol_pct"] else "FAIL", rows=[r], src=C["src_jia"]))
    D = decisions()
    LIT = san_literature()
    if D["q2_tol_pct"] != C["san_dn_tol_pct"]:
        raise SystemExit(f"STOP: decision Q2 tolerance {D['q2_tol_pct']} % differs from HANDOVER {C['san_dn_tol_pct']} %")
    if (float(LIT["dn"]), LIT["dn_nm"], float(LIT["uv"])) != (C["san_dn_ref"], C["san_dn_nm"], C["san_uv_nm"]):
        raise SystemExit("STOP: SAN measured values in the literature record differ from PLAN 6.6")

    # ---- SA_NO3 powder SHG (decision Q1: accepted with stated caveats when outside the window) ----------------
    meas, _ = book.get("SA_NO3", Q["san_measured"])
    caveats = san_caveats(book, cells, D)
    for ref in KDP_REFS:
        c = cells.get(("SA_NO3", "powder_a" if ref == "KDP_a_Fdd2" else "powder_b"))
        if c and c.value is not None and meas:
            mv = fnum(meas.value)
            rr = c.value / mv
            ok = 1 / C["san_powder_factor"] <= rr <= C["san_powder_factor"]
            bench.append(dict(test=f"SA_NO3 powder SHG within x{C['san_powder_factor']:g} of measured {meas.value} x KDP "
                                   f"(window {mv / C['san_powder_factor']:g}-{mv * C['san_powder_factor']:g})",
                              system=f"SA_NO3 vs {ref}", value=f"{c.value:.2f} x KDP", ratio=f"{rr:.2f} x measured",
                              verdict="PASS" if ok else D["q1_verdict"], code="PASS" if ok else "ACCEPTED",
                              rows=c.rows + [meas], src=C["src_benchmarks"] + f"; {D['src']} Go/no-go Q1",
                              caveats=[] if ok else caveats))

    # ---- SA_NO3 Delta n (decision Q2: orientation range at 546 nm) ---------------------------------------------
    d = cells.get(("SA_NO3", "dn532"))
    san_q2 = None
    if d and d.value is not None:
        p = d.extra["json"]["path"]
        at = load_result(p)["linear"]["at"][C["san_dn_nm"]]
        e = at["re_eps"]
        eps = [[e["xx"], e["xy"], e["xz"]], [e["xy"], e["yy"], e["yz"]], [e["xz"], e["yz"], e["zz"]]]
        R = apparent_dn_range(eps)
        if max(abs(x - y) for x, y in zip(R["n"], sorted(at["n_principal"]))) > 1e-9 or \
                abs(R["cuts"]["normal || n2 axis: n3 - n1"] - at["delta_n"]) > 1e-9:
            raise SystemExit(f"STOP: principal indices at {C['san_dn_nm']} nm recomputed from Re eps differ from {p}")
        V = orientation_range_verdict(C["san_dn_ref"], R["span"], D["q2_tol_pct"])
        mrow, mst = book.get("SA_NO3", Q["san_dn_measured"])
        crow, cst = book.get("SA_NO3", Q["san_dn_cuts"])
        cutv = sorted(R["cuts"].values())
        if crow is not None and [round(x, 5) for x in cutv] != [fnum(x) for x in crow.value.split("/")]:
            raise SystemExit(f"STOP: {crow.quantity} ({crow.ref}) differs from the values recomputed from {p}")
        if mrow is not None and fnum(mrow.value) != C["san_dn_ref"]:
            raise SystemExit(f"STOP: {mrow.quantity} ({mrow.ref}) differs from PLAN 6.6 {C['san_dn_ref']}")
        rd = LIT["R_nm"] / (LIT["T_um"] * 1000)
        san_q2 = dict(path=p, md5=md5(os.path.join(REPO, p)), R=R, V=V, eps=eps, measured_row=mrow,
                      measured_status=mst, cuts_row=crow, cuts_status=cst, R_over_T=rd, lit=LIT,
                      axes=[[round(float(R["axes"][i, j]), 4) for i in range(3)] for j in range(3)])
        rows_q2 = d.rows + [x for x in (crow, mrow) if x is not None]
        bench.append(dict(test=f"SA_NO3 Delta n: measured {C['san_dn_ref']} at {C['san_dn_nm']} nm within "
                               f"+-{D['q2_tol_pct']:g} % of the span of apparent values, smallest to largest "
                               f"principal-index difference (orientation range, owner decision Q2, {D['date']})",
                          system="SA_NO3",
                          value=f"span {R['span'][0]:.5f}-{R['span'][1]:.5f} (principal cuts n3-n2 / n2-n1 / n3-n1 = "
                                f"{cutv[0]:.5f} / {cutv[1]:.5f} / {cutv[2]:.5f}; n1 n2 n3 = "
                                + " ".join(f"{x:.5f}" for x in R["n"]) + f" at {C['san_dn_nm']} nm, from {p})",
                          ratio=f"{C['san_dn_ref']} in [{V['window'][0]:.4f}, {V['window'][1]:.4f}]: "
                                f"{'yes' if V['ok'] else 'no'} (inside the span itself: "
                                f"{'yes' if V['inside_span'] else 'no'})",
                          verdict="PASS" if V["ok"] else "FAIL", code="PASS" if V["ok"] else "FAIL", rows=rows_q2,
                          row_status=("measured-value row " + (mst if mrow is not None else "MISSING")),
                          src=C["src_san_dn"] + f"; {D['src']} Go/no-go Q2",
                          why=("" if mrow is not None and mst == "TRACED" else WAITS[("SA_NO3", "san_rows")])))
        bench.append(dict(test=f"SA_NO3 Delta n: n_max - n_min at {C['san_dn_nm']} nm vs the measured "
                               f"{C['san_dn_ref']} (PLAN 6.6 first comparison; information, not the pass/fail rule "
                               f"after decision Q2)", system="SA_NO3", value=f"{at['delta_n']:.5f}",
                          ratio=f"{100 * (at['delta_n'] / C['san_dn_ref'] - 1):+.0f} %", verdict="INFO", code="INFO",
                          rows=d.rows, src=C["src_san_dn"]))
    e = cells.get(("SA_NO3", "uv"))
    if e and e.value is not None:
        urow, ust = book.get("SA_NO3", Q["san_uv_measured"])
        bench.append(dict(test=f"SA_NO3 UV edge vs the measured cut-off {C['san_uv_nm']:g} nm (no pass/fail rule in "
                               f"HANDOVER)", system="SA_NO3", value=f"{e.value:.0f} nm ({e.status.lower()})",
                          ratio=f"{e.value / C['san_uv_nm']:.3f}", verdict="INFO", code="INFO",
                          rows=e.rows + ([urow] if urow is not None else []), src=C["src_san_uv"],
                          row_status=("measured-value row " + (ust if urow is not None else "MISSING")),
                          why=("" if urow is not None and ust == "TRACED" else WAITS[("SA_NO3", "san_rows")])))
    for b in bench:
        b.setdefault("code", b["verdict"])
        b.setdefault("caveats", [])

    # ---- go / no-go -------------------------------------------------------------------------------------------
    go = []
    for s in GO_SALTS:
        g = cells[(s, "eg_hse")]
        ga = g.value is not None and g.value > C["go_gap_eV"]
        pa = [cells.get((s, c)) for c in ("powder_a", "powder_b")]
        pok = [x is not None and x.value is not None and x.value >= C["go_powder"] for x in pa]
        go.append(dict(system=s, gap=g, gap_ok=ga, powders=pa, powder_ok=pok, met=ga and all(pok),
                       flags=cells[(s, "shg")].flags, info=[cells.get((s, c)) for c in ("ratio_a", "ratio_b")]))
    kdp_ok = all(b["code"] == "PASS" for b in bench if b["system"] in KDP_REFS and "secondary" not in b["test"])
    san_ok = [b for b in bench if b["system"].startswith("SA_NO3") and b["code"] in ("PASS", "FAIL", "ACCEPTED",
                                                                                      "PENDING")]
    bench_pass = kdp_ok and all(b["code"] in ("PASS", "ACCEPTED") for b in san_ok)
    bench_accepted = [b for b in san_ok if b["code"] == "ACCEPTED"]
    us_vs_nc = []
    for s in SYSTEMS:
        a, b = cells[(s, "eg_hse")], cells[(s, "eg_hse_us")]
        if a.value is not None and b.value is not None:
            us_vs_nc.append((s, b.value, a.value, a.value - b.value))

    # ---- PENDING-APPEND cells: what the lead appends ----------------------------------------------------------
    for c in cells.values():
        if c.status == PA and not c.waits:
            ctx = WAITS.get((c.system, c.col))
            c.waits = ((ctx + "; " if ctx else "") + "candidate row(s) in " + ", ".join(c.candidate_files())
                       + ": the lead appends them (tools/append_rows.py)")

    # ---- issue status (decision Q5) ---------------------------------------------------------------------------
    issue = issue_status(cells, [r for b in bench for r in b["rows"]]
                         + [r for b in bench for c in b["caveats"] for r in c["rows"]])

    # ---- owner decisions applied (no criterion changed beyond them) -------------------------------------------
    gaps = [cells[(s, "eg_hse")] for s in SYSTEMS]
    n_tr = [c.system for c in gaps if c.status == "TRACED"]
    n_pa = [c.system for c in gaps if c.status == PA]
    n_d = [c.system for c in gaps if c.status == "DERIVED"]
    n_m = [c.system for c in gaps if c.status == "MISSING"]
    owner_q.append(f"Q1 ({D['src']}): {plain(D['Q1'])} → applied: the SA_NO3 powder SHG benchmark cells read "
                   f"'{D['q1_verdict']}'; the caveats are listed under the benchmarks with their rows.")
    if san_q2:
        owner_q.append(f"Q2: {plain(D['Q2'])} → applied at {C['san_dn_nm']} nm: span {san_q2['R']['span'][0]:.5f}-"
                       f"{san_q2['R']['span'][1]:.5f}, window [{san_q2['V']['window'][0]:.4f}, "
                       f"{san_q2['V']['window'][1]:.4f}], {'PASS' if san_q2['V']['ok'] else 'FAIL'}; strict "
                       f"n_max - n_min shown as information. Measured-value row: "
                       + ("summary.csv " + san_q2['measured_row'].ref if san_q2['measured_status'] == "TRACED" else
                          ("candidate " + san_q2['measured_row'].origin + " (PENDING-APPEND)") if san_q2['measured_row']
                          else "none (the 0.112 is quoted in PLAN.md 6.6 from the literature record)") + ".")
    owner_q.append(f"Q3: {plain(D['Q3'])} → applied: gap column = NC recipe; NC gap rows TRACED: {', '.join(n_tr) or 'none'}; "
                   f"PENDING-APPEND: {', '.join(n_pa) or 'none'}; not yet written (value derived from traced terms): "
                   f"{', '.join(n_d) or 'none'}; MISSING: {', '.join(n_m) or 'none'}"
                   + (f"; largest difference to the 30 Oct US-Delta rows {max(abs(x[3]) for x in us_vs_nc):.4f} eV"
                      if us_vs_nc else "") + ".")
    owner_q.append(f"Q4: {plain(D['Q4'])} → applied: the proceed rule is judged on powder SHG against both ordered KDP "
                   f"models; max|d| / d36 is printed beside it for information.")
    owner_q.append(f"Q5: {plain(D['Q5'])} → applied: status line at the top ("
                   + ("READY TO ISSUE" if issue["ready"] else "DRAFT, not issued") + ").")

    # SA_ClO4 powder band trend (information; the decision record fixes the uncertainty on max|d|)
    trend = []
    if "SA_ClO4" in pw and "KDP_a_Fdd2" in pw:
        clo4 = [r for r in rows if r.system == "SA_ClO4" and r.quantity.endswith("_a8_ar1083")]
        for nb in ("1012", "1518"):
            p = f"results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs{nb}_analysis.json"
            cite = [r for r in clo4 if p in r.source_file]
            if cite and os.path.exists(os.path.join(REPO, p)):
                m5 = re.search(re.escape(p) + r" \(md5 ([0-9a-f]+)\)", cite[-1].source_file)
                if m5 and not md5(os.path.join(REPO, p)).startswith(m5.group(1)):
                    raise SystemExit(f"STOP: md5 of {p} differs from {cite[-1].ref}")
                par, _ = powder_par(p)
                trend.append((nb, par / pw["KDP_a_Fdd2"]["par"], par / pw["KDP_b_ice"]["par"], p, cite[-1].ref))
        trend.append(("2024", pw["SA_ClO4"]["par"] / pw["KDP_a_Fdd2"]["par"], pw["SA_ClO4"]["par"] / pw["KDP_b_ice"]["par"],
                      pw["SA_ClO4"]["path"], cells[("SA_ClO4", "shg")].rows[0].ref))

    return dict(rows=rows, anomalies=anomalies, ends=ends, vc=vc, vc_new=vc_new, errata=sorted(err), cinfo=cinfo,
                pending=pending, cells=cells, bench=bench, go=go, bench_pass=bench_pass, kdp_ok=kdp_ok, C=C, D=D,
                san_q2=san_q2, issue=issue, bench_accepted=bench_accepted, caveats=caveats,
                owner_q=owner_q, jchecks=jchecks, us_vs_nc=us_vs_nc, si=si, trend=trend,
                pw={k: dict(par=v["par"], perp=v["perp"], path=v["path"]) for k, v in pw.items()}, superseded=superseded,
                summary_md5=hashlib.md5(raw).hexdigest(), summary_path=summary_path)


# ---------------------------------------------------------------------------------------------------------------
# output
# ---------------------------------------------------------------------------------------------------------------
LABEL = {"KDP_a_Fdd2": "KDP (a) Fdd2", "KDP_b_ice": "KDP (b) ice-rule", "KDP_c_midH": "KDP (c) mid-H",
         "SA_NO3": "SA·NO3", "SA_H2PO4": "SA·H2PO4", "SA_ClO4": "SA·ClO4", "SA_Cl": "SA·Cl", "SA_SO4": "(SA)2·SO4"}


def esc(t):
    return str(t).replace("|", "\\|").replace("\n", " ")


def plain(t):
    """decision text without its markdown bold (for quoting inside bold text)."""
    return str(t).replace("**", "")


def git_head():
    r = subprocess.run(["git", "-C", REPO, "rev-parse", "--short", "HEAD"], capture_output=True, text=True)
    return r.stdout.strip() or "?"


def issue_line(B):
    """decision Q5: issue once SA_SO4 Delta n and SA_Cl eps_inf(LF) are rows; SA_SO4 eps_inf(LF) as an addendum."""
    iss, D = B["issue"], B["D"]
    head = (f"**Status (decision Q5, {D['date']}:** \"{plain(D['Q5'])}\"**):** ")
    needs = ", ".join(f"{LABEL[c.system]} {c.label}" for c in (B["cells"][k] for k in ISSUE_NEEDS))
    if iss["ready"]:
        txt = (head + (f"**ISSUED {ISSUED['date']}** ({ISSUED['basis']}): " if ISSUED else "**READY TO ISSUE**: ")
               + needs + " are rows, and no cell uses a candidate row.")
    elif iss["compute_done"]:
        txt = (head + "**DRAFT, not issued: " + needs + " are rows; issue once the candidate rows below are "
               "appended.**")
    else:
        txt = head + "**DRAFT, not issued.** Waits for: " + "; ".join(
            f"{LABEL[c.system]} {c.label} ({c.status})" for c in iss["waiting"]) + "."
    txt += (" Addendum after the issue: " + "; ".join(f"{LABEL[c.system]} {c.label} ({c.status})"
                                                    for c in iss["addendum"]) + ".")
    if iss["pa"] or iss["extra_files"]:
        files = sorted({f for c in iss["pa"] for f in c.candidate_files()} | set(iss["extra_files"]))
        txt += (f" {len(iss['pa'])} cells" + (" and the benchmark / caveat lines" if iss["extra_files"] else "")
                + " use candidate rows not yet in summary.csv (PENDING-APPEND; files: "
                + ", ".join(f"`{f}`" for f in files) + "); the lead appends them with tools/append_rows.py "
                "(every reported value is a summary.csv row, project working rules).")
    return txt


def write_outputs(B, outdir, write=True):
    cells, C = B["cells"], B["C"]
    now = datetime.datetime.now().astimezone().strftime("%Y-%m-%d %H:%M %Z")
    L = ["# Go/no-go table (HANDOVER Stage 3)", "",
         f"Generated by `scripts/gonogo_table.py` on {now} from `{B['summary_path']}` ({len(B['rows'])} data rows, md5 "
         f"{B['summary_md5']}), repo HEAD {git_head()}. Do not edit by hand: regenerate. Nothing here is appended to "
         f"summary.csv.", "", issue_line(B), "",
         "**Status key.** `[L180]` = TRACED to summary.csv line 180 (its quantity and source file are in the trace "
         "table below). `[D:…]` = DERIVED here from the traced lines named, formula in the trace table. "
         "`[PENDING-APPEND + L…]` = the cell uses a candidate row (summary.csv format, file named in the MISSING / "
         "PENDING list) that the lead has not yet appended with tools/append_rows.py; the traced lines it also uses "
         "follow the '+'. MISSING = no row: what it waits for is in the MISSING / PENDING list. n/a = not applicable "
         "(stated why). Owner decisions of " + B["D"]["date"] + " applied: section 7.", "",
         f"**Protocol of every optics cell and of every ratio to KDP:** {PROTOCOL}. SHG ratios are formed against both "
         "ordered KDP models, (a) Fdd2 and (b) ice-rule I-42d → P2₁2₁2₁ (PLAN D7); KDP (c) mid-H is the pipeline "
         "check and a reference saddle-point structure (Anantha, 24 Nov), not a ratio reference. The 10.0.3 route-R "
         "'production' rows are not used for SHG (summary.csv 'all' note row: finite-ω d too high by 2/f). Δn is "
         "electronic IPA (PLAN 6.6: go/no-go Δn columns), n_max − n_min of the principal indices.", "",
         "**Frames.** Every tensor is in the frame quoted from its row (column 'frame' of the CSV): monoclinic salts "
         "x ∥ a, y ∥ b, z = x × y; SA·Cl x ∥ a, y ∥ b, z ∥ c (CIF Pbnb setting); KDP d36 in the tetragonal frame "
         "(KDP (a): R(45° about c) × Fdd2 calculation frame; KDP (b): calculation frame). Powder averages are "
         "rotation-invariant.", "",
         "## 1. Gaps and linear optics", "",
         "| System | Space group | E_g PBE (eV) | **E_g HSE06 (eV)** NC recipe (Q3) | UV edge (nm) | E_g HSE06 (eV) 30 Oct US-Δ row | "
         "**Δn 1064 nm** | **Δn 532 nm** | flags (linear) |", "|---|---|---|---|---|---|---|---|---|"]
    for s in SYSTEMS:
        g = lambda c: esc(cells[(s, c)].short())
        L.append(f"| {LABEL[s]} | {B['si'][s]['sg_disp']} | {g('eg_pbe')} | {g('eg_hse')} | {g('uv')} | {g('eg_hse_us')} | "
                 f"{g('dn1064')} | {g('dn532')} | {esc(cells[(s, 'lin_flags')].disp)} |")
    L += ["", "E_g HSE06 (NC recipe) = decision D1 (b), reports/PLAN_2026-11-16_decisions.md §1, confirmed for the "
              "go/no-go column by the owner's decision Q3 (" + B["D"]["date"] + "); formula per system in the trace "
              "table, recomputed as the check of every NC gap row. UV edge = " + esc(C["src_uv"]) + ".", "",
          "## 2. Second-harmonic generation (1064 nm)", "",
          "| System | **max \\|d_ij\\|** (pm/V) [component] | max\\|d\\| / d36 KDP (a) | max\\|d\\| / d36 KDP (b) | "
          "**powder SHG × KDP (a)** | **powder SHG × KDP (b)** | d_eff,rms (pm/V) | flags |",
          "|---|---|---|---|---|---|---|---|"]
    for s in SYSTEMS:
        g = lambda c: esc(cells[(s, c)].short()) if (s, c) in cells else ""
        de = g('deff') if (s, "deff") in cells else ""
        ref = "reference" if s in KDP_REFS else ""
        fl = cells[(s, "shg_flags")]
        flt = "; ".join(fl.flags + [f for f in cells[(s, 'shg')].flags if f not in fl.flags]) if (s, "shg") in cells else ""
        L.append(f"| {LABEL[s]} | {g('shg')} | {g('ratio_a') or ref} | {g('ratio_b') or ref} | {g('powder_a') or ref} | "
                 f"{g('powder_b') or ref} | {de} | {esc(flt)} |")
    L += ["", "Powder SHG × KDP = ⟨d_∥²⟩(salt) / ⟨d_∥²⟩(KDP), the non-phase-matched powder average of the full Re d "
              "tensor (scripts/optics_tools.py powder(), PLAN 6.6 'compared through d_eff² with the same powder "
              "formula'); d_eff,rms = √⟨d_∥²⟩. Every ratio, powder and d_eff,rms cell is a summary.csv row "
              "(SA·NO3 L187/L203/L204; the others L625–L637, appended 2 Dec 2026 under decision S2-1), recomputed "
              "here to the printed digit. Flags come from the band-check, Kleinman and scissor rows named."] + ([" Older notes superseded by later band-check rows: " + "; ".join(
                  f"{a} says '{t}', superseded by {b}" for a, b2, b in [(x[0], x[1], x[2]) for x in B['superseded']]
                  for t in [b2]) + "."] if B["superseded"] else []) + [""]
    if B["trend"]:
        L += ["**SA·ClO4 (option A: NOT band-converged, validation/optic1083/a8/DECISION_SHG_REPORTING.md).** Powder "
              "ratio at the three band counts on the same EVKs (information; the stated band uncertainty stays the "
              "max|d| one, ~19 %):", "",
              "| nband_sum | powder × KDP (a) | powder × KDP (b) | tensor source (cited by) |", "|---|---|---|---|"]
        for nb, ra, rb, p, ref in B["trend"]:
            L.append(f"| {nb} | {ra:.3f} | {rb:.3f} | `{p}` ({ref}) |")
        L.append("")

    D = B["D"]
    L += ["## 3. Benchmarks (HANDOVER: must pass first)", "",
          "| Test | System | Value | Ratio / deviation | Verdict | Lines | Criterion source |", "|---|---|---|---|---|---|---|"]
    for b in B["bench"]:
        lines = ",".join(r.ref for r in b["rows"])
        L.append(f"| {esc(b['test'])} | {b['system']} | {esc(b['value'])} | {esc(b['ratio'])} | **{esc(b['verdict'])}** | "
                 f"{lines} | {esc(b['src'])} |")
    if B["bench_accepted"]:
        L += ["", f"**SA·NO3 powder SHG: {D['q1_verdict']}** (decision Q1, {D['src']}: \"{esc(plain(D['Q1']))}\"). "
                  "The caveats, each with the rows that carry it:", ""]
        L += [f"{i}. {esc(c['text'])}" for i, c in enumerate(B["caveats"], 1)]
    q2 = B["san_q2"]
    if q2:
        R, V, lit = q2["R"], q2["V"], q2["lit"]
        cuts = R["cuts"]
        tol = D["q2_tol_pct"]
        ax = [[x if abs(x) >= 5e-5 else 0.0 for x in v] for v in q2["axes"]]
        mrow = q2["measured_row"]
        L += ["", f"**SA·NO3 Δn by the orientation range** (decision Q2: \"{esc(plain(D['Q2']))}\"). Inputs: Re ε at "
                  f"{C['san_dn_nm']} nm of `{q2['path']}` (md5 {q2['md5'][:8]}; the source file of "
                  f"{cells[('SA_NO3', 'dn532')].rows[0].ref}), calculation frame x ∥ a, y ∥ b, z = x × y (Cc). "
                  f"Principal indices n1 ≤ n2 ≤ n3 = " + " / ".join(f"{x:.5f}" for x in R["n"]) + " (axes: n1 along ("
                  + ", ".join(f"{x:+.4f}" for x in ax[0]) + "), n2 along (" + ", ".join(f"{x:+.4f}" for x in ax[1])
                  + ") = ±b, n3 along (" + ", ".join(f"{x:+.4f}" for x in ax[2]) + ")).",
              "",
              "- *Formula.* A plate with unit normal s, viewed at normal incidence, shows the two indices n′(s) ≤ n″(s) "
              "= 1/√λ of the 2 × 2 block of the impermeability η = ε⁻¹ in the plane ⊥ s (the central section of the "
              "index ellipsoid); the apparent birefringence is Δn(s) = n″(s) − n′(s) (`plate_dn()`). For s along a "
              "principal axis it is the difference of the other two indices: "
              + "; ".join(f"{k} = {v:.5f}" for k, v in sorted(cuts.items(), key=lambda kv: kv[1])) + ".",
              f"- *Span (the decision's 'smallest to largest principal-index difference').* [{R['span'][0]:.5f}, "
              f"{R['span'][1]:.5f}]. *Test.* pass if (1 − {tol / 100:g}) × {R['span'][0]:.5f} ≤ {C['san_dn_ref']} ≤ "
              f"(1 + {tol / 100:g}) × {R['span'][1]:.5f}, i.e. {C['san_dn_ref']} ∈ [{V['window'][0]:.4f}, "
              f"{V['window'][1]:.4f}]: **{'PASS' if V['ok'] else 'FAIL'}** ({C['san_dn_ref']} lies "
              f"{'inside' if V['inside_span'] else 'outside'} the span itself). Same verdict on the reading 'some "
              f"attainable value within ±{tol:g} % of the measurement' (span meets [{V['band'][0]:.4f}, "
              f"{V['band'][1]:.4f}]): {'PASS' if V['ok_alt'] else 'FAIL'}"
              + ("" if V["ok"] == V["ok_alt"] else " (the two readings DISAGREE: owner to confirm)") + ".",
              f"- *Full range over plate normals* (information; the test does not need it). Δn(s) is continuous in s, "
              f"from 0 along the two optic axes (in the n1-n3 plane at V_z = {R['Vz_deg']:.1f}° from the n3 axis, "
              f"tan²V_z = (1/n1² − 1/n2²)/(1/n2² − 1/n3²); Δn there {R['optic_axis_dn']:.1e}) to n3 − n1 = "
              f"{R['span'][1]:.5f} along n2; sampled over {R['n_dirs']:,} normals: {R['sampled'][0]:.5f} to "
              f"{R['sampled'][1]:.5f}. So every value in the span is attainable by some plate; the full range "
              f"[0, {R['span'][1]:.5f}] only lowers the bottom end, and {C['san_dn_ref']} is inside the span already.",
              f"- *Strict reading* (PLAN 6.6 first comparison, information): n_max − n_min = {R['span'][1]:.5f}, "
              f"{100 * (R['span'][1] / C['san_dn_ref'] - 1):+.0f} % vs {C['san_dn_ref']}.",
              f"- *The measured {C['san_dn_ref']}*: {lit['cite']}, {lit['dn_fig']} ({lit['dn_esi']}): "
              f"{lit['dn_method']}, T = {lit['T_um']} µm, retardation R = {lit['R_nm']} nm, Δn = R/T = "
              f"{q2['R_over_T']:.4f}; {lit['dn_orient']} (recorded in `{LITERATURE}`, key san_chem_sci_2026, and "
              f"re-checked in plan_literature_verdict.json; quoted in PLAN.md 6.6). Measured-value row: "
              + (f"summary.csv {mrow.ref} ({mrow.quantity})" if mrow is not None and q2["measured_status"] == "TRACED"
                 else (f"none in summary.csv; candidate `{mrow.origin}` ({mrow.quantity}, PENDING-APPEND)"
                       if mrow is not None else "none in summary.csv and none in a candidate file"))
              + " (HANDOVER Stage 3: record it with its figure number)."]
    L += ["", "## 4. Go/no-go evaluation", ""]
    sanp = [b for b in B["bench"] if b["test"].startswith("SA_NO3 powder")]
    sand = [b for b in B["bench"] if b["test"].startswith("SA_NO3 Delta n: measured")]
    L.append(f"- **Benchmarks:** KDP (a, b) d36 and Δn(532): {'all PASS' if B['kdp_ok'] else 'NOT all PASS'}. "
             f"SA·NO3 powder SHG: " + ", ".join(f"{b['system'].split(' vs ')[-1]} {b['verdict']}" for b in sanp) +
             " (Q1). SA·NO3 Δn: " + (", ".join(f"{b['verdict']} (orientation range, Q2)" for b in sand) or "MISSING")
             + ". → Benchmarks "
             + (("passed or accepted by the owner (" + D["date"] + "): the predictions are judged below."
                 if B["bench_accepted"] else "PASS.") if B["bench_pass"] else
                "**do not all pass**: HANDOVER says fix the protocol before judging the predictions."))
    for g in B["go"]:
        gp = g["gap"]
        info = [x for x in g["info"] if x is not None and x.value is not None]
        L.append(f"- **{LABEL[g['system']]}**" + ("" if B["bench_pass"] else " (for orientation only while the "
                                                  "benchmarks are open)") + ": E_g(HSE06, NC recipe) "
                 f"{gp.disp if gp.value is not None else gp.status} eV"
                 + (f" ({gp.status})" if gp.status in (PA, "MISSING") else "") + f" > {C['go_gap_eV']:g} eV: "
                 f"{'yes' if g['gap_ok'] else 'no'}; powder SHG ≥ {C['go_powder']:g} × KDP (metric of decision Q4): "
                 + ", ".join(f"{'(a)' if i == 0 else '(b)'} {p.disp if p is not None and p.value is not None else 'MISSING'} "
                             f"{'yes' if ok else 'no'}" for i, (p, ok) in enumerate(zip(g["powders"], g["powder_ok"])))
                 + f" → {'MET' if g['met'] else 'NOT met'}"
                 + (f"; max|d| / d36 for information (Q4): (a) {info[0].disp}, (b) {info[1].disp}" if len(info) == 2
                    else "")
                 + (f"; flags: {'; '.join(g['flags'])}" if g["flags"] else "") + ".")
    met = [g["system"] for g in B["go"] if g["met"]]
    L.append(f"- **Proceed rule** ({esc(C['src_proceed'])}; D7: both ordered KDP models; metric powder SHG, decision "
             f"Q4): " + (f"**met through {', '.join(met)}**" if met else "**not met**")
             + (", with the benchmarks passed or accepted (Q1, Q2)." if B["bench_pass"] else
                ", subject to the benchmarks above."))
    L += ["", "## 5. Supplementary (PLAN 6.4 cross-checks; not go/no-go criteria)", "",
          "| System | ε∞ DFPT, local fields, HSE scissor (calculation frame) | Δn static DFPT+LF | Γ phonons | "
          "Δn 1064 + lattice term (note) |", "|---|---|---|---|---|"]
    for s in SYSTEMS:
        g = lambda c: esc(cells[(s, c)].short()) if (s, c) in cells else "n/a"
        ph = cells[(s, "phonon")]
        phs = g("phonon") + (" — " + esc("; ".join(ph.flags)) if ph.flags else "")
        L.append(f"| {LABEL[s]} | {g('eps_lf')} | {g('dn_lf')} | {phs} | {g('dn1064_lat')} |")
    L += ["", "KDP (c) mid-H has 3 imaginary Γ modes (its row); Anantha, 24 Nov (project status notes): KDP_c is reported "
              "as a reference saddle-point structure. SA·Cl and (SA)2·SO4: Γ phonons not required (HANDOVER Stage 5, "
              "PLAN 6.4 item 2: KDP and the three polar salts).", "",
          "Phase matching is not a HANDOVER go/no-go column. Existing rows, information only:", ""]
    book = Book(B["rows"], B["pending"])
    for s, names in Q["pm_info"].items():
        for n in names:
            r, st = book.get(s, [n])
            if r:
                L.append(f"- {LABEL[s]} `{n}` = {r.value} {r.unit} [{r.ref}] ({esc(r.note[:160])}…)")
    L += ["", "## 6. MISSING / PENDING (what each waits for)", "",
          f"'Waits for' reviewed against {WAITS_REVIEWED}; the status is recomputed on every run.", "",
          "| System | Column | Status | Waits for |", "|---|---|---|---|"]
    mp = [c for c in cells.values() if c.status in ("MISSING", PA) or c.extra.get("row_missing")]
    for c in sorted(mp, key=lambda c: (SYSTEMS.index(c.system), c.col)):
        st = "DERIVED (row not yet written)" if c.status == "DERIVED" else c.status
        L.append(f"| {LABEL[c.system]} | {c.label} | {st} | {esc(c.waits)} |")
    for b in B["bench"]:
        if b["code"] == "PENDING" or b.get("why"):
            L.append(f"| {b['system']} | benchmark rows: {esc(b['test'])} (verdict {esc(b['verdict'])}) | "
                     f"{b.get('row_status', 'PENDING')} | {esc(b.get('why', ''))} |")
    L += ["", f"## 7. Owner decisions applied ({B['D']['date']}; no criterion changed beyond them)", ""] + \
         [f"- {esc(q)}" for q in B["owner_q"]]
    L += ["", "## 8. Trace table", "",
          "| System | Column | Status | Value | Lines | Quantity → source file (first path) | Frame | Formula / JSON check |",
          "|---|---|---|---|---|---|---|---|"]
    csv_rows = []
    for c in sorted(cells.values(), key=lambda c: (SYSTEMS.index(c.system), c.col)):
        srcs = "; ".join(f"{r.ref} {r.quantity} → {first_path(r.source_file)[0]}" for r in c.rows)
        jc = c.extra.get("json")
        jtxt = ""
        if jc:
            jtxt = (f"JSON {jc.get('check')} (recomputed {jc.get('recomputed')}; md5 {jc.get('md5', '-')[:8]}"
                    f"{'' if jc.get('md5_match', True) else ' ≠ row md5 prefix!'}; scissor {jc.get('scissor_Ha')} Ha, "
                    f"nband_sum {jc.get('nband_sum')}, route {jc.get('route') or 'linear only'})")
        form = "; ".join(x for x in (c.formula, jtxt) if x)
        if c.status in ("TRACED", "DERIVED", PA) and (c.rows or c.formula):
            L.append(f"| {LABEL[c.system]} | {c.label} | {c.status} | {esc(c.disp)} | "
                     f"{','.join(r.ref for r in c.rows)} | {esc(srcs)} | {esc(c.frame)} | {esc(form)} |")
        csv_rows.append(dict(system=c.system, column=c.col, label=c.label, status=c.status,
                             value="" if c.value is None else c.value, unit=c.unit, display=c.disp, frame=c.frame,
                             protocol=PROTOCOL if c.col in ("dn1064", "dn532", "shg", "ratio_a", "ratio_b", "powder_a",
                                                            "powder_b") else "",
                             summary_lines=" ".join(str(r.line) for r in c.rows if r.origin == SUMMARY),
                             candidate_rows=" ".join(r.ref for r in c.rows if r.origin != SUMMARY),
                             quantities=" ".join(r.quantity for r in c.rows),
                             source_files=" | ".join(r.source_file for r in c.rows), formula=form,
                             flags=" | ".join(c.flags), waits_for=c.waits))
    for b in B["bench"]:
        csv_rows.append(dict(system=b["system"], column="benchmark", label=b["test"], status=b["verdict"], value="",
                             unit="", display=f"{b['value']} ({b['ratio']})", frame="", protocol="",
                             summary_lines=" ".join(str(r.line) for r in b["rows"] if r.origin == SUMMARY),
                             candidate_rows=" ".join(r.ref for r in b["rows"] if r.origin != SUMMARY),
                             quantities=" ".join(r.quantity for r in b["rows"]),
                             source_files=" | ".join(r.source_file for r in b["rows"]), formula=b["src"],
                             flags=" | ".join(c["text"] for c in b["caveats"]), waits_for=b.get("why", "")))
    iss = B["issue"]
    csv_rows.append(dict(system="all", column="issue_status", label="issue status (decision Q5)",
                         status=("ISSUED " + ISSUED["date"] if ISSUED else "READY TO ISSUE") if iss["ready"] else
                         ("DRAFT (append candidate rows)" if iss["compute_done"] else "DRAFT"), value="", unit="",
                         display=issue_line(B), frame="", protocol="", summary_lines="", candidate_rows="",
                         quantities="", source_files="", formula=B["D"]["Q5"], flags="",
                         waits_for="; ".join(f"{c.system} {c.label}: {c.status}" for c in iss["waiting"])))
    L += ["", "## 9. summary.csv anomalies (read-only; append-only file)", ""]
    rl = run_lengths(B["ends"])
    L.append("- Line endings: " + ", ".join(f"lines {a}-{b} {k}" for k, a, b in rl) + ".")
    for a in B["anomalies"]:
        L.append(f"- line {a['line']}: {a['kind']}: {esc(a['detail'])}")
    L.append(f"- 'vc-relaxed' in level_of_theory on {len(B['vc'])} lines; results/ERRATA.md (27 Nov) lists "
             f"{len(B['errata'])} as mislabelled (optics used the fixed-cell geometry at the X-ray cell)"
             + (f"; NOT covered by ERRATA: lines {', '.join(map(str, B['vc_new']))}" if B["vc_new"] else "; all covered")
             + ".")
    bad = [(s, col, r, v) for s, col, r, v in B["jchecks"] if v.get("check") != "PASS" or not v.get("md5_match", True)]
    L.append(f"- Value-vs-source-JSON checks on {len(B['jchecks'])} optics rows: "
             + ("all PASS (value at printed precision, md5 prefix where the row gives one)." if not bad else
                "FAIL: " + "; ".join(f"{r.ref} {r.quantity} {v.get('check')}" for s, col, r, v in bad)))
    L += ["", "## 10. Candidate-row files (summary.csv format, with or without the header line)", "",
          "| File | header | md5 | rows | APPENDED | PENDING-APPEND | CONFLICT |", "|---|---|---|---|---|---|---|"]
    for f in B["cinfo"]:
        L.append(f"| `{f['file']}` | {'yes' if f['header'] else 'no'} | {f['md5'][:8]} | {f['rows']} | {f['APPENDED']} | "
                 f"{f['PENDING']} | {f['CONFLICT']} |")
    conf = [x for f in B["cinfo"] for x in f["conflicts"]]
    if conf:
        L += ["", "CONFLICT = same system/quantity in summary.csv with another value (a superseded draft, or a "
                  "candidate that must not be appended as is):", ""] + [f"- {esc(x)}" for x in conf]
    md_txt = "\n".join(L) + "\n"
    if write:
        os.makedirs(os.path.join(REPO, outdir), exist_ok=True)
        mp_ = os.path.join(REPO, outdir, "GONOGO_TABLE.md")
        cp_ = os.path.join(REPO, outdir, "GONOGO_TABLE.csv")
        open(mp_, "w", encoding="utf-8").write(md_txt)
        with open(cp_, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(csv_rows[0].keys()), lineterminator="\n")
            w.writeheader()
            w.writerows(csv_rows)
        return md_txt, csv_rows, (mp_, cp_)
    return md_txt, csv_rows, None


def san_rows(B, head=None, date=None):
    """candidate rows (summary.csv format) for HANDOVER Stage 3 'record them with table/figure numbers': the SAN
    measured birefringence and UV cut-off from the recorded literature reading, and the computed apparent Delta n of
    the principal cuts at 546 nm used by decision Q2. Values come from the files named in source_file."""
    q2, D, C = B["san_q2"], B["D"], B["C"]
    if not q2:
        raise SystemExit("STOP: no SA_NO3 Delta n(532) row, so no 546 nm source JSON")
    lit, R, V = q2["lit"], q2["R"], q2["V"]
    head = head or git_head()
    date = date or datetime.date.today().isoformat()
    lit_src = (f"read in {LITERATURE} (san_chem_sci_2026) and re-checked in "
               f"{os.path.dirname(LITERATURE)}/plan_literature_verdict.json")
    t = norm(json.load(open(os.path.join(REPO, LITERATURE), encoding="utf-8"))["san_chem_sci_2026"])
    esi = re.search(r"(The ESI methods describe a diffuse-reflectance measurement[^.]*)\.", t)
    d184 = B["cells"][("SA_NO3", "dn532")].rows[0]
    run = re.search(r"\((.*)\)\s*$", d184.source_file)
    cuts = sorted(R["cuts"].items(), key=lambda kv: kv[1])
    ax = [[x if abs(x) >= 5e-5 else 0.0 for x in v] for v in q2["axes"]]
    rows = [
        ["SA_NO3", "Delta_n_546nm_measured", lit["dn"], "-",
         f"experiment: {lit['dn_method']}; crystal thickness T = {lit['T_um']} um, retardation R = {lit['R_nm']} nm, "
         f"Delta n = R/T; plate orientation not stated (apparent birefringence of one face)",
         f"{lit['cite']}, {lit['dn_fig']} ({lit['dn_esi']}); {lit_src}", date, head,
         f"experimental benchmark value (HANDOVER Stage 3: record with figure number), not our measurement; R/T = "
         f"{lit['R_nm']} nm / {lit['T_um'] * 1000:g} nm = {q2['R_over_T']:.4f}; compared in the go/no-go table by the "
         f"orientation range (owner decision Q2, {D['date']})"],
        ["SA_NO3", "UV_cutoff_measured", lit["uv"], "nm",
         f"experiment: cut-off of {lit['uv_method']}; quoted as 'optical bandgap of {lit['uv_eV']} eV' "
         f"(= {C['uv_hc']:g}/{lit['uv']}, the cut-off energy, not a Tauc fit)",
         f"{lit['cite']}, {lit['uv_fig']} and {lit['uv_esi']}; {lit_src}", date, head,
         "experimental benchmark value (HANDOVER Stage 3: record with figure number), not our measurement; "
         + (esi.group(1)[0].lower() + esi.group(1)[1:] + " (as recorded in the literature reading); " if esi else "")
         + "no pass/fail rule in HANDOVER (go/no-go table: information)"],
        ["SA_NO3", Q["san_dn_cuts"][0], "/".join(f"{v:.5f}" for _, v in cuts), "-", d184.level_of_theory,
         f"{q2['path']} (md5 {q2['md5'][:8]}; Re eps at {C['san_dn_nm']} nm -> scripts/gonogo_table.py plate_dn(); run "
         f"{run.group(1) if run else 'as in ' + d184.ref})", date, head,
         f"apparent birefringence at {C['san_dn_nm']} nm of plates cut normal to a principal axis, ascending: "
         + " / ".join(k for k, _ in cuts) + "; principal n " + " ".join(f"{x:.5f}" for x in R["n"])
         + f" (IPA, no local fields; principal axes from the full Re eps incl. xz: n1 along ("
         + ", ".join(f"{x:+.4f}" for x in ax[0]) + "), n2 along +-b, n3 along (" + ", ".join(f"{x:+.4f}" for x in ax[2])
         + f")); n3 - n1 = n_max - n_min as in the note of summary.csv {d184.ref}; over all plate normals the apparent "
         f"Delta n runs from 0 (optic axes, V_z {R['Vz_deg']:.1f} deg from the n3 axis) to n3 - n1; go/no-go "
         f"decision Q2 ({D['date']}, orientation range): measured {C['san_dn_ref']} within "
         f"[{1 - D['q2_tol_pct'] / 100:g} x {R['span'][0]:.5f}, {1 + D['q2_tol_pct'] / 100:g} x {R['span'][1]:.5f}] = "
         f"[{V['window'][0]:.4f}, {V['window'][1]:.4f}]: {'PASS' if V['ok'] else 'FAIL'}"],
    ]
    for r in rows:
        assert len(r) == len(HEADER) and "[PENDING" not in r[-1]
    return rows


def write_san_rows(B, path=SAN_ROWS):
    rows = san_rows(B)
    with open(os.path.join(REPO, path), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\r\n")
        w.writerow(HEADER)
        w.writerows(rows)
    return os.path.join(REPO, path)


# ---------------------------------------------------------------------------------------------------------------
# selftest
# ---------------------------------------------------------------------------------------------------------------
class TestParser(unittest.TestCase):
    def test_mixed_endings_stray_quote_duplicate(self):
        h = ",".join(HEADER)
        raw = (h + "\n"
               "A,q1,1.0,eV,lot,src,2026-11-01,abc1234,plain\n"
               'A,q2,2.0,eV,lot,src,2026-11-01,abc1234,"note with ""ok"" quotes, and comma"\r\n'
               'A,q3,3.0,eV,lot,src,2026-11-01,abc1234,"broken (from "x"); more, tail)"\r\n'
               "A,q1,1.5,eV,lot,src,2026-11-02,abc1234,dup\r\n").encode()
        rows, an, ends = parse_csv_bytes(raw)
        self.assertEqual([r.quantity for r in rows], ["q1", "q2", "q3", "q1"])
        self.assertEqual(ends, ["LF", "LF", "CRLF", "CRLF", "CRLF"])
        self.assertEqual(run_lengths(ends), [("LF", 1, 2), ("CRLF", 3, 5)])
        self.assertEqual(rows[1].note, 'note with "ok" quotes, and comma')
        kinds = [a["kind"] for a in an]
        self.assertIn("extra_fields", kinds)
        self.assertEqual([a["line"] for a in an if a["kind"] == "extra_fields"], [4])
        self.assertTrue(rows[2].note.startswith("broken") and rows[2].note.endswith('tail)"'))
        an2 = row_checks(rows)
        self.assertTrue(any(a["kind"] == "duplicate_key" and "DIFFERENT" in a["detail"] for a in an2))
        b = Book(rows, [])
        self.assertEqual(b.get("A", ["q1"])[0].value, "1.5")       # the last line supersedes

    def test_helpers(self):
        self.assertEqual(fnum("1.8524 (0.0680757 Ha)"), 1.8524)
        self.assertIsNone(fnum("none"))
        self.assertEqual(decimals("0.4008"), 4)
        self.assertEqual(first_path("results/x/a.json (md5 ae795c50); results/y.json"), ("results/x/a.json", "ae795c50"))
        r = Row(2, ["S", "q", "1", "-", "ABINIT; k 7x3x4; calculation frame x||a, y||b, z = x cross y (P2_1); end",
                    "s", "2026-01-01", "abc1234", "n"])
        self.assertEqual(frame_of(r), "calculation frame x||a, y||b, z = x cross y (P2_1)")


class TestPowder(unittest.TestCase):
    def test_formula(self):
        from optics_tools import powder, tensor
        p, _ = powder(tensor(["d14=1", "d25=1", "d36=1"]))
        q, _ = powder(tensor(["d33=1"]))
        self.assertAlmostEqual(p, 12 / 35, places=3)
        self.assertAlmostEqual(q, 1 / 7, places=3)


class TestCandidates(unittest.TestCase):
    def test_classify(self):
        h = ",".join(HEADER)
        summ, _, _ = parse_csv_bytes((h + "\nA,q1,1.0,eV,l,s,2026-11-01,abc1234,n\n"
                                          "A,q2,2.0,eV,l,s,2026-11-01,abc1234,n\n").encode())
        # one temporary file (removed on close; no directory tree to delete)
        with tempfile.NamedTemporaryFile("w", dir=os.path.join(REPO, "reports"), suffix=".csv", newline="") as fh:
            fh.write(h + "\r\nA,q1,1.0,eV,l,s,2026-11-02,abc1234,new note\r\n"
                         "A,q2,2.5,eV,l,s,2026-11-02,abc1234,n\r\nA,q3,3.0,eV,l,s,2026-11-02,abc1234,n\r\n")
            fh.flush()
            rel = os.path.relpath(fh.name, REPO)
            self.assertIn((rel, True), find_candidate_files())
            files, pending = classify_candidates(summ, [(rel, True)])
            f = files[0]
            self.assertEqual((f["APPENDED"], f["CONFLICT"], f["PENDING"]), (1, 1, 1))
            self.assertEqual([r.quantity for r in pending], ["q3"])


class TestDecisions(unittest.TestCase):
    def test_parse(self):
        D = decisions()
        self.assertEqual(D["q1_verdict"], "FAIL as written, accepted by the owner 29 Nov with caveats")
        self.assertEqual(D["q2_tol_pct"], 30.0)
        self.assertEqual(D["q5_wait"], ["SA_SO4 Δn", "SA_Cl ε∞ LF"])
        self.assertEqual(D["q5_addendum"], "SA_SO4 ε∞ LF")
        self.assertEqual((D["q1_rlf"], D["q1_band_pct"]), (0.70, 1.1))
        self.assertIn("|", D["Q4"])
        self.assertNotIn("\\|", D["Q4"])

    def test_stops_on_changed_wording(self):
        txt = open(os.path.join(REPO, DECISIONS), encoding="utf-8").read()
        self.assertEqual(decisions(text=txt)["Q2"], decisions()["Q2"])
        for old, new in (("**orientation range**", "**n_max - n_min**"), ("**accept with stated caveats**", "**reject**"),
                         ("±30 % of the span", "±20 % of the max"), ("as an addendum", "later")):
            self.assertIn(old, txt)
            with self.assertRaises(SystemExit, msg=old):
                decisions(text=txt.replace(old, new))

    def test_literature(self):
        L = san_literature()
        self.assertEqual((L["dn"], L["dn_nm"], L["uv"]), ("0.112", "546", "272"))
        self.assertEqual((L["dn_fig"], L["uv_fig"]), ("Fig. 5e", "Fig. 5a"))
        self.assertIn("doi:10.1039/d5sc09306f", L["cite"])


class TestPlate(unittest.TestCase):
    def test_uniaxial(self):
        no, ne = 1.5, 1.6
        eps = [[no ** 2, 0, 0], [0, no ** 2, 0], [0, 0, ne ** 2]]
        self.assertAlmostEqual(plate_dn(eps, [0, 0, 1]), 0.0, places=12)          # along the optic axis
        self.assertAlmostEqual(plate_dn(eps, [1, 0, 0]), ne - no, places=12)       # plate containing the axis
        t = 0.4                                                                    # n_e(theta) textbook formula
        ne_t = 1 / ((__import__("math").cos(t) / no) ** 2 + (__import__("math").sin(t) / ne) ** 2) ** 0.5
        self.assertAlmostEqual(plate_dn(eps, [__import__("math").sin(t), 0, __import__("math").cos(t)]), ne_t - no,
                               places=12)

    def test_biaxial_rotated(self):
        import numpy as np
        n = np.array([1.50, 1.62, 1.80])
        a, b, c = 0.3, -0.7, 1.1
        Rz = lambda x: np.array([[np.cos(x), -np.sin(x), 0], [np.sin(x), np.cos(x), 0], [0, 0, 1]])
        Ry = lambda x: np.array([[np.cos(x), 0, np.sin(x)], [0, 1, 0], [-np.sin(x), 0, np.cos(x)]])
        Rm = Rz(a) @ Ry(b) @ Rz(c)
        eps = Rm @ np.diag(n ** 2) @ Rm.T
        R = apparent_dn_range(eps, n_dirs=4000)
        self.assertEqual(sorted(round(v, 10) for v in R["cuts"].values()),
                         sorted(round(v, 10) for v in (n[2] - n[1], n[1] - n[0], n[2] - n[0])))
        self.assertAlmostEqual(R["span"][0], min(n[2] - n[1], n[1] - n[0]), places=10)
        self.assertAlmostEqual(R["span"][1], n[2] - n[0], places=10)
        self.assertLess(abs(R["optic_axis_dn"]), 1e-12)
        self.assertLessEqual(R["sampled"][1], n[2] - n[0] + 1e-12)
        self.assertGreater(R["sampled"][1], n[2] - n[0] - 1e-3)
        self.assertLess(R["sampled"][0], 0.02)

    def test_verdict_edges(self):
        span = (0.02, 0.2)
        self.assertTrue(orientation_range_verdict(0.112, span, 30)["ok"])
        self.assertTrue(orientation_range_verdict(0.26, span, 30)["ok"])           # = 1.3 x 0.2
        self.assertFalse(orientation_range_verdict(0.2601, span, 30)["ok"])
        self.assertTrue(orientation_range_verdict(0.014, span, 30)["ok"])          # = 0.7 x 0.02
        self.assertFalse(orientation_range_verdict(0.0139, span, 30)["ok"])
        v = orientation_range_verdict(0.27, span, 30)       # the readings differ: 0.27 > 1.3 x 0.2, but 0.7 x 0.27 < 0.2
        self.assertFalse(v["ok"])
        self.assertTrue(v["ok_alt"])
        self.assertFalse(v["inside_span"])
        self.assertFalse(orientation_range_verdict(0.3, span, 30)["ok_alt"])       # 0.7 x 0.3 = 0.21 > 0.2


class TestStatus(unittest.TestCase):
    def test_pending_append(self):
        h = ",".join(HEADER)
        summ, _, _ = parse_csv_bytes((h + "\nA,q1,1.0,eV,l,s,2026-11-01,abc1234,n\n").encode())
        cand, _, _ = parse_csv_bytes((h + "\r\nA,q2,2.0,eV,l,s,2026-11-29,abc1234,n\r\n").encode(), origin="x/c.csv")
        b = Book(summ, cand)
        r1, s1 = b.get("A", ["q1"])
        r2, s2 = b.get("A", ["q2"])
        self.assertEqual((s1, s2), ("TRACED", PA))
        self.assertEqual(status_of([r1], derived=True), "DERIVED")
        self.assertEqual(status_of([r1, r2], derived=True), PA)
        c = Cell("A", "x", "x", status_of([r2, r1]), 3.0, "eV", "3.00", [r2, r1])
        self.assertEqual(c.short(), "3.00 [PENDING-APPEND + L2]")
        self.assertEqual(c.candidate_files(), ["x/c.csv"])
        self.assertEqual(b.find("A", lambda q: q.startswith("q"))[1], "TRACED")   # summary.csv wins over candidates

    def test_quantity_matchers(self):
        for q, want in (("E_gap_HSE06_NC", True), ("E_gap_HSE06_NC_recipe", True), ("E_gap_HSE06_nc", True),
                        ("E_gap_HSE06_estimate", False), ("E_gap_Gamma_PBE_NC", False), ("E_gap_HSE06_NCx", False)):
            self.assertEqual(is_nc_gap_quantity(q), want, q)
        for q, want in (("UV_edge_HSE06_NC", True), ("lambda_UV_edge_nm", True), ("UV_cutoff_measured", False),
                        ("E_gap_HSE06_NC", False)):
            self.assertEqual(is_uv_quantity(q), want, q)

    def test_issue(self):
        cells = {}
        for s in SYSTEMS:
            for col in ("dn1064", "dn532", "eps_lf"):
                cells[(s, col)] = Cell(s, col, col, "TRACED", 1.0)
        self.assertTrue(issue_status(cells)["ready"])
        cells[("SA_SO4", "eps_lf")].status = "MISSING"                             # the addendum does not block
        self.assertTrue(issue_status(cells)["ready"])
        cand = Row(2, ["SA_NO3", "q", "1", "-", "l", "s", "2026-11-29", "abc1234", "n"], origin="x/c.csv")
        iss = issue_status(cells, [cand])                                           # a benchmark line on a candidate
        self.assertEqual((iss["ready"], iss["compute_done"], iss["extra_files"]), (False, True, ["x/c.csv"]))
        cells[("SA_NO3", "dn1064")].status = PA                                     # any candidate cell holds the issue
        iss = issue_status(cells)
        self.assertEqual((iss["ready"], iss["compute_done"]), (False, True))
        cells[("SA_NO3", "dn1064")].status = "TRACED"
        cells[("SA_Cl", "eps_lf")].status = PA                                      # a candidate row is not enough
        iss = issue_status(cells)
        self.assertFalse(iss["ready"])
        self.assertFalse(iss["compute_done"])
        self.assertEqual([c.system for c in iss["waiting"]], ["SA_Cl"])


class TestLive(unittest.TestCase):
    """checks on the real repository: parsing, derivations against independent records, traceability."""
    @classmethod
    def setUpClass(cls):
        cls.B = build()

    def test_parse(self):
        B = self.B
        self.assertTrue(all(len(r.f) == len(HEADER) for r in B["rows"]))
        ex = [a for a in B["anomalies"] if a["kind"] == "extra_fields"]
        self.assertTrue(any("conv_bands_kleinman_spread_1288" in a["detail"] for a in ex))
        self.assertGreater(len(run_lengths(B["ends"])), 1)          # mixed LF / CRLF is seen

    def test_constants_parsed(self):
        C = self.B["C"]
        for k in ("kdp_d36_ref", "kdp_d36_factor", "kdp_dn532_ref", "kdp_dn_tol_pct", "san_powder_factor", "go_gap_eV",
                  "go_powder", "uv_hc", "san_dn_ref", "san_uv_nm", "jia_d36"):
            self.assertIsInstance(C[k], float)

    def test_nc_gap_recipe_against_plan_and_result(self):
        """the derived NC gaps equal the worked values in reports/PLAN_2026-11-16_decisions.md section 1 and
        validation/hse_nc_crosscheck/SA_SO4/RESULT.md (parsed, not typed)."""
        P = open(os.path.join(REPO, "reports", "PLAN_2026-11-16_decisions.md"), encoding="utf-8").read()
        want = {"KDP_c": "KDP_c_midH", "SA_H2PO4": "SA_H2PO4", "SA_ClO4": "SA_ClO4"}
        got = 0
        for k, v in re.findall(r"(KDP_c|SA_H2PO4|SA_ClO4) [\d.]+ \+ [\d.]+ \+ [\d.]+ = \*\*([\d.]+) eV\*\*", P):
            c = self.B["cells"][(want[k], "eg_hse")]
            self.assertAlmostEqual(c.extra.get("derived", c.value), float(v), places=4)
            got += 1
        self.assertEqual(got, 3)
        R = open(os.path.join(REPO, "validation", "hse_nc_crosscheck", "SA_SO4", "RESULT.md"), encoding="utf-8").read()
        m = re.search(r"= ([\d.]+) \+ ([\d.]+) \+ ([\d.]+) = ([\d.]+) eV", norm(R))
        c = self.B["cells"][("SA_SO4", "eg_hse")]
        self.assertAlmostEqual(c.extra.get("derived", c.value), float(m.group(4)), places=4)

    def test_powder_reproduces_rows(self):
        """SA_NO3 powder ratios recomputed here equal summary.csv rows (printed digits); SA_H2PO4 equals the
        values quoted in the note of its max_abs_d_over_KDP_b row."""
        c = self.B["cells"]
        for col in ("powder_a", "powder_b"):
            self.assertTrue(c[("SA_NO3", col)].extra.get("row_reproduced"), col)
        book = Book(self.B["rows"], [])
        r, _ = book.get("SA_H2PO4", ["max_abs_d_over_KDP_b_d36_1064nm_production_ar1083"])
        m = re.search(r"powder <d_par\^2> ratio \([^)]*\) ([\d.]+) vs KDP_b, ([\d.]+) vs KDP_a_Fdd2", r.note)
        self.assertEqual(f"{c[('SA_H2PO4', 'powder_b')].value:.3f}", m.group(1))
        self.assertEqual(f"{c[('SA_H2PO4', 'powder_a')].value:.3f}", m.group(2))

    def test_json_checks(self):
        bad = [(r.ref, v.get("check")) for s, col, r, v in self.B["jchecks"]
               if v.get("check") != "PASS" or not v.get("md5_match", True)]
        self.assertEqual(bad, [])

    def test_every_cell_traced_or_explained(self):
        tensor_cols = {"shg", "eps_lf", "ratio_a", "ratio_b", "dn1064", "dn532"}
        for (s, col), c in self.B["cells"].items():
            if c.status in ("TRACED", "DERIVED"):
                self.assertTrue(c.rows, (s, col))
                self.assertTrue(all(r.origin == SUMMARY for r in c.rows), (s, col))
            elif c.status == PA:
                self.assertTrue(c.candidate_files(), (s, col))            # a candidate row feeds it
                self.assertIn("append", c.waits, (s, col))                 # and the list says the lead appends it
            elif c.status in ("MISSING", "N/A"):
                self.assertTrue(c.waits or col.endswith("flags"), (s, col))
            else:
                self.fail(f"unknown status {c.status} {(s, col)}")
            if any(r.origin != SUMMARY for r in c.rows):
                self.assertEqual(c.status, PA, (s, col))                   # never TRACED / DERIVED on a candidate
            if col in tensor_cols and c.status in ("TRACED", "DERIVED", PA) and c.rows:
                self.assertTrue(c.frame, ("no frame", s, col))

    def test_q1_san_powder_accepted(self):
        """decision Q1: both SAN powder benchmark cells read the decision verdict; caveats carry their rows and the
        numbers the decision quotes (R_LF 0.70, band +1.1 %) agree with the rows."""
        B = self.B
        sp = [b for b in B["bench"] if b["test"].startswith("SA_NO3 powder")]
        self.assertEqual(len(sp), 2)
        for b in sp:
            self.assertEqual(b["verdict"], "FAIL as written, accepted by the owner 29 Nov with caveats")
            self.assertEqual(b["code"], "ACCEPTED")
            self.assertEqual(len(b["caveats"]), 4)
        txt = " ".join(c["text"] for c in B["caveats"])
        self.assertNotIn("DIFFERS", txt)
        self.assertNotIn("not found", txt)
        self.assertIn("R_LF,KP = 0.6999", txt)
        self.assertIn("+1.14 %", txt)
        self.assertIn("phase-matchable", txt)
        self.assertTrue(all(c["rows"] for c in B["caveats"][:3]))
        self.assertTrue(B["bench_pass"])                                   # KDP PASS + SAN accepted / PASS

    def test_q2_orientation_range(self):
        """decision Q2 at 546 nm: indices recomputed from Re eps equal the JSON; n3 - n1 equals the JSON delta_n and
        the 0.20372 quoted in the note of the SA_NO3 Delta n(532) row; the measured 0.112 = R/T of the record."""
        q2 = self.B["san_q2"]
        self.assertIsNotNone(q2)
        at = load_result(q2["path"])["linear"]["at"]["546"]
        for x, y in zip(q2["R"]["n"], sorted(at["n_principal"])):
            self.assertAlmostEqual(x, y, places=10)
        self.assertAlmostEqual(q2["R"]["span"][1], at["delta_n"], places=10)
        note = self.B["cells"][("SA_NO3", "dn532")].rows[0].note
        self.assertIn(f"at 546 nm {q2['R']['span'][1]:.5f} (n_max - n_min", note)
        self.assertEqual(f"{q2['R_over_T']:.3f}", "0.112")
        self.assertLess(abs(q2["R"]["optic_axis_dn"]), 1e-9)
        self.assertLess(q2["R"]["sampled"][0], q2["R"]["span"][0])         # the full range reaches below the span
        self.assertAlmostEqual(q2["R"]["sampled"][1], q2["R"]["span"][1], places=4)
        b = [x for x in self.B["bench"] if x["test"].startswith("SA_NO3 Delta n: measured")][0]
        self.assertEqual(b["verdict"], "PASS" if q2["V"]["ok"] else "FAIL")
        self.assertEqual(q2["V"]["ok"], q2["V"]["ok_alt"])                  # the two readings agree here

    def test_q3_nc_gap_rows(self):
        """decision Q3: an NC gap row (summary.csv or candidate) is shown and reproduced by the recipe; without a row
        the cell is the derived recipe value and is listed as 'row not yet written'."""
        for s in SYSTEMS:
            c = self.B["cells"][(s, "eg_hse")]
            gr = [r for r in c.rows if is_nc_gap_quantity(r.quantity)]
            if gr:
                if c.extra.get("row_reproduced") is not None:
                    self.assertTrue(c.extra["row_reproduced"], (s, gr[0].ref))
                self.assertEqual(c.status, "TRACED" if gr[0].origin == SUMMARY and
                                 all(r.origin == SUMMARY for r in c.rows) else PA, s)
            elif c.status == "DERIVED":
                self.assertTrue(c.extra.get("row_missing"), s)

    def test_q4_metric_powder(self):
        """decision Q4: MET is judged on powder SHG (both KDP models); max|d| / d36 only printed."""
        C = self.B["C"]
        for g in self.B["go"]:
            want = g["gap_ok"] and all(p is not None and p.value is not None and p.value >= C["go_powder"]
                                       for p in g["powders"])
            self.assertEqual(g["met"], want, g["system"])
        clo4 = [g for g in self.B["go"] if g["system"] == "SA_ClO4"][0]
        self.assertFalse(clo4["met"])
        self.assertGreater(clo4["info"][0].value, C["go_powder"])            # max|d| ratio would have passed

    def test_q5_issue_status(self):
        iss = self.B["issue"]
        self.assertEqual(iss["compute_done"], all(self.B["cells"][k].status == "TRACED" for k in ISSUE_NEEDS))
        self.assertEqual(iss["ready"], iss["compute_done"] and not iss["pa"] and not iss["extra_files"])
        self.assertIn("decision Q5", issue_line(self.B))
        # every candidate file the table leans on is named in the status line (cells, benchmarks, Q1 caveats)
        used = {r.origin for c in self.B["cells"].values() for r in c.rows} | \
               {r.origin for b in self.B["bench"] for r in b["rows"]} | \
               {r.origin for b in self.B["bench"] for c in b["caveats"] for r in c["rows"]}
        for f in used - {SUMMARY}:
            self.assertIn(f"`{f}`", issue_line(self.B), f)

    def test_r1_bracket_and_lattice_rounding(self):
        """ruling R1: the lowest-optical-mode bracket is shown for every polar salt with a phonon row; the lattice sum
        is rounded once (SA_H2PO4 0.143035 - 0.000495 = 0.14254, as the lattice row's note gives on this base)."""
        c = self.B["cells"]
        for s in POLAR_SALTS:
            if c[(s, "phonon")].rows:
                self.assertTrue(any(f.startswith("lowest optical mode") for f in c[(s, "phonon")].flags), s)
        lat = c[("SA_H2PO4", "dn1064_lat")]
        lrow = [r for r in lat.rows if r.quantity == "Delta_n_lattice_term_1064nm_QE_ph"]
        if lrow and lrow[0].value.strip() == "-0.000495":
            self.assertEqual(lat.disp, "0.14254")
            self.assertIn("0.143035 -> 0.142540", lrow[0].note)

    def test_san_rows(self):
        """the candidate rows for the measured SAN values and the principal cuts are complete, pending-free, use the
        summary header and agree with the regenerated rows (date / commit aside) when the file exists."""
        rows = san_rows(self.B, head="abc1234", date="2026-11-29")
        self.assertEqual([r[1] for r in rows], ["Delta_n_546nm_measured", "UV_cutoff_measured",
                                                 "Delta_n_546nm_apparent_principal_cuts_production_ar1083"])
        for r in rows:
            self.assertEqual(len(r), len(HEADER))
            self.assertNotIn("[PENDING", r[-1])
            self.assertTrue(r[2] and r[5])
        self.assertEqual(float(rows[0][2]), self.B["C"]["san_dn_ref"])
        self.assertEqual(float(rows[1][2]), self.B["C"]["san_uv_nm"])
        p = os.path.join(REPO, SAN_ROWS)
        if os.path.exists(p):
            raw = open(p, "rb").read()
            self.assertTrue(raw.endswith(b"\r\n") and b"\n" not in raw.replace(b"\r\n", b""))
            have = list(csv.reader(io.StringIO(raw.decode("utf-8"))))
            self.assertEqual(have[0], HEADER)
            strip = lambda r: r[:6] + r[8:]
            self.assertEqual([strip(r) for r in have[1:]], [strip(r) for r in rows])
            for r in have[1:]:
                self.assertEqual(subprocess.run(["git", "-C", REPO, "cat-file", "-e", r[7] + "^{commit}"]).returncode,
                                 0, r[7])

    def test_clo4_flag(self):
        fl = " ".join(self.B["cells"][("SA_ClO4", "shg")].flags)
        self.assertIn("NOT BAND-CONVERGED", fl)
        for col in ("shg", "ratio_a", "ratio_b", "powder_a", "powder_b"):
            self.assertIn("not band-converged", self.B["cells"][("SA_ClO4", col)].disp, col)

    def test_single_rounding(self):
        """UV edge rounded once (SA_NO3 1240 / 5.2875 = 234.515 -> 235); Delta n shown as the row prints it."""
        c = self.B["cells"]
        for s in SYSTEMS:
            g, u = c[(s, "eg_hse")], c[(s, "uv")]
            if g.value is not None:
                self.assertEqual(u.disp, f"{self.B['C']['uv_hc'] / g.value:.0f}", s)
            for col in ("dn1064", "dn532"):
                if c[(s, col)].rows:
                    self.assertEqual(c[(s, col)].disp, c[(s, col)].rows[0].value.strip(), (s, col))

    def test_ratio_rows_traced(self):
        """max|d| / d36(KDP_b) rows of summary.csv are traced (not re-derived) and reproduced at the printed digits."""
        c = self.B["cells"]
        for s in ("SA_NO3", "SA_H2PO4"):
            self.assertEqual(c[(s, "ratio_b")].status, "TRACED", s)
            self.assertTrue(c[(s, "ratio_b")].extra.get("row_reproduced"), s)

    def test_s2_rows_traced_no_derived(self):
        """S2-1 (2 Dec 2026): every ratio, powder, d_eff,rms and Delta n + lattice cell of the ratio references and the
        polar salts is a summary.csv row reproduced here; no DERIVED cell is left; the status line reads ISSUED."""
        c = self.B["cells"]
        for s in POLAR_SALTS:
            for col in ("ratio_a", "ratio_b", "powder_a", "powder_b", "deff", "dn1064_lat"):
                self.assertEqual(c[(s, col)].status, "TRACED", (s, col))
                self.assertTrue(c[(s, col)].extra.get("row_reproduced"), (s, col))
        for s in KDP_REFS:
            for col in ("deff", "dn1064_lat"):
                self.assertEqual(c[(s, col)].status, "TRACED", (s, col))
                self.assertTrue(c[(s, col)].extra.get("row_reproduced"), (s, col))
        self.assertEqual([k for k, v in c.items() if v.status == "DERIVED"], [])
        self.assertTrue(self.B["issue"]["ready"])
        self.assertIn("**ISSUED", issue_line(self.B))


def selftest():
    suite = unittest.TestSuite()
    for t in (TestParser, TestPowder, TestCandidates, TestDecisions, TestPlate, TestStatus, TestLive):
        suite.addTests(unittest.defaultTestLoader.loadTestsFromTestCase(t))
    res = unittest.TextTestRunner(verbosity=2).run(suite)
    print("SELFTEST " + ("PASS" if res.wasSuccessful() else "FAIL"))
    return 0 if res.wasSuccessful() else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--summary", default=SUMMARY)
    ap.add_argument("--outdir", default=OUTDIR)
    ap.add_argument("--no-write", action="store_true")
    ap.add_argument("--san-rows", action="store_true", help="write " + SAN_ROWS + " (candidate rows) and stop")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest())
    if a.san_rows:
        p = write_san_rows(build(a.summary))
        print(f"wrote {os.path.relpath(p, REPO)} md5 {md5(p)}")
        return
    B = build(a.summary)
    md_txt, rows, paths = write_outputs(B, a.outdir, write=not a.no_write)
    if paths:
        for p in paths:
            print(f"wrote {os.path.relpath(p, REPO)} md5 {md5(p)}")
    else:
        print(md_txt)


if __name__ == "__main__":
    main()
