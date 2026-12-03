#!/usr/bin/env python3
"""S2 track 'inputs': method-parameter (input setting) candidate rows for results/summary.csv.

Purpose: the Methods section and SI Table S2 may print only numbers that are summary.csv rows. This script reads the
input files of record (and, where a setting is only visible there, the run output) of every production stage, checks
each file against a pinned md5, parses the setting, cross-checks it (repo copy = archived run copy, input = what the
run output echoes, the same value in every leg/segment), and writes one row per (system, setting).

Stages covered (selection in README.md, 'Scope'):
  (a) QE fixed-cell PBE+D3(BJ) relaxation          (b) QE PBE SCF / DOS / k_opt / bands, projwfc, HSE06 NC route
  (c) ABINIT GS / NSCF chain for optics             (d) optic (IPA, length gauge)
  (e) ABINIT DFPT eps_inf with local fields; QE ph.x Gamma phonons
  (f) Q3 static LDA nonlinear DFPT chi(2) pilot      (g) PySCF cation alpha

Writes, in this folder: candidate_rows.csv (header = summary.csv line 1; csv.writer(lineterminator='\\r\\n'); ASCII;
date 2026-12-03; git_commit = PENDING_COMMIT), input_rows_map.json (row -> parsed values and files), the row table
between the ROWS markers of README.md, and paper/tables/TableS2_settings.md (every cell = one candidate row).

Usage (stdlib only, Python >= 3.8):
  python3 -I make_input_rows.py [--root R] [--archive A]          write the outputs (git_commit PENDING_COMMIT)
  python3 -I make_input_rows.py --check [--root R] [--archive A]  regenerate in memory; compare byte for byte with the
                                                                   files on disk (git_commit taken from the CSV)
  python3 -I make_input_rows.py --commit HASH                     on the Pi, in the repo: verify that commit HASH holds
                                                                   every cited repo file with its pinned md5 (and this
                                                                   folder's scripts with their current md5), then stamp
                                                                   git_commit = HASH in candidate_rows.csv
  python3 -I make_input_rows.py --list-files                      print the files read (for staging), one per line
R = repo root (default: three levels up from this file); A = archive root (default /root/sulfa-nlo-archive).
The archive paths are printed in the rows as /root/sulfa-nlo-archive/<path> whatever A is.
"""
import argparse
import csv
import hashlib
import io
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REL = "analysis/s2_20261203/inputs"
ARCH_ABS = "/root/sulfa-nlo-archive"
DATE = "2026-12-03"
PENDING = "PENDING_COMMIT"
SUMMARY, SUMMARY_LINES, SUMMARY_MD5 = "results/summary.csv", 1099, "e9da6ff2addd8b5ff142fc9621ddac94"
HEADER = ["system", "quantity", "value", "unit", "level_of_theory", "source_file", "date", "git_commit", "note"]
F_GEN, F_CHK, F_CSV, F_MAP, F_README = ("make_input_rows.py", "check_input_rows.py", "candidate_rows.csv",
                                         "input_rows_map.json", "README.md")
F_TABLE = "paper/tables/TableS2_settings.md"
BEGIN = "<!-- ROWS:BEGIN (written by make_input_rows.py; do not edit by hand) -->"
END = "<!-- ROWS:END -->"

# Table S2 column order: the seven systems of the main text, then KDP_c_midH (SI only, D-6)
SYSTEMS = ["KDP_a_Fdd2", "KDP_b_ice", "SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4", "KDP_c_midH"]
SALTS = ["SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4"]
PHON = ["KDP_a_Fdd2", "KDP_b_ice", "SA_NO3", "SA_H2PO4", "SA_ClO4", "KDP_c_midH"]   # systems with QE ph.x Gamma phonons
Q3SYS = ["SA_NO3", "KDP_a_Fdd2"]
# one wording for the PBE NC table (ABINIT psp8 and the QE HSE UPF files are the same pseudopotentials, PSEUDOS.md)
PSEUDO_NC = ("PseudoDojo NC-SR v0.4 PBE standard (nc-sr-04_pbe_standard; the PseudoDojo site labels the table "
             "'ONCVPSP v0.4.1')")

# ---------------------------------------------------------------------------------------------------------------
# Files of record. R = repo path, A = archive path (relative to the archive root).
# ---------------------------------------------------------------------------------------------------------------
RELAX_A = {"KDP_a_Fdd2": "r1_final/runs/KDP_a_Fdd2", "KDP_b_ice": "r1_final/runs/KDP_b_ice",
           "KDP_c_midH": "v1_runs/KDP_c_midH", "SA_NO3": "r1_final/runs/SA_NO3", "SA_H2PO4": "r1_final/runs/SA_H2PO4",
           "SA_ClO4": "r1_final/runs/SA_ClO4", "SA_Cl": "r1_final/runs/SA_Cl", "SA_SO4": "r1_final/runs/SA_SO4"}
ELEC_A = {"KDP_a_Fdd2": "r1_final/runs/KDP_a_Fdd2", "KDP_b_ice": "v1_runs/KDP_b_ice",
          "KDP_c_midH": "v1_runs/KDP_c_midH", "SA_NO3": "v1_final/runs/SA_NO3", "SA_H2PO4": "r1_final/runs/SA_H2PO4",
          "SA_ClO4": "v1_final/runs/SA_ClO4", "SA_Cl": "v1_final/runs/SA_Cl", "SA_SO4": "r1_final/runs/SA_SO4"}
BANDS_A = dict(ELEC_A, SA_Cl="r3_final/runs/SA_Cl")   # SA_Cl bands ran in r3 (bands.out md5 equal to the repo copy)
# HSE06 NC run of record = results/stage2/<ID>/scissor_nc.json sources.qe_hse_nc; inputs read by that output
HSE_OUT = {s: "hse_nc_e90.out" for s in SYSTEMS}
HSE_OUT.update(SA_Cl="hse_nc_e90.seg0-3.out", SA_SO4="hse_nc_e90.seg0-5.out")
HSE_IN = {s: ["hse_nc_e90.in"] for s in SYSTEMS}
HSE_IN.update(SA_Cl=["hse_nc_e90.in", "hse_nc_e90.restart.in"], SA_SO4=["hse_nc_e90.in", "hse_nc_e90.restart.in"])
# ABINIT optics chain of record (the WFK/GSR the production optic runs read; see README 'Chain identification')
# Route names as in validation/optic_wfk_route/RESULT.md: the 'DFPT route' is the full-BZ NSCF + three DFPT DDK legs
# (RESULT.md l.208, l.328); A1 there means wfk_optics_fullbz on the IBZ WFK (used only for the Q3 IPA denominators), A2
# wfk_ddk on the full-BZ WFK (SA_ClO4 step D2-A2), A3 wfk_ddk on the IBZ WFK (SA_Cl, SA_SO4).
DFPT_ROUTE = ("DFPT route: GS (IBZ) -> NSCF IBZ (kptopt 1) -> NSCF full BZ (kptopt 3, started from nscf_ibzo_WFK) -> ")
CHAIN = {
    "KDP_a_Fdd2": dict(rdir="systems/KDP_a_Fdd2/03_abinit_optics", nscf="nscf_fullbz",
                       gs_a="v1_final/runs/KDP_a_Fdd2/03_abinit_optics", nscf_a="v1_final/runs/KDP_a_Fdd2/03_abinit_optics",
                       route=DFPT_ROUTE + "three DFPT DDK legs (EVK) -> optic"),
    "KDP_b_ice": dict(rdir="systems/KDP_b_ice/03_abinit_optics", nscf="nscf_fullbz",
                      gs_a="r1_final/runs/KDP_b_ice/03_abinit_optics", nscf_a="r1_final/runs/KDP_b_ice/03_abinit_optics",
                      route=DFPT_ROUTE + "three DFPT DDK legs (EVK) -> optic"),
    "KDP_c_midH": dict(rdir="systems/KDP_c_midH/03_abinit_optics", nscf="nscf_fullbz",
                       gs_a="v1_final/runs/KDP_c_midH/03_abinit_optics", nscf_a="v1_final/runs/KDP_c_midH/03_abinit_optics",
                       route=DFPT_ROUTE + "three DFPT DDK legs (EVK) -> optic"),
    "SA_NO3": dict(rdir="systems/SA_NO3/03_abinit_optics", nscf="nscf_fullbz",
                   gs_a="skdt2/s3/runs/SA_NO3/03_abinit_optics", nscf_a="skdt2/s3/runs/SA_NO3/03_abinit_optics",
                   route=DFPT_ROUTE + "three DFPT DDK legs (V2 EVK files, gcp-skdt-2 s3) -> optic"),
    "SA_H2PO4": dict(rdir="systems/SA_H2PO4/03_abinit_optics", nscf="nscf_fullbz",
                     gs_a="rit-final-20261114/r3-final-20261115/data/runs/SA_H2PO4/03_abinit_optics",
                     nscf_a="rit-final-20261114/r3-final-20261115/data/runs/SA_H2PO4/03_abinit_optics",
                     route=DFPT_ROUTE + "three DFPT DDK legs (EVK, r3-final-20261115) -> optic"),
    "SA_ClO4": dict(rdir="stage_a/nb22/SA_ClO4/03_abinit_optics", nscf="nscf_fullbz",
                    gs_a="skdt/s4/hold_20261120/runs/conv/nb22/SA_ClO4/03_abinit_optics",
                    nscf_a="skdt/s4/runs/conv/nb22/SA_ClO4/03_abinit_optics_A4/03_abinit_optics",
                    route=("D2-A2 route: GS (IBZ) -> NSCF IBZ (kptopt 1) -> NSCF full BZ (kptopt 3, started from nscf_ibzo_WFK; "
                           "PLAN_A step A4) -> wfk_ddk EVKs on that full-BZ WFK (step D2-A2, ABINIT 10.8.3) -> optic (A8)")),
    "SA_Cl": dict(rdir="stage_v4/nb6/SA_Cl/03_abinit_optics", nscf="nscf_ibz",
                  gs_a="skdt2/s3/runs/conv/nb6/SA_Cl/03_abinit_optics", nscf_a="skdt2/s3/runs/conv/nb6/SA_Cl/03_abinit_optics",
                  route="A3 route: GS (IBZ) -> NSCF IBZ (kptopt 1, from gso_WFK, segmented restarts) -> wfk_ddk EVKs on the IBZ WFK -> optic (V4 rerun on msi)"),
    "SA_SO4": dict(rdir="stage_v4/nb6/SA_SO4/03_abinit_optics", nscf="nscf_ibz",
                   gs_a="skdt3/s6/runs/conv/nb6/SA_SO4/03_abinit_optics_final",
                   nscf_a="skdt3/s6/runs/conv/nb6/SA_SO4/03_abinit_optics_final",
                   route="A3 route: GS (IBZ) -> NSCF IBZ (kptopt 1, from gso_WFK, segmented restarts) -> wfk_ddk EVKs on the IBZ WFK -> optic (V4 rerun on msi)"),
}
# Chain identification: an archived record, written when the production optic run was staged, that lists the md5 of
# the GSR file the optic run read (its wfkfile); the chain's own NSCF GSR must have that md5.
CHAIN_EVIDENCE = {
    "KDP_a_Fdd2": "piserver/ar1083/ref/KDP_a_Fdd2/MD5SUMS.archive",
    "KDP_b_ice": "piserver/ar1083/ref/KDP_b_ice/MD5SUMS.archive",
    "KDP_c_midH": "piserver/ar1083/ref/KDP_c_midH/MD5SUMS.archive",
    "SA_NO3": "skdt/s1/predelete_20261124/runs/ar1083/evk/SA_NO3/MD5SUMS.archive",
    "SA_H2PO4": "msi/ar1083/SA_H2PO4/production_ar1083/.archive_evk_md5",
    "SA_ClO4": "skdt/s4/runs/conv/nb22/SA_ClO4/03_abinit_optics_D2/03_abinit_optics/run_meta_a2.txt",
    "SA_Cl": "msi/v4_reruns/SA_Cl/MANIFEST.md5",
    "SA_SO4": "msi/v4_reruns/SA_SO4/MANIFEST.md5",
}
# production optic inputs: (repo copy, archived run copy); split runs list every root
_kb = ["lin11", "lin12", "lin13", "lin22", "lin23", "lin33", "shg123", "shg213", "shg312"]
_ca = ["shg112_lin22", "shg123_lin11", "shg211_lin33", "shg213_lin12", "shg222_lin23", "shg233_lin13", "shg312", "shg323"]
OPTIC = {
    "KDP_a_Fdd2": [("results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse.in",
                    "piserver/ar1083/KDP_a_Fdd2/production_ar1083/optic_hse.in")],
    "KDP_b_ice": [(f"results/stage3/KDP_b_ice/production_ar1083/optic_hse_{x}.in",
                   f"piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_{x}.in") for x in _kb],
    "KDP_c_midH": [("results/stage3/KDP_c_midH/production_ar1083/optic_hse.in",
                    "piserver/ar1083/KDP_c_midH/production_ar1083/optic_hse.in")],
    "SA_NO3": [("results/stage3/SA_NO3/production_ar1083/optic_hse.in",
                "skdt/s1/ar1083/SA_NO3/production_ar1083/optic_hse.in")],
    "SA_H2PO4": [("results/stage3/SA_H2PO4/production_ar1083/optic_hse.in",
                  "msi/ar1083/SA_H2PO4/production_ar1083/optic_hse.in")],
    "SA_ClO4": [(f"results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_{x}.in",
                 f"skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_{x}.in") for x in _ca],
    "SA_Cl": [("validation/v4/SA_Cl/msi_reruns_20261126/inputs/optic_hse.in", "msi/v4_reruns/SA_Cl/run/optic_hse/optic_hse.in")],
    "SA_SO4": [("validation/v4/SA_SO4/msi_reruns_20261129/inputs/optic_hse.in",
                "msi/v4_reruns/SA_SO4/run/optic_hse/optic_hse.in")],
}
LINOPT_XX = {   # one linear spectrum per production run (the 11 component) for the frequency-grid length
    "KDP_a_Fdd2": "piserver/ar1083/KDP_a_Fdd2/production_ar1083/optic_hse_0001_0001-linopt.out",
    "KDP_b_ice": "piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin11_0001_0001-linopt.out",
    "KDP_c_midH": "piserver/ar1083/KDP_c_midH/production_ar1083/optic_hse_0001_0001-linopt.out",
    "SA_NO3": "skdt/s1/ar1083/SA_NO3/production_ar1083/optic_hse_0001_0001-linopt.out",
    "SA_H2PO4": "msi/ar1083/SA_H2PO4/production_ar1083/optic_hse_0001_0001-linopt.out",
    "SA_ClO4": "skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg123_lin11_0001_0001-linopt.out",
    "SA_Cl": "msi/v4_reruns/SA_Cl/run/optic_hse/optic_hse_0001_0001-linopt.out",
    "SA_SO4": "msi/v4_reruns/SA_SO4/run/optic_hse/optic_hse_0001_0001-linopt.out",
}
# DFPT eps_inf (local fields, HSE scissor): archived run folder of record (the x leg's input and output)
DFPT_A = {
    "KDP_a_Fdd2": "skdt2/s5/runs/KDP_a_Fdd2/05_abinit_dfpt_eps_nc",
    "KDP_b_ice": "skdt2/s5/runs/KDP_b_ice/05_abinit_dfpt_eps_nc",
    "KDP_c_midH": "skdt2/s5/runs/KDP_c_midH/05_abinit_dfpt_eps_nc",
    "SA_NO3": "skdt/s2/runs/SA_NO3/05_abinit_dfpt_eps_nc",
    "SA_H2PO4": "skdt/s2/runs/SA_H2PO4/05_abinit_dfpt_eps_nc",
    "SA_ClO4": "skdt/s2/runs/SA_ClO4/05_abinit_dfpt_eps_nc",
    "SA_Cl": "rit-hpc/runs/q2_SA_Cl/lanes/dfpt_efield_x_hse/SA_Cl/05_abinit_dfpt_eps",
    "SA_SO4": "rit-hpc/runs/q2_SA_SO4/lanes/dfpt_efield_x_hse/SA_SO4/05_abinit_dfpt_eps",
}
# QE ph.x Gamma: archived copy of the run inputs; the rescue / B5 collect input (production phonon results)
PH_A = {"KDP_a_Fdd2": "msi/runs/KDP_a_Fdd2/04_phonons_20261119", "KDP_b_ice": "r1_final/runs/KDP_b_ice/04_phonons",
        "KDP_c_midH": "msi/runs/KDP_c_midH/04_phonons_20261120", "SA_NO3": "msi/runs/SA_NO3/b5_ownhw_20261124/04_phonons",
        "SA_H2PO4": "r1_final/runs/SA_H2PO4/04_phonons", "SA_ClO4": "r1_c3rit_final/runs/SA_ClO4/04_phonons"}
PH_COLLECT = {
    "KDP_a_Fdd2": "msi/runs/KDP_a_Fdd2/04_phonons_rescue_20261120/collect/ph_collect.in",
    "KDP_b_ice": "skdt2/s5/runs/KDP_b_ice/04_phonons_rescue_20261120/collect/ph_collect.in",
    "KDP_c_midH": "msi/runs/KDP_c_midH/04_phonons_rescue_20261120/collect/ph_collect.in",
    "SA_NO3": "rit-hpc/runs/SA_NO3/b5_ownhw_20261124/04_phonons_b5/collect/ph_collect.in",
    "SA_H2PO4": "skdt3/s7/runs/SA_H2PO4/04_phonons_b5_final/collect/ph_collect.in",
    "SA_ClO4": "rit-hpc/runs/SA_ClO4/b5_ownhw_20261124/04_phonons_b5/collect/ph_collect.in",
}
# Q3 static LDA nonlinear DFPT pilot (numerator DFPT run; IPA denominator NSCF and optic input)
Q3 = {
    "SA_NO3": dict(dfpt=("validation/lf_chi2_pilot/inputs_q3_SA_NO3/q3_k554.abi",
                         "skdt3/s6/q3_SA_NO3/runs/dfpt/main/dfpt/q3_k554.abi"),
                   abo="skdt3/s6/q3_SA_NO3/runs/dfpt/main/dfpt/q3_k554.abo",
                   nscf=("validation/lf_chi2_pilot/inputs_q3_SA_NO3/ipa/SA_NO3/03_abinit_optics/nscf_ibz.abi",
                         "skdt3/s6/q3_SA_NO3/runs/ipa/SA_NO3/03_abinit_optics/nscf_ibz.abi"),
                   optic=("validation/lf_chi2_pilot/inputs_q3_SA_NO3/ipa/SA_NO3/03_abinit_optics/optic_ipa_nbs924_g1e-10.in",
                          "skdt3/s6/q3_SA_NO3/runs/ipa/SA_NO3/03_abinit_optics/optic_ipa_nbs924_g1e-10.in")),
    "KDP_a_Fdd2": dict(dfpt=("validation/lf_chi2_pilot/inputs_step1/step1_k6.abi",
                             "lf_step1_KDPa_20261124/runs/main/dfpt/step1_k6.abi"),
                       abo="lf_step1_KDPa_20261124/runs/main/dfpt/step1_k6.abo",
                       nscf=("validation/lf_chi2_pilot/inputs_step1/ipa_nscf_ibz.abi",
                             "piserver/runs/validation/lf_chi2_pilot/step1/ipa/run/ipa_nscf_ibz.abi"),
                       optic=("validation/lf_chi2_pilot/inputs_step1/optic_ipa_nbs440.in",
                              "piserver/runs/validation/lf_chi2_pilot/step1/ipa/run/optic_ipa_nbs440.in")),
}
# PySCF production cation alpha of record (rows L391/L392, L414/L415, L440/L441, L466/L467, L487/L488)
PYSCF_RUN = {"SA_NO3": "P1", "SA_H2PO4": "P6", "SA_ClO4": "P6", "SA_Cl": "P6", "SA_SO4": "P6"}
PYSCF_ROOT = "msi/runs/pyscf_prod_20261126"

# result rows that used each setting: (physical line, system, quantity), checked against summary.csv
REFS = {
    "relax": {"KDP_a_Fdd2": [(79, "heavy_RMSD_vs_xray_PBE+D3(BJ)")], "KDP_b_ice": [(82, "heavy_RMSD_vs_xray_PBE+D3(BJ)")],
              "KDP_c_midH": [(85, "heavy_RMSD_vs_xray_PBE+D3(BJ)")], "SA_Cl": [(88, "heavy_RMSD_vs_xray_PBE+D3(BJ)")],
              "SA_ClO4": [(94, "heavy_RMSD_vs_xray_PBE+D3(BJ)")], "SA_H2PO4": [(100, "heavy_RMSD_vs_xray_PBE+D3(BJ)")],
              "SA_NO3": [(103, "heavy_RMSD_vs_xray_PBE+D3(BJ)")], "SA_SO4": [(109, "heavy_RMSD_vs_xray_PBE+D3(BJ)")]},
    "edges": {"KDP_a_Fdd2": [(34, "E_gap_PBE_band_edges"), (525, "E_gap_HSE06_NC_recipe")],
              "KDP_b_ice": [(35, "E_gap_PBE_band_edges"), (527, "E_gap_HSE06_NC_recipe")],
              "KDP_c_midH": [(36, "E_gap_PBE_band_edges"), (529, "E_gap_HSE06_NC_recipe")],
              "SA_H2PO4": [(37, "E_gap_PBE_band_edges"), (533, "E_gap_HSE06_NC_recipe")],
              "SA_NO3": [(38, "E_gap_PBE_band_edges"), (531, "E_gap_HSE06_NC_recipe")],
              "SA_ClO4": [(40, "E_gap_PBE_band_edges"), (535, "E_gap_HSE06_NC_recipe")],
              "SA_Cl": [(58, "E_gap_PBE_band_edges"), (537, "E_gap_HSE06_NC_recipe")],
              "SA_SO4": [(73, "E_gap_PBE_band_edges"), (539, "E_gap_HSE06_NC_recipe")]},
    "hse": {"KDP_a_Fdd2": [(162, "Delta_HSE_NC"), (525, "E_gap_HSE06_NC_recipe")],
            "KDP_b_ice": [(161, "Delta_HSE_NC"), (527, "E_gap_HSE06_NC_recipe")],
            "KDP_c_midH": [(150, "Delta_HSE_NC"), (529, "E_gap_HSE06_NC_recipe")],
            "SA_NO3": [(153, "Delta_HSE_NC"), (531, "E_gap_HSE06_NC_recipe")],
            "SA_H2PO4": [(151, "Delta_HSE_NC"), (533, "E_gap_HSE06_NC_recipe")],
            "SA_ClO4": [(152, "Delta_HSE_NC"), (535, "E_gap_HSE06_NC_recipe")],
            "SA_Cl": [(156, "Delta_HSE_NC"), (537, "E_gap_HSE06_NC_recipe")],
            "SA_SO4": [(159, "Delta_HSE_NC"), (539, "E_gap_HSE06_NC_recipe")]},
    "optics": {"KDP_a_Fdd2": [(164, "d36_1064nm_production_ar1083"), (167, "Delta_n_1064nm_production_ar1083")],
               "KDP_b_ice": [(197, "d36_1064nm_production_ar1083"), (200, "Delta_n_1064nm_production_ar1083")],
               "KDP_c_midH": [(692, "d36_1064nm_production_ar1083"), (721, "Delta_n_1064nm_production_ar1083")],
               "SA_NO3": [(180, "max_abs_d_1064nm_production_ar1083"), (183, "Delta_n_1064nm_production_ar1083")],
               "SA_H2PO4": [(169, "max_abs_d_1064nm_production_ar1083"), (172, "Delta_n_1064nm_production_ar1083")],
               "SA_ClO4": [(323, "max_abs_d_1064nm_a8_ar1083"), (326, "Delta_n_1064nm_a8_ar1083")],
               "SA_Cl": [(349, "Delta_n_1064nm_v4_ar1083")],
               "SA_SO4": [(544, "Delta_n_1064nm_v4_ar1083")]},
    "dfpt": {"KDP_a_Fdd2": [(213, "eps_inf_DFPT_xx_yy_zz_hse"), (214, "Delta_n_static_DFPT_hse"),
                            (796, "Delta_n_static_DFPT_hse_LF_change")],
             "KDP_b_ice": [(223, "eps_inf_DFPT_xx_yy_zz_hse"), (224, "Delta_n_static_DFPT_hse"),
                           (797, "Delta_n_static_DFPT_hse_LF_change")],
             "KDP_c_midH": [(220, "eps_inf_DFPT_xx_zz_hse"), (221, "Delta_n_static_DFPT_hse"),
                            (798, "Delta_n_static_DFPT_hse_LF_change")],
             "SA_NO3": [(208, "eps_inf_DFPT_xx_yy_zz_xz_hse"), (209, "Delta_n_static_DFPT_hse"),
                        (799, "Delta_n_static_DFPT_hse_LF_change")],
             "SA_H2PO4": [(210, "eps_inf_DFPT_xx_yy_zz_xz_hse_nc"), (211, "Delta_n_static_DFPT_hse_nc"),
                          (800, "Delta_n_static_DFPT_hse_nc_LF_change")],
             "SA_ClO4": [(178, "eps_inf_DFPT_xx_yy_zz_xz_hse"), (179, "Delta_n_static_DFPT_hse"),
                         (801, "Delta_n_static_DFPT_hse_LF_change")],
             "SA_Cl": [(552, "eps_inf_DFPT_xx_yy_zz_hse"), (553, "Delta_n_static_DFPT_hse"),
                       (802, "Delta_n_static_DFPT_hse_LF_change")],
             "SA_SO4": [(623, "eps_inf_DFPT_xx_yy_zz_hse"), (624, "Delta_n_static_DFPT_hse"),
                        (803, "Delta_n_static_DFPT_hse_LF_change")]},
    "phonon": {"KDP_a_Fdd2": [(276, "Gamma_imaginary_modes_QE_ph"), (286, "Delta_n_lattice_term_1064nm_QE_ph")],
               "KDP_b_ice": [(288, "Gamma_imaginary_modes_QE_ph"), (301, "Delta_n_lattice_term_1064nm_QE_ph")],
               "KDP_c_midH": [(263, "Gamma_imaginary_modes_QE_ph"), (272, "Delta_n_lattice_term_1064nm_QE_ph")],
               "SA_NO3": [(355, "Gamma_imaginary_modes_QE_ph"), (370, "Delta_n_lattice_term_1064nm_QE_ph")],
               "SA_H2PO4": [(372, "Gamma_imaginary_modes_QE_ph"), (389, "Delta_n_lattice_term_1064nm_QE_ph")],
               "SA_ClO4": [(332, "Gamma_imaginary_modes_QE_ph"), (347, "Delta_n_lattice_term_1064nm_QE_ph")]},
    "q3": {"SA_NO3": [(618, "R_LF_static_LDA_KP_powder"), (619, "R_LF_static_LDA_KP_ratio_T_to_KDP_a"),
                      (620, "R_LF_static_LDA_d11_d12_d15_d24_d26_d31_d32_d33")],
           "KDP_a_Fdd2": [(519, "R_LF_static_LDA_d36_d14"), (520, "R_LF_static_LDA_KP_powder"),
                          (521, "R_LF_static_LDA_d15_d31_d24_d32")]},
    "pdos": {sy: [(ln, "PDOS_cation_anion_pct_VB_top_0.5eV_PBE_projwfc"),
                  (ln + 1, "PDOS_cation_anion_pct_CB_bottom_0.5eV_PBE_projwfc")]
             for sy, ln in (("KDP_a_Fdd2", 890), ("KDP_b_ice", 898), ("KDP_c_midH", 906), ("SA_NO3", 914),
                            ("SA_H2PO4", 924), ("SA_ClO4", 934), ("SA_Cl", 944), ("SA_SO4", 954))},
    "pyscf": {"SA_NO3": [(391, "alpha_cation_PySCF_xx_yy_zz_xy_xz_yz"), (392, "alpha_iso_cation_PySCF")],
              "SA_H2PO4": [(414, "alpha_cation_PySCF_xx_yy_zz_xy_xz_yz"), (415, "alpha_iso_cation_PySCF")],
              "SA_ClO4": [(440, "alpha_cation_PySCF_xx_yy_zz_xy_xz_yz"), (441, "alpha_iso_cation_PySCF")],
              "SA_Cl": [(466, "alpha_cation_PySCF_xx_yy_zz_xy_xz_yz"), (467, "alpha_iso_cation_PySCF")],
              "SA_SO4": [(487, "alpha_cation_PySCF_xx_yy_zz_xy_xz_yz"), (488, "alpha_iso_cation_PySCF")]},
}

# md5 of every file read; key "R:<repo path>" or "A:<archive path>". Filled from the files on the Pi on 3 Dec 2026.
PINS = {
    "A:lf_step1_KDPa_20261124/runs/main/dfpt/step1_k6.abi": "2ee174268b0e23cb5e58f8aac6f349d7",
    "A:lf_step1_KDPa_20261124/runs/main/dfpt/step1_k6.abo": "6296052766148ae0f69c1492af50a2fc",
    "A:msi/ar1083/SA_H2PO4/production_ar1083/.archive_evk_md5": "6f0a110c9423b7fc00ead56be1d77aba",
    "A:msi/ar1083/SA_H2PO4/production_ar1083/optic_hse.in": "cb6ed3f57024b058b729b0879dc5d93a",
    "A:msi/ar1083/SA_H2PO4/production_ar1083/optic_hse_0001_0001-linopt.out": "e88a76bd03d4a033bebb4e61a949be3c",
    "A:msi/runs/KDP_a_Fdd2/04_phonons_20261119/ph_gamma.in": "ab1323d595f0105c8ca8761f285cffe3",
    "A:msi/runs/KDP_a_Fdd2/04_phonons_20261119/scf_ph.in": "ba9a0c46fd91834aa3717ae478648192",
    "A:msi/runs/KDP_a_Fdd2/04_phonons_rescue_20261120/collect/ph_collect.in": "44a074f46498e04843f2601b3f2ca6c1",
    "A:msi/runs/KDP_c_midH/04_phonons_20261120/ph_gamma.in": "2f22417e69079765927012a98d254255",
    "A:msi/runs/KDP_c_midH/04_phonons_20261120/scf_ph.in": "b697fc2d593344d2eb81bf4a7ddc5bc4",
    "A:msi/runs/KDP_c_midH/04_phonons_rescue_20261120/collect/ph_collect.in": "11a4f2321726cf1ca1fe7c00e2bfb9ec",
    "A:msi/runs/SA_NO3/b5_ownhw_20261124/04_phonons/ph_gamma.in": "aedbe3406d5e7fb4e9f8bb56b1e0c710",
    "A:msi/runs/SA_NO3/b5_ownhw_20261124/04_phonons/scf_ph.in": "1ca12bbe79d829fca5c75ed32231b527",
    "A:msi/runs/pyscf_prod_20261126/clusters/SA_Cl/cation_espsc_rc25.json": "b29765bb86034e82fc174da11489538e",
    "A:msi/runs/pyscf_prod_20261126/clusters/SA_ClO4/cation_espsc_rc25.json": "c2771bc070fdbd8d44703ddfb92b11da",
    "A:msi/runs/pyscf_prod_20261126/clusters/SA_H2PO4/cation_espsc_rc25.json": "aa8b7b4eaed7f07c6473a024c3d15460",
    "A:msi/runs/pyscf_prod_20261126/clusters/SA_NO3/cation_espsc_rc20.json": "50d39d2bb3f2f347aee2675c38f52435",
    "A:msi/runs/pyscf_prod_20261126/clusters/SA_SO4/cation_espsc_rc25.json": "2a31f3d8d781e90d03cad6975ab61e88",
    "A:msi/runs/pyscf_prod_20261126/runs/SA_Cl/P6/results.json": "3e9d9dd83331fcce392a70badbefaf5d",
    "A:msi/runs/pyscf_prod_20261126/runs/SA_ClO4/P6/results.json": "39ef6ed709e827a872c76f7aa1e6f8ac",
    "A:msi/runs/pyscf_prod_20261126/runs/SA_H2PO4/P6/results.json": "f71276915ee4c18e473657c964b2fa25",
    "A:msi/runs/pyscf_prod_20261126/runs/SA_NO3/P1/results.json": "9e5c626f339724ecd184e342f95bd9b4",
    "A:msi/runs/pyscf_prod_20261126/runs/SA_SO4/P6/results.json": "35d02d390ebf4e953092a96e1cd0dd12",
    "A:msi/v4_reruns/SA_Cl/MANIFEST.md5": "5968fb73c08e675a3d38a50d651bdcb7",
    "A:msi/v4_reruns/SA_Cl/run/optic_hse/optic_hse.in": "ae5a9d079ce5510647c09daad064efd8",
    "A:msi/v4_reruns/SA_Cl/run/optic_hse/optic_hse_0001_0001-linopt.out": "31c363a1d2533144a5110cdf736733a2",
    "A:msi/v4_reruns/SA_SO4/MANIFEST.md5": "d4ac95406c2038073ce15bc3466f9824",
    "A:msi/v4_reruns/SA_SO4/run/optic_hse/optic_hse.in": "e1f4c1dad2d48c89bace86e32336945b",
    "A:msi/v4_reruns/SA_SO4/run/optic_hse/optic_hse_0001_0001-linopt.out": "b2ff806d8c0c1a640ec177edf6ead14b",
    "A:piserver/ar1083/KDP_a_Fdd2/production_ar1083/optic_hse.in": "e8c226df6c48101da4424c1c05b8483f",
    "A:piserver/ar1083/KDP_a_Fdd2/production_ar1083/optic_hse_0001_0001-linopt.out": "30f3dcd3c67a5ec0c7bbf44ed5437686",
    "A:piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin11.in": "601dce9bb29733c8eb39f2e020378693",
    "A:piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin11_0001_0001-linopt.out": "652ea8a64c7d66835d43f73bf8270c84",
    "A:piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin12.in": "cd8005450fc25a3b5916e44ab4381a50",
    "A:piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin13.in": "0b704d4bb6751a265c02a1f0509461fe",
    "A:piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin22.in": "ab461007bc281827bf229049302124cf",
    "A:piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin23.in": "c8c8d4a53145643af778cbadeafd6eaa",
    "A:piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin33.in": "79978acb23312dad2f85f03c170351a7",
    "A:piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_shg123.in": "7eca323f943c7ec94a0c354bea99d8bd",
    "A:piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_shg213.in": "fbbcc4dd50e7313eca3c470f386fee1a",
    "A:piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_shg312.in": "172915db3e1a049f6d4a0674c2527936",
    "A:piserver/ar1083/KDP_c_midH/production_ar1083/optic_hse.in": "32975cf599ed409167b8bb7b05820aab",
    "A:piserver/ar1083/KDP_c_midH/production_ar1083/optic_hse_0001_0001-linopt.out": "9fe73097370bb948db7332acbdae72c1",
    "A:piserver/ar1083/ref/KDP_a_Fdd2/MD5SUMS.archive": "89c2c15d3be4f20d403f01960569c4ff",
    "A:piserver/ar1083/ref/KDP_b_ice/MD5SUMS.archive": "8972a3f67b49e54e94f8b51e6a04b1a7",
    "A:piserver/ar1083/ref/KDP_c_midH/MD5SUMS.archive": "7a65b3a1f5e4ea2146f710fa897ebc9f",
    "A:piserver/runs/validation/lf_chi2_pilot/step1/ipa/run/ipa_nscf_ibz.abi": "486e8defa415f4f018c3434a4a01b377",
    "A:piserver/runs/validation/lf_chi2_pilot/step1/ipa/run/optic_ipa_nbs440.in": "a0fd541c6a9845d0f094cd6ec1e2aac9",
    "A:r1_c3rit_final/runs/SA_ClO4/04_phonons/ph_gamma.in": "17706955cc2de9defc25ce406ca167d6",
    "A:r1_c3rit_final/runs/SA_ClO4/04_phonons/scf_ph.in": "abef2d7d0124732047594ef08ceef600",
    "A:r1_final/runs/KDP_a_Fdd2/01_qe_relax/relax_fixedcell.in": "6ef8aa645f6fe2d602b47b8ab0ddf739",
    "A:r1_final/runs/KDP_a_Fdd2/02_qe_electronic/bands.in": "263720a386c1e101ea814d2105e0ddcd",
    "A:r1_final/runs/KDP_a_Fdd2/02_qe_electronic/nscf_dos.in": "2fc6bbad56d95918e05e2627e0f7a9e5",
    "A:r1_final/runs/KDP_a_Fdd2/02_qe_electronic/nscf_kopt.in": "be2b4701226b75378172ba7bb93c30aa",
    "A:r1_final/runs/KDP_a_Fdd2/02_qe_electronic/projwfc.in": "0f6614441f802a6323feea3254c5a764",
    "A:r1_final/runs/KDP_a_Fdd2/02_qe_electronic/scf.in": "dbcf4e68015b829ffab34f0a9be15afb",
    "A:r1_final/runs/KDP_b_ice/01_qe_relax/relax_fixedcell.in": "dccf47b16eba766b9a7436837509128a",
    "A:r1_final/runs/KDP_b_ice/03_abinit_optics/gs.abi": "b0fbf73f69f9b974e8f721e80a790fb8",
    "A:r1_final/runs/KDP_b_ice/03_abinit_optics/nscf_fullbz.abi": "99782fa061d1e27c63ae3775f5afafd6",
    "A:r1_final/runs/KDP_b_ice/03_abinit_optics/nscf_fullbz.abo": "072b124011bbb4bd4787d1591415d2a7",
    "A:r1_final/runs/KDP_b_ice/03_abinit_optics/nscf_fullbzo_GSR.nc": "ac23640923c863c0e9476d42a17921ad",
    "A:r1_final/runs/KDP_b_ice/04_phonons/ph_gamma.in": "c126f4faa64da68b7963c706cd752d52",
    "A:r1_final/runs/KDP_b_ice/04_phonons/scf_ph.in": "a48c0fe667c204193b13a5328642a974",
    "A:r1_final/runs/SA_Cl/01_qe_relax/relax_fixedcell.in": "89bf845acc8ebb9046047c91b57e51a2",
    "A:r1_final/runs/SA_ClO4/01_qe_relax/relax_fixedcell.in": "4e85ee808d96c38137a6388811b6e9ca",
    "A:r1_final/runs/SA_H2PO4/01_qe_relax/relax_fixedcell.in": "094d37b58ced179b4ff681e5c5dc5fea",
    "A:r1_final/runs/SA_H2PO4/02_qe_electronic/bands.in": "cf83fde2fbff3f6a23c3b5417430326c",
    "A:r1_final/runs/SA_H2PO4/02_qe_electronic/nscf_dos.in": "85d15d6d2152c33544e5b75387cc38ef",
    "A:r1_final/runs/SA_H2PO4/02_qe_electronic/nscf_kopt.in": "396116a0e009ea51b536ec5412a10114",
    "A:r1_final/runs/SA_H2PO4/02_qe_electronic/projwfc.in": "42b37b7ef795bcc0fae8e995348fe6a9",
    "A:r1_final/runs/SA_H2PO4/02_qe_electronic/scf.in": "f035de1d2af4aa598d1e13961eb9f315",
    "A:r1_final/runs/SA_H2PO4/04_phonons/ph_gamma.in": "19a8f677f8e002247f13d086b2953f09",
    "A:r1_final/runs/SA_H2PO4/04_phonons/scf_ph.in": "ca7b33f8ea5044aae56591e96f62bbc3",
    "A:r1_final/runs/SA_NO3/01_qe_relax/relax_fixedcell.in": "fa95c1c90f8f20300242e138f126076d",
    "A:r1_final/runs/SA_SO4/01_qe_relax/relax_fixedcell.in": "35a86c02d48123e9852a925e3d41d528",
    "A:r1_final/runs/SA_SO4/02_qe_electronic/bands.in": "d770a06c4852d8c3a9f9dbe9b751f832",
    "A:r1_final/runs/SA_SO4/02_qe_electronic/nscf_dos.in": "5756c512fd090ed50cd7c7c30ca644af",
    "A:r1_final/runs/SA_SO4/02_qe_electronic/nscf_kopt.in": "ddb48552c0c3a36be1df01965c50602a",
    "A:r1_final/runs/SA_SO4/02_qe_electronic/projwfc.in": "80a771c43d3860fbdafe7f2e34dac89b",
    "A:r1_final/runs/SA_SO4/02_qe_electronic/scf.in": "6ce1a0bf57d3e09e303d900919a25ba2",
    "A:r3_final/runs/SA_Cl/02_qe_electronic/bands.in": "ae2e63a931d65586253ce506cbe31804",
    "A:rit-final-20261114/r3-final-20261115/data/runs/SA_H2PO4/03_abinit_optics/gs.abi": "77f05e7e7e49cad2b3d62a1fbbfb6120",
    "A:rit-final-20261114/r3-final-20261115/data/runs/SA_H2PO4/03_abinit_optics/nscf_fullbz.abi": "eaf7fe806de962ee18b0225a6ab6cbf6",
    "A:rit-final-20261114/r3-final-20261115/data/runs/SA_H2PO4/03_abinit_optics/nscf_fullbz.abo": "3f644ac1573125e475d5dc0c75c086a8",
    "A:rit-final-20261114/r3-final-20261115/data/runs/SA_H2PO4/03_abinit_optics/nscf_fullbzo_GSR.nc": "6fcb9cffb06749d977b58b96b6b0cf8a",
    "A:rit-hpc/runs/SA_ClO4/b5_ownhw_20261124/04_phonons_b5/collect/ph_collect.in": "41b207b92ea7a80a1ee9a4f357caca1d",
    "A:rit-hpc/runs/SA_NO3/b5_ownhw_20261124/04_phonons_b5/collect/ph_collect.in": "1138738552e99a8267dba6fb7b0ee9f5",
    "A:rit-hpc/runs/q2_SA_Cl/lanes/dfpt_efield_x_hse/SA_Cl/05_abinit_dfpt_eps/efield_x_hse.abi": "2d9b803131b0efc5dff34fba859df6fe",
    "A:rit-hpc/runs/q2_SA_Cl/lanes/dfpt_efield_x_hse/SA_Cl/05_abinit_dfpt_eps/efield_x_hse.abo": "be6ae6a2507ef1d67b9d761b64d9d512",
    "A:rit-hpc/runs/q2_SA_SO4/lanes/dfpt_efield_x_hse/SA_SO4/05_abinit_dfpt_eps/efield_x_hse.abi": "73cccb82b933a818b4a82f67aa7495f3",
    "A:rit-hpc/runs/q2_SA_SO4/lanes/dfpt_efield_x_hse/SA_SO4/05_abinit_dfpt_eps/efield_x_hse.abo": "432c489a3312c7725cb10f6e1d2b2f06",
    "A:skdt/s1/ar1083/SA_NO3/production_ar1083/optic_hse.in": "f8e13d8f82a2e7763af8d82fb0398a1d",
    "A:skdt/s1/ar1083/SA_NO3/production_ar1083/optic_hse_0001_0001-linopt.out": "5c9dad76aca238ba53c8789884693547",
    "A:skdt/s1/predelete_20261124/runs/ar1083/evk/SA_NO3/MD5SUMS.archive": "de39186f472c53612900ad32701f1212",
    "A:skdt/s2/runs/SA_ClO4/05_abinit_dfpt_eps_nc/efield_x_hse.abi": "c3841fb195747928b635d5b345e72789",
    "A:skdt/s2/runs/SA_ClO4/05_abinit_dfpt_eps_nc/efield_x_hse.abo": "49814cff64f44720efa2854d31489284",
    "A:skdt/s2/runs/SA_H2PO4/05_abinit_dfpt_eps_nc/efield_x_hse.abi": "e5a8e479cc50ae7ef589a32297e90838",
    "A:skdt/s2/runs/SA_H2PO4/05_abinit_dfpt_eps_nc/efield_x_hse.abo": "e3d1a5fc8c1f0e161e513867be688844",
    "A:skdt/s2/runs/SA_NO3/05_abinit_dfpt_eps_nc/efield_x_hse.abi": "1e1f0cb4a9823d98afc787397a436491",
    "A:skdt/s2/runs/SA_NO3/05_abinit_dfpt_eps_nc/efield_x_hse.abo": "20461145059141c69b674ef1206611c5",
    "A:skdt/s4/hold_20261120/runs/conv/nb22/SA_ClO4/03_abinit_optics/gs.abi": "d996f2803883e610ce693fa801a19532",
    "A:skdt/s4/runs/conv/nb22/SA_ClO4/03_abinit_optics_A4/03_abinit_optics/nscf_fullbz.abi": "c9475a390274fec1606a7957c2e9708f",
    "A:skdt/s4/runs/conv/nb22/SA_ClO4/03_abinit_optics_A4/03_abinit_optics/nscf_fullbz.abo": "de205094b003deec2fc50991baa09cb1",
    "A:skdt/s4/runs/conv/nb22/SA_ClO4/03_abinit_optics_A4/03_abinit_optics/nscf_fullbzo_GSR.nc": "1e7e90a71d29fb03af0906fa007ba8f8",
    "A:skdt/s4/runs/conv/nb22/SA_ClO4/03_abinit_optics_D2/03_abinit_optics/run_meta_a2.txt": "2a87d6c66311fbbf076438a2df0758f0",
    "A:skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg112_lin22.in": "7ba67b85a864e830a18f1af7612e2abd",
    "A:skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg123_lin11.in": "551d466eeb5812f82fbe3f9c2f8295b2",
    "A:skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg123_lin11_0001_0001-linopt.out": "8187f3eed86bbabbc504295fce1b7de9",
    "A:skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg211_lin33.in": "a5d22e8e075a98162346447e1ae9f541",
    "A:skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg213_lin12.in": "d4b80294651fbad08cd5d8a6249bda00",
    "A:skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg222_lin23.in": "e3d3a120b67be1582295e3f78c1032bd",
    "A:skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg233_lin13.in": "5e7b58ae88e6c9d9cb2cf4897cf35ffb",
    "A:skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg312.in": "8534b0708d99396344a6ec296a39009e",
    "A:skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg323.in": "9b3cbb91d408d059c974aec6a705c3ce",
    "A:skdt2/s3/runs/SA_NO3/03_abinit_optics/gs.abi": "99af1775167546bbe72a35507aedbc78",
    "A:skdt2/s3/runs/SA_NO3/03_abinit_optics/nscf_fullbz.abi": "bddcb3ef83e496e31a286748f0d1a41b",
    "A:skdt2/s3/runs/SA_NO3/03_abinit_optics/nscf_fullbz.abo": "cd365456a5ca4ae042310f2785a05cf6",
    "A:skdt2/s3/runs/SA_NO3/03_abinit_optics/nscf_fullbzo_GSR.nc": "1b2a73841c6e1ac12e11cb9d8b270b9b",
    "A:skdt2/s3/runs/conv/nb6/SA_Cl/03_abinit_optics/gs.abi": "1a455a19b71f979f3fcf6d6ec4995910",
    "A:skdt2/s3/runs/conv/nb6/SA_Cl/03_abinit_optics/nscf_ibz.abi": "ec13b3ffe23edbd17f6b7499b78c7dca",
    "A:skdt2/s3/runs/conv/nb6/SA_Cl/03_abinit_optics/nscf_ibz.abo": "7eea25a508f4b21377069371582f6029",
    "A:skdt2/s3/runs/conv/nb6/SA_Cl/03_abinit_optics/nscf_ibzo_GSR.nc": "a515d53e9aa9da74fa1ab9f83211844f",
    "A:skdt2/s5/runs/KDP_a_Fdd2/05_abinit_dfpt_eps_nc/efield_x_hse.abi": "d8858ddbbc64f1e2d85e76ebd2107d86",
    "A:skdt2/s5/runs/KDP_a_Fdd2/05_abinit_dfpt_eps_nc/efield_x_hse.abo": "11f16882d29e02ecc7b358af307db646",
    "A:skdt2/s5/runs/KDP_b_ice/04_phonons_rescue_20261120/collect/ph_collect.in": "9c33fc7a88a7e16cb0b29cefb5d5c4b8",
    "A:skdt2/s5/runs/KDP_b_ice/05_abinit_dfpt_eps_nc/efield_x_hse.abi": "7b561ad7aa6535bd588bd8411937bf64",
    "A:skdt2/s5/runs/KDP_b_ice/05_abinit_dfpt_eps_nc/efield_x_hse.abo": "d630d73b3a42533109152d360029e160",
    "A:skdt2/s5/runs/KDP_c_midH/05_abinit_dfpt_eps_nc/efield_x_hse.abi": "804ad40edc32849bb2317c383f2eb481",
    "A:skdt2/s5/runs/KDP_c_midH/05_abinit_dfpt_eps_nc/efield_x_hse.abo": "abbea480db0d1f69734d2a8aa4887cac",
    "A:skdt3/s6/q3_SA_NO3/runs/dfpt/main/dfpt/q3_k554.abi": "4cd3b0299941d25ab80fc1f7f2c8f8f4",
    "A:skdt3/s6/q3_SA_NO3/runs/dfpt/main/dfpt/q3_k554.abo": "f37cb8943e1bafb2f5b5b50bad515280",
    "A:skdt3/s6/q3_SA_NO3/runs/ipa/SA_NO3/03_abinit_optics/nscf_ibz.abi": "652e9568c042806870d0ead386adb507",
    "A:skdt3/s6/q3_SA_NO3/runs/ipa/SA_NO3/03_abinit_optics/optic_ipa_nbs924_g1e-10.in": "88ed8cf3d6fca9e697871b09ee725258",
    "A:skdt3/s6/runs/conv/nb6/SA_SO4/03_abinit_optics_final/gs.abi": "5c918425c3f9ae8f7c390279830b5464",
    "A:skdt3/s6/runs/conv/nb6/SA_SO4/03_abinit_optics_final/nscf_ibz.abi": "a18b555b8f17321ecc57f070f9370493",
    "A:skdt3/s6/runs/conv/nb6/SA_SO4/03_abinit_optics_final/nscf_ibz.abo": "78a6a581e572e97b1a7f6ddf66f35f91",
    "A:skdt3/s6/runs/conv/nb6/SA_SO4/03_abinit_optics_final/nscf_ibzo_GSR.nc": "43a1eefdd9cbdcbbcc60fef637558332",
    "A:skdt3/s7/runs/SA_H2PO4/04_phonons_b5_final/collect/ph_collect.in": "6597f3e6120b960c0044573d59fe5be6",
    "A:v1_final/runs/KDP_a_Fdd2/03_abinit_optics/gs.abi": "e651195c2c98b1999441763bc6ada0df",
    "A:v1_final/runs/KDP_a_Fdd2/03_abinit_optics/nscf_fullbz.abi": "661d68b96f1b4a6ae27b50a7321e0f9a",
    "A:v1_final/runs/KDP_a_Fdd2/03_abinit_optics/nscf_fullbz.abo": "6f6de747c2a4a6a08c7706138c6d672a",
    "A:v1_final/runs/KDP_a_Fdd2/03_abinit_optics/nscf_fullbzo_GSR.nc": "15c0bbc242c1290113d02b7e59dc315d",
    "A:v1_final/runs/KDP_c_midH/03_abinit_optics/gs.abi": "d3c65a728f5b4aab192fb546770f74f7",
    "A:v1_final/runs/KDP_c_midH/03_abinit_optics/nscf_fullbz.abi": "3babbe1799a26f0f442b636a7af6488c",
    "A:v1_final/runs/KDP_c_midH/03_abinit_optics/nscf_fullbz.abo": "6b4365445a00d399167c4e879d515a12",
    "A:v1_final/runs/KDP_c_midH/03_abinit_optics/nscf_fullbzo_GSR.nc": "44a4420a484a0c6607a3399202edd12d",
    "A:v1_final/runs/SA_Cl/02_qe_electronic/nscf_dos.in": "591e2ab88ad7fa0be810540f746cee50",
    "A:v1_final/runs/SA_Cl/02_qe_electronic/nscf_kopt.in": "c343e7cec7b3d5fbae2fcebd12e68651",
    "A:v1_final/runs/SA_Cl/02_qe_electronic/projwfc.in": "0a78da450c43ef5a2d2ffcd8be5e905f",
    "A:v1_final/runs/SA_Cl/02_qe_electronic/scf.in": "bb66984d7415c258e3d0854554dcf6f8",
    "A:v1_final/runs/SA_ClO4/02_qe_electronic/bands.in": "2e2d0aeb46b85c34345ce89055d7836b",
    "A:v1_final/runs/SA_ClO4/02_qe_electronic/nscf_dos.in": "422e45bb3ed60e32dc19208f11ef3619",
    "A:v1_final/runs/SA_ClO4/02_qe_electronic/nscf_kopt.in": "c0fa7c3ce7ffdf74d27b29bdea155429",
    "A:v1_final/runs/SA_ClO4/02_qe_electronic/projwfc.in": "0c6cd706fbb18a51cae185bcdb16a823",
    "A:v1_final/runs/SA_ClO4/02_qe_electronic/scf.in": "3cba1bf60f8cc48694f34aa8919c466f",
    "A:v1_final/runs/SA_NO3/02_qe_electronic/bands.in": "b1b6dd09bbbe0f680838ca3d43e8ae68",
    "A:v1_final/runs/SA_NO3/02_qe_electronic/nscf_dos.in": "f508c59c3f932a70a2d6208a2bc09bcc",
    "A:v1_final/runs/SA_NO3/02_qe_electronic/nscf_kopt.in": "71044117ef9314aebe28239e85efbc6e",
    "A:v1_final/runs/SA_NO3/02_qe_electronic/projwfc.in": "9e57105dd9b3ddf2dd911fa1635ce0be",
    "A:v1_final/runs/SA_NO3/02_qe_electronic/scf.in": "bbca46b33e92f1e53a633585dbb6a984",
    "A:v1_runs/KDP_b_ice/02_qe_electronic/bands.in": "944db0fa03ff11421253a1bf0724407f",
    "A:v1_runs/KDP_b_ice/02_qe_electronic/nscf_dos.in": "86580a8f0fdc7ce990718617866aacc3",
    "A:v1_runs/KDP_b_ice/02_qe_electronic/nscf_kopt.in": "c8717da6e7048d01d2709d2253c14270",
    "A:v1_runs/KDP_b_ice/02_qe_electronic/projwfc.in": "b02974602aacafa7b652289b54309909",
    "A:v1_runs/KDP_b_ice/02_qe_electronic/scf.in": "81119579b71c57e0fdcd3d527dd6b3de",
    "A:v1_runs/KDP_c_midH/01_qe_relax/relax_fixedcell.in": "c223915b57966d4c23f4dbdf97deddcd",
    "A:v1_runs/KDP_c_midH/02_qe_electronic/bands.in": "e0c0580b309fee4c02d54a24cb784caf",
    "A:v1_runs/KDP_c_midH/02_qe_electronic/nscf_dos.in": "ecca5643d47c1941f19e3958db0cd463",
    "A:v1_runs/KDP_c_midH/02_qe_electronic/nscf_kopt.in": "2f5ac902887bb2709703463e51565715",
    "A:v1_runs/KDP_c_midH/02_qe_electronic/projwfc.in": "049eb5450e7215901916eae742dace1a",
    "A:v1_runs/KDP_c_midH/02_qe_electronic/scf.in": "5982a6a262740c1a2d75a72500d9bc45",
    "R:results/stage1/KDP_a_Fdd2/relax_fixedcell.out": "a1355eefa587be52e2cca4e0c3722f5c",
    "R:results/stage1/KDP_b_ice/relax_fixedcell.out": "5d299f952fbc83108a816f635a6d2ecf",
    "R:results/stage1/KDP_c_midH/relax_fixedcell.out": "d6f86e1f67689cd3f0bba1b8e941e4bf",
    "R:results/stage1/SA_Cl/relax_fixedcell.out": "ba8fe6ad0b46280a4be52fb716b7e845",
    "R:results/stage1/SA_ClO4/relax_fixedcell.out": "d88d65da6f8533f81f751f27c0f37274",
    "R:results/stage1/SA_H2PO4/relax_fixedcell.out": "1e45efc90714212d590ca2f01a9a420b",
    "R:results/stage1/SA_NO3/relax_fixedcell.out": "2ce0cff276a153c9cc63716217b55c57",
    "R:results/stage1/SA_SO4/relax_fixedcell.out": "9533fb95ba8398690195044e3db3a035",
    "R:results/stage2/KDP_a_Fdd2/bands.out": "d169755f683f4b12c72c78e3a23044f6",
    "R:results/stage2/KDP_a_Fdd2/nscf_dos.out": "1ce2fdf5e982f5e4766b5428374491ac",
    "R:results/stage2/KDP_a_Fdd2/nscf_kopt.out": "f359b955e56e545d1b27cc68597b01e4",
    "R:results/stage2/KDP_a_Fdd2/scf.out": "e8ae4a0db610fa87417c5dd017f841f4",
    "R:results/stage2/KDP_a_Fdd2/scissor_nc.json": "fd09be471d14c40694825f5cc6cbb575",
    "R:results/stage2/KDP_b_ice/bands.out": "7ebeb37d66d30d60ad9bec762a0cc735",
    "R:results/stage2/KDP_b_ice/nscf_dos.out": "4f26c58c8c0d019a7c91b286f3a077be",
    "R:results/stage2/KDP_b_ice/nscf_kopt.out": "7b47598fa5f567876c3817d6fcae4212",
    "R:results/stage2/KDP_b_ice/scf.out": "588e6c84627b461cee5c8f5d4bf2cd4a",
    "R:results/stage2/KDP_b_ice/scissor_nc.json": "0fc2dfa514e319fda4f547cd10e5a660",
    "R:results/stage2/KDP_c_midH/bands.out": "1dd2b4c60d3cea2d432b9de7a3c19605",
    "R:results/stage2/KDP_c_midH/nscf_dos.out": "2f32089d8d947711a490f0a221eb6902",
    "R:results/stage2/KDP_c_midH/nscf_kopt.out": "a1815de2de69fb22a5860c848d96a79b",
    "R:results/stage2/KDP_c_midH/scf.out": "df1c303b09b840f7273c84ffc5e9c3a0",
    "R:results/stage2/KDP_c_midH/scissor_nc.json": "e8d126893743a54c08623c52a86f1684",
    "R:results/stage2/SA_Cl/bands.out": "b89ee342c2cfd9881940608e323f7665",
    "R:results/stage2/SA_Cl/nscf_dos.out": "7218b7e1045434b81a0be987bd54616a",
    "R:results/stage2/SA_Cl/nscf_kopt.out": "e7eafa769355f6daffd4ad9ba4c570ec",
    "R:results/stage2/SA_Cl/scf.out": "82572708c4182c69075d52f5140bc77e",
    "R:results/stage2/SA_Cl/scissor_nc.json": "904da1899081cf62ec8bbc34b6fb1a71",
    "R:results/stage2/SA_ClO4/bands.out": "bde114a86082952e89f5d7c7913ab551",
    "R:results/stage2/SA_ClO4/nscf_dos.out": "037f1e987a6f8885aae118ffd3d86c2d",
    "R:results/stage2/SA_ClO4/nscf_kopt.out": "2116369521e2de7a7b737fee0b5162c8",
    "R:results/stage2/SA_ClO4/scf.out": "f48050b3285eb411f805e8d44d9bef3c",
    "R:results/stage2/SA_ClO4/scissor_nc.json": "27801a01c0757b71f125b9cb8bd5cafd",
    "R:results/stage2/SA_H2PO4/bands.out": "efcfe203d37658e67c3029a226cd92ed",
    "R:results/stage2/SA_H2PO4/nscf_dos.out": "26004204b6b33cd4f6a815cc22fdf0db",
    "R:results/stage2/SA_H2PO4/nscf_kopt.out": "a74f6c90a7a0428a7d82f68862c348c0",
    "R:results/stage2/SA_H2PO4/scf.out": "1d36ca52779d99ce9cbac473dac7c84f",
    "R:results/stage2/SA_H2PO4/scissor_nc.json": "ae4f010a8c3393f0edb85c002a13fd66",
    "R:results/stage2/SA_NO3/bands.out": "ea9e1321cf895d07c252bf77f8c89530",
    "R:results/stage2/SA_NO3/nscf_dos.out": "e6d441d6e702d2b1fadc95afac08b697",
    "R:results/stage2/SA_NO3/nscf_kopt.out": "7380a3ad17ab686bb30a53839288152f",
    "R:results/stage2/SA_NO3/scf.out": "5246be3fcc7bc640cebb296b74f55912",
    "R:results/stage2/SA_NO3/scissor_nc.json": "50481a5951658ffa7f858c3721b72183",
    "R:results/stage2/SA_SO4/bands.out": "c4e97b10f7ee6bc9bf5c9e547d82cd65",
    "R:results/stage2/SA_SO4/nscf_dos.out": "5ebe437d6c7c1aa07cf44c5d3c3f5aee",
    "R:results/stage2/SA_SO4/nscf_kopt.out": "ddf814688ba2454ba25cbeafc2570dbb",
    "R:results/stage2/SA_SO4/scf.out": "b01cbcc0b72723ec3a0f16f71e8b63c2",
    "R:results/stage2/SA_SO4/scissor_nc.json": "d768d38b395616427d1b14c0365dffc0",
    "R:results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse.in": "e8c226df6c48101da4424c1c05b8483f",
    "R:results/stage3/KDP_b_ice/production_ar1083/optic_hse_lin11.in": "601dce9bb29733c8eb39f2e020378693",
    "R:results/stage3/KDP_b_ice/production_ar1083/optic_hse_lin12.in": "cd8005450fc25a3b5916e44ab4381a50",
    "R:results/stage3/KDP_b_ice/production_ar1083/optic_hse_lin13.in": "0b704d4bb6751a265c02a1f0509461fe",
    "R:results/stage3/KDP_b_ice/production_ar1083/optic_hse_lin22.in": "ab461007bc281827bf229049302124cf",
    "R:results/stage3/KDP_b_ice/production_ar1083/optic_hse_lin23.in": "c8c8d4a53145643af778cbadeafd6eaa",
    "R:results/stage3/KDP_b_ice/production_ar1083/optic_hse_lin33.in": "79978acb23312dad2f85f03c170351a7",
    "R:results/stage3/KDP_b_ice/production_ar1083/optic_hse_shg123.in": "7eca323f943c7ec94a0c354bea99d8bd",
    "R:results/stage3/KDP_b_ice/production_ar1083/optic_hse_shg213.in": "fbbcc4dd50e7313eca3c470f386fee1a",
    "R:results/stage3/KDP_b_ice/production_ar1083/optic_hse_shg312.in": "172915db3e1a049f6d4a0674c2527936",
    "R:results/stage3/KDP_c_midH/production_ar1083/optic_hse.in": "32975cf599ed409167b8bb7b05820aab",
    "R:results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_shg112_lin22.in": "7ba67b85a864e830a18f1af7612e2abd",
    "R:results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_shg123_lin11.in": "551d466eeb5812f82fbe3f9c2f8295b2",
    "R:results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_shg211_lin33.in": "a5d22e8e075a98162346447e1ae9f541",
    "R:results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_shg213_lin12.in": "d4b80294651fbad08cd5d8a6249bda00",
    "R:results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_shg222_lin23.in": "e3d3a120b67be1582295e3f78c1032bd",
    "R:results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_shg233_lin13.in": "5e7b58ae88e6c9d9cb2cf4897cf35ffb",
    "R:results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_shg312.in": "8534b0708d99396344a6ec296a39009e",
    "R:results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_shg323.in": "9b3cbb91d408d059c974aec6a705c3ce",
    "R:results/stage3/SA_H2PO4/production_ar1083/optic_hse.in": "cb6ed3f57024b058b729b0879dc5d93a",
    "R:results/stage3/SA_NO3/production_ar1083/optic_hse.in": "f8e13d8f82a2e7763af8d82fb0398a1d",
    "R:stage_a/nb22/SA_ClO4/03_abinit_optics/gs.abi": "d996f2803883e610ce693fa801a19532",
    "R:stage_a/nb22/SA_ClO4/03_abinit_optics/nscf_fullbz.abi": "c9475a390274fec1606a7957c2e9708f",
    "R:stage_v4/nb6/SA_Cl/03_abinit_optics/gs.abi": "1a455a19b71f979f3fcf6d6ec4995910",
    "R:stage_v4/nb6/SA_Cl/03_abinit_optics/nscf_ibz.abi": "ec13b3ffe23edbd17f6b7499b78c7dca",
    "R:stage_v4/nb6/SA_SO4/03_abinit_optics/gs.abi": "5c918425c3f9ae8f7c390279830b5464",
    "R:stage_v4/nb6/SA_SO4/03_abinit_optics/nscf_ibz.abi": "a18b555b8f17321ecc57f070f9370493",
    "R:systems/KDP_a_Fdd2/01_qe_relax/relax_fixedcell.in": "6ef8aa645f6fe2d602b47b8ab0ddf739",
    "R:systems/KDP_a_Fdd2/02_qe_electronic/bands.in": "263720a386c1e101ea814d2105e0ddcd",
    "R:systems/KDP_a_Fdd2/02_qe_electronic/nscf_dos.in": "2fc6bbad56d95918e05e2627e0f7a9e5",
    "R:systems/KDP_a_Fdd2/02_qe_electronic/nscf_kopt.in": "be2b4701226b75378172ba7bb93c30aa",
    "R:systems/KDP_a_Fdd2/02_qe_electronic/projwfc.in": "0f6614441f802a6323feea3254c5a764",
    "R:systems/KDP_a_Fdd2/02_qe_electronic/scf.in": "dbcf4e68015b829ffab34f0a9be15afb",
    "R:systems/KDP_a_Fdd2/03_abinit_optics/gs.abi": "e651195c2c98b1999441763bc6ada0df",
    "R:systems/KDP_a_Fdd2/03_abinit_optics/nscf_fullbz.abi": "661d68b96f1b4a6ae27b50a7321e0f9a",
    "R:systems/KDP_a_Fdd2/04_phonons/ph_gamma.in": "ab1323d595f0105c8ca8761f285cffe3",
    "R:systems/KDP_a_Fdd2/04_phonons/scf_ph.in": "ba9a0c46fd91834aa3717ae478648192",
    "R:systems/KDP_a_Fdd2/05_abinit_dfpt_eps/efield_x_hse.abi": "d8858ddbbc64f1e2d85e76ebd2107d86",
    "R:systems/KDP_a_Fdd2/05_abinit_dfpt_eps/efield_y_hse.abi": "9e0fbfdcd2d275663592243d32f98dac",
    "R:systems/KDP_a_Fdd2/05_abinit_dfpt_eps/efield_z_hse.abi": "d79ea9b4ef0852c73d9b0dce80429d87",
    "R:systems/KDP_a_Fdd2/05_abinit_dfpt_eps/nscf_half.abi": "6f9986d4a7c3cdd61ef9244ff21e5591",
    "R:systems/KDP_b_ice/01_qe_relax/relax_fixedcell.in": "dccf47b16eba766b9a7436837509128a",
    "R:systems/KDP_b_ice/02_qe_electronic/bands.in": "944db0fa03ff11421253a1bf0724407f",
    "R:systems/KDP_b_ice/02_qe_electronic/nscf_dos.in": "86580a8f0fdc7ce990718617866aacc3",
    "R:systems/KDP_b_ice/02_qe_electronic/nscf_kopt.in": "c8717da6e7048d01d2709d2253c14270",
    "R:systems/KDP_b_ice/02_qe_electronic/projwfc.in": "b02974602aacafa7b652289b54309909",
    "R:systems/KDP_b_ice/02_qe_electronic/scf.in": "81119579b71c57e0fdcd3d527dd6b3de",
    "R:systems/KDP_b_ice/03_abinit_optics/gs.abi": "b0fbf73f69f9b974e8f721e80a790fb8",
    "R:systems/KDP_b_ice/03_abinit_optics/nscf_fullbz.abi": "99782fa061d1e27c63ae3775f5afafd6",
    "R:systems/KDP_b_ice/04_phonons/ph_gamma.in": "c126f4faa64da68b7963c706cd752d52",
    "R:systems/KDP_b_ice/04_phonons/scf_ph.in": "a48c0fe667c204193b13a5328642a974",
    "R:systems/KDP_b_ice/05_abinit_dfpt_eps/efield_x_hse.abi": "7b561ad7aa6535bd588bd8411937bf64",
    "R:systems/KDP_b_ice/05_abinit_dfpt_eps/efield_y_hse.abi": "968166d161f1f29c3fe708e80c0ee91f",
    "R:systems/KDP_b_ice/05_abinit_dfpt_eps/efield_z_hse.abi": "a5f0fd449d9d9c14d46a667526f8a44b",
    "R:systems/KDP_b_ice/05_abinit_dfpt_eps/nscf_half.abi": "a4bd55387a194632f0b7b4a8329cd609",
    "R:systems/KDP_c_midH/01_qe_relax/relax_fixedcell.in": "c223915b57966d4c23f4dbdf97deddcd",
    "R:systems/KDP_c_midH/02_qe_electronic/bands.in": "e0c0580b309fee4c02d54a24cb784caf",
    "R:systems/KDP_c_midH/02_qe_electronic/nscf_dos.in": "ecca5643d47c1941f19e3958db0cd463",
    "R:systems/KDP_c_midH/02_qe_electronic/nscf_kopt.in": "2f5ac902887bb2709703463e51565715",
    "R:systems/KDP_c_midH/02_qe_electronic/projwfc.in": "049eb5450e7215901916eae742dace1a",
    "R:systems/KDP_c_midH/02_qe_electronic/scf.in": "5982a6a262740c1a2d75a72500d9bc45",
    "R:systems/KDP_c_midH/03_abinit_optics/gs.abi": "d3c65a728f5b4aab192fb546770f74f7",
    "R:systems/KDP_c_midH/03_abinit_optics/nscf_fullbz.abi": "3babbe1799a26f0f442b636a7af6488c",
    "R:systems/KDP_c_midH/04_phonons/ph_gamma.in": "2f22417e69079765927012a98d254255",
    "R:systems/KDP_c_midH/04_phonons/scf_ph.in": "b697fc2d593344d2eb81bf4a7ddc5bc4",
    "R:systems/KDP_c_midH/05_abinit_dfpt_eps/efield_x_hse.abi": "804ad40edc32849bb2317c383f2eb481",
    "R:systems/KDP_c_midH/05_abinit_dfpt_eps/efield_y_hse.abi": "9cd53c398d247040bc3c1f601e7c48f5",
    "R:systems/KDP_c_midH/05_abinit_dfpt_eps/efield_z_hse.abi": "74587fe6af9f3d7c75ce36d174399359",
    "R:systems/KDP_c_midH/05_abinit_dfpt_eps/nscf_half.abi": "c13cf2f3b3c587bc2bd85cd5b9b936b5",
    "R:systems/SA_Cl/01_qe_relax/relax_fixedcell.in": "89bf845acc8ebb9046047c91b57e51a2",
    "R:systems/SA_Cl/02_qe_electronic/bands.in": "ae2e63a931d65586253ce506cbe31804",
    "R:systems/SA_Cl/02_qe_electronic/nscf_dos.in": "591e2ab88ad7fa0be810540f746cee50",
    "R:systems/SA_Cl/02_qe_electronic/nscf_kopt.in": "c343e7cec7b3d5fbae2fcebd12e68651",
    "R:systems/SA_Cl/02_qe_electronic/projwfc.in": "0a78da450c43ef5a2d2ffcd8be5e905f",
    "R:systems/SA_Cl/02_qe_electronic/scf.in": "bb66984d7415c258e3d0854554dcf6f8",
    "R:systems/SA_Cl/05_abinit_dfpt_eps/efield_x_hse.abi": "2d9b803131b0efc5dff34fba859df6fe",
    "R:systems/SA_Cl/05_abinit_dfpt_eps/efield_y_hse.abi": "54aee5af58af9642ef8429e9f001cf00",
    "R:systems/SA_Cl/05_abinit_dfpt_eps/efield_z_hse.abi": "8a98464b96e47d5edf8e214250631742",
    "R:systems/SA_Cl/05_abinit_dfpt_eps/nscf_half.abi": "d62f9e7f5d5bf189fa1c2a453752820c",
    "R:systems/SA_ClO4/01_qe_relax/relax_fixedcell.in": "4e85ee808d96c38137a6388811b6e9ca",
    "R:systems/SA_ClO4/02_qe_electronic/bands.in": "2e2d0aeb46b85c34345ce89055d7836b",
    "R:systems/SA_ClO4/02_qe_electronic/nscf_dos.in": "422e45bb3ed60e32dc19208f11ef3619",
    "R:systems/SA_ClO4/02_qe_electronic/nscf_kopt.in": "c0fa7c3ce7ffdf74d27b29bdea155429",
    "R:systems/SA_ClO4/02_qe_electronic/projwfc.in": "0c6cd706fbb18a51cae185bcdb16a823",
    "R:systems/SA_ClO4/02_qe_electronic/scf.in": "3cba1bf60f8cc48694f34aa8919c466f",
    "R:systems/SA_ClO4/04_phonons/ph_gamma.in": "17706955cc2de9defc25ce406ca167d6",
    "R:systems/SA_ClO4/04_phonons/scf_ph.in": "abef2d7d0124732047594ef08ceef600",
    "R:systems/SA_ClO4/05_abinit_dfpt_eps/efield_x_hse.abi": "c3841fb195747928b635d5b345e72789",
    "R:systems/SA_ClO4/05_abinit_dfpt_eps/efield_y_hse.abi": "4f82a679844344eed8527093f99e7c97",
    "R:systems/SA_ClO4/05_abinit_dfpt_eps/efield_z_hse.abi": "9303da25c3dd7188e09819312d47b87c",
    "R:systems/SA_ClO4/05_abinit_dfpt_eps/nscf_half.abi": "2ca5c8b7e5280d42af6f0b5e7abdbc07",
    "R:systems/SA_H2PO4/01_qe_relax/relax_fixedcell.in": "094d37b58ced179b4ff681e5c5dc5fea",
    "R:systems/SA_H2PO4/02_qe_electronic/bands.in": "cf83fde2fbff3f6a23c3b5417430326c",
    "R:systems/SA_H2PO4/02_qe_electronic/nscf_dos.in": "85d15d6d2152c33544e5b75387cc38ef",
    "R:systems/SA_H2PO4/02_qe_electronic/nscf_kopt.in": "396116a0e009ea51b536ec5412a10114",
    "R:systems/SA_H2PO4/02_qe_electronic/projwfc.in": "42b37b7ef795bcc0fae8e995348fe6a9",
    "R:systems/SA_H2PO4/02_qe_electronic/scf.in": "f035de1d2af4aa598d1e13961eb9f315",
    "R:systems/SA_H2PO4/03_abinit_optics/gs.abi": "77f05e7e7e49cad2b3d62a1fbbfb6120",
    "R:systems/SA_H2PO4/03_abinit_optics/nscf_fullbz.abi": "eaf7fe806de962ee18b0225a6ab6cbf6",
    "R:systems/SA_H2PO4/04_phonons/ph_gamma.in": "19a8f677f8e002247f13d086b2953f09",
    "R:systems/SA_H2PO4/04_phonons/scf_ph.in": "ca7b33f8ea5044aae56591e96f62bbc3",
    "R:systems/SA_H2PO4/05_abinit_dfpt_eps/efield_x_hse.abi": "e5a8e479cc50ae7ef589a32297e90838",
    "R:systems/SA_H2PO4/05_abinit_dfpt_eps/efield_y_hse.abi": "c64c357f111be9ed3bbf34ef853e745a",
    "R:systems/SA_H2PO4/05_abinit_dfpt_eps/efield_z_hse.abi": "c2c1b8646e767c8c3ba05d8e4f329cd6",
    "R:systems/SA_H2PO4/05_abinit_dfpt_eps/nscf_half.abi": "416b749649b6d1a84cb6b3fbd1837ffa",
    "R:systems/SA_NO3/01_qe_relax/relax_fixedcell.in": "fa95c1c90f8f20300242e138f126076d",
    "R:systems/SA_NO3/02_qe_electronic/bands.in": "b1b6dd09bbbe0f680838ca3d43e8ae68",
    "R:systems/SA_NO3/02_qe_electronic/nscf_dos.in": "f508c59c3f932a70a2d6208a2bc09bcc",
    "R:systems/SA_NO3/02_qe_electronic/nscf_kopt.in": "71044117ef9314aebe28239e85efbc6e",
    "R:systems/SA_NO3/02_qe_electronic/projwfc.in": "9e57105dd9b3ddf2dd911fa1635ce0be",
    "R:systems/SA_NO3/02_qe_electronic/scf.in": "bbca46b33e92f1e53a633585dbb6a984",
    "R:systems/SA_NO3/03_abinit_optics/gs.abi": "99af1775167546bbe72a35507aedbc78",
    "R:systems/SA_NO3/03_abinit_optics/nscf_fullbz.abi": "bddcb3ef83e496e31a286748f0d1a41b",
    "R:systems/SA_NO3/04_phonons/ph_gamma.in": "aedbe3406d5e7fb4e9f8bb56b1e0c710",
    "R:systems/SA_NO3/04_phonons/scf_ph.in": "1ca12bbe79d829fca5c75ed32231b527",
    "R:systems/SA_NO3/05_abinit_dfpt_eps/efield_x_hse.abi": "1e1f0cb4a9823d98afc787397a436491",
    "R:systems/SA_NO3/05_abinit_dfpt_eps/efield_y_hse.abi": "4e3043687b35176146dce91f4550b670",
    "R:systems/SA_NO3/05_abinit_dfpt_eps/efield_z_hse.abi": "2368c8c9d768ff6a973de3c098154a9f",
    "R:systems/SA_NO3/05_abinit_dfpt_eps/nscf_half.abi": "6f5c9a4439247af42a4f17d734cc8ccb",
    "R:systems/SA_SO4/01_qe_relax/relax_fixedcell.in": "35a86c02d48123e9852a925e3d41d528",
    "R:systems/SA_SO4/02_qe_electronic/bands.in": "d770a06c4852d8c3a9f9dbe9b751f832",
    "R:systems/SA_SO4/02_qe_electronic/nscf_dos.in": "5756c512fd090ed50cd7c7c30ca644af",
    "R:systems/SA_SO4/02_qe_electronic/nscf_kopt.in": "ddb48552c0c3a36be1df01965c50602a",
    "R:systems/SA_SO4/02_qe_electronic/projwfc.in": "80a771c43d3860fbdafe7f2e34dac89b",
    "R:systems/SA_SO4/02_qe_electronic/scf.in": "6ce1a0bf57d3e09e303d900919a25ba2",
    "R:systems/SA_SO4/05_abinit_dfpt_eps/efield_x_hse.abi": "73cccb82b933a818b4a82f67aa7495f3",
    "R:systems/SA_SO4/05_abinit_dfpt_eps/efield_y_hse.abi": "65c38921a0475883caaad2db3d2dcb0d",
    "R:systems/SA_SO4/05_abinit_dfpt_eps/efield_z_hse.abi": "b1772dc7f88c4fe12c496fc30fc4bc41",
    "R:systems/SA_SO4/05_abinit_dfpt_eps/nscf_half.abi": "39f9acfe64837e6133a01c7fc9377209",
    "R:validation/hse_nc_crosscheck/KDP_a_Fdd2/hse_nc_e90.in": "82369876a09d2b33393b851331b57fa4",
    "R:validation/hse_nc_crosscheck/KDP_a_Fdd2/hse_nc_e90.out": "4a3339dfd70b955c4503122201625f5b",
    "R:validation/hse_nc_crosscheck/KDP_b_ice/hse_nc_e90.in": "b091f0d0fe3d0f54213e9ed7e0814890",
    "R:validation/hse_nc_crosscheck/KDP_b_ice/hse_nc_e90.out": "7b779d641b5baee79dd246481f2c1811",
    "R:validation/hse_nc_crosscheck/KDP_c_midH/hse_nc_e90.in": "708cd34825098398ccb394c300f6497f",
    "R:validation/hse_nc_crosscheck/KDP_c_midH/hse_nc_e90.out": "03a0bada0dd5fc0c7ea8cccde7bbfa88",
    "R:validation/hse_nc_crosscheck/SA_Cl/hse_nc_e90.in": "05c6193e15f9df970f3f56bd7ad9b71e",
    "R:validation/hse_nc_crosscheck/SA_Cl/hse_nc_e90.restart.in": "da74aa2f75e1ba32c74194d93f2d6010",
    "R:validation/hse_nc_crosscheck/SA_Cl/hse_nc_e90.seg0-3.out": "48cf85b47eb291f9217c127b367d5cc3",
    "R:validation/hse_nc_crosscheck/SA_ClO4/hse_nc_e90.in": "9254648403a6612bc6de95b453bf8f54",
    "R:validation/hse_nc_crosscheck/SA_ClO4/hse_nc_e90.out": "428380a077bc8ec3caa5b164cfaafb3d",
    "R:validation/hse_nc_crosscheck/SA_H2PO4/hse_nc_e90.in": "df4d0d791876f8ea2475c5b9a47c736c",
    "R:validation/hse_nc_crosscheck/SA_H2PO4/hse_nc_e90.out": "456e7e0559a75324a52bc89afbd608eb",
    "R:validation/hse_nc_crosscheck/SA_NO3/hse_nc_e90.in": "c448f5a735c613057b788ba7c2f274b3",
    "R:validation/hse_nc_crosscheck/SA_NO3/hse_nc_e90.out": "64dd95d58ec8d7609665e526946243d6",
    "R:validation/hse_nc_crosscheck/SA_SO4/hse_nc_e90.in": "81db6c17c0a0d9081c6002b8d9d0fcbd",
    "R:validation/hse_nc_crosscheck/SA_SO4/hse_nc_e90.restart.in": "7e2d984ea2d9d7564369c13d067221f3",
    "R:validation/hse_nc_crosscheck/SA_SO4/hse_nc_e90.seg0-5.out": "8c2b942277707d92fd0bff6ee1ac1374",
    "R:validation/lf_chi2_pilot/inputs_q3_SA_NO3/ipa/SA_NO3/03_abinit_optics/nscf_ibz.abi": "652e9568c042806870d0ead386adb507",
    "R:validation/lf_chi2_pilot/inputs_q3_SA_NO3/ipa/SA_NO3/03_abinit_optics/optic_ipa_nbs924_g1e-10.in": "88ed8cf3d6fca9e697871b09ee725258",
    "R:validation/lf_chi2_pilot/inputs_q3_SA_NO3/q3_k554.abi": "4cd3b0299941d25ab80fc1f7f2c8f8f4",
    "R:validation/lf_chi2_pilot/inputs_step1/ipa_nscf_ibz.abi": "486e8defa415f4f018c3434a4a01b377",
    "R:validation/lf_chi2_pilot/inputs_step1/optic_ipa_nbs440.in": "a0fd541c6a9845d0f094cd6ec1e2aac9",
    "R:validation/lf_chi2_pilot/inputs_step1/step1_k6.abi": "2ee174268b0e23cb5e58f8aac6f349d7",
    "R:validation/v4/SA_Cl/msi_reruns_20261126/inputs/optic_hse.in": "ae5a9d079ce5510647c09daad064efd8",
    "R:validation/v4/SA_SO4/msi_reruns_20261129/inputs/optic_hse.in": "e1f4c1dad2d48c89bace86e32336945b",
    # added 3 Dec 2026 with the fixes after VERIFY.md (relax criteria formula, route steps, DDK-step versions)
    "R:scripts/make_inputs.py": "777e0ba9bc2f10621ecf82207c49e9f7",
    "R:systems/KDP_a_Fdd2/03_abinit_optics/nscf_ibz.abi": "06fe42c650dffd808e0575195fa778f4",
    "R:systems/KDP_b_ice/03_abinit_optics/nscf_ibz.abi": "c82be2bb562f8b2b57942a00e99177f0",
    "R:systems/KDP_c_midH/03_abinit_optics/nscf_ibz.abi": "1d6fa6d11251daf74a6c691775f55dcc",
    "R:systems/SA_NO3/03_abinit_optics/nscf_ibz.abi": "6d63d6764e9715a170704686a5ff099d",
    "R:systems/SA_H2PO4/03_abinit_optics/nscf_ibz.abi": "373b6b94fe618b88de8586f8b36ce483",
    "R:stage_a/nb22/SA_ClO4/03_abinit_optics/nscf_ibz.abi": "ce321b99d619c271e84a719517cd7741",
    "A:v1_final/runs/KDP_a_Fdd2/03_abinit_optics/nscf_ibz.abi": "06fe42c650dffd808e0575195fa778f4",
    "A:r1_final/runs/KDP_b_ice/03_abinit_optics/nscf_ibz.abi": "c82be2bb562f8b2b57942a00e99177f0",
    "A:v1_final/runs/KDP_c_midH/03_abinit_optics/nscf_ibz.abi": "1d6fa6d11251daf74a6c691775f55dcc",
    "A:skdt2/s3/runs/SA_NO3/03_abinit_optics/nscf_ibz.abi": "6d63d6764e9715a170704686a5ff099d",
    "A:rit-final-20261114/r3-final-20261115/data/runs/SA_H2PO4/03_abinit_optics/nscf_ibz.abi": "373b6b94fe618b88de8586f8b36ce483",
    "A:skdt/s4/hold_20261120/runs/conv/nb22/SA_ClO4/03_abinit_optics/nscf_ibz.abi": "ce321b99d619c271e84a719517cd7741",
    "A:v1_final/runs/KDP_a_Fdd2/03_abinit_optics/ddk_x.abo": "5e2f51904e6ba3548f9c3d7fbc049b2d",
    "A:v1_final/runs/KDP_a_Fdd2/03_abinit_optics/ddk_y.abo": "78bfbbfa5dc23dbcc59aab6d63fae1f7",
    "A:v1_final/runs/KDP_a_Fdd2/03_abinit_optics/ddk_z.abo": "abfde4fb1b725c59f60c39d9e096569d",
    "A:r1_final/runs/KDP_b_ice/03_abinit_optics/ddk_x.abo": "764a89bbff559790f81136374307ede0",
    "A:r1_final/runs/KDP_b_ice/03_abinit_optics/ddk_y.abo": "342360e956ef956810d38132a3bcac0c",
    "A:r1_final/runs/KDP_b_ice/03_abinit_optics/ddk_z.abo": "8da6e1745413671ff7bba2972826e50a",
    "A:v1_final/runs/KDP_c_midH/03_abinit_optics/ddk_x.abo": "976cc371ba47ea136f529a554441abb3",
    "A:v1_final/runs/KDP_c_midH/03_abinit_optics/ddk_y.abo": "5f3485abb4932d3a3dad8f7e68aa324e",
    "A:v1_final/runs/KDP_c_midH/03_abinit_optics/ddk_z.abo": "29cd096662041425bf3ee4faf93c8797",
    "A:skdt2/s3/runs/SA_NO3/03_abinit_optics/ddk_x.abo": "3650df36b8fe3440d730edc5020d2cfc",
    "A:skdt2/s3/runs/SA_NO3/03_abinit_optics/ddk_y.abo": "bce660438dd4b87c73b06a241c87aeaa",
    "A:skdt2/s3/runs/SA_NO3/03_abinit_optics/ddk_z.abo": "691f0a31bb627b3d013b6000e6eda3c8",
    "A:rit-final-20261114/r3-final-20261115/data/runs/SA_H2PO4/03_abinit_optics/ddk_x.abo": "451afaf5fbb62d7c083039c422ddae78",
    "A:rit-final-20261114/r3-final-20261115/data/runs/SA_H2PO4/03_abinit_optics/ddk_y.abo": "6f1a570d271885a7fe8112e593ef560d",
    "A:rit-final-20261114/r3-final-20261115/data/runs/SA_H2PO4/03_abinit_optics/ddk_z.abo": "e619300d70c129af8d56986033b55573",
    "A:skdt/s4/runs/conv/nb22/SA_ClO4/03_abinit_optics_D2/03_abinit_optics/a2.abi": "76e9b4f954de7e5da900aa2cd92539f5",
    "A:skdt/s4/runs/conv/nb22/SA_ClO4/03_abinit_optics_D2/03_abinit_optics/a2.abo": "c8f667b0d49230b0ee0f62ff36c6e780",
}


def stop(msg):
    sys.stderr.write("make_input_rows: " + msg + "\n")
    sys.exit(1)


def md5b(b):
    return hashlib.md5(b).hexdigest()


class Files:
    """Reads files by key 'R:path' / 'A:path', checking each against its pin once."""

    def __init__(self, root, archive, pins=True):
        self.root, self.archive, self.pins, self.cache, self.used = root, archive, pins, {}, []

    def abspath(self, key):
        kind, path = key.split(":", 1)
        return os.path.join(self.root if kind == "R" else self.archive, path)

    def raw(self, key):
        if key not in self.cache:
            try:
                b = open(self.abspath(key), "rb").read()
            except OSError as e:
                stop(f"cannot read {key}: {e}")
            m = md5b(b)
            if self.pins:
                if key not in PINS:
                    stop(f"no pinned md5 for {key}")
                if PINS[key] != m:
                    stop(f"{key}: md5 {m} != pinned {PINS[key]}")
            self.cache[key] = (b, m)
            self.used.append(key)
        return self.cache[key][0]

    def text(self, key):
        return self.raw(key).decode("utf-8", "replace")

    def md5(self, key):
        self.raw(key)
        return self.cache[key][1]


def disp(key):
    kind, path = key.split(":", 1)
    return path if kind == "R" else f"{ARCH_ABS}/{path}"


# ---------------------------------------------------------------------------------------------------------------
# parsers
# ---------------------------------------------------------------------------------------------------------------
def qe_var(text, name):
    vals = re.findall(r"(?im)^\s*" + re.escape(name) + r"\s*=\s*([^,\n!]+)", text)
    if len(vals) != 1:
        stop(f"QE variable {name}: {len(vals)} matches")
    return vals[0].strip().strip("'\"")


def qe_kpoints(text):
    lines = text.splitlines()
    for i, ln in enumerate(lines):
        m = re.match(r"\s*K_POINTS\s*[{(]?\s*([A-Za-z_]+)", ln)
        if m:
            opt = m.group(1).lower()
            if opt == "gamma":
                return ("gamma", None, None)
            nxt = lines[i + 1].split()
            if opt == "automatic":
                if len(nxt) != 6:
                    stop("K_POINTS automatic line has not 6 numbers")
                return ("automatic", nxt[:3], nxt[3:])
            if opt == "crystal_b":
                return ("crystal_b", int(nxt[0]), [lines[i + 2 + j].split() for j in range(int(nxt[0]))])
            stop(f"K_POINTS {opt} not handled")
    stop("no K_POINTS card")


def qe_opt(text, name):
    """QE namelist variable that may be absent: its value, or None (stops on more than one match)."""
    vals = re.findall(r"(?im)^\s*" + re.escape(name) + r"\s*=\s*([^,\n!]+)", text)
    if len(vals) > 1:
        stop(f"QE variable {name}: {len(vals)} matches")
    return vals[0].strip().strip("'\"") if vals else None


def qe_klist(text, nk):
    """First block of a pw.x output's k list: nk entries 'k(    i) = (  x  y  z), wk =  w' (cartesian, 2pi/alat).
    Returns ([(x, y, z) floats], [wk floats])."""
    m = re.findall(r"(?m)^\s+k\(\s*(\d+)\) = \(\s*(\S+)\s+(\S+)\s+(\S+)\), wk =\s+(\S+)", text)
    if len(m) < nk or [int(x[0]) for x in m[:nk]] != list(range(1, nk + 1)):
        stop("pw.x output: k list not found")
    return [tuple(float(v) for v in x[1:4]) for x in m[:nk]], [float(x[4]) for x in m[:nk]]


def exx_kq_list(text):
    """The (k+q)-points block that pw.x prints after 'EXX: setup a grid of N q-points' (first occurrence):
    [(x, y, z) floats] of the k+q points (cartesian, 2pi/alat)."""
    lines = text.splitlines()
    for i, ln in enumerate(lines):
        if ln.strip() == "(k+q)-points:":
            out = []
            for nxt in lines[i + 1:]:
                f = nxt.split()
                if len(f) != 5:
                    break
                out.append(tuple(float(v) for v in f[:3]))
            return out
    stop("pw.x output: no (k+q)-points block")


def qe_out(text, pattern, cast=str, allsame=True):
    vals = re.findall(pattern, text)
    if not vals:
        stop(f"QE output: no match for {pattern!r}")
    if allsame and len(set(vals)) != 1:
        stop(f"QE output: {pattern!r} differs between segments: {sorted(set(vals))}")
    return cast(vals[0])


def abi_var(text, name):
    """ABINIT input: 'name value(s)  # comment' at line start (exact name)."""
    vals = re.findall(r"(?m)^[ \t]*" + re.escape(name) + r"[ \t]+([^#\n]+)", text)
    if len(vals) != 1:
        stop(f"ABINIT variable {name}: {len(vals)} matches")
    return vals[0].split()


def abo_var(text, name, default=None):
    """ABINIT output (-outvars echo): first '   name  value(s)' line; ABINIT omits variables at their default value,
    so a default may be given (e.g. kptopt 1)."""
    m = re.search(r"(?m)^\s+" + re.escape(name) + r"\s+(\S.*?)\s*$", text)
    if not m:
        if default is not None:
            return default.split()
        stop(f"ABINIT output: no {name}")
    return m.group(1).split()


def abo_version(text):
    m = re.search(r"(?m)^\.Version (\S+) of ABINIT", text)
    if not m:
        stop("ABINIT output: no version line")
    return m.group(1)


def optic_var(text, name):
    vals = re.findall(r"(?m)^\s*" + re.escape(name) + r"\s*=\s*([^,\n]+)", text)
    if len(vals) != 1:
        stop(f"optic variable {name}: {len(vals)} matches")
    return vals[0].strip()


def linopt_grid(text):
    """(number of points, first energy eV, last energy eV) of the first data block of an optic linopt file."""
    e = []
    started = False
    for ln in text.splitlines():
        s = ln.strip()
        if s.startswith("#") or not s:
            if started:
                break
            continue
        started = True
        e.append(float(s.split()[0]))
    return len(e), e[0], e[-1]


def linopt_points(text):
    """Number of frequency points of the first data block of an optic linopt file."""
    n, started = 0, False
    for ln in text.splitlines():
        s = ln.strip()
        if s.startswith("#"):
            if started:
                break
            continue
        if not s:
            if started:
                break
            continue
        started = True
        float(s.split()[0])
        n += 1
    return n


def same(vals, what):
    keys = [tuple(v) if isinstance(v, list) else v for v in vals]
    if not keys or len(set(keys)) != 1:
        stop(f"{what}: values differ: {vals}")
    return vals[0]


def ffloat(s):
    return float(s.replace("d", "e").replace("D", "e"))


# ---------------------------------------------------------------------------------------------------------------
# summary.csv
# ---------------------------------------------------------------------------------------------------------------
def summary(root):
    raw = open(os.path.join(root, SUMMARY), "rb").read()
    lines = raw.splitlines(keepends=True)
    if len(lines) < SUMMARY_LINES or md5b(b"".join(lines[:SUMMARY_LINES])) != SUMMARY_MD5:
        stop(f"{SUMMARY}: first {SUMMARY_LINES} lines do not have md5 {SUMMARY_MD5}")
    recs = []
    for i, ln in enumerate(lines, start=1):
        r = next(csv.reader([ln.decode("utf-8")]))
        recs.append((i, r))
    if recs[0][1] != HEADER:
        stop("summary.csv header differs")
    return recs


def refs_text(recs, stage, system):
    by = {i: r for i, r in recs}
    out = []
    systems = SYSTEMS if system == "all" else [system]
    for s in systems:
        for (ln, q) in REFS[stage].get(s, []):
            r = by.get(ln)
            if r is None or len(r) < 2 or r[0] != s or r[1] != q:
                stop(f"reference L{ln} is not ({s}, {q}): {r[:2] if r else None}")
            out.append(f"L{ln}" if system != "all" else f"{s} L{ln}")
    return ", ".join(out)


# ---------------------------------------------------------------------------------------------------------------
# row construction
# ---------------------------------------------------------------------------------------------------------------
class Rows:
    def __init__(self, F, recs):
        self.F, self.recs, self.rows, self.map, self.flags = F, recs, [], [], {}

    def src(self, pairs):
        """pairs: list of (key, origin-or-None)."""
        parts = []
        for key, origin in pairs:
            m8 = self.F.md5(key)[:8]
            parts.append(f"{disp(key)} (md5 {m8}; {origin})" if origin else f"{disp(key)} (md5 {m8})")
        return "; ".join(parts)

    def add(self, system, quantity, value, unit, lot, sources, note, stage, files, parsed):
        self.rows.append(dict(system=system, quantity=quantity, value=str(value), unit=unit, level_of_theory=lot,
                              source_file=self.src(sources), note=note, stage=stage))
        self.map.append(dict(system=system, quantity=quantity, value=str(value), unit=unit, stage=stage,
                             files={k: self.F.md5(k) for k in files}, parsed=parsed))


def eqcopy(F, rkey, akey):
    """Repo copy must equal the archived run copy; returns the origin text."""
    if F.md5(rkey) != F.md5(akey):
        stop(f"{rkey} differs from the archived run copy {akey}")
    return f"= archived run input {disp(akey)}"


def build_rows(F, recs, gen_md5, chk_md5):
    R = Rows(F, recs)
    tail = (f"INPUT SETTING (S2 track 'inputs': method-parameter row so that Methods and SI Table S2 print only rows; "
            f"the setting as written in the input of record, no new compute); generator {REL}/{F_GEN} (md5 {gen_md5[:8]}) "
            f"on piserver, independent check {REL}/{F_CHK} (md5 {chk_md5[:8]}); selection and file list: {REL}/{F_README}")

    # ---------------- (a)/(b) QE PBE (SSSP US/PAW) stages ----------------
    relax, scf, nd, kopt, bands, proj, sph, phg = {}, {}, {}, {}, {}, {}, {}, {}
    for s in SYSTEMS:
        relax[s] = (f"R:systems/{s}/01_qe_relax/relax_fixedcell.in", f"A:{RELAX_A[s]}/01_qe_relax/relax_fixedcell.in")
        scf[s] = (f"R:systems/{s}/02_qe_electronic/scf.in", f"A:{ELEC_A[s]}/02_qe_electronic/scf.in")
        nd[s] = (f"R:systems/{s}/02_qe_electronic/nscf_dos.in", f"A:{ELEC_A[s]}/02_qe_electronic/nscf_dos.in")
        kopt[s] = (f"R:systems/{s}/02_qe_electronic/nscf_kopt.in", f"A:{ELEC_A[s]}/02_qe_electronic/nscf_kopt.in")
        bands[s] = (f"R:systems/{s}/02_qe_electronic/bands.in", f"A:{BANDS_A[s]}/02_qe_electronic/bands.in")
        proj[s] = (f"R:systems/{s}/02_qe_electronic/projwfc.in", f"A:{ELEC_A[s]}/02_qe_electronic/projwfc.in")
        if s in PHON:
            sph[s] = (f"R:systems/{s}/04_phonons/scf_ph.in", f"A:{PH_A[s]}/scf_ph.in")
            phg[s] = (f"R:systems/{s}/04_phonons/ph_gamma.in", f"A:{PH_A[s]}/ph_gamma.in")
    outs = {s: {"relax": f"R:results/stage1/{s}/relax_fixedcell.out", "scf": f"R:results/stage2/{s}/scf.out",
                "nscf_dos": f"R:results/stage2/{s}/nscf_dos.out", "nscf_kopt": f"R:results/stage2/{s}/nscf_kopt.out",
                "bands": f"R:results/stage2/{s}/bands.out"} for s in SYSTEMS}
    origin = {}
    for d in (relax, scf, nd, kopt, bands, proj, sph, phg):
        for s, (rk, ak) in d.items():
            origin[rk] = eqcopy(F, rk, ak)

    # every US/PAW PBE input: the same cutoffs; each output echoes them and its PWSCF version
    pbe_inputs = [d[s][0] for d in (relax, scf, nd, kopt, bands, sph) for s in SYSTEMS if s in d]
    ecw = same([qe_var(F.text(k), "ecutwfc") for k in pbe_inputs], "ecutwfc (PBE inputs)")
    ecr = same([qe_var(F.text(k), "ecutrho") for k in pbe_inputs], "ecutrho (PBE inputs)")
    vers = []
    for s in SYSTEMS:
        for st, k in outs[s].items():
            t = F.text(k)
            if qe_out(t, r"kinetic-energy cutoff\s+=\s+([\d.]+)\s+Ry", float) != float(ecw):
                stop(f"{k}: ecutwfc echo differs")
            if qe_out(t, r"charge density cutoff\s+=\s+([\d.]+)\s+Ry", float) != float(ecr):
                stop(f"{k}: ecutrho echo differs")
            vers.append(qe_out(t, r"Program PWSCF v\.(\S+)"))
    qever = same(vers, "PWSCF version (PBE outputs)")
    dft = same([(qe_var(F.text(k), "vdw_corr"), qe_var(F.text(k), "dftd3_version"), qe_var(F.text(k), "dftd3_threebody"))
                for k in pbe_inputs], "D3 settings")
    if dft != ("dft-d3", "4", ".false."):
        stop(f"unexpected D3 settings {dft}")
    lot_pbe = (f"QE {qever} pw.x (PWSCF v.{qever}, as printed in every output), PBE+D3(BJ) (vdw_corr 'dft-d3', "
               f"dftd3_version 4, dftd3_threebody .false.), SSSP 1.3.0 efficiency PBE US/PAW pseudopotentials "
               f"(vm/README.md 2.3); geometry of record = fixed-cell PBE+D3(BJ) relaxation at the X-ray cell")
    allrel = [relax[s][0] for s in SYSTEMS]
    for qname, val, what in (("input_qe_pbe_ecutwfc", ecw, "plane-wave kinetic-energy cutoff"),
                             ("input_qe_pbe_ecutrho", ecr, "charge-density cutoff")):
        R.add("all", qname, val, "Ry", lot_pbe + "; stages: fixed-cell relax, SCF, DOS NSCF, k_opt NSCF, band path, "
              "ph.x SCF", [(k, origin[k]) for k in allrel],
              f"{what} of every QE US/PAW PBE run: relax_fixedcell.in, scf.in, nscf_dos.in, nscf_kopt.in, bands.in "
              f"(8 systems) and scf_ph.in ({len(PHON)} systems with Gamma phonons); all {len(pbe_inputs)} inputs give "
              f"{val} and all {len(SYSTEMS) * 5} outputs echo {float(val):.4f} Ry (file list and md5 in README); "
              f"source_file lists the relax inputs only; used by the geometry rows ({refs_text(recs, 'relax', 'all')}) "
              f"and the PBE band-edge rows ({refs_text(recs, 'edges', 'all')}); " + tail,
              "qe_pbe", pbe_inputs + [outs[s][st] for s in SYSTEMS for st in outs[s]], {"value": val})
    fct = same([qe_var(F.text(relax[s][0]), "forc_conv_thr") for s in SYSTEMS], "forc_conv_thr")
    calc = same([qe_var(F.text(relax[s][0]), "calculation") for s in SYSTEMS], "calculation")
    if calc != "relax":
        stop("relax inputs are not calculation='relax'")
    # BFGS stopping criteria as the relax outputs print them: '(criteria: energy <  1.6E-05 Ry, force <  1.0E-04 Ry/Bohr)'
    crit = {}
    for s in SYSTEMS:
        c_ = re.findall(r"\(criteria: energy <\s+(\S+) Ry, force <\s+(\S+) Ry/Bohr\)", F.text(outs[s]["relax"]))
        if len(c_) != 1:
            stop(f"{s}: relax output has {len(c_)} BFGS criteria lines")
        crit[s] = c_[0]
        if crit[s][1] != f"{ffloat(fct):.1E}":
            stop(f"{s}: relax output force criterion {crit[s][1]} != forc_conv_thr {fct}")
    R.add("all", "input_qe_relax_forc_conv_thr", fct, "Ry/bohr", lot_pbe + "; calculation 'relax' (fixed cell, BFGS)",
          [(relax[s][0], origin[relax[s][0]]) for s in SYSTEMS],
          f"force convergence threshold of the fixed-cell relaxation (all 8 relax_fixedcell.in; every relax output "
          f"prints 'force < {crit[SYSTEMS[0]][1]} Ry/Bohr' in its BFGS criteria line); the energy threshold is the rows "
          f"input_qe_relax_etot_conv_thr (per system) and input_qe_relax_etot_conv_thr_per_atom (all); no pressure "
          f"threshold applies (fixed cell); used by {refs_text(recs, 'relax', 'all')}; " + tail,
          "relax", allrel + [outs[s]["relax"] for s in SYSTEMS], {"forc_conv_thr": fct})
    # etot_conv_thr: written per system as 1.0e-6 Ry x nat by the input generator (scripts/make_inputs.py:
    # 'etot = 1e-5 * nat / 10', passed as etot_conv_thr=etot with forc_conv_thr=1e-4)
    mk = "R:scripts/make_inputs.py"
    mt = F.text(mk)
    if len(re.findall(r"(?m)^\s+etot = 1e-5 \* nat / 10\s*$", mt)) != 1 or \
            len(re.findall(r"etot_conv_thr=etot, forc_conv_thr=1e-4\)", mt)) < 1:
        stop("scripts/make_inputs.py does not set etot = 1e-5 * nat / 10 with forc_conv_thr=1e-4")
    if ffloat(fct) != 1e-4:
        stop("forc_conv_thr is not the make_inputs.py value 1e-4")
    perat = {}
    for s in SYSTEMS:
        t_rel, t_out = F.text(relax[s][0]), F.text(outs[s]["relax"])
        et, nat = qe_var(t_rel, "etot_conv_thr"), int(qe_var(t_rel, "nat"))
        if qe_out(t_out, r"number of atoms/cell\s+=\s+(\d+)", int) != nat:
            stop(f"{s}: relax output nat differs from the input")
        if crit[s][0] != f"{ffloat(et):.1E}":
            stop(f"{s}: relax output energy criterion {crit[s][0]} != etot_conv_thr {et}")
        perat[s] = ffloat(et) / nat
        if abs(perat[s] - 1e-5 / 10) > 1e-15:
            stop(f"{s}: etot_conv_thr / nat = {perat[s]!r} is not 1e-5 / 10")
        R.add(s, "input_qe_relax_etot_conv_thr", et, "Ry", lot_pbe + "; calculation 'relax' (fixed cell, BFGS)",
              [(relax[s][0], origin[relax[s][0]]), (outs[s]["relax"], None)],
              f"total-energy convergence threshold between BFGS steps of the fixed-cell relaxation, as written in "
              f"relax_fixedcell.in; = 1.0e-6 Ry x nat with nat {nat} (the input's nat, echoed 'number of atoms/cell' in "
              f"relax_fixedcell.out; per-atom row input_qe_relax_etot_conv_thr_per_atom); the output prints it as "
              f"'(criteria: energy < {crit[s][0]} Ry, force < {crit[s][1]} Ry/Bohr)'; used by the geometry rows "
              f"({refs_text(recs, 'relax', s)}); " + tail,
              "relax", [relax[s][0], outs[s]["relax"]], {"etot_conv_thr": et, "nat": nat})
    pv = same([f"{perat[s]:.1e}" for s in SYSTEMS], "etot_conv_thr per atom")
    R.add("all", "input_qe_relax_etot_conv_thr_per_atom", pv, "Ry",
          lot_pbe + "; calculation 'relax' (fixed cell, BFGS)",
          [(relax[s][0], origin[relax[s][0]]) for s in SYSTEMS] + [(mk, "input generator of record")],
          f"energy convergence threshold of the fixed-cell relaxation per atom: etot_conv_thr / nat (rows "
          f"input_qe_relax_etot_conv_thr and the nat of each relax_fixedcell.in) = {pv} Ry for all 8 systems (the 8 "
          f"ratios agree within 1e-15 Ry; one division of the values as written, rounded once); the input generator "
          f"scripts/make_inputs.py writes etot_conv_thr = 1e-5 * nat / 10 (checked in the script); used by "
          f"{refs_text(recs, 'relax', 'all')}; " + tail,
          "relax", allrel + [outs[s]["relax"] for s in SYSTEMS] + [mk], {"per_atom": {s: perat[s] for s in SYSTEMS}})

    for s in SYSTEMS:
        t_rel, t_scf = F.text(relax[s][0]), F.text(scf[s][0])
        kr, ks = qe_kpoints(t_rel), qe_kpoints(t_scf)
        files = [relax[s][0], scf[s][0]]
        kk = [kr, ks]
        if s in sph:
            kk.append(qe_kpoints(F.text(sph[s][0])))
            files.append(sph[s][0])
        if any(k[0] != "automatic" for k in kk) or len({(tuple(k[1]), tuple(k[2])) for k in kk}) != 1:
            stop(f"{s}: relax / scf / scf_ph k meshes differ: {kk}")
        nks = [qe_out(F.text(outs[s]["relax"]), r"number of k points=\s+(\d+)", int),
               qe_out(F.text(outs[s]["scf"]), r"number of k points=\s+(\d+)", int)]
        nk = same(nks, f"{s} relax/scf nk")
        val = "x".join(kr[1])
        stages = "fixed-cell relax, electronic SCF" + (", ph.x SCF (scf_ph.in)" if s in sph else "")
        # the 'irreducible k' wording needs symmetry: no nosym in the relax / SCF / DOS / k_opt inputs (checked);
        # the ph.x SCF of some systems sets nosym (stated)
        for k_ in (relax[s][0], scf[s][0], nd[s][0], kopt[s][0]):
            if qe_opt(F.text(k_), "nosym") is not None:
                stop(f"{k_}: sets nosym")
        phnos = s in sph and qe_opt(F.text(sph[s][0]), "nosym") == ".true."
        if s in sph and not phnos and qe_opt(F.text(sph[s][0]), "nosym") is not None:
            stop(f"{s}: scf_ph.in nosym is neither absent nor .true.")
        R.flags.setdefault("ph_nosym", {})[s] = phnos
        R.add(s, "input_qe_scf_kmesh", val, "-", lot_pbe + f"; K_POINTS automatic {' '.join(kr[1] + kr[2])} in {stages}",
              [(k, origin[k]) for k in files],
              f"Monkhorst-Pack mesh of the self-consistent QE PBE runs ({stages}), shift {' '.join(kr[2])} "
              f"(Gamma-centred); {nk} irreducible k (relax_fixedcell.out and scf.out; neither input sets nosym)"
              + ("; scf_ph.in sets nosym .true., so the ph.x SCF uses this mesh without crystal symmetry"
                 if phnos else "") + "; used by the geometry rows "
              f"({refs_text(recs, 'relax', s)}), the band-edge rows ({refs_text(recs, 'edges', s)})"
              + (f" and the Gamma-phonon rows ({refs_text(recs, 'phonon', s)})" if s in sph else "") + "; " + tail,
              "qe_scf", files + [outs[s]["relax"], outs[s]["scf"]], {"kmesh": kr[1], "shift": kr[2], "nk": nk})
    for s in SYSTEMS:
        k = qe_kpoints(F.text(nd[s][0]))
        occ = qe_var(F.text(nd[s][0]), "occupations")
        nk = qe_out(F.text(outs[s]["nscf_dos"]), r"number of k points=\s+(\d+)", int)
        if k[0] != "automatic" or occ != "tetrahedra":
            stop(f"{s}: nscf_dos is not an automatic mesh with tetrahedra")
        bylr = {i: r for i, r in recs}
        for ln, _q in REFS["pdos"][s]:
            if k[2] != ["0", "0", "0"] or f"k {'x'.join(k[1])} Gamma-centred ({nk} irr. k)" not in bylr[ln][4]:
                stop(f"{s}: L{ln} level_of_theory does not state the DOS NSCF mesh {k[1]} ({nk} irr. k)")
        R.add(s, "input_qe_nscf_dos_kmesh", "x".join(k[1]), "-", lot_pbe + "; DOS NSCF (occupations 'tetrahedra') "
              "and projwfc.x PDOS on it", [(nd[s][0], origin[nd[s][0]])],
              f"Monkhorst-Pack mesh of the DOS/PDOS NSCF run, shift {' '.join(k[2])}; {nk} irreducible k "
              f"(nscf_dos.out); its eigenvalues enter the band-edge search (results/stage2/{s}/band_edges.json) and its "
              f"projections the fragment PDOS (D-12; the fragment-PDOS rows state 'k {'x'.join(k[1])} Gamma-centred "
              f"({nk} irr. k)'); used by {refs_text(recs, 'edges', s)} and the fragment-PDOS rows "
              f"{refs_text(recs, 'pdos', s)}; " + tail,
              "qe_dos", [nd[s][0], outs[s]["nscf_dos"]], {"kmesh": k[1], "shift": k[2], "nk": nk})
    for s in SYSTEMS:
        k = qe_kpoints(F.text(kopt[s][0]))
        nk = qe_out(F.text(outs[s]["nscf_kopt"]), r"number of k points=\s+(\d+)", int)
        ab = abi_var(F.text(f"R:{CHAIN[s]['rdir']}/gs.abi"), "ngkpt")
        if k[0] != "automatic" or k[1] != ab or k[2] != ["0", "0", "0"]:
            stop(f"{s}: k_opt mesh {k} is not the ABINIT optics mesh {ab}")
        R.add(s, "input_qe_nscf_kopt_kmesh", "x".join(k[1]), "-", lot_pbe + "; k_opt NSCF (the ABINIT optics mesh, "
              "for the QE-US vs ABINIT-NC gap comparison of the NC recipe)", [(kopt[s][0], origin[kopt[s][0]])],
              f"mesh of the k_opt NSCF run = the ABINIT optics ngkpt (gs.abi of the chain, checked), shift "
              f"{' '.join(k[2])}; {nk} irreducible k (nscf_kopt.out); enters the band-edge search and the NC-recipe "
              f"correction term E_g^QE-US - E_g^ABINIT on k_opt; used by {refs_text(recs, 'edges', s)}; " + tail,
              "qe_kopt", [kopt[s][0], outs[s]["nscf_kopt"], f"R:{CHAIN[s]['rdir']}/gs.abi"],
              {"kmesh": k[1], "nk": nk})
    for s in SYSTEMS:
        k = qe_kpoints(F.text(bands[s][0]))
        if k[0] != "crystal_b":
            stop(f"{s}: bands.in is not crystal_b")
        nk = qe_out(F.text(outs[s]["bands"]), r"number of k points=\s+(\d+)", int)
        wsum = sum(int(float(v[3])) for v in k[2][:-1]) + 1
        if wsum != nk:
            stop(f"{s}: band-path weights give {wsum} k, bands.out {nk}")
        R.add(s, "input_qe_bands_nkpt", nk, "-", lot_pbe + "; band structure along a crystal_b path (bands.x)",
              [(bands[s][0], origin[bands[s][0]]), (outs[s]["bands"], None)],
              f"number of k points on the band path: {k[1]} vertices (K_POINTS crystal_b in bands.in), {nk} k computed "
              f"(bands.out; = sum of the segment weights + 1); its eigenvalues enter the band-edge search and the band "
              f"figure (D-13); used by {refs_text(recs, 'edges', s)}; " + tail,
              "qe_bands", [bands[s][0], outs[s]["bands"]], {"vertices": k[1], "nk": nk})
    pd = same([qe_var(F.text(proj[s][0]), "degauss") for s in SYSTEMS], "projwfc degauss")
    pe = same([qe_var(F.text(proj[s][0]), "DeltaE") for s in SYSTEMS], "projwfc DeltaE")
    byl = {i: r for i, r in recs}
    for s in SYSTEMS:
        for ln, _q in REFS["pdos"][s]:
            lt = byl[ln][4]
            if f"degauss {pd} Ry" not in lt or f"DeltaE {pe} eV" not in lt:
                stop(f"L{ln}: level_of_theory does not state degauss {pd} Ry and DeltaE {pe} eV")
    for qname, val, unit, what in (("input_qe_projwfc_degauss", pd, "Ry", "Gaussian broadening of the PDOS"),
                                   ("input_qe_projwfc_DeltaE", pe, "eV", "energy step of the PDOS grid")):
        R.add("all", qname, val, unit, lot_pbe + "; projwfc.x on the DOS NSCF (Loewdin projections)",
              [(proj[s][0], origin[proj[s][0]]) for s in SYSTEMS],
              f"{what} (projwfc.in of all 8 systems); the PDOS curves of the fragment-PDOS analysis (D-12, route B) "
              f"use it, and the fragment-PDOS rows state the same value in their level_of_theory; used by the "
              f"fragment-PDOS rows ({refs_text(recs, 'pdos', 'all')}) and their window and route sensitivity rows "
              f"that follow each; " + tail, "qe_projwfc", [proj[s][0] for s in SYSTEMS], {"value": val})

    # ---------------- (b) HSE06 NC route ----------------
    hin, hout = {}, {}
    for s in SYSTEMS:
        sc = json.loads(F.text(f"R:results/stage2/{s}/scissor_nc.json"))
        hout[s] = f"R:validation/hse_nc_crosscheck/{s}/{HSE_OUT[s]}"
        if sc["sources"]["qe_hse_nc"] != hout[s][2:] or sc["sources"]["qe_hse_nc_md5"] != F.md5(hout[s]):
            stop(f"{s}: scissor_nc.json does not cite {hout[s]} with its md5")
        hin[s] = [f"R:validation/hse_nc_crosscheck/{s}/{f}" for f in HSE_IN[s]]
        reads = sorted(set(re.findall(r"Reading input from (\S+)", F.text(hout[s]))))
        if reads != sorted(HSE_IN[s]):
            stop(f"{s}: HSE output reads {reads}, expected {HSE_IN[s]}")
    lot_hse = ("QE 7.5 pw.x HSE06 (input_dft 'hse', exxdiv_treatment 'gygi-baldereschi') with " + PSEUDO_NC +
               " UPF files, the same pseudopotentials as the ABINIT psp8 (validation/hse_nc_crosscheck/PSEUDOS.md); "
               "Delta_HSE^NC = E_g(HSE06) - E_g(PBE) of one run (PBE = its first SCF); the optic and DFPT scissor of record")
    hkeys = [k for s in SYSTEMS for k in hin[s]]
    hv = {}
    for nm in ("ecutwfc", "ecutrho"):
        hv[nm] = same([qe_var(F.text(k), nm) for k in hkeys], f"HSE {nm}")
    for nm, pat in (("ecutwfc", r"kinetic-energy cutoff\s+=\s+([\d.]+)\s+Ry"),
                    ("ecutrho", r"charge density cutoff\s+=\s+([\d.]+)\s+Ry")):
        for s in SYSTEMS:
            if qe_out(F.text(hout[s]), pat, float) != float(hv[nm]):
                stop(f"{s}: HSE output {nm} echo differs")
    for k in hkeys:
        t = F.text(k)
        if qe_var(t, "input_dft") != "hse" or qe_var(t, "exxdiv_treatment") != "gygi-baldereschi":
            stop(f"{k}: not HSE with gygi-baldereschi")
        if re.search(r"(?im)^\s*ecutfock\s*=", t):
            stop(f"{k}: sets ecutfock")
    nqx = same(["x".join(qe_var(F.text(k), f"nqx{i}") for i in (1, 2, 3)) for k in hkeys], "nqx")
    if nqx != "1x1x1":
        stop(f"nqx {nqx}: the q = 0 wording below assumes 1x1x1")
    # EXX q mesh as printed; k counts; symmetry (nosym); for runs with more than one k: the (k+q) list = the k list
    hk = {}
    for s in SYSTEMS:
        t = F.text(hout[s])
        qm = qe_out(t, r"EXX: q-point mesh:\s+(\d+)\s+(\d+)\s+(\d+)", tuple)
        if "x".join(qm) != nqx:
            stop(f"{s}: HSE output EXX q mesh {qm} != nqx {nqx}")
        nk = qe_out(t, r"number of k points=\s+(\d+)", int)
        nos = same([qe_opt(F.text(k), "nosym") for k in hin[s]], f"{s} HSE nosym")
        if nos not in (None, ".true."):
            stop(f"{s}: HSE nosym = {nos}")
        nosym_out = "No symmetry found" in t
        if nosym_out != (nos == ".true."):
            stop(f"{s}: nosym in the input ({nos}) and 'No symmetry found' in the output ({nosym_out}) disagree")
        ops = None if nosym_out else qe_out(t, r"(\d+) Sym\. Ops\.", int)
        d = dict(nk=nk, nosym=nos == ".true.", ops=ops)
        if nk > 1:
            if qe_out(t, r"EXX: setup a grid of\s+(\d+) q-points", int) != nk:
                stop(f"{s}: EXX k+q grid size differs from the k count")
            kc, wk = qe_klist(t, nk)
            if exx_kq_list(t) != kc:
                stop(f"{s}: EXX (k+q) points are not the k points (q = 0 only expected)")
            if abs(sum(wk) - 2.0) > 1e-6:
                stop(f"{s}: k weights do not sum to 2")
            d["wk"] = wk
        elif re.search(r"EXX: setup a grid of", t):
            stop(f"{s}: one k point but an EXX k+q grid line")
        hk[s] = d
    fock = same([qe_out(F.text(hout[s]), r"cutoff for Fock operator\s+=\s+([\d.]+)\s+Ry", float) for s in SYSTEMS],
                "Fock cutoff")
    if fock != float(hv["ecutrho"]):
        stop("Fock cutoff is not ecutrho")
    exx = same([qe_out(F.text(hout[s]), r"EXX-fraction\s+=\s+([\d.]+)") for s in SYSTEMS], "EXX fraction")
    hver = same([qe_out(F.text(hout[s]), r"Program PWSCF v\.(\S+)") for s in SYSTEMS], "HSE PWSCF version")
    if hver != "7.5":
        stop("HSE runs are not QE 7.5")
    hsrc = [(hin[s][0], "run folder of the job, as pulled") for s in SYSTEMS]
    hall = hkeys + [hout[s] for s in SYSTEMS] + [f"R:results/stage2/{s}/scissor_nc.json" for s in SYSTEMS]
    common = (f"every HSE06 NC input of record ({len(hkeys)} files incl. the SA_Cl/SA_SO4 restart inputs; the outputs "
              f"of record are the files results/stage2/<ID>/scissor_nc.json cites with their md5)")
    R.add("all", "input_qe_hse_nc_ecutwfc", hv["ecutwfc"], "Ry", lot_hse, hsrc,
          f"plane-wave cutoff of the NC HSE06 runs: {common}; every output echoes {float(hv['ecutwfc']):.4f} Ry; used by "
          f"{refs_text(recs, 'hse', 'all')}; " + tail, "qe_hse", hall, {"value": hv["ecutwfc"]})
    R.add("all", "input_qe_hse_nc_ecutrho", hv["ecutrho"], "Ry", lot_hse, hsrc,
          f"density cutoff of the NC HSE06 runs (= 4 x ecutwfc, norm-conserving): {common}; every output echoes "
          f"{float(hv['ecutrho']):.4f} Ry; used by {refs_text(recs, 'hse', 'all')}; "
          + tail, "qe_hse", hall, {"value": hv["ecutrho"]})
    R.add("all", "input_qe_hse_nc_ecutfock", f"{fock:g}", "Ry", lot_hse, [(hout[s], None) for s in SYSTEMS],
          f"cutoff of the Fock operator: not set in any input (QE default = ecutrho); every output of record prints "
          f"'cutoff for Fock operator = {fock:.4f} Ry'; used by {refs_text(recs, 'hse', 'all')}; " + tail,
          "qe_hse", hall, {"printed": fock})
    multi = [s for s in SYSTEMS if hk[s]["nk"] > 1]
    bymesh = {}
    for s in multi:
        k_ = qe_kpoints(F.text(hin[s][0]))
        bymesh.setdefault("x".join(k_[1]) if k_[0] == "automatic" else k_[0], []).append(s)
    coarse = " and ".join(f"{' and '.join(v)} (k mesh {m})" for m, v in bymesh.items())
    one = [s for s in SYSTEMS if hk[s]["nk"] == 1]
    R.add("all", "input_qe_hse_nc_nqx", nqx, "-", lot_hse, hsrc,
          f"EXX q-point mesh nqx1 x nqx2 x nqx3 = {nqx}, i.e. q = 0 only: the Fock operator at each k is built from "
          f"the orbitals at that same k, no other k point enters the exchange; every output of record prints 'EXX: "
          f"q-point mesh: 1 1 1'; in the runs with more than one k point ({', '.join(multi)}) the output lists one "
          f"(k+q) point per k point, identical to the k list (checked), and its 'setup a grid of N q-points' line "
          f"counts these k+q points (N = the k count, row input_qe_hse_nc_nkpt); for the runs with one k point "
          f"({', '.join(one)}: Gamma only) the exchange sampling equals the k mesh; for {coarse} the exchange is "
          f"sampled more coarsely than the k mesh (q = 0 only); {common}; used by {refs_text(recs, 'hse', 'all')}; "
          + tail, "qe_hse", hall, {"value": nqx})
    R.add("all", "input_qe_hse_nc_exx_fraction", exx, "-", lot_hse, [(hout[s], None) for s in SYSTEMS],
          f"fraction of exact exchange of HSE06, set by input_dft 'hse' (not written in the inputs); every output of "
          f"record prints 'EXX-fraction = {exx}'; used by {refs_text(recs, 'hse', 'all')}; " + tail,
          "qe_hse", hall, {"printed": exx})
    for s in SYSTEMS:
        ks = [qe_kpoints(F.text(k)) for k in hin[s]]
        if len({(k[0], tuple(k[1] or []), tuple(k[2] or [])) for k in ks}) != 1:
            stop(f"{s}: HSE inputs differ in K_POINTS")
        k = ks[0]
        nk = qe_out(F.text(hout[s]), r"number of k points=\s+(\d+)", int)
        if k[0] == "gamma":
            val, desc = "gamma", "K_POINTS gamma (Gamma point only, Gamma tricks: real wavefunctions)"
        else:
            val = "x".join(k[1])
            desc = f"K_POINTS automatic {' '.join(k[1] + k[2])}" + (" (Gamma point only)" if val == "1x1x1" else "")
        if val in ("gamma", "1x1x1") and nk != 1:
            stop(f"{s}: Gamma-only HSE run with {nk} k")
        if nk != hk[s]["nk"]:
            stop(f"{s}: HSE k count")
        if hk[s]["nosym"]:
            if k[0] != "automatic":
                stop(f"{s}: nosym run without an automatic mesh")
            nfull = 1
            for x in k[1]:
                nfull *= int(x)
            mult = [w * nfull / 2.0 for w in hk[s]["wk"]]
            if any(min(abs(m - 1), abs(m - 2)) > 1e-4 for m in mult) or abs(sum(mult) - nfull) > 1e-3:
                stop(f"{s}: nosym k weights are not a time-reversal reduction of the {val} mesh")
            n1 = sum(1 for m in mult if abs(m - 1) <= 1e-4)
            n2 = nk - n1
            desc += "; nosym .true."
            symtxt = (f"the input sets nosym .true. (the output prints 'No symmetry found'), so these are the {val} "
                      f"mesh points reduced by time reversal only (k and -k: {n1} self-conjugate points and {n2} pairs, "
                      f"from the k weights in the output), not by the crystal symmetry")
            hk[s].update(n1=n1, n2=n2)
        elif nk > 1:
            symtxt = (f"symmetry-irreducible points of the {val} mesh ({hk[s]['ops']} symmetry operations found, as "
                      f"printed)")
        else:
            symtxt = "the Gamma point only"
        R.add(s, "input_qe_hse_nc_kmesh", val, "-", lot_hse + f"; {desc}",
              [(k_, "run folder of the job, as pulled") for k_ in hin[s]],
              f"k mesh of the NC HSE06 run that gives Delta_HSE^NC: {desc}; {nk} k in the output of record "
              f"({disp(hout[s])}, md5 {F.md5(hout[s])[:8]})"
              + (f"; with nosym no crystal symmetry is used (the output prints 'No symmetry found') and the {nk} k are "
                 f"reduced by time reversal only (row input_qe_hse_nc_nkpt)" if hk[s]["nosym"] else "")
              + "; the EXX q mesh is q = 0 only (row input_qe_hse_nc_nqx)"
              + (", which for one k point equals the k mesh; the salts' Delta_HSE is Gamma-only (caveat D-11)"
                 if s in SALTS else (", so the exchange is sampled more coarsely than this k mesh" if nk > 1 else ""))
              + f"; used by {refs_text(recs, 'hse', s)}; " + tail,
              "qe_hse_k", hin[s] + [hout[s]], {"kpoints": [k[0], k[1], k[2]], "nk": nk, "nosym": hk[s]["nosym"]})
        R.add(s, "input_qe_hse_nc_nkpt", nk, "-", lot_hse + f"; {desc}", [(hout[s], None)],
              f"number of k points of the NC HSE06 run, as printed 'number of k points=' in the output of record: "
              f"{symtxt}; the EXX q mesh is q = 0 only (row input_qe_hse_nc_nqx), so the exchange at each k uses the "
              f"orbitals at that k; mesh row input_qe_hse_nc_kmesh; used by {refs_text(recs, 'hse', s)}; "
              + tail, "qe_hse_k", [hout[s]] + hin[s],
              {"nk": nk, "nosym": hk[s]["nosym"], "sym_ops": hk[s]["ops"],
               "tr_split": [hk[s].get("n1"), hk[s].get("n2")]})
        R.flags.setdefault("nosym", {})[s] = hk[s]["nosym"]

    # ---------------- (c) ABINIT GS / NSCF chain ----------------
    ch = {}
    for s in SYSTEMS:
        c = CHAIN[s]
        gs, ns = f"R:{c['rdir']}/gs.abi", f"R:{c['rdir']}/{c['nscf']}.abi"
        gsa, nsa = f"A:{c['gs_a']}/gs.abi", f"A:{c['nscf_a']}/{c['nscf']}.abi"
        abo = f"A:{c['nscf_a']}/{c['nscf']}.abo"
        origin[gs], origin[ns] = eqcopy(F, gs, gsa), eqcopy(F, ns, nsa)
        tg, tn, to = F.text(gs), F.text(ns), F.text(abo)
        d = dict(gs=gs, ns=ns, abo=abo, ver=abo_version(to))
        d["ngkpt"] = same([abi_var(tg, "ngkpt"), abi_var(tn, "ngkpt")], f"{s} gs/nscf ngkpt")
        d["shiftk"] = same([abi_var(tg, "shiftk"), abi_var(tn, "shiftk")], f"{s} gs/nscf shiftk")
        if abi_var(tg, "nshiftk") != ["1"] or abi_var(tn, "nshiftk") != ["1"] or d["shiftk"] != ["0", "0", "0"]:
            stop(f"{s}: not one Gamma-centred shift")
        d["ecut"] = same([abi_var(tg, "ecut")[0], abi_var(tn, "ecut")[0]], f"{s} ecut")
        d["nband"] = abi_var(tn, "nband")[0]
        d["nbdbuf"] = abi_var(tn, "nbdbuf")[0]
        d["kptopt"] = abi_var(tn, "kptopt")[0]
        d["tolvrs"] = abi_var(tg, "tolvrs")[0]
        # output echo
        n1, n2, n3 = (int(x) for x in d["ngkpt"])
        kr = abo_var(to, "kptrlatt")
        if [int(x) for x in kr] != [n1, 0, 0, 0, n2, 0, 0, 0, n3]:
            stop(f"{s}: kptrlatt {kr} != ngkpt {d['ngkpt']}")
        if abo_var(to, "nband")[0] != d["nband"] or abo_var(to, "kptopt", "1")[0] != d["kptopt"]:
            stop(f"{s}: NSCF output nband/kptopt differ from the input")
        if ffloat(abo_var(to, "ecut")[0]) != float(d["ecut"]):
            stop(f"{s}: NSCF output ecut differs")
        d["nkpt"] = abo_var(to, "nkpt")[0]
        if abo_var(to, "ixc")[0] != "11":
            stop(f"{s}: NSCF output ixc is not 11 (PBE)")
        # chain identification: GSR of this NSCF = the GSR the production optic run read (archived record)
        wfk = same([optic_var(F.text("R:" + r_), "wfkfile").strip("'\"") for r_, _ in OPTIC[s]], f"{s} optic wfkfile")
        gsr = f"A:{c['nscf_a']}/{c['nscf']}o_GSR.nc"
        if wfk != f"{c['nscf']}o_GSR.nc":
            stop(f"{s}: optic wfkfile {wfk} is not the chain's {c['nscf']}o_GSR.nc")
        ev = "A:" + CHAIN_EVIDENCE[s]
        et = F.text(ev)
        if s == "SA_ClO4":
            hit = re.findall(r"\bGSR ([0-9a-f]{32})\b", et)
        else:
            hit = [m_ for m_, f_ in re.findall(r"(?m)^([0-9a-f]{32})\s+\*?(\S+)\s*$", et)
                   if os.path.basename(f_) == wfk]
        if hit != [F.md5(gsr)]:
            stop(f"{s}: chain GSR md5 {F.md5(gsr)} not the one recorded in {ev}: {hit}")
        d["gsr"], d["ev"] = gsr, ev
        # route steps: the WFK each NSCF starts from (full-BZ NSCF <- IBZ NSCF <- GS)
        gw = abi_var(tn, "getwfk_filepath")[0].strip("'\"")
        d["files_route"] = []
        if c["nscf"] == "nscf_fullbz":
            if d["kptopt"] != "3" or gw != "nscf_ibzo_WFK":
                stop(f"{s}: full-BZ NSCF kptopt {d['kptopt']} / start WFK {gw}")
            ib, iba = f"R:{c['rdir']}/nscf_ibz.abi", f"A:{c['gs_a']}/nscf_ibz.abi"
            origin[ib] = eqcopy(F, ib, iba)
            ti = F.text(ib)
            if abi_var(ti, "kptopt") != ["1"] or abi_var(ti, "outdata_prefix")[0].strip("'\"") != "nscf_ibzo" or \
                    abi_var(ti, "getwfk_filepath")[0].strip("'\"") != "gso_WFK" or abi_var(ti, "ngkpt") != d["ngkpt"] \
                    or abi_var(ti, "nband") != [d["nband"]] or abi_var(ti, "ecut") != [d["ecut"]]:
                stop(f"{s}: nscf_ibz.abi is not the IBZ NSCF (kptopt 1, from gso_WFK, same mesh/nband/ecut) of the chain")
            d["ibz"] = ib
            d["files_route"].append(ib)
        elif d["kptopt"] != "1" or gw != "gso_WFK":
            stop(f"{s}: IBZ NSCF kptopt {d['kptopt']} / start WFK {gw}")
        # code version of the DDK step
        if c["route"].startswith("DFPT route"):
            dk = [f"A:{c['nscf_a']}/ddk_{x}.abo" for x in "xyz"]
            d["ddk_ver"] = same([abo_version(F.text(k_)) for k_ in dk], f"{s} DFPT DDK versions")
            d["files_route"] += dk
        elif c["route"].startswith("D2-A2 route"):
            a2dir = os.path.dirname(CHAIN_EVIDENCE[s])
            a2i, a2o = f"A:{a2dir}/a2.abi", f"A:{a2dir}/a2.abo"
            ta = F.text(a2i)
            vm = re.findall(r"binary \S+ md5 [0-9a-f]{32} version (\S+)", et)
            if re.findall(r"\ba2\.abi ([0-9a-f]{32})", et) != [F.md5(a2i)]:
                stop(f"{s}: a2.abi md5 is not the one in {ev}")
            if abi_var(ta, "optdriver") != ["8"] or abi_var(ta, "wfk_task") != ['"wfk_ddk"'] or \
                    abi_var(ta, "getwfk_filepath") != [f'"{c["nscf"]}o_WFK"']:
                stop(f"{s}: a2.abi is not wfk_ddk on the full-BZ WFK")
            if len(vm) != 1 or vm[0] != abo_version(F.text(a2o)) or vm[0] != "10.8.3":
                stop(f"{s}: D2-A2 version {vm} (run_meta) / a2.abo differ or are not the 10.8.3 the route text states")
            d["ddk_ver"] = vm[0]
            d["files_route"] += [a2i, a2o]
        else:   # A3: the version as the cited optics rows state it (the EVK runs' outputs are not in this file set)
            byl_ = {i: r for i, r in recs}
            vv = [re.findall(r"A3 route: wfk_ddk EVKs on the production IBZ WFK \([^,()]+, ABINIT (\d+\.\d+\.\d+)",
                             byl_[ln][4]) for ln, _q in REFS["optics"][s]]
            if any(len(v) != 1 for v in vv):
                stop(f"{s}: cited optics rows do not state the A3 wfk_ddk version")
            d["ddk_ver"] = same([v[0] for v in vv], f"{s} A3 version")
            d["a3_rows"] = [ln for ln, _q in REFS["optics"][s]]
        ch[s] = d
        R.flags.setdefault("kptopt", {})[s] = d["kptopt"]
    abver = same([ch[s]["ver"] for s in SYSTEMS], "ABINIT version of the NSCF runs")
    dfr = [s for s in SYSTEMS if CHAIN[s]["route"].startswith("DFPT route")]
    a3s = [s for s in SYSTEMS if CHAIN[s]["route"].startswith("A3 route")]
    a2s = [s for s in SYSTEMS if CHAIN[s]["route"].startswith("D2-A2 route")]
    if same([ch[s]["ddk_ver"] for s in dfr + a3s], "DDK versions") != abver:
        stop("DDK step version differs from the NSCF version")
    a2v = same([ch[s]["ddk_ver"] for s in a2s], "D2-A2 version")
    lot_abi = (f"ABINIT {abver} for the NSCF and DDK steps (version as printed in the NSCF outputs of record and in "
               f"the three DFPT DDK outputs of each DFPT-route chain; the {'/'.join(a3s)} A3 wfk_ddk runs are "
               f"{abver} as rows " + "/".join(f"L{ln}" for s in a3s for ln in ch[s]["a3_rows"]) + " state); "
               f"exception: the {'/'.join(a2s)} D2-A2 wfk_ddk step ran ABINIT {a2v} (run_meta_a2.txt and the a2.abo "
               f"header); PBE (ixc 11, echoed in every NSCF output), {PSEUDO_NC} psp8 (vm/README.md 2.3); "
               f"PBE+D3(BJ) fixed-cell geometry at the X-ray cell")
    ecut = same([ch[s]["ecut"] for s in SYSTEMS], "ABINIT ecut")
    tolv = same([ch[s]["tolvrs"] for s in SYSTEMS], "GS tolvrs")
    R.add("all", "input_abinit_optics_ecut", ecut, "Ha", lot_abi + "; GS, NSCF and DDK of the optics chain",
          [(ch[s]["ns"], origin[ch[s]["ns"]]) for s in SYSTEMS],
          f"plane-wave cutoff of the ABINIT optics chain (gs.abi and the NSCF input of all 8 chains; the NSCF outputs "
          f"echo {float(ecut):.8E} Hartree); the DFPT eps_inf runs use the same value (row input_abinit_dfpt_eps_ecut); "
          f"used by the optics rows ({refs_text(recs, 'optics', 'all')}); " + tail, "abinit_chain",
          [ch[s][k] for s in SYSTEMS for k in ("gs", "ns", "abo")], {"value": ecut})
    R.add("all", "input_abinit_gs_tolvrs", tolv, "-", lot_abi + "; GS SCF of the optics chain",
          [(ch[s]["gs"], origin[ch[s]["gs"]]) for s in SYSTEMS],
          f"SCF stopping criterion of the ground-state density (potential residual squared; gs.abi of all 8 chains); "
          f"used by the optics rows ({refs_text(recs, 'optics', 'all')}); " + tail, "abinit_chain",
          [ch[s]["gs"] for s in SYSTEMS], {"value": tolv})
    for s in SYSTEMS:
        d = ch[s]
        kdesc = {"3": "full BZ (kptopt 3)", "1": "IBZ (kptopt 1)", "2": "half BZ (kptopt 2)"}[d["kptopt"]]
        dfx = f"R:systems/{s}/05_abinit_dfpt_eps/efield_x_hse.abi"
        dk = abi_var(F.text(dfx), "ngkpt")
        if dk != d["ngkpt"]:
            stop(f"{s}: DFPT eps mesh {dk} differs from the optics mesh {d['ngkpt']}")
        src_k = [(d["gs"], origin[d["gs"]])] + ([(d["ibz"], origin[d["ibz"]])] if "ibz" in d else []) + \
            [(d["ns"], origin[d["ns"]])]
        R.add(s, "input_abinit_ngkpt", "x".join(d["ngkpt"]), "-", lot_abi + f"; {CHAIN[s]['route']}", src_k,
              f"Monkhorst-Pack mesh of the ABINIT optics chain (GS, NSCF, DDK) and of the DFPT eps_inf runs "
              f"(efield_x/y/z_hse.abi, checked): ngkpt {' '.join(d['ngkpt'])}, nshiftk 1, shiftk 0 0 0 (Gamma-centred); "
              f"optic reads the NSCF on the {kdesc}; {CHAIN[s]['route']} (start files as the inputs name them: "
              f"getwfk_filepath, checked; route names as in validation/optic_wfk_route/RESULT.md); used by the optics "
              f"rows ({refs_text(recs, 'optics', s)}) and the DFPT rows ({refs_text(recs, 'dfpt', s)}); " + tail,
              "abinit_k", [d["gs"], d["ns"], d["abo"], dfx] + d["files_route"],
              {"ngkpt": d["ngkpt"], "kptopt_nscf": d["kptopt"], "ddk_version": d["ddk_ver"]})
        R.add(s, "input_abinit_nscf_nkpt", d["nkpt"], "-", lot_abi + f"; NSCF on the {kdesc}",
              [(d["abo"], "NSCF output of the chain of record")],
              f"number of k points of the optics NSCF ({kdesc} of ngkpt {' '.join(d['ngkpt'])}), as echoed 'nkpt' in "
              f"the NSCF output (kptrlatt checked = ngkpt; input {disp(d['ns'])}); used by "
              f"{refs_text(recs, 'optics', s)}; " + tail, "abinit_nscf", [d["abo"], d["ns"]], {"nkpt": d["nkpt"]})
        R.add(s, "input_abinit_nscf_nband", d["nband"], "-", lot_abi + f"; NSCF on the {kdesc}",
              [(d["ns"], origin[d["ns"]]), (d["abo"], "NSCF output of the chain of record")],
              f"number of bands of the optics NSCF (and of its DDK/EVK files), nbdbuf {d['nbdbuf']} (bands excluded from "
              f"the convergence test, so nband - nbdbuf = {int(d['nband']) - int(d['nbdbuf'])} converged bands); the "
              f"optic nband_sum is row input_optic_nband_sum; chain of record: this NSCF's GSR "
              f"({disp(d['gsr'])}, md5 {F.md5(d['gsr'])[:8]}) is "
              + ("the GSR of the A4 WFK on which the D2-A2 wfk_ddk run made the EVK files the A8 optic runs read, "
                 if s == "SA_ClO4" else "the wfkfile of the production optic run, ")
              + f"as recorded in {disp(d['ev'])} (md5 {F.md5(d['ev'])[:8]}); used by {refs_text(recs, 'optics', s)}; "
              + tail,
              "abinit_nscf", [d["ns"], d["abo"], d["gsr"], d["ev"]], {"nband": d["nband"], "nbdbuf": d["nbdbuf"],
                                                                    "gsr_md5": F.md5(d["gsr"])})

    # ---------------- (d) optic ----------------
    op = {}
    for s in SYSTEMS:
        vals = {}
        for rk_, ak_ in OPTIC[s]:
            rk, ak = "R:" + rk_, "A:" + ak_
            origin[rk] = eqcopy(F, rk, ak)
            t = F.text(rk)
            for nm in ("broadening", "domega", "maxomega", "scissor", "nband_sum", "num_nonlin_comp"):
                vals.setdefault(nm, []).append(optic_var(t, nm))
            nl = int(optic_var(t, "num_nonlin_comp"))
            if nl > 0 and optic_var(t, "do_antiresonant") != ".FALSE.":
                stop(f"{rk}: SHG input without do_antiresonant .FALSE.")
            if nl == 0 and s not in ("SA_Cl", "SA_SO4"):
                if not re.search(r"(?m)^\s*do_antiresonant\s*=\s*\.FALSE\.", t):
                    stop(f"{rk}: linear-only root of a polar system without do_antiresonant .FALSE.")
        op[s] = {nm: same(v, f"{s} optic {nm}") for nm, v in vals.items() if nm != "num_nonlin_comp"}
        if s in ("SA_Cl", "SA_SO4") and set(vals["num_nonlin_comp"]) != {"0"}:
            stop(f"{s}: centrosymmetric salt with SHG components")
        if int(op[s]["nband_sum"]) > int(ch[s]["nband"]) - int(ch[s]["nbdbuf"]):
            stop(f"{s}: nband_sum exceeds the converged bands")
        op[s]["npts"] = linopt_points(F.text("A:" + LINOPT_XX[s]))
        n_, e1, e2 = linopt_grid(F.text("A:" + LINOPT_XX[s]))
        dom = float(op[s]["domega"])
        # optic writes energies in eV (Ha x 27.2113845 in 10.8.3); check grid = k x domega, k = 1..N, within 1e-5 relative
        if n_ != op[s]["npts"] or abs(e1 / 27.2113845 - dom) > 1e-5 * dom or \
                abs(e2 / 27.2113845 - n_ * dom) > 1e-5 * n_ * dom or n_ * dom > float(op[s]["maxomega"]):
            stop(f"{s}: linopt grid is not k x domega, k = 1..N, below maxomega")
    lot_opt = ("ABINIT 10.8.3 optic (IPA, length gauge; SHG inputs do_antiresonant .FALSE., SHG = (R+AR)/2; SA_Cl and "
               "SA_SO4 linear only; build and run as rows L164, L180, L349 state) on the NC chain of record")
    osrc = [("R:" + OPTIC[s][0][0], origin["R:" + OPTIC[s][0][0]]) for s in SYSTEMS]
    oall = ["R:" + r for s in SYSTEMS for r, _ in OPTIC[s]]
    nin = len(oall)
    for nm, unit, what in (("broadening", "Ha", "broadening of the transition energies (optic 'broadening')"),
                           ("domega", "Ha", "frequency step"),
                           ("maxomega", "Ha", "upper end of the frequency grid")):
        v = same([op[s][nm] for s in SYSTEMS], f"optic {nm}")
        R.add("all", f"input_optic_{nm}", v, unit, lot_opt, osrc,
              f"{what} of every production optic input ({nin} inputs: one per system, nine KDP_b_ice and eight SA_ClO4 "
              f"split roots; source_file lists the first input of each system, all in README); used by the optics rows "
              f"({refs_text(recs, 'optics', 'all')}); " + tail, "optic", oall, {"value": v})
    npts = same([op[s]["npts"] for s in SYSTEMS], "frequency points")
    R.add("all", "input_optic_frequency_points", npts, "-", lot_opt,
          [("A:" + LINOPT_XX[s], "xx linopt spectrum of the production run") for s in SYSTEMS],
          f"number of frequency points of every production spectrum (first data block of the xx linopt file of each "
          f"system): the energies are k x domega, k = 1..{npts} (checked: first energy = domega, last = {npts} x domega < "
          f"maxomega); set by domega and maxomega (rows input_optic_domega, "
          f"input_optic_maxomega); used by the optics rows ({refs_text(recs, 'optics', 'all')}); " + tail,
          "optic", ["A:" + LINOPT_XX[s] for s in SYSTEMS], {"value": npts})
    for s in SYSTEMS:
        ins = [("R:" + r, origin["R:" + r]) for r, _ in OPTIC[s]]
        many = f" (identical in all {len(ins)} split inputs)" if len(ins) > 1 else ""
        R.add(s, "input_optic_nband_sum", op[s]["nband_sum"], "-", lot_opt, ins[:1] if len(ins) > 1 else ins,
              f"number of bands summed in optic{many}; NSCF nband {ch[s]['nband']} with nbdbuf {ch[s]['nbdbuf']} "
              f"(row input_abinit_nscf_nband); used by {refs_text(recs, 'optics', s)}; " + tail,
              "optic", [k for k, _ in ins], {"nband_sum": op[s]["nband_sum"]})
        sc = json.loads(F.text(f"R:results/stage2/{s}/scissor_nc.json"))
        if abs(float(op[s]["scissor"]) - float(sc["scissor_Ha"])) > 5e-11:
            stop(f"{s}: optic scissor {op[s]['scissor']} != scissor_nc.json {sc['scissor_Ha']}")
        R.add(s, "input_optic_scissor", op[s]["scissor"], "Ha", lot_opt, ins[:1] if len(ins) > 1 else ins,
              f"scissor shift of the optic run{many} = Delta_HSE^NC + delta_NC of results/stage2/{s}/scissor_nc.json "
              f"(scissor_Ha {sc['scissor_Ha']}; md5 {F.md5('R:results/stage2/' + s + '/scissor_nc.json')[:8]}); the eV "
              f"value is the Delta_HSE_NC row ({refs_text(recs, 'hse', s).split(', ')[0]}); used by "
              f"{refs_text(recs, 'optics', s)}; " + tail,
              "optic", [k for k, _ in ins] + [f"R:results/stage2/{s}/scissor_nc.json"], {"scissor": op[s]["scissor"]})

    # ---------------- (e) DFPT eps_inf with local fields ----------------
    df = {}
    for s in SYSTEMS:
        legs = [f"R:systems/{s}/05_abinit_dfpt_eps/efield_{x}_hse.abi" for x in "xyz"]
        half = f"R:systems/{s}/05_abinit_dfpt_eps/nscf_half.abi"
        ax, abo = f"A:{DFPT_A[s]}/efield_x_hse.abi", f"A:{DFPT_A[s]}/efield_x_hse.abo"
        origin[legs[0]] = eqcopy(F, legs[0], ax)
        d = {}
        for nm in ("ngkpt", "kptopt", "nband", "dfpt_sciss", "ecut", "tolvrs", "rfelfd"):
            d[nm] = same([" ".join(abi_var(F.text(k), nm)) for k in legs], f"{s} DFPT {nm}")
        th = F.text(half)
        if " ".join(abi_var(th, "ngkpt")) != d["ngkpt"] or abi_var(th, "nband")[0] != d["nband"] \
                or abi_var(th, "kptopt")[0] != d["kptopt"]:
            stop(f"{s}: nscf_half differs from the E-field legs")
        if d["kptopt"] != "2" or d["rfelfd"] != "3":
            stop(f"{s}: DFPT legs are not kptopt 2 / rfelfd 3")
        to = F.text(abo)
        if abo_var(to, "nband")[0] != d["nband"] or ffloat(abo_var(to, "ecut")[0]) != float(d["ecut"]):
            stop(f"{s}: DFPT output nband/ecut differ")
        if abs(ffloat(abo_var(to, "dfpt_sciss")[0]) - float(d["dfpt_sciss"])) > 5e-11:
            stop(f"{s}: DFPT output dfpt_sciss differs")
        sc = json.loads(F.text(f"R:results/stage2/{s}/scissor_nc.json"))
        if abs(float(d["dfpt_sciss"]) - float(sc["scissor_Ha"])) > 5e-11:
            stop(f"{s}: dfpt_sciss is not the NC scissor")
        d.update(legs=legs, half=half, abo=abo, nkpt=abo_var(to, "nkpt")[0], ver=abo_version(to))
        df[s] = d
    dver = same([df[s]["ver"] for s in SYSTEMS], "DFPT ABINIT version")
    lot_df = (f"ABINIT {dver} DFPT (PBE, local fields included: rfelfd 3 electric-field response on the DDK), "
              f"{PSEUDO_NC} psp8; half BZ (kptopt 2), nband = number of occupied bands; three E-field legs "
              f"x, y, z merged by mrgddb, eps_inf from anaddb")
    dsrc = [(df[s]["legs"][0], origin[df[s]["legs"][0]]) for s in SYSTEMS]
    dall = [k for s in SYSTEMS for k in df[s]["legs"] + [df[s]["half"], df[s]["abo"]]]
    for nm, qn, unit, what in (("ecut", "input_abinit_dfpt_eps_ecut", "Ha", "plane-wave cutoff"),
                               ("tolvrs", "input_abinit_dfpt_eps_tolvrs", "-", "stopping criterion of the "
                                                                                 "first-order SCF (potential residual)")):
        v = same([df[s][nm] for s in SYSTEMS], f"DFPT {nm}")
        R.add("all", qn, v, unit, lot_df, dsrc,
              f"{what} of every DFPT eps_inf E-field leg (efield_x/y/z_hse.abi of all 8 systems; source_file lists the "
              f"x legs, each equal to its archived run input); used by the DFPT rows ({refs_text(recs, 'dfpt', 'all')}); "
              + tail, "dfpt", dall, {"value": v})
    for s in SYSTEMS:
        d = df[s]
        R.add(s, "input_abinit_dfpt_eps_nkpt", d["nkpt"], "-", lot_df,
              [(d["abo"], "x-leg output of the run of record")],
              f"number of k points of the DFPT eps_inf runs: half BZ (kptopt 2) of ngkpt {d['ngkpt']} (row "
              f"input_abinit_ngkpt), echoed 'nkpt' in the x-leg output; used by {refs_text(recs, 'dfpt', s)}; " + tail,
              "dfpt", [d["abo"]] + d["legs"], {"nkpt": d["nkpt"]})
        R.add(s, "input_abinit_dfpt_eps_nband", d["nband"], "-", lot_df,
              [(d["legs"][0], origin[d["legs"][0]]), (d["half"], None)],
              f"number of bands in the DFPT eps_inf runs = occupied bands only (nbdbuf 0; same in nscf_half.abi and "
              f"the y, z legs); used by {refs_text(recs, 'dfpt', s)}; " + tail,
              "dfpt", d["legs"] + [d["half"], d["abo"]], {"nband": d["nband"]})
        R.add(s, "input_abinit_dfpt_eps_dfpt_sciss", d["dfpt_sciss"], "Ha", lot_df,
              [(d["legs"][0], origin[d["legs"][0]]), (d["abo"], "x-leg output of the run of record")],
              f"scissor of the DFPT eps_inf runs (dfpt_sciss; same in the y, z legs; echoed in the x-leg output) = "
              f"the NC HSE scissor of results/stage2/{s}/scissor_nc.json (= row input_optic_scissor); the companion "
              f"sciss0 runs use 0; used by {refs_text(recs, 'dfpt', s)}; " + tail,
              "dfpt", d["legs"] + [d["abo"], f"R:results/stage2/{s}/scissor_nc.json"], {"dfpt_sciss": d["dfpt_sciss"]})

    # ---------------- (e) QE ph.x Gamma phonons ----------------
    tr2 = []
    for s in PHON:
        t = F.text(phg[s][0])
        if qe_var(t, "epsil") != ".true.":
            stop(f"{s}: ph_gamma.in without epsil")
        tr2.append(qe_var(t, "tr2_ph"))
        tr2.append(qe_var(F.text("A:" + PH_COLLECT[s]), "tr2_ph"))
    tv = same(tr2, "tr2_ph")
    R.add("all", "input_qe_ph_tr2_ph", tv, "-", lot_pbe + f"; QE ph.x at Gamma (epsil, Born charges), dynmat.x "
          f"asr 'crystal'; systems with Gamma phonons: {', '.join(PHON)}",
          [(phg[s][0], origin[phg[s][0]]) for s in PHON],
          f"self-consistency threshold of the phonon / electric-field response (ph_gamma.in of the {len(PHON)} systems "
          f"with Gamma phonons, and the same value in each production rescue / B5 collect input: "
          + ", ".join(f"{disp('A:' + PH_COLLECT[s])} (md5 {F.md5('A:' + PH_COLLECT[s])[:8]})" for s in PHON)
          + f"); SA_Cl and SA_SO4 have no ph.x run; the phonon SCF uses the mesh of row input_qe_scf_kmesh; used by "
          f"{refs_text(recs, 'phonon', 'all')}; " + tail,
          "phonon", [phg[s][0] for s in PHON] + ["A:" + PH_COLLECT[s] for s in PHON], {"value": tv})

    # ---------------- (f) Q3 static LDA nonlinear DFPT pilot ----------------
    for s in Q3SYS:
        q = Q3[s]
        dk, dka = "R:" + q["dfpt"][0], "A:" + q["dfpt"][1]
        nk_, nka = "R:" + q["nscf"][0], "A:" + q["nscf"][1]
        ok_, oka = "R:" + q["optic"][0], "A:" + q["optic"][1]
        abo = "A:" + q["abo"]
        for a, b in ((dk, dka), (nk_, nka), (ok_, oka)):
            origin[a] = eqcopy(F, a, b)
        td, to, tn, tp = F.text(dk), F.text(abo), F.text(nk_), F.text(ok_)
        ver = abo_version(to)
        ngk, ngf, ixc, nb, ec = (abi_var(td, "ngkpt"), abi_var(td, "ngfft"), abi_var(td, "ixc")[0],
                                 abi_var(td, "nband")[0], abi_var(td, "ecut")[0])
        if abo_var(to, "ixc")[0] != ixc or abo_var(to, "ngfft") != ngf or ffloat(abo_var(to, "ecut")[0]) != float(ec):
            stop(f"{s}: Q3 output echo differs from the input")
        nds = int(abo_var(to, "ndtset")[0])
        nbs = [abo_var(to, f"nband{i}")[0] for i in range(1, nds + 1)]
        if set(nbs) != {nb}:
            stop(f"{s}: Q3 datasets do not all use nband {nb}: {nbs}")
        kopts = [abo_var(to, f"kptopt{i}")[0] for i in range(1, nds + 1)]
        nks = [abo_var(to, f"nkpt{i}")[0] for i in range(1, nds + 1)]
        half = same([n for n, k in zip(nks, kopts) if k == "2"], f"{s} Q3 half-BZ nkpt")
        if abi_var(tn, "ngkpt") != ngk or abi_var(tn, "ixc")[0] != ixc:
            stop(f"{s}: Q3 IPA NSCF mesh/ixc differ from the DFPT run")
        ipa_nb, ipa_sc, ipa_ns = abi_var(tn, "nband")[0], optic_var(tp, "scissor"), optic_var(tp, "nband_sum")
        lot_q3 = (f"ABINIT {ver} (as printed in the output); static nonlinear DFPT chi(2) pilot (PLAN 6.5, Q3); LDA PW92 "
                  f"(ixc {ixc}) with PseudoDojo NC-SR LDA v0.4 psp8; no scissor; PBE+D3(BJ) production geometry; "
                  f"denominator: IPA optic {ver} A1 route on the same mesh")
        refs = refs_text(recs, "q3", s)
        common = [(dk, origin[dk])]
        R.add(s, "input_abinit_q3_ngkpt", "x".join(ngk), "-", lot_q3, common + [(nk_, origin[nk_])],
              f"Gamma-centred Monkhorst-Pack mesh of the Q3 DFPT run (datasets 1-8) and of its IPA NSCF; used by {refs}; "
              + tail, "q3", [dk, nk_], {"ngkpt": ngk})
        R.add(s, "input_abinit_q3_nkpt_halfbz", half, "-", lot_q3, [(abo, "output of the Q3 run of record")],
              f"number of k points of the response datasets (kptopt 2, half BZ), echoed nkpt2..nkpt{nds} in the output; "
              f"the GS dataset (kptopt 1) has nkpt1 {nks[0]}; used by {refs}; " + tail, "q3", [abo, dk],
              {"nkpt": nks, "kptopt": kopts})
        R.add(s, "input_abinit_q3_nband", nb, "-", lot_q3, common + [(abo, "output of the Q3 run of record")],
              f"number of bands of every Q3 dataset = occupied bands (nbdbuf 0, required by the nonlinear driver); used "
              f"by {refs}; " + tail, "q3", [dk, abo], {"nband": nbs})
        R.add(s, "input_abinit_q3_ngfft", "x".join(ngf), "-", lot_q3, common + [(abo, "output of the Q3 run of record")],
              f"FFT grid of the Q3 run (set explicitly; echoed in the output); used by {refs}; " + tail, "q3", [dk, abo],
              {"ngfft": ngf})
        R.add(s, "input_abinit_q3_ecut", ec, "Ha", lot_q3, common,
              f"plane-wave cutoff of the Q3 run (= production value); used by {refs}; " + tail, "q3", [dk, abo],
              {"ecut": ec})
        R.add(s, "input_abinit_q3_ixc", ixc, "-", lot_q3, common + [(abo, "output of the Q3 run of record")],
              f"exchange-correlation code of the Q3 run and of its IPA denominator (libxc LDA Slater + PW92, matching the "
              f"LDA pseudopotentials); used by {refs}; " + tail, "q3", [dk, abo, nk_], {"ixc": ixc})
        R.add(s, "input_abinit_q3_ipa_nscf_nband", ipa_nb, "-", lot_q3, [(nk_, origin[nk_])],
              f"number of bands of the IPA NSCF of the Q3 denominator (nbdbuf {abi_var(tn, 'nbdbuf')[0]}); used by "
              f"{refs}; " + tail, "q3", [nk_], {"nband": ipa_nb})
        R.add(s, "input_optic_q3_ipa_nband_sum", ipa_ns, "-", lot_q3, [(ok_, origin[ok_])],
              f"bands summed in the IPA optic run of the Q3 denominator; used by {refs}; " + tail, "q3", [ok_],
              {"nband_sum": ipa_ns})
        R.add(s, "input_optic_q3_ipa_scissor", ipa_sc, "Ha", lot_q3, [(ok_, origin[ok_])],
              f"scissor of the IPA optic run of the Q3 denominator: "
              + ("a 1e-10 Ha guard against the eigenvalue-tie NaN of scissor-0 optic (the guard adopted 26 Nov 2026; the cited rows state 'optic scissor 1e-10 Ha guard, 0 of record'), "
                 "i.e. no scissor (0 of record)" if ffloat(ipa_sc) > 0 else "no scissor")
              + f"; used by {refs}; " + tail, "q3", [ok_], {"scissor": ipa_sc})

    # ---------------- (g) PySCF cation alpha ----------------
    py = {}
    for s in SALTS:
        rk = f"A:{PYSCF_ROOT}/runs/{s}/{PYSCF_RUN[s]}/results.json"
        d = json.loads(F.text(rk))
        args, meta = d["meta"]["args"], d["meta"]
        cl = meta["cluster"]["path"]
        if not cl.startswith("/data/runs/pyscf_prod_20261126/"):
            stop(f"{s}: unexpected cluster path {cl}")
        ck = f"A:{PYSCF_ROOT}/" + cl[len("/data/runs/pyscf_prod_20261126/"):]
        if F.md5(ck) != meta["cluster"]["md5"]:
            stop(f"{s}: cluster file md5 differs from results.json")
        cj = json.loads(F.text(ck))
        py[s] = dict(rk=rk, ck=ck, grid=args["grid_level"], conv=args["conv_tol"], cphf=args["cphf_tol"],
                     basis=args["basis"], xc=args["xc"], embed=args["embed"], rc=cj["mm"]["rc_A"],
                     ver=meta["versions"]["pyscf"], aux=d["scf0"]["auxbasis"], pcm=args["pcm_eps"])
        if args["cluster"] != cl:
            stop(f"{s}: args.cluster != meta.cluster.path")
        # Ewald correction E2 (DESIGN.md 6.3): the uniform field of the cluster file, passed to every SCF and response
        uf = [float(x) for x in str(args.get("uniform_field", "")).split(",") if x.strip()]
        if len(uf) != 3 or uf != [float(x) for x in cj["ewald_correction_field_au"]] or \
                "F0 = -E_fit" not in cj["ewald_correction"]["definition"]:
            stop(f"{s}: meta.args.uniform_field is not the cluster's ewald_correction_field_au (E2)")
    pver = same([py[s]["ver"] for s in SALTS], "PySCF version")
    for nm, want in (("basis", "aug-cc-pvdz"), ("xc", "camb3lyp"), ("embed", "pc"), ("aux", "aug-cc-pvdz-jkfit"),
                     ("pcm", 0.0)):
        if same([py[s][nm] for s in SALTS], f"PySCF {nm}") != want:
            stop(f"PySCF {nm} is not {want}")
    lot_py = (f"PySCF {pver} (as recorded in results.json), CAM-B3LYP/aug-cc-pVDZ (xc 'camb3lyp', basis 'aug-cc-pvdz', "
              f"density fitting 'aug-cc-pvdz-jkfit', no PCM; meta.args and scf0 of results.json), "
              f"static alpha by CPKS; QM = one 4-sulfamoylanilinium cation cut from the PBE+D3(BJ) relaxed cell; "
              f"embedding: self-consistent embedded ESP point charges of whole ions (analysis/pyscf_prod_20261126/DESIGN.md); "
              f"Ewald correction (DESIGN.md 6.3, option E2): a static uniform field F0 = -E_fit, fitted per cluster to the "
              f"difference between the cluster and the tin-foil Ewald potential of the point-charge crystal (cluster "
              f"ewald_correction_field_au), added to every SCF and response (meta.args.uniform_field, equal to the cluster "
              f"value, checked)")
    psrc = [(py[s]["rk"], f"run {PYSCF_RUN[s]}, the run of the alpha rows") for s in SALTS]
    pall = [py[s][k] for s in SALTS for k in ("rk", "ck")]
    for nm, qn, unit, what in (("grid", "input_pyscf_alpha_grid_level", "-", "DFT integration grid level"),
                               ("conv", "input_pyscf_alpha_conv_tol", "Ha", "SCF energy convergence threshold"),
                               ("cphf", "input_pyscf_alpha_cphf_tol", "-", "CPKS (coupled-perturbed) convergence threshold")):
        v = same([repr(py[s][nm]) for s in SALTS], f"PySCF {nm}")
        R.add("all", qn, v, unit, lot_py, psrc,
              f"{what} (meta.args of results.json of the five runs of record; systems: {', '.join(SALTS)}); used by "
              f"{refs_text(recs, 'pyscf', 'all')}; " + tail, "pyscf", pall, {"value": v})
    for s in SALTS:
        R.add(s, "input_pyscf_alpha_embedding_radius", repr(py[s]["rc"]), "A", lot_py,
              [(py[s]["ck"], f"cluster file of run {PYSCF_RUN[s]}; md5 = results.json meta.cluster.md5"),
               (py[s]["rk"], f"run {PYSCF_RUN[s]}")],
              f"radius R_c of the point-charge embedding: whole ions with centroid within R_c of the QM centroid "
              f"(cluster mm.rc_A); used by {refs_text(recs, 'pyscf', s)}; " + tail,
              "pyscf", [py[s]["ck"], py[s]["rk"]], {"rc_A": py[s]["rc"]})
    return R


# ---------------------------------------------------------------------------------------------------------------
# outputs
# ---------------------------------------------------------------------------------------------------------------
ORDER = ["input_qe_pbe_ecutwfc", "input_qe_pbe_ecutrho", "input_qe_relax_forc_conv_thr",
         "input_qe_relax_etot_conv_thr_per_atom", "input_qe_relax_etot_conv_thr", "input_qe_scf_kmesh",
         "input_qe_nscf_dos_kmesh", "input_qe_nscf_kopt_kmesh", "input_qe_bands_nkpt", "input_qe_projwfc_degauss",
         "input_qe_projwfc_DeltaE", "input_qe_hse_nc_ecutwfc", "input_qe_hse_nc_ecutrho", "input_qe_hse_nc_ecutfock",
         "input_qe_hse_nc_nqx", "input_qe_hse_nc_exx_fraction", "input_qe_hse_nc_kmesh", "input_qe_hse_nc_nkpt",
         "input_abinit_optics_ecut", "input_abinit_gs_tolvrs", "input_abinit_ngkpt", "input_abinit_nscf_nkpt",
         "input_abinit_nscf_nband", "input_optic_broadening", "input_optic_domega", "input_optic_maxomega",
         "input_optic_frequency_points", "input_optic_nband_sum", "input_optic_scissor", "input_abinit_dfpt_eps_ecut",
         "input_abinit_dfpt_eps_tolvrs", "input_abinit_dfpt_eps_nkpt", "input_abinit_dfpt_eps_nband",
         "input_abinit_dfpt_eps_dfpt_sciss", "input_qe_ph_tr2_ph", "input_abinit_q3_ngkpt", "input_abinit_q3_nkpt_halfbz",
         "input_abinit_q3_nband", "input_abinit_q3_ngfft", "input_abinit_q3_ecut", "input_abinit_q3_ixc",
         "input_abinit_q3_ipa_nscf_nband", "input_optic_q3_ipa_nband_sum", "input_optic_q3_ipa_scissor",
         "input_pyscf_alpha_grid_level", "input_pyscf_alpha_conv_tol", "input_pyscf_alpha_cphf_tol",
         "input_pyscf_alpha_embedding_radius"]
TABLE_GROUPS = [
    ("(a) QE fixed-cell relaxation and PBE electronic structure (SSSP US/PAW)",
     ["input_qe_pbe_ecutwfc", "input_qe_pbe_ecutrho", "input_qe_relax_forc_conv_thr",
      "input_qe_relax_etot_conv_thr_per_atom", "input_qe_relax_etot_conv_thr", "input_qe_scf_kmesh",
      "input_qe_nscf_dos_kmesh", "input_qe_nscf_kopt_kmesh", "input_qe_bands_nkpt", "input_qe_projwfc_degauss",
      "input_qe_projwfc_DeltaE"]),
    ("(b) HSE06 with NC pseudopotentials (Delta_HSE^NC = scissor)",
     ["input_qe_hse_nc_ecutwfc", "input_qe_hse_nc_ecutrho", "input_qe_hse_nc_ecutfock", "input_qe_hse_nc_nqx",
      "input_qe_hse_nc_exx_fraction", "input_qe_hse_nc_kmesh", "input_qe_hse_nc_nkpt"]),
    ("(c) ABINIT optics chain (NC, PBE)",
     ["input_abinit_optics_ecut", "input_abinit_gs_tolvrs", "input_abinit_ngkpt", "input_abinit_nscf_nkpt",
      "input_abinit_nscf_nband"]),
    ("(d) optic (IPA)",
     ["input_optic_broadening", "input_optic_domega", "input_optic_maxomega", "input_optic_frequency_points",
      "input_optic_nband_sum", "input_optic_scissor"]),
    ("(e) DFPT eps_inf with local fields (ABINIT) and Gamma phonons (QE ph.x)",
     ["input_abinit_dfpt_eps_ecut", "input_abinit_dfpt_eps_tolvrs", "input_abinit_dfpt_eps_nkpt",
      "input_abinit_dfpt_eps_nband", "input_abinit_dfpt_eps_dfpt_sciss", "input_qe_ph_tr2_ph"]),
    ("(f) Static LDA nonlinear DFPT chi(2) pilot (Q3)",
     ["input_abinit_q3_ngkpt", "input_abinit_q3_nkpt_halfbz", "input_abinit_q3_nband", "input_abinit_q3_ngfft",
      "input_abinit_q3_ecut", "input_abinit_q3_ixc", "input_abinit_q3_ipa_nscf_nband", "input_optic_q3_ipa_nband_sum",
      "input_optic_q3_ipa_scissor"]),
    ("(g) PySCF cation polarizability",
     ["input_pyscf_alpha_grid_level", "input_pyscf_alpha_conv_tol", "input_pyscf_alpha_cphf_tol",
      "input_pyscf_alpha_embedding_radius"]),
]


def ordered(rows):
    sidx = {s: i for i, s in enumerate(["all"] + SYSTEMS)}
    qidx = {q: i for i, q in enumerate(ORDER)}
    for r in rows:
        if r["quantity"] not in qidx:
            stop(f"quantity {r['quantity']} missing from ORDER")
    return sorted(rows, key=lambda r: (qidx[r["quantity"]], sidx[r["system"]]))


def to_csv(rows, commit, recs):
    keys = set()
    base = {(r[0], r[1]) for i, r in recs if i > 1 and len(r) > 1}
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\r\n")
    w.writerow(HEADER)
    for r in rows:
        k = (r["system"], r["quantity"])
        if k in keys:
            stop(f"duplicate key {k}")
        if k in base:
            stop(f"key {k} already in summary.csv")
        keys.add(k)
        rec = [r["system"], r["quantity"], r["value"], r["unit"], r["level_of_theory"], r["source_file"], DATE, commit,
               r["note"]]
        for f in rec:
            if not f or not f.isascii() or "\n" in f or "\r" in f:
                stop(f"{k}: empty, non-ASCII or multi-line field: {f[:80]!r}")
        if "[PENDING" in r["note"] or "vc-relax" in (r["level_of_theory"] + r["note"]).lower():
            stop(f"{k}: forbidden text in the row")
        w.writerow(rec)
    return buf.getvalue()


def readme_block(rows, F):
    out = [BEGIN, "", "### Rows", "", f"{len(rows)} rows (candidate_rows.csv order). Value = the setting as written in "
           "the input of record (or as printed in the run output where the input does not carry it, stated in the note).",
           "", "| # | system | quantity | value | unit |", "|---|---|---|---|---|"]
    for i, r in enumerate(rows, 1):
        out.append(f"| {i} | {r['system']} | `{r['quantity']}` | {r['value']} | {r['unit']} |")
    out += ["", "### Runs of record (archive folders under " + ARCH_ABS + "/)", "",
            "| system | (a) relax | (b) SCF/DOS/k_opt/projwfc | (b) bands | (c) ABINIT GS / NSCF (route) | (c) chain evidence "
            "| (d) optic run | (e) DFPT eps_inf | (e) ph.x Gamma inputs / collect |", "|---|---|---|---|---|---|---|---|---|"]
    for sy in SYSTEMS:
        c = CHAIN[sy]
        gsn = c["gs_a"] if c["gs_a"] == c["nscf_a"] else f"{c['gs_a']} / {c['nscf_a']}"
        ph = f"`{PH_A[sy]}` / `{PH_COLLECT[sy]}`" if sy in PH_A else "-"
        out.append(f"| {sy} | `{RELAX_A[sy]}` | `{ELEC_A[sy]}` | `{BANDS_A[sy]}` | `{gsn}` ({c['route'].split(':')[0]}) "
                   f"| `{CHAIN_EVIDENCE[sy]}` | `{os.path.dirname(OPTIC[sy][0][1])}` ({len(OPTIC[sy])} input"
                   f"{'s' if len(OPTIC[sy]) > 1 else ''}) | `{DFPT_A[sy]}` | {ph} |")
    out += ["", "HSE06 NC runs: `validation/hse_nc_crosscheck/<ID>/` in the repo (inputs and the outputs that "
            "results/stage2/<ID>/scissor_nc.json cites with md5). Q3: " +
            "; ".join(f"{sy} `{Q3[sy]['abo']}` (IPA: `{os.path.dirname(Q3[sy]['optic'][1])}`)" for sy in Q3SYS) +
            f". PySCF: `{PYSCF_ROOT}/runs/<ID>/<run>/results.json`, run " +
            ", ".join(f"{sy} {PYSCF_RUN[sy]}" for sy in SALTS) + "."]
    keys = sorted(F.used, key=lambda k: (k[0] != "R", k))
    nr = sum(1 for k in keys if k.startswith("R:"))
    out += ["", "### Files read (each checked against its pinned md5)", "",
            f"{len(keys)} files: {nr} repo files (path relative to the repo root) and {len(keys) - nr} archive files "
            f"(under {ARCH_ABS}/). Full md5.", "", "| file | md5 |", "|---|---|"]
    for k in keys:
        out.append(f"| `{disp(k)}` | {F.md5(k)} |")
    out += ["", END]
    return "\n".join(out)


def readme_with(block):
    p = os.path.join(HERE, F_README)
    if not os.path.exists(p):
        return None, None
    old = open(p, encoding="utf-8").read()
    if BEGIN not in old or END not in old:
        stop("README.md has no ROWS markers")
    new = old[:old.index(BEGIN)] + block + old[old.index(END) + len(END):]
    return old, new


def table_notes(gi, by, flags):
    """Footnotes of table group gi (index in TABLE_GROUPS). Values printed in a note are row values (by key)."""
    v = lambda sy, q: f"`{by[(sy, q)]['value']}`"
    if gi == 0:
        return ["`input_qe_relax_etot_conv_thr` = `input_qe_relax_etot_conv_thr_per_atom` x nat (nat = atoms of the "
                "calculation cell, given in each row's note). There is no pressure threshold: the cell is fixed at the "
                "X-ray cell."]
    if gi == 1:
        multi = [sy for sy in SYSTEMS if int(by[(sy, "input_qe_hse_nc_nkpt")]["value"]) > 1]
        out = [f"`input_qe_hse_nc_nqx` {v('all', 'input_qe_hse_nc_nqx')} means q = 0 only: the exchange at each k uses "
               f"the orbitals at that k. For the runs with one k point this equals the k mesh; for {', '.join(multi)} "
               f"the exchange is sampled more coarsely than `input_qe_hse_nc_kmesh`.",
               "`gamma` (Gamma tricks, real wavefunctions) and `1x1x1` both mean the Gamma point only."]
        for sy in SYSTEMS:
            if not flags["nosym"][sy]:
                continue
            mesh = by[(sy, "input_qe_hse_nc_kmesh")]["value"]
            same_mesh = [o for o in SYSTEMS if o != sy and not flags["nosym"][o]
                         and by[(o, "input_qe_hse_nc_kmesh")]["value"] == mesh]
            out.append(f"{sy}: the HSE06 input sets nosym .true., so its `input_qe_hse_nc_nkpt` "
                       f"{v(sy, 'input_qe_hse_nc_nkpt')} counts the `{mesh}` mesh points reduced by time reversal only"
                       + "".join(f"; {o}, on the same mesh, uses its crystal symmetry ({v(o, 'input_qe_hse_nc_nkpt')})"
                                 for o in same_mesh) + ".")
        return out
    if gi == 2:
        ibz = [sy for sy in SYSTEMS if flags["kptopt"][sy] == "1"]
        full = [sy for sy in SYSTEMS if flags["kptopt"][sy] == "3"]
        routes = {}
        for sy in SYSTEMS:
            routes.setdefault(CHAIN[sy]["route"].split(":")[0], []).append(sy)
        return [f"`input_abinit_nscf_nkpt` counts the full BZ (kptopt 3) for {', '.join(full)}, and the IBZ (kptopt 1) "
                f"for {', '.join(ibz)} (linear optics only).",
                "Routes (level_of_theory of `input_abinit_ngkpt`; names as in validation/optic_wfk_route/RESULT.md): "
                + "; ".join(f"{r_} for {', '.join(v_)}" for r_, v_ in routes.items()) + "."]
    if gi == 3:
        return ["The frequency grid is k x `input_optic_domega`, k = 1 ... `input_optic_frequency_points`, below "
                "`input_optic_maxomega`."]
    if gi == 4:
        return ["`input_abinit_dfpt_eps_nkpt` counts the half BZ (kptopt 2) of `input_abinit_ngkpt`; "
                "`input_abinit_dfpt_eps_dfpt_sciss` = `input_optic_scissor`."]
    if gi == 6:
        return ["Every run adds the Ewald uniform-field correction (option E2 of analysis/pyscf_prod_20261126/DESIGN.md "
                "6.3; see the rows' level_of_theory); its field is a per-run vector, not a table entry."]
    return []


def table_md(rows, flags):
    by = {(r["system"], r["quantity"]): r for r in rows}
    cols = SYSTEMS
    out = ["# SI Table S2 (draft): computational settings of record", "",
           "Generated by `analysis/s2_20261203/inputs/make_input_rows.py`; do not edit by hand.", "",
           "Every cell is one candidate row of `analysis/s2_20261203/inputs/candidate_rows.csv`: the cell in row "
           "*quantity* and column *system* is the value of the row (system, quantity); a value in the column **all** is "
           "the row (all, quantity), which holds for every system of that stage (the row's note names them). In the "
           "TeX build each cell becomes `\\rv{key}` of that row once the rows are appended; a dash means the stage does "
           "not exist for that system. Units: the column `unit` of the row. KDP_c_midH (mid-H saddle-point reference) is "
           "SI only (D-6). The notes under each group are text: a value a note prints (in backticks) is the value of the "
           "row it names, and the quantity names in backticks are row quantities.", ""]
    for gi, (title, qs) in enumerate(TABLE_GROUPS):
        out += [f"## {title}", "", "| quantity | unit | all | " + " | ".join(cols) + " |",
                "|---|---|---|" + "---|" * len(cols)]
        for q in qs:
            unit = next(r["unit"] for r in rows if r["quantity"] == q)
            a = by.get(("all", q))
            cells = [f"`{a['value']}`" if a else ""] + [f"`{by[(s, q)]['value']}`" if (s, q) in by else
                                                         ("" if a else "-") for s in cols]
            out.append(f"| `{q}` | {unit} | " + " | ".join(cells) + " |")
        notes = table_notes(gi, by, flags)
        if notes:
            out += ["", "Notes:", ""] + [f"- {n_}" for n_ in notes]
        out.append("")
    out += ["Row keys: system = column header (or `all`), quantity = first column. Source files, md5 and the result "
            "rows each setting fed are in the row's source_file and note.", ""]
    return "\n".join(out)


def build(args, commit):
    recs = summary(args.root)
    F = Files(args.root, args.archive)
    gen_md5 = hashlib.md5(open(os.path.join(HERE, F_GEN), "rb").read()).hexdigest()
    p = os.path.join(HERE, F_CHK)
    chk_md5 = hashlib.md5(open(p, "rb").read()).hexdigest() if os.path.exists(p) else "0" * 32
    R = build_rows(F, recs, gen_md5, chk_md5)
    rows = ordered(R.rows)
    csv_text = to_csv(rows, commit, recs)
    mp = {"generator": {"file": f"{REL}/{F_GEN}", "md5": gen_md5}, "summary_csv": {"lines_pinned": SUMMARY_LINES,
          "md5_first_lines": SUMMARY_MD5}, "files_read": {k: F.md5(k) for k in sorted(F.used)},
          "rows": sorted(R.map, key=lambda m: (ORDER.index(m["quantity"]), (["all"] + SYSTEMS).index(m["system"])))}
    map_text = json.dumps(mp, indent=1, sort_keys=True) + "\n"
    return csv_text, map_text, readme_block(rows, F), table_md(rows, R.flags), rows, F


def current_commit(path):
    with open(path, newline="", encoding="ascii") as f:
        recs = list(csv.reader(f))
    vals = {r[7] for r in recs[1:]}
    if len(vals) != 1:
        stop(f"{F_CSV}: git_commit is not one value: {sorted(vals)}")
    return vals.pop()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=os.path.normpath(os.path.join(HERE, "..", "..", "..")))
    ap.add_argument("--archive", default=ARCH_ABS)
    ap.add_argument("--table", default=None, help="path of TableS2_settings.md (default <root>/" + F_TABLE + ")")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--check", action="store_true")
    g.add_argument("--commit", metavar="HASH")
    g.add_argument("--list-files", action="store_true")
    args = ap.parse_args()
    tpath = args.table or os.path.join(args.root, F_TABLE)
    if args.list_files:
        recs = summary(args.root)
        F = Files(args.root, args.archive, pins=False)
        build_rows(F, recs, "0" * 32, "0" * 32)
        for k in F.used:
            print(k, F.md5(k))
        return
    if args.commit:
        h = args.commit
        if not re.fullmatch(r"[0-9a-f]{7,40}", h):
            stop("bad hash")
        if subprocess.run(["git", "-C", args.root, "cat-file", "-e", f"{h}^{{commit}}"]).returncode:
            stop(f"{h} is not a commit")
        bad = []
        for k, m in sorted(PINS.items()):
            if k.startswith("R:"):
                q = subprocess.run(["git", "-C", args.root, "show", f"{h}:{k[2:]}"], capture_output=True)
                if q.returncode or md5b(q.stdout) != m:
                    bad.append(k[2:])
        for fn in (F_GEN, F_CHK):
            q = subprocess.run(["git", "-C", args.root, "show", f"{h}:{REL}/{fn}"], capture_output=True)
            if q.returncode or md5b(q.stdout) != md5b(open(os.path.join(HERE, fn), "rb").read()):
                bad.append(f"{REL}/{fn}")
        if bad:
            stop(f"commit {h} lacks or differs in: " + ", ".join(bad))
        csv_text, map_text, block, table, rows, F = build(args, h)
        open(os.path.join(HERE, F_CSV), "w", newline="").write(csv_text)
        print(f"commit {h} holds every cited repo file with its pinned md5; stamped git_commit = {h} in {F_CSV}")
        return
    if args.check:
        c = current_commit(os.path.join(HERE, F_CSV))
        csv_text, map_text, block, table, rows, F = build(args, c)
        bad = []
        if open(os.path.join(HERE, F_CSV), "rb").read() != csv_text.encode():
            bad.append(F_CSV)
        if open(os.path.join(HERE, F_MAP), "rb").read() != map_text.encode():
            bad.append(F_MAP)
        old, new = readme_with(block)
        if old != new:
            bad.append(F_README + " row table")
        if open(tpath, "rb").read() != table.encode():
            bad.append(F_TABLE)
        if bad:
            stop("check FAILED, differs from the regeneration: " + ", ".join(bad))
        print(f"check OK: {F_CSV} ({len(rows)} rows, git_commit {c}), {F_MAP}, the README row table and {F_TABLE} "
              f"equal the regeneration; {len(F.used)} files read, each with its pinned md5")
        return
    csv_text, map_text, block, table, rows, F = build(args, PENDING)
    open(os.path.join(HERE, F_CSV), "w", newline="").write(csv_text)
    open(os.path.join(HERE, F_MAP), "w").write(map_text)
    old, new = readme_with(block)
    if new is not None:
        open(os.path.join(HERE, F_README), "w", encoding="utf-8").write(new)
    open(tpath, "w").write(table)
    print(f"wrote {F_CSV} ({len(rows)} rows, md5 {md5b(csv_text.encode())}), {F_MAP}, {F_TABLE}"
          + (", README row table" if new is not None else " (no README yet)") + f"; {len(F.used)} files read")


if __name__ == "__main__":
    main()
