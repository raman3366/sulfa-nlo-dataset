#!/usr/bin/env python3
"""make_linear_rows.py -- S2 linear track (2 Dec 2026): candidate results/summary.csv rows for the linear optics of
record. Post-processing only: arithmetic and 3x3 diagonalisation on existing, md5-checked JSONs (no optic, DFT or
phonon run).

Rows (systems KDP_a_Fdd2, KDP_b_ice, SA_NO3, SA_H2PO4, SA_ClO4 (A8 nbs2024), SA_Cl (V4), SA_SO4 (V4); KDP_c_midH SI only):
  1. principal n1 <= n2 <= n3 at 1064, 532, 546, 1550 nm and static (the lowest optic frequency, 0.008163 eV), with the
     principal-axis directions in the calculation frame in the note; Delta n at 546 / 1550 nm and static where no row
     exists; IPA eps_inf principal values; KDP_c Delta n at 1064 / 532 nm;
  2. Delta n(1064 / 532 nm) + lattice term, all on the ar1083 / A8 Delta n of record (D-2);
  3. Delta n(1064) scissor -/+0.3 eV sensitivity (the format of L353 / L548);
  4. Delta n band-convergence rows (SA_Cl ruling 2A, SA_SO4, the polar salts' doubling and x1.333 steps).
Sources: results[0].linear.at.<point> of the optic analysis JSONs of record; the 1550 nm blocks of
analysis/s2_20261202/linear/out/lin1550_s2.json (lin1550_s2.py on the archived linopt files) or, for SA_Cl / SA_SO4, of
their existing optic_hse_lin1550.json; the Gamma-phonon JSONs (eps_ion); the -/+0.3 eV and band-scan analysis JSONs.
Every input is md5-checked (INPUTS); results/summary.csv (append-only) is checked on its first 624 lines.

usage (from any directory; paths are resolved from this file):
  python3 -B make_linear_rows.py             write candidate_rows.csv, candidate_rows_map.json and README.md here
  python3 -B make_linear_rows.py --check     regenerate in memory and compare byte for byte with the three files
                                             (git_commit column of candidate_rows.csv excepted); exit 1 on a difference
  python3 -B make_linear_rows.py --commit H  --check, then verify that commit H holds every cited repo file with the
                                             cited md5 (summary.csv: its first 624 lines), then stamp git_commit = H
"""
import argparse
import csv
import hashlib
import io
import json
import math
import os
import re
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
REL = "analysis/s2_20261202/linear"
GEN = f"{REL}/make_linear_rows.py"
F_CSV, F_MAP, F_README = "candidate_rows.csv", "candidate_rows_map.json", "README.md"
DATE = "2026-12-02"
PENDING = "PENDING_COMMIT"
SUMMARY, SUMMARY_LINES, SUMMARY_MD5 = "results/summary.csv", 624, "dd238c49e0b1cae8fec84ceb8dc2ffe8"
LIN1550 = f"{REL}/out/lin1550_s2.json"
GONOGO = "reports/gonogo/GONOGO_TABLE.csv"
A1 = "reports/s2_20261202/inventory/A1_linear_rows.md"

INPUTS = {
    "results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json": "6105ddfb9904e666df1650fbcf0dee54",
    "results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_minus300meV_analysis.json": "9cec87e9be99cb683cbadaa944e32541",
    "results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_plus300meV_analysis.json": "b68b66c7bd7bd043e8a5cf8af356e746",
    "results/stage3/KDP_b_ice/production_ar1083/optic_hse_analysis.json": "eeae75c74237faaae119a87ee484a1a8",
    "results/stage3/KDP_b_ice/production_ar1083/optic_hse_minus300meV_analysis.json": "55aa42b894576f8b753a95f61cc344e4",
    "results/stage3/KDP_b_ice/production_ar1083/optic_hse_plus300meV_analysis.json": "f65264e60613b51a1ea462a7a149ed9b",
    "results/stage3/KDP_c_midH/production_ar1083/optic_hse_analysis.json": "44048ef45aba5d90007a61d2e752ba97",
    "results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json": "81730d4eb02993f24fc9bddac0eae84f",
    "results/stage3/SA_NO3/production_ar1083/optic_hse_minus300meV_analysis.json": "3e10a96f4b2291659fcebb2f95b1f1b4",
    "results/stage3/SA_NO3/production_ar1083/optic_hse_plus300meV_analysis.json": "bc4fd850ee96b196f32cb2e2cff0a483",
    "results/stage3/SA_NO3/production_ar1083/optic_hse_nbs462_analysis.json": "19e2c66bfe0cb964c7987df5cb994baa",
    "results/stage3/SA_NO3/production_ar1083/optic_hse_nbs693_analysis.json": "3f46432dbee80afab1e732d986af9c1f",
    "results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json": "0c13fb5e0abc66ad406da2b81caf1025",
    "results/stage3/SA_H2PO4/production_ar1083/optic_hse_minus300meV_analysis.json": "887628f391610d0493c79ce24f8d6d23",
    "results/stage3/SA_H2PO4/production_ar1083/optic_hse_plus300meV_analysis.json": "33eca53ada55173c29b9155399862545",
    "results/stage3/SA_H2PO4/production_ar1083/optic_hse_nbs506_analysis.json": "d43572db133bc6a4ae218af474031571",
    "results/stage3/SA_H2PO4/production_ar1083/optic_hse_nbs759_analysis.json": "06635efdaa7d05dd4f3a3bde8d299fef",
    "results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json": "ae795c508b81b16c3b86f76f0c9f9b65",
    "results/stage3/SA_ClO4/a8_ar1083/optic_hse_minus300meV_nbs2024_analysis.json": "c1e3fbc51e6939d9ab1044fb41bfff29",
    "results/stage3/SA_ClO4/a8_ar1083/optic_hse_plus300meV_nbs2024_analysis.json": "e43233dea57b777ba339ca9966b85253",
    "results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1012_analysis.json": "c21db3b42e8aada525cfcab92027f6d9",
    "results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1518_analysis.json": "f27155e5245f2b3fbfe78d0a989f65cc",
    "results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_analysis.json": "e85efcea4b554de375b7bb42d5302de5",
    "results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_lin1550.json": "e63f13d214e589962cc8f4517fe3f003",
    "results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_nbs1224_analysis.json": "6c62de5400778ffedf2334996cf5113b",
    "results/stage3/SA_Cl/msi_reruns_ar1083/band_check_linear.json": "9be6ec74b64c05bd056bdcfab65b893e",
    "results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_analysis.json": "c6a6cf8106af649fdc07a2a6e4be3913",
    "results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_lin1550.json": "fdd0e08e8c4a55f6fc3220d4c8f1a7dd",
    "results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_nbs1368_analysis.json": "da5f089399fe82b7108cf36ac10e4109",
    "results/stage3/SA_SO4/msi_reruns_ar1083/band_check_linear.json": "66cca5a2ba7b8ad49cde93474cffe4b5",
    "results/stage2/KDP_a_Fdd2/scissor_nc.json": "fd09be471d14c40694825f5cc6cbb575",
    "results/stage2/KDP_b_ice/scissor_nc.json": "0fc2dfa514e319fda4f547cd10e5a660",
    "results/stage2/KDP_c_midH/scissor_nc.json": "e8d126893743a54c08623c52a86f1684",
    "results/stage2/SA_NO3/scissor_nc.json": "50481a5951658ffa7f858c3721b72183",
    "results/stage2/SA_H2PO4/scissor_nc.json": "ae4f010a8c3393f0edb85c002a13fd66",
    "results/stage2/SA_ClO4/scissor_nc.json": "27801a01c0757b71f125b9cb8bd5cafd",
    "results/stage2/SA_Cl/scissor_nc.json": "904da1899081cf62ec8bbc34b6fb1a71",
    "results/stage2/SA_SO4/scissor_nc.json": "d768d38b395616427d1b14c0365dffc0",
    "systems/KDP_a_Fdd2/system_info.json": "6a781aaa43daf9916e8f69f4b0380b85",
    "systems/KDP_b_ice/system_info.json": "1b1b930633befca7d97003354899b746",
    "systems/KDP_c_midH/system_info.json": "fc38080b4d956d56d0679b7f5755b339",
    "systems/SA_NO3/system_info.json": "63a10d7933937f20395289163618626c",
    "systems/SA_H2PO4/system_info.json": "872218ebd214a1652c82653ed9866bac",
    "stage_a/nb22/SA_ClO4/system_info.json": "d81f4892b57b6dadd15a5bd6515d4369",
    "stage_v4/nb6/SA_Cl/system_info.json": "97b2a374078692560f123ec687534d3b",
    "stage_v4/nb6/SA_SO4/system_info.json": "c57af2ebf95ccf7719e2c27f9112b35b",
    "validation/ph_rescue_20261119/results/KDP_a_Fdd2/KDP_a_Fdd2_ph_gamma_analysis.json": "d6f4706aef70aea1e807ec92721f4c9b",
    "validation/ph_rescue_20261119/results/KDP_b_ice/KDP_b_ice_ph_gamma_analysis.json": "b867ad484717cdb954675f6ddbe02200",
    "results/stage4/SA_NO3/b5_gamma/SA_NO3_ph_gamma_analysis.json": "2bd41199279f7067553633921c9ccfd6",
    "results/stage4/SA_H2PO4/b5_gamma/SA_H2PO4_ph_gamma_analysis.json": "89df86eed7581e405bd65b9c36203fdd",
    "results/stage4/SA_ClO4/b5_gamma/SA_ClO4_ph_gamma_analysis.json": "c9535555cc3c8df17efc8c9157dccdb2",
    "validation/optic1083/reruns/scan_SA_NO3_ar1083_steps.json": "91769996483919287410e46524297de2",
    "validation/optic1083/reruns/scan_SA_H2PO4_ar1083_steps.json": "4c2e3d917d6d85f0ee9c17537a9aa679",
    "validation/optic1083/a8/w1/scan_SA_ClO4_a8_steps.json": "804373ccd5779e4fadf63162495710d6",
    "reports/item36_20261129/c/c1_lin/lin1550.json": "3322e25c6b754b479c1066a018fea17f",
    GONOGO: "f5ef9b1777bda8838101298b8d4d0f1e",
    A1: "7cbbe444a24e05efe3f035785b33d021",
    "results/ERRATA.md": "9a75b375831552779ba4aa3bee4ea8d8",
    "scripts/optic_analysis.py": "f0726aba799e893061f3ff2c8b2d96e2",
    "tools/optic_nan_check.py": "e0d17c332e464418cdc17dec2a05d9d4",
    f"{REL}/lin1550_s2.py": "d9ca7c111a0c24fca30e0bb17cb929b8",
    LIN1550: "e67dc8546f6e3a9a731d9de0045a16b8",
}

# rows of summary.csv used (physical line number: system, quantity, value); checked before anything is computed
CITED = {
    167: ("KDP_a_Fdd2", "Delta_n_1064nm_production_ar1083", "0.05126"),
    168: ("KDP_a_Fdd2", "Delta_n_532nm_production_ar1083", "0.05257"),
    200: ("KDP_b_ice", "Delta_n_1064nm_production_ar1083", "0.03850"),
    201: ("KDP_b_ice", "Delta_n_532nm_production_ar1083", "0.03925"),
    183: ("SA_NO3", "Delta_n_1064nm_production_ar1083", "0.18783"),
    184: ("SA_NO3", "Delta_n_532nm_production_ar1083", "0.20499"),
    185: ("SA_NO3", "Delta_n_static_IPA_production_ar1083", "0.18281"),
    172: ("SA_H2PO4", "Delta_n_1064nm_production_ar1083", "0.14303"),
    173: ("SA_H2PO4", "Delta_n_532nm_production_ar1083", "0.15624"),
    174: ("SA_H2PO4", "Delta_n_static_IPA_production_ar1083", "0.13926"),
    326: ("SA_ClO4", "Delta_n_1064nm_a8_ar1083", "0.13034"),
    327: ("SA_ClO4", "Delta_n_532nm_a8_ar1083", "0.14793"),
    328: ("SA_ClO4", "Delta_n_static_IPA_a8_ar1083", "0.12539"),
    349: ("SA_Cl", "Delta_n_1064nm_v4_ar1083", "0.20690"),
    350: ("SA_Cl", "Delta_n_532nm_v4_ar1083", "0.22843"),
    351: ("SA_Cl", "Delta_n_1550nm_v4_ar1083", "0.20359"),
    352: ("SA_Cl", "Delta_n_static_IPA_v4_ar1083", "0.20073"),
    353: ("SA_Cl", "Delta_n_1064nm_scissor_sensitivity_v4_ar1083", "+4.3/-3.9"),
    354: ("SA_Cl", "nband_sum_scan_abs_change_Delta_n_1064nm_816_1632_v4_ar1083", "-0.00853"),
    544: ("SA_SO4", "Delta_n_1064nm_v4_ar1083", "0.13867"),
    545: ("SA_SO4", "Delta_n_532nm_v4_ar1083", "0.15714"),
    546: ("SA_SO4", "Delta_n_1550nm_v4_ar1083", "0.13586"),
    547: ("SA_SO4", "Delta_n_static_IPA_v4_ar1083", "0.13345"),
    548: ("SA_SO4", "Delta_n_1064nm_scissor_sensitivity_v4_ar1083", "+5.1/-4.6"),
    549: ("SA_SO4", "nband_sum_scan_abs_change_Delta_n_1064nm_912_1824_v4_ar1083", "-0.00346"),
    214: ("KDP_a_Fdd2", "Delta_n_static_DFPT_hse", "0.04526"),
    221: ("KDP_c_midH", "Delta_n_static_DFPT_hse", "0.04846"),
    224: ("KDP_b_ice", "Delta_n_static_DFPT_hse", "0.03931"),
    263: ("KDP_c_midH", "Gamma_imaginary_modes_QE_ph", "-561.8/-535.6/-535.5"),
    285: ("KDP_a_Fdd2", "eps_ion_1064nm_QE_ph_xx_yy_zz", "-0.03740/-0.03649/-0.00839"),
    286: ("KDP_a_Fdd2", "Delta_n_lattice_term_1064nm_QE_ph", "-0.00891"),
    287: ("KDP_a_Fdd2", "Delta_n_lattice_term_532nm_QE_ph", "-0.00213"),
    300: ("KDP_b_ice", "eps_ion_1064nm_QE_ph_xx_yy_zz", "-0.03623/-0.03649/-0.00849"),
    301: ("KDP_b_ice", "Delta_n_lattice_term_1064nm_QE_ph", "-0.00898"),
    302: ("KDP_b_ice", "Delta_n_lattice_term_532nm_QE_ph", "-0.00215"),
    369: ("SA_NO3", "eps_ion_1064nm_QE_ph_xx_yy_zz_xz", "-0.007926/-0.009007/-0.014535/-0.001012"),
    370: ("SA_NO3", "Delta_n_lattice_term_1064nm_QE_ph", "-0.000201"),
    371: ("SA_NO3", "Delta_n_lattice_term_532nm_QE_ph", "-0.000043"),
    388: ("SA_H2PO4", "eps_ion_1064nm_QE_ph_xx_yy_zz_xz", "-0.023728/-0.010724/-0.013846/-0.002763"),
    389: ("SA_H2PO4", "Delta_n_lattice_term_1064nm_QE_ph", "-0.000495"),
    390: ("SA_H2PO4", "Delta_n_lattice_term_532nm_QE_ph", "-0.000082"),
    346: ("SA_ClO4", "eps_ion_1064nm_QE_ph_xx_yy_zz_xz", "-0.008259/-0.008162/-0.007066/0.000876"),
    347: ("SA_ClO4", "Delta_n_lattice_term_1064nm_QE_ph", "-0.000034"),
    348: ("SA_ClO4", "Delta_n_lattice_term_532nm_QE_ph", "-0.000009"),
    189: ("SA_NO3", "max_abs_d_1064nm_scissor_sensitivity_production_ar1083", "+13.8/-11.8"),
    190: ("KDP_a_Fdd2", "d36_1064nm_scissor_sensitivity_production_ar1083", "+9.6/-8.4"),
    195: ("SA_H2PO4", "max_abs_d_1064nm_scissor_sensitivity_production_ar1083", "+11.2/-9.5"),
    202: ("KDP_b_ice", "d36_1064nm_scissor_sensitivity_production_ar1083", "+9.6/-8.6"),
    330: ("SA_ClO4", "max_abs_d_1064nm_scissor_sensitivity_a8_ar1083", "+2.3/-3.7"),
    191: ("SA_NO3", "nband_sum_scan_rel_change_max_abs_d_1064nm_ar1083", "2.41"),
    196: ("SA_H2PO4", "nband_sum_scan_rel_change_max_abs_d_1064nm_ar1083", "4.05"),
    322: ("SA_ClO4", "nband_sum_scan_rel_change_max_abs_d_1064nm_a8_ar1083", "19.15"),
    543: ("SA_NO3", "Delta_n_546nm_apparent_principal_cuts_production_ar1083", "0.01572/0.18800/0.20372"),
    569: ("SA_NO3", "Delta_n_1550nm_optB88geom_ar1083", "0.18864"),
    595: ("SA_NO3", "Delta_n_1064nm_delta_geom_O1_optB88geom_ar1083", "+1.88"),
}

LOT_FIX = ("PBE+D3(BJ) vc-relaxed geometry",
           "PBE+D3(BJ) fixed-cell relaxed geometry at the X-ray cell (results/ERRATA.md, 27 Nov 2026)")
KDP_C_LOT = ("ABINIT 10.8.3 optic (IPA, length gauge), do_antiresonant .FALSE.; NC HSE scissor 0.065344 Ha (1.7781 eV; "
             "results/stage2/KDP_c_midH/scissor_nc.json); nband_sum 440; k 6x6x6; ecut 42 Ha; broadening 0.002 Ha; "
             "PBE+D3(BJ) geometry; DDK from the archived EVK files; KDP tetragonal calculation frame x||a, y||b, z||c "
             "(I-42d; principal axes)")

POINTS = [("1064", "1064nm"), ("532", "532nm"), ("546", "546nm"), ("1550", "1550nm"), ("lowest_omega", "static_IPA")]

SYS = [
    dict(name="KDP_a_Fdd2", proto="production_ar1083", base=167, kind="ortho", si_only=False,
         json="results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json",
         info="systems/KDP_a_Fdd2/system_info.json", rows={"1064": 167, "532": 168},
         run="piserver:/data/runs/ar1083/KDP_a_Fdd2/production_ar1083, ARM64 optic f311c739, 1 rank",
         archive="/root/sulfa-nlo-archive/piserver/ar1083/KDP_a_Fdd2/production_ar1083", sums="MD5SUMS d1123779",
         labels=("x (a_o)", "y (b_o)", "z (c)"), src1550="lin",
         frame="Fdd2 calculation frame x||a_o, y||b_o, z||c (a_o, b_o along the tetragonal [110], [-110]); point "
               "group mm2: Re eps diagonal, principal axes = x, y, z"),
    dict(name="KDP_b_ice", proto="production_ar1083", base=200, kind="ortho", si_only=False,
         json="results/stage3/KDP_b_ice/production_ar1083/optic_hse_analysis.json",
         info="systems/KDP_b_ice/system_info.json", rows={"1064": 200, "532": 201},
         run="piserver:/data/runs/ar1083/KDP_b_ice/production_ar1083, ARM64 optic f311c739, 1 rank",
         archive="/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083", sums="MD5SUMS 278eb9f9",
         labels=("x (a)", "y (b)", "z (c)"), src1550="lin",
         frame="orthorhombic P2_12_12_1 calculation frame x||a, y||b, z||c of the KDP cell (7.4521 x 7.4521 x 6.974 A; "
               "the 'KDP tetragonal frame' of row L200, see the note of L222); point group 222: Re eps diagonal, "
               "principal axes = x, y, z"),
    dict(name="KDP_c_midH", proto="production_ar1083", base=None, kind="uni", si_only=True,
         json="results/stage3/KDP_c_midH/production_ar1083/optic_hse_analysis.json",
         info="systems/KDP_c_midH/system_info.json", rows={},
         run="piserver:/data/runs/ar1083/KDP_c_midH/production_ar1083, ARM64 optic f311c739, 1 rank (16 Nov)",
         archive="/root/sulfa-nlo-archive/piserver/ar1083/KDP_c_midH/production_ar1083", sums="MD5SUMS ce5cfec0",
         labels=("x (a)", "y (b)", "z (c)"), src1550="lin",
         frame="tetragonal calculation frame x||a, y||b, z||c (I-42d); point group -42m: Re eps diagonal with "
               "eps_xx = eps_yy (uniaxial, optic axis z)"),
    dict(name="SA_NO3", proto="production_ar1083", base=183, kind="mono", si_only=False,
         json="results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json",
         info="systems/SA_NO3/system_info.json", rows={"1064": 183, "532": 184, "lowest_omega": 185},
         run="snlo-s1:/data/runs/ar1083/SA_NO3/production_ar1083, optic c038e3cd, 4 ranks",
         archive="/root/sulfa-nlo-archive/skdt/s1/ar1083/SA_NO3/production_ar1083", sums="MD5SUMS 218a4181",
         src1550="lin"),
    dict(name="SA_H2PO4", proto="production_ar1083", base=172, kind="mono", si_only=False,
         json="results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json",
         info="systems/SA_H2PO4/system_info.json", rows={"1064": 172, "532": 173, "lowest_omega": 174},
         run="msi:/data/runs/ar1083/SA_H2PO4/production_ar1083, optic c038e3cd, 1 rank",
         archive="/root/sulfa-nlo-archive/msi/ar1083/SA_H2PO4/production_ar1083", sums="MD5SUMS cdf0b9d5",
         src1550="lin"),
    dict(name="SA_ClO4", proto="a8_ar1083", base=326, kind="mono", si_only=False,
         json="results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json",
         info="stage_a/nb22/SA_ClO4/system_info.json", rows={"1064": 326, "532": 327, "lowest_omega": 328},
         run="snlo-s4:/data/runs/conv/nb22/SA_ClO4/a8/runs, optic c038e3cd, 1 rank per job; analysis "
             "msi:/data/runs/validation/optic1083/reruns/analysis_SA_ClO4_a8w2",
         archive="/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs", sums="MD5SUMS.w1 e0c875db",
         src1550="lin"),
    dict(name="SA_Cl", proto="v4_ar1083", base=349, kind="ortho", si_only=False,
         json="results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_analysis.json",
         info="stage_v4/nb6/SA_Cl/system_info.json", rows={"1064": 349, "532": 350, "1550": 351, "lowest_omega": 352},
         run="msi:/data/runs/v4_reruns/SA_Cl/run/optic_hse, optic c038e3cd, 1 rank; analysis "
             "msi:/data/runs/v4_reruns/SA_Cl_ana_20261127",
         archive="/root/sulfa-nlo-archive/msi/v4_reruns/SA_Cl/run", sums="MD5SUMS ac09f39d",
         labels=("a (x)", "b (y)", "c (z)"),
         src1550=("results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_lin1550.json", ["linear", "at", "1550"]),
         frame="calculation frame x||a, y||b, z||c (a 7.4608, b 7.7278, c 31.694 A, the CIF's Pbnb setting of space "
               "group 56); point group mmm: Re eps diagonal, principal axes = a, b, c"),
    dict(name="SA_SO4", proto="v4_ar1083", base=544, kind="ortho", si_only=False,
         json="results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_analysis.json",
         info="stage_v4/nb6/SA_SO4/system_info.json", rows={"1064": 544, "532": 545, "1550": 546, "lowest_omega": 547},
         run="msi:/data/runs/v4_reruns/SA_SO4/run/optic_hse, optic c038e3cd, 1 rank; analysis "
             "msi:/data/runs/v4_reruns/SA_SO4_ana_20261129",
         archive="/root/sulfa-nlo-archive/msi/v4_reruns/SA_SO4/run", sums="MD5SUMS fef9a8c7",
         labels=("a (x)", "b (y)", "c (z)"),
         src1550=("results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_lin1550.json", ["linear", "at", "1550"]),
         frame="calculation frame x||a, y||b, z||c (a 9.6543, b 9.7591, c 18.579 A, Pbcn, space group 60); point "
               "group mmm: Re eps diagonal, principal axes = a, b, c"),
]
BYNAME = {S["name"]: S for S in SYS}

# Delta n(lambda) + lattice term (item 3): phonon JSON, the lattice-term rows (1064, 532) and the eps_ion row
LATTICE = {
    "KDP_a_Fdd2": dict(ph="validation/ph_rescue_20261119/results/KDP_a_Fdd2/KDP_a_Fdd2_ph_gamma_analysis.json",
                       term={"1064": 286, "532": 287}, eps_row=285, mode="diag_a"),
    "KDP_b_ice": dict(ph="validation/ph_rescue_20261119/results/KDP_b_ice/KDP_b_ice_ph_gamma_analysis.json",
                      term={"1064": 301, "532": 302}, eps_row=300, mode="diag_b"),
    "SA_NO3": dict(ph="results/stage4/SA_NO3/b5_gamma/SA_NO3_ph_gamma_analysis.json",
                   term={"1064": 370, "532": 371}, eps_row=369, mode="full"),
    "SA_H2PO4": dict(ph="results/stage4/SA_H2PO4/b5_gamma/SA_H2PO4_ph_gamma_analysis.json",
                     term={"1064": 389, "532": 390}, eps_row=388, mode="full"),
    "SA_ClO4": dict(ph="results/stage4/SA_ClO4/b5_gamma/SA_ClO4_ph_gamma_analysis.json",
                    term={"1064": 347, "532": 348}, eps_row=346, mode="full"),
}
# scissor -/+0.3 eV analysis JSONs (item 4)
SCISSOR = {
    "KDP_a_Fdd2": ("results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_minus300meV_analysis.json",
                   "results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_plus300meV_analysis.json", 190),
    "KDP_b_ice": ("results/stage3/KDP_b_ice/production_ar1083/optic_hse_minus300meV_analysis.json",
                  "results/stage3/KDP_b_ice/production_ar1083/optic_hse_plus300meV_analysis.json", 202),
    "SA_NO3": ("results/stage3/SA_NO3/production_ar1083/optic_hse_minus300meV_analysis.json",
               "results/stage3/SA_NO3/production_ar1083/optic_hse_plus300meV_analysis.json", 189),
    "SA_H2PO4": ("results/stage3/SA_H2PO4/production_ar1083/optic_hse_minus300meV_analysis.json",
                 "results/stage3/SA_H2PO4/production_ar1083/optic_hse_plus300meV_analysis.json", 195),
    "SA_ClO4": ("results/stage3/SA_ClO4/a8_ar1083/optic_hse_minus300meV_nbs2024_analysis.json",
                "results/stage3/SA_ClO4/a8_ar1083/optic_hse_plus300meV_nbs2024_analysis.json", 330),
}
# band steps (item 5): (system, from-JSON, nband from, nband to, kind, scan JSON, L of the row whose note it replaces)
BANDS = [
    ("SA_Cl", "results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_nbs1224_analysis.json", 1224, 1632, "rule",
     "results/stage3/SA_Cl/msi_reruns_ar1083/band_check_linear.json", 354),
    ("SA_SO4", "results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_nbs1368_analysis.json", 1368, 1824, "rule",
     "results/stage3/SA_SO4/msi_reruns_ar1083/band_check_linear.json", 549),
    ("SA_NO3", "results/stage3/SA_NO3/production_ar1083/optic_hse_nbs462_analysis.json", 462, 924, "doubling",
     "validation/optic1083/reruns/scan_SA_NO3_ar1083_steps.json", 191),
    ("SA_H2PO4", "results/stage3/SA_H2PO4/production_ar1083/optic_hse_nbs506_analysis.json", 506, 1012, "doubling",
     "validation/optic1083/reruns/scan_SA_H2PO4_ar1083_steps.json", 196),
    ("SA_ClO4", "results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1012_analysis.json", 1012, 2024, "doubling",
     "validation/optic1083/a8/w1/scan_SA_ClO4_a8_steps.json", 322),
    ("SA_NO3", "results/stage3/SA_NO3/production_ar1083/optic_hse_nbs693_analysis.json", 693, 924, "rule",
     "validation/optic1083/reruns/scan_SA_NO3_ar1083_steps.json", 191),
    ("SA_H2PO4", "results/stage3/SA_H2PO4/production_ar1083/optic_hse_nbs759_analysis.json", 759, 1012, "rule",
     "validation/optic1083/reruns/scan_SA_H2PO4_ar1083_steps.json", 196),
    ("SA_ClO4", "results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1518_analysis.json", 1518, 2024, "rule",
     "validation/optic1083/a8/w1/scan_SA_ClO4_a8_steps.json", 322),
]
SCAN_LIST = {"SA_NO3": "231/462/693/924", "SA_H2PO4": "253/506/759/1012", "SA_ClO4": "1012/1518/2024"}


# ------------------------------------------------------------------------------------------------ helpers
def stop(msg):
    sys.exit(f"[make_linear_rows] STOP: {msg}")


def md5b(b):
    return hashlib.md5(b).hexdigest()


def md5(rel):
    with open(os.path.join(REPO, rel), "rb") as f:
        return md5b(f.read())


def m8(rel):
    return INPUTS[rel][:8] if rel in INPUTS else md5(rel)[:8]


_J = {}


def J(rel):
    if rel not in _J:
        if rel not in INPUTS:
            stop(f"{rel} is not in INPUTS")
        with open(os.path.join(REPO, rel)) as f:
            _J[rel] = json.load(f)
    return _J[rel]


def R(rel):
    return J(rel)["results"][0]


def f5(x):
    return f"{x:.5f}"


def tensor(b):
    e = b["re_eps"]
    M = np.zeros((3, 3))
    for k, (i, j) in {"xx": (0, 0), "yy": (1, 1), "zz": (2, 2), "yz": (1, 2), "xz": (0, 2), "xy": (0, 1)}.items():
        M[i, j] = M[j, i] = e[k]
    return M


def check_block(b, what):
    """numpy eigh of re_eps reproduces principal_eps, n_principal and delta_n of the block; returns the largest dev"""
    w = np.linalg.eigvalsh(tensor(b))
    n = np.sqrt(w)
    dev = max(float(np.max(np.abs(w - np.array(b["principal_eps"])))),
              float(np.max(np.abs(n - np.array(b["n_principal"])))),
              abs(float(n[-1] - n[0]) - b["delta_n"]),
              abs(b["n_principal"][2] - b["n_principal"][0] - b["delta_n"]))
    if dev > 1e-12:
        stop(f"{what}: eigh of re_eps differs from the block by {dev}")
    if not all(np.isfinite(list(b["re_eps"].values()) + b["principal_eps"] + b["n_principal"])):
        stop(f"{what}: non-finite values")
    return dev


def devtxt(dev):
    return "exactly" if dev == 0.0 else f"within {dev:.0e}"


def fold(a):
    while a <= -90.0:
        a += 180.0
    while a > 90.0:
        a -= 180.0
    return a


def c_angle(S):
    """angle of the c axis from +z toward +x in the calculation frame (from system_info conventional_lattice_A)"""
    c = J(S["info"])["frame"]["conventional_lattice_A"][2]
    if abs(c[1]) > 1e-9:
        stop(f"{S['name']}: c has a y component")
    return math.degrees(math.atan2(c[0], c[2]))


def frame_text(S):
    if S["kind"] != "mono":
        return S["frame"]
    sym = R(S["json"])["symmetry"]
    return (f"calculation frame x||a, y||b, z = x cross y ({sym['spacegroup']}, point group {sym['pointgroup']}; c lies "
            f"in the x-z plane at {c_angle(S):+.2f} deg from +z toward +x); Re eps has xx, yy, zz, xz (xy = yz = 0 by "
            f"symmetry): one principal axis is b (y), the other two lie in the a-c (x-z) plane; axis vectors are "
            f"unit vectors with the largest component positive, angles folded into (-90, +90] deg")


def axes(S, b):
    """principal-axis text (n1, n2, n3) in the calculation frame from principal_axes_columns (column k = axis of n_k)"""
    w = np.array(b["principal_eps"])
    V = np.array(b["principal_axes_columns"])
    cols = [V[:, k] for k in range(3)]
    w_np, V_np = np.linalg.eigh(tensor(b))
    deg = [abs(w[i + 1] - w[i]) <= 1e-9 * abs(w[i + 1]) for i in (0, 1)]
    out = []
    if S["kind"] == "uni":
        if deg[1] and not deg[0]:
            k, lab = 0, "n1 = n_e along z (c); n2 = n3 = n_o (degenerate: any direction in the x-y plane)"
        elif deg[0] and not deg[1]:
            k, lab = 2, "n1 = n2 = n_o (degenerate: any direction in the x-y plane); n3 = n_e along z (c)"
        else:
            stop(f"{S['name']}: not uniaxial: {w}")
        if abs(abs(cols[k][2]) - 1) > 1e-9:
            stop(f"{S['name']}: n_e axis not along z")
        return lab, [dict(axis="z", n_index=k + 1)]
    if any(deg):
        stop(f"{S['name']}: degenerate principal values {w}")
    for k in range(3):
        v = cols[k]
        if abs(abs(float(np.dot(v, V_np[:, k]))) - 1) > 1e-9:
            stop(f"{S['name']}: stored axis {k} differs from numpy eigh")
        if S["kind"] == "ortho":
            i = int(np.argmax(np.abs(v)))
            if abs(abs(v[i]) - 1) > 1e-9:
                stop(f"{S['name']}: axis {k} not along a Cartesian axis: {v}")
            out.append((f"n{k + 1} along {S['labels'][i]}", dict(n_index=k + 1, axis="xyz"[i])))
        else:
            if abs(abs(v[1]) - 1) <= 1e-9:
                out.append((f"n{k + 1} along +-b (y)", dict(n_index=k + 1, axis="y")))
                continue
            if abs(v[1]) > 1e-9:
                stop(f"{S['name']}: axis {k} neither along b nor in the x-z plane: {v}")
            x, z = float(v[0]), float(v[2])
            if abs(z) >= abs(x):
                s = 1.0 if z > 0 else -1.0
            else:
                s = 1.0 if x > 0 else -1.0
            x, z = s * x + 0.0, s * z + 0.0
            th = fold(math.degrees(math.atan2(x, z)))
            thc = fold(th - c_angle(S))
            out.append((f"n{k + 1} along ({x:+.4f}, +0.0000, {z:+.4f}), at {th:+.2f} deg from +z ({thc:+.2f} deg "
                        f"from c) toward +x", dict(n_index=k + 1, vector=[x, 0.0, z], angle_from_z_deg=th,
                                                    angle_from_c_deg=thc)))
    return "; ".join(t for t, _ in out), [d for _, d in out]


def cart_text(b, S):
    e = b["re_eps"]
    t = f"xx {e['xx']:.5f}, yy {e['yy']:.5f}, zz {e['zz']:.5f}"
    off = [k for k in ("xz", "yz", "xy") if abs(e[k]) > 1e-12]
    t += "".join(f", {k} {e[k]:.5f}" for k in off)
    zero = [k for k in ("yz", "xz", "xy") if k not in off]
    if zero:
        t += f" ({', '.join(zero)} = 0 by symmetry)"
    return t


def where(key, b):
    if key == "lowest_omega":
        return f"the lowest optic frequency {b['E_eV']:.6f} eV (static IPA limit, as the Delta_n_static_IPA rows)"
    return f"{key} nm ({b['E_eV']:.5f} eV; linear interpolation on the optic frequency grid)"


# ------------------------------------------------------------------------------------------------ build
def build():
    errs = []
    for rel, m in INPUTS.items():
        got = md5(rel)
        if got != m:
            errs.append(f"{rel}: md5 {got} != {m}")
    if errs:
        stop("input md5 mismatch:\n" + "\n".join(errs))
    with open(os.path.join(REPO, SUMMARY), "rb") as f:
        sb = f.read()
    lines = sb.splitlines(keepends=True)
    if md5b(b"".join(lines[:SUMMARY_LINES])) != SUMMARY_MD5:
        stop(f"{SUMMARY}: first {SUMMARY_LINES} lines do not have md5 {SUMMARY_MD5}")
    allrows = list(csv.reader(io.StringIO(sb.decode(), newline="")))
    pre = list(csv.reader(io.StringIO(b"".join(lines[:SUMMARY_LINES]).decode(), newline="")))
    if len(pre) != SUMMARY_LINES:
        stop(f"{SUMMARY}: {len(pre)} csv records in the first {SUMMARY_LINES} lines (embedded newline?)")
    header = pre[0]
    have = {(r[0], r[1]) for r in allrows[1:] if len(r) >= 2}
    for L, (s, q, v) in CITED.items():
        r = pre[L - 1]
        if (r[0], r[1], r[2]) != (s, q, v):
            stop(f"L{L} is {r[:3]}, expected {(s, q, v)}")

    def LN(L):
        return pre[L - 1]

    gen_md5 = md5(GEN)
    tail_gen = f"generator {GEN} (md5 {gen_md5[:8]})"
    LIN = J(LIN1550)
    rows, cmp_, maprows, seen = [], [], [], set()

    def cmp(label, ref, old, new, note_text=None, dec=None, full=None):
        if note_text is not None and old not in note_text:
            stop(f"comparison '{label}': '{old}' not found in {ref}")
        same = (old == new)
        beyond = False
        if dec is not None and full is not None:
            olds = [float(x) for x in re.findall(r"[-+]?\d+\.\d+", old)]
            fulls = full if isinstance(full, list) else [full]
            if len(olds) != len(fulls):
                stop(f"comparison '{label}': {len(olds)} old numbers, {len(fulls)} new")
            beyond = any(abs(a - b) > 0.5 * 10 ** (-dec) + 1e-12 for a, b in zip(olds, fulls))
        cmp_.append(dict(label=label, ref=ref, old=old, new=new, identical_text=same, beyond_rounding=beyond))

    def row(S, quantity, value, unit, lot, src, note, inputs, extra):
        key = (S["name"], quantity)
        if key in have:
            stop(f"{key} already in {SUMMARY}")
        if key in seen:
            stop(f"{key} twice in this batch")
        seen.add(key)
        for t in (lot, src, note):
            if "vc-relaxed" in t:
                stop(f"{key}: 'vc-relaxed' in a new row")
            if "[PENDING" in t:
                stop(f"{key}: pending marker")
        if not value or not src:
            stop(f"{key}: empty value or source")
        ins = sorted(set(inputs))
        note = note + f"; inputs (md5): " + ", ".join(f"{p} {m8(p)}" for p in ins) + f"; {tail_gen}"
        rows.append([S["name"], quantity, value, unit, lot, src, DATE, PENDING, note])
        maprows.append(dict(system=S["name"], quantity=quantity, value=value, unit=unit, inputs={p: INPUTS[p] for p in ins},
                            **extra))

    def lot_of(S):
        if S["base"] is None:
            return KDP_C_LOT
        return LN(S["base"])[4].replace(*LOT_FIX)

    def src_json(S, rel=None):
        rel = rel or S["json"]
        return f"{rel} (md5 {m8(rel)}; run {S['run']}; archive {S['archive']}, {S['sums']})"

    def block(S, key):
        if key != "1550":
            return R(S["json"])["linear"]["at"][key], [S["json"]], src_json(S), f"results[0].linear.at['{key}'] of {S['json']}"
        if S["src1550"] == "lin":
            rec = LIN["systems"][S["name"]]
            if rec["ref_json"] != S["json"] or rec["ref_json_md5"] != INPUTS[S["json"]]:
                stop(f"{S['name']}: lin1550_s2.json reference {rec['ref_json']} {rec['ref_json_md5']}")
            cdev = max(c["max_abs_num_dev"] for c in rec["control_vs_ref"].values())
            src = (f"{LIN1550} (md5 {m8(LIN1550)}; {REL}/lin1550_s2.py {m8(REL + '/lin1550_s2.py')} = scripts/"
                   f"optic_analysis.py {m8('scripts/optic_analysis.py')} read_linopt + point_group + linear_summary "
                   f"with LAMBDA_N + 1550 nm, run piserver:/data/work/s2_20261202/linear, {LIN['numpy']} numpy, on the "
                   f"archived linopt files of the run of record {S['archive']} ({S['sums']}; NaN gate PASS); its "
                   f"1064/532/546/static blocks = {S['json']} md5 {m8(S['json'])} within {cdev:.0e}; optic run "
                   f"{S['run']})")
            desc = (f"systems['{S['name']}'].at_1550 of {LIN1550} (the 1064/532/546/static blocks of the same rerun "
                    f"equal the JSON of record within {cdev:.0e})")
            ins = [LIN1550, f"{REL}/lin1550_s2.py", "scripts/optic_analysis.py", S["json"]]
            if "control_1550_vs_existing" in rec:
                c = rec["control_1550_vs_existing"]
                desc += f"; identical to the existing 1550 nm block of {c['json']} (md5 {c['json_md5'][:8]})"
                ins.append(c["json"])
                if not c["identical"] or c["json_md5"] != INPUTS[c["json"]]:
                    stop(f"{S['name']}: 1550 control not identical")
            return rec["at_1550"], ins, src, desc
        p, ks = S["src1550"]
        b = J(p)
        for k in ks:
            b = b[k]
        rec = LIN["systems"][S["name"]]
        c = rec["control_1550_vs_existing"]
        if not c["identical"] or c["json"] != p or c["json_md5"] != INPUTS[p]:
            stop(f"{S['name']}: lin1550_s2 rerun not identical to {p}")
        for k in ("1064", "532", "546", "lowest_omega"):
            if J(p)["linear"]["at"][k] != R(S["json"])["linear"]["at"][k]:
                stop(f"{S['name']}: {p} block {k} differs from {S['json']}")
        src = (f"{p} (md5 {m8(p)}; the source of row L{S['rows']['1550']}; scripts/optic_analysis.py "
               f"{m8('scripts/optic_analysis.py')} with LAMBDA_N + 1550 nm on the production linopt files; run "
               f"{S['run']}; archive {S['archive']}, {S['sums']})")
        desc = (f"linear.at['1550'] of {p} (its other blocks = {S['json']}; identical to this track's rerun "
                f"{LIN1550} md5 {m8(LIN1550)} on the archived linopt files)")
        return b, [p, S["json"], LIN1550], src, desc

    # ---------------------------------------------------------------------------- item 1 / 2 / 6: principal n etc.
    BLK = {}
    for S in SYS:
        r0 = R(S["json"])
        par = r0["optic_parameters"]
        lot = lot_of(S)
        sc_nc = J(f"results/stage2/{S['name']}/scissor_nc.json")
        if abs(par["scissor"] - sc_nc["scissor_Ha"]) > 5e-8:
            stop(f"{S['name']}: optic scissor {par['scissor']} != scissor_nc {sc_nc['scissor_Ha']}")
        if f"{par['scissor']}" not in lot or f"nband_sum {par['nband_sum']}" not in lot:
            stop(f"{S['name']}: LOT does not carry scissor {par['scissor']} / nband_sum {par['nband_sum']}")
        si = "SI ONLY (D-6: KDP_c mid-H is the saddle-point reference structure, dynamically unstable at Gamma, row " \
             "L263; pipeline check, not a model of KDP); " if S["si_only"] else ""
        fr = frame_text(S)
        sc_txt = f"NC HSE scissor {par['scissor']} Ha, nband_sum {par['nband_sum']}"
        for key, tag in POINTS:
            b, ins, src, desc = block(S, key)
            dev = check_block(b, f"{S['name']} {key}")
            ax, axd = axes(S, b)
            BLK[(S["name"], key)] = b
            n, w, dn = b["n_principal"], b["principal_eps"], b["delta_n"]
            Ldn = S["rows"].get(key)
            dnref = (f"row L{Ldn} {LN(Ldn)[2]}" if Ldn else
                     ("row L543 (546 nm apparent principal cuts, largest = n3 - n1)" if (S["name"], key) == ("SA_NO3", "546")
                      else f"row Delta_n_{tag}_{S['proto']} of this batch"))
            note = (f"{si}principal refractive indices n1 <= n2 <= n3 at {where(key, b)}, IPA (no local fields, no "
                    f"lattice term), {sc_txt}: n_i = sqrt(eigenvalues of the symmetric 3x3 Re eps) = "
                    f"{n[0]:.7f} / {n[1]:.7f} / {n[2]:.7f} (rounded once to 5 decimals); principal axes in the "
                    f"calculation frame: {ax}; Re eps {cart_text(b, S)}; principal eps {w[0]:.5f} / {w[1]:.5f} / "
                    f"{w[2]:.5f}; Delta n = n3 - n1 = {dn:.7f} ({dnref}); max |Im eps_ii| {b['im_eps_diag_max']:.1e}; "
                    f"source block {desc}; check: numpy eigh of re_eps reproduces principal_eps, n_principal and "
                    f"delta_n {devtxt(dev)}; the per-component 'n' of the linopt files is not used; "
                    f"frame: {fr}")
            row(S, f"n_principal_{tag}_{S['proto']}", "/".join(f5(x) for x in n), "-", lot, src, note, ins,
                dict(item=1, point=key, full=n, axes=axd))
            make_dn = (key == "546" and S["name"] != "SA_NO3") or \
                      (key == "1550" and S["name"] not in ("SA_Cl", "SA_SO4")) or \
                      (key == "lowest_omega" and S["name"] in ("KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH")) or \
                      (key in ("1064", "532") and S["name"] == "KDP_c_midH")
            if make_dn:
                if Ldn:
                    stop(f"{S['name']} {key}: Delta n row L{Ldn} exists")
                a1 = ax.split("; ")
                axs = "; ".join(t for t in a1 if t.startswith("n1") or t.startswith("n3") or "n_e" in t or "n_o" in t)
                note = (f"{si}Delta n = n_max - n_min = n3 - n1 of the principal indices of the full Re eps at "
                        f"{where(key, b)}, IPA (no local fields, no lattice term), {sc_txt}: {dn:.7f} (rounded once); "
                        f"n1 / n2 / n3 {n[0]:.5f} / {n[1]:.5f} / {n[2]:.5f} (row n_principal_{tag}_{S['proto']} of "
                        f"this batch); {axs}; source block {desc}; check: numpy eigh of re_eps reproduces delta_n "
                        f"{devtxt(dev)}; Delta n is frame-independent; frame of the axes: {fr}")
                if key == "1550":
                    note += ("; 1550 nm (0.79990 eV) is inside the transparent range: max |Im eps_ii| "
                             f"{b['im_eps_diag_max']:.1e}")
                row(S, f"Delta_n_{tag}_{S['proto']}", f5(dn), "-", lot, src, note, ins,
                    dict(item=6 if (S["name"], key) == ("SA_NO3", "1550") else (2 if S["name"] == "KDP_c_midH" and
                                                                              key in ("1064", "532") else 1),
                         point=key, full=dn))
            if key == "lowest_omega":
                note = (f"{si}IPA eps_inf: principal values of Re eps at {where(key, b)}, IPA (no local fields), "
                        f"{sc_txt}: {w[0]:.7f} / {w[1]:.7f} / {w[2]:.7f} (rounded once); principal axes: {ax}; "
                        f"Cartesian Re eps {cart_text(b, S)}; n = sqrt: {n[0]:.5f} / {n[1]:.5f} / {n[2]:.5f} (row "
                        f"n_principal_static_IPA_{S['proto']}); this is the optic (sum-over-states) value at 0.00816 eV, "
                        f"not the DFPT eps_inf (rows eps_inf_DFPT_*: local fields included, the static limit); "
                        f"source block {desc}; frame: {fr}")
                row(S, f"eps_inf_IPA_principal_{S['proto']}", "/".join(f5(x) for x in w), "-", lot, src, note, ins,
                    dict(item=1, point=key, full=w, axes=axd))

    # comparisons of item 1 with notes of record
    def pn(S, key):
        return BLK[(S, key)]["n_principal"]

    for S, key, L, old in [("KDP_a_Fdd2", "1064", 167, "1.51720 1.55061 1.56847"),
                           ("KDP_a_Fdd2", "532", 168, "1.52553 1.55947 1.57810"),
                           ("KDP_a_Fdd2", "lowest_omega", 214, "1.51452 1.54775 1.56536"),
                           ("KDP_b_ice", "1064", 200, "1.51434 1.55277 1.55283"),
                           ("KDP_b_ice", "532", 201, "1.52289 1.56208 1.56214"),
                           ("SA_NO3", "1064", 183, "1.57019 1.74195 1.75802"),
                           ("SA_NO3", "532", 184, "1.58614 1.77544 1.79112"),
                           ("SA_NO3", "lowest_omega", 185, "1.56526 1.73194 1.74807"),
                           ("SA_NO3", "546", 543, "1.58500 1.77299 1.78872"),
                           ("SA_NO3", "1550", 569, "1.56756 1.73659 1.75270"),
                           ("SA_H2PO4", "1064", 172, "1.60487 1.69920 1.74791"),
                           ("SA_H2PO4", "532", 173, "1.62380 1.73125 1.78004"),
                           ("SA_H2PO4", "lowest_omega", 174, "1.59911 1.68975 1.73837"),
                           ("SA_ClO4", "1064", 326, "1.66723 1.69671 1.79757"),
                           ("SA_ClO4", "532", 327, "1.68989 1.72183 1.83782"),
                           ("SA_ClO4", "lowest_omega", 328, "1.66036 1.68912 1.78575")]:
        n = pn(S, key)
        cmp(f"{S} principal n {key}", f"L{L} note", old, " ".join(f5(x) for x in n), LN(L)[8], 5, list(n))
    for S, key, L, old in [("SA_Cl", "1064", 349, "1.57898 (b) 1.75360 (c) 1.78589 (a)"),
                           ("SA_Cl", "532", 350, "1.59570 (b) 1.79089 (c) 1.82413 (a)"),
                           ("SA_Cl", "1550", 351, "1.57622 (b) 1.74770 (c) 1.77981 (a)"),
                           ("SA_Cl", "lowest_omega", 352, "1.57380 (b) 1.74259 (c) 1.77454 (a)"),
                           ("SA_SO4", "1064", 544, "1.64448 (b) 1.70375 (a) 1.78316 (c)"),
                           ("SA_SO4", "532", 545, "1.66484 (b) 1.72970 (a) 1.82197 (c)"),
                           ("SA_SO4", "1550", 546, "1.64116 (b) 1.69955 (a) 1.77702 (c)"),
                           ("SA_SO4", "lowest_omega", 547, "1.63826 (b) 1.69590 (a) 1.77171 (c)")]:
        n = pn(S, key)
        labs = [d["axis"] for d in maprows_axes(maprows, S, key)]
        letter = {"x": "a", "y": "b", "z": "c"}
        cmp(f"{S} principal n {key} (axis letters)", f"L{L} note", old,
            " ".join(f"{f5(x)} ({letter[a]})" for x, a in zip(n, labs)), LN(L)[8], 5, list(n))
    for S, key, ref, note_txt, old, dec in [
            ("KDP_a_Fdd2", "lowest_omega", "L214 note", LN(214)[8], "Delta n 0.05084", 5),
            ("KDP_b_ice", "lowest_omega", "L224 note", LN(224)[8], "Delta n 0.03825", 5),
            ("KDP_c_midH", "lowest_omega", "L221 note", LN(221)[8], "Delta n 0.04783", 5),
            ("SA_NO3", "546", "L184 note", LN(184)[8], "at 546 nm 0.20372", 5),
            ("SA_NO3", "1550", "L569 note", LN(569)[8], "production 0.18514", 5),
            ("KDP_c_midH", "1064", f"{A1} (A1 inventory)", open(os.path.join(REPO, A1)).read(), "JSON 0.04817", 5),
            ("KDP_c_midH", "532", f"{A1} (A1 inventory)", open(os.path.join(REPO, A1)).read(), "(0.04926)", 5),
            ("KDP_c_midH", "546", f"{A1} (A1 inventory)", open(os.path.join(REPO, A1)).read(), "(0.04918)", 5)]:
        dn = BLK[(S, key)]["delta_n"]
        cmp(f"{S} Delta n {key}", ref, old, re.sub(r"\d\.\d{5}", f5(dn), old), note_txt, dec, dn)
    b = BLK[("KDP_c_midH", "lowest_omega")]
    cmp("KDP_c_midH static n_o / n_e", "L221 note", "n_o 1.55661, n_e 1.50878",
        f"n_o {f5(b['n_principal'][2])}, n_e {f5(b['n_principal'][0])}", LN(221)[8], 5,
        [b["n_principal"][2], b["n_principal"][0]])
    ax546 = [d for d in maprows_axes(maprows, "SA_NO3", "546") if "vector" in d]
    cmp("SA_NO3 546 nm n1 / n3 axis vectors", "L543 note", "(-0.7034, +0.0000, +0.7108) ... (+0.7108, +0.0000, +0.7034)",
        " ... ".join(f"({d['vector'][0]:+.4f}, +0.0000, {d['vector'][2]:+.4f})" for d in ax546))
    if "n1 along (-0.7034, +0.0000, +0.7108)" not in LN(543)[8] or "n3 along (+0.7108, +0.0000, +0.7034)" not in LN(543)[8]:
        stop("L543 axis text not found")

    # ---------------------------------------------------------------------------- item 3: Delta n + lattice term
    gon = {(r["system"], r["column"]): r for r in csv.DictReader(open(os.path.join(REPO, GONOGO), newline=""))}
    for name, LT in LATTICE.items():
        S = BYNAME[name]
        ph = J(LT["ph"])
        lot = lot_of(S) + (f"; plus the infrared lattice term eps_ion(omega) at the same frequency from QE 7.5 ph.x "
                           f"Gamma phonons (epsil + zeu; PBE, D3(BJ) force constants, no scissor; dynmat.x asr="
                           f"'crystal'; level of theory of rows L{LT['eps_row']}, L{LT['term']['1064']})")
        for lam in ("1064", "532"):
            b = BLK[(name, lam)]
            el = tensor(b)
            dn_el = b["delta_n"]
            Lterm = LT["term"][lam]
            if LT["mode"] in ("diag_a", "diag_b"):
                if np.max(np.abs(el - np.diag(np.diag(el)))) != 0.0:
                    stop(f"{name}: Re eps not diagonal")
                ion = list(ph["lattice_term"][lam]["eps_ion_diag"])
                offmax = ph["lattice_term"][lam]["eps_ion_offdiag_max"]
                if LT["mode"] == "diag_b":
                    ent = [e for e in ph["lattice_term"]["n_shift_xyz"] if e["optic_json_md5"] == INPUTS[S["json"]]
                           and e["wavelength_nm"] == float(lam)]
                    if len(ent) != 1 or ent[0]["eps_ion_xyz"] != ion:
                        stop(f"{name} {lam}: phonon JSON entry for the ar1083 base not found / eps_ion differs")
                    ent = ent[0]
                else:
                    ent = None
                n_el = np.sqrt(np.diag(el))
                n_lat = np.sqrt(np.diag(el) + np.array(ion))
                i_max, i_min = int(np.argmax(n_lat)), int(np.argmin(n_lat))
                dn_lat = float(n_lat[i_max] - n_lat[i_min])
                ax_el = f"n_{'xyz'[int(np.argmax(n_el))]} - n_{'xyz'[int(np.argmin(n_el))]}"
                ax_lat = f"n_{'xyz'[i_max]} - n_{'xyz'[i_min]}"
                formula = ("n_i -> sqrt(Re eps_el,ii + eps_ion,ii) per axis of the frame (both tensors diagonal: "
                           f"eps_ion off-diagonal max {offmax:.1e} in the phonon JSON, neglected as in row L{Lterm}); "
                           "Delta n = n_max - n_min")
                detail = (f"n_x n_y n_z {n_el[0]:.6f}/{n_el[1]:.6f}/{n_el[2]:.6f} -> {n_lat[0]:.6f}/{n_lat[1]:.6f}/"
                          f"{n_lat[2]:.6f} with eps_ion(x, y, z) {ion[0]:.6f}/{ion[1]:.6f}/{ion[2]:.6f} "
                          f"(phonon JSON lattice_term['{lam}'].eps_ion_diag); Delta n {dn_el:.6f} ({ax_el}) -> "
                          f"{dn_lat:.6f} ({ax_lat})")
                chk = ""
                if ent is not None:
                    if abs(ent["Delta_n_with_lattice"] - dn_lat) > 2e-6:
                        stop(f"{name} {lam}: {dn_lat} vs phonon JSON {ent['Delta_n_with_lattice']}")
                    chk = (f"; check: the phonon JSON entry on this base (optic_json_md5 {ent['optic_json_md5'][:8]}) "
                           f"gives {ent['Delta_n_with_lattice']:.6f} (from 6-decimal indices; full precision here "
                           f"{dn_lat:.7f}, difference {dn_lat - ent['Delta_n_with_lattice']:+.1e})")
            else:
                T = np.array(ph["lattice_term_full"][f"eps_ion_{lam}"]["tensor"], float)
                if np.max(np.abs(T - T.T)) != 0.0:
                    stop(f"{name}: eps_ion not symmetric")
                ent = [e for e in ph["lattice_term_full"]["n_shift_principal"]
                       if e["optic_json_md5"] == INPUTS[S["json"]] and e["wavelength_nm"] == float(lam)]
                if len(ent) != 1:
                    stop(f"{name} {lam}: no n_shift_principal entry for {S['json']}")
                ent = ent[0]
                if np.max(np.abs(np.array(ent["eps_ion"], float) - T)) != 0.0:
                    stop(f"{name} {lam}: entry eps_ion differs from lattice_term_full tensor")
                w_el = np.linalg.eigvalsh(el)
                w_lat, V_lat = np.linalg.eigh(el + T)
                n_el, n_lat = np.sqrt(w_el), np.sqrt(w_lat)
                dn_lat = float(n_lat[-1] - n_lat[0])
                if abs(float(n_el[-1] - n_el[0]) - dn_el) > 1e-12:
                    stop(f"{name}: Delta n_el")
                if abs(ent["Delta_n_with_lattice"] - dn_lat) > 2e-6:
                    stop(f"{name} {lam}: {dn_lat} vs phonon JSON {ent['Delta_n_with_lattice']}")
                v3 = V_lat[:, 2]
                th = fold(math.degrees(math.atan2(v3[0], v3[2])))
                formula = ("principal indices of the full tensor Re eps_el(omega) + eps_ion(omega) (incl. xz; the "
                           f"definition of row L{Lterm}); Delta n = n3 - n1")
                detail = (f"principal n {n_el[0]:.6f}/{n_el[1]:.6f}/{n_el[2]:.6f} -> {n_lat[0]:.6f}/{n_lat[1]:.6f}/"
                          f"{n_lat[2]:.6f} with eps_ion xx {T[0, 0]:.7f}, yy {T[1, 1]:.7f}, zz {T[2, 2]:.7f}, xz "
                          f"{T[0, 2]:.7f} (phonon JSON lattice_term_full.eps_ion_{lam}.tensor); Delta n {dn_el:.6f} -> "
                          f"{dn_lat:.6f}; n3 axis with the lattice term at {th:+.2f} deg from +z toward +x")
                chk = (f"; check: the phonon JSON n_shift_principal entry on this base (optic_json_md5 "
                       f"{ent['optic_json_md5'][:8]}) gives {ent['Delta_n_with_lattice']:.6f} (6 decimals; full "
                       f"precision here {dn_lat:.7f}, difference {dn_lat - ent['Delta_n_with_lattice']:+.1e})")
            d = dn_lat - dn_el
            cell = gon.get((name, f"dn{lam}_lat"))
            celltxt = ""
            if cell is not None and cell["value"]:
                diff = round(dn_lat, 5) - float(cell["value"])
                celltxt = (f"; go/no-go cell {GONOGO} (md5 {m8(GONOGO)}) {name} dn{lam}_lat {cell['status']} "
                           f"{cell['value']} = {cell['formula'].split(' (')[0]}"
                           + (" (same at 5 decimals)" if abs(diff) < 5e-6 else
                              f" (differs by {diff:+.5f}: the cell used the rounded lattice term)"))
                cmp(f"{name} Delta n {lam} + lattice", f"{GONOGO} {name} dn{lam}_lat", cell["value"], f5(dn_lat),
                    None, 5, dn_lat)
            term_row = LN(Lterm)
            extra_txt = ""
            if name == "KDP_a_Fdd2":
                rr = [e for e in ph["lattice_term"][lam]["n_shift_xyz"]
                      if "n_x n_y n_z " + "/".join(f"{x:.5f}" for x in e["n_el_xyz"]) in term_row[8]]
                if len(rr) != 1:
                    stop(f"KDP_a {lam}: route-R entry of the phonon JSON not identified from the L{Lterm} note")
                rr = rr[0]
                extra_txt = (f"; row L{Lterm} ({term_row[2]}) is the term on the route-R production indices "
                             f"{'/'.join(f'{x:.5f}' for x in rr['n_el_xyz'])} (US scissor, results/stage3/KDP_a_Fdd2/"
                             f"production; phonon JSON n_shift_xyz entry: Delta n {rr['Delta_n_el']:.6f} -> "
                             f"{rr['Delta_n_with_lattice']:.6f}, term {rr['dDelta_n']:+.6f}); the phonon JSON has no "
                             f"entry on the ar1083 base, so the term is recomputed here from its eps_ion_diag: "
                             f"{d:+.6f}; the base change moves the term by {d - rr['dDelta_n']:+.6f}")
            elif name == "KDP_b_ice":
                extra_txt = (f"; D-2: KDP_b on its ar1083-based lattice term (row L{Lterm} {term_row[2]} is the "
                             f"route-R term; its note gives the ar1083 one); the in-plane pair n_x/n_y is nearly "
                             f"degenerate, so the axes of Delta n are named")
            note = (f"Delta n({lam} nm) including the infrared lattice term on the {S['proto']} Delta n of record "
                    f"(D-2: one base for every derived row; IPA electronic tensor of row L{S['rows'][lam]}, NC HSE "
                    f"scissor, no local fields): {formula}; {detail}; lattice term {d:+.6f}{chk}{celltxt}; rows used: "
                    f"L{S['rows'][lam]} (Delta n {LN(S['rows'][lam])[2]}), L{Lterm} (lattice term "
                    f"{term_row[2]}), L{LT['eps_row']} (eps_ion at 1064 nm{'' if lam == '1064' else '; the 532 nm eps_ion is taken from the phonon JSON'}){extra_txt}; caveats: eps_ion from PBE "
                    f"Gamma phonons without scissor, electronic part IPA without local fields; frame: {frame_text(S)}")
            src = src_json(S) + f" | {LT['ph']} (md5 {m8(LT['ph'])}; as row L{Lterm})"
            row(S, f"Delta_n_{lam}nm_with_lattice_term_{S['proto']}", f5(dn_lat), "-", lot, src, note,
                [S["json"], LT["ph"], GONOGO], dict(item=3, point=lam, full=dn_lat, term=d, base=dn_el))
    for name, L, old, lam in [("KDP_b_ice", 301, "0.038496 -> 0.029528", "1064"), ("KDP_b_ice", 302, "0.039247 -> 0.037097", "532"),
                              ("SA_NO3", 370, "0.187831 -> 0.187630", "1064"), ("SA_NO3", 371, "0.204989 -> 0.204947", "532"),
                              ("SA_H2PO4", 389, "0.143035 -> 0.142540", "1064"), ("SA_H2PO4", 390, "0.156240 -> 0.156157", "532"),
                              ("SA_ClO4", 347, "0.130340 -> 0.130306", "1064"), ("SA_ClO4", 348, "0.147928 -> 0.147919", "532")]:
        m = [r for r in maprows if r["system"] == name and r["item"] == 3 and r["point"] == lam][0]
        cmp(f"{name} Delta n {lam} -> with lattice", f"L{L} note", old, f"{m['base']:.6f} -> {m['full']:.6f}",
            LN(L)[8], 6, [m["base"], m["full"]])

    # ---------------------------------------------------------------------------- item 4: scissor sensitivity
    for name, (fm, fp, Ld) in SCISSOR.items():
        S = BYNAME[name]
        r0, rm, rp = R(S["json"]), R(fm), R(fp)
        nc = J(f"results/stage2/{name}/scissor_nc.json")
        for rr, k in ((rm, "scissor_minus300meV_Ha"), (rp, "scissor_plus300meV_Ha")):
            if abs(rr["optic_parameters"]["scissor"] - nc[k]) > 5e-8:
                stop(f"{name}: {k} {rr['optic_parameters']['scissor']} != {nc[k]}")
            for q in ("nband_sum", "broadening", "do_antiresonant"):
                if rr["optic_parameters"][q] != r0["optic_parameters"][q]:
                    stop(f"{name}: {q} differs between the scissor runs")
        vals = {}
        for key in ("1064", "532", "lowest_omega"):
            bs = [rm["linear"]["at"][key], r0["linear"]["at"][key], rp["linear"]["at"][key]]
            for bb in bs:
                check_block(bb, f"{name} scissor {key}")
            dns = [bb["delta_n"] for bb in bs]
            ang = 0.0
            V0 = np.array(bs[1]["principal_axes_columns"])
            for bb in (bs[0], bs[2]):
                V1 = np.array(bb["principal_axes_columns"])
                for k in range(3):
                    c = min(1.0, abs(float(np.dot(V0[:, k], V1[:, k]))))
                    ang = max(ang, math.degrees(math.acos(c)))
            vals[key] = (dns, 100 * (dns[0] - dns[1]) / dns[1], 100 * (dns[2] - dns[1]) / dns[1], ang)
        dns, pm, pp, ang = vals["1064"]
        value = f"{pm:+.1f}/{pp:+.1f}"
        lot0 = lot_of(S)
        mm = re.search(r"NC HSE scissor ([0-9.]+) Ha \(([^)]*)\)", lot0)
        if not mm:
            stop(f"{name}: no scissor text in the LOT")
        lot = lot0.replace(mm.group(0), f"scissor NC HSE -/+0.3 eV ({rm['optic_parameters']['scissor']}/"
                                        f"{rp['optic_parameters']['scissor']} Ha; NC {mm.group(1)} Ha, "
                                        f"results/stage2/{name}/scissor_nc.json); value = (-0.3 eV - 0)/0 / "
                                        f"(+0.3 eV - 0)/0 of Delta n(1064)")
        oth = "; ".join(f"{'static' if k == 'lowest_omega' else k + ' nm'} {v[0][0]:.5f} / {v[0][1]:.5f} / "
                        f"{v[0][2]:.5f} ({v[1]:+.1f}/{v[2]:+.1f} %)" for k, v in vals.items() if k != "1064")
        note = (f"Delta n(1064) {dns[0]:.5f} / {dns[1]:.5f} / {dns[2]:.5f} at -0.3 / 0 / +0.3 eV about the NC scissor "
                f"({rm['optic_parameters']['scissor']} / {r0['optic_parameters']['scissor']} / "
                f"{rp['optic_parameters']['scissor']} Ha; nband_sum {r0['optic_parameters']['nband_sum']}, the same "
                f"DDK/EVK files, inputs differ only in the scissor); value = (Delta n(-0.3 eV) - Delta n(0)) / Delta n(0)"
                f" / (Delta n(+0.3 eV) - Delta n(0)) / Delta n(0) in %, 1 decimal (format of rows L353 / L548); {oth}; "
                f"principal axes at -/+0.3 eV within {ang:.2f} deg of those at the NC scissor (1064 nm, calculation "
                f"frame); Delta n is frame-independent; IPA, no local fields or lattice term; the SHG counterpart is "
                f"row L{Ld} ({LN(Ld)[1]} {LN(Ld)[2]} %); frame: {frame_text(S)}")
        src = (f"{fm} (md5 {m8(fm)}); {S['json']} (md5 {m8(S['json'])}); {fp} (md5 {m8(fp)}) (the -/+0.3 eV optic runs "
               f"next to the run of record: {S['run']}; archive {S['archive']}, {S['sums']})")
        row(S, f"Delta_n_1064nm_scissor_sensitivity_{S['proto']}", value, "%", lot, src, note,
            [fm, fp, S["json"], f"results/stage2/{name}/scissor_nc.json"],
            dict(item=4, point="1064", full=[pm, pp], delta_n=dns))
    s = [r for r in maprows if r["system"] == "SA_NO3" and r["item"] == 4][0]
    cmp("SA_NO3 Delta n(1064) scissor -/+0.3 eV", "L595 note", "+4.1 / -3.7 %",
        f"{s['full'][0]:+.1f} / {s['full'][1]:+.1f} %", LN(595)[8], 1, s["full"])
    s = [r for r in maprows if r["system"] == "SA_ClO4" and r["item"] == 4][0]
    cmp("SA_ClO4 Delta n(1064) at -/+0.3 eV", "L326 note", "0.13705 / 0.12433",
        f"{s['delta_n'][0]:.5f} / {s['delta_n'][2]:.5f}", LN(326)[8], 5, [s["delta_n"][0], s["delta_n"][2]])

    # ---------------------------------------------------------------------------- item 5: band convergence
    for name, fa, a, bnb, kind, scan, Lref in BANDS:
        S = BYNAME[name]
        ra, rb = R(fa), R(S["json"])
        if ra["optic_parameters"]["nband_sum"] != a or rb["optic_parameters"]["nband_sum"] != bnb:
            stop(f"{name}: nband_sum {ra['optic_parameters']['nband_sum']} / {rb['optic_parameters']['nband_sum']}")
        for q in ("scissor", "broadening", "do_antiresonant"):
            if ra["optic_parameters"][q] != rb["optic_parameters"][q]:
                stop(f"{name}: {q} differs between {a} and {bnb}")
        res = {}
        for key in ("1064", "532", "lowest_omega"):
            A_, B_ = ra["linear"]["at"][key], rb["linear"]["at"][key]
            check_block(A_, f"{name} {a} {key}")
            per = {c: (B_["re_eps"][c] - A_["re_eps"][c]) / A_["re_eps"][c] for c in ("xx", "yy", "zz")}
            pr = max(abs(x - y) / y for x, y in zip(B_["principal_eps"], A_["principal_eps"]))
            dni = max(abs(x - y) for x, y in zip(B_["n_principal"], A_["n_principal"]))
            res[key] = dict(per=per, rel=max(abs(v) for v in per.values()), prin=pr, dxz=B_["re_eps"]["xz"] - A_["re_eps"]["xz"],
                            dn_a=A_["delta_n"], dn_b=B_["delta_n"], ddn=B_["delta_n"] - A_["delta_n"], dni=dni)
        lotb = lot_of(S) if name not in ("SA_Cl", "SA_SO4") else LN(Lref)[4]
        if name not in ("SA_Cl", "SA_SO4"):
            lotb += (f"; nband_sum scan {SCAN_LIST[name]} at the same scissor and EVK files (inputs differ only in "
                     f"nband_sum); value from the {a} -> {bnb} step")
        src = (f"{fa} (md5 {m8(fa)}); {S['json']} (md5 {m8(S['json'])}); {scan} (md5 {m8(scan)}) (run {S['run']}; "
               f"archive {S['archive']}, {S['sums']})")
        ins = [fa, S["json"], scan]
        fr = frame_text(S)
        trend = f"Delta n(1064) {res['1064']['dn_a']:.5f} ({a}) -> {res['1064']['dn_b']:.5f} ({bnb})"
        if kind == "doubling":
            rel = 100 * res["1064"]["ddn"] / res["1064"]["dn_b"]
            oth = "; ".join(f"{'static' if k == 'lowest_omega' else k + ' nm'} {v['dn_a']:.5f} -> {v['dn_b']:.5f} "
                            f"({100 * v['ddn'] / v['dn_b']:+.2f} %)" for k, v in res.items() if k != "1064")
            note = (f"Delta n band convergence over the last doubling {a} -> {bnb} (plan 7.2 (a) step of row L{Lref}, "
                    f"which states it as 'Delta n(1064) ... %' in its note): value = (Delta n({bnb}) - Delta n({a})) / "
                    f"Delta n({bnb}) at 1064 nm in %, the convention of validation/optic1083 scan_doubling.py (relative "
                    f"to the larger band count, as row L{Lref}); {trend}; {oth}; largest principal-index change "
                    f"{res['1064']['dni']:.5f} (1064 nm); the HANDOVER x1.333 step is in the rows "
                    f"nband_sum_scan_*_{int(bnb * 3 / 4)}_{bnb}_{S['proto']} of this batch; Delta n is frame-independent; "
                    f"frame of the tensors: {fr}")
            row(S, f"nband_sum_scan_rel_change_Delta_n_1064nm_{S['proto']}", f"{rel:.2f}", "%", lotb, src, note, ins,
                dict(item=5, step=[a, bnb], full=rel))
            cmp(f"{name} Delta n(1064) rel. change {a} -> {bnb}", f"L{Lref} note",
                {"SA_NO3": "Delta n(1064) -0.45 %", "SA_H2PO4": "Delta n(1064) -0.55 %", "SA_ClO4": "(-0.03 %"}[name],
                {"SA_NO3": f"Delta n(1064) {rel:.2f} %", "SA_H2PO4": f"Delta n(1064) {rel:.2f} %",
                 "SA_ClO4": f"({rel:.2f} %"}[name], LN(Lref)[8], 2, rel)
            continue
        r1, r5 = res["1064"]["rel"], res["532"]["rel"]
        verdict = "PASS" if max(r1, r5) < 0.01 else "FAIL"
        per = "; ".join(f"{k} nm: " + ", ".join(f"{c} {100 * v:+.3f} %" for c, v in res[k]["per"].items())
                        for k in ("1064", "532"))
        mono = ""
        if S["kind"] == "mono":
            mono = (f"; off-diagonal Re eps_xz change {res['1064']['dxz']:+.1e} (1064 nm), {res['532']['dxz']:+.1e} "
                    f"(532 nm); max relative change of the principal eps {100 * res['1064']['prin']:.3f} % (1064 nm), "
                    f"{100 * res['532']['prin']:.3f} % (532 nm)")
        rule = ("HANDOVER Stage-3 rule (nband ~1.3x: Re eps at 1064 / 532 nm changes < 1 %), the rule of Anantha "
                "ruling 2A (29 Nov 2026)")
        if name in ("SA_Cl", "SA_SO4"):
            bc = J(scan)
            if name == "SA_Cl":
                ref = {e["point"]: e for e in bc["info_1224_1632"]}
                ck = {k: (ref[k]["max_abs_eps_rel"], ref[k]["d_delta_n"]) for k in ("1064", "532")}
            else:
                ref = {e["point"]: e for e in bc["criterion_handover_1368_1824"]}
                un = bc["band_uncertainty_last_step"]
                ck = {k: (ref[k]["value"], un[k]["d_delta_n"]) for k in ("1064", "532")}
            for k in ("1064", "532"):
                if abs(ck[k][0] - res[k]["rel"]) > 1e-12 or abs(ck[k][1] - res[k]["ddn"]) > 1e-12:
                    stop(f"{name} {k}: band_check_linear {ck[k]} vs {res[k]['rel']} {res[k]['ddn']}")
            bctxt = (f"; check: {scan} (md5 {m8(scan)}) holds the same numbers ({ck['1064'][0]:.7f} / "
                     f"{ck['532'][0]:.7f}; d Delta n {ck['1064'][1]:.7f})")
        else:
            bctxt = ""
            rule += ", applied here as for SA_SO4 (rows L544 / L549) to the Cartesian diagonal Re eps_ii of the calculation frame"
        tag = f"{a}_{bnb}_{S['proto']}"
        note1 = (f"band convergence by the {rule}: nband_sum x{bnb / a:.3f} step {a} -> {bnb}; value = max over Re eps_xx, "
                 f"yy, zz of |Re eps_ii({bnb}) - Re eps_ii({a})| / Re eps_ii({a}) at 1064 nm / 532 nm in % (relative "
                 f"to the smaller band count, as results/stage3/SA_*/msi_reruns_ar1083/band_check_linear.json); "
                 f"{per}{mono}; verdict vs 1 %: {verdict}; {trend} (d Delta n {res['1064']['ddn']:+.5f}), 532 nm "
                 f"{res['532']['dn_a']:.5f} -> {res['532']['dn_b']:.5f}; largest principal-index change "
                 f"{res['1064']['dni']:.5f} (1064 nm){bctxt}; frame: {fr}")
        row(S, f"nband_sum_scan_max_rel_change_Re_eps_ii_1064nm_532nm_{tag}", f"{100 * r1:.3f}/{100 * r5:.3f}", "%",
            lotb, src, note1, ins, dict(item=5, step=[a, bnb], full=[100 * r1, 100 * r5], verdict=verdict,
                                        addition=name not in ("SA_Cl", "SA_SO4")))
        oth = "; ".join(f"{'static' if k == 'lowest_omega' else k + ' nm'} {v['dn_a']:.5f} -> {v['dn_b']:.5f} "
                        f"({v['ddn']:+.5f})" for k, v in res.items() if k != "1064")
        note2 = (f"band uncertainty of Delta n on the HANDOVER x1.333 step {a} -> {bnb} (the step of the "
                 f"{'ruling 2A band verdict' if name == 'SA_Cl' else 'HANDOVER-rule verdict'}, row "
                 f"nband_sum_scan_max_rel_change_Re_eps_ii_1064nm_532nm_{tag} of this batch: {verdict}): value = "
                 f"Delta n({bnb}) - Delta n({a}) at 1064 nm; {trend}; {oth}; largest principal-index change "
                 f"{res['1064']['dni']:.5f} (1064 nm){bctxt}; Delta n is frame-independent; frame of the tensors: {fr}")
        row(S, f"nband_sum_scan_abs_change_Delta_n_1064nm_{tag}", f"{res['1064']['ddn']:.5f}", "-", lotb, src, note2, ins,
            dict(item=5, step=[a, bnb], full=res["1064"]["ddn"], addition=name not in ("SA_Cl", "SA_SO4")))
        if name == "SA_Cl":
            cmp("SA_Cl Re eps change 1224 -> 1632 (ruling 2A)", "L349 note", "Re eps change 0.50 %",
                f"Re eps change {100 * max(r1, r5):.2f} %", LN(349)[8], 2, 100 * max(r1, r5))
            cmp("SA_Cl Delta n(1064) change 1224 -> 1632", "L354 note", "Delta n -0.00160 (1064)",
                f"Delta n {res['1064']['ddn']:.5f} (1064)", LN(354)[8], 5, res["1064"]["ddn"])
        if name == "SA_SO4":
            cmp("SA_SO4 Re eps change 1368 -> 1824", "L549 note", "0.427 % at 1064 nm, 0.418 % at 532 nm",
                f"{100 * r1:.3f} % at 1064 nm, {100 * r5:.3f} % at 532 nm", LN(549)[8], 3, [100 * r1, 100 * r5])
            cmp("SA_SO4 |d Delta n(1064)| 1368 -> 1824", "L549 note", "|dDelta n| 0.00027",
                f"|dDelta n| {abs(res['1064']['ddn']):.5f}", LN(549)[8], 5, abs(res["1064"]["ddn"]))

    # ---------------------------------------------------------------------------- outputs
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\r\n")
    w.writerow(header)
    for r in rows:
        if len(r) != len(header):
            stop(f"row {r[:2]} has {len(r)} fields")
        w.writerow(r)
    csv_text = buf.getvalue()
    back = list(csv.reader(io.StringIO(csv_text, newline="")))
    if back != [header] + rows:
        stop("CSV round trip differs")
    mp = dict(generator=GEN, generator_md5=gen_md5, date=DATE, n_rows=len(rows), inputs=INPUTS,
              summary=dict(path=SUMMARY, first_lines=SUMMARY_LINES, md5_first_lines=SUMMARY_MD5,
                           cited_rows={str(k): list(v) for k, v in sorted(CITED.items())}),
              rows=maprows, comparisons=cmp_)
    map_text = json.dumps(jsonable(mp), indent=1) + "\n"
    readme = make_readme(rows, maprows, cmp_, gen_md5, LIN, md5b(csv_text.encode()))
    return csv_text, map_text, readme


def maprows_axes(maprows, system, key):
    r = [m for m in maprows if m["system"] == system and m.get("item") == 1 and m.get("point") == key and "axes" in m
         and m["quantity"].startswith("n_principal_")]
    if len(r) != 1:
        stop(f"axes of {system} {key}")
    return r[0]["axes"]


def jsonable(x):
    if isinstance(x, dict):
        return {str(k): jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jsonable(v) for v in x]
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    if isinstance(x, np.ndarray):
        return [jsonable(v) for v in x.tolist()]
    return x


# ------------------------------------------------------------------------------------------------ README
def make_readme(rows, maprows, cmp_, gen_md5, LIN, csv_md5):
    L = []
    a = L.append
    a("# S2 linear track: candidate summary.csv rows (2 Dec 2026)")
    a("")
    a("Session S2 (post-processing and paper writing), linear-optics track. This folder holds candidate rows only: "
      "nothing here is appended to `results/summary.csv`, and nothing is committed. Post-processing of archived "
      "outputs only (no optic, DFT or phonon run).")
    a("")
    a("## Files")
    a("")
    a(f"- `candidate_rows.csv`: {len(rows)} rows; header = summary.csv line 1; CRLF (`csv.writer(lineterminator='\\r\\n')`); "
      f"git_commit `{PENDING}`; date {DATE}. md5 at generation (with `{PENDING}`): {csv_md5}.")
    a("- `candidate_rows_map.json`: per row the full-precision value(s), the inputs with full md5, the principal axes; "
      "the comparisons with the notes and cells the rows replace.")
    a(f"- `make_linear_rows.py` (md5 {gen_md5}): the generator. `--check` regenerates in memory and compares the three "
      "files byte for byte (git_commit excepted); `--commit HASH` runs the check, verifies that commit HASH holds every "
      "cited repo file with the cited md5 (summary.csv: its first 624 lines), then stamps git_commit.")
    a(f"- `lin1550_s2.py` (md5 {INPUTS[REL + '/lin1550_s2.py']}) and `out/lin1550_s2.json` (md5 {INPUTS[LIN1550]}), "
      "`out/lin1550_s2.log`: the 1550 nm post-processing (below).")
    a("- `check_linear_rows.py`, `out/check_report.txt`: the independent second-path check (below).")
    a("")
    a("## Scope (task items)")
    a("")
    a("1. Principal refractive indices n1 <= n2 <= n3 (IPA, NC HSE scissor) at 1064, 532, 546, 1550 nm and static (the "
      "lowest optic frequency 0.008163 eV, as the existing `Delta_n_static_IPA` rows), with the principal-axis "
      "directions in the calculation frame in each note; Delta n at 546 and 1550 nm where no row exists; static IPA Delta "
      "n for KDP_a / KDP_b / KDP_c; IPA eps_inf principal values. Systems: KDP_a_Fdd2, KDP_b_ice, SA_NO3, SA_H2PO4, "
      "SA_ClO4 (A8 nbs2024), SA_Cl (V4), SA_SO4 (V4); KDP_c_midH as SI-only rows (D-6).")
    a("2. KDP_c Delta n at 1064 / 532 nm (SI only).")
    a("3. Delta n(1064) and Delta n(532) + lattice term, all on the ar1083 / A8 Delta n of record (D-2), for KDP_a, "
      "KDP_b, SA_NO3, SA_H2PO4, SA_ClO4.")
    a("4. Delta n(1064) scissor -/+0.3 eV sensitivity for KDP_a, KDP_b, SA_NO3, SA_H2PO4, SA_ClO4 (format of L353 / L548).")
    a("5. Delta n band convergence: SA_Cl (ruling 2A, 1224 -> 1632), SA_SO4 (1368 -> 1824), the polar salts' last "
      "doubling (notes of L191 / L196 / L322); plus, as an addition, the polar salts' HANDOVER x1.333 step.")
    a("6. SA_NO3 production Delta n at 1550 nm (0.18514 in the note of L569).")
    a("")
    a("## Sources (md5 checked by the generator before anything is computed)")
    a("")
    a("| file | md5 |")
    a("|---|---|")
    for p, m in INPUTS.items():
        a(f"| `{p}` | {m} |")
    a(f"| `{SUMMARY}` (first {SUMMARY_LINES} lines; append-only) | {SUMMARY_MD5} |")
    a("")
    a("Archived linopt files read by `lin1550_s2.py` (6 per system, md5 of each = the archive MD5SUMS entry, checked on "
      "the Pi before staging and again on piserver):")
    a("")
    a("| system | archive | MD5SUMS |")
    a("|---|---|---|")
    for n, r in LIN["systems"].items():
        a(f"| {n} | `{r['archive']}` | {', '.join(f'{b} {m[:8]}' for b, m in r['linopt'].items())} |")
    a("")
    a("## Method and formulas")
    a("")
    a("- Principal indices: n_i = sqrt(eigenvalues of the symmetric 3x3 Re eps(omega)) from `results[0].linear.at.<point>` "
      "(`re_eps`, `principal_eps`, `n_principal`, `principal_axes_columns` = numpy `eigh` V, column k = axis of n_k). "
      "The generator recomputes `eigh` from `re_eps` and stops if principal_eps, n_principal or delta_n differ by more "
      "than 1e-12. Delta n = n3 - n1. Values are rounded once (5 decimals, as the comparable rows). The per-component "
      "'n' of the linopt files is never used.")
    a("- Axes: orthorhombic / mm2 / 222 / mmm systems: each axis is a Cartesian axis (checked to 1e-9) and is named "
      "(KDP_a x (a_o), y (b_o), z (c); SA_Cl / SA_SO4 a, b, c). KDP_c (-42m): n_e along z, n_o degenerate in the x-y "
      "plane. Monoclinic salts (m, 2): one axis along b (y), the other two in the x-z plane, given as unit vectors with "
      "the largest component positive (the convention of L543) and as angles from +z toward +x and from c, folded into "
      "(-90, +90] deg; the angle of c in the frame comes from `system_info.json` `conventional_lattice_A`.")
    a("- 1550 nm: `lin1550_s2.py` loads `scripts/optic_analysis.py` (f0726aba) unchanged, sets its `LAMBDA_N` to "
      "(1064, 532, 546, 1550) in that process, runs the NaN gate (`tools/optic_nan_check.py` e0d17c33) on every file and "
      "then its own `read_linopt`, `point_group` (same gs.abi and symprec 1e-3 A as the JSON of record) and "
      "`linear_summary` (linear interpolation in omega at E = 1239.84198 eV nm / lambda, symmetry fill, eigh). Controls "
      "(any failure is a STOP): the staged files' md5 = the archive MD5SUMS; the 1064 / 532 / 546 / static blocks equal "
      "the JSON of record within 1e-12; the linopt header scissor and broadening equal the JSON's optic_parameters; for "
      "SA_NO3, SA_Cl and SA_SO4 the 1550 nm block equals the existing 1550 nm JSON block.")
    a("- Lattice term (item 3): KDP_a, KDP_b (diagonal tensors): n_i -> sqrt(Re eps_el,ii + eps_ion,ii) per axis, Delta n "
      "= n_max - n_min (the definition of L286 / L301). Salts: principal indices of the full tensor Re eps_el + eps_ion "
      "(incl. xz; the definition of L370 / L389 / L347). eps_el = the Re eps tensor of the Delta n row of record; eps_ion "
      "= the phonon JSON's `lattice_term[lam].eps_ion_diag` (KDP) or `lattice_term_full.eps_ion_<lam>.tensor` (salts), "
      "at the same frequency.")
    a("- Scissor sensitivity (item 4): (Delta n(-0.3 eV) - Delta n(0)) / Delta n(0) / (Delta n(+0.3 eV) - Delta n(0)) / "
      "Delta n(0) at 1064 nm in %, 1 decimal, from the -/+0.3 eV analysis JSONs (scissors checked against "
      "`results/stage2/<ID>/scissor_nc.json`; nband_sum, broadening and do_antiresonant checked equal).")
    a("- Band rows (item 5): HANDOVER rule: max over Re eps_xx, yy, zz of |eps(b) - eps(a)| / eps(a) at 1064 and 532 nm "
      "(relative to the smaller band count, the convention of band_check_linear.json; reproduced to 1e-12 for SA_Cl and "
      "SA_SO4); band uncertainty = Delta n(b) - Delta n(a) at 1064 nm. Polar salts' doubling: (Delta n(b) - Delta n(a)) / "
      "Delta n(b) in % (scan_doubling convention, as L191 / L196 / L322).")
    a("")
    a("## Checks run")
    a("")
    a("- Inputs: every file in the table above md5-checked; summary.csv first 624 lines md5 15681bcc; all cited rows "
      "L<n> checked for (system, quantity, value); every new (system, quantity) absent from summary.csv and unique here.")
    for n, r in LIN["systems"].items():
        cd = max(c["max_abs_num_dev"] for c in r["control_vs_ref"].values())
        ex = r.get("control_1550_vs_existing")
        a(f"- lin1550_s2 {n}: NaN gate {r['nan_gate']['status']} ({r['nan_gate']['n_checked']} files); "
          f"{r['pointgroup']} {r['spacegroup']}; 1064/532/546/static blocks vs `{r['ref_json']}` max dev {cd:.1e} "
          f"(identical {sum(c['identical'] for c in r['control_vs_ref'].values())}/4; differences only in "
          f"{sorted({d for c in r['control_vs_ref'].values() for d in c['differing']}) or 'none'})"
          + (f"; 1550 nm block vs `{ex['json']}`: identical {ex['identical']}" if ex else ""))
    a("- Generator: eigh reproduction of every block used (1e-12); stored axes = eigh axes; LOT carries the JSON's "
      "scissor and nband_sum; scissor of record = scissor_nc.json; lattice rows reproduce the phonon JSON's "
      "Delta_n_with_lattice (rounded to 6 decimals there; agreement within 2e-6 required) where the JSON has an entry on "
      "the same base; band rows reproduce "
      "band_check_linear.json (SA_Cl, SA_SO4) to 1e-12; CSV round trip.")
    a("- `--check` (byte-for-byte regeneration) and the independent `check_linear_rows.py` (pure Python, no numpy: "
      "Re eps re-read and interpolated directly from the archived linopt files, closed-form eigenvalues, the lattice, "
      "scissor and band arithmetic redone from the JSONs, append_rows-style key checks): results in "
      "`out/check_report.txt`.")
    a("")
    a("## Rows")
    a("")
    a("| # | system | quantity | value | unit |")
    a("|---|---|---|---|---|")
    for i, r in enumerate(rows, 1):
        a(f"| {i} | {r[0]} | `{r[1]}` | {r[2]} | {r[3]} |")
    a("")
    a("## Comparison with the notes and cells these rows replace")
    a("")
    a("| what | where | recorded | new (same format) | beyond rounding |")
    a("|---|---|---|---|---|")
    def esc(t):
        return str(t).replace("|", "\\|")

    for c in cmp_:
        a(f"| {esc(c['label'])} | {esc(c['ref'])} | {esc(c['old'])} | {esc(c['new'])} | "
          f"{'YES' if c['beyond_rounding'] else 'no'} |")
    nb = [c for c in cmp_ if c["beyond_rounding"]]
    a("")
    a(f"Differences beyond rounding: {len(nb)}" + ("." if not nb else ":"))
    for c in nb:
        a(f"- {c['label']} ({c['ref']}): recorded {c['old']}, new {c['new']}. {EXPLAIN.get(c['label'], '')}".rstrip())
    a("")
    a("## Choices, and deviations from S2_DEFAULTS")
    a("")
    for t in DEVIATIONS:
        a(f"- {t}")
    a("")
    a("## Numbers that did not become rows")
    a("")
    for t in NOT_MADE:
        a(f"- {t}")
    a("")
    a("## Questions for the owner")
    a("")
    for t in QUESTIONS:
        a(f"- {t}")
    a("")
    a("## Appending (owner's step)")
    a("")
    a("Commit this folder, run `python3 -B analysis/s2_20261202/linear/make_linear_rows.py --commit <hash>` (checks, "
      "then stamps git_commit), commit the stamped CSV, then `python3 tools/append_rows.py "
      "analysis/s2_20261202/linear/candidate_rows.csv` (dry run) and `--yes`.")
    return "\n".join(L) + "\n"


EXPLAIN = {
    "KDP_b_ice Delta n 1064 + lattice": "The go/no-go cell added the rounded lattice term -0.00898 (row L301) to "
    "0.038496; the full-precision sum is 0.0295279, the D-2 value 0.02953 (the L301 note itself gives 0.029528).",
    "KDP_b_ice Delta n 532 -> with lattice": "The L302 note value comes from 6-decimal indices (phonon JSON "
    "n_shift_xyz); full precision 0.0370965; the 5-decimal row value is 0.03710 either way.",
    "SA_H2PO4 Delta n 532 -> with lattice": "The L390 note value is the phonon JSON's 6-decimal Delta_n_with_lattice; "
    "full precision rounds to the next 6th decimal; the 5-decimal row value is 0.15616 either way.",
}

DEVIATIONS = [
    "None of S2_DEFAULTS D-1 to D-17 is departed from. D-1: every value is computed from full-precision JSON values and "
    "rounded once; where a go/no-go cell or note printed a value from rounded inputs, the note gives both. D-2: all "
    "lattice rows on the ar1083 / A8 base (KDP_b 0.02953 from its ar1083-based term; the go/no-go cell 0.02952 used the "
    "rounded term -0.00898). D-6: KDP_c rows say SI ONLY in the note.",
    "KDP_a lattice term recomputed on the ar1083 base (task item 3): the phonon JSON (d6f4706a) has no ar1083 entry, but "
    "its eps_ion_diag at 1064 / 532 nm and the diagonal ar1083 Re eps allow the exact recomputation, so no mixed-base "
    "value is used. Rows L286 / L287 remain route-R terms; the notes give the base difference.",
    "Additions beyond the task list: for the polar salts (SA_NO3, SA_H2PO4, SA_ClO4) the HANDOVER x1.333 step (693 -> "
    "924, 759 -> 1012, 1518 -> 2024) as two rows each (max |rel. change of Re eps_ii| at 1064 / 532 nm; Delta n "
    "change at 1064 nm), the same pair of quantities as for SA_Cl and SA_SO4, so that the error budget has one band rule "
    "for every salt. They are marked `addition` in candidate_rows_map.json and can be dropped without affecting any "
    "other row.",
    "For the monoclinic salts the HANDOVER rule is evaluated on the Cartesian diagonal Re eps_xx, yy, zz of the "
    "calculation frame (as the SA_SO4 criterion does); the xz change and the principal-eps change are given in the note.",
    "Two relative-change conventions, each as its precedent: HANDOVER-rule rows relative to the smaller band count "
    "(band_check_linear.json); doubling rows relative to the larger band count (scan_doubling, as L191 / L196 / L322).",
    "SA_NO3 Delta n(1550) (item 6) is sourced from this track's rerun on the archived production linopt files "
    "(lin1550_s2.json), which is identical to the 29 Nov item 3.6 block (reports/item36_20261129/c/c1_lin/lin1550.json, "
    "cited in the L569 note); SA_Cl / SA_SO4 1550 nm n rows keep the source of L351 / L546 (identical to the rerun).",
    "lin1550_s2.py control tolerance: 1e-12 absolute instead of exact identity, because the JSONs of record were written "
    "on other machines / numpy builds; the observed differences are <= 4.4e-16 and sit only in the symmetry-fit residual "
    "diagnostic and, for SA_H2PO4 532 nm, in the smallest eigenvalue (rounding in eigh).",
    "LOT strings are taken from the Delta n row of record of each system (L167, L200, L183, L172, L326, L349, L544) with "
    "'vc-relaxed geometry' replaced by 'fixed-cell relaxed geometry at the X-ray cell (results/ERRATA.md, 27 Nov 2026)' "
    "(SA_H2PO4, SA_ClO4); KDP_c has no row of record, its LOT is written from its JSON and scissor_nc.json. KDP LOTs keep "
    "'PBE+D3(BJ) geometry' as in L167 / L200.",
]
NOT_MADE = [
    "SA_NO3 Delta n at 546 nm as a plain row: not made, as instructed (L543 holds the 546 nm apparent principal cuts, "
    "whose largest value 0.20372 = n3 - n1, also in the L184 note); the SA_NO3 546 nm principal n row is made.",
    "SA_Cl and SA_SO4 Delta n at 1550 nm: rows exist (L351, L546); only their principal n at 1550 nm is new.",
    "KDP_c lattice term: none (KDP_c is dynamically unstable at Gamma, row L263; the go/no-go cell is MISSING by design).",
    "KDP_c Delta n scissor sensitivity: the -/+0.3 eV optic outputs are archived (12 linopt files in "
    "/root/sulfa-nlo-archive/piserver/ar1083/KDP_c_midH/production_ar1083) but were never analysed; not requested (D-6 "
    "asks only for SI Delta n rows), so not made.",
    "Lattice term at 1550 nm: the phonon JSONs hold eps_ion at 1550 nm, but no 1550 nm lattice row was requested.",
    "KDP_a / KDP_b Delta n band convergence on the ar1083 route: no band scan exists on this route (note of L197 for KDP_b); "
    "no row possible without new optic runs.",
    "Plain Delta n rows at 1064 / 532 nm and static for the salts and at 1064 / 532 nm for KDP_a / KDP_b: they exist "
    "(L167/168, L200/201, L172-174, L183-185, L326-328, L349-352, L544-547).",
]
QUESTIONS = [
    "Keep the six polar-salt HANDOVER-rule rows (an addition) for the convergence table / error budget, or drop them and "
    "quote only the doubling rows?",
    "KDP_c (SI only): is the full set (principal n at five points, eps_inf, Delta n at 546 / 1550 / static / 1064 / 532 "
    "nm) wanted, or only Delta n at 1064 / 532 nm?",
    "Should the KDP_c -/+0.3 eV runs (archived, never analysed) and the 1550 nm lattice term be turned into rows in a "
    "later batch?",
]


# ------------------------------------------------------------------------------------------------ main
def mask_commit(text):
    rows = list(csv.reader(io.StringIO(text, newline="")))
    return [r[:7] + [PENDING] + r[8:] if i else r for i, r in enumerate(rows)]


def check(csv_text, map_text, readme):
    bad = []
    for fn, new in ((F_CSV, csv_text), (F_MAP, map_text), (F_README, readme)):
        p = os.path.join(HERE, fn)
        if not os.path.isfile(p):
            bad.append(f"{fn}: missing")
            continue
        with open(p, "rb") as f:
            old = f.read().decode()
        if fn == F_CSV:
            same = (mask_commit(old) == mask_commit(new)) and old.count("\r\n") == new.count("\r\n") and \
                   len(old) - len(new) == sum(len(r[7]) - len(PENDING) for r in list(csv.reader(io.StringIO(old, newline="")))[1:])
        else:
            same = (old == new)
        if not same:
            bad.append(f"{fn}: differs from the regenerated text")
    return bad


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--check", action="store_true")
    g.add_argument("--commit", metavar="HASH")
    A = ap.parse_args()
    csv_text, map_text, readme = build()
    if A.check or A.commit:
        bad = check(csv_text, map_text, readme)
        if bad:
            stop("check FAILED:\n" + "\n".join(bad))
        print(f"check OK: {F_CSV}, {F_MAP}, {F_README} = regenerated text (git_commit excepted)")
        if not A.commit:
            return
        h = A.commit
        if subprocess.run(["git", "-C", REPO, "cat-file", "-e", f"{h}^{{commit}}"]).returncode:
            stop(f"unknown commit {h}")
        errs = []
        for rel, m in list(INPUTS.items()) + [(GEN, md5(GEN))]:
            p = subprocess.run(["git", "-C", REPO, "show", f"{h}:{rel}"], capture_output=True)
            if p.returncode or md5b(p.stdout) != m:
                errs.append(f"{rel}: not in {h} with md5 {m}")
        p = subprocess.run(["git", "-C", REPO, "show", f"{h}:{SUMMARY}"], capture_output=True)
        if p.returncode or md5b(b"".join(p.stdout.splitlines(keepends=True)[:SUMMARY_LINES])) != SUMMARY_MD5:
            errs.append(f"{SUMMARY}: first {SUMMARY_LINES} lines differ in {h}")
        if errs:
            stop("commit check FAILED:\n" + "\n".join(errs))
        rows = list(csv.reader(io.StringIO(csv_text, newline="")))
        buf = io.StringIO()
        w = csv.writer(buf, lineterminator="\r\n")
        for i, r in enumerate(rows):
            w.writerow(r if i == 0 else r[:7] + [h] + r[8:])
        with open(os.path.join(HERE, F_CSV), "w", newline="") as f:
            f.write(buf.getvalue())
        print(f"stamped git_commit = {h} in {F_CSV} ({len(rows) - 1} rows)")
        return
    for fn, t in ((F_CSV, csv_text), (F_MAP, map_text), (F_README, readme)):
        with open(os.path.join(HERE, fn), "w", newline="") as f:
            f.write(t)
    print(f"wrote {F_CSV} ({csv_text.count(chr(13) + chr(10)) - 1} rows), {F_MAP}, {F_README} in {HERE}")


if __name__ == "__main__":
    main()
