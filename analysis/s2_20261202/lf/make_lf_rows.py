#!/usr/bin/env python3
"""make_lf_rows.py -- S2 lf track (2 Dec 2026): candidate results/summary.csv rows for local fields, scissor bookkeeping
and gap details. Post-processing only: arithmetic and 3x3 diagonalisation on existing, md5-checked files (no optic,
DFT, DFPT or phonon run).

Rows (systems KDP_a_Fdd2, KDP_b_ice, KDP_c_midH, SA_NO3, SA_H2PO4, SA_ClO4, SA_Cl, SA_SO4):
  1. Delta_n_static_DFPT_{hse|hse_nc|sciss0}_LF_change: % change of the static Delta n from the IPA optic tensor (lowest
     optic frequency) to the DFPT eps_inf with local fields, at the same scissor (HSE NC scissor / no scissor);
  2. eps_inf_mean_DFPT_*_LF_change and eps_inf_principal_DFPT_*_LF_change: the same for the mean and the principal eps;
  3. Delta_n_static_QE_ph_LF_change for KDP_a, KDP_b, KDP_c, SA_H2PO4 (QE ph.x full vs lnoloc; SA_ClO4 / SA_NO3 rows
     L305 / L311 exist and are reproduced as controls);
  4. scissor_NC_minus_US_error_budget (D-15) where a US Delta_HSE exists;
  5. E_gap_PBE_band_edges_type, E_gap_PBE_direct_band_edges, E_gap_PBE_direct_minus_fundamental_band_edges (8 systems);
     scissor_NC (eV) and scissor_NC_Ha (Ha) for the six systems without a scissor_NC row.
Every input is md5-checked (INPUTS); results/summary.csv (append-only) is checked on its first 624 lines.

usage (from any directory; paths are resolved from this file):
  python3 -B make_lf_rows.py             write candidate_rows.csv, candidate_rows_map.json and README.md here
  python3 -B make_lf_rows.py --check     regenerate in memory and compare byte for byte with the three files
                                         (git_commit column of candidate_rows.csv excepted); exit 1 on a difference
  python3 -B make_lf_rows.py --commit H  --check, then verify that commit H holds every cited repo file with the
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
REL = "analysis/s2_20261202/lf"
GEN = f"{REL}/make_lf_rows.py"
F_CSV, F_MAP, F_README = "candidate_rows.csv", "candidate_rows_map.json", "README.md"
DATE = "2026-12-02"
PENDING = "PENDING_COMMIT"
SUMMARY, SUMMARY_LINES, SUMMARY_MD5 = "results/summary.csv", 624, "dd238c49e0b1cae8fec84ceb8dc2ffe8"
HEADER = ["system", "quantity", "value", "unit", "level_of_theory", "source_file", "date", "git_commit", "note"]
HA_EV = 27.211386245988  # CODATA 2018, as scripts/scissor.py
FOUR_PI, TWO_PI = 4.0 * math.pi, 2.0 * math.pi
ARCH = "/root/sulfa-nlo-archive"
QEJ = f"{REL}/out/qe_ph_eps.json"

INPUTS = {
    "results/stage5/KDP_a_Fdd2/s5_nc/eps_inf_lf_vs_ipa.json": "cebc6bdc315684a662f139dcf16c10a7",
    "results/stage5/KDP_b_ice/s5_nc/eps_inf_lf_vs_ipa.json": "73ea2c411e59f38ca863823486411d32",
    "results/stage5/KDP_c_midH/s5_nc/eps_inf_lf_vs_ipa.json": "e8a550c33bbb353dc0d423ee883ec82a",
    "results/stage5/SA_NO3/eps_inf_lf_vs_ipa.json": "9182214d300ef57d7af0a8743958f8dc",
    "results/stage5/SA_H2PO4/hse_nc/eps_inf_lf_vs_ipa.json": "f94fe6edff4e7bbaec9baa8567d6ec59",
    "results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.json": "a0ab1e1db9de7228c5ccd864ed892141",
    "results/stage5/SA_Cl/eps_inf_lf_vs_ipa.json": "0fbc421accb9e9fd22606dde75b0a525",
    "results/stage5/SA_SO4/eps_inf_lf_vs_ipa.json": "5d2c6fd953c9e9ca295cb99288177916",
    "results/stage5/KDP_a_Fdd2/s5_nc/emacro_cart.txt": "0899f2910c426d1b8220ad87dd1bf29e",
    "results/stage5/KDP_b_ice/s5_nc/emacro_cart.txt": "53a9d4ebab5313988d820028f4117512",
    "results/stage5/KDP_c_midH/s5_nc/emacro_cart.txt": "452a16ea25a96faec57a03fd7cd74c5a",
    "results/stage5/SA_NO3/emacro_cart.txt": "c7ae09daf7082b94cff1b05181843d0a",
    "results/stage5/SA_H2PO4/hse_nc/emacro_cart.txt": "7bc15830e0b535bb23abd24256773e12",
    "results/stage5/SA_H2PO4/emacro_cart.txt": "8afdc4a1953029a79c81af1eb84797d4",
    "results/stage5/SA_ClO4/emacro_cart.txt": "b0e0a5e0ba4e9c8b1448ef03f0b1b309",
    "results/stage5/SA_Cl/emacro_cart.txt": "6e369527e9aacb5fc8f93fe0a9f2fbc0",
    "results/stage5/SA_SO4/emacro_cart.txt": "8e367fe82c96057a99f3c1d73621fdd7",
    "results/stage5/KDP_a_Fdd2/s5_nc/eps_sciss0_DDB": "224fb824c1653d18e9dfe8d45e49b9df",
    "results/stage5/KDP_a_Fdd2/s5_nc/eps_hse_DDB": "247fe00d7fe6ba52ed99837dc139c33c",
    "results/stage5/KDP_b_ice/s5_nc/eps_sciss0_DDB": "d7d3a44257e3255df4d2f81d7984515e",
    "results/stage5/KDP_b_ice/s5_nc/eps_hse_DDB": "b41bdb1fba0b41dc987acee4292a5268",
    "results/stage5/KDP_c_midH/s5_nc/eps_sciss0_DDB": "85c1066ec10c817dbf4e0e4ab4d50d42",
    "results/stage5/KDP_c_midH/s5_nc/eps_hse_DDB": "4e09203d12617c828585fb9429a722f2",
    "results/stage5/SA_NO3/eps_sciss0_DDB": "c20eb104677e8293b14a7b0bb887d95a",
    "results/stage5/SA_NO3/eps_hse_DDB": "d8223de2a5dbcaaebbbf1a92b6c3b410",
    "results/stage5/SA_ClO4/eps_sciss0_DDB": "7a7224d26dbf5bf1c125141b5240d1a2",
    "results/stage5/SA_ClO4/eps_hse_DDB": "84cfd7238e49206654da3e5da2bf1e3a",
    "results/stage5/SA_Cl/eps_sciss0_DDB": "6b7ceeb93740a917e1a67e61d8f613a8",
    "results/stage5/SA_Cl/eps_hse_DDB": "97e938edff6c01727b48c261dc8bc2df",
    "results/stage5/SA_SO4/eps_sciss0_DDB": "cd97567b174f37b96ef44eb88af7045e",
    "results/stage5/SA_SO4/eps_hse_DDB": "375080f9ca35c9eab078af86c024b853",
    "results/stage5/SA_H2PO4/hse_nc/eps_hse_DDB": "aead2880ac376d572ab6229fa45c0c6a",
    "results/stage5/SA_H2PO4/eps_sciss0_DDB": "52c2b0a72858f16ad1f5cde4a29df29d",
    "results/stage5/SA_H2PO4/anaddb_eps_sciss0_anaddb.nc": "86df49ab2f2b59c929435165a134e11d",
    "results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json": "6105ddfb9904e666df1650fbcf0dee54",
    "results/stage3/KDP_b_ice/production_ar1083/optic_hse_analysis.json": "eeae75c74237faaae119a87ee484a1a8",
    "results/stage3/KDP_c_midH/production_ar1083/optic_hse_analysis.json": "44048ef45aba5d90007a61d2e752ba97",
    "results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json": "81730d4eb02993f24fc9bddac0eae84f",
    "results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json": "0c13fb5e0abc66ad406da2b81caf1025",
    "results/stage3/KDP_b_ice/production_ar1083/optic_pbe_analysis.json": "2273006baa391afab069a550af2d3dfe",
    "results/stage3/SA_NO3/production_ar1083/optic_pbe_analysis.json": "268a8910695a9726333576c2b6549962",
    "results/stage3/SA_H2PO4/production_ar1083/optic_pbe_analysis.json": "43bb8e4175e72c73e7cc55eaad313c12",
    "results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json": "ae795c508b81b16c3b86f76f0c9f9b65",
    "results/stage3/SA_ClO4/a8_ar1083/optic_pbe_nbs2024_analysis.json": "7509fcbbc7c7b783f3b4a36fda0cb506",
    "results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_analysis.json": "e85efcea4b554de375b7bb42d5302de5",
    "results/stage3/SA_Cl/msi_reruns_ar1083/optic_pbe_analysis.json": "4cd468fd9e8bac63cea36c6a7640f97b",
    "results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_analysis.json": "c6a6cf8106af649fdc07a2a6e4be3913",
    "results/stage3/SA_SO4/msi_reruns_ar1083/optic_pbe_analysis.json": "12a159e4fe59754f6db58a4280f57a16",
    "results/stage3/KDP_a_Fdd2/production/optic_pbe_analysis.json": "f7610895db1f16d6b1133862dbe7537c",
    "results/stage3/KDP_c_midH/production/optic_pbe_analysis.json": "990d11b2d285a4b922d281a00b37785a",
    "results/stage3/SA_ClO4/production/optic_pbe_analysis.json": "2d81eae0fee4fc90bdadc623466c7a8c",
    "results/stage3/SA_ClO4/production_ar1083/optic_hse_analysis.json": "5a7d2991375a39687aadfefc17f5b1db",
    f"{REL}/out/KDP_a_Fdd2_optic_hse_analysis.json": "baea9a91909ab8f22f80681258cada48",
    f"{REL}/out/KDP_a_Fdd2_optic_pbe_analysis.json": "04a67aec2e51937a7f6f613d48ad8641",
    f"{REL}/out/KDP_c_midH_optic_hse_analysis.json": "dc0af52af00e695e0db9fb206b6c8075",
    f"{REL}/out/KDP_c_midH_optic_pbe_analysis.json": "c562ee47196c9dfd3eed63d7fa601243",
    QEJ: "a87ba8cf10b16cc84bd9f658e91f41b9",
    "results/stage2/KDP_a_Fdd2/scissor_nc.json": "fd09be471d14c40694825f5cc6cbb575",
    "results/stage2/KDP_b_ice/scissor_nc.json": "0fc2dfa514e319fda4f547cd10e5a660",
    "results/stage2/KDP_c_midH/scissor_nc.json": "e8d126893743a54c08623c52a86f1684",
    "results/stage2/SA_Cl/scissor_nc.json": "904da1899081cf62ec8bbc34b6fb1a71",
    "results/stage2/SA_ClO4/scissor_nc.json": "27801a01c0757b71f125b9cb8bd5cafd",
    "results/stage2/SA_H2PO4/scissor_nc.json": "ae4f010a8c3393f0edb85c002a13fd66",
    "results/stage2/SA_NO3/scissor_nc.json": "50481a5951658ffa7f858c3721b72183",
    "results/stage2/SA_SO4/scissor_nc.json": "d768d38b395616427d1b14c0365dffc0",
    "results/stage2/KDP_a_Fdd2/band_edges.json": "3a4ee27f9c64781c13622c3c6a073a7a",
    "results/stage2/KDP_b_ice/band_edges.json": "8911c0e317d1e88b1ec0e6cc9218b751",
    "results/stage2/KDP_c_midH/band_edges.json": "a7da155e4541fe8a336a6a8e882bdc0b",
    "results/stage2/SA_Cl/band_edges.json": "ca97d1bdb3ee5d88ff543369f2ac761b",
    "results/stage2/SA_ClO4/band_edges.json": "3203e551192a6dd62a786d0bceca335d",
    "results/stage2/SA_H2PO4/band_edges.json": "04521349dc5e1e104c70c7dab4fd5639",
    "results/stage2/SA_NO3/band_edges.json": "c7703f36da3d3958068298f221dae6fe",
    "results/stage2/SA_SO4/band_edges.json": "ccc7f820f7667b88469b373f285869a8",
    "results/stage2/KDP_a_Fdd2/scissor.json": "401973d0453ab5e0863e98285ea8eb17",
    "results/stage2/KDP_b_ice/scissor.json": "f93f5b26ef47b153f4fcdb5889e9137d",
    "results/stage2/KDP_c_midH/scissor.json": "eb29f708d9459d02254afa8feda064af",
    "results/stage2/SA_ClO4/scissor.json": "1d5bb2fb1ec0590e4a893f36784077a3",
    "results/stage2/SA_H2PO4/scissor.json": "8dcdb9d6d8bf4a16d9ce8da1293f8207",
    "results/stage2/SA_NO3/scissor.json": "188baa83dadaf2fa5198aa355bc22612",
    "systems/KDP_a_Fdd2/system_info.json": "6a781aaa43daf9916e8f69f4b0380b85",
    "systems/KDP_b_ice/system_info.json": "1b1b930633befca7d97003354899b746",
    "systems/KDP_c_midH/system_info.json": "fc38080b4d956d56d0679b7f5755b339",
    "systems/SA_NO3/system_info.json": "63a10d7933937f20395289163618626c",
    "systems/SA_H2PO4/system_info.json": "872218ebd214a1652c82653ed9866bac",
    "systems/SA_ClO4/system_info.json": "e92069d0796999328947c5707c460150",
    "systems/SA_Cl/system_info.json": "9fc712cc586955e76ba03db2928c08d0",
    "systems/SA_SO4/system_info.json": "a91d1a5d2e138a965ace3d957d5f3d7f",
    "scripts/band_edges.py": "33e55e391a9e6841f8d4e2c24957c813",
    "scripts/dfpt_eps_lf.py": "313ea5b580b97b46a10b70a55fac8044",
    "scripts/optic_analysis.py": "f0726aba799e893061f3ff2c8b2d96e2",
    f"{REL}/parse_qe_ph_eps.py": "09f6b8699bab8052cc25490b27025014",
}

SYSTEMS = ["KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH", "SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4"]
SALT = {s: s.startswith("SA_") for s in SYSTEMS}
# symmetry class of eps: diag (orthorhombic / tetragonal, principal axes = x, y, z), uniax (KDP_c, -42m: o = x = y, e = z),
# mono (b-unique monoclinic or P2_1: y = b principal, the other two in the a-c plane)
SYM = {"KDP_a_Fdd2": "diag", "KDP_b_ice": "diag", "KDP_c_midH": "uniax", "SA_NO3": "mono", "SA_H2PO4": "mono",
       "SA_ClO4": "mono", "SA_Cl": "diag", "SA_SO4": "diag"}
# Cartesian calculation frame of every tensor (systems/<ID>/system_info.json "frame"; the same text in the DFPT rows)
FRAME = {
    "KDP_a_Fdd2": "Fdd2 calculation frame x||a, y||b, z||c of the orthorhombic cell (point group mm2)",
    "KDP_b_ice": "orthorhombic P2_12_12_1 frame x||a, y||b, z||c (point group 222)",
    "KDP_c_midH": "KDP tetragonal frame x||a, y||b, z||c (point group -42m)",
    "SA_NO3": "calculation frame x||a, y||b, z = x cross y (Cc, point group m)",
    "SA_H2PO4": "calculation frame x||a, y||b, z = x cross y (Pc, point group m)",
    "SA_ClO4": "calculation frame x||a, y||b, z = x cross y (P2_1, point group 2)",
    "SA_Cl": "calculation frame x||a, y||b, z||c (the CIF's Pbnb setting of space group 56, point group mmm)",
    "SA_SO4": "calculation frame x||a, y||b, z||c (the CIF's Pbcn setting of space group 60, point group mmm)",
}
FRAME_KEY = {"KDP_a_Fdd2": "Fdd2 calculation frame", "KDP_b_ice": "P2_12_12_1 frame", "KDP_c_midH": "tetragonal frame",
             "SA_NO3": "(Cc, point group m)", "SA_H2PO4": "(Pc, point group m)", "SA_ClO4": "(P2_1, point group 2)",
             "SA_Cl": "Pbnb", "SA_SO4": "Pbcn"}

S5 = {"KDP_a_Fdd2": "results/stage5/KDP_a_Fdd2/s5_nc", "KDP_b_ice": "results/stage5/KDP_b_ice/s5_nc",
      "KDP_c_midH": "results/stage5/KDP_c_midH/s5_nc", "SA_NO3": "results/stage5/SA_NO3",
      "SA_H2PO4": "results/stage5/SA_H2PO4/hse_nc", "SA_ClO4": "results/stage5/SA_ClO4",
      "SA_Cl": "results/stage5/SA_Cl", "SA_SO4": "results/stage5/SA_SO4"}

ST3 = "results/stage3"
ORIG = {  # where the IPA optic runs ran and where they are archived (from the rows of record that cite them)
    "KDP_a_Fdd2": "piserver:/data/runs/ar1083/KDP_a_Fdd2/production_ar1083, ARM64 optic 10.8.3, 1 rank; archive "
                  f"{ARCH}/piserver/ar1083/KDP_a_Fdd2/production_ar1083",
    "KDP_b_ice": "piserver:/data/runs/ar1083/KDP_b_ice/production_ar1083, ARM64 optic 10.8.3, 1 rank; archive "
                 f"{ARCH}/piserver/ar1083/KDP_b_ice/production_ar1083",
    "KDP_c_midH": "piserver:/data/runs/ar1083/KDP_c_midH/production_ar1083, ARM64 optic 10.8.3, 1 rank; archive "
                  f"{ARCH}/piserver/ar1083/KDP_c_midH/production_ar1083",
    "SA_NO3": "snlo-s1:/data/runs/ar1083/SA_NO3/production_ar1083, optic c038e3cd, 4 ranks; archive "
              f"{ARCH}/skdt/s1/ar1083/SA_NO3/production_ar1083",
    "SA_H2PO4": "msi:/data/runs/ar1083/SA_H2PO4/production_ar1083, optic c038e3cd, 1 rank; archive "
                f"{ARCH}/msi/ar1083/SA_H2PO4/production_ar1083",
    "SA_ClO4": "snlo-s4:/data/runs/conv/nb22/SA_ClO4/a8/runs, optic c038e3cd, 1 rank per job; archive "
               f"{ARCH}/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs",
    "SA_Cl": f"msi:/data/runs/v4_reruns/SA_Cl/run, optic c038e3cd, 1 rank; archive {ARCH}/msi/v4_reruns/SA_Cl/run",
    "SA_SO4": f"msi:/data/runs/v4_reruns/SA_SO4/run, optic c038e3cd, 1 rank; archive {ARCH}/msi/v4_reruns/SA_SO4/run",
}
D16 = (" (the archived 10.8.3 no-scissor run, analysed in this track on piserver by scripts/optic_analysis.py md5 "
       "f0726aba, D-16)")
# one entry per (system, case): q = quantity tag; s5case = case name in the stage-5 JSON (None: no JSON);
# em/sec = emacro file and section; ddb; ipa = IPA reference of the new row; dfpt_row / ipa_row = summary.csv lines
CASES = {}
for _s, _hse_row, _s0_row, _ipa_row in (("KDP_a_Fdd2", 214, 212, None), ("KDP_b_ice", 224, 222, None),
                                       ("KDP_c_midH", 221, 219, None), ("SA_NO3", 209, 207, 185),
                                       ("SA_H2PO4", 211, 146, 174), ("SA_ClO4", 179, 177, 328),
                                       ("SA_Cl", 553, 551, 352), ("SA_SO4", 624, 617, 547)):
    d5 = S5[_s]
    hq = "hse_nc" if _s == "SA_H2PO4" else "hse"
    CASES[(_s, "hse")] = dict(q=hq, s5case=hq, em=f"{d5}/emacro_cart.txt", sec="hse", ddb=f"{d5}/eps_hse_DDB",
                              dfpt_row=_hse_row, ipa_row=_ipa_row)
    CASES[(_s, "sciss0")] = dict(q="sciss0", s5case="sciss0", em=f"{d5}/emacro_cart.txt", sec="sciss0",
                                 ddb=f"{d5}/eps_sciss0_DDB", dfpt_row=_s0_row, ipa_row=None)
CASES[("SA_H2PO4", "sciss0")].update(s5case=None, em="results/stage5/SA_H2PO4/emacro_cart.txt",
                                     ddb="results/stage5/SA_H2PO4/eps_sciss0_DDB",
                                     nc="results/stage5/SA_H2PO4/anaddb_eps_sciss0_anaddb.nc")
for _s in ("KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH", "SA_NO3", "SA_H2PO4"):
    CASES[(_s, "hse")]["ipa"] = f"{ST3}/{_s}/production_ar1083/optic_hse_analysis.json"
for _s in ("KDP_b_ice", "SA_NO3", "SA_H2PO4"):
    CASES[(_s, "sciss0")]["ipa"] = f"{ST3}/{_s}/production_ar1083/optic_pbe_analysis.json"
for _s in ("KDP_a_Fdd2", "KDP_c_midH"):
    CASES[(_s, "sciss0")]["ipa"] = f"{REL}/out/{_s}_optic_pbe_analysis.json"
CASES[("SA_ClO4", "hse")]["ipa"] = f"{ST3}/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json"
CASES[("SA_ClO4", "sciss0")]["ipa"] = f"{ST3}/SA_ClO4/a8_ar1083/optic_pbe_nbs2024_analysis.json"
for _s in ("SA_Cl", "SA_SO4"):
    CASES[(_s, "hse")]["ipa"] = f"{ST3}/{_s}/msi_reruns_ar1083/optic_hse_analysis.json"
    CASES[(_s, "sciss0")]["ipa"] = f"{ST3}/{_s}/msi_reruns_ar1083/optic_pbe_analysis.json"
IPA_RUN = {"hse": "optic_hse", "sciss0": "optic_pbe"}
IPA_RUN_NAME = {("SA_ClO4", "hse"): "optic_hse_nbs2024", ("SA_ClO4", "sciss0"): "optic_pbe_nbs2024"}
SCISS0_TXT = {
    "KDP_a_Fdd2": "no scissor (optic scissor 0)", "KDP_b_ice": "no scissor (optic scissor 0)",
    "KDP_c_midH": "no scissor (optic scissor 0)", "SA_NO3": "no scissor (optic scissor 0)",
    "SA_H2PO4": "no scissor (optic scissor 0)",
    "SA_ClO4": "no scissor (optic scissor 0; 0 NaN lines in its linopt files, PROGRESS 26 Nov)",
    "SA_Cl": "optic scissor 1e-10 Ha (NaN guard, 0 of record; Anantha 26 Nov; effect <= 1.3e-8)",
    "SA_SO4": "optic scissor 1e-10 Ha (NaN guard, 0 of record; Anantha 26 Nov; effect measured on SA_Cl <= 1.3e-8)",
}
NBS_TXT = {"KDP_a_Fdd2": "440", "KDP_b_ice": "880", "KDP_c_midH": "440", "SA_NO3": "924 (11 x nocc 84)",
           "SA_H2PO4": "1012 (11 x nocc 92)", "SA_ClO4": "2024 (22 x nocc 92)", "SA_Cl": "1632 (6 x nocc 272)",
           "SA_SO4": "1824 (6 x nocc 304)"}

# differences beyond rounding between a new value and the note value it replaces that are expected, with the reason
EXPECTED_DIFF = {
    (179, "IPA Delta n of the note"): "the L179 note used the 1012-band 10.8.3 HSE-scissor IPA "
                                      "(production_ar1083/optic_hse_analysis.json md5 5a7d2991); the new row is "
                                      "re-based on the A8 2024-band IPA of record, row L328 (D-2)",
    (177, "IPA Delta n of the note"): "the L177 note used the ABINIT 10.0.3 no-scissor IPA (production/"
                                      "optic_pbe_analysis.json md5 2d81eae0); the new row uses the 10.8.3 A8 "
                                      "2024-band no-scissor IPA (a8_ar1083/optic_pbe_nbs2024_analysis.json md5 "
                                      "7509fcbb), as the task specifies",
    (224, "principal eps 3 of the note"): "rounding slip in the L224 note: the third principal eps change is "
                                          "-7.3459 % (stage-5 JSON and here), which rounds to -7.3, not -7.4 "
                                          "(double rounding via -7.35); the row gives -7.35",
    (305, "ABINIT sciss0 Delta n LF in the QE note"): "L305 quotes the ABINIT sciss0 change against the 10.0.3 "
                                                      "IPA (md5 2d81eae0); re-based on 7509fcbb",
    (305, "ABINIT sciss0 principal eps LF in the QE note"): "as above (re-based IPA reference 7509fcbb)",
    (305, "QE - ABINIT points in the QE note"): "follows from the re-based ABINIT sciss0 change (7509fcbb)",
}

NC_ROWS = {"KDP_a_Fdd2": 162, "KDP_b_ice": 161, "KDP_c_midH": 150, "SA_NO3": 153, "SA_H2PO4": 151, "SA_ClO4": 152}
US_ROWS = {"KDP_a_Fdd2": 21, "KDP_b_ice": 23, "KDP_c_midH": 25, "SA_NO3": 42, "SA_H2PO4": 66, "SA_ClO4": 48}
US_DELTA_ROW = {"SA_NO3": 30, "SA_H2PO4": 64, "SA_ClO4": 33}  # KDP: Delta_HSE in the LoT of the optic_scissor row
US_QMA_ROW = {"KDP_a_Fdd2": 20, "KDP_b_ice": 22, "KDP_c_midH": 24}  # salts: in the note of the optic_scissor row
SENS_ROWS = {"KDP_a_Fdd2": 190, "KDP_b_ice": 202, "KDP_c_midH": 74, "SA_NO3": 189, "SA_H2PO4": 195, "SA_ClO4": 330,
             "SA_Cl": 353, "SA_SO4": 548}
GAP_ROWS = {"KDP_a_Fdd2": 34, "KDP_b_ice": 35, "KDP_c_midH": 36, "SA_NO3": 38, "SA_H2PO4": 37, "SA_ClO4": 40,
            "SA_Cl": 58, "SA_SO4": 73}
SCNC_ROWS = {"SA_Cl": 193, "SA_SO4": 194}

# QE ph.x (archived outputs, parsed by parse_qe_ph_eps.py on piserver into out/qe_ph_eps.json)
QE_SYS = ["KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH", "SA_H2PO4"]
QE_CTRL = {"SA_ClO4": 305, "SA_NO3": 311}
QE_MD5 = {
    ("KDP_a_Fdd2", "full"): "12c3b58b36161d20507641fce73ee920",
    ("KDP_a_Fdd2", "full_L228_source"): "1f9ea97ecffec25cedf6e704bdb317d4",
    ("KDP_a_Fdd2", "lrpa"): "6f773b899f197b311f625a51a1ead170",
    ("KDP_a_Fdd2", "lnoloc"): "a9f9f8a24ce371d52030b17f27d14f5b",
    ("KDP_b_ice", "full"): "1fcfdebb50f85abe99962d19bc3171c7",
    ("KDP_b_ice", "lrpa"): "f8223543fc9ca74e78199bbf9a8297ee",
    ("KDP_b_ice", "lnoloc"): "1d10038795e5e97f3c925d6c177a3dfd",
    ("KDP_c_midH", "full"): "b0441dd61fd9717143f7d82fa3a32170",
    ("KDP_c_midH", "lrpa"): "9b9e203397c49b55e4ba23a6a82ec686",
    ("KDP_c_midH", "lnoloc"): "d599fa18db0d3e7a8d9a1447dadf924b",
    ("SA_H2PO4", "full"): "ff727a624c35a02893a3470a7894ff23",
    ("SA_H2PO4", "lrpa"): "245c8c5f0decdd40951ae5124f8598fc",
    ("SA_H2PO4", "lnoloc"): "68047a258f31bd11ff813ebd4490cc78",
    ("SA_ClO4", "full"): "719b79a8d89cc5ecc8c3476a669b8235",
    ("SA_ClO4", "lrpa"): "7c596babde328b730df3aca4d5a30750",
    ("SA_ClO4", "lnoloc"): "2686a747e69541c4b470a575d8fbe281",
    ("SA_NO3", "full"): "b80323d08c30d4f3f100fafd7c594702",
    ("SA_NO3", "lrpa"): "c651126baacafc5e0d91a46b39e7df53",
    ("SA_NO3", "lnoloc"): "559bd55eb8d639d5a7fb66c3da5dd7df",
}
QE_ROWS = {  # eps rows full / lrpa / lnoloc and the Delta n full row
    "KDP_a_Fdd2": dict(full=306, lrpa=226, lnoloc=227, dn=228, full_old=225),
    "KDP_b_ice": dict(full=229, lrpa=230, lnoloc=231, dn=232),
    "KDP_c_midH": dict(full=233, lrpa=234, lnoloc=235, dn=236),
    "SA_H2PO4": dict(full=237, lrpa=238, lnoloc=239, dn=240),
    "SA_ClO4": dict(full=274, lrpa=303, lnoloc=304, dn=275),
    "SA_NO3": dict(full=307, lrpa=309, lnoloc=310, dn=308),
}
QE_SRC = {
    "KDP_a_Fdd2": (ARCH + "/msi/runs/KDP_a_Fdd2/04_phonons_20261119/ph_eps_{lrpa,lnoloc}.out (md5 @lrpa@ / @lnoloc@; "
                   "msi:/data/runs/KDP_a_Fdd2/04_phonons; archive MD5SUMS de31b2fc) and " + ARCH +
                   "/msi/runs/KDP_a_Fdd2/04_phonons_rescue_20261120/a1/ph_rescue_a1.out (md5 @full@; "
                   "msi:/data/runs/KDP_a_Fdd2/04_phonons_rescue/a1; archive MD5SUMS 86898c7f; the source of row L306)"),
    "KDP_b_ice": (ARCH + "/skdt3/s7/runs/KDP_b_ice/04_phonons_20261119/ph_eps_{lrpa,lnoloc}.out (md5 @lrpa@ / "
                  "@lnoloc@) and ph_gamma.seg0.out (md5 @full@) in the same folder (snlo-s7:/data/runs/KDP_b_ice/"
                  "04_phonons; archive MD5SUMS 9c76fe44)"),
    "KDP_c_midH": (ARCH + "/msi/runs/KDP_c_midH/04_phonons_20261120/ph_eps_{lrpa,lnoloc}.out (md5 @lrpa@ / "
                   "@lnoloc@) and ph_gamma.seg1.out (md5 @full@) in the same folder (msi:/data/runs/KDP_c_midH/"
                   "04_phonons; archive MD5SUMS d3506435)"),
    "SA_H2PO4": (ARCH + "/skdt3/s7/runs/SA_H2PO4/04_phonons_20261120/ph_eps_{full,lrpa,lnoloc}.out (md5 @full@ / "
                 "@lrpa@ / @lnoloc@; snlo-s7:/data/runs/SA_H2PO4/04_phonons; archive MD5SUMS 8db758d9)"),
}

_SELF = {}


# ------------------------------------------------------------------------------------------------ helpers
def stop(msg):
    sys.exit(f"[make_lf_rows] STOP: {msg}")


def md5b(b):
    return hashlib.md5(b).hexdigest()


def md5(rel):
    with open(os.path.join(REPO, rel), "rb") as f:
        return md5b(f.read())


def m8(rel):
    return INPUTS[rel][:8]


_J = {}


def J(rel):
    if rel not in INPUTS:
        stop(f"{rel} is not in INPUTS")
    if rel not in _J:
        with open(os.path.join(REPO, rel)) as f:
            _J[rel] = json.load(f)
    return _J[rel]


def T(rel):
    if rel not in INPUTS:
        stop(f"{rel} is not in INPUTS")
    with open(os.path.join(REPO, rel)) as f:
        return f.read()


def g10(x):
    return float(f"{x:.10g}")


def guard(x, d, what):
    """stop if x lies within 1e-6 (in units of the last printed digit) of a rounding boundary"""
    t = abs(x) * 10 ** d
    if abs(t - math.floor(t) - 0.5) < 1e-6:
        stop(f"{what}: {x!r} is at a rounding boundary for {d} decimals")


def fx(x, d, what="value"):
    guard(x, d, what)
    s = f"{x:.{d}f}"
    return "0." + "0" * d if float(s) == 0 else s


def sg(x, d, what="value"):
    guard(x, d, what)
    s = f"{x:+.{d}f}"
    return "+0." + "0" * d if float(s) == 0 else s


def pct(new, ref):
    return 100.0 * (new - ref) / ref


def decs(s):
    return len(s.split(".")[1]) if "." in s else 0


def within(old_str, new):
    return abs(float(old_str) - new) <= 0.5 * 10 ** -decs(old_str) + 1e-12


def read_emacro(rel, section):
    txt = T(rel)
    parts = re.split(r"^== (\S+)\s*$", txt, flags=re.M)
    sec = {parts[i]: parts[i + 1] for i in range(1, len(parts) - 1, 2)}
    if section not in sec:
        stop(f"{rel}: no section {section}")
    m = re.search(r"emacro_cart\s*=\s*(.*?);", sec[section], flags=re.S)
    vals = [float(v) for v in m.group(1).replace("\n", " ").split(",") if v.strip()]
    if len(vals) != 9:
        stop(f"{rel} [{section}]: {len(vals)} values")
    return np.array(vals).reshape(3, 3)


def ffloat(s):
    return float(s.replace("D", "E").replace("d", "e"))


def read_ddb_eps(rel):
    """eps_ij = delta_ij - (4 pi / Omega) (M d2 M^T)_ij, M = rprimd / 2 pi, E-field block ipert = natom + 2 (the
    formula of scripts/dfpt_eps_lf.py, re-implemented here); returns eps and the dfpt_sciss of the DDB title"""
    lines = T(rel).splitlines()
    title = next((ln.strip() for ln in lines[:8] if "dfpt_sciss" in ln), "")
    msc = re.search(r"dfpt_sciss\s+([0-9.Ee+-]+)\s*Ha", title)
    natom = acell = None
    rprim = []
    start = None
    for i, ln in enumerate(lines):
        t = ln.split()
        if not t:
            continue
        if t[0] == "natom" and natom is None:
            natom = int(t[1])
        elif t[0] == "acell" and acell is None:
            acell = [ffloat(x) for x in t[1:4]]
        elif t[0] == "rprim" and not rprim:
            vals = [ffloat(x) for x in t[1:]]
            j = i + 1
            while len(vals) < 9:
                vals += [ffloat(x) for x in lines[j].split()]
                j += 1
            rprim = vals[:9]
        if ln.strip().startswith("2nd derivatives"):
            start = i
            break
    if start is None or msc is None:
        stop(f"{rel}: no 2nd-derivative block or no dfpt_sciss title")
    ie = natom + 2
    d2 = np.full((3, 3), np.nan)
    for ln in lines[start + 2:]:
        t = ln.split()
        if len(t) != 6:
            break
        i1, p1, i2, p2 = (int(x) for x in t[:4])
        if p1 == ie and p2 == ie:
            d2[i1 - 1, i2 - 1] = ffloat(t[4])
    if np.isnan(d2).any():
        stop(f"{rel}: E-E block incomplete")
    vecs = np.array(rprim).reshape(3, 3) * np.array(acell)[:, None]
    omega = abs(np.linalg.det(vecs))
    M = vecs.T / TWO_PI
    return np.eye(3) - FOUR_PI / omega * (M @ d2 @ M.T), float(msc.group(1))


def ipa_tensor(rel):
    lo = J(rel)["results"][0]["linear"]["at"]["lowest_omega"]
    e = lo["re_eps"]
    E = np.array([[e["xx"], e["xy"], e["xz"]], [e["xy"], e["yy"], e["yz"]], [e["xz"], e["yz"], e["zz"]]])
    return E, lo


def principal(E):
    w, v = np.linalg.eigh(0.5 * (E + E.T))
    o = np.argsort(w)
    return w[o], v[:, o]


def dn_of(w):
    n = np.sqrt(w)
    return float(n[-1] - n[0])


def labels(system, w, v):
    """axis label of each principal value (ascending)"""
    sym = SYM[system]
    lab = []
    if sym == "mono":
        yk = int(np.argmax(abs(v[1, :])))
        if abs(v[1, yk]) < 0.999:
            stop(f"{system}: no principal axis along y = b")
        others = [k for k in range(3) if k != yk]
        for k in range(3):
            lab.append("b" if k == yk else ("ac-low" if k == others[0] else "ac-high"))
    else:
        for k in range(3):
            c = int(np.argmax(abs(v[:, k])))
            if sym == "diag" and abs(v[c, k]) < 0.999:
                stop(f"{system}: principal axis {k} is not along a Cartesian axis")
            if sym == "uniax":
                if c == 2:
                    if abs(v[2, k]) < 0.999:
                        stop(f"{system}: e axis not along z")
                    lab.append("e(z)")
                else:
                    if abs(v[2, k]) > 1e-3:
                        stop(f"{system}: o axis not in the x-y plane")
                    lab.append("o")
            else:
                lab.append({0: "x=a", 1: "y=b", 2: "z=c"}[c])
    if sorted(lab) != sorted(set(lab)) and sym != "uniax":
        stop(f"{system}: repeated axis labels {lab}")
    return lab


def paired_changes(system, wD, vD, wI, vI):
    """% change of each DFPT principal eps (ascending) against the IPA principal eps on the same axis; also the
    sorted-order pairing (scripts/dfpt_eps_lf.py) and the eigenvector overlaps of the axis pairing"""
    lD, lI = labels(system, wD, vD), labels(system, wI, vI)
    used = set()
    out, ov = [], []
    for k in range(3):
        cand = [j for j in range(3) if lI[j] == lD[k] and j not in used]
        if not cand:
            stop(f"{system}: no IPA axis for {lD[k]}")
        j = cand[0]
        used.add(j)
        out.append(pct(wD[k], wI[j]))
        ov.append(1.0 if lD[k] == "o" else float(abs(vD[:, k] @ vI[:, j])))
    if min(ov) < 0.99:
        stop(f"{system}: principal-axis overlap {min(ov)} < 0.99")
    srt = [pct(wD[k], wI[k]) for k in range(3)]
    return out, srt, lD, ov


def LN_factory(rows):
    def LN(L):
        if not (2 <= L <= SUMMARY_LINES):
            stop(f"L{L} outside the 624 checked lines")
        return rows[L - 1]
    return LN


def note_re(row, pattern, L, what):
    m = re.search(pattern, row[8])
    if not m:
        stop(f"L{L}: pattern for {what} not found in the note")
    return m.groups()


# ------------------------------------------------------------------------------------------------ build
def build():
    # inputs
    for rel, m in INPUTS.items():
        if md5(rel) != m:
            stop(f"md5 mismatch: {rel}")
    with open(os.path.join(REPO, SUMMARY), "rb") as f:
        blines = f.read().splitlines(keepends=True)
    if md5b(b"".join(blines[:SUMMARY_LINES])) != SUMMARY_MD5:
        stop(f"{SUMMARY}: first {SUMMARY_LINES} lines changed")
    srows = list(csv.reader(io.StringIO(b"".join(blines[:SUMMARY_LINES]).decode(), newline="")))
    if len(srows) != SUMMARY_LINES or srows[0] != HEADER:
        stop("summary.csv: unexpected row count or header")
    LN = LN_factory(srows)
    existing = {(r[0], r[1]) for r in srows[1:]}
    gen_md5 = md5(GEN)
    g8 = gen_md5[:8]
    GENTXT = f"generator {GEN} (md5 {g8})"

    rows, maprows, comps, checks, unexplained = [], [], [], [], []

    def comp(key, L, what, old, new, dec=None):
        """compare a new full-precision value with the note / row value it replaces"""
        ok = bool(within(old, new))
        e = (L, what)
        if not ok and e not in EXPECTED_DIFF:
            unexplained.append(f"{key}: {what} L{L} old {old} new {new} differs beyond rounding, unexplained")
        if ok and e in EXPECTED_DIFF:
            unexplained.append(f"{key}: {what} L{L}: expected difference not found")
        nf = f"{new:+.{decs(old)}f}" if old[0] in "+-" else f"{new:.{decs(old)}f}"
        comps.append(dict(row=list(key), L=L, what=what, old=old, new=nf, new_full=g10(new),
                          within_rounding=ok, reason=EXPECTED_DIFF.get(e, "")))

    def add(system, quantity, value, unit, lot, src, note, inputs, extra):
        if (system, quantity) in existing:
            stop(f"key exists in summary.csv: {system} {quantity}")
        if any(r[0] == system and r[1] == quantity for r in rows):
            stop(f"duplicate key {system} {quantity}")
        for t in (lot, src, note):
            if "vc-relax" in t or "vc_relax" in t:
                stop(f"{system} {quantity}: 'vc-relax' in the text")
        rows.append([system, quantity, value, unit, lot, src, DATE, PENDING, note])
        maprows.append(dict(system=system, quantity=quantity, value=value, unit=unit,
                            inputs={k: INPUTS[k] if k in INPUTS else v for k, v in inputs.items()}, **extra))

    def geom(s):
        si = J(f"systems/{s}/system_info.json")["geometry_per_stage"]
        ref = {si[k] for k in ("02_qe_electronic", "03_abinit_optics", "04_phonons", "05_abinit_dfpt_eps")}
        if len(ref) != 1:
            stop(f"{s}: stages use different geometries")
        g = ref.pop()
        m = re.match(r"(results/stage1/\S+/relax_fixedcell\.out) \(md5 ([0-9a-f]{32})\)$", g)
        if not m:
            stop(f"{s}: geometry_per_stage is not a relax_fixedcell.out: {g}")
        at = " at the X-ray cell" if SALT[s] else " at the ordered-model cell"
        return f"PBE+D3(BJ) fixed-cell relaxed geometry{at} ({m.group(1)}, md5 {m.group(2)[:8]})"

    # ---------------------------------------------------------------- 1-2. ABINIT DFPT vs IPA (Delta n, mean, principal)
    LF = {}
    for s in SYSTEMS:
        sc_nc = J(f"results/stage2/{s}/scissor_nc.json")
        for case in ("hse", "sciss0"):
            C = CASES[(s, case)]
            D = read_emacro(C["em"], C["sec"])
            if C["em"] not in INPUTS or C["ipa"] not in INPUTS:
                stop("input not pinned")
            # DFPT tensor: emacro = stage-5 JSON eps_matrix; DDB-derived eps check; DDB title scissor
            Eddb, ddb_sc = read_ddb_eps(C["ddb"])
            exp_sc = sc_nc["scissor_Ha"] if case == "hse" else 0.0
            if abs(ddb_sc - exp_sc) > 1e-10:
                stop(f"{s} {case}: DDB dfpt_sciss {ddb_sc} != {exp_sc}")
            ddiff = float(np.abs(Eddb - D).max())
            tol = 1e-7 if s == "KDP_c_midH" else 1e-8
            if ddiff > tol:
                stop(f"{s} {case}: DDB eps vs emacro {ddiff}")
            wD, vD = principal(D)
            dD = dn_of(wD)
            s5 = None
            if C["s5case"]:
                S5J = J(f"{S5[s]}/eps_inf_lf_vs_ipa.json")
                s5 = next(c for c in S5J["cases"] if c["case"] == C["s5case"])
                if np.abs(np.array(s5["dfpt"]["eps_matrix"]) - D).max() != 0.0:
                    stop(f"{s} {case}: emacro != stage-5 eps_matrix")
                if s5["dfpt"]["emacro_md5"] != INPUTS[C["em"]] or s5["dfpt"]["ddb_md5"] != INPUTS[C["ddb"]]:
                    stop(f"{s} {case}: stage-5 JSON cites other emacro / DDB files")
                if abs(s5["dfpt"]["ddb_check_max_abs_diff"] - ddiff) > 1e-12:
                    stop(f"{s} {case}: DDB check {ddiff} != stage-5 {s5['dfpt']['ddb_check_max_abs_diff']}")
                if abs(s5["dfpt"]["principal"]["delta_n"] - dD) > 1e-12:
                    stop(f"{s} {case}: DFPT Delta n != stage-5")
            # IPA reference: recompute principal values and Delta n from re_eps; scissor and nband_sum checks
            I, lo = ipa_tensor(C["ipa"])
            wI, vI = principal(I)
            dI = dn_of(wI)
            if abs(dI - lo["delta_n"]) > 1e-9:
                stop(f"{s} {case}: IPA Delta n recomputed {dI} != JSON {lo['delta_n']}")
            op = J(C["ipa"])["results"][0]["optic_parameters"]
            exp_ipa_sc = sc_nc["scissor_Ha"] if case == "hse" else (1e-10 if s in ("SA_Cl", "SA_SO4") else 0.0)
            if op["scissor"] != exp_ipa_sc:
                stop(f"{s} {case}: IPA scissor {op['scissor']} != {exp_ipa_sc}")
            if str(op["nband_sum"]) != NBS_TXT[s].split()[0]:
                stop(f"{s} {case}: nband_sum {op['nband_sum']}")
            if abs(lo["E_eV"] - 0.008163416) > 1e-12:
                stop(f"{s} {case}: lowest omega {lo['E_eV']}")
            # stage-5 JSON reproduction (its own IPA reference), so this code = scripts/dfpt_eps_lf.py
            s5ref = s5int = None
            if s5:
                ref_rel = s5["ipa"]["json"]
                if ref_rel not in INPUTS or s5["ipa"]["json_md5"] != INPUTS[ref_rel]:
                    stop(f"{s} {case}: stage-5 IPA reference {ref_rel} not pinned")
                I5, _ = ipa_tensor(ref_rel)
                w5, v5 = principal(I5)
                d5 = dn_of(w5)
                lf5 = s5["lf_change_pct"]
                rep = dict(delta_n=pct(dD, d5), mean_eps=pct(np.trace(D), np.trace(I5)),
                           principal_eps=[pct(wD[k], w5[k]) for k in range(3)])
                if abs(rep["delta_n"] - lf5["delta_n"]) > 1e-9 or abs(rep["mean_eps"] - lf5["mean_eps"]) > 1e-9 or \
                        max(abs(a - b) for a, b in zip(rep["principal_eps"], lf5["principal_eps"])) > 1e-9:
                    stop(f"{s} {case}: stage-5 lf_change_pct not reproduced")
                s5ref = dict(json=ref_rel, md5=INPUTS[ref_rel], delta_n_IPA=g10(d5), lf_delta_n=g10(rep["delta_n"]),
                             lf_mean_eps=g10(rep["mean_eps"]))
                s5int = dict(d5=d5, lf=rep["delta_n"])
                checks.append(f"{s} {case}: stage-5 JSON lf_change_pct reproduced to 1e-9 from its own IPA "
                              f"reference {ref_rel} (md5 {INPUTS[ref_rel][:8]}): Delta n {rep['delta_n']:+.5f} %")
            lfd = pct(dD, dI)
            lfm = pct(np.trace(D), np.trace(I))
            pc, psrt, lab, ov = paired_changes(s, wD, vD, wI, vI)
            same_pair = max(abs(a - b) for a, b in zip(pc, psrt)) < 1e-12
            LF[(s, case)] = dict(dD=dD, dI=dI, lf=lfd, mean=lfm, pc=pc, lab=lab, wD=wD, wI=wI, ddiff=ddiff,
                                 s5ref=s5ref, s5int=s5int, same_pair=same_pair, ov=ov)
            # row values of record that this reproduces
            rD = LN(C["dfpt_row"])
            if rD[0] != s or not rD[1].startswith("Delta_n_static_DFPT_") or rD[2] != fx(dD, 5):
                stop(f"{s} {case}: DFPT row L{C['dfpt_row']} {rD[1]} {rD[2]} != {dD:.5f}")
            if C["ipa_row"]:
                rI = LN(C["ipa_row"])
                if rI[0] != s or rI[2] != fx(dI, 5) or C["ipa"] not in rI[5]:
                    stop(f"{s} {case}: IPA row L{C['ipa_row']} {rI[2]} != {dI:.5f} or other source")
            checks.append(f"{s} {case}: emacro_cart [{C['sec']}] = DFPT row L{C['dfpt_row']} ({fx(dD, 5)}); "
                          f"DDB-derived eps vs emacro_cart {ddiff:.1e} (<= {tol:.0e}); DDB title dfpt_sciss "
                          f"{ddb_sc:g} Ha; IPA Delta n recomputed from re_eps = JSON ({dI:.10f})"
                          + (f" = row L{C['ipa_row']}" if C["ipa_row"] else ""))

    # D-16 runs: the optic_hse analyses made here on piserver reproduce the committed JSONs (linear part, every key)
    for s, ref in (("KDP_a_Fdd2", f"{ST3}/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json"),
                   ("KDP_c_midH", f"{ST3}/KDP_c_midH/production_ar1083/optic_hse_analysis.json")):
        new = J(f"{REL}/out/{s}_optic_hse_analysis.json")["results"][0]["linear"]["at"]
        old = J(ref)["results"][0]["linear"]["at"]
        if set(new) != set(old) or any(new[p]["re_eps"] != old[p]["re_eps"] or new[p]["delta_n"] != old[p]["delta_n"]
                                       for p in old):
            stop(f"{s}: D-16 rerun of the optic_hse analysis does not reproduce {ref}")
        checks.append(f"{s}: this track's piserver analysis of the archived optic_hse run reproduces the committed "
                      f"{ref} (md5 {m8(ref)}) Re eps and Delta n at all {len(old)} frequency points exactly (D-16 "
                      "pipeline check)")
    for s in ("KDP_a_Fdd2", "KDP_c_midH"):
        new = J(f"{REL}/out/{s}_optic_pbe_analysis.json")["results"][0]["optic_parameters"]
        if new["scissor"] != 0.0 or new["nband_sum"] != 440:
            stop(f"{s}: D-16 optic_pbe parameters")

    # note values the new rows replace
    for s in SYSTEMS:
        for case in ("hse", "sciss0"):
            C, R = CASES[(s, case)], LF[(s, case)]
            L = C["dfpt_row"]
            row = LN(L)
            key = (s, f"Delta_n_static_DFPT_{C['q']}_LF_change")
            old = note_re(row, r"local fields change Delta n by ([+-]\d+\.\d+) %", L, "LF Delta n")[0]
            comp(key, L, "LF Delta n of the note", old, R["lf"])
            oldI = note_re(row, r"IPA optic at the lowest frequency[^:]*: Delta n (\d\.\d{5})", L, "IPA Delta n")[0]
            if within(oldI, R["dI"]):
                comp(key, L, "IPA Delta n of the note", oldI, R["dI"])
            else:
                if not R["s5ref"] or not within(oldI, R["s5ref"]["delta_n_IPA"]):
                    stop(f"{key}: note IPA Delta n {oldI} matches neither reference")
                comp(key, L, "IPA Delta n of the note", oldI, R["dI"])
            m = re.search(r"principal eps (-?\d+\.\d+)/(-?\d+\.\d+)/(-?\d+\.\d+) %", row[8])
            if m:
                for k in range(3):
                    comp(key, L, f"principal eps {k + 1} of the note", m.group(k + 1), R["pc"][k])
            m = re.search(r"eps_o ([+-]\d+\.\d+) %, eps_e ([+-]\d+\.\d+) %", row[8])
            if m:
                comp(key, L, "eps_o of the note", m.group(1), R["pc"][1])
                comp(key, L, "eps_e of the note", m.group(2), R["pc"][0])
            m = re.search(r"mean eps ([+-]\d+\.\d+) %", row[8])
            if m:
                comp(key, L, "mean eps of the note", m.group(1), R["mean"])
    # the old SA_ClO4 / SA_NO3 sciss0 values quoted in the QE rows L305 / L311
    for s, L in QE_CTRL.items():
        row = LN(L)
        g = note_re(row, r"IPA optic \(PBE, no scissor; row Delta_n_static_DFPT_sciss0, [^)]*\): Delta n "
                         r"([+-]\d+\.\d+) %, principal eps ([+-]?\d+\.\d+)/([+-]?\d+\.\d+)/([+-]?\d+\.\d+) %", L,
                    "ABINIT sciss0 in QE note")
        key = (s, "Delta_n_static_DFPT_sciss0_LF_change")
        comp(key, L, "ABINIT sciss0 Delta n LF in the QE note", g[0], LF[(s, "sciss0")]["lf"])
        srt = [pct(LF[(s, "sciss0")]["wD"][k], LF[(s, "sciss0")]["wI"][k]) for k in range(3)]
        diffs = [not bool(within(g[k + 1], srt[k])) for k in range(3)]
        if any(diffs) != ((L, "ABINIT sciss0 principal eps LF in the QE note") in EXPECTED_DIFF):
            stop(f"L{L}: principal eps comparison not as expected")
        comps.append(dict(row=list(key), L=L, what="ABINIT sciss0 principal eps LF in the QE note",
                          old="/".join(g[1:]), new="/".join(f"{x:.2f}" for x in srt), new_full=[g10(x) for x in srt],
                          within_rounding=not any(diffs),
                          reason=EXPECTED_DIFF.get((L, "ABINIT sciss0 principal eps LF in the QE note"), "")))

    def lf_lot(s, case):
        C = CASES[(s, case)]
        dl = LN(C["dfpt_row"])[4]
        if FRAME_KEY[s] not in dl:
            stop(f"{s}: frame text not in the DFPT row LoT")
        sc = J(f"results/stage2/{s}/scissor_nc.json")
        sctxt = (f"same NC HSE scissor {sc['scissor_Ha']} Ha ({sc['scissor_eV']:.4f} eV)" if case == "hse"
                 else SCISS0_TXT[s])
        return (f"100 (X_DFPT - X_IPA) / X_IPA at the same scissor; DFPT: {dl}; IPA: ABINIT 10.8.3 optic (length "
                f"gauge, do_antiresonant .FALSE.), Re eps at the lowest optic frequency 0.008163 eV, {sctxt}, "
                f"nband_sum {NBS_TXT[s]}; {geom(s)}; tensors in the {FRAME[s]}")

    def lf_src(s, case):
        C = CASES[(s, case)]
        rD = LN(C["dfpt_row"])
        run = IPA_RUN_NAME.get((s, case), IPA_RUN[case])
        ipa_o = f"{run} run, {ORIG[s]}"
        if s in ("KDP_a_Fdd2", "KDP_c_midH") and case == "sciss0":
            ipa_o += D16
        if C["ipa_row"]:
            ipa_o += f"; = row L{C['ipa_row']}"
        nc = ""
        if C.get("nc"):
            nc = f"ncdump of {C['nc']} md5 {m8(C['nc'])}; "
        return (f"{C['em']} [section {C['sec']}] (md5 {m8(C['em'])}; {nc}the emacro_cart of DFPT row "
                f"L{C['dfpt_row']}, source {rD[5]}) vs {C['ipa']} (md5 {m8(C['ipa'])}; {ipa_o})")

    def lf_inputs(s, case):
        C = CASES[(s, case)]
        d = {C["em"]: 1, C["ddb"]: 1, C["ipa"]: 1, f"results/stage2/{s}/scissor_nc.json": 1,
             f"systems/{s}/system_info.json": 1}
        if C["s5case"]:
            d[f"{S5[s]}/eps_inf_lf_vs_ipa.json"] = 1
        if C.get("nc"):
            d[C["nc"]] = 1
        return d

    def common_caveats(s, case):
        C, R = CASES[(s, case)], LF[(s, case)]
        cav = []
        if s == "SA_ClO4" and case == "hse":
            r179, r328 = LN(179)[2], LN(328)[2]
            cav.append("re-based on the A8 2024-band IPA of record (row L328, md5 ae795c50; D-2); the L179 note's +2.1 % used the 1012-band IPA "
                       f"{R['s5ref']['delta_n_IPA']:.6f} (md5 5a7d2991: {R['s5ref']['lf_delta_n']:+.2f} %); the "
                       f"rounded rows L179 {r179} / L328 {r328} give {pct(float(r179), float(r328)):+.2f} % (the "
                       "'+2.14 %' of S2_DEFAULTS D-2), a rounding artefact; the sign is opposite to the no-scissor "
                       f"case ({LF[(s, 'sciss0')]['lf']:+.2f} %), a scissor effect (D-5)")
        if s == "SA_ClO4" and case == "sciss0":
            cav.append(f"re-based on the 10.8.3 A8 2024-band no-scissor IPA (md5 7509fcbb): the L177 note's -4.0 % "
                       f"(stage-5 JSON {R['s5ref']['lf_delta_n']:+.2f} %) used the ABINIT 10.0.3 no-scissor IPA "
                       "0.153082 (md5 2d81eae0)")
        if s in ("KDP_a_Fdd2", "KDP_c_midH") and case == "sciss0":
            dd = abs(R["dI"] - R["s5int"]["d5"])
            if dd > 1e-12:
                stop(f"{s}: 10.8.3 and 10.0.3 no-scissor IPA differ by {dd}")
            cav.append(f"IPA reference = the archived 10.8.3 no-scissor run (D-16); its static Delta n equals the "
                       f"ABINIT 10.0.3 reference of the L{C['dfpt_row']} note (md5 {R['s5ref']['md5'][:8]}) to "
                       f"{'every digit' if dd == 0 else 'within 1e-12'}, so the % change is unchanged "
                       f"({R['s5int']['lf']:+.2f} % in the stage-5 JSON)")
        if s == "SA_H2PO4" and case == "sciss0":
            cav.append("no stage-5 JSON exists for this case: DFPT tensor from the sciss0 section of "
                       "results/stage5/SA_H2PO4/emacro_cart.txt, checked against eps_sciss0_DDB here; L146 note "
                       "-28.4 % reproduced")
        if s == "SA_H2PO4" and case == "hse":
            cav.append("NC scissor case (DFPT row L211); the US-scissor DFPT row L148 (superseded US scissor) is not "
                       "used")
        if s in ("SA_Cl", "SA_SO4"):
            cav.append(f"the IPA reference sums 6 x nocc bands (band residual in the L{C['dfpt_row']} note); the "
                       "DFPT step needs no empty bands")
        if s.startswith("KDP"):
            cav.append(KDP_TXT[s])
        return cav

    KDP_TXT = {"KDP_a_Fdd2": "KDP ordered model (Fdd2)", "KDP_b_ice": "KDP ordered model (ice-rule P2_12_12_1)",
               "KDP_c_midH": "KDP ordered model (mid-H saddle-point reference, SI only)"}

    def short_caveats(s, case):
        """caveats of the mean / principal eps rows (no Delta n numbers)"""
        cav = []
        if s == "SA_ClO4":
            cav.append("IPA reference = " + ("the A8 2024-band IPA of record (row L328), re-based as in row "
                                             "Delta_n_static_DFPT_hse_LF_change" if case == "hse" else
                                             "the 10.8.3 A8 2024-band no-scissor IPA (md5 7509fcbb), re-based as in "
                                             "row Delta_n_static_DFPT_sciss0_LF_change"))
        if s in ("KDP_a_Fdd2", "KDP_c_midH") and case == "sciss0":
            cav.append("IPA reference = the archived 10.8.3 no-scissor run (D-16), equal to the 10.0.3 reference of "
                       "the stage-5 JSON")
        if s == "SA_H2PO4" and case == "sciss0":
            cav.append("no stage-5 JSON for this case: DFPT tensor from the sciss0 section of "
                       "results/stage5/SA_H2PO4/emacro_cart.txt (row L146), checked against eps_sciss0_DDB here")
        if s in ("SA_Cl", "SA_SO4"):
            cav.append(f"the IPA reference sums 6 x nocc bands (band residual in the L{CASES[(s, case)]['dfpt_row']} "
                       "note)")
        if s.startswith("KDP"):
            cav.append(KDP_TXT[s])
        return cav

    # Delta n rows
    for case in ("hse", "sciss0"):
        for s in SYSTEMS:
            C, R = CASES[(s, case)], LF[(s, case)]
            q = f"Delta_n_static_DFPT_{C['q']}_LF_change"
            val = sg(R["lf"], 2, q)
            old = note_re(LN(C["dfpt_row"]), r"local fields change Delta n by ([+-]\d+\.\d+) %", C["dfpt_row"], "")[0]
            note = (f"100 (Delta n_DFPT - Delta n_IPA) / Delta n_IPA, Delta n = n_max - n_min of the principal values "
                    f"of the symmetrised tensor; DFPT {R['dD']:.5f} (row L{C['dfpt_row']}), IPA {R['dI']:.5f} "
                    f"({C['ipa']} md5 {m8(C['ipa'])}" + (f", = row L{C['ipa_row']}" if C["ipa_row"] else "") +
                    f"); full precision {R['lf']:+.4f} %; replaces the '{old} %' in the L{C['dfpt_row']} note")
            cav = common_caveats(s, case)
            if cav:
                note += "; " + "; ".join(cav)
            if case == "hse":
                o = LF[(s, "sciss0")]
                note += f"; no-scissor value {o['lf']:+.2f} % (row Delta_n_static_DFPT_sciss0_LF_change)"
            else:
                note += (f"; HSE-scissor value {LF[(s, 'hse')]['lf']:+.2f} % (row "
                         f"Delta_n_static_DFPT_{CASES[(s, 'hse')]['q']}_LF_change, the headline, D-5)")
            note += (f"; tensors in the {FRAME[s]}; checks: emacro_cart = DFPT row value, DDB-derived eps within "
                     f"{R['ddiff']:.0e}, IPA Delta n recomputed from Re eps; {GENTXT}")
            add(s, q, val, "%", lf_lot(s, case), lf_src(s, case), note, lf_inputs(s, case),
                dict(full=g10(R["lf"]), delta_n_DFPT=g10(R["dD"]), delta_n_IPA=g10(R["dI"]),
                     dfpt_row=C["dfpt_row"], ipa_row=C["ipa_row"], ipa_json=C["ipa"],
                     stage5_reference=R["s5ref"]))
    # mean eps rows
    for case in ("hse", "sciss0"):
        for s in SYSTEMS:
            C, R = CASES[(s, case)], LF[(s, case)]
            q = f"eps_inf_mean_DFPT_{C['q']}_LF_change"
            mD, mI = float(np.mean(R["wD"])), float(np.mean(R["wI"]))
            note = (f"100 (mean eps_DFPT - mean eps_IPA) / mean eps_IPA, mean eps = trace / 3 (frame-independent); "
                    f"DFPT {mD:.5f} (emacro_cart of row L{C['dfpt_row']}), IPA {mI:.5f} ({C['ipa']} md5 "
                    f"{m8(C['ipa'])}); full precision {R['mean']:+.4f} %")
            m = re.search(r"mean eps ([+-]\d+\.\d+) %", LN(C["dfpt_row"])[8])
            if m:
                note += f"; replaces the 'mean eps {m.group(1)} %' in the L{C['dfpt_row']} note"
            cav = short_caveats(s, case)
            if s == "SA_ClO4" and R["s5ref"]:
                cav.append(f"stage-5 JSON value against its older IPA reference (md5 {R['s5ref']['md5'][:8]}): "
                           f"{R['s5ref']['lf_mean_eps']:+.2f} %")
            if cav:
                note += "; " + "; ".join(cav)
            note += f"; tensors in the {FRAME[s]}; {GENTXT}"
            add(s, q, sg(R["mean"], 2, q), "%", lf_lot(s, case), lf_src(s, case), note, lf_inputs(s, case),
                dict(full=g10(R["mean"]), mean_eps_DFPT=g10(mD), mean_eps_IPA=g10(mI), dfpt_row=C["dfpt_row"]))
    # principal eps rows
    for case in ("hse", "sciss0"):
        for s in SYSTEMS:
            C, R = CASES[(s, case)], LF[(s, case)]
            q = f"eps_inf_principal_DFPT_{C['q']}_LF_change"
            val = "/".join(sg(x, 2, q) for x in R["pc"])
            note = (f"100 (eps_DFPT - eps_IPA) / eps_IPA per principal axis, in ascending DFPT eps ({'/'.join(R['lab'])}"
                    f"); DFPT principal eps {'/'.join(f'{x:.5f}' for x in R['wD'])}, IPA "
                    f"{'/'.join(f'{x:.5f}' for x in R['wI'])} ({C['ipa']} md5 {m8(C['ipa'])}); axes paired by "
                    + ("label (o = x,y plane, degenerate; e = z)" if SYM[s] == "uniax" else
                       f"eigenvector overlap (min |cos| {min(R['ov']):.4f})")
                    + ("; the sorted-order pairing of scripts/dfpt_eps_lf.py gives the same"
                       if R["same_pair"] else "; NOTE the sorted-order pairing differs"))
            m = re.search(r"principal eps (-?\d+\.\d+)/(-?\d+\.\d+)/(-?\d+\.\d+) %", LN(C["dfpt_row"])[8])
            m2 = re.search(r"eps_o ([+-]\d+\.\d+) %, eps_e ([+-]\d+\.\d+) %", LN(C["dfpt_row"])[8])
            if m:
                note += (f"; replaces the 'principal eps {m.group(1)}/{m.group(2)}/{m.group(3)} %' in the "
                         f"L{C['dfpt_row']} note")
            if m2:
                note += f"; replaces the '{m2.group(0)}' in the L{C['dfpt_row']} note"
            if SYM[s] == "mono":
                note += "; b = the principal axis along y, ac-low / ac-high = the two in the a-c plane"
            cav = short_caveats(s, case)
            if s == "SA_ClO4" and R["s5ref"]:
                cav.append("stage-5 JSON value against its older IPA reference (md5 " + R["s5ref"]["md5"][:8] + "): "
                           + "/".join(f"{pct(R['wD'][k], w5):+.2f}"
                                      for k, w5 in enumerate(principal(ipa_tensor(R['s5ref']['json'])[0])[0])) + " %")
            if cav:
                note += "; " + "; ".join(cav)
            note += f"; tensors in the {FRAME[s]}; {GENTXT}"
            if not R["same_pair"]:
                stop(f"{s} {case}: pairing differs (handle in the note)")
            add(s, q, val, "%/%/%", lf_lot(s, case), lf_src(s, case), note, lf_inputs(s, case),
                dict(full=[g10(x) for x in R["pc"]], axes=R["lab"], eps_DFPT=[g10(x) for x in R["wD"]],
                     eps_IPA=[g10(x) for x in R["wI"]], dfpt_row=C["dfpt_row"]))

    # ---------------------------------------------------------------- 3. QE ph.x local fields
    Q = J(QEJ)
    QT = {}
    for f in Q["files"]:
        k = (f["system"], f["variant"])
        if QE_MD5.get(k) != f["md5"]:
            stop(f"QE {k}: md5 {f['md5']} not as pinned")
        rows_p = [[float(x) for x in re.findall(r"-?\d+\.\d+", ln)] for ln in f["printed_rows"]]
        if rows_p != f["tensor"]:
            stop(f"QE {k}: printed rows != tensor")
        QT[k] = np.array(f["tensor"])
    if set(QT) != set(QE_MD5):
        stop("QE: files missing")
    if np.abs(QT[("KDP_a_Fdd2", "full")] - QT[("KDP_a_Fdd2", "full_L228_source")]).max() != 0.0:
        stop("QE KDP_a: rescue a1 tensor != ph_gamma.out tensor")
    QR = {}
    for s in QE_SYS + list(QE_CTRL):
        w = {v: principal(QT[(s, v)])[0] for v in ("full", "lrpa", "lnoloc")}
        d = {v: dn_of(w[v]) for v in w}
        QR[s] = dict(d=d, lf=pct(d["full"], d["lnoloc"]), xc=pct(d["full"], d["lrpa"]), H=pct(d["lrpa"], d["lnoloc"]),
                     mean=pct(np.trace(QT[(s, "full")]), np.trace(QT[(s, "lnoloc")])))
        rw = QE_ROWS[s]
        if LN(rw["dn"])[2] != fx(d["full"], 5):
            stop(f"QE {s}: Delta n full row L{rw['dn']} {LN(rw['dn'])[2]} != {d['full']:.5f}")
        for v in ("full", "lrpa", "lnoloc"):
            r = LN(rw[v])
            E = QT[(s, v)]
            comps_ = [E[0, 0], E[1, 1], E[2, 2]] + ([E[0, 2]] if r[1].endswith("_xz") else [])
            if r[2] != "/".join(fx(x, 5) for x in comps_):
                stop(f"QE {s} {v}: row L{rw[v]} {r[2]} != tensor")
        checks.append(f"QE {s}: tensors = rows L{rw['full']}/L{rw['lrpa']}/L{rw['lnoloc']} to 5 decimals, Delta n "
                      f"full = row L{rw['dn']} ({fx(d['full'], 5)})")
    # controls: SA_ClO4 L305, SA_NO3 L311
    for s, L in QE_CTRL.items():
        r = LN(L)
        g = note_re(r, r"Delta n full (\d\.\d+) / lrpa (\d\.\d+) / lnoloc (\d\.\d+); xc kernel \(full vs lrpa\) "
                       r"([+-]\d+\.\d+) %, Hartree only \(lrpa vs lnoloc\) ([+-]\d+\.\d+) %", L, "QE control")
        mm = note_re(r, r"mean eps ([+-]\d+\.\d+) %", L, "QE mean")[0]
        R = QR[s]
        ok = (r[2] == sg(R["lf"], 2) and g[0] == fx(R["d"]["full"], 5) and g[1] == fx(R["d"]["lrpa"], 5) and
              g[2] == fx(R["d"]["lnoloc"], 5) and g[3] == sg(R["xc"], 2) and g[4] == sg(R["H"], 2) and
              mm == sg(R["mean"], 2))
        if not ok:
            stop(f"QE control {s} L{L} not reproduced")
        checks.append(f"QE control {s}: row L{L} {r[2]} % and its note (Delta n full/lrpa/lnoloc, xc {g[3]} %, "
                      f"Hartree {g[4]} %, mean eps {mm} %) reproduced to every printed digit")
    pp = {s: QR[s]["lf"] - LF[(s, "sciss0")]["lf"] for s in QE_SYS + list(QE_CTRL)}
    for s, L in QE_CTRL.items():
        old = note_re(LN(L), r"QE - ABINIT ([+-]\d+\.\d+) percentage points", L, "pp")[0]
        comp((s, "Delta_n_static_QE_ph_LF_change"), L, "QE - ABINIT points in the QE note", old, pp[s])
    for s in QE_SYS:
        rw = QE_ROWS[s]
        L = rw["dn"]
        r = LN(L)
        key = (s, "Delta_n_static_QE_ph_LF_change")
        g = note_re(r, r"lrpa (\d\.\d+), lnoloc (\d\.\d+): local fields change Delta n by ([+-]\d+\.\d+) % "
                       r"\(xc kernel ([+-]\d+\.\d+) %\)", L, "QE note")
        comp(key, L, "QE lrpa Delta n of the note", g[0], QR[s]["d"]["lrpa"])
        comp(key, L, "QE lnoloc Delta n of the note", g[1], QR[s]["d"]["lnoloc"])
        comp(key, L, "QE LF Delta n of the note", g[2], QR[s]["lf"])
        comp(key, L, "QE xc kernel of the note", g[3], QR[s]["xc"])
        m = re.search(r"ABINIT DFPT (?:sciss0 )?vs IPA optic(?:, no scissor)?: ([+-]\d+\.\d+) %", r[8])
        if m:
            comp(key, L, "ABINIT sciss0 LF quoted in the QE note", m.group(1), LF[(s, "sciss0")]["lf"])
        m = re.search(r"ABINIT DFPT sciss0 Delta n (\d\.\d+) \(QE ([+-]\d+\.\d+) %\)", r[8])
        if m:
            comp(key, L, "ABINIT sciss0 Delta n quoted in the QE note", m.group(1), LF[(s, "sciss0")]["dD"])
            comp(key, L, "QE vs ABINIT full Delta n in the QE note", m.group(2),
                 pct(QR[s]["d"]["full"], LF[(s, "sciss0")]["dD"]))
    maxpp = max(abs(x) for x in pp.values())
    for s in QE_SYS:
        rw, R = QE_ROWS[s], QR[s]
        L = rw["dn"]
        lot0 = LN(L)[4]
        if "full RPA+xc local fields" not in lot0 or FRAME_KEY[s] not in lot0 or \
                "geometry PBE-D3(BJ) relaxed" not in lot0:
            stop(f"QE {s}: LoT of L{L} not as expected")
        lot = (lot0.replace("geometry PBE-D3(BJ) relaxed", geom(s).replace("PBE+D3(BJ) fixed-cell relaxed geometry",
                                                                           "geometry PBE+D3(BJ) fixed-cell relaxed"))
               .replace("full RPA+xc local fields", "full RPA+xc local fields vs lnoloc (no local fields, "
                                                    "DV_Hxc=0); lrpa (Hartree only, DV_xc=0) for the xc kernel"))
        if "fixed-cell" not in lot:
            stop(f"QE {s}: geometry text not replaced")
        md = {v: QE_MD5[(s, v)][:8] for v in ("full", "lrpa", "lnoloc")}
        src = QE_SRC[s]
        for v_, m_ in md.items():
            src = src.replace(f"@{v_}@", m_)
        if "@" in src:
            stop(f"QE {s}: source template")
        src += f"; parsed by {REL}/parse_qe_ph_eps.py (md5 {m8(REL + '/parse_qe_ph_eps.py')}) " \
                                       f"on piserver into {QEJ} (md5 {m8(QEJ)})"
        old = note_re(LN(L), r"local fields change Delta n by ([+-]\d+\.\d+) %", L, "")[0]
        note = (f"100 (Delta n_full - Delta n_lnoloc) / Delta n_lnoloc, Delta n = n_max - n_min of the principal "
                f"values of the symmetrised tensor; Delta n full {R['d']['full']:.5f} (row L{L}) / lrpa "
                f"{R['d']['lrpa']:.5f} / lnoloc {R['d']['lnoloc']:.5f} (rows L{rw['full']}/L{rw['lrpa']}/"
                f"L{rw['lnoloc']} give the tensors); xc kernel (full vs lrpa) {R['xc']:+.2f} %, Hartree only (lrpa "
                f"vs lnoloc) {R['H']:+.2f} %; mean eps (trace) {R['mean']:+.2f} %; full precision {R['lf']:+.4f} %; "
                f"replaces the '{old} %' in the L{L} note; ABINIT 10.0.3 DFPT sciss0 vs 10.8.3 IPA (row "
                f"Delta_n_static_DFPT_sciss0_LF_change) {LF[(s, 'sciss0')]['lf']:+.2f} %: QE - ABINIT "
                f"{pp[s]:+.2f} percentage points (all six systems with both: |QE - ABINIT| <= {maxpp:.2f} points; "
                f"pseudopotentials, k-mesh and code differ, PBE without scissor in both)")
        if s == "KDP_a_Fdd2":
            note += ("; full tensor from the fresh rescue chunk a1 (row L306), identical to every printed digit to "
                     "the recovered ph_gamma.out (md5 1f9ea97e) cited by L225/L228")
        if s in ("KDP_a_Fdd2", "KDP_c_midH"):
            note += ("; the printed tensor has symmetry-forbidden off-diagonals up to "
                     f"{max(np.abs(QT[(s, v)] - np.diag(np.diag(QT[(s, v)]))).max() for v in ('full', 'lrpa', 'lnoloc')):.1e} "
                     "(nosym k set), kept in the symmetrised tensor")
        if s.startswith("KDP"):
            note += "; KDP ordered model"
        note += (f"; SA_ClO4 (L305) and SA_NO3 (L311) reproduced as controls; tensors in the {FRAME[s]}; {GENTXT}")
        add(s, "Delta_n_static_QE_ph_LF_change", sg(R["lf"], 2), "%", lot, src, note,
            {QEJ: 1, f"{REL}/parse_qe_ph_eps.py": 1, f"systems/{s}/system_info.json": 1},
            dict(full=g10(R["lf"]), delta_n=dict((k, g10(v)) for k, v in R["d"].items()), xc_kernel=g10(R["xc"]),
                 hartree_only=g10(R["H"]), mean_eps=g10(R["mean"]), qe_minus_abinit_points=g10(pp[s]),
                 qe_md5={v: QE_MD5[(s, v)] for v in ("full", "lrpa", "lnoloc")}))

    # ---------------------------------------------------------------- 4. NC - US scissor (D-15)
    for s in ["KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH", "SA_NO3", "SA_H2PO4", "SA_ClO4"]:
        n = J(f"results/stage2/{s}/scissor_nc.json")
        u = J(f"results/stage2/{s}/scissor.json")
        dif = n["scissor_eV"] - u["scissor_eV"]
        difH = (n["scissor_Ha"] - u["scissor_Ha"]) * HA_EV
        if abs(dif - difH) > 1e-4:
            stop(f"{s}: NC - US eV {dif} vs Ha {difH}")
        a = n["delta_hse_eV"] - u["delta_hse_eV"]
        b = n["delta_nc_eV"] - u["qe_minus_abinit_eV"]
        if abs(a + b - dif) > 1e-9 or abs(n["scissor_eV"] - n["delta_hse_eV"] - n["delta_nc_eV"]) > 1e-9 or \
                abs(u["scissor_eV"] - u["delta_hse_eV"] - u["qe_minus_abinit_eV"]) > 1e-9:
            stop(f"{s}: scissor decomposition")
        uc = n.get("us_comparison")
        if uc is not None and (abs(uc["nc_minus_us_scissor_eV"] - dif) > 1e-9 or abs(uc["us_scissor_eV"] -
                                                                                     u["scissor_eV"]) > 1e-12):
            stop(f"{s}: us_comparison of scissor_nc.json differs")
        rU, rN = LN(US_ROWS[s]), LN(NC_ROWS[s])
        if rU[1] != "optic_scissor" or float(rU[2].split()[0]) != u["scissor_eV"] or rN[1] != "Delta_HSE_NC" or \
                float(rN[2]) != n["delta_hse_eV"]:
            stop(f"{s}: scissor rows L{US_ROWS[s]} / L{NC_ROWS[s]} differ from the JSONs")
        if "(" in rU[2] and f"({u['scissor_Ha']} Ha)" not in rU[2]:
            stop(f"{s}: US row Ha")
        if s in US_DELTA_ROW:
            rd = LN(US_DELTA_ROW[s])
            if float(rd[2]) != u["delta_hse_eV"]:
                stop(f"{s}: US Delta_HSE row")
            dsrc = f"row L{US_DELTA_ROW[s]}"
            qsrc = f"note of row L{US_ROWS[s]}"
        else:
            if f"Delta_HSE {u['delta_hse_eV']} eV" not in rU[4]:
                stop(f"{s}: US Delta_HSE not in the L{US_ROWS[s]} LoT")
            dsrc = f"LoT of row L{US_ROWS[s]}"
            rq = LN(US_QMA_ROW[s])
            if float(rq[2]) != u["qe_minus_abinit_eV"]:
                stop(f"{s}: QE - ABINIT row")
            qsrc = f"row L{US_QMA_ROW[s]}"
        for x in SYSTEMS:
            if "scissor_sensitivity" not in LN(SENS_ROWS[x])[1]:
                stop("sensitivity rows")
        lot = ("scissor_NC - optic_scissor(US): scissor_NC = Delta_HSE^NC (QE HSE06 - PBE, PseudoDojo NC-SR 0.4.1 PBE, "
               "90 Ry) + delta_NC (ABINIT psp8 vs QE NC PBE gap on the same k set; |d| < 0.0005 eV counts as 0), the "
               "protocol of record since 16 Nov (D1 option b); optic_scissor(US) = Delta_HSE^US (QE HSE06 - PBE, SSSP "
               "1.3 US/PAW 70/560 Ry) + (E_g^QE - E_g^ABINIT) on k_opt, superseded; both on the " + geom(s))
        src = (f"results/stage2/{s}/scissor_nc.json (md5 {m8(f'results/stage2/{s}/scissor_nc.json')}; the NC scissor of "
               f"record, Delta_HSE_NC row L{NC_ROWS[s]}) and results/stage2/{s}/scissor.json (md5 "
               f"{m8(f'results/stage2/{s}/scissor.json')}; the superseded US scissor, row L{US_ROWS[s]})")
        note = (f"error-budget term (D-15): NC - US = {n['scissor_eV']:.4f} - {u['scissor_eV']:.4f} eV = "
                f"(Delta_HSE^NC - Delta_HSE^US) + (delta_NC - (E_g^QE - E_g^ABINIT)_US) = ({n['delta_hse_eV']:.4f} - "
                f"{u['delta_hse_eV']:.4f}) + ({n['delta_nc_eV']:.4f} - ({u['qe_minus_abinit_eV']:+.4f})) = ({a:+.4f}) "
                f"+ ({b:+.4f}) eV; Delta_HSE^NC row L{NC_ROWS[s]}, Delta_HSE^US {dsrc}, US k_opt QE - ABINIT {qsrc}, "
                f"delta_NC raw {n['delta_nc_raw_eV']:+.1e} eV -> 0; in Ha {n['scissor_Ha']} - {u['scissor_Ha']} = "
                f"{n['scissor_Ha'] - u['scissor_Ha']:+.7f} Ha ({difH:+.5f} eV)"
                + (f"; = us_comparison.nc_minus_us_scissor_eV of scissor_nc.json" if uc is not None else "")
                + f"; bounded in the error budget by the -/+0.3 eV scissor-sensitivity row of this system "
                  f"(L{SENS_ROWS[s]} {LN(SENS_ROWS[s])[1]} {LN(SENS_ROWS[s])[2]} %"
                  f"{'; the old-route row: no ar1083 KDP_c sensitivity row exists' if s == 'KDP_c_midH' else ''}); "
                  f"every optic and DFPT number "
                  f"of record uses the NC scissor; SA_Cl and SA_SO4 have no US Delta_HSE (their US HSE06 never "
                  f"finished, L524 / L160), so no row; {GENTXT}")
        add(s, "scissor_NC_minus_US_error_budget", sg(dif, 4), "eV", lot, src, note,
            {f"results/stage2/{s}/scissor_nc.json": 1, f"results/stage2/{s}/scissor.json": 1,
             f"systems/{s}/system_info.json": 1},
            dict(full=g10(dif), from_Ha_eV=g10(difH), delta_hse_part=g10(a), kopt_part=g10(b),
                 nc_row=NC_ROWS[s], us_row=US_ROWS[s]))

    # ---------------------------------------------------------------- 5. gap details and NC scissor rows
    GAP = {}
    for s in SYSTEMS:
        rel = f"results/stage2/{s}/band_edges.json"
        B = J(rel)
        u = B["union"]
        pf = B["per_file"]
        dmin = min(p["direct_gap_eV"] for p in pf.values())
        gmin = min(p["CBM_eV"] for p in pf.values()) - max(p["VBM_eV"] for p in pf.values())
        kind = "direct" if u["VBM_k_cryst"] == u["CBM_k_cryst"] else "indirect"
        if u["kind"] != kind or abs(u["direct_gap_eV"] - dmin) > 1e-9 or abs(u["gap_eV"] - gmin) > 1.5e-4 or \
                sum(p["nk"] for p in pf.values()) != u["nk_total"] or u["direct_gap_eV"] < u["gap_eV"]:
            stop(f"{s}: band_edges.json union not consistent with per_file")
        r = LN(GAP_ROWS[s])
        if r[0] != s or r[1] != "E_gap_PBE_band_edges" or r[2] != f"{u['gap_eV']:.4f}" or \
                not r[8].startswith(kind):
            stop(f"{s}: gap row L{GAP_ROWS[s]}")
        if kind == "indirect" and f"direct {u['direct_gap_eV']:.4f} eV" not in r[8]:
            stop(f"{s}: direct gap not in the L{GAP_ROWS[s]} note")
        GAP[s] = dict(u=u, kind=kind, diff=u["direct_gap_eV"] - u["gap_eV"])
        checks.append(f"{s}: band_edges.json union = per-file minima (direct {u['direct_gap_eV']:.4f}, gap "
                      f"{u['gap_eV']:.4f} eV, nk {u['nk_total']}); kind by scripts/band_edges.py rule; row "
                      f"L{GAP_ROWS[s]} value and note agree")

    def gap_common(s):
        rel = f"results/stage2/{s}/band_edges.json"
        r = LN(GAP_ROWS[s])
        o = r[5][len(rel):].strip()
        if not r[5].startswith(rel + " (") or not o.endswith(")"):
            stop(f"{s}: gap row source")
        src = f"{rel} (md5 {m8(rel)}; {o[1:-1]})"
        lot = (f"QE PBE (SSSP 1.3, 70/560 Ry) eigenvalues; band edges over the union of the scf, nscf_dos, bands and "
               f"nscf_kopt k sets (scripts/band_edges.py, md5 33e55e39; direct gap = min over k of CB(k) - VB(k), "
               f"rounded to 1e-4 eV); {geom(s)}")
        return src, lot

    for qname in ("E_gap_PBE_band_edges_type", "E_gap_PBE_direct_band_edges",
                  "E_gap_PBE_direct_minus_fundamental_band_edges"):
        for s in SYSTEMS:
            G = GAP[s]
            u = G["u"]
            src, lot = gap_common(s)
            kv = f"VBM k={u['VBM_k_cryst']} CBM k={u['CBM_k_cryst']} (crystal coordinates of the calculation cell)"
            base = (f"fundamental gap {u['gap_eV']:.4f} eV (row L{GAP_ROWS[s]}); {kv}; direct gap "
                    f"{u['direct_gap_eV']:.4f} eV at k={u['direct_gap_k_cryst']}; union of {u['nk_total']} k")
            flat = (f"; the {G['diff'] * 1000:.1f} meV difference is at the level of the band flatness and k "
                    "sampling (formally indirect)" if G["kind"] == "indirect" and G["diff"] < 0.005 else "")
            if qname.endswith("_type"):
                val, unit = G["kind"], "-"
                note = (f"scripts/band_edges.py rule: 'direct' iff the VBM and the CBM lie at the same k of the union; "
                        f"{base}{flat}; restates the first word of the L{GAP_ROWS[s]} note as a row")
            elif qname == "E_gap_PBE_direct_band_edges":
                val, unit = fx(u["direct_gap_eV"], 4), "eV"
                note = (f"union.direct_gap_eV of band_edges.json = min over the four files' direct gaps; {base}{flat}"
                        + (f"; = the 'direct {val} eV' in the L{GAP_ROWS[s]} note" if G["kind"] == "indirect" else
                           f"; direct gap = fundamental gap (the L{GAP_ROWS[s]} note: direct at Gamma)"))
            else:
                val, unit = fx(G["diff"], 4), "eV"
                note = (f"direct_gap_eV - gap_eV of the band_edges.json union ({u['direct_gap_eV']:.4f} - "
                        f"{u['gap_eV']:.4f}); {base}{flat}")
            note += f"; PBE values (no scissor); {GENTXT}"
            add(s, qname, val, unit, lot, src, note, {f"results/stage2/{s}/band_edges.json": 1,
                                                    f"systems/{s}/system_info.json": 1},
                dict(gap_row=GAP_ROWS[s]))

    for qname in ("scissor_NC", "scissor_NC_Ha"):
        for s in ["KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH", "SA_NO3", "SA_H2PO4", "SA_ClO4"]:
            rel = f"results/stage2/{s}/scissor_nc.json"
            n = J(rel)
            if n["delta_nc_eV"] != 0.0 or abs(n["scissor_eV"] - n["delta_hse_eV"]) > 1e-12 or \
                    abs(n["scissor_Ha"] * HA_EV - n["scissor_eV"]) > 6e-5 or round(n["scissor_Ha"], 7) != n["scissor_Ha"]:
                stop(f"{s}: scissor_nc.json not consistent")
            pl, mi = n["scissor_plus300meV_Ha"], n["scissor_minus300meV_Ha"]
            if abs((pl - n["scissor_Ha"]) * HA_EV - 0.3) > 3e-6 or abs((n["scissor_Ha"] - mi) * HA_EV - 0.3) > 3e-6:
                stop(f"{s}: +-0.3 eV scissors")
            rN = LN(NC_ROWS[s])
            if not rN[5].startswith(rel + " (") or not rN[5].endswith(")"):
                stop(f"{s}: source of L{NC_ROWS[s]}")
            lot = ("HSE06 - PBE (QE, PseudoDojo NC-SR 0.4.1 PBE, 90 Ry; k set of row L" + str(NC_ROWS[s]) +
                   ") + delta_NC (ABINIT psp8 vs QE NC PBE gap on the same k set; |d| < 0.0005 eV counts as 0); "
                   + geom(s))
            src = f"{rel} (md5 {m8(rel)}; {rN[5][len(rel) + 2:-1]})"
            sr = n["sources"]
            hz = repr(n["scissor_Ha"])
            if "e" in hz or float(hz) != n["scissor_Ha"]:
                stop(f"{s}: scissor_Ha repr {hz}")
            note = (f"NC scissor protocol (D1 option b, 16 Nov): scissor_NC = Delta_HSE^NC {n['delta_hse_eV']:.4f} eV "
                    f"(row L{NC_ROWS[s]}; sources recorded in scissor_nc.json: {sr['qe_hse_nc']} md5 "
                    f"{sr['qe_hse_nc_md5'][:8]}) + delta_NC (QE "
                    f"{sr['delta_qe']} md5 {sr['delta_qe_md5'][:8]} vs ABINIT {sr['delta_abinit']} md5 "
                    f"{sr['delta_abinit_md5'][:8]}: raw {n['delta_nc_raw_eV']:+.1e} eV -> 0 by the |d| < 0.0005 eV "
                    f"rule) = {n['scissor_eV']:.4f} eV = {hz} Ha (CODATA 2018, 27.211386245988 eV/Ha; the Ha value is "
                    f"the one given to optic 'scissor' and DFPT dfpt_sciss); -/+0.3 eV: {mi} / {pl} Ha; used by the "
                    f"ar1083 / A8 optic rows and the stage-5 DFPT HSE-scissor case; SA_Cl and SA_SO4 have scissor_NC "
                    f"rows (L193 / L194, Ha in their notes); {GENTXT}")
            if qname == "scissor_NC":
                add(s, qname, fx(n["scissor_eV"], 4), "eV", lot, src, note, {rel: 1, f"systems/{s}/system_info.json": 1},
                    dict(full=n["scissor_eV"], nc_row=NC_ROWS[s]))
            else:
                add(s, qname, hz, "Ha", lot, src, note,
                    {rel: 1, f"systems/{s}/system_info.json": 1}, dict(full=n["scissor_Ha"], nc_row=NC_ROWS[s]))
    for s, L in SCNC_ROWS.items():
        n = J(f"results/stage2/{s}/scissor_nc.json")
        if LN(L)[1] != "scissor_NC" or LN(L)[2] != f"{n['scissor_eV']:.4f}":
            stop(f"{s}: L{L}")

    if unexplained:
        stop("comparisons:\n" + "\n".join(unexplained))
    # ---------------------------------------------------------------- outputs
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\r\n")
    w.writerow(HEADER)
    for r in rows:
        w.writerow(r)
    csv_text = buf.getvalue()
    csv_md5 = md5b(csv_text.encode())
    M = dict(generator=GEN, generator_md5=gen_md5, date=DATE, summary_csv=dict(path=SUMMARY, lines=SUMMARY_LINES,
             md5_first_lines=SUMMARY_MD5), n_rows=len(rows), candidate_csv_md5_pending=csv_md5, rows=maprows,
             comparisons=comps, checks=checks,
             qe_minus_abinit_points=dict((s, g10(v)) for s, v in pp.items()),
             lf_summary=dict((f"{s}|{c}", dict(lf=g10(R["lf"]), mean=g10(R["mean"]), principal=[g10(x) for x in R["pc"]]))
                             for (s, c), R in LF.items()))
    map_text = json.dumps(M, indent=1, sort_keys=True) + "\n"
    readme = make_readme(rows, comps, checks, pp, maxpp, LF, QR, gen_md5, csv_md5)
    return csv_text, map_text, readme


# ------------------------------------------------------------------------------------------------ README
def make_readme(rows, comps, checks, pp, maxpp, LF, QR, gen_md5, csv_md5):
    out = []
    a = out.append
    a("# S2 lf track: local fields, scissor bookkeeping and gap details (candidate rows, 2 Dec 2026)\n")
    a(f"Generated by `{GEN}` (md5 {gen_md5}); do not edit by hand. Candidate rows: `{F_CSV}` ({len(rows)} rows, "
      f"header = summary.csv line 1, CRLF, git_commit `{PENDING}`, date {DATE}; md5 at generation {csv_md5}); "
      f"provenance per row: `{F_MAP}`.\n")
    a("## Scope\n")
    a("Post-processing only (Python arithmetic and 3x3 diagonalisation on archived outputs; no DFT, DFPT, optic or "
      "phonon run). Rows:\n")
    a("1. `Delta_n_static_DFPT_{hse|hse_nc|sciss0}_LF_change`: % change of the static Delta n from the IPA optic "
      "tensor (ABINIT 10.8.3, Re eps at the lowest optic frequency 0.008163 eV) to the ABINIT 10.0.3 DFPT eps_inf with "
      "local fields, at the same scissor; 8 systems x 2 cases (NC HSE scissor; no scissor). SA_H2PO4's HSE case is "
      "`hse_nc` (as its DFPT row L211).")
    a("2. `eps_inf_mean_DFPT_*_LF_change` (trace / 3) and `eps_inf_principal_DFPT_*_LF_change` (per principal axis, "
      "ascending DFPT eps, axis labels in the note) for the same 16 cases.")
    a("3. `Delta_n_static_QE_ph_LF_change` for KDP_a_Fdd2, KDP_b_ice, KDP_c_midH and SA_H2PO4 (QE 7.5 ph.x full "
      "RPA+xc vs lnoloc; the numbers were in the notes of L228 / L232 / L236 / L240). SA_ClO4 (L305) and SA_NO3 "
      "(L311) exist and are reproduced as controls.")
    a("4. `scissor_NC_minus_US_error_budget` (D-15) for the six systems with a US Delta_HSE.")
    a("5. `E_gap_PBE_band_edges_type`, `E_gap_PBE_direct_band_edges`, `E_gap_PBE_direct_minus_fundamental_band_edges` "
      "for all 8 systems; `scissor_NC` (eV) and `scissor_NC_Ha` (Ha) for KDP_a/b/c, SA_NO3, SA_H2PO4, SA_ClO4.\n")
    a("## How to run\n")
    a("```\npython3 -B analysis/s2_20261202/lf/make_lf_rows.py            # write the three files\n"
      "python3 -B analysis/s2_20261202/lf/make_lf_rows.py --check    # regenerate and compare byte for byte\n"
      "python3 -B analysis/s2_20261202/lf/make_lf_rows.py --commit H # check, verify commit H holds every input "
      "with its md5, stamp git_commit\n"
      "python3 -B analysis/s2_20261202/lf/check_lf_rows.py           # independent check (pure Python, no numpy)\n```\n")
    a("Run on piserver (numpy 2.5) for the files of record; `--check` also passes on the Pi (numpy 1.26). The QE "
      "tensors were parsed on piserver from md5-checked copies of the archived outputs by `parse_qe_ph_eps.py` into "
      "`out/qe_ph_eps.json`. `out/KDP_{a_Fdd2,c_midH}_optic_{pbe,hse}_analysis.*` are this track's D-16 analyses of the "
      "archived 10.8.3 piserver optic runs (scripts/optic_analysis.py md5 f0726aba; the `optic_hse` analyses reproduce "
      "the committed md5 6105ddfb / 44048ef4 JSONs exactly (linear part checked by the generator at every frequency "
      "point; SHG part compared when the analyses were made) and serve only as that pipeline check). `out/MD5SUMS` "
      "lists these twelve D-16 files (md5 checked after the pull from piserver); `out/qe_ph_eps.json` is pinned in "
      "INPUTS.\n")
    a("## Formulas\n")
    a("- LF % change = 100 (X_DFPT - X_IPA) / X_IPA at the same scissor; Delta n = n_max - n_min, n = sqrt of the "
      "eigenvalues of the symmetrised tensor (E + E^T) / 2; mean eps = trace / 3; principal values paired by axis "
      "(eigenvector overlap; KDP_c by o / e label), which equals the sorted pairing of scripts/dfpt_eps_lf.py in all "
      "16 cases.")
    a("- QE: LF = 100 (Delta n_full - Delta n_lnoloc) / Delta n_lnoloc; xc kernel = full vs lrpa; Hartree only = "
      "lrpa vs lnoloc (as L305 / L311).")
    a("- NC - US = scissor_NC - optic_scissor(US) = (Delta_HSE^NC - Delta_HSE^US) + (delta_NC - (E_g^QE - "
      "E_g^ABINIT)_US,k_opt).")
    a("- Gaps: from the union block of band_edges.json (scripts/band_edges.py): kind 'direct' iff VBM and CBM at the "
      "same k; direct gap = min over k of CB(k) - VB(k).")
    a("- Rounding: computed from full precision, rounded once (2 decimals for %, 4 for eV, the JSON's 7 for Ha); the "
      "generator stops if a value lies within 1e-6 of a rounding boundary.\n")
    a("## Sources (md5)\n")
    a("| file | md5 |\n|---|---|")
    for rel, m in INPUTS.items():
        a(f"| `{rel}` | {m} |")
    a(f"| `{SUMMARY}` (first {SUMMARY_LINES} lines) | {SUMMARY_MD5} |")
    a("")
    a("QE ph.x outputs (archive, md5 checked against their archive MD5SUMS and again after staging on piserver):\n")
    a("| system | variant | md5 |\n|---|---|---|")
    for (s, v), m in QE_MD5.items():
        a(f"| {s} | {v} | {m} |")
    a("")
    a("## Rows\n")
    a("| system | quantity | value | unit |\n|---|---|---|---|")
    for r in rows:
        a(f"| {r[0]} | {r[1]} | {r[2]} | {r[3]} |")
    a("")
    a("## Checks run by the generator\n")
    a("- Every input md5 (table above) and the first 624 lines of summary.csv; header identical to line 1; every new "
      "(system, quantity) absent from summary.csv and unique; no 'vc-relax' in any text.")
    for c in checks:
        a(f"- {c}")
    a("- Principal-axis pairing: eigenvector overlap >= 0.99 for every non-degenerate axis; equal to the sorted "
      "pairing in all 16 cases.")
    a("- NC - US: eV difference = Ha difference x 27.211386 within 1e-4 eV; decomposition exact; the "
      "us_comparison block of scissor_nc.json (where present) agrees; rows L21/L23/L25/L42/L66/L48 and "
      "L162/L161/L150/L153/L151/L152 equal the JSONs.")
    a("- scissor_NC: delta_NC = 0, scissor_eV = delta_hse_eV, scissor_Ha x 27.211386 = scissor_eV within 6e-5 eV, the "
      "-/+0.3 eV Ha values are 0.3 eV away (within 3e-6 eV, 7-decimal Ha rounding); L193 / L194 equal their JSONs.")
    a("- Independent check: `check_lf_rows.py` (pure Python, analytic 3x3 eigenvalues, its own emacro / JSON / QE "
      "parsing) recomputes every value and compares the strings.\n")
    a("## Comparison with the notes the new rows replace\n")
    a("| row | L | what | note | new | within rounding | reason |\n|---|---|---|---|---|---|---|")
    for c in comps:
        a(f"| {c['row'][0]} {c['row'][1]} | {c['L']} | {c['what']} | {c['old']} | {c['new']} | "
          f"{'yes' if c['within_rounding'] else '**no**'} | {c['reason']} |")
    a("")
    a("Differences beyond rounding: the SA_ClO4 re-basing (L177 / L179 notes and the ABINIT numbers quoted in L305) "
      "and one rounding slip in the L224 note (KDP_b third principal eps -7.3459 % printed as -7.4). Not in summary.csv but in S2_DEFAULTS D-2 (and the inventory A1 / A9): SA_ClO4 HSE-scissor "
      f"'+2.14 %'; the full-precision value is {LF[('SA_ClO4', 'hse')]['lf']:+.4f} % -> **+2.13 %**; +2.14 % "
      "is what the row-rounded L179 0.12807 / L328 0.12539 give.\n")
    a("## QE ph.x vs ABINIT without the scissor (the critic's finding)\n")
    a("| system | QE ph.x LF % | ABINIT DFPT sciss0 LF % | QE - ABINIT (points) |\n|---|---|---|---|")
    for s in QE_SYS + list(QE_CTRL):
        a(f"| {s} | {QR[s]['lf']:+.2f} | {LF[(s, 'sciss0')]['lf']:+.2f} | {pp[s]:+.2f} |")
    a("")
    a(f"Confirmed: QE ph.x and ABINIT DFPT agree within {maxpp:.2f} percentage points (largest: KDP_b_ice) on the "
      "local-field change of Delta n without the scissor, for all six systems that have both (different codes, "
      "pseudopotentials (SSSP US/PAW vs PseudoDojo NC) and k meshes). The 'within ~1.3 points' of D-5 / A9 holds. The "
      "per-system differences are in the QE rows' notes; there is no row for the maximum (owner question).\n")
    a("## Deviations from S2_DEFAULTS and from the task text\n")
    a("- D-2: SA_ClO4 HSE-scissor LF change against L328 is **+2.13 %**, not +2.14 % (full precision; +2.14 % came "
      "from the rounded rows).")
    a("- Rows added beyond the task list: `eps_inf_principal_DFPT_*_LF_change` (16; the task asked for 'at least' "
      "the mean) and `E_gap_PBE_direct_minus_fundamental_band_edges` (8; the paper's 'indirect by X eV' needs it).")
    a("- KDP_a / KDP_c no-scissor IPA references: the new 10.8.3 analyses (D-16) equal the 10.0.3 references to "
      "every printed digit, so the rows keep -12.14 % / +0.91 %. The L212 note's 'no 10.8.3 PBE run exists for "
      "KDP_a' is stale (the run exists in the piserver ar1083 archive).")
    a("- Geometry is stated as 'PBE+D3(BJ) fixed-cell relaxed ... (relax_fixedcell.out md5)' everywhere, also where "
      "the replaced rows wrote 'relaxed' (ERRATA 27 Nov).\n")
    a("## Numbers not made into rows\n")
    a("- NC - US scissor for SA_Cl and SA_SO4: no US Delta_HSE exists (US HSE06 never finished; only US Gamma PBE "
      "gaps, L524 / L160).")
    a("- The US-scissor DFPT LF change of SA_H2PO4 (L148 note, -24.5 %): superseded US scissor; the NC row is made.")
    a("- QE - ABINIT percentage points per system and their maximum: in the QE row notes and this README only "
      "(owner question).")
    a("- QE mean-eps, xc-kernel and Hartree-only % for the four QE systems: in the notes only (L305 / L311 also keep "
      "them in notes).")
    a("- Principal-n and eps-1 LF changes (in the stage-5 JSONs and some notes): not requested; no rows.")
    a("- IPA reference Delta n rows (KDP static IPA): the linear track's candidates (`Delta_n_static_IPA_production_ar1083`).")
    a("- scissor_NC_Ha for SA_Cl / SA_SO4 and optB88 SA_NO3: their eV rows exist (L193 / L194 / L558) with the Ha "
      "in the notes; the -/+0.3 eV scissors in Ha: in the LoT of the sensitivity rows. Not duplicated.")
    a("- DFPT principal eps / n values themselves: given in the notes of the DFPT rows; not repeated as rows.\n")
    a("## Owner questions\n")
    a("1. SA_ClO4 HSE-scissor LF change: adopt +2.13 % (full precision) in place of D-2's +2.14 %?")
    a(f"2. The text will say QE ph.x and ABINIT agree 'within ~1.3 points' ({maxpp:.2f} max): make a row for the "
      "per-system QE - ABINIT points (or the maximum), or keep the statement qualitative?")
    a("3. The L212 note says no 10.8.3 PBE run exists for KDP_a; it does (D-16). An ERRATA line, since summary.csv is "
      "append-only?")
    return "\n".join(out) + "\n"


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
                   len(old) - len(new) == sum(len(r[7]) - len(PENDING)
                                              for r in list(csv.reader(io.StringIO(old, newline="")))[1:])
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
