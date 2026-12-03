#!/usr/bin/env python3
"""PLAN.md 6.5 LF chi(2) pilot, Q3 salt part, SA_NO3 (Cc, point group m): the DESIGN_Q3_SA_NO3.md section 5 gates
G1-G3, G4' (a)-(d), G5-G11 and the reported items R1-R8, as fixed before any run. The Q3 analogue of analyse_step1.py
+ apply_g4_mm2_step1.py (both imported unchanged, md5 pinned). Light text parsing (numpy; h5py for the GSR gap); runs
on msi (py env) at nice 10 with 1 BLAS thread, well under a second. Writes OUT.json; prints a summary.

usage:
  python -I analyse_q3.py RUNS_DIR OUT.json [--queue QDIR]... [--repo REPO]
     RUNS_DIR = pulled copy of <machine>:/data/runs/validation/lf_chi2_pilot/q3_SA_NO3 (no WFK/1WF/DEN), the run
                tree of make_q3_inputs.py / make_q3_jobs.py:
                  dfpt/{dry332,dry443,main,ec48}/dfpt/q3_<k>.{abi,abo,abi.time,abi.log}, .../ddb/anaddb_q3_<k>_{full,pead}.abo
                  ipa/SA_NO3/03_abinit_optics/{gs,gs_restart,nscf_ibz,nscf_ibz_restart}.abo* (restart segments),
                  a1.abo, nscf_ibzo_GSR.nc, starspread_A1.txt, optic_ipa_nbs{924,693,462}_*.out, *.time, *.memkill
     QDIR     = pulled copy of that machine's runner queue (/data/queue) with LFC2-NO3q3-<job>/{logs/,status.json}
                (default RUNS_DIR/_queue; also RUNS_DIR/dfpt/<job>/_queue); repeat --queue for a hybrid placement.
     Whatever is missing leaves the gates that need it 'pending' (verdict INCOMPLETE); nothing is guessed. A NaN/Inf
     in a finished output fails G3 (and G4' for main) and is never used (verifier, 29 Nov).
  python -I analyse_q3.py RUNS_DIR OUT.json --g11-ruling reports/decisions/2026-12-01_G11_Q3_ruling.md [...]
     Anantha's ruling G11-A (1 Dec 2026; the file is md5 pinned in RULING_G11, path relative to REPO). G11 stays
     false and the verdict says "G11 fails as written". The convention check is computed here (OUT.json "g11_ruling"):
     the flipped set against the sets a global sign, x -> -x, z -> -z and both would flip; each flipped component's
     sign over every DFPT run (k meshes, ecut, full/PEAD) and IPA nband_sum; the AlP optic/DFPT sign (G11's
     reference). Only if it is clean are R1/R2/R8 written as the G11-pass branch writes them, with the flip stated
     beside R_LF. Without the option the output is as before (no "g11_ruling" key).
  python -I analyse_q3.py --selftest-kdpa STEP1_RUNS IPA_RUN OUT.json [--queue IPA_QUEUE] [--repo REPO]
     DESIGN_Q3 section 8 item 1: the same code with the KDP_a step-1 layout (point group mm2, from the .abo) on the
     step-1 archive (STEP1_RUNS = .../lf_step1_KDPa_20261124/runs, IPA_RUN = .../step1/ipa/run); it must reproduce
     RESULT_step1_KDPa_mm2.json, RESULT_step1_KDPa.json and g4_verify_numbers.json (reduced-matrix invariance).
     Queue logs: STEP1_RUNS/<job>/_queue and IPA_RUN/../_queue (or --queue: the piserver IPA _queue copy).
  python -I analyse_q3.py --list-refs [--repo REPO]      # repo files read here (rsync -R them with this script)

Gates (DESIGN_Q3 section 5; limits below in LIM, none chosen here):
  G1 psp: CHECK_LDA04_Q3 PASS; every .abo (every restart segment too) uses the five LDA v0.4 files of
     psp/ONCVPSP-LDA-PDv0.4_ed48f67_q3, pspxc -1012, ixc -1012, nelect 168; STAGED_MD5_OK in the queue log of every
     abinit/optic job (before each program start); IPA_TREE_OK in the IPA GS/NSCF jobs.
  G2 structure: generator self-test and spglib (structure_check_q3_SA_NO3.json: Cc #9, m, 2 operations); input
     copies = generated md5; every .abo: space group #9, nsym 2, ngfft 96 96 96 (100 100 108 at 48 Ha), nkpt as
     generated per dataset (DFPT 8/10, 17/26, 33/51; IPA 33).
  G3 convergence: DFPT DS1-DS6 as step 1; IPA GS final segment vres2 < 1e-18; NSCF final segment residm <= 1e-20
     with nband - nbdbuf = 924 and the production abinit_restart.py DONE rule; A1 and the three optic runs complete.
  G4' (replaces G4): (a) numerator = DS7 full route projected onto m, d -> (d + OxOxO d)/2 with O from the .abo
     symrel and rprimd; the projection changes no m-allowed element by more than 1e-12 relative (gate here; see
     'ambiguities'); (b) the m-forbidden part (odd number of y indices) / largest |d| and the change of the allowed
     elements, reported at every mesh, no gate; (c) PEAD (DS8) printed 27-element reduced matrix, real part,
     invariant under each symrel (T -> SxSxS T) to <= 1e-6 of its largest element [DESIGN_Q3 section 7 item 3;
     accepted by Anantha 29 Nov, reports/decisions/2026-11-29_DECISIONS.md]; (d) anaddb Voigt = abinit Cartesian
     d within 5e-7 pm/V, both routes. (c) and (d) gate main (5x5x4), as step 1 gated G4 on its main run; every
     run is reported. The
     permutation clause is dropped (its spread is printed as information).
  G5 IPA GS etotal = main DS1 etotal within 1e-8 Ha.   G6 A1 star spread <= 1e-10 Ha over bands <= 924.
  G7 dry gate (mem_extrapolate_q3.py in LFC2-NO3q3-dry443) passes; no MEMLIMIT stop (no *.memkill, no SIGTERM line).
  G8 4x4x3 -> 5x5x4: projected d < 5 % for every m-allowed element >= 10 % of the largest; eps xx/yy/zz/xz < 0.5 %.
  G9 42 -> 48 Ha at 4x4x3: d < 3 % (G8's component set), eps < 0.5 % (a FAIL stops: the IPA side would need an ecut
     check, a new design).   G10 (reported) largest static |d_IPA| over the 10 m components, 462 -> 924 < 5 %.
  G11 sign(d_DFPT) = sign(d_IPA), calculation frame, every m-allowed element >= 10 % of the largest DFPT |d|; a flip
     stops the analysis (R1, R2, R8 not written) for a convention check.
Reported: R1 R_LF per m component; R2 R_LF,KP (optics_tools.powder) and the max-|d| component; R3 IPA Kleinman ratios
d15/d31, d24/d32, d12/d26, d13/d35 at omega -> 0; R4 full - PEAD (3x3x2, 4x4x3, 5x5x4) and PEAD's k trend; R5 LDA
eps_inf and gap against PBE scissor 0; R6 R1_LDA against R1_PBE; R7 linear gap evidence; R8 T = R_LF,KP(SA_NO3, 924)
/ R_LF,KP(KDP_a, 440) with T at matched band fractions, T(PEAD), T_max, T^2, and the 20 % statement.
Frame: SA_NO3 calculation frame x || a, y || b, z = x cross y (systems/SA_NO3/system_info.json); every tensor here is
in it. Static IPA d = (2 chi(w1) - chi(2 w1))/2 from the first two ChiTotRe rows, column 3 (pm/V), as step 1.
"""
import glob
import hashlib
import importlib.util
import itertools
import json
import math
import os
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LF = "validation/lf_chi2_pilot"
IDX = list(itertools.product(range(3), repeat=3))
M10 = ["111", "122", "133", "113", "223", "212", "311", "322", "333", "313"]      # m (mirror perp. y): even no. of y
MM2_5 = ["113", "223", "311", "322", "333"]
ALL18 = ["111", "122", "133", "123", "113", "112", "211", "222", "233", "223", "213", "212",
         "311", "322", "333", "323", "313", "312"]
EPSIDX = {"xx": (0, 0), "yy": (1, 1), "zz": (2, 2), "xz": (0, 2), "xy": (0, 1), "yz": (1, 2)}
OPTIC_TYPES = ("ChiAbs", "ChiIm", "ChiImDec", "ChiRe", "ChiReDec", "ChiTotIm", "ChiTotRe")
HA_EV = 27.211386245988

# DESIGN_Q3_SA_NO3.md section 5 (fixed before any run); nothing here is tuned to a result
LIM = {"G4a_projection_rel": 1e-12, "G4c_pead_invariance_rel": 1e-6, "G4d_half_ulp_pm_per_V": 5e-7,
       "G3_gs_vres2": 1e-18, "G3_nscf_residm": 1e-20, "G5_Ha": 1e-8, "G6_Ha": 1e-10, "G8_d": 0.05, "G8_eps": 0.005,
       "G9_d": 0.03, "G9_eps": 0.005, "G10": 0.05, "SEL": 0.10, "R6": 0.03, "T": 0.20}
G4C_NOTE = ("G4'(c) limit 1e-6 of the largest reduced element: the design's proposal (DESIGN_Q3_SA_NO3.md section 7 "
            "item 3), accepted by Anantha 29 Nov 2026 (reports/decisions/2026-11-29_DECISIONS.md, 'New limits' (1))")

CODE = {  # imported unchanged; md5 pinned (fatal)
    f"{LF}/analyse_step0.py": "4621ed1003f020b656282122c5a4c533",
    f"{LF}/report_step0_full.py": "91f0e8e44e7ac9cea4b49da95c5dd576",
    f"{LF}/report_step0_pead.py": "64e6d7aa3e9d6d1093b77be963cf9944",
    f"{LF}/analyse_step1.py": "9f41f842a89e62fe0dd3359aed6c7563",
    f"{LF}/apply_g4_mm2_step1.py": "75fe04b2fdbe343f16c33162bf982247",
    f"{LF}/G4_review_20261124/g4_review.py": "0277cfef7da5fa98c7b0c0dcf0702596",
    f"{LF}/inputs_q3_SA_NO3/ipa/SA_NO3/abinit_restart.py": "b966ded6f048be1cd3f7c73c08551107",
    "scripts/optics_tools.py": "1196a3febe8477ecc1b953755cdfc899",
}
DATA = {  # read; md5 pinned (fatal)
    f"{LF}/psp/CHECK_LDA04_q3_ed48f67.json": "8ccc6c07c3f37dda61bc2ed47c162226",
    f"{LF}/structure_check_q3_SA_NO3.json": "8df8a67d2748f7d4da1b670df8b21b22",
    f"{LF}/inputs_q3_SA_NO3/MD5SUMS.txt": "8a799a42c5131e4faa4bb634862f33d4",
    f"{LF}/inputs_q3_SA_NO3/ipa/SA_NO3/03_abinit_optics/MD5SUMS.txt": "1d16bc54c7ff68278e01958c79c29c8a",
    f"{LF}/RESULT_step1_KDPa_mm2.json": "fb2ee3c1f0116d9b43cf9a31767b94b9",
    "systems/SA_NO3/system_info.json": "63a10d7933937f20395289163618626c",
    "results/stage5/SA_NO3/eps_inf_lf_vs_ipa.json": "9182214d300ef57d7af0a8743958f8dc",
    "results/stage5/KDP_a_Fdd2/s5_nc/eps_inf_lf_vs_ipa.json": "cebc6bdc315684a662f139dcf16c10a7",
    "results/stage2/SA_NO3/scissor_nc.json": "50481a5951658ffa7f858c3721b72183",
    "results/stage2/SA_NO3/scissor.json": "188baa83dadaf2fa5198aa355bc22612",
    # 1 Dec 2026 (lead): md5 pins of the scissor-1e-10 guarded optic inputs the s6 job ran (DESIGN_Q3 NaN-guard note)
    f"{LF}/inputs_q3_SA_NO3/ipa/SA_NO3/03_abinit_optics/GUARD_1e-10_MD5SUMS.txt": "ea93c0d5f7b45670c1a34568b6c3480a",
}
DATA_KDPA = {  # --selftest-kdpa only
    f"{LF}/RESULT_step1_KDPa.json": "dfa547029c0de5193c0040aed5e70b2c",
    f"{LF}/G4_review_20261124/g4_verify_numbers.json": "e4cbce65ecd385518c5633b0a3c48700",
    f"{LF}/psp/CHECK_LDA04_ed48f67.json": "a7e3e4b56842eeef3b8907d545e0d06b",
    f"{LF}/structure_check_step1.json": "1453992ada317406f905594863390f1a",
    f"{LF}/inputs_step1/MD5SUMS.txt": "9c2d2cbef5b5888c9c88d3c51e4342e6",
    "systems/KDP_a_Fdd2/system_info.json": "6a781aaa43daf9916e8f69f4b0380b85",
    "results/stage2/KDP_a_Fdd2/scissor.json": "401973d0453ab5e0863e98285ea8eb17",
}

SPECS = {
    "SA_NO3": {
        "what": "PLAN.md 6.5 LF chi(2) pilot, Q3 salt part, SA_NO3: R_LF = d_DFPT / d_IPA,static (LDA both sides, no "
                "scissor, SA_NO3 PBE+D3(BJ) geometry, PseudoDojo LDA v0.4 ed48f67, ecut 42 Ha, k 5x5x4 Gamma, ngfft 96)",
        "frame": "SA_NO3 calculation frame: x || a, y || b, z = x cross y (systems/SA_NO3/system_info.json frame; Cc, "
                 "point group m, mirror perpendicular to y; Cartesian operations E and diag(1,-1,1) read from the .abo)",
        "pg": "m", "sg": 9, "nsym": 2, "nelect": 168.0, "nocc": 84,
        "cart_diag": [(1, -1, 1), (1, 1, 1)],
        "psp_dir": "ONCVPSP-LDA-PDv0.4_ed48f67_q3", "psp_files": ["H.psp8", "C.psp8", "N.psp8", "O.psp8", "S.psp8"],
        "check_psp": (f"{LF}/psp/CHECK_LDA04_q3_ed48f67.json", "CHECK_LDA04_Q3 PASS"),
        "structure_check": f"{LF}/structure_check_q3_SA_NO3.json",
        "inputs_md5": f"{LF}/inputs_q3_SA_NO3/MD5SUMS.txt",
        "ipa_inputs_md5": f"{LF}/inputs_q3_SA_NO3/ipa/SA_NO3/03_abinit_optics/MD5SUMS.txt",
        # key: (dir under RUNS, label, half-BZ k (kptopt 2), IBZ k (DS1), ecut, ngfft echo, job id)
        "dfpt": {"k332": ("dfpt/dry332", "q3_k332", 10, 8, 42, "96 96 96", "LFC2-NO3q3-dry332"),
                 "k443": ("dfpt/dry443", "q3_k443", 26, 17, 42, "96 96 96", "LFC2-NO3q3-dry443"),
                 "k554": ("dfpt/main", "q3_k554", 51, 33, 42, "96 96 96", "LFC2-NO3q3-main"),
                 "k443_ec48": ("dfpt/ec48", "q3_k443_ec48", 26, 17, 48, "100 100 108", "LFC2-NO3q3-ec48")},
        "main": "k554", "kpair": ("k443", "k554"), "epair": ("k443", "k443_ec48"), "r4": ("k332", "k443", "k554"),
        "gate_job": "LFC2-NO3q3-dry443",
        "ipa_rel": "ipa/SA_NO3/03_abinit_optics",
        "ipa_steps": {"gs": ("gs", "gs_restart"), "nscf": ("nscf_ibz", "nscf_ibz_restart"), "a1": ("a1",)},
        "ipa_jobs": {"gs": "LFC2-NO3q3-ipa_gs", "nscf": "LFC2-NO3q3-ipa_nscf", "a1": "LFC2-NO3q3-ipa_a1",
                     "check": "LFC2-NO3q3-ipa_check", "optic": "LFC2-NO3q3-ipa_optic"},
        "tree_jobs": ["LFC2-NO3q3-ipa_gs", "LFC2-NO3q3-ipa_nscf"],
        "ipa_inputs": ["gs.abi", "gs_restart.abi", "nscf_ibz.abi", "nscf_ibz_restart.abi", "a1.abi",
                       "optic_ipa_nbs924.in", "optic_ipa_nbs693.in", "optic_ipa_nbs462.in"],
        "ipa_nkpt": 33, "fullbz_nk": 100, "ipa_ngfft": "96 96 96", "nbdbuf": 96, "nbs_conv": 924,
        "optic": {924: ALL18, 693: M10, 462: M10}, "nbs": (924, 693, 462),
        "comps": M10,
        "kleinman": [("d15/d31 = d113/d311", "113", "311"), ("d24/d32 = d223/d322", "223", "322"),
                     ("d12/d26 = d122/d212", "122", "212"), ("d13/d35 = d133/d313", "133", "313")],
        "eps_comps": ["xx", "yy", "zz", "xz"],
        "lf_json": "results/stage5/SA_NO3/eps_inf_lf_vs_ipa.json",
        "gap_pbe": [("results/stage2/SA_NO3/scissor_nc.json", "gap_abinit_kopt_eV", "PBE NC ABINIT k_opt gap"),
                    ("results/stage2/SA_NO3/scissor.json", "gap_abinit_kopt_eV", "PBE ABINIT k_opt gap (scissor.json)")],
        "kdp_nbs": {924: "440", 693: "330", 462: "220"},
        "tetragonal_R": None,
    },
    "KDP_a": {   # the step-1 archive layout, for --selftest-kdpa only
        "what": "selftest: analyse_q3.py on the KDP_a step-1 archive (point group mm2)",
        "frame": "Fdd2 calculation frame x || a_o, y || b_o, z || c (tetragonal values by R, theta = -45 deg about c)",
        "pg": "mm2", "sg": 43, "nsym": 4, "nelect": 80.0, "nocc": 40,
        "cart_diag": [(-1, -1, 1), (-1, 1, 1), (1, -1, 1), (1, 1, 1)],
        "psp_dir": "ONCVPSP-LDA-PDv0.4_ed48f67", "psp_files": ["H.psp8", "O.psp8", "P.psp8", "K-sp.psp8"],
        "check_psp": (f"{LF}/psp/CHECK_LDA04_ed48f67.json", "CHECK_LDA04 PASS"),
        "structure_check": f"{LF}/structure_check_step1.json",
        "inputs_md5": f"{LF}/inputs_step1/MD5SUMS.txt", "ipa_inputs_md5": f"{LF}/inputs_step1/MD5SUMS.txt",
        "dfpt": {"k3": ("dry", "step1_k3", 14, 8, 42, "96 96 96", "LFC2-KDPa1-dry"),
                 "k4": ("dry", "step1_k4", 36, 18, 42, "96 96 96", "LFC2-KDPa1-dry"),
                 "k6": ("main", "step1_k6", 112, 46, 42, "96 96 96", "LFC2-KDPa1-main"),
                 "k4_ec48": ("ec48", "step1_k4_ec48", 36, 18, 48, "108 108 108", "LFC2-KDPa1-ec48")},
        "main": "k6", "kpair": ("k4", "k6"), "epair": ("k4", "k4_ec48"), "r4": ("k3", "k4", "k6"),
        "gate_job": "LFC2-KDPa1-dry",
        "ipa_rel": None,
        "ipa_steps": {"gs": ("ipa_gs",), "nscf": ("ipa_nscf_ibz",), "a1": ("ipa_a1",)},
        "ipa_jobs": {"gs": "LFC2-KDPa1-ipa_gs", "nscf": "LFC2-KDPa1-ipa_nscf_ibz", "a1": "LFC2-KDPa1-ipa_a1",
                     "check": "LFC2-KDPa1-ipa_check", "optic": "LFC2-KDPa1-ipa_optic"},
        "tree_jobs": [],
        "ipa_inputs": ["ipa_gs.abi", "ipa_nscf_ibz.abi", "ipa_a1.abi", "optic_ipa_nbs440.in", "optic_ipa_nbs330.in",
                       "optic_ipa_nbs220.in"],
        "ipa_nkpt": 46, "fullbz_nk": 216, "ipa_ngfft": "96 96 96", "nbdbuf": 44, "nbs_conv": 440,
        "optic": {440: ALL18, 330: MM2_5, 220: MM2_5}, "nbs": (440, 330, 220),
        "comps": MM2_5,
        "kleinman": [("d15/d31 = d113/d311", "113", "311"), ("d24/d32 = d223/d322", "223", "322")],
        "eps_comps": ["xx", "yy", "zz"],
        "lf_json": "results/stage5/KDP_a_Fdd2/s5_nc/eps_inf_lf_vs_ipa.json",
        "gap_pbe": [("results/stage2/KDP_a_Fdd2/scissor.json", "gap_abinit_kopt_eV", "PBE ABINIT k_opt gap")],
        "kdp_nbs": {440: "440", 330: "330", 220: "220"},
        "tetragonal_R": "systems/KDP_a_Fdd2/system_info.json",
    },
}

# 1 Dec 2026: Anantha's ruling G11-A on the Q3 G11 failure; read with --g11-ruling only (md5 pinned, fatal)
RULING_G11 = {"reports/decisions/2026-12-01_G11_Q3_ruling.md": "f0a36d3ddc7cbe6d4892dbcc8892fe06"}
RULING_DATA = {"validation/optic_antiresonant/normalisation/norm_summary.json": "ade4703e531fc7e8245b40d990b93c9f"}
RULING_WHAT = ("Anantha's ruling G11-A, 1 Dec 2026 (option 'Accept flip, report'): G11 is recorded as failing as "
               "written with a clean convention check; the sign flip is treated as physical and stated beside R_LF (as "
               "ruling R3 of 29 Nov did for KDP_a's flips, reports/decisions/2026-11-29_DECISIONS.md); R1/R2/R8 "
               "(R_LF,KP and the section 6.5 test T) are written as information rows. Applied here only if the "
               "convention check computed below is clean.")
# Cartesian axis-sign changes of the calculation frame; with the mirror perpendicular to y, x -> -x and z -> -z are
# the frame freedoms of m (y -> -y is the mirror itself and flips no m-allowed component)
FRAME_FLIPS = [("global sign or normalisation (every component)", None), ("x -> -x", (-1, 1, 1)),
               ("z -> -z", (1, 1, -1)), ("x -> -x and z -> -z", (-1, 1, -1))]
FLIPKEY = "sign_flips_stated_beside_R_LF_(ruling G11-A)"


# ------------------------------------------------------------------------------------------------------- helpers
def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def key(t):
    return "".join(str(x + 1) for x in t)


def ix(c):
    return tuple(int(x) - 1 for x in c)


def rel(a, b):
    return a / b - 1.0


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return str(o)
    return o


def pinned(repo, table):
    got = {}
    for r, want in table.items():
        m = md5(os.path.join(repo, r))
        if m != want:
            sys.exit(f"STOP: {r} md5 {m} != pinned {want}")
        got[r] = m
    return got


def modules(repo):
    d = os.path.join(repo, LF)
    os.environ["STEP0_DIR"] = d                       # report_step0_full imports analyse_step0 / report_step0_pead
    if d not in sys.path:
        sys.path.insert(0, d)
    M = {"A": load("analyse_step0", os.path.join(d, "analyse_step0.py")),
         "RF": load("report_step0_full", os.path.join(d, "report_step0_full.py")),
         "S1": load("analyse_step1", os.path.join(d, "analyse_step1.py")),
         "AG": load("apply_g4_mm2_step1", os.path.join(d, "apply_g4_mm2_step1.py")),
         "G4": load("g4_review", os.path.join(d, "G4_review_20261124", "g4_review.py")),
         "AR": load("abinit_restart_q3", os.path.join(d, "inputs_q3_SA_NO3", "ipa", "SA_NO3", "abinit_restart.py")),
         "OT": load("optics_tools", os.path.join(repo, "scripts", "optics_tools.py"))}
    return M


def md5sums(path):
    return dict(l.split()[::-1] for l in open(path) if l.strip())


# --------------------------------------------------------------------------------------------- third-order blocks
def reduced_blocks(txt, pert):
    """Every 'Matrix of third-order derivatives (reduced coordinates)' block in file order (DS7, DS8): real and
    imaginary 3x3x3. g4_verify.py's reader, with the E-field perturbation index natom + 2 read from the .abo (that
    script has 18, KDP_a's value, built in, and runs at import, so it is not imported)."""
    L = txt.splitlines()
    out = []
    for i, l in enumerate(L):
        if "Matrix of third-order derivatives (reduced coordinates)" not in l:
            continue
        re_, im, n, k = np.zeros((3, 3, 3)), np.zeros((3, 3, 3)), 0, i + 1
        while n < 27 and k < min(len(L), i + 60):
            t = L[k].split()
            k += 1
            if len(t) == 8 and all(x.isdigit() for x in t[:6]) and t[1] == t[3] == t[5] == str(pert):
                a, b, c = int(t[0]) - 1, int(t[2]) - 1, int(t[4]) - 1
                re_[a, b, c], im[a, b, c] = float(t[6]), float(t[7])
                n += 1
        if n != 27:
            raise ValueError(f"reduced block at line {i + 1}: {n} of 27 elements with perturbation {pert}")
        out.append((re_, im))
    return out


def invariance(T, syms, AG):
    """max_S |SxSxS T - T| / max |T| per symrel S (reduced coordinates; d3sym's rule for E-field indices)."""
    big = float(np.abs(T).max())
    return [float(np.abs(AG.rot3(S.astype(float), T) - T).max() / big) for S in syms]


def allowed_mask(ops, AG):
    m = np.zeros((3, 3, 3), bool)
    for t in IDX:
        e = np.zeros((3, 3, 3))
        e[t] = 1.0
        m[t] = abs(AG.project(e, ops)[t]) > 0.5
    return m


def perm_spread(d):
    big = float(np.abs(d).max())
    return max(abs(d[t] - d[p]) for t in IDX for p in itertools.permutations(t)) / big


# ------------------------------------------------------------------------------------------------------ DFPT runs
def dfpt_point(M, spec, runs, k):
    A, RF, S1, AG, G4 = M["A"], M["RF"], M["S1"], M["AG"], M["G4"]
    sub, label, nk, nibz, ecut, nfft, job = spec["dfpt"][k]
    rd = os.path.join(runs, sub)
    abo = os.path.join(rd, "dfpt", f"{label}.abo")
    if not os.path.isfile(abo):
        return None
    txt = open(abo, errors="replace").read()
    head, ds = G4.sections(txt)
    ov = G4.outvars_block(txt)
    if not ov or 7 not in ds or 8 not in ds:
        return {"label": label, "error": f"{abo}: no final outvars echo or no DS7/DS8 (run not finished?)"}
    bl = A.cart_d_blocks(abo)
    if len(bl) != 2:
        return {"label": label, "error": f"{abo}: {len(bl)} Cartesian d blocks, expected 2 (DS7 full, DS8 PEAD)"}
    natom = G4.ints_after(ov, "natom", 1)[0]
    nsym = G4.ints_after(ov, "nsym", 1)[0]
    syms = G4.symrels(ov, nsym)
    R, _, ucvol = G4.parse_lattice(ds[7])
    ops = [R.T @ S @ np.linalg.inv(R.T) for S in syms]
    diags = sorted(tuple(int(round(x)) for x in np.diag(O)) for O in ops)
    offd = max(float(np.abs(O - np.diag(np.diag(O))).max()) for O in ops)
    orth = max(float(np.abs(O @ O.T - np.eye(3)).max()) for O in ops)
    exp_dev = (max(float(np.abs(O - np.diag(np.round(np.diag(O)))).max()) for O in ops)
               if diags == sorted(spec["cart_diag"]) else None)
    red = reduced_blocks(txt, natom + 2)
    if len(red) != 2:
        return {"label": label, "error": f"{abo}: {len(red)} reduced third-order blocks, expected 2"}
    try:                                            # verifier 29 Nov: NaN/Inf must fail loudly, never be averaged
        eps_chk = A.eps_block(abo)
    except (KeyError, ValueError, IndexError):
        eps_chk = None
    bad = [n for n, v in (("DS7 Cartesian d", list(bl[0].values())), ("DS8 Cartesian d", list(bl[1].values())),
                          ("DS7 reduced matrix", red[0]), ("DS8 reduced matrix", red[1]),
                          ("DS4 dielectric tensor", eps_chk or [0.0]))
           if not np.all(np.isfinite(np.asarray(v, float)))]
    if bad:
        return {"label": label, "error": f"{abo}: non-finite values (NaN/Inf) in {', '.join(bad)}", "nonfinite": bad}
    g4r = [G4.parse_reduced(ds[n]) for n in (7, 8)]          # cross-check with g4_review.py's reader
    reader_agree = all(np.array_equal(red[i][0], g4r[i].real) and np.array_equal(red[i][1], g4r[i].imag)
                       for i in range(2))
    mask = allowed_mask(ops, AG)
    r = {"label": label, "job": job, "abo": abo, "abo_md5": md5(abo), "half_BZ_k": nk, "ibz_k_DS1": nibz,
         "ecut_Ha": ecut, "natom": natom, "nsym": nsym, "symrel_rows": [S.tolist() for S in syms],
         "R_rows_bohr_DS7": R.tolist(), "ucvol_bohr3": ucvol,
         "cartesian_ops": [np.round(O, 12).tolist() for O in ops], "cartesian_ops_diagonals": diags,
         "cartesian_ops_offdiag_max": offd, "cartesian_ops_orthogonality_maxdev": orth,
         "cartesian_ops_are_expected_point_group": diags == sorted(spec["cart_diag"]) and exp_dev <= 1e-9,
         "cartesian_ops_max_dev_from_diagonal_pm1": exp_dev,
         "allowed_elements": sorted(key(t) for t in IDX if mask[t]),
         "reduced_readers_agree_g4_review": reader_agree, "_ops": ops}
    routes = {}
    scale = None
    for route, b, (Er, Ei) in (("pead", bl[1], red[1]), ("full", bl[0], red[0])):   # PEAD first: its nlopt scale
        d = S1.tensor(b)
        P = AG.project(d, ops)
        big = float(np.abs(d).max())
        forb = np.where(mask, 0.0, d)
        ch = np.abs(P - d)
        rel_allowed = [float(ch[t] / abs(d[t])) for t in IDX if mask[t] and d[t] != 0.0]
        C = G4.to_cart(G4.permavg(Er), R)
        if scale is None:
            i = np.unravel_index(np.argmax(np.abs(d)), d.shape)
            scale = d[i] / C[i]
        inv = invariance(Er, syms, AG)
        routes[route] = {
            "largest_abs_pm_per_V": big,
            "printed_d_allowed": {c: float(d[ix(c)]) for c in spec["comps"]},
            "d_projected": {c: float(P[ix(c)]) for c in spec["comps"]},
            "forbidden_part_max_abs_pm_per_V": float(np.abs(d - P).max()),
            "forbidden_part_max_rel_to_largest": float(np.abs(d - P).max() / big),
            "forbidden_elements_max_rel_to_largest": float(np.abs(forb).max() / big),
            "forbidden_nonzero_pm_per_V": {key(t): float(d[t]) for t in IDX if not mask[t] and d[t] != 0.0},
            "projection_allowed_change_max_abs": float(max(ch[t] for t in IDX if mask[t])),
            "projection_allowed_change_max_rel_per_element": max(rel_allowed) if rel_allowed else 0.0,
            "projection_allowed_change_max_rel_to_largest_information": float(max(ch[t] for t in IDX if mask[t]) / big),
            "perm_spread_rel_information": perm_spread(d),
            "reduced_invariance_rel_per_symrel": inv, "reduced_invariance_rel_max": max(inv),
            "reduced_largest_abs_real": float(np.abs(Er).max()), "reduced_imag_max_abs": float(np.abs(Ei).max()),
            "reduced_to_cartesian_max_abs_err_pm_per_V": float(np.abs(scale * C - d).max()),
            "_d": d, "_P": P, "_block": b}
        f = os.path.join(rd, "ddb", f"anaddb_{label}_{route}.abo")
        if os.path.isfile(f):
            v = A.voigt(f)
            routes[route]["anaddb"] = {"file": f, "md5": md5(f),
                                       "max_abs_voigt_minus_cart": S1.voigt_vs_cart(v, b) if v else None}
    r["routes"] = routes
    r["nlopt_scale_from_pead"] = float(scale)
    try:
        eps = A.eps_block(abo)
    except (KeyError, ValueError, IndexError):     # incomplete DS4 block: G8/G9/R5/R6 then stay pending
        eps = None
    r["eps_inf_DS4"] = eps
    r["eps_inf_named"] = {n: eps[i][j] for n, (i, j) in EPSIDX.items()} if eps else None
    r["eps_inf_asymmetry_max"] = (max(abs(eps[i][j] - eps[j][i]) for i in range(3) for j in range(3)) if eps else None)
    nk_ds = {n: int(m) for n, m in re.findall(r"^\s+nkpt(\d)\s+(\d+)\s*$", txt, flags=re.M)}
    r["nkpt_by_dataset"] = nk_ds
    r["nkpt_ok"] = nk_ds.get("1") == nibz and all(nk_ds.get(str(n)) == nk for n in range(2, 9))
    r["etot_DS1_Ha"] = S1.last_etot(ds.get(1, ""))
    conv = RF.converged_lines(abo)
    c = conv["datasets"]
    g = lambda n: c.get(f"DS{n}", {"n_converged": 0, "tol": [], "nscf_residm_max": None})  # noqa: E731
    r["convergence"] = conv
    facts = S1.abo_facts(abo)
    r["abo_facts"] = facts
    r["convergence_ok"] = (g(1)["n_converged"] >= 1 and g(1)["tol"] == ["1.00E-18"]
                           and (g(2)["nscf_residm_max"] or 1.0) <= 1e-22
                           and g(3)["n_converged"] == 3 and g(3)["tol"] == ["1.00E-22"]
                           and g(4)["n_converged"] == 3 and g(4)["tol"] == ["1.00E-12"]
                           and g(5)["n_converged"] >= 1 and g(5)["tol"] == ["1.00E-22"]
                           and g(6)["n_converged"] >= 1 and g(6)["tol"] == ["1.00E-22"]
                           and conv["completed"] and facts["not_enough_scf_warnings"] == 0)
    r["ngfft_expected"] = nfft
    r["input_copies_md5"] = {os.path.relpath(p, rd): md5(p) for p in
                             [os.path.join(rd, "dfpt", f"{label}.abi")] +
                             [os.path.join(rd, "ddb", f"{p_}_{label}_{rt}.{e}") for p_, e in (("mrgddb", "in"),
                                                                                             ("anaddb", "abi"))
                              for rt in ("full", "pead")] if os.path.isfile(p)}
    tf, lf = os.path.join(rd, "dfpt", f"{label}.abi.time"), os.path.join(rd, "dfpt", f"{label}.abi.log")
    try:
        r["timing"] = M["RF"].RP.timing(tf, lf) if os.path.isfile(tf) and os.path.isfile(lf) else None
    except AttributeError:                          # .time not finished (job still running)
        r["timing"] = None
    r["memkill_files"] = sorted(glob.glob(os.path.join(rd, "dfpt", "*.memkill")) +
                                glob.glob(os.path.join(rd, "ddb", "*.memkill")))
    other = sorted(glob.glob(os.path.join(rd, "dfpt", f"{label}.abo?*")))
    r["other_abo_files_not_read"] = [os.path.basename(p) for p in other]
    return r


# --------------------------------------------------------------------------------------------------- queue logs
def job_logdir(qdirs, jid):
    for q in qdirs:
        d = os.path.join(q, jid, "logs")
        if os.path.isdir(d):
            return os.path.join(q, jid)
    return None


def seg_no(path):
    m = re.search(r"\.seg(\d+)\.log$", path)
    return int(m.group(1)) if m else -1


def queue_job(qdirs, jid):
    jd = job_logdir(qdirs, jid)
    if not jd:
        return None
    logs = sorted(glob.glob(os.path.join(jd, "logs", "*.log")), key=seg_no)
    res = {"dir": jd, "logs": [os.path.basename(p) for p in logs], "staged": [], "tree": [], "starts": [],
           "sigterm": [], "exit4": [], "gate": [], "wfk_md5": []}
    for p in logs:
        s = seg_no(p)
        for line in open(p, errors="replace"):
            t = line.strip()
            if t == "STAGED_MD5_OK":
                res["staged"].append(s)
            elif t == "IPA_TREE_OK":
                res["tree"].append(s)
            elif t == "WFK_MD5_WRITTEN":
                res["wfk_md5"].append(s)
            if re.search(r"^\S+ start (abinit|optic) ", t):
                res["starts"].append([s, t])
            if re.search(r"> MEMLIMIT_KB \d+: SIGTERM", t):
                res["sigterm"].append([os.path.basename(p), t])
            if re.search(r"^\[sulfa-runner\] \S+ exit code 4$", t):     # step1.sh / q3_seg.sh: 4 = memory stop
                res["exit4"].append([os.path.basename(p), t])
            if t.startswith('{"peak_kB"'):
                try:
                    res["gate"].append(json.loads(t))
                except ValueError:
                    res["gate"].append({"unparsed": t})
    st = os.path.join(jd, "status.json")
    if os.path.isfile(st):
        try:
            res["state"] = json.load(open(st)).get("state")
        except ValueError:
            res["state"] = "status.json unreadable"
    res["staged_before_every_start"] = (bool(res["staged"]) and
                                        all(any(s0 <= s for s0 in res["staged"]) for s, _ in res["starts"]))
    return res


# -------------------------------------------------------------------------------------------------------- IPA side
def step_segments(M, rd, stems, last_input=None):
    """All .abo* of one restartable step. The final segment is the output of the last 'start abinit INPUT' line in
    the job's queue log (runner segment order; ABINIT writes the newest output of an input to the bare INPUT.abo and
    moves an older one to .abo000N), else the newest file by mtime (as abinit_restart.py decides)."""
    files = sorted({p for st in stems for p in glob.glob(os.path.join(rd, st + ".abo*"))}, key=os.path.getmtime)
    if not files:
        return None
    by_log = None
    if last_input:
        cand = os.path.join(rd, last_input.rsplit(".", 1)[0] + ".abo")
        if cand in files:
            by_log = cand
            files = [p for p in files if p != cand] + [cand]
    S1, AR = M["S1"], M["AR"]
    segs = []
    for p in files:
        t = open(p, errors="replace").read()
        rm = re.findall(r"^convergence: \{[^}]*residm:\s*([-+0-9.Ee]+)", t, re.M)
        segs.append({"file": os.path.basename(p), "md5": md5(p),
                     "mtime_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(os.path.getmtime(p))),
                     "completed": "Calculation completed." in t,
                     "converged_scf": "=>converged." in t, "converged_nscf_rule": AR.nscf_converged(t),
                     "residm_last": float(rm[-1]) if rm else None,
                     "not_enough_warnings": len(re.findall(r"not enough (SCF cycles|non-SCF iterations)", t))})
    final = files[-1]
    newest = max(files, key=os.path.getmtime)
    inp = os.path.join(rd, os.path.basename(final).rsplit(".abo", 1)[0] + ".abi")
    fs = segs[-1]
    return {"segments": segs, "final": os.path.basename(final), "final_path": final,
            "final_from": "queue log (last start line)" if by_log else "mtime (no queue log start line)",
            "queue_log_last_input": last_input,
            "final_is_bare_abo": final.endswith(".abo"),
            "information_newest_by_mtime": os.path.basename(newest),
            "information_final_not_older_than_its_input": (os.path.getmtime(final) >= os.path.getmtime(inp)
                                                           if os.path.isfile(inp) else None),
            "done_abinit_restart_rule": fs["completed"] and (fs["converged_scf"] or fs["converged_nscf_rule"])}


def chitotre(path, comp):
    """static d (pm/V) = (2 chi(w1) - chi(2 w1))/2 from the first two rows, column 3; header component checked."""
    hdr_ok, rows = False, []
    for line in open(path):
        s = line.split()
        if not s:
            continue
        if s[0].startswith("#"):
            m = re.match(r"\s*#calculated the component:\s+(\d)\s+(\d)\s+(\d)\s*$", line)
            if m:
                hdr_ok = "".join(m.groups()) == comp
            continue
        rows.append([float(x) for x in s])
        if len(rows) == 2:
            break
    if len(rows) < 2 or any(len(x) != 3 for x in rows):     # truncated / foreign file: unreadable, never guessed
        return None
    (e1, _, c1), (e2, _, c2) = rows
    return (2.0 * c1 - c2) / 2.0, [e1, e2], hdr_ok


def linopt_w1(path):
    blocks = []
    cur, hdr = [], ""
    for line in open(path):
        s = line.strip()
        if not s:
            continue
        if s.startswith("#"):
            if cur:
                blocks.append((hdr, cur))
                cur = []
            hdr = s
            continue
        cur.append([float(x) for x in s.split()])
    if cur:
        blocks.append((hdr, cur))
    re_ = [b for h, b in blocks if "Re(eps(w))" in h]
    if not re_ or len(re_[0][0]) < 2:
        return None
    return float(re_[0][0][1]), float(re_[0][0][0])


def ipa_side(M, spec, rd, Q, h5ok=True):
    if not rd or not os.path.isdir(rd):
        return None
    S1 = M["S1"]
    r = {"dir": rd, "steps": {}, "facts": {}}
    for st, stems in spec["ipa_steps"].items():
        q = Q.get(spec["ipa_jobs"][st])
        last = None
        if q and q["starts"]:
            mm = re.search(r" start abinit (\S+) in ", q["starts"][-1][1])
            last = mm.group(1) if mm else None
        seg = step_segments(M, rd, stems, last)
        r["steps"][st] = seg
        if seg:
            r["facts"][st] = S1.abo_facts(seg["final_path"])
            r["facts"][st + "_all_segments"] = [S1.abo_facts(os.path.join(rd, s["file"])) for s in seg["segments"]]
    gs = r["steps"].get("gs")
    if gs:
        t = open(gs["final_path"], errors="replace").read()
        r["etot_gs_Ha"] = S1.last_etot(t)
        r["gs_converged_lines"] = re.findall(r"(vres2|max residual)\s*=\s*([0-9.E+-]+)\s*<\s*(tolvrs|tolwfr)", t)
    nscf = r["steps"].get("nscf")
    if nscf:
        t = open(nscf["final_path"], errors="replace").read()
        r["nscf_echo"] = {v: [int(x) for x in re.findall(rf"^\s+{v}\s+(\d+)\s*$", t, re.M)] for v in ("nband", "nbdbuf")}
        r["nscf_tolwfr_echo"] = [float(x) for x in re.findall(r"^\s+tolwfr\s+([-+0-9.Ee]+)\s*$", t, re.M)]
    a1 = r["steps"].get("a1")
    if a1:
        t = open(a1["final_path"], errors="replace").read()
        m = re.findall(r"^\s+nkpt:\s+(\d+)\s*$", t, re.M)
        r["a1_fullbz_nkpt"] = [int(x) for x in m]
    gsr = os.path.join(rd, "nscf_ibzo_GSR.nc")
    if os.path.isfile(gsr) and h5ok:
        try:
            import h5py
            with h5py.File(gsr, "r") as h:
                e = np.array(h["eigenvalues"])[0]
            n = spec["nocc"]
            r["gap_LDA_eV"] = {"fundamental": float((e[:, n].min() - e[:, n - 1].max()) * HA_EV),
                               "direct_min": float(((e[:, n] - e[:, n - 1]).min()) * HA_EV), "nkpt": int(e.shape[0]),
                               "mband": int(e.shape[1]), "VB_index_1based": n, "source": gsr, "md5": md5(gsr)}
        except Exception as ex:  # noqa: BLE001
            r["gap_LDA_eV"] = {"error": f"{ex.__class__.__name__}: {ex}"}
    ss = sorted(glob.glob(os.path.join(rd, "starspread*A1*.txt")))
    if ss:
        txt = open(ss[0]).read()
        m = re.search(r"nk (\d+), stars (\d+), .*\(bands <= (\d+)\)\s+([0-9.eE+-]+) Ha", txt)
        r["starspread"] = ({"file": ss[0], "md5": md5(ss[0]), "nk": int(m.group(1)), "stars": int(m.group(2)),
                            "bands": int(m.group(3)), "max_spread_Ha": float(m.group(4))} if m else
                           {"file": ss[0], "error": "line not recognised"})
    r["optic"] = {}
    for nbs, comps in spec["optic"].items():
        stem = f"optic_ipa_nbs{nbs}"
        # 1 Dec 2026 (lead): the s6 job ran the scissor 1.0E-10 Ha guarded copies optic_ipa_nbs<N>_g1e-10.in (owner's
        # NaN-guard rule of 26 Nov; DESIGN_Q3_SA_NO3.md, NaN-guard note), so its outputs carry the stem <...>_g1e-10.
        # Use that stem when its outputs exist; the guarded input in the run folder must equal its md5 pin and differ
        # from scissor 0 only by the guard value. Nothing else in the gates changes.
        guard = None
        if glob.glob(os.path.join(rd, stem + "_g1e-10_*.out")):
            stem += "_g1e-10"
            gin = os.path.join(rd, stem + ".in")
            pins = dict(l.split()[::-1] for l in open(os.path.join(
                M["repo"], f"{LF}/inputs_q3_SA_NO3/ipa/SA_NO3/03_abinit_optics/GUARD_1e-10_MD5SUMS.txt")) if l.strip())
            sc = re.findall(r"^\s*scissor\s*=\s*([0-9.eEdD+-]+)", open(gin).read(), re.M) if os.path.isfile(gin) else []
            guard = {"input": gin, "md5": md5(gin) if os.path.isfile(gin) else None,
                     "md5_pin": pins.get(os.path.basename(gin)), "scissor_Ha": sc}
            guard["ok"] = (guard["md5"] is not None and guard["md5"] == guard["md5_pin"]
                           and len(sc) == 1 and float(sc[0].replace("d", "e").replace("D", "e")) == 1.0e-10)
        files = glob.glob(os.path.join(rd, stem + "_*.out"))
        if not files:
            continue
        log = os.path.join(rd, stem + ".in.log")
        o = {"stem": stem, "guard": guard,
             "text_files": len(files), "expected_text_files": len(comps) * len(OPTIC_TYPES) + 6,
             "OPTIC_nc": os.path.isfile(os.path.join(rd, stem + "_OPTIC.nc")),
             "log_completed": os.path.isfile(log) and "overall_wall_time" in open(log, errors="replace").read()}
        dd, rows, hdr, src, miss, unread = {}, None, {}, {}, [], []
        for c in comps:
            p = os.path.join(rd, f"{stem}_{int(c[0]):04d}_{int(c[1]):04d}_{int(c[2]):04d}-ChiTotRe.out")
            if not os.path.isfile(p):
                miss.append(c)
                continue
            got = chitotre(p, c)
            if got is None:
                unread.append(c)
                continue
            dd[c], rows, hdr[c] = got
            src[c] = md5(p)
        nonfin = [c for c in dd if not math.isfinite(dd[c])]       # verifier 29 Nov: scissor-0 NaN ties (0 x Inf)
        o["missing_ChiTotRe"] = miss
        o["unreadable_ChiTotRe"] = unread
        o["nonfinite_ChiTotRe"] = nonfin
        o["header_component_matches_name"] = bool(hdr) and all(hdr.values())
        if not miss and not unread and not nonfin:
            s1, s1rows = S1.optic_static(rd, stem, comps)               # analyse_step1.py's reader, cross-check
            o["step1_reader_equal"] = s1 is not None and all(s1[c] == dd[c] for c in comps) and s1rows == rows
            o["d_static"] = dd
            o["row_energies_eV"] = rows
            o["ChiTotRe_md5"] = src
        elif dd:
            o["d_static_parsed_NOT_USED"] = dd
        eps, eps_bad = {}, []
        for n, (i, j) in EPSIDX.items():
            p = os.path.join(rd, f"{stem}_{i + 1:04d}_{j + 1:04d}-linopt.out")
            if os.path.isfile(p):
                got = linopt_w1(p)
                if got is None or not math.isfinite(got[0]):
                    eps_bad.append(n)
                    continue
                eps[n], e1 = got
                eps["_E_eV"] = e1
        o["eps_w1"] = eps
        o["linopt_unreadable_or_nonfinite"] = eps_bad
        o["complete"] = ((guard is None or guard["ok"]) and o["text_files"] == o["expected_text_files"] and o["log_completed"] and not miss
                         and not unread and not nonfin and not eps_bad and o["header_component_matches_name"]
                         and all(n in eps for n in ("xx", "yy", "zz")))
        r["optic"][nbs] = o
    mk = sorted(glob.glob(os.path.join(rd, "*.memkill")))
    r["memkill_files"] = mk
    r["timings"] = {}
    for p in sorted(glob.glob(os.path.join(rd, "*.time"))):
        t = open(p, errors="replace").read()
        m = re.search(r"summed_rss_peak_kB=(\d+)", t)
        w = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", t)
        x = re.search(r"Exit status: (\d+)", t)
        r["timings"][os.path.basename(p)] = {"summed_rss_peak_kB": int(m.group(1)) if m else None,
                                             "wall": w.group(1) if w else None,
                                             "exit_status": int(x.group(1)) if x else None}
    r["input_copies_md5"] = {f: md5(os.path.join(rd, f)) for f in spec["ipa_inputs"] if os.path.isfile(os.path.join(rd, f))}
    return r


def ipa_tensor(dd):
    d = np.zeros((3, 3, 3))
    for c, v in dd.items():
        i, j, k = ix(c)
        d[i, j, k] = d[i, k, j] = v
    return d


# ------------------------------------------------------------------------------------------------------- analysis
def selected(dd, comps, big=None):
    big = big if big is not None else max(abs(v) for v in dd.values())
    return [c for c in comps if abs(dd[c]) >= LIM["SEL"] * big]


def rlf_block(M, spec, dnum, dipa, Rt):
    OT = M["OT"]
    bn, bi = float(np.abs(dnum).max()), float(np.abs(dipa).max())
    per = {}
    for c in spec["comps"]:
        t = ix(c)
        per[c] = {"d_num": float(dnum[t]), "d_IPA": float(dipa[t]),
                  "R_LF": float(dnum[t] / dipa[t]) if dipa[t] != 0 else None,
                  "num_rel_to_num_largest": float(abs(dnum[t]) / bn), "ipa_rel_to_ipa_largest": float(abs(dipa[t]) / bi)}
    pD, pI = OT.powder(dnum)[0], OT.powder(dipa)[0]
    out = {"per_component": per, "dpar2_num": pD, "dpar2_IPA": pI, "R_LF_KP": float((pD / pI) ** 0.5),
           "intensity_ratio_KP": pD / pI}
    if Rt is not None:
        rot = lambda d: np.einsum("il,jm,kn,lmn->ijk", Rt, Rt, Rt, d)  # noqa: E731
        vD, vI = M["AG"].voigt(rot(dnum)), M["AG"].voigt(rot(dipa))
        out["R_LF_d36"] = vD["d36"] / vI["d36"]
        out["R_LF_d14"] = vD["d14"] / vI["d14"]
    return out


def conv_gate(a, b, comps, dlim, elim, eps_comps, label, sel=None):
    if not a["eps_inf_named"] or not b["eps_inf_named"]:
        return {"label": label, "pass": None, "status": "pending (DS4 dielectric block not parsed)"}
    da, db = a["routes"]["full"]["d_projected"], b["routes"]["full"]["d_projected"]
    sel_b = selected(db, comps)
    use = sel if sel is not None else sel_b
    dch = {c: rel(db[c], da[c]) for c in use}
    ech = {n: rel(b["eps_inf_named"][n], a["eps_inf_named"][n]) for n in eps_comps}
    out = {"label": label, "components": use, "components_selected_on_later_run": sel_b,
           "d_change_rel": dch, "eps_change_rel": ech, "limits": {"d": dlim, "eps": elim},
           "pass": all(abs(x) < dlim for x in dch.values()) and all(abs(x) < elim for x in ech.values())}
    if "xz" in eps_comps:
        ea = np.array(a["eps_inf_DS4"])
        out["information_xz_change_over_largest_principal_eps"] = ((b["eps_inf_named"]["xz"] - a["eps_inf_named"]["xz"])
                                                                   / float(np.linalg.eigvalsh((ea + ea.T) / 2).max()))
    return out


# --------------------------------------------------------------------------- G11 ruling G11-A (--g11-ruling only)
def frame_flip_set(comps, s):
    """The components whose sign the axis-sign change diag(s) flips (odd count of flipped indices); None: all."""
    return [c for c in comps if s is None or int(np.prod([s[i] for i in ix(c)])) < 0]


def alp_sign_check(repo):
    """DESIGN_Q3 G11's reference, the AlP optic/DFPT normalisation (optic R/DFPT = +1.155): d_optic / d_DFPT,full =
    chi_w0 / 2 / dfpt_full_d123 for every run, band sum and optic route in norm_summary.json (as its RESULT.md table)."""
    f = next(iter(RULING_DATA))
    S = json.load(open(os.path.join(repo, f)))
    rows = {f"{run} nband_sum {nb} {rt}": o[rt]["chi_w0"] / 2.0 / r["dfpt_full_d123"]
            for run, r in S.items() for nb, o in r["optic"].items()
            for rt in ("nlinopt_R", "nonlin2_R", "nonlin2_RAR") if rt in o}
    return {"file": f, "md5": md5(os.path.join(repo, f)), "ratio_optic_d_over_DFPT_full_d14": rows,
            "n_ratios": len(rows), "min_ratio": min(rows.values()), "max_ratio": max(rows.values()),
            "design_reference_k6_nbs38_nlinopt_R_over_DFPT": S["k6"]["optic"]["38"]["nlinopt_R"]["chi_w0"] / 2.0
            / S["k6"]["dfpt_full_d123"],
            "every_ratio_positive": bool(rows) and all(v > 0 for v in rows.values())}


def g11_convention_check(spec, G11, P, dpm, bD, d_ipa, op, repo):
    """The check G11 asks for when a sign flips, computed (not typed): (1) the flipped set against the sets a global
    sign/normalisation error and the frame freedoms of m would flip; (2) each flipped component's sign in every DFPT
    run and route and at every IPA nband_sum; (3) the AlP optic/DFPT sign. Clean only if all three hold."""
    comps, sel = spec["comps"], G11["selected_components"]
    sgn = lambda v: int(np.sign(v))  # noqa: E731
    obs = [c for c in sel if sgn(dpm[c]) != sgn(d_ipa[c])]
    obs_all = [c for c in comps if sgn(dpm[c]) != sgn(d_ipa[c])]
    pats = {}
    for name, s in FRAME_FLIPS:
        f = frame_flip_set(comps, s)
        pats[name] = {"axis_signs": list(s) if s else None, "flips_m_allowed": f,
                      "flips_in_G11_set": [c for c in f if c in sel],
                      "equals_observed_in_G11_set": [c for c in f if c in sel] == obs,
                      "equals_observed_over_all_m": f == obs_all}
    no_pattern = bool(obs) and not any(p["equals_observed_in_G11_set"] or p["equals_observed_over_all_m"]
                                       for p in pats.values())
    hi = spec["nbs"][0]
    bI = max(abs(d_ipa[c]) for c in comps)
    stab = {}
    for c in obs_all:
        dv, miss_d = {}, []
        for k, v in spec["dfpt"].items():
            if not P[k]:
                miss_d.append(v[1])
                continue
            dv[f"{v[1]} ({v[4]} Ha) full, projected"] = P[k]["routes"]["full"]["d_projected"][c]
            dv[f"{v[1]} ({v[4]} Ha) PEAD"] = P[k]["routes"]["pead"]["printed_d_allowed"][c]
        iv = {str(n): op[n]["d_static"][c] for n in spec["nbs"] if n in op and "d_static" in op[n]}
        miss_i = [str(n) for n in spec["nbs"] if str(n) not in iv]
        sd, si = {sgn(x) for x in dv.values()}, {sgn(x) for x in iv.values()}
        s_ = {"DFPT_pm_per_V": dv, "IPA_static_pm_per_V_by_nband_sum": iv,
              "DFPT_runs_missing": miss_d, "IPA_nband_sums_missing": miss_i,
              "DFPT_sign_same_in_every_run_and_route": sd == {sgn(dpm[c])} and 0 not in sd and not miss_d,
              "IPA_sign_same_at_every_nband_sum": si == {sgn(d_ipa[c])} and 0 not in si and not miss_i,
              "DFPT_max_rel_dev_from_main_full_(information)": max(abs(x / dpm[c] - 1.0) for x in dv.values()),
              f"IPA_max_rel_dev_from_nbs{hi}_(information)": max(abs(x / d_ipa[c] - 1.0) for x in iv.values()),
              "DFPT_main_rel_to_largest_DFPT_abs_d": abs(dpm[c]) / bD,
              f"IPA_nbs{hi}_rel_to_largest_IPA_abs_d_over_m": abs(d_ipa[c]) / bI}
        s_["stable"] = s_["DFPT_sign_same_in_every_run_and_route"] and s_["IPA_sign_same_at_every_nband_sum"]
        stab[c] = s_
    stable = bool(stab) and all(s_["stable"] for s_ in stab.values())
    alp = alp_sign_check(repo)
    runs_txt = ", ".join(f"{v[1]} ({v[4]} Ha)" for v in spec["dfpt"].values())
    return {
        "criterion": ("clean = (1) the observed flip set (G11's set, and over all m-allowed components) equals none "
                      "of the sets that a global sign/normalisation error, x -> -x, z -> -z or both would flip; (2) "
                      f"each flipped component keeps its sign in every DFPT run ({runs_txt}; full projected and PEAD) "
                      f"and at every IPA nband_sum ({', '.join(str(n) for n in spec['nbs'])}), none missing; (3) the "
                      "AlP optic/DFPT normalisation (G11's reference) is positive in every run, band sum and route"),
        "G11_set": sel, "observed_flips_in_G11_set": obs, "observed_flips_over_all_m": obs_all,
        "patterns": pats,
        "y_to_minus_y_flips_(the mirror itself)": frame_flip_set(comps, (1, -1, 1)),
        "observed_set_is_no_convention_pattern": no_pattern,
        "stability": stab, "flipped_components_stable": stable,
        "global_convention_AlP": alp,
        "clean": bool(no_pattern and stable and alp["every_ratio_positive"])}


def g11_ruling(spec, repo, rpath, G, P, m, d_ipa, op):
    out = {"ruling": "G11-A", "file": rpath, "md5": md5(os.path.join(repo, rpath)), "what": RULING_WHAT,
           "G11_pass_as_written": G["G11_sign"].get("pass")}
    if G["G11_sign"].get("pass") is not False:
        out.update({"applies": False, "status": "not applied: G11 does not fail (passes or is pending)"})
        return out
    chk = g11_convention_check(spec, G["G11_sign"], P, m["routes"]["full"]["d_projected"],
                               float(np.abs(m["routes"]["full"]["_P"]).max()), d_ipa, op, repo)
    out["convention_check"] = chk
    out["applies"] = chk["clean"]
    out["status"] = ("applied: G11 fails as written; convention check clean; R1/R2/R8 written with the flip stated "
                     "beside R_LF" if chk["clean"] else
                     "not applied: the convention check is not clean; R1/R2/R8 not written")
    out["notes"] = [
        "Stability is judged on the sign, the property G11 tests; the magnitude spreads over the runs are printed as "
        "information beside it.",
        "x -> -x and z -> -z together is the 2-fold rotation about y; with the mirror it gives inversion, so on the "
        "m-allowed components (an even number of y indices) it flips the same set as a global sign.",
        "(3) is the AlP reference that DESIGN_Q3 section 5 G11 names for the convention check; the ruling's record "
        "lists (1) and (2).",
        "The flip statement beside R_LF uses the numerator of record (full DFPT projected onto m) and the IPA tensor at "
        "the converged nband_sum, as R1."]
    return out


def flip_statement(rul, rec):
    out = []
    for c in rul["convention_check"]["observed_flips_over_all_m"]:
        pc = rec["per_component"][c]
        out.append({
            "component": c, "d_DFPT_pm_per_V": pc["d_num"], "d_IPA_pm_per_V": pc["d_IPA"],
            "sign_DFPT_IPA": [int(np.sign(pc["d_num"])), int(np.sign(pc["d_IPA"]))], "R_LF": pc["R_LF"],
            "DFPT_rel_to_largest_DFPT_abs_d": pc["num_rel_to_num_largest"],
            "IPA_rel_to_largest_IPA_abs_d": pc["ipa_rel_to_ipa_largest"],
            "statement": (f"d_{c} changes sign: DFPT {pc['d_num']:+.4f} pm/V, IPA {pc['d_IPA']:+.4f} pm/V (|d_DFPT| "
                          f"{100 * pc['num_rel_to_num_largest']:.1f} % of the largest DFPT |d|, |d_IPA| "
                          f"{100 * pc['ipa_rel_to_ipa_largest']:.1f} % of the largest IPA |d|), R_LF {pc['R_LF']:+.4f}; "
                          "G11 fails as written; convention check clean; treated as the local-field (DFPT) vs IPA "
                          "difference (ruling G11-A)")})
    return out


def analyse(spec_name, runs, ipa_dir, qdirs, repo, extra_refs=None, ruling=None):
    spec = SPECS[spec_name]
    refs = pinned(repo, CODE)
    refs.update(pinned(repo, DATA))
    if extra_refs:
        refs.update(pinned(repo, extra_refs))
    if ruling is not None:                          # --g11-ruling (1 Dec 2026): the ruling record and G11's AlP ref
        refs.update(pinned(repo, RULING_G11))
        refs.update(pinned(repo, RULING_DATA))
    M = modules(repo)
    M["repo"] = repo                                # 1 Dec 2026: for the guarded-optic md5 pins in ipa_side
    J = lambda r_: json.load(open(os.path.join(repo, r_)))  # noqa: E731
    G, Rp, notes = {}, {}, []

    # ---------------- parse
    P = {k: dfpt_point(M, spec, runs, k) for k in spec["dfpt"]}
    errs = {k: p["error"] for k, p in P.items() if p and "error" in p}
    nonfin = {k: p for k, p in P.items() if p and p.get("nonfinite")}     # finished output with NaN/Inf: a FAIL
    if errs:
        notes.append({"dfpt_parse_errors": errs})
        P = {k: (None if (p and "error" in p) else p) for k, p in P.items()}
    pts = [p for p in P.values() if p]
    m = P[spec["main"]]
    jobs = sorted({v[6] for v in spec["dfpt"].values()} | set(spec["ipa_jobs"].values()))
    Q = {j: queue_job(qdirs, j) for j in jobs}
    ipa = ipa_side(M, spec, ipa_dir, Q)

    # ---------------- G1 pseudopotentials
    chk_path, chk_line = spec["check_psp"]
    chk = open(os.path.join(repo, chk_path)).read().rstrip().splitlines()[-1]
    want = {f"{spec['psp_dir']}/{x}" for x in spec["psp_files"]}

    def g1(f):
        files = {"/".join(p.split("/")[-2:]) for p in f["psp_files"]}
        return (files == want and f["pspcod_pspxc"] == [("8", "-1012")] and f["nelect"] == [spec["nelect"]]
                and f["ixc"] == ["-1012"])
    abo_g1 = {os.path.relpath(p["abo"], runs): g1(p["abo_facts"]) for p in pts}
    if ipa:
        for st in spec["ipa_steps"]:
            for f in ipa["facts"].get(st + "_all_segments", []):
                abo_g1[os.path.relpath(f["abo"], runs) if f["abo"].startswith(runs) else f["abo"]] = g1(f)
    prog_jobs = {v[6] for k, v in spec["dfpt"].items() if P[k]}
    if ipa:
        for st in ("gs", "nscf", "a1"):
            if ipa["steps"].get(st):
                prog_jobs.add(spec["ipa_jobs"][st])
        if ipa["optic"]:
            prog_jobs.add(spec["ipa_jobs"]["optic"])
    staged = {j: (None if Q[j] is None else Q[j]["staged_before_every_start"]) for j in sorted(prog_jobs)}
    tree = {j: (None if Q[j] is None else bool(Q[j]["tree"]) and
                all(any(s0 <= s for s0 in Q[j]["tree"]) for s, _ in Q[j]["starts"]))
            for j in spec["tree_jobs"] if j in prog_jobs}
    g1_items = [chk == chk_line, all(abo_g1.values()) and bool(abo_g1)] + list(staged.values()) + list(tree.values())
    G["G1_pseudopotentials"] = {
        "check_file_last_line": chk, "every_abo_psp_pspxc_nelect_ixc": abo_g1,
        "staged_md5_ok_before_every_program_start": staged, "ipa_tree_ok": tree,
        "pass": (False if any(x is False for x in g1_items) else None if any(x is None for x in g1_items) else True)}

    # ---------------- G2 structure
    sc = J(spec["structure_check"])
    sg_ok = sc["spglib"]["number"] == spec["sg"] and sc["spglib"]["pointgroup"] == spec["pg"] and \
        sc["spglib"]["n_operations"] == spec["nsym"]
    inmd5 = md5sums(os.path.join(repo, spec["inputs_md5"]))
    ipamd5 = md5sums(os.path.join(repo, spec["ipa_inputs_md5"]))
    copies = {}
    for p in pts:
        for f, v in p["input_copies_md5"].items():
            copies[f"{p['label']}:{f}"] = v == inmd5.get(os.path.basename(f))
        copies[f"{p['label']}: dfpt/{p['label']}.abi present"] = f"dfpt/{p['label']}.abi" in p["input_copies_md5"]
    if ipa:
        for f, v in ipa["input_copies_md5"].items():
            copies[f"ipa:{f}"] = v == ipamd5.get(f)

    def g2(f, nds, ngfft):
        return (f["space_group_numbers"] == [spec["sg"]] and f["nsym"] == [spec["nsym"]]
                and f["n_space_group_lines"] >= nds and f["ngfft"] == [ngfft])
    abo_g2 = {p["label"]: g2(p["abo_facts"], 8, p["ngfft_expected"]) for p in pts}
    nk_ok = {p["label"]: p["nkpt_ok"] for p in pts}
    if ipa:
        for st in spec["ipa_steps"]:
            for f in ipa["facts"].get(st + "_all_segments", []):
                nk = sorted({int(x) for x in re.findall(r"^\s+nkpt\s+(\d+)\s*$", open(f["abo"], errors="replace").read(),
                                                        re.M)})
                abo_g2[f"ipa:{os.path.basename(f['abo'])}"] = g2(f, 1, spec["ipa_ngfft"])
                nk_ok[f"ipa:{os.path.basename(f['abo'])}"] = nk == [spec["ipa_nkpt"]]
    ops_ok = {p["label"]: p["cartesian_ops_are_expected_point_group"] for p in pts}
    G["G2_structure"] = {
        "generator_selftest": all(sc["selftest"].values()), "spglib": sc["spglib"], "spglib_ok": sg_ok,
        "input_copies_md5_eq_generated": copies,
        "every_abo_space_group_nsym_ngfft": abo_g2, "nkpt_per_dataset_ok": nk_ok,
        "abo_cartesian_ops_are_the_point_group_(information)": ops_ok,
        "a1_fullBZ_nkpt_(information)": (ipa or {}).get("a1_fullbz_nkpt"),
        "pass": (all(sc["selftest"].values()) and sg_ok and all(copies.values()) and all(abo_g2.values())
                 and all(nk_ok.values())) if pts or ipa else None}

    # ---------------- G3 convergence
    g3 = {p["label"]: p["convergence_ok"] for p in pts}
    g3_pending = []
    if ipa:
        s = ipa["steps"]
        if s.get("gs"):
            fs = s["gs"]["segments"][-1]
            g3["ipa_gs (final segment vres2 < 1e-18, completed)"] = (
                any(t == "tolvrs" and float(v) < LIM["G3_gs_vres2"] for _, v, t in ipa["gs_converged_lines"])
                and fs["completed"] and fs["not_enough_warnings"] == 0 and s["gs"]["final_is_bare_abo"])
        else:
            g3_pending.append("ipa_gs")
        if s.get("nscf"):
            fs = s["nscf"]["segments"][-1]
            e = ipa["nscf_echo"]
            nb_ok = bool(e["nband"]) and bool(e["nbdbuf"]) and e["nbdbuf"][-1] == spec["nbdbuf"] and \
                e["nband"][-1] - e["nbdbuf"][-1] == spec["nbs_conv"]
            g3[f"ipa_nscf (final segment residm <= 1e-20 over bands <= {spec['nbs_conv']}, abinit_restart DONE)"] = (
                fs["completed"] and fs["residm_last"] is not None and fs["residm_last"] <= LIM["G3_nscf_residm"]
                and fs["converged_nscf_rule"] and s["nscf"]["done_abinit_restart_rule"] and nb_ok
                and fs["not_enough_warnings"] == 0 and s["nscf"]["final_is_bare_abo"])
        else:
            g3_pending.append("ipa_nscf")
        if s.get("a1"):
            g3["ipa_a1 completed"] = s["a1"]["segments"][-1]["completed"]
        else:
            g3_pending.append("ipa_a1")
        for nbs in spec["nbs"]:
            if nbs in ipa["optic"]:
                g3[f"optic nbs{nbs} complete"] = ipa["optic"][nbs]["complete"]
            else:
                g3_pending.append(f"optic nbs{nbs}")
    else:
        g3_pending.append("IPA side")
    for k, p in nonfin.items():
        g3[f"{p['label']} (output values finite: {', '.join(p['nonfinite'])} non-finite)"] = False
    if ipa:
        for nbs, o in ipa["optic"].items():
            if o["nonfinite_ChiTotRe"] or o["linopt_unreadable_or_nonfinite"] or o["unreadable_ChiTotRe"]:
                notes.append({f"optic nbs{nbs} not usable": {k: o[k] for k in (
                    "nonfinite_ChiTotRe", "unreadable_ChiTotRe", "linopt_unreadable_or_nonfinite")}})
    g3_pending += [spec["dfpt"][k][1] for k in spec["dfpt"] if not P[k] and k not in nonfin]
    G["G3_convergence"] = {**g3, "pending": g3_pending,
                           "pass": False if not all(g3.values()) else (None if g3_pending else True)}

    # ---------------- G4' DFPT tensor
    g4 = {}
    for p in pts:
        f_, pe = p["routes"]["full"], p["routes"]["pead"]
        g4[p["label"]] = {
            "a_projection_allowed_change_max_rel_per_element": f_["projection_allowed_change_max_rel_per_element"],
            "a_projection_allowed_change_max_abs_pm_per_V": f_["projection_allowed_change_max_abs"],
            "a_projection_allowed_change_max_rel_to_largest_(information)":
                f_["projection_allowed_change_max_rel_to_largest_information"],
            "a_cartesian_ops": p["cartesian_ops_diagonals"], "a_ops_offdiag_max": p["cartesian_ops_offdiag_max"],
            "b_full_forbidden_rel_to_largest": f_["forbidden_part_max_rel_to_largest"],
            "b_full_forbidden_max_abs_pm_per_V": f_["forbidden_part_max_abs_pm_per_V"],
            "b_full_forbidden_elements": f_["forbidden_nonzero_pm_per_V"],
            "b_pead_forbidden_rel_to_largest": pe["forbidden_part_max_rel_to_largest"],
            "c_pead_reduced_invariance_rel_per_symrel": pe["reduced_invariance_rel_per_symrel"],
            "c_pead_reduced_invariance_rel_max": pe["reduced_invariance_rel_max"],
            "c_full_reduced_invariance_rel_max_(information)": f_["reduced_invariance_rel_max"],
            "d_anaddb_max_abs_voigt_minus_cart": {r_: p["routes"][r_].get("anaddb", {}).get("max_abs_voigt_minus_cart")
                                                  for r_ in ("full", "pead")},
            "perm_spread_rel_(dropped clause, information)": {r_: p["routes"][r_]["perm_spread_rel_information"]
                                                              for r_ in ("full", "pead")},
            "reduced_to_cartesian_max_abs_err_pm_per_V_(information)": {
                r_: p["routes"][r_]["reduced_to_cartesian_max_abs_err_pm_per_V"] for r_ in ("full", "pead")},
            "reduced_readers_agree_(information)": p["reduced_readers_agree_g4_review"]}
    if m:
        gm = g4[m["label"]]
        a_ok = (gm["a_projection_allowed_change_max_rel_per_element"] <= LIM["G4a_projection_rel"]
                and m["cartesian_ops_are_expected_point_group"])
        c_ok = gm["c_pead_reduced_invariance_rel_max"] <= LIM["G4c_pead_invariance_rel"]
        dd = gm["d_anaddb_max_abs_voigt_minus_cart"]
        no_an = [r_ for r_ in ("full", "pead") if "anaddb" not in m["routes"][r_]]   # not pulled: pending
        d_ok = None if no_an else all(v is not None and v <= LIM["G4d_half_ulp_pm_per_V"] for v in dd.values())
        g4p = {"a": a_ok, "c": c_ok, "d": d_ok,
               "pass": False if False in (a_ok, c_ok, d_ok) else (None if d_ok is None else True),
               **({"status": f"(d) pending: anaddb_{m['label']}_{{{','.join(no_an)}}}.abo not found"} if no_an else {})}
    elif spec["main"] in nonfin:
        g4p = {"pass": False, "status": f"main output has non-finite values: {nonfin[spec['main']]['error']}"}
    else:
        g4p = {"pass": None, "status": "pending (main)"}
    allr = {p["label"]: {"a": g4[p["label"]]["a_projection_allowed_change_max_rel_per_element"] <= LIM["G4a_projection_rel"],
                         "c": g4[p["label"]]["c_pead_reduced_invariance_rel_max"] <= LIM["G4c_pead_invariance_rel"],
                         "d": all(v is not None and v <= LIM["G4d_half_ulp_pm_per_V"]
                                  for v in g4[p["label"]]["d_anaddb_max_abs_voigt_minus_cart"].values())} for p in pts}
    G["G4p_dfpt_tensor"] = {**g4p, "gated_run": m["label"] if m else None, "per_run": g4,
                            "every_run_within_limits_(information)": allr,
                            "limits": {k: LIM[k] for k in ("G4a_projection_rel", "G4c_pead_invariance_rel",
                                                           "G4d_half_ulp_pm_per_V")},
                            "G4c_limit_status": "accepted by the owner 29 Nov", "G4c_note": G4C_NOTE,
                            "b_reported_not_gated": True, "permutation_clause": "dropped (DESIGN_Q3 section 5)"}

    # ---------------- G5 same density
    if ipa and m and ipa.get("etot_gs_Ha") is not None and m["etot_DS1_Ha"] is not None:
        dE = ipa["etot_gs_Ha"] - m["etot_DS1_Ha"]
        G["G5_same_density"] = {"E_ipa_gs_Ha": ipa["etot_gs_Ha"], "E_main_DS1_Ha": m["etot_DS1_Ha"], "diff_Ha": dE,
                                "gs_final_segment": ipa["steps"]["gs"]["final"], "limit_Ha": LIM["G5_Ha"],
                                "pass": abs(dE) <= LIM["G5_Ha"]}
    else:
        G["G5_same_density"] = {"pass": None, "status": "pending (needs main and the IPA GS)"}

    # ---------------- G6 star spread
    sp = ipa.get("starspread") if ipa else None
    if sp and "error" not in sp:
        G["G6_A1_star_spread"] = {**sp, "limit_Ha": LIM["G6_Ha"],
                                  "information_nk_is_full_BZ": sp["nk"] == spec["fullbz_nk"],
                                  "pass": sp["max_spread_Ha"] <= LIM["G6_Ha"] and sp["bands"] == spec["nbs_conv"]}
    else:
        G["G6_A1_star_spread"] = {"pass": None if not sp else False,
                                  "status": "pending (starspread_A1.txt from the ipa_check job)" if not sp else sp}

    # ---------------- G7 memory
    gq = Q.get(spec["gate_job"])
    gate = gq["gate"][-1] if gq and gq["gate"] else None
    memk = sorted(set(sum((p["memkill_files"] for p in pts), []) + ((ipa or {}).get("memkill_files") or [])))
    sig = [f"{j}: {a}: {b}" for j, q in Q.items() if q for a, b in q["sigterm"] + q["exit4"]]
    peaks = {p["label"]: (p["timing"] or {}).get("summed_rss_peak_kB") for p in pts}
    if ipa:
        peaks.update({f"ipa:{k}": v["summed_rss_peak_kB"] for k, v in ipa["timings"].items()})
    if gate is None:
        g7 = None if not memk and not sig else False
    else:
        g7 = bool(gate.get("pass")) and not memk and not sig
    G["G7_memory"] = {"dry_gate": gate, "dry_gate_job": spec["gate_job"], "memkill_files": memk, "sigterm_lines": sig,
                      "summed_rss_peak_kB_(information)": peaks, "pass": g7,
                      **({"status": "pending (queue log of the dry gate job)"} if g7 is None else {})}

    # ---------------- G8 k, G9 ecut
    ka, kb = (P[x] for x in spec["kpair"])
    ea, eb = (P[x] for x in spec["epair"])
    G["G8_k_convergence"] = (conv_gate(ka, kb, spec["comps"], LIM["G8_d"], LIM["G8_eps"], spec["eps_comps"],
                                       f"PLAN 6.3 threshold applied to {ka['label']} -> {kb['label']}; no denser mesh")
                             if ka and kb else {"pass": None, "status": "pending"})
    sel8 = G["G8_k_convergence"].get("components")
    G["G9_ecut"] = (conv_gate(ea, eb, spec["comps"], LIM["G9_d"], LIM["G9_eps"], spec["eps_comps"],
                              f"PLAN 6.3: 42 -> 48 Ha at {ea['label']} (component set of G8); a FAIL stops: the IPA side "
                              "would then need an ecut check (a new design)", sel=sel8)
                    if ea and eb else {"pass": None, "status": "pending"})

    # ---------------- G10 IPA bands (reported)
    op = ipa["optic"] if ipa else {}
    have = [n for n in spec["nbs"] if n in op and "d_static" in op[n]]
    hi, mid, lo = spec["nbs"]
    if len(have) == 3:
        big = {n: max(abs(op[n]["d_static"][c]) for c in spec["comps"]) for n in spec["nbs"]}
        arg = {n: max(spec["comps"], key=lambda c: abs(op[n]["d_static"][c])) for n in spec["nbs"]}
        ch = rel(big[hi], big[lo])
        G["G10_ipa_bands_reported"] = {"largest_static_abs_d": big, "largest_component": arg,
                                       f"change_{lo}_to_{hi}": ch, f"change_{mid}_to_{hi}": rel(big[hi], big[mid]),
                                       "limit": LIM["G10"], "within_limit": abs(ch) < LIM["G10"],
                                       "status": "within 5 %" if abs(ch) < LIM["G10"] else
                                       "outside 5 %: R_LF is reported with this band trend (no stop)"}
    else:
        G["G10_ipa_bands_reported"] = {"status": "pending"}

    # ---------------- G11 sign
    d_ipa = op[hi]["d_static"] if hi in op and "d_static" in op[hi] else None
    if d_ipa and m:
        dpm = m["routes"]["full"]["d_projected"]
        sel = selected(dpm, spec["comps"], float(np.abs(m["routes"]["full"]["_P"]).max()))
        sg = {c: [int(np.sign(dpm[c])), int(np.sign(d_ipa[c]))] for c in sel}
        either = {}
        bI = max(abs(d_ipa[c]) for c in spec["comps"])
        bD = float(np.abs(m["routes"]["full"]["_P"]).max())
        for c in spec["comps"]:
            if abs(dpm[c]) >= LIM["SEL"] * bD or abs(d_ipa[c]) >= LIM["SEL"] * bI:
                either[c] = {"sign_dfpt_ipa": [int(np.sign(dpm[c])), int(np.sign(d_ipa[c]))],
                             "same": bool(np.sign(dpm[c]) == np.sign(d_ipa[c])),
                             "dfpt_rel": abs(dpm[c]) / bD, "ipa_rel": abs(d_ipa[c]) / bI}
        G["G11_sign"] = {"selected_components": sel, "sign_dfpt_ipa": sg,
                         "pass": bool(sel) and all(a == b for a, b in sg.values()),
                         "information_either_tensor_10pct": either,
                         "information_flips_outside_G11": [c for c, v in either.items() if not v["same"] and c not in sel]}
    else:
        G["G11_sign"] = {"pass": None, "status": "pending"}
    RUL = g11_ruling(spec, repo, ruling, G, P, m, d_ipa, op) if ruling is not None else None
    ruled = bool(RUL and RUL["applies"])
    if RUL is not None:
        G["G11_sign"]["ruling_G11_A"] = {"applies": RUL["applies"], "status": RUL["status"],
                                         "convention_check_clean": (RUL.get("convention_check") or {}).get("clean"),
                                         "record": "top-level key g11_ruling"}

    # ---------------- reported items
    Rt = None
    if spec["tetragonal_R"]:
        Rt = np.array(J(spec["tetragonal_R"])["frame"]["rotation_to_reference_frame"]["R"])
    lfj = J(spec["lf_json"])
    case = {c["case"]: c for c in lfj["cases"]}
    kdp_mm2 = J(f"{LF}/RESULT_step1_KDPa_mm2.json")
    RL = {}
    if m and op:
        for nbs in spec["nbs"]:
            if nbs in op and "d_static" in op[nbs]:
                dI = ipa_tensor(op[nbs]["d_static"])
                RL[nbs] = {"full_projected": rlf_block(M, spec, m["routes"]["full"]["_P"], dI, Rt),
                           "full_unprojected": rlf_block(M, spec, m["routes"]["full"]["_d"], dI, Rt),
                           "pead": rlf_block(M, spec, m["routes"]["pead"]["_d"], dI, Rt),
                           "full_projected_vs_IPA_projected_(information)": rlf_block(
                               M, spec, m["routes"]["full"]["_P"], M["AG"].project(dI, m["_ops"]), Rt)}
    g11 = G["G11_sign"]["pass"]
    if RL and hi in RL and (g11 or ruled):          # ruled: G11 fails as written, ruling G11-A applies (check clean)
        rec = RL[hi]["full_projected"]
        sel = G["G11_sign"]["selected_components"]
        Rp["R1_R_LF_per_component"] = {
            "frame": spec["frame"], "nband_sum": hi, "numerator": f"full DFPT (DS7) {m['label']}, projected onto "
            f"{spec['pg']}", "selected_components_>=10pct_of_largest_DFPT": sel,
            "R_LF": {c: rec["per_component"][c]["R_LF"] for c in sel},
            "all_components": rec["per_component"],
            "R_LF_PEAD_numerator": {c: RL[hi]["pead"]["per_component"][c]["R_LF"] for c in sel},
            "band_trend_per_component": {c: {str(n): RL[n]["full_projected"]["per_component"][c]["R_LF"]
                                             for n in spec["nbs"] if n in RL} for c in spec["comps"]}}
        dpm = m["routes"]["full"]["d_projected"]
        bD = max(abs(v) for v in dpm.values())
        tied = [c for c in spec["comps"] if abs(abs(dpm[c]) - bD) <= 1e-9 * bD]
        cmax = max(tied, key=lambda c: abs(d_ipa[c]))
        Rp["R2_powder_and_max_component"] = {
            "R_LF_KP": rec["R_LF_KP"], "dpar2_DFPT": rec["dpar2_num"], "dpar2_IPA": rec["dpar2_IPA"],
            "intensity_ratio": rec["intensity_ratio_KP"], "source": "scripts/optics_tools.powder (1196a3fe)",
            "max_abs_d_DFPT_component": cmax, "max_abs_d_DFPT_tied_components_(Kleinman)": tied,
            "R_LF_max_component": rec["per_component"][cmax]["R_LF"],
            "R_LF_tied_components": {c: rec["per_component"][c]["R_LF"] for c in tied},
            "band_trend_R_LF_KP": {str(n): RL[n]["full_projected"]["R_LF_KP"] for n in spec["nbs"] if n in RL},
            "R_LF_KP_PEAD_numerator": RL[hi]["pead"]["R_LF_KP"],
            "R_LF_KP_unprojected_numerator_(information)": RL[hi]["full_unprojected"]["R_LF_KP"],
            "R_LF_KP_with_IPA_projected_(information)": RL[hi]["full_projected_vs_IPA_projected_(information)"]["R_LF_KP"],
            **({"R_LF_d36": rec["R_LF_d36"], "R_LF_d14": rec["R_LF_d14"]} if Rt is not None else {})}
        if ruled:
            flips = flip_statement(RUL, rec)
            Rp["R1_R_LF_per_component"][FLIPKEY] = flips
            Rp["R2_powder_and_max_component"][FLIPKEY] = flips
    elif g11 is False:
        Rp["R1_R2_R8"] = "NOT WRITTEN: sign flip (G11); convention check against the AlP normalisation first"
        if RUL is not None:
            Rp["R1_R2_R8"] += f"; ruling G11-A {RUL['status']}"
    if d_ipa:
        Rp["R3_IPA_Kleinman_static"] = {str(n): {lab: op[n]["d_static"][a] / op[n]["d_static"][b]
                                                 for lab, a, b in spec["kleinman"]}
                                        for n in spec["nbs"] if n in op and "d_static" in op[n]}
        forb = [c for c in ALL18 if c not in spec["comps"] and c not in ("131", "232")]
        bI = max(abs(d_ipa[c]) for c in spec["comps"])
        Rp["R3b_IPA_forbidden_max_rel"] = {"nband_sum": hi, "components": forb,
                                           "max_abs_over_largest_allowed": max(abs(d_ipa[c]) for c in forb if c in d_ipa) / bI
                                           if any(c in d_ipa for c in forb) else None}
        Rp["IPA_row_energies_eV"] = op[hi]["row_energies_eV"]
    r4 = {}
    for k in spec["r4"]:
        if P[k]:
            f_, pe = P[k]["routes"]["full"]["d_projected"], P[k]["routes"]["pead"]["printed_d_allowed"]
            r4[P[k]["label"]] = {"full_projected": f_, "pead": pe,
                                 "full_minus_pead_rel": {c: rel(f_[c], pe[c]) for c in spec["comps"] if pe[c] != 0}}
    ks = [P[k]["label"] for k in spec["r4"] if P[k]]
    for a_, b_ in zip(ks, ks[1:]):
        r4[f"pead_change_{a_}_to_{b_}"] = {c: rel(r4[b_]["pead"][c], r4[a_]["pead"][c]) for c in spec["comps"]
                                           if r4[a_]["pead"][c] != 0}
    Rp["R4_full_minus_PEAD_and_k_trend"] = r4
    pbe = case["sciss0"]["dfpt"]["eps_cart"]
    if m and m["eps_inf_named"]:
        Rp["R5_LDA_eps_inf_and_gap"] = {
            "eps_LDA_DS4": {n: m["eps_inf_named"][n] for n in spec["eps_comps"]},
            "eps_PBE_sciss0": {n: pbe[n] for n in spec["eps_comps"]},
            "LDA_minus_PBE_rel": {n: rel(m["eps_inf_named"][n], pbe[n]) for n in spec["eps_comps"] if pbe[n] != 0},
            "eps_PBE_source": f"{spec['lf_json']} cases.sciss0.dfpt.eps_cart",
            "gap_LDA_eV": (ipa or {}).get("gap_LDA_eV", "pending"),
            "gap_PBE_eV": {lab: J(f_)[k_] for f_, k_, lab in spec["gap_pbe"]}}
    r1 = lambda cs: {n: (cs["ipa"]["eps_cart"][n] - 1) / (cs["dfpt"]["eps_cart"][n] - 1) for n in ("xx", "yy", "zz")}  # noqa: E731
    r1pbe, r1hse = r1(case["sciss0"]), r1(case["hse"])
    if m and m["eps_inf_named"] and hi in op and all(n in op[hi]["eps_w1"] for n in ("xx", "yy", "zz")):
        e_i = op[hi]["eps_w1"]
        r1lda = {n: (e_i[n] - 1) / (m["eps_inf_named"][n] - 1) for n in ("xx", "yy", "zz")}
        Rp["R6_R1_LDA_vs_PBE"] = {"R1_LDA": r1lda, "R1_PBE_sciss0": r1pbe,
                                  "eps_IPA_LDA_w1": {n: e_i[n] for n in e_i if not n.startswith("_")},
                                  "E_w1_eV": e_i.get("_E_eV"),
                                  "diff_rel": {n: rel(r1lda[n], r1pbe[n]) for n in r1lda},
                                  "over_3pct": [n for n in r1lda if abs(rel(r1lda[n], r1pbe[n])) > LIM["R6"]],
                                  "statement": ("difference > 3 % in " + ", ".join(n for n in r1lda if abs(rel(r1lda[n], r1pbe[n])) > LIM["R6"])
                                                + ": stated as a limit on the LDA -> PBE transfer")
                                  if any(abs(rel(r1lda[n], r1pbe[n])) > LIM["R6"] for n in r1lda) else
                                  "every difference <= 3 %: no LDA -> PBE transfer limit is stated"}
    kcase = {c["case"]: c for c in J("results/stage5/KDP_a_Fdd2/s5_nc/eps_inf_lf_vs_ipa.json")["cases"]}
    k1p, k1h = r1(kcase["sciss0"]), r1(kcase["hse"])
    Rp["R7_gap_evidence_linear"] = {
        "statement": "The third-order DFPT term carries no scissor in ABINIT (DESIGN.md 1), so R_LF is measured at the "
                     "LDA gap on both sides. Linear evidence only: R1_PBE = (eps_IPA(w1) - 1)/(eps_DFPT - 1) at the NC "
                     "HSE scissor against scissor 0; the salt's scissor-0 R_LF carries the difference of the two "
                     "changes as an indicative bound on T.",
        "this_system": {"R1_PBE_sciss0": r1pbe, "R1_PBE_hse": r1hse, "change_rel": {n: rel(r1hse[n], r1pbe[n]) for n in r1pbe},
                        "scissor_hse_Ha": case["hse"]["scissor_Ha"], "source": spec["lf_json"]},
        "KDP_a": {"R1_PBE_sciss0": k1p, "R1_PBE_hse": k1h, "change_rel": {n: rel(k1h[n], k1p[n]) for n in k1p},
                  "source": "results/stage5/KDP_a_Fdd2/s5_nc/eps_inf_lf_vs_ipa.json"},
        "indicative_bound_on_T_rel": {n: rel(r1hse[n], r1pbe[n]) - rel(k1h[n], k1p[n]) for n in r1pbe}}
    if "R2_powder_and_max_component" in Rp:
        kref = kdp_mm2["R_LF"]
        T = Rp["R2_powder_and_max_component"]["R_LF_KP"] / kref["440"]["full_mm2_projected"]["R_LF_KP"]
        tm = {f"{n}/{spec['kdp_nbs'][n]}": {"SA": RL[n]["full_projected"]["R_LF_KP"],
                                            "KDP_a": kref[spec["kdp_nbs"][n]]["full_mm2_projected"]["R_LF_KP"],
                                            "T": RL[n]["full_projected"]["R_LF_KP"] /
                                            kref[spec["kdp_nbs"][n]]["full_mm2_projected"]["R_LF_KP"]}
              for n in spec["nbs"] if n in RL}
        tp = RL[hi]["pead"]["R_LF_KP"] / kref["440"]["pead"]["R_LF_KP"]
        tmax = Rp["R2_powder_and_max_component"]["R_LF_max_component"] / kdp_mm2["R_LF_of_record"]["R_LF_d36"]
        Rp["R8_section_6_5_test"] = {
            "T_KP": T, "T_KP_squared_powder_intensity_factor": T * T, "abs_T_minus_1": abs(T - 1),
            "threshold": LIM["T"],
            "statement": ("T is not finite: no statement" if not math.isfinite(T) else
                          "|T - 1| > 0.20: ratios to KDP do not cancel local fields (static, LDA)"
                          if abs(T - 1) > LIM["T"] else "|T - 1| <= 0.20: the section 6.5 statement is not made"),
            "numerator": f"R_LF,KP({hi}) of this system, full DFPT projected onto {spec['pg']}",
            "denominator": {"R_LF_KP_KDP_a_nbs440": kref["440"]["full_mm2_projected"]["R_LF_KP"],
                            "source": f"{LF}/RESULT_step1_KDPa_mm2.json (fb2ee3c1) R_LF.440.full_mm2_projected"},
            "T_matched_band_fractions": tm,
            "T_PEAD_both": {"T": tp, "SA_PEAD_KP": RL[hi]["pead"]["R_LF_KP"], "KDP_a_PEAD_KP": kref["440"]["pead"]["R_LF_KP"]},
            "T_max": {"T": tmax, "component": Rp["R2_powder_and_max_component"]["max_abs_d_DFPT_component"],
                      "R_LF_component": Rp["R2_powder_and_max_component"]["R_LF_max_component"],
                      "KDP_a_R_LF_d36": kdp_mm2["R_LF_of_record"]["R_LF_d36"],
                      "T_for_each_tied_component": {c: v / kdp_mm2["R_LF_of_record"]["R_LF_d36"] for c, v in
                                                    Rp["R2_powder_and_max_component"]["R_LF_tied_components"].items()}},
            "beside_it": {"G10": G["G10_ipa_bands_reported"].get("status"),
                          "R7_indicative_bound_on_T_rel": Rp["R7_gap_evidence_linear"]["indicative_bound_on_T_rel"]},
            "note": "T is a d (amplitude) ratio; T^2 is the factor on the powder intensity ratio. Diagnostic only "
                    "(DESIGN section 8 A (i)): no go/no-go number changes."}
        if ruled:
            Rp["R8_section_6_5_test"][FLIPKEY] = Rp["R2_powder_and_max_component"][FLIPKEY]

    # ---------------- verdict
    gates = {k: v.get("pass") for k, v in G.items() if k != "G10_ipa_bands_reported"}
    if any(v is False for v in gates.values()):
        verdict = "FAIL: " + ", ".join(k for k, v in gates.items() if v is False)
        if gates.get("G9_ecut") is False:
            verdict += " (G9: stop; the IPA side would need an ecut check, a new design)"
        if gates.get("G11_sign") is False and ruled:
            fl = ", ".join(f"d_{c}" for c in RUL["convention_check"]["observed_flips_in_G11_set"])
            verdict += (f" (G11 fails as written; ruling G11-A, {RUL['file']} md5 {RUL['md5'][:8]}: convention check "
                        f"clean (computed here, g11_ruling), the {fl} sign flip is treated as physical and stated beside "
                        "R_LF; R1/R2/R8 written)")
        elif gates.get("G11_sign") is False and RUL is not None:
            verdict += (" (G11 fails as written; ruling G11-A not applied: convention check not clean; R1/R2/R8 not "
                        "written)")
        elif gates.get("G11_sign") is False:
            verdict += " (G11: stop for a convention check; R1/R2/R8 not written)"
    elif any(v is None for v in gates.values()):
        verdict = "INCOMPLETE: pending " + ", ".join(k for k, v in gates.items() if v is None)
    else:
        verdict = (f"PASS (G1-G3, G4'(a,c,d), G5-G9, G11; G4'(b) and G10 reported; G4'(c) limit 1e-6 accepted by "
                   "the owner 29 Nov)")
    if RUL is not None:
        others = {k: v for k, v in gates.items() if k != "G11_sign"}
        if RUL["G11_pass_as_written"] is not False:
            RUL["verdict_under_ruling"] = ("ruling not needed: G11 " + ("passes" if RUL["G11_pass_as_written"] else
                                                                       "is pending") + "; the verdict as written stands")
        elif ruled and all(v is True for v in others.values()):
            fl = ", ".join(f"d_{c}" for c in RUL["convention_check"]["observed_flips_in_G11_set"])
            RUL["verdict_under_ruling"] = (
                "PASS under ruling G11-A: G1-G3, G4'(a,c,d), G5-G9 pass; G11 fails as written (" + fl + " sign flip), "
                "convention check clean, the flip is stated beside R_LF; G4'(b) and G10 reported; R1/R2/R8 are "
                "information rows")
        else:
            RUL["verdict_under_ruling"] = (
                "NOT PASS under ruling G11-A: " + "; ".join(
                    ([] if ruled else [f"ruling {RUL['status']}"])
                    + [f"{k} {'FAIL' if v is False else 'pending'}" for k, v in others.items() if v is not True]))
    if "R8_section_6_5_test" in Rp:     # DESIGN_Q3 section 5 Pass line: R_LF and T go on only after a PASS
        Rp["R8_section_6_5_test"]["usable_only_after_verdict_PASS"] = verdict.startswith("PASS")
        if RUL is not None:             # ruling G11-A: usable as an information row after the independent verifier
            Rp["R8_section_6_5_test"]["usable_under_ruling_G11_A"] = RUL["verdict_under_ruling"].startswith("PASS")
    for p in pts:
        p.pop("_ops", None)
        for r_ in p["routes"].values():  # noqa: B007
            for x in ("_d", "_P", "_block"):
                r_.pop(x, None)
    doc = {"what": spec["what"], "frame": spec["frame"], "verdict": verdict, "gates_pass": gates, "gates": G,
           "reported": Rp, "R_LF_blocks": RL, "dfpt_points": P, "ipa": ipa, "queue": Q, "limits": LIM,
           "G4c_note": G4C_NOTE, "notes": notes,
           "ambiguities_resolved_here": AMBIGUITIES, "refs_md5": refs, "script_md5": md5(os.path.abspath(__file__)),
           "inputs": {"runs": runs, "ipa_dir": ipa_dir, "queue_dirs": qdirs}}
    if RUL is not None:
        doc["g11_ruling"] = RUL
    return clean(doc)


AMBIGUITIES = [
    "G4'(a) is applied as a gate (the design says the projection 'must' change no allowed element by > 1e-12), "
    "although the Pass line names G4'(c, d) only; 'relative' is taken per element (|change| / |element|).",
    "G4'(c) and (d) gate main (5x5x4), as step 1 gated G4 on its main run; every other run is reported with an "
    "all-runs flag.",
    "G8/G9: the 0.5 % on eps xz is relative to xz itself, as written; the change over the largest principal eps is "
    "printed beside it (DESIGN_Q3 section 7 item 3, verifier note: basis to be stated by Anantha).",
    "G9 'same component set': G8's set (>= 10 % of main's largest projected |d|); the set selected on ec48 is "
    "printed beside it.",
    "R2/R8 'max-|d| component': the m component with the largest |d_DFPT| (main, projected); Kleinman-tied members "
    "(e.g. 113 = 311) are all listed with their T, the one with the larger |d_IPA| is the headline.",
    "IPA tensor at nband_sum 924 is used as read (18 components), as step 1; its m-forbidden part is R3b, and R_LF,KP "
    "with the IPA tensor projected onto m is printed as information.",
    "Queue logs: the pull layout is not fixed by the design; --queue points at a copy of the runner queue.",
    "G1 'STAGED_MD5_OK in every job log': at least one per job and none of its program starts before it (segment "
    "order); every .abo includes every restart segment.",
    "R5 PBE gap: scissor_nc.json gap_abinit_kopt_eV (NC chain) with scissor.json's value beside it.",
    "T_max compares one calculation-frame component of the salt with KDP_a's tetragonal d36; the same rule applied "
    "to KDP_a itself (its max-|d| Fdd2 component) gives 1.44 (311) / 1.51 (113), not 1, so T_max depends on the "
    "frame and component choice: information only beside T_KP.",
    "G3 'final segment': the output of the last 'start abinit' input in the job's queue log (mtime only as a "
    "fallback); it must be a bare .abo, and the NSCF echo must give nband - nbdbuf = 924 ('over bands <= 924').",
    "G6 gates the spread and the band count, as designed; the EVK k count (100 = full BZ) is information.",
    "Verifier 29 Nov: a NaN/Inf in a finished output (DFPT Cartesian d, reduced matrix or DS4 eps; optic ChiTotRe "
    "static d or linopt eps(w1); scissor-0 optic can give NaN from eigenvalue ties) is a G3 failure of that run "
    "(not a valid completion) and, for main, a G4' failure; such numbers are never used. A truncated ChiTotRe/linopt "
    "file, or a ChiTotRe header naming another component, makes that optic run incomplete (G3).",
    "Verifier 29 Nov: a missing anaddb .abo of main (not pulled) leaves G4'(d) pending (INCOMPLETE), not FAIL; an "
    "anaddb .abo without the Voigt block still fails (d). G11 needs at least one selected component.",
    "Verifier 29 Nov: G4'(a) per-element: an m-allowed element < ~1e-4 of the largest |d| could fail it on the "
    "~4e-17 rounding of the printed rprimd alone; the change over the largest |d| is printed beside it.",
]


# --------------------------------------------------------------------------------------------- KDP_a self-test
def selftest_kdpa(step1_runs, ipa_run, out, repo, extra_q=()):
    q = [os.path.join(step1_runs, j, "_queue") for j in ("dry", "main", "ec48")] + \
        [os.path.join(os.path.dirname(os.path.abspath(ipa_run)), "_queue")] + list(extra_q)
    doc = analyse("KDP_a", step1_runs, ipa_run, q, repo, DATA_KDPA)
    J = lambda r_: json.load(open(os.path.join(repo, r_)))  # noqa: E731
    mm2 = J(f"{LF}/RESULT_step1_KDPa_mm2.json")
    s1 = J(f"{LF}/RESULT_step1_KDPa.json")
    gv = J(f"{LF}/G4_review_20261124/g4_verify_numbers.json")
    ok = {}
    close = lambda a, b, t=1e-12: a is not None and b is not None and abs(a - b) <= t * max(1.0, abs(b))  # noqa: E731
    P = doc["dfpt_points"]
    for k in SPECS["KDP_a"]["dfpt"]:
        p, ref = P[k], mm2["dfpt_projection"][k]
        for r_ in ("full", "pead"):
            ok[f"{k} {r_}: projected allowed d = mm2.json"] = all(
                close(p["routes"][r_]["d_projected"][c], ref[r_]["d_mm2_projected"][c], 1e-14) for c in MM2_5)
            ok[f"{k} {r_}: forbidden rel = mm2.json"] = close(p["routes"][r_]["forbidden_part_max_rel_to_largest"],
                                                              ref[r_]["forbidden_part_max_rel_to_largest"])
            ok[f"{k} {r_}: anaddb Voigt-Cartesian = step1.json"] = close(
                p["routes"][r_]["anaddb"]["max_abs_voigt_minus_cart"],
                s1["dfpt_points"][k]["anaddb"][r_]["max_abs_voigt_minus_cart"], 0)
            want = gv["runs"][k][r_]["reduced_invariance_rel_dev_per_op"]["M"]
            ok[f"{k} {r_}: reduced invariance per symrel = g4_verify (independent reader)"] = all(
                close(a, b, 1e-9) for a, b in zip(p["routes"][r_]["reduced_invariance_rel_per_symrel"], want))
        ok[f"{k}: eps_inf DS4, etot DS1, convergence_ok, nkpt_ok = step1.json"] = (
            [p["eps_inf_DS4"][i][i] for i in range(3)] == s1["dfpt_points"][k]["eps_inf_DS4"]
            and p["etot_DS1_Ha"] == s1["dfpt_points"][k]["etot_DS1_Ha"]
            and p["convergence_ok"] == s1["dfpt_points"][k]["convergence_ok"] is True
            and p["nkpt_ok"] == s1["dfpt_points"][k]["nkpt_ok"] is True)
        ok[f"{k}: ops = mm2 diag(+-1,+-1,1)"] = p["cartesian_ops_are_expected_point_group"]
        ok[f"{k}: reduced readers agree (own vs g4_review)"] = p["reduced_readers_agree_g4_review"]
    RL = doc["R_LF_blocks"]
    for n in ("440", "330", "220"):
        for mine, theirs in (("full_projected", "full_mm2_projected"), ("full_unprojected", "full_unprojected"),
                             ("pead", "pead")):
            a, b = RL[n][mine], mm2["R_LF"][n][theirs]
            ok[f"R_LF {n} {mine}: per-component, d36, d14, KP, dpar2 = mm2.json"] = (
                all(close(a["per_component"][c]["R_LF"], b["per_component_Fdd2"][c]["R_LF"]) for c in MM2_5)
                and close(a["R_LF_d36"], b["R_LF_d36"]) and close(a["R_LF_d14"], b["R_LF_d14"])
                and close(a["R_LF_KP"], b["R_LF_KP"]) and close(a["dpar2_num"], b["dpar2_num"])
                and close(a["dpar2_IPA"], b["dpar2_IPA"]))
        ok[f"IPA static d nbs{n} = mm2.json ipa_reparse (exact)"] = all(
            doc["ipa"]["optic"][n]["d_static"][c] == mm2["ipa_reparse"][n]["d_static_pm_per_V"][c]
            for c in mm2["ipa_reparse"][n]["d_static_pm_per_V"])
        ok[f"IPA nbs{n}: own ChiTotRe reader = analyse_step1 reader; headers match names"] = (
            doc["ipa"]["optic"][n]["step1_reader_equal"] and doc["ipa"]["optic"][n]["header_component_matches_name"])
    rr = mm2["R_LF_of_record"]
    R2 = doc["reported"]["R2_powder_and_max_component"]
    ok["R_LF of record: KP 0.69994, d36, d14 = mm2.json"] = (close(R2["R_LF_KP"], rr["R_LF_KP"])
                                                             and close(R2["R_LF_d36"], rr["R_LF_d36"])
                                                             and close(R2["R_LF_d14"], rr["R_LF_d14"]))
    ok["R1 selected components and R_LF = mm2.json"] = (
        doc["reported"]["R1_R_LF_per_component"]["selected_components_>=10pct_of_largest_DFPT"] == rr["selected_components_G11"]
        and all(close(doc["reported"]["R1_R_LF_per_component"]["R_LF"][c], rr["R_LF_Fdd2"][c]) for c in rr["R_LF_Fdd2"]))
    R8 = doc["reported"]["R8_section_6_5_test"]
    ok["R8 machinery on KDP_a itself: T_KP = T_PEAD = 1, T at 440/330/220 = 1"] = (
        close(R8["T_KP"], 1.0) and close(R8["T_PEAD_both"]["T"], 1.0)
        and all(close(v["T"], 1.0) for v in R8["T_matched_band_fractions"].values()))
    G, sG = doc["gates"], s1["gates"]
    ok["G1, G2, G3, G5, G6, G7, G11 pass as in step 1"] = all(
        doc["gates_pass"][g] is True and sG[g2]["pass"] is True for g, g2 in
        (("G1_pseudopotentials", "G1_pseudopotentials"), ("G2_structure", "G2_structure"),
         ("G3_convergence", "G3_convergence"), ("G5_same_density", "G5_same_density"),
         ("G6_A1_star_spread", "G6_A1_star_spread"), ("G7_memory", "G7_memory"), ("G11_sign", "G11_sign")))
    ok["G4' on KDP_a: (a) PASS, (c) PEAD invariance <= 3.5e-10, (d) PASS"] = (
        G["G4p_dfpt_tensor"]["pass"] is True
        and G["G4p_dfpt_tensor"]["per_run"]["step1_k6"]["c_pead_reduced_invariance_rel_max"] <= 3.5e-10)
    ok["G4'(b) k6 full forbidden 5.794e-4 = mm2.json G4_record"] = close(
        G["G4p_dfpt_tensor"]["per_run"]["step1_k6"]["b_full_forbidden_rel_to_largest"], mm2["G4_record"]["k6_full_forbidden_rel"])
    ok["G5 diff, G6 spread, G7 gate prediction = step1.json"] = (
        G["G5_same_density"]["diff_Ha"] == sG["G5_same_density"]["diff_Ha"]
        and G["G6_A1_star_spread"]["max_spread_Ha"] == sG["G6_A1_star_spread"]["max_spread_Ha"]
        and G["G7_memory"]["dry_gate"]["predicted_peak_GB"] == sG["G7_memory"]["dry_gate"]["predicted_peak_GB"])
    ok["G8, G9: pass and d/eps changes = step1.json (projection-equal)"] = all(
        G[g]["pass"] is True and sG[g]["pass"] is True
        and all(close(G[g]["d_change_rel"][c], sG[g]["d_change_rel"][c], 1e-9) for c in sG[g]["d_change_rel"])
        and all(close(G[g]["eps_change_rel"][n], sG[g]["eps_change_rel_xx_yy_zz"][i], 1e-12)
                for i, n in enumerate(("xx", "yy", "zz"))) for g in ("G8_k_convergence", "G9_ecut"))
    g10 = G["G10_ipa_bands_reported"]
    ok["G10 numbers = step1.json"] = all(g10["largest_static_abs_d"][n] == sG["G10_ipa_bands_reported"]["largest_static_abs_d"][n]
                                         for n in ("440", "330", "220"))
    ok["G11 signs = step1.json"] = G["G11_sign"]["sign_dfpt_ipa"] == sG["G11_sign"]["sign_dfpt_ipa"]
    sR = s1["reported"]
    ok["R3 Kleinman ratios = step1.json"] = all(
        close(doc["reported"]["R3_IPA_Kleinman_static"][n][lab], sR["R3_IPA_Kleinman_static"][n][lab])
        for n in ("440", "330", "220") for lab in ("d15/d31 = d113/d311", "d24/d32 = d223/d322"))
    ok["R4 full - PEAD = step1.json"] = all(
        close(doc["reported"]["R4_full_minus_PEAD_and_k_trend"][SPECS["KDP_a"]["dfpt"][k][1]]["full_minus_pead_rel"][c],
              sR["R4_full_minus_PEAD_and_k_trend"][k]["full_minus_pead_rel"][c], 1e-9)
        for k in ("k3", "k4", "k6") for c in MM2_5)
    ok["R5 eps LDA and LDA gap = step1.json"] = (
        [doc["reported"]["R5_LDA_eps_inf_and_gap"]["eps_LDA_DS4"][n] for n in ("xx", "yy", "zz")] == sR["R5_LDA_eps_inf_and_gap"]["eps_LDA_DS4"]
        and doc["reported"]["R5_LDA_eps_inf_and_gap"]["gap_LDA_eV"]["fundamental"] == sR["R5_LDA_eps_inf_and_gap"]["gap_LDA_eV"]["fundamental"])
    ok["R6 R1_LDA = step1.json"] = all(close(doc["reported"]["R6_R1_LDA_vs_PBE"]["R1_LDA"][n], sR["R6_R1_LDA_vs_PBE"]["R1_LDA"][n])
                                       for n in ("xx", "yy", "zz"))
    ok["R7 KDP_a linear change = step1.json gap evidence"] = all(
        close(doc["reported"]["R7_gap_evidence_linear"]["KDP_a"]["change_rel"][n], sR["gap_dependence_evidence_linear"]["change_rel"][n])
        for n in ("xx", "yy", "zz"))
    doc["selftest_kdpa"] = ok
    with open(out, "w") as f:
        json.dump(doc, f, indent=1)
    for k, v in ok.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    print(f"verdict on KDP_a under the Q3 gates: {doc['verdict']}")
    print(f"SELFTEST_KDPA {'PASS' if all(ok.values()) else 'FAIL'} ({sum(ok.values())}/{len(ok)})")
    return all(ok.values())


def summary(doc):
    R = doc["reported"]
    out = {"verdict": doc["verdict"], "gates_pass": doc["gates_pass"], "frame": doc["frame"],
           "G4c_limit": "1e-6, accepted by the owner 29 Nov"}
    if "R1_R_LF_per_component" in R:
        out["R1_R_LF"] = R["R1_R_LF_per_component"]["R_LF"]
    if "R2_powder_and_max_component" in R:
        r2 = R["R2_powder_and_max_component"]
        out["R2"] = {k: r2[k] for k in ("R_LF_KP", "max_abs_d_DFPT_component", "R_LF_max_component",
                                       "band_trend_R_LF_KP", "R_LF_KP_PEAD_numerator")}
    if "R8_section_6_5_test" in R:
        r8 = R["R8_section_6_5_test"]
        out["R8"] = {"T_KP": r8["T_KP"], "T^2": r8["T_KP_squared_powder_intensity_factor"], "statement": r8["statement"],
                     "usable_only_after_verdict_PASS": r8.get("usable_only_after_verdict_PASS"),
                     "T_matched": {k: v["T"] for k, v in r8["T_matched_band_fractions"].items()},
                     "T_PEAD": r8["T_PEAD_both"]["T"], "T_max": r8["T_max"]["T"]}
    if "R1_R2_R8" in R:
        out["R1_R2_R8"] = R["R1_R2_R8"]
    if "g11_ruling" in doc:
        g = doc["g11_ruling"]
        out["g11_ruling"] = {"status": g["status"], "verdict_under_ruling": g.get("verdict_under_ruling"),
                             "convention_check_clean": (g.get("convention_check") or {}).get("clean")}
        if "R2_powder_and_max_component" in R and FLIPKEY in R["R2_powder_and_max_component"]:
            out["g11_ruling"]["flips"] = [f["statement"] for f in R["R2_powder_and_max_component"][FLIPKEY]]
    return out


def main():
    a = sys.argv[1:]
    repo = os.path.abspath(os.path.join(HERE, "..", ".."))
    qdirs = []
    if "--repo" in a:
        i = a.index("--repo")
        repo = os.path.abspath(a[i + 1])
        a = a[:i] + a[i + 2:]
    while "--queue" in a:
        i = a.index("--queue")
        qdirs.append(os.path.abspath(a[i + 1]))
        a = a[:i] + a[i + 2:]
    ruling = None
    if "--g11-ruling" in a:                        # 1 Dec 2026: ruling G11-A (SA_NO3 run only; RULING_G11 pin)
        i = a.index("--g11-ruling")
        ruling = a[i + 1]
        a = a[:i] + a[i + 2:]
        if os.path.isabs(ruling):
            ruling = os.path.relpath(ruling, repo)
        if ruling not in RULING_G11:
            sys.exit(f"STOP: --g11-ruling names {ruling}; the pinned ruling is {next(iter(RULING_G11))} (repo-relative)")
    if a[:1] == ["--list-refs"]:
        print("\n".join(sorted(set(CODE) | set(DATA) | set(DATA_KDPA) | set(RULING_G11) | set(RULING_DATA)
                               | {f"{LF}/analyse_q3.py"})))
    elif a[:1] == ["--selftest-kdpa"] and len(a) == 4:
        if ruling is not None:
            sys.exit("STOP: --g11-ruling applies to the SA_NO3 run only, not to --selftest-kdpa")
        sys.exit(0 if selftest_kdpa(os.path.abspath(a[1]), os.path.abspath(a[2]), a[3], repo, qdirs) else 1)
    elif len(a) == 2 and not a[0].startswith("--"):
        runs = os.path.abspath(a[0])
        qdirs += [os.path.join(runs, "_queue")] + sorted(glob.glob(os.path.join(runs, "dfpt", "*", "_queue")))
        doc = analyse("SA_NO3", runs, os.path.join(runs, SPECS["SA_NO3"]["ipa_rel"]), qdirs, repo, ruling=ruling)
        with open(a[1], "w") as f:
            json.dump(doc, f, indent=1)
        print(json.dumps(summary(doc), indent=1))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
