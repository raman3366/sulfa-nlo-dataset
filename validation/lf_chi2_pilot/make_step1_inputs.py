#!/usr/bin/env python3
"""PLAN.md 6.5 LF chi(2) pilot, step 1, KDP_a part (DESIGN_step1.md): every DFT input of R_LF(KDP_a), and the s5 job
files of its DFPT side. Nothing is typed by hand:
  * structure: the block of systems/KDP_a_Fdd2/03_abinit_optics/gs.abi (scripts/make_inputs.py output, md5 e651195c =
    system_info.json), from "# structure (calculation cell; ..." to the end of the file (acell, rprim, natom, ntypat,
    znucl 1 8 15 19, typat, xred, pp_dirpath, pseudos, ixc), byte for byte. Exactly two lines change:
        pp_dirpath "$ABI_PSPDIR"  ->  pp_dirpath "/data/runs/validation/lf_chi2_pilot/psp/ONCVPSP-LDA-PDv0.4_ed48f67"
        ixc 11 (PBE)              ->  ixc -1012 (LDA PW92, libxc; = pspxc of the four LDA v0.4 files)
  * DFPT side (R_LF numerator): the dataset block DS1-DS8 of inputs/step0_full.abi (step 0, PASS) unchanged; only the
    structure, pseudopotential, ixc, ecut, ngfft and k lines differ from step 0 (checked line by line).
      step1_k3.abi, step1_k4.abi (dry: memory calibration + k series), step1_k6.abi (main: 112 half-BZ k),
      step1_k4_ec48.abi (ecut check: 48 Ha, ngfft 108); mrgddb_/anaddb_<label>_{full,pead} for each.
  * IPA side (R_LF denominator): T2's validated A1 inputs (validation/optic_wfk_route/T2_KDP_a_g96/inputs gs.abi,
    nscf_ibz.abi, a1.abi; md5 7d39fc12 / 35e2262c / b5bc75d1) with only the same two lines changed -> ipa_gs.abi,
    ipa_nscf_ibz.abi, ipa_a1.abi; optic inputs from T2's optic_A1.in (833a3267) with scissor 0 and nband_sum
    440 (all 18 SHG components) / 330 / 220 (the 5 mm2 components 113 223 311 322 333).
Checks (fatal): source md5 (system_info.json, T2 INPUTS_MD5.txt, inputs/MD5SUMS.txt); LDA v0.4 psp md5 (psp folder
MD5SUMS.txt, CHECK_LDA04 PASS) and headers (pspcod 8, pspxc -1012, zion H1 O6 P5 K9 -> 80 electrons, nband 40);
structure block identical in gs.abi / nscf_ibz.abi / nscf_half.abi / the T2 inputs; spglib Fdd2 (#43), 4 operations;
k counts 14 / 36 / 112 (kptopt 2, 3^3 / 4^3 / 6^3) and 46 (kptopt 1, 6^3); every IPA diff vs T2 is exactly the two
lines; every DFPT diff vs step 0 is in the allowed keys; no "$ABI_PSPDIR" left; "ixc -1012" in every DFT input.
Self-test: reversing the two lines reproduces gs.abi (e651195c) byte for byte from the generated block, and
reproduces the three T2 inputs and optic_A1.in (md5) from the IPA inputs.

usage (Pi; needs numpy + spglib: /root/.venvs/sulfa/bin/python):
  python -I make_step1_inputs.py inputs      # writes inputs_step1/ (+ MD5SUMS.txt, INPUTS_DIFF.txt), structure_check_step1.json
  python -I make_step1_inputs.py selftest    # the self-test alone (also run at the end of `inputs`)
  python -I make_step1_inputs.py jobs [--after JOB_ID[,JOB_ID]]
        # s5 DFPT job files jobs_step1/s5/{LFC2-KDPa1-dry,-main,-ec48}.json + ORDER.txt + jobs_step1/MD5SUMS, each validated
        # with the runner's own normalize_job() (vm/runner/sulfa_runner.py) under s5's /etc/sulfa-runner.json at capacity 4.
        # --after default: the last job of the KDP_b expedge chain e712 (validation/kdpb_expedge_s5/jobs/e712/ORDER.txt).
The IPA (s3) job files are NOT written (placement deferred by the lead, 20 Nov); the IPA inputs are generated here.
"""
import argparse
import difflib
import hashlib
import importlib.util
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import make_step0_inputs as S0  # noqa: E402  (kgrid_symmetry(), anaddb(); no side effects on import)

SYS = os.path.join(REPO, "systems", "KDP_a_Fdd2")
T2 = os.path.join(REPO, "validation", "optic_wfk_route", "T2_KDP_a_g96", "inputs")
STEP0 = os.path.join(HERE, "inputs", "step0_full.abi")
PSPNAME = "ONCVPSP-LDA-PDv0.4_ed48f67"
PSPD = os.path.join(HERE, "psp", PSPNAME)
OUT = os.path.join(HERE, "inputs_step1")
JOBS = os.path.join(HERE, "jobs_step1")
RUNBASE = "/data/runs/validation/lf_chi2_pilot"
PSP_ABS = f"{RUNBASE}/psp/{PSPNAME}"
EXPEDGE_ORDER = os.path.join(REPO, "validation", "kdpb_expedge_s5", "jobs", "e712", "ORDER.txt")
S5_CFG = os.path.join(REPO, "validation", "kdpb_expedge_s5", "s5_sulfa-runner.json")

MD5 = {  # sources (DESIGN_step1.md 2.1 / 9); each is also checked against its own record below
    "gs.abi": "e651195c2c98b1999441763bc6ada0df",
    "nscf_ibz.abi": "06fe42c650dffd808e0575195fa778f4",
    "nscf_half.abi": "6f9986d4a7c3cdd61ef9244ff21e5591",
    "T2/gs.abi": "7d39fc1208a8889e74c326e354afe3b2",
    "T2/nscf_ibz.abi": "35e2262cba452f2912f00613075e90bf",
    "T2/a1.abi": "b5bc75d12714c08ce4100e83a6c0c652",
    "T2/optic_A1.in": "833a3267c45b5ebcd745c9e70fc3e86f",
    "step0_full.abi": "cc0e0e9cc3d3c498d1e906cbf82f3051",
}
PSP = {"H": "H.psp8", "O": "O.psp8", "P": "P.psp8", "K": "K-sp.psp8"}
ZION = {"H": 1, "O": 6, "P": 5, "K": 9}
ZNUCL_EL = {1: "H", 8: "O", 15: "P", 19: "K"}

BLOCK_START = "# structure (calculation cell; rprim rows are the lattice vectors in the conventional Cartesian frame)\n"
OLD_PSP = 'pp_dirpath "$ABI_PSPDIR"\n'
NEW_PSP = f'pp_dirpath "{PSP_ABS}"\n'
OLD_IXC = "ixc 11                 # PBE, as the psp8 files (pspxc 11)\n"
NEW_IXC = "ixc -1012              # LDA PW92 (libxc Slater + PW92), as the LDA v0.4 psp8 files (pspxc -1012); PLAN 6.5\n"

# DFPT runs: label -> (ngkpt n, ecut, ngfft, half-BZ k, role)
DFPT = {
    "step1_k3": (3, 42, 96, 14, "dry run: memory calibration (RSS per k) and the coarse point of the k series"),
    "step1_k4": (4, 42, 96, 36, "dry run: memory calibration (RSS per k), k series, and the 42-Ha side of the ecut check"),
    "step1_k6": (6, 42, 96, 112, "main: R_LF numerator at the production optics mesh (k 6x6x6 Gamma, as the IPA side)"),
    "step1_k4_ec48": (4, 48, 108, 36, "ecut check (PLAN 6.3): 48 Ha (O 'high' hint of LDA v0.4) at k 4^3, ngfft 108"),
}
ROUTES = [("full", 7), ("pead", 8)]
OPTIC_NBS = {440: "all", 330: "mm2", 220: "mm2"}
MM2 = ["113", "223", "311", "322", "333"]

ALLOWED_DFPT_DIFF = ("#", "acell", "rprim", "natom", "ntypat", "znucl", "pp_dirpath", "pseudos", "typat", "xred", "ixc",
                     "ecut", "ngfft", "ngkpt", "nshiftk", "shiftk", "nband")


def md5b(b):
    return hashlib.md5(b).hexdigest()


def md5f(p):
    return md5b(open(p, "rb").read())


def die(msg):
    sys.exit(f"STOP: {msg}")


def read(p, want=None):
    t = open(p, "rb").read()
    if want and md5b(t) != want:
        die(f"{p}: md5 {md5b(t)} != {want}")
    return t.decode()


# ------------------------------------------------------------------------------------------------- sources + checks
def check_sources():
    si = json.load(open(os.path.join(SYS, "system_info.json")))
    for k, rel in (("gs.abi", "03_abinit_optics/gs.abi"), ("nscf_ibz.abi", "03_abinit_optics/nscf_ibz.abi"),
                   ("nscf_half.abi", "05_abinit_dfpt_eps/nscf_half.abi")):
        if si["files"][rel] != MD5[k]:
            die(f"system_info.json records {rel} as {si['files'][rel]}, not {MD5[k]}")
    rec = dict(l.split()[::-1] for l in open(os.path.join(T2, "..", "INPUTS_MD5.txt")) if l.strip())
    for f in ("gs.abi", "nscf_ibz.abi", "a1.abi", "optic_A1.in"):
        if rec[f] != MD5["T2/" + f]:
            die(f"T2 INPUTS_MD5.txt records {f} as {rec[f]}")
    rec0 = dict(l.split()[::-1] for l in open(os.path.join(HERE, "inputs", "MD5SUMS.txt")) if l.strip())
    if rec0["step0_full.abi"] != MD5["step0_full.abi"]:
        die("inputs/MD5SUMS.txt step0_full.abi")
    src = {
        "gs.abi": read(os.path.join(SYS, "03_abinit_optics", "gs.abi"), MD5["gs.abi"]),
        "nscf_ibz.abi": read(os.path.join(SYS, "03_abinit_optics", "nscf_ibz.abi"), MD5["nscf_ibz.abi"]),
        "nscf_half.abi": read(os.path.join(SYS, "05_abinit_dfpt_eps", "nscf_half.abi"), MD5["nscf_half.abi"]),
        "step0_full.abi": read(STEP0, MD5["step0_full.abi"]),
    }
    for f in ("gs.abi", "nscf_ibz.abi", "a1.abi", "optic_A1.in"):
        src["T2/" + f] = read(os.path.join(T2, f), MD5["T2/" + f])
    return si, src


def structure_block(src):
    gs = src["gs.abi"]
    i = gs.index(BLOCK_START)
    block = gs[i:]
    if not block.endswith(OLD_IXC) or block.count(OLD_PSP) != 1 or block.count(OLD_IXC) != 1:
        die("gs.abi structure block: unexpected layout")
    for k in ("nscf_ibz.abi", "nscf_half.abi", "T2/gs.abi", "T2/nscf_ibz.abi", "T2/a1.abi"):
        if src[k].count(block) != 1 or not src[k].endswith(block):
            die(f"{k}: the gs.abi structure block is not its tail, byte for byte")
    return block


def lda_block(block):
    new = block.replace(OLD_PSP, NEW_PSP).replace(OLD_IXC, NEW_IXC)
    nd = [l for l in difflib.ndiff(block.splitlines(True), new.splitlines(True)) if l[:2] in ("- ", "+ ")]
    if len(nd) != 4:
        die(f"structure block: {len(nd)} changed lines, expected 2 removed + 2 added")
    return new


def parse_block(block):
    L = block.splitlines()
    k = L.index("rprim")
    lat = np.array([[float(x) for x in L[k + 1 + r].split()] for r in range(3)])
    assert L[k - 1].strip() == "acell 3*1.0 angstrom"
    nat = int(next(l.split()[1] for l in L if l.startswith("natom ")))
    znucl = [int(x) for x in next(l for l in L if l.startswith("znucl ")).split()[1:]]
    t = L.index("typat")
    typat = []
    j = t + 1
    while len(typat) < nat:
        typat += [int(x) for x in L[j].split()]
        j += 1
    x = L.index("xred")
    frac = np.array([[float(v) for v in L[x + 1 + a].split()[:3]] for a in range(nat)])
    pseudos = re.search(r'^pseudos "([^"]+)"', block, re.M).group(1).split(", ")
    return lat, frac, typat, znucl, pseudos


def psp_checks(znucl, pseudos):
    """CHECK_LDA04 PASS on record, md5 = the folder's MD5SUMS.txt, headers (D), nelec 80."""
    rep = open(os.path.join(HERE, "psp", "CHECK_LDA04_ed48f67.json")).read()
    if rep.rstrip().splitlines()[-1] != "CHECK_LDA04 PASS":
        die("psp/CHECK_LDA04_ed48f67.json is not PASS")
    rec = dict(l.split()[::-1] for l in open(os.path.join(PSPD, "MD5SUMS.txt")) if l.strip())
    out = {}
    for z, f in zip(znucl, pseudos):
        el = ZNUCL_EL[z]
        if f != PSP[el]:
            die(f"pseudos order: {f} for Z={z}")
        p = os.path.join(PSPD, f)
        m = md5f(p)
        if m != rec[f]:
            die(f"{f}: md5 {m} != psp MD5SUMS.txt {rec[f]}")
        with open(p, encoding="ascii") as fh:
            l = [fh.readline() for _ in range(3)]
        zat, zion = float(l[1].split()[0]), float(l[1].split()[1])
        pspcod, pspxc = int(l[2].split()[0]), int(l[2].split()[1])
        if not (zat == z and zion == ZION[el] and pspcod == 8 and pspxc == -1012):
            die(f"{f}: header zatom {zat} zion {zion} pspcod {pspcod} pspxc {pspxc}")
        out[f] = {"md5": m, "zatom": zat, "zion": zion, "pspcod": pspcod, "pspxc": pspxc}
    return out


def symmetry_and_k(lat, frac, typat, znucl):
    import spglib
    nums = [znucl[t - 1] for t in typat]
    ds = spglib.get_symmetry_dataset((lat, frac, nums), symprec=1e-4)
    rots = ds.rotations
    res = {"spglib": {"version": spglib.__version__, "symprec": 1e-4, "international": ds.international,
                      "number": int(ds.number), "pointgroup": ds.pointgroup, "n_operations": int(len(rots))}}
    if res["spglib"]["number"] != 43 or len(rots) != 4:
        die(f"spglib: {res['spglib']}")
    kc = {}
    for n in (3, 4, 6):
        kc[f"{n}^3"] = S0.kgrid_symmetry(rots, [n] * 3, [[0.0, 0.0, 0.0]])
    if [kc[f"{n}^3"]["n_half_bz_kptopt2"] for n in (3, 4, 6)] != [14, 36, 112] or kc["6^3"]["n_ibz_kptopt1"] != 46:
        die(f"k counts {kc}")
    if not all(v["closed_under_point_group"] for v in kc.values()):
        die("k grid not closed under the point group")
    res["kgrids_gamma"] = kc
    return res


# ------------------------------------------------------------------------------------------------------- builders
def step0_parts(s0):
    i0 = s0.index("ndtset 8\n") + len("ndtset 8\n")
    i1 = s0.index("\n\n# Structure: KDP mp-696752") + 1
    ds = s0[i0:i1]
    tail = s0[s0.index("nstep 100\n"):]
    if not ds.startswith("#DS1 SCF (IBZ)\n") or not ds.endswith("  d3e_pert3_elfd8 1\n"):
        die("step0_full.abi dataset block: unexpected layout")
    if tail != "nstep 100\nparal_atom 0   # nonlinear driver: no parallelisation over atoms\nprtwf 0\nprtden 0\nprteig 0\n":
        die("step0_full.abi tail: unexpected layout")
    return ds, tail


def dfpt_input(label, ds, tail, blk):
    n, ecut, nfft, nk, role = DFPT[label]
    head = (f"# KDP_a_Fdd2 static d, LDA (PseudoDojo NC-SR LDA v0.4 ed48f67): full DFPT (DS7, usepead 0) and PEAD (DS8, "
            f"usepead 1), E-field only; {role}\n"
            "# generated by make_step1_inputs.py (PLAN.md 6.5 LF chi(2) pilot, step 1): datasets DS1-DS8 = "
            "inputs/step0_full.abi (md5 cc0e0e9c) unchanged; structure block = systems/KDP_a_Fdd2/03_abinit_optics/gs.abi "
            "(md5 e651195c) with only pp_dirpath and ixc changed; ABINIT 10.0.3\n")
    ks = (f"nband 40   # = nocc (80 valence electrons: H 1, O 6, P 5, K 9 with LDA v0.4), required by optdriver 5\n"
          "nbdbuf 0\n"
          f"ecut {ecut}   # Ha" + (" (production value; O 'normal' hint of LDA v0.4)\n" if ecut == 42 else
                                    " (ecut check, PLAN 6.3; O 'high' hint of LDA v0.4)\n") +
          f"ngfft {nfft} {nfft} {nfft}   # " + ("as T2/A1 and the IPA side (commensurate with the Fdd2 tnons)\n"
                                              if nfft == 96 else ">= the default grid at 48 Ha; multiple of 4 (tnons)\n") +
          f"ngkpt {n} {n} {n}   # Gamma-centred; kptopt 2 datasets: {nk} half-BZ k\n"
          "nshiftk 1\nshiftk 0 0 0\n")
    return head + "ndtset 8\n" + ds + "\n" + blk + ks + tail


def mrgddb_input(label, ds3, route):
    return (f"{label}_{route}.ddb\nKDP_a_Fdd2 LDA {label}: 2nd-order (DS4 E-field) + 3rd-order (DS{ds3}, {route}) DDB\n2\n"
            f"../dfpt/{label}o_DS4_DDB\n../dfpt/{label}o_DS{ds3}_DDB\n")


def optic_input(t2, nbs):
    new = t2.replace(" scissor    = 0.0680757000,\n", " scissor    = 0.0000000000,\n")
    new = new.replace(" nband_sum  = 440\n", f" nband_sum  = {nbs}\n")
    if OPTIC_NBS[nbs] == "mm2":
        old = (" num_nonlin_comp = 18,\n nonlin_comp = 111,122,133,123,113,112,211,222,233,223,213,212,311,322,333,323,"
               "313,312,\n")
        if new.count(old) != 1:
            die("optic_A1.in nonlin_comp layout")
        new = new.replace(old, f" num_nonlin_comp = {len(MM2)},\n nonlin_comp = {','.join(MM2)},\n")
    return new


def changed(a, b):
    return [l for l in difflib.unified_diff(a.splitlines(True), b.splitlines(True), n=0) if l[:1] in "+-"
            and not l.startswith(("+++", "---"))]


def build():
    si, src = check_sources()
    block = structure_block(src)
    blk = lda_block(block)
    lat, frac, typat, znucl, pseudos = parse_block(blk)
    psp = psp_checks(znucl, pseudos)
    nelec = sum(ZION[ZNUCL_EL[znucl[t - 1]]] for t in typat)
    if nelec != 80:
        die(f"nelec {nelec}")
    sym = symmetry_and_k(lat, frac, typat, znucl)
    ds, tail = step0_parts(src["step0_full.abi"])
    files, diffs = {}, []
    for label in DFPT:
        t = dfpt_input(label, ds, tail, blk)
        if t.count(ds) != 1 or t.count(blk) != 1:
            die(f"{label}: dataset or structure block not present exactly once")
        ch = changed(src["step0_full.abi"], t)
        bad = [l for l in ch if not (l[1:].lstrip().startswith(ALLOWED_DFPT_DIFF) or re.match(r"^[+-]\s+-?\d", l))]
        if bad:
            die(f"{label}: lines outside the allowed keys changed vs step0_full.abi: {bad[:3]}")
        if not re.search(r"^nband 40 ", t, re.M) or re.search(r"^nband 40 ", src["step0_full.abi"], re.M) is None:
            die(f"{label}: nband")
        files[f"{label}.abi"] = t
        diffs.append((f"{label}.abi vs inputs/step0_full.abi", ch))
        for route, d3 in ROUTES:
            files[f"mrgddb_{label}_{route}.in"] = mrgddb_input(label, d3, route)
            files[f"anaddb_{label}_{route}.abi"] = S0.anaddb(label, route)
    for f in ("gs.abi", "nscf_ibz.abi", "a1.abi"):
        t2 = src["T2/" + f]
        t = t2.replace(OLD_PSP, NEW_PSP).replace(OLD_IXC, NEW_IXC)
        ch = changed(t2, t)
        if sorted(ch) != sorted(["-" + OLD_PSP, "+" + NEW_PSP, "-" + OLD_IXC, "+" + NEW_IXC]):
            die(f"ipa_{f}: diff vs T2 is not exactly the two lines: {ch}")
        files[f"ipa_{f}"] = t
        diffs.append((f"ipa_{f} vs T2_KDP_a_g96/inputs/{f} (md5 {MD5['T2/' + f][:8]})", ch))
    for nbs in OPTIC_NBS:
        t = optic_input(src["T2/optic_A1.in"], nbs)
        files[f"optic_ipa_nbs{nbs}.in"] = t
        diffs.append((f"optic_ipa_nbs{nbs}.in vs T2_KDP_a_g96/inputs/optic_A1.in (md5 833a3267)",
                      changed(src["T2/optic_A1.in"], t)))
    for n, t in files.items():
        if "$ABI_PSPDIR" in t:
            die(f"{n}: $ABI_PSPDIR left")
        if n.endswith(".abi") and not n.startswith("anaddb_"):
            if t.count(NEW_IXC) != 1 or t.count(NEW_PSP) != 1 or re.search(r"^ixc 11\b", t, re.M):
                die(f"{n}: ixc / pp_dirpath")
    return si, src, block, blk, psp, sym, files, diffs


# ---------------------------------------------------------------------------------------------------------- selftest
def selftest(src=None, files=None, block=None, blk=None):
    if src is None:
        _, src, block, blk, _, _, files, _ = build()
    res = {}
    gs = src["gs.abi"]
    back = blk.replace(NEW_PSP, OLD_PSP).replace(NEW_IXC, OLD_IXC)
    rebuilt = gs[:gs.index(BLOCK_START)] + back
    res["gs.abi structure block reproduced from the step-1 block (two lines reversed)"] = (
        back == block and md5b(rebuilt.encode()) == MD5["gs.abi"])
    for label in DFPT:
        t = files[f"{label}.abi"]
        i = t.index(BLOCK_START)
        j = t.index("nband 40 ", i)
        res[f"{label}.abi: block reversed -> gs.abi block (e651195c)"] = (
            md5b((gs[:gs.index(BLOCK_START)] + t[i:j].replace(NEW_PSP, OLD_PSP).replace(NEW_IXC, OLD_IXC)).encode())
            == MD5["gs.abi"])
    for f in ("gs.abi", "nscf_ibz.abi", "a1.abi"):
        back = files[f"ipa_{f}"].replace(NEW_PSP, OLD_PSP).replace(NEW_IXC, OLD_IXC)
        res[f"ipa_{f} reversed -> T2 {f} ({MD5['T2/' + f][:8]})"] = md5b(back.encode()) == MD5["T2/" + f]
    back = files["optic_ipa_nbs440.in"].replace(" scissor    = 0.0000000000,\n", " scissor    = 0.0680757000,\n")
    res["optic_ipa_nbs440.in with the T2 scissor -> optic_A1.in (833a3267)"] = md5b(back.encode()) == MD5["T2/optic_A1.in"]
    ok = all(res.values())
    for k, v in res.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    print(f"SELFTEST {'PASS' if ok else 'FAIL'} ({sum(res.values())}/{len(res)})")
    return ok, res


# ------------------------------------------------------------------------------------------------------------ inputs
def cmd_inputs():
    si, src, block, blk, psp, sym, files, diffs = build()
    ok, st = selftest(src, files, block, blk)
    if not ok:
        die("self-test failed: nothing written")
    os.makedirs(OUT, exist_ok=True)
    for n, t in files.items():
        with open(os.path.join(OUT, n), "w") as f:
            f.write(t)
    names = sorted(files)
    with open(os.path.join(OUT, "MD5SUMS.txt"), "w") as f:
        f.write("".join(f"{md5f(os.path.join(OUT, n))}  {n}\n" for n in names))
    with open(os.path.join(OUT, "INPUTS_DIFF.txt"), "w") as f:
        f.write("# make_step1_inputs.py: every changed line of every step-1 DFT input against its source "
                "(unified diff, no context)\n")
        for what, ch in diffs:
            f.write(f"\n== {what}: {len(ch)} changed lines\n" + "".join(ch))
    chk = {"generator": "make_step1_inputs.py", "generator_md5": md5f(os.path.abspath(__file__)),
           "sources_md5": MD5, "structure_block_md5": md5b(block.encode()),
           "structure_block_lda_md5": md5b(blk.encode()),
           "structure_block_change": [OLD_PSP.strip() + "  ->  " + NEW_PSP.strip(),
                                      OLD_IXC.strip() + "  ->  " + NEW_IXC.strip()],
           "frame": si["frame"]["model_frame"], "rotation_to_tetragonal_R": si["frame"]["rotation_to_reference_frame"]["R"],
           "psp_LDA_v0.4": psp, "nelec": 80, "nband_dfpt": 40, **sym, "selftest": st,
           "dfpt_inputs": {k: {"ngkpt": [v[0]] * 3, "ecut_Ha": v[1], "ngfft": [v[2]] * 3, "half_BZ_k": v[3]}
                           for k, v in DFPT.items()},
           "ipa_inputs": ["ipa_gs.abi", "ipa_nscf_ibz.abi", "ipa_a1.abi"] + [f"optic_ipa_nbs{n}.in" for n in OPTIC_NBS],
           "inputs_md5": {n: md5f(os.path.join(OUT, n)) for n in names}}
    with open(os.path.join(HERE, "structure_check_step1.json"), "w") as f:
        json.dump(chk, f, indent=1)
        f.write("\n")
    print(json.dumps({"spglib": sym["spglib"], "k": {k: (v["n_half_bz_kptopt2"], v["n_ibz_kptopt1"])
                                                       for k, v in sym["kgrids_gamma"].items()},
                      "psp": {k: v["md5"][:8] for k, v in psp.items()}}, indent=None))
    print(f"wrote {len(names)} inputs + MD5SUMS.txt + INPUTS_DIFF.txt in {OUT}; structure_check_step1.json")


# -------------------------------------------------------------------------------------------------------------- jobs
def load_runner():
    spec = importlib.util.spec_from_file_location("sulfa_runner", os.path.join(REPO, "vm", "runner", "sulfa_runner.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def job_files(after):
    B = RUNBASE
    sh = f"bash {B}/step1.sh"
    pins = [(md5f(os.path.join(HERE, "step1.sh")), f"{B}/step1.sh"),
            (md5f(os.path.join(HERE, "mem_extrapolate.py")), f"{B}/mem_extrapolate.py"),
            (md5f(os.path.join(OUT, "MD5SUMS.txt")), f"{B}/inputs_step1/MD5SUMS.txt"),
            (md5f(os.path.join(PSPD, "MD5SUMS.txt")), f"{PSP_ABS}/MD5SUMS.txt")]
    verify = (" && ".join([f"echo '{m}  {p}' | md5sum -c --quiet" for m, p in pins] +
                          [f"(cd {B}/inputs_step1 && md5sum -c --quiet MD5SUMS.txt)",
                           f"(cd {PSP_ABS} && md5sum -c --quiet MD5SUMS.txt)"]) + " && echo STAGED_MD5_OK")
    mem = "MEMLIMIT_KB=14000000 "        # step1.sh guard: 14.0 GB summed RSS (s5: 16.4 GB, no swap)

    def chain(label):
        c = [f"{mem}{sh} abinit {label}.abi dfpt"]
        for r, _ in ROUTES:
            c += [f"{sh} mrgddb mrgddb_{label}_{r}.in ddb", f"{sh} anaddb anaddb_{label}_{r}.abi ddb"]
        return c
    gate = f"python3 -I {B}/mem_extrapolate.py dfpt/step1_k3.abi.time:14 dfpt/step1_k4.abi.time:36 112 13.5"
    common = ("PLAN 6.5 LF chi(2) pilot step 1, KDP_a part (validation/lf_chi2_pilot/DESIGN_step1.md, README.md), s5 "
              "(gcp-skdt-2, t2d-standard-4, 16 GB no swap), 4 ranks k-parallel, whole VM: ABINIT 10.0.3 optdriver 5, LDA "
              "(ixc -1012, PseudoDojo LDA v0.4 ed48f67), KDP_a PBE+D3 geometry (gs.abi block), ecut 42 Ha, ngfft 96, "
              "nband 40, no scissor; full DFPT (DS7, usepead 0) + PEAD (DS8); step1.sh stops abinit above 14.0 GB summed "
              "RSS (exit 4). First command: md5 of the staged step1.sh, mem_extrapolate.py, inputs and psp.")
    J = []
    J.append(("LFC2-KDPa1-dry", [verify] + chain("step1_k3") + chain("step1_k4") + [gate], after, 8.0, (
        f"{common} DRY: k 3^3 (14 half-BZ k) then 4^3 (36), each with mrgddb/anaddb full + pead; memory gate LAST "
        "(as step 0): exits 3 if 1.15 x the peak predicted at 112 k exceeds 13.5 GB, so LFC2-KDPa1-main never starts. "
        "Est. 10-20 core-h, 2.5-5 h, <= 3.7 / <= 5.0 GB summed, disk ~12 GB. Queued behind the KDP_b expedge chain "
        "(depends_on its last job) so it never delays it and keeps the s5 dead-man from powering off between them.")))
    J.append(("LFC2-KDPa1-main", [verify] + chain("step1_k6"), ["LFC2-KDPa1-dry"], 16.0, (
        f"{common} MAIN: k 6^3 Gamma (112 half-BZ k; 46 IBZ in DS1), the R_LF numerator; DS4 gives LDA eps_inf. Starts "
        "only if the dry gate passed. Est. 25-45 core-h, 6-11 h, 7.6-9.3 GB summed, disk ~27 GB.")))
    J.append(("LFC2-KDPa1-ec48", [verify] + chain("step1_k4_ec48"), ["LFC2-KDPa1-main"], 8.0, (
        f"{common} ECUT CHECK (gate G9): k 4^3 at ecut 48 Ha, ngfft 108 (vs the 42-Ha 4^3 run of the dry job). Est. "
        "10-18 core-h, 2.5-4.5 h, <= ~7 GB summed, disk ~10.5 GB.")))
    out = []
    for jid, cmds, deps, tmo, note in J:
        out.append({"job_id": jid, "env": "abinit", "cores": 4, "ranks": 4, "threads": 1, "commands": cmds,
                    "workdir": f"{B}/step1/{jid.split('-')[-1]}", "depends_on": deps, "rerun_on_interrupt": True,
                    "restartable": False, "timeout_h": tmo, "note": note})
    return out


def cmd_jobs(after):
    if after:
        deps = [x for x in after.split(",") if x]
    else:
        deps = [l.strip() for l in open(EXPEDGE_ORDER) if l.strip()][-1:]
    R = load_runner()
    cfg = dict(R.DEFAULT_CONFIG)
    cfg.update(json.load(open(S5_CFG)))
    capacity = 4
    d = os.path.join(JOBS, "s5")
    os.makedirs(d, exist_ok=True)
    bad, md5 = 0, []
    jobs = job_files(deps)
    for j in jobs:
        p = os.path.join(d, j["job_id"] + ".json")
        with open(p, "w") as f:
            json.dump(j, f, indent=1)
            f.write("\n")
        try:
            n = R.normalize_job(json.load(open(p)), j["job_id"], os.path.join(cfg["queue_dir"], j["job_id"]), cfg,
                                capacity)
            whole = n["cores"] >= capacity
            print(f"VALID {j['job_id']}: {len(n['commands'])} commands, cores {n['cores']} (whole VM {whole}) ranks "
                  f"{n['ranks']} timeout {n['timeout_h']} h depends_on {n['depends_on']} MPIRUN '"
                  f"{R.mpirun_string(cfg['envs'][n['env']], n['ranks'], n['cores'], whole, n['threads'])}'; last "
                  f"command: {n['commands'][-1][:60]}")
        except R.JobError as e:
            bad += 1
            print(f"INVALID {j['job_id']}: {e}")
        md5.append(f"{md5f(p)}  s5/{j['job_id']}.json\n")
    with open(os.path.join(d, "ORDER.txt"), "w") as f:
        f.write("".join(j["job_id"] + "\n" for j in jobs))
    md5.append(f"{md5f(os.path.join(d, 'ORDER.txt'))}  s5/ORDER.txt\n")
    with open(os.path.join(JOBS, "MD5SUMS"), "w") as f:
        f.write("".join(md5))
    print(f"validate (runner normalize_job, s5 config {os.path.relpath(S5_CFG, REPO)}, capacity {capacity}): "
          f"{len(jobs) - bad}/{len(jobs)} OK; first job depends_on {deps}")
    sys.exit(1 if bad else 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("inputs")
    sub.add_parser("selftest")
    p = sub.add_parser("jobs")
    p.add_argument("--after")
    a = ap.parse_args()
    if a.cmd == "inputs":
        cmd_inputs()
    elif a.cmd == "selftest":
        ok, _ = selftest()
        sys.exit(0 if ok else 1)
    else:
        cmd_jobs(a.after)


if __name__ == "__main__":
    main()
