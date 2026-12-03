#!/usr/bin/env python3
"""PLAN.md 6.5 LF chi(2) pilot, Q3 salt part (DESIGN_Q3_SA_NO3.md): every DFT input of R_LF(SA_NO3) and the job files
of its two placements. A separate generator, so make_step1_inputs.py (KDP_a, md5 pinned in MD5SUMS_step1) is not
touched; it imports make_step1_inputs.py and make_step0_inputs.py for the shared pieces. `--system SA_NO3` is the only
system mode. Nothing is typed by hand:
  * structure: the block of systems/SA_NO3/03_abinit_optics/gs.abi (scripts/make_inputs.py output, md5 99af1775 =
    system_info.json), from "# structure (calculation cell; ..." to the end of the file, byte for byte. Exactly the
    two lines of step 1 change:
        pp_dirpath "$ABI_PSPDIR"  ->  pp_dirpath "/data/runs/validation/lf_chi2_pilot/psp/ONCVPSP-LDA-PDv0.4_ed48f67_q3"
        ixc 11 (PBE)              ->  ixc -1012 (LDA PW92, libxc; = pspxc of the five LDA v0.4 files)
  * DFPT side (R_LF numerator): the dataset block DS1-DS8 of inputs/step0_full.abi (step 0 PASS; = step 1) unchanged;
    only the structure, pseudopotential, ixc, ecut, ngfft, k and nband lines differ (checked line by line):
      q3_k332.abi, q3_k443.abi (dry: memory calibration + k series), q3_k554.abi (main: the production optics mesh,
      51 half-BZ k), q3_k443_ec48.abi (ecut check: 48 Ha); mrgddb_/anaddb_<label>_{full,pead} for each.
  * IPA side (R_LF denominator), ipa/SA_NO3/03_abinit_optics/: the production gs.abi, gs_restart.abi, nscf_ibz.abi,
    nscf_ibz_restart.abi (1020 bands, nbdbuf 96, nstep-3 chunks as production) with only the same two lines changed;
    a1.abi = route A1 (wfk_optics_fullbz) made from the LDA nscf_ibz.abi by T2's own transformation (make_t2_inputs.py
    wfk_input; self-tested on KDP_a); optic_ipa_nbs924.in = the production optic_pbe.in (scissor 0, nband_sum 924,
    18 SHG components) with only the four file names changed to the A1 files; nbs693 / nbs462 also change nband_sum
    and keep the 10 point-group-m components. ipa/SA_NO3/abinit_restart.py = systems/SA_NO3/abinit_restart.py
    (b966ded6) and ipa/SA_NO3/system_info.json = its step table for ab_gs and ab_nscf_ibz, copied verbatim.
Checks (fatal): source md5 (system_info.json, inputs/MD5SUMS.txt, pinned T2 / helper md5); LDA v0.4 psp md5 (folder
MD5SUMS.txt, CHECK_LDA04_Q3 PASS) and headers (pspcod 8, pspxc -1012, zion H1 C4 N5 O6 S6 -> 168 electrons, nband 84);
structure block identical in the four production DFT inputs; spglib Cc (#9), point group m, 2 operations, Cartesian
mirror diag(1,-1,1); k counts (IBZ kptopt 1 / half BZ kptopt 2) 8/10, 17/26, 33/51 for 3x3x2, 4x4x3, 5x5x4, each grid
closed; every IPA DFT diff vs production is exactly the two lines; every DFPT diff vs step 0 is in the allowed keys; no
"$ABI_PSPDIR" left; "ixc -1012" in every DFT input.
Self-test: reversing the two lines reproduces the production gs.abi block (99af1775) and the four production inputs;
T2's transformation on the KDP_a production nscf_ibz.abi reproduces T2_KDP_a/inputs/a1.abi (39121211); the nbs924
optic input with the file names reversed is optic_pbe.in (f191bd77).

usage (Pi; numpy + spglib: /root/.venvs/sulfa/bin/python):
  python -I make_q3_inputs.py --system SA_NO3 inputs [--ngfft48 N]   # inputs_q3_SA_NO3/ (+ MD5SUMS.txt,
                                                                     #  INPUTS_DIFF.txt), structure_check_q3_SA_NO3.json
  python -I make_q3_inputs.py --system SA_NO3 selftest
  python -I make_q3_inputs.py --system SA_NO3 jobs --placement rithpc|s6 [--after ID[,ID]]
        # jobs_q3_SA_NO3/<placement>/*.json + ORDER.txt + MD5SUMS, each validated with the runner's normalize_job()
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
import make_step0_inputs as S0  # noqa: E402  (kgrid_symmetry(), anaddb())
import make_step1_inputs as S1  # noqa: E402  (BLOCK_START, OLD_PSP, OLD_IXC, NEW_IXC, parse_block, step0_parts, ...)

SYSTEMS = ("SA_NO3",)
SYS = os.path.join(REPO, "systems", "SA_NO3")
T2K = os.path.join(REPO, "validation", "optic_wfk_route", "T2_KDP_a", "inputs")
PSPNAME = "ONCVPSP-LDA-PDv0.4_ed48f67_q3"
PSPD = os.path.join(HERE, "psp", PSPNAME)
OUT = os.path.join(HERE, "inputs_q3_SA_NO3")
JOBS = os.path.join(HERE, "jobs_q3_SA_NO3")
RUNBASE = S1.RUNBASE                                   # /data/runs/validation/lf_chi2_pilot
PSP_ABS = f"{RUNBASE}/psp/{PSPNAME}"
WORK = f"{RUNBASE}/q3_SA_NO3"                          # job work tree on the VM
INB = f"{RUNBASE}/inputs_q3_SA_NO3"                    # staged inputs on the VM
IPA_REL = "ipa/SA_NO3/03_abinit_optics"

MD5 = {  # sources; each is also checked against its own record below
    "gs.abi": "99af1775167546bbe72a35507aedbc78",
    "gs_restart.abi": "f79fd5f3ec40d0705d84129e25816c00",
    "nscf_ibz.abi": "6d63d6764e9715a170704686a5ff099d",
    "nscf_ibz_restart.abi": "0b47784d155c38226e916a70d7105f50",
    "optic_pbe.in": "f191bd7755ef8fd167051032b567a697",
    "abinit_restart.py": "b966ded6f048be1cd3f7c73c08551107",
    "step0_full.abi": "cc0e0e9cc3d3c498d1e906cbf82f3051",
    "T2K/nscf_ibz.abi": "06fe42c650dffd808e0575195fa778f4",   # = KDP_a production nscf_ibz.abi (system_info)
    "T2K/a1.abi": "391212116b88c1ee28930f67586f2434",
}
PSP = {"H": "H.psp8", "C": "C.psp8", "N": "N.psp8", "O": "O.psp8", "S": "S.psp8"}
ZION = {"H": 1, "C": 4, "N": 5, "O": 6, "S": 6}
ZNUCL_EL = {1: "H", 6: "C", 7: "N", 8: "O", 16: "S"}
NELEC, NOCC = 168, 84

NEW_PSP = f'pp_dirpath "{PSP_ABS}"\n'
OLD_PSP, OLD_IXC, NEW_IXC, BLOCK_START = S1.OLD_PSP, S1.OLD_IXC, S1.NEW_IXC, S1.BLOCK_START
NEW_IXC_Q3 = NEW_IXC.replace("the LDA v0.4 psp8 files", "the five LDA v0.4 psp8 files")
assert NEW_IXC_Q3 != NEW_IXC

# DFPT runs: label -> (ngkpt, ecut, ngfft or None (= --ngfft48), IBZ k (kptopt 1), half-BZ k (kptopt 2), role)
DFPT = {
    "q3_k332": ((3, 3, 2), 42, 96, 8, 10, "dry run: memory calibration and the coarse point of the k series"),
    "q3_k443": ((4, 4, 3), 42, 96, 17, 26, "dry run: memory calibration, k series (G8) and the 42-Ha side of the "
                                           "ecut check (G9)"),
    "q3_k554": ((5, 5, 4), 42, 96, 33, 51, "main: R_LF numerator at the production optics mesh (k 5x5x4 Gamma, as "
                                           "the IPA side and every SA_NO3 production run)"),
    "q3_k443_ec48": ((4, 4, 3), 48, None, 17, 26, "ecut check (PLAN 6.3): 48 Ha (O/N 'high' hint of LDA v0.4) at k "
                                                  "4x4x3"),
}
ROUTES = [("full", 7), ("pead", 8)]
M_ALLOWED = ["111", "122", "133", "113", "223", "212", "311", "322", "333", "313"]   # mirror ⊥ y (Cc, m)
ALL18 = ["111", "122", "133", "123", "113", "112", "211", "222", "233", "223", "213", "212", "311", "322", "333",
         "323", "313", "312"]
OPTIC_NBS = {924: "all", 693: "m", 462: "m"}
OPTIC_FILES_OLD = ("'ddk_xo_1WF145'", "'ddk_yo_1WF146'", "'ddk_zo_1WF147'", "'nscf_fullbzo_WFK'")
OPTIC_FILES_NEW = ("'a1o_1_EVK.nc'", "'a1o_2_EVK.nc'", "'a1o_3_EVK.nc'", "'a1o_WFK'")
IPA_SRC = ("gs.abi", "gs_restart.abi", "nscf_ibz.abi", "nscf_ibz_restart.abi")
ALLOWED_DFPT_DIFF = S1.ALLOWED_DFPT_DIFF

# T2's A1 transformation (validation/optic_wfk_route/T2_KDP_a/make_t2_inputs.py wfk_input), unchanged
T2_DROP = re.compile(r"^(outdata_prefix|getden_filepath|getwfk_filepath|iscf|tolwfr|nstep|chkexit)\b.*\n", re.M)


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


def t2_wfk_input(body, head_lines, stem, task, wfk):
    """make_t2_inputs.wfk_input with the header lines given (T2 wrote KDP_a's; ours names SA_NO3 and this script)."""
    head, rest = body.split("\n\n", 1)
    rest = T2_DROP.sub("", rest)
    for v in ("kptopt", "ngkpt", "nband", "ecut", "pseudos", "xred"):
        if not re.search(rf"^{v}\b", rest, re.M):
            die(f"A1 transform: {v} missing")
    return ("".join(head_lines) + "\n" + f'outdata_prefix "{stem}o"\ngetwfk_filepath "{wfk}"\noptdriver 8\n'
            f'wfk_task "{task}"\n' + "prtevk 1               # required in 10.0.3 for the EVK files\n" + rest)


T2_HEAD = ["# KDP_a_Fdd2 (production size, T2): route A1, wfk_optics_fullbz on the IBZ WFK\n",
           "# made by validation/optic_wfk_route/T2_KDP_a/make_t2_inputs.py from nscf_ibz.abi (make_inputs.py output);\n",
           "# only the optdriver 8 lines replace the NSCF control lines (outdata/getden/getwfk/iscf/tolwfr/nstep/chkexit)\n"]
Q3_HEAD = ["# SA_NO3 LF chi(2) pilot Q3, IPA side (LDA v0.4, scissor 0): route A1, wfk_optics_fullbz on the IBZ WFK\n",
           "# made by validation/lf_chi2_pilot/make_q3_inputs.py from the LDA nscf_ibz.abi with T2's transformation "
           "(make_t2_inputs.py wfk_input);\n",
           "# only the optdriver 8 lines replace the NSCF control lines (outdata/getden/getwfk/iscf/tolwfr/nstep/chkexit)\n"]


# ------------------------------------------------------------------------------------------------- sources + checks
def check_sources():
    si = json.load(open(os.path.join(SYS, "system_info.json")))
    for k in IPA_SRC + ("optic_pbe.in",):
        rel = f"03_abinit_optics/{k}"
        if si["files"][rel] != MD5[k]:
            die(f"system_info.json records {rel} as {si['files'][rel]}, not {MD5[k]}")
    if si["files"]["abinit_restart.py"] != MD5["abinit_restart.py"]:
        die("system_info.json abinit_restart.py md5")
    rec0 = dict(l.split()[::-1] for l in open(os.path.join(HERE, "inputs", "MD5SUMS.txt")) if l.strip())
    if rec0["step0_full.abi"] != MD5["step0_full.abi"]:
        die("inputs/MD5SUMS.txt step0_full.abi")
    kdp = json.load(open(os.path.join(REPO, "systems", "KDP_a_Fdd2", "system_info.json")))
    if kdp["files"]["03_abinit_optics/nscf_ibz.abi"] != MD5["T2K/nscf_ibz.abi"]:
        die("KDP_a system_info nscf_ibz.abi md5")
    src = {k: read(os.path.join(SYS, "03_abinit_optics", k), MD5[k]) for k in IPA_SRC + ("optic_pbe.in",)}
    src["abinit_restart.py"] = read(os.path.join(SYS, "abinit_restart.py"), MD5["abinit_restart.py"])
    src["step0_full.abi"] = read(S1.STEP0, MD5["step0_full.abi"])
    src["T2K/nscf_ibz.abi"] = read(os.path.join(T2K, "nscf_ibz.abi"), MD5["T2K/nscf_ibz.abi"])
    src["T2K/a1.abi"] = read(os.path.join(T2K, "a1.abi"), MD5["T2K/a1.abi"])
    steps = si["abinit"]["restart"]["steps"]
    src["restart_table"] = {k: steps[k] for k in ("ab_gs", "ab_nscf_ibz")}
    return si, src


def structure_block(src):
    gs = src["gs.abi"]
    block = gs[gs.index(BLOCK_START):]
    if not block.endswith(OLD_IXC) or block.count(OLD_PSP) != 1 or block.count(OLD_IXC) != 1:
        die("gs.abi structure block: unexpected layout")
    for k in IPA_SRC[1:]:
        if src[k].count(block) != 1 or not src[k].endswith(block):
            die(f"{k}: the gs.abi structure block is not its tail, byte for byte")
    return block


def lda_block(block):
    new = block.replace(OLD_PSP, NEW_PSP).replace(OLD_IXC, NEW_IXC_Q3)
    nd = [l for l in difflib.ndiff(block.splitlines(True), new.splitlines(True)) if l[:2] in ("- ", "+ ")]
    if len(nd) != 4:
        die(f"structure block: {len(nd)} changed lines, expected 2 removed + 2 added")
    return new


def psp_checks(znucl, pseudos):
    rep = open(os.path.join(HERE, "psp", "CHECK_LDA04_q3_ed48f67.json")).read()
    if rep.rstrip().splitlines()[-1] != "CHECK_LDA04_Q3 PASS":
        die("psp/CHECK_LDA04_q3_ed48f67.json is not PASS")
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
                      "number": int(ds.number), "pointgroup": ds.pointgroup, "n_operations": int(len(rots)),
                      "rotations_reduced": rots.tolist(), "translations": np.round(ds.translations, 12).tolist()}}
    if res["spglib"]["number"] != 9 or len(rots) != 2 or ds.pointgroup != "m":
        die(f"spglib: {res['spglib']}")
    # Cartesian operations O = L^T R L^-T (rows of L = lattice vectors; x_cart = L^T x_red)
    cart = [np.round(lat.T @ R @ np.linalg.inv(lat.T), 12) for R in rots]
    res["cartesian_operations"] = [c.tolist() for c in cart]
    want = [np.eye(3), np.diag([1.0, -1.0, 1.0])]
    if not all(any(np.allclose(c, w, atol=1e-9) for c in cart) for w in want):
        die(f"Cartesian operations are not E and the mirror diag(1,-1,1): {cart}")
    kc = {}
    for lab, (g, *_rest) in DFPT.items():
        n = "x".join(map(str, g))
        if n not in kc:
            kc[n] = S0.kgrid_symmetry(rots, list(g), [[0.0, 0.0, 0.0]])
    for lab, (g, ec, nf, nibz, nhalf, role) in DFPT.items():
        v = kc["x".join(map(str, g))]
        if (v["n_ibz_kptopt1"], v["n_half_bz_kptopt2"]) != (nibz, nhalf) or not v["closed_under_point_group"]:
            die(f"k counts {lab}: {v}")
    res["kgrids_gamma"] = kc
    return res


# ------------------------------------------------------------------------------------------------------- builders
def dfpt_input(label, ds, tail, blk, ngfft48):
    g, ecut, nfft, nibz, nk, role = DFPT[label]
    nfft = [nfft] * 3 if nfft else list(ngfft48)
    head = (f"# SA_NO3 static d, LDA (PseudoDojo NC-SR LDA v0.4 ed48f67): full DFPT (DS7, usepead 0) and PEAD (DS8, "
            f"usepead 1), E-field only; {role}\n"
            "# generated by make_q3_inputs.py --system SA_NO3 (PLAN.md 6.5 LF chi(2) pilot, Q3 salt part): datasets "
            "DS1-DS8 = inputs/step0_full.abi (md5 cc0e0e9c) unchanged (= step 1); structure block = "
            "systems/SA_NO3/03_abinit_optics/gs.abi (md5 99af1775) with only pp_dirpath and ixc changed; ABINIT 10.0.3\n")
    ks = (f"nband {NOCC}   # = nocc (168 valence electrons: H 1, C 4, N 5, O 6, S 6 with LDA v0.4), required by "
          "optdriver 5\n"
          "nbdbuf 0\n"
          f"ecut {ecut}   # Ha" + (" (production value; O and N 'normal' hint of LDA v0.4)\n" if ecut == 42 else
                                    " (ecut check, PLAN 6.3; O and N 'high' hint of LDA v0.4)\n") +
          f"ngfft {nfft[0]} {nfft[1]} {nfft[2]}   # " +
          ("= ABINIT's default grid at 42 Ha for this cell (every SA_NO3 production .abo); n1 = n2 and n3 even: "
           "maps onto itself under the Cc glide\n" if ecut == 42 else
           "= ABINIT's default grid at 48 Ha for this cell (msi dry run); n1 = n2 and n3 even\n") +
          f"ngkpt {g[0]} {g[1]} {g[2]}   # Gamma-centred; kptopt 1: {nibz} IBZ k (DS1), kptopt 2: {nk} half-BZ k\n"
          "nshiftk 1\nshiftk 0 0 0\n")
    return head + "ndtset 8\n" + ds + "\n" + blk + ks + tail


def mrgddb_input(label, ds3, route):
    return (f"{label}_{route}.ddb\nSA_NO3 LDA {label}: 2nd-order (DS4 E-field) + 3rd-order (DS{ds3}, {route}) DDB\n2\n"
            f"../dfpt/{label}o_DS4_DDB\n../dfpt/{label}o_DS{ds3}_DDB\n")


def optic_input(pbe, nbs):
    t = pbe
    for a, b in zip(OPTIC_FILES_OLD, OPTIC_FILES_NEW):
        if t.count(a) != 1:
            die(f"optic_pbe.in: {a}")
        t = t.replace(a, b)
    if t.count(" scissor    = 0.0000000000,\n") != 1 or t.count(" nband_sum  = 924\n") != 1:
        die("optic_pbe.in: scissor 0 / nband_sum 924 layout")
    t = t.replace(" nband_sum  = 924\n", f" nband_sum  = {nbs}\n")
    if OPTIC_NBS[nbs] == "m":
        old = f" num_nonlin_comp = 18,\n nonlin_comp = {','.join(ALL18)},\n"
        if t.count(old) != 1:
            die("optic_pbe.in nonlin_comp layout")
        t = t.replace(old, f" num_nonlin_comp = {len(M_ALLOWED)},\n nonlin_comp = {','.join(M_ALLOWED)},\n")
    return t


def changed(a, b):
    return S1.changed(a, b)


def build(ngfft48):
    si, src = check_sources()
    block = structure_block(src)
    blk = lda_block(block)
    lat, frac, typat, znucl, pseudos = S1.parse_block(blk)
    psp = psp_checks(znucl, pseudos)
    nelec = sum(ZION[ZNUCL_EL[znucl[t - 1]]] for t in typat)
    if nelec != NELEC or len(typat) != 48:
        die(f"nelec {nelec}, natom {len(typat)}")
    sym = symmetry_and_k(lat, frac, typat, znucl)
    ds, tail = S1.step0_parts(src["step0_full.abi"])
    files, diffs = {}, []
    for label in DFPT:
        t = dfpt_input(label, ds, tail, blk, ngfft48)
        if t.count(ds) != 1 or t.count(blk) != 1:
            die(f"{label}: dataset or structure block not present exactly once")
        ch = changed(src["step0_full.abi"], t)
        bad = [l for l in ch if not (l[1:].lstrip().startswith(ALLOWED_DFPT_DIFF) or re.match(r"^[+-]\s+-?\d", l))]
        if bad:
            die(f"{label}: lines outside the allowed keys changed vs step0_full.abi: {bad[:3]}")
        if not re.search(rf"^nband {NOCC} ", t, re.M):
            die(f"{label}: nband")
        files[f"{label}.abi"] = t
        diffs.append((f"{label}.abi vs inputs/step0_full.abi", ch))
        for route, d3 in ROUTES:
            files[f"mrgddb_{label}_{route}.in"] = mrgddb_input(label, d3, route)
            files[f"anaddb_{label}_{route}.abi"] = S0.anaddb(label, route)
    for f in IPA_SRC:
        p = src[f]
        t = p.replace(OLD_PSP, NEW_PSP).replace(OLD_IXC, NEW_IXC_Q3)
        ch = changed(p, t)
        if sorted(ch) != sorted(["-" + OLD_PSP, "+" + NEW_PSP, "-" + OLD_IXC, "+" + NEW_IXC_Q3]):
            die(f"ipa {f}: diff vs production is not exactly the two lines: {ch}")
        files[f"{IPA_REL}/{f}"] = t
        diffs.append((f"{IPA_REL}/{f} vs systems/SA_NO3/03_abinit_optics/{f} (md5 {MD5[f][:8]})", ch))
    a1 = t2_wfk_input(files[f"{IPA_REL}/nscf_ibz.abi"], Q3_HEAD, "a1", "wfk_optics_fullbz", "nscf_ibzo_WFK")
    files[f"{IPA_REL}/a1.abi"] = a1
    diffs.append((f"{IPA_REL}/a1.abi vs {IPA_REL}/nscf_ibz.abi (T2 transformation)",
                  changed(files[f"{IPA_REL}/nscf_ibz.abi"], a1)))
    for nbs in OPTIC_NBS:
        t = optic_input(src["optic_pbe.in"], nbs)
        files[f"{IPA_REL}/optic_ipa_nbs{nbs}.in"] = t
        diffs.append((f"{IPA_REL}/optic_ipa_nbs{nbs}.in vs systems/SA_NO3/03_abinit_optics/optic_pbe.in (f191bd77)",
                      changed(src["optic_pbe.in"], t)))
    files["ipa/SA_NO3/abinit_restart.py"] = src["abinit_restart.py"]
    files["ipa/SA_NO3/system_info.json"] = json.dumps({
        "note": ("LF chi(2) pilot Q3 (SA_NO3, IPA side): the step table of systems/SA_NO3/system_info.json "
                 "abinit.restart.steps for ab_gs and ab_nscf_ibz, copied verbatim, so that abinit_restart.py "
                 "(= systems/SA_NO3/abinit_restart.py, md5 b966ded6) runs the production nstep-3 chunk / restart "
                 "contract on the LDA inputs of 03_abinit_optics/ (make_q3_inputs.py)"),
        "abinit": {"restart": {"steps": src["restart_table"]}}}, indent=1) + "\n"
    for n, t in files.items():
        if "$ABI_PSPDIR" in t:
            die(f"{n}: $ABI_PSPDIR left")
        if n.endswith(".abi") and not os.path.basename(n).startswith("anaddb_"):
            if t.count(NEW_IXC_Q3) != 1 or t.count(NEW_PSP) != 1 or re.search(r"^ixc 11\b", t, re.M):
                die(f"{n}: ixc / pp_dirpath")
    return si, src, block, blk, psp, sym, files, diffs


# ---------------------------------------------------------------------------------------------------------- selftest
def selftest(src=None, files=None, block=None, blk=None, ngfft48=None):
    if src is None:
        _, src, block, blk, _, _, files, _ = build(ngfft48)
    res = {}
    gs = src["gs.abi"]
    pre = gs[:gs.index(BLOCK_START)]
    back = blk.replace(NEW_PSP, OLD_PSP).replace(NEW_IXC_Q3, OLD_IXC)
    res["gs.abi structure block reproduced from the Q3 block (two lines reversed)"] = (
        back == block and md5b((pre + back).encode()) == MD5["gs.abi"])
    for label in DFPT:
        t = files[f"{label}.abi"]
        i = t.index(BLOCK_START)
        j = t.index(f"nband {NOCC} ", i)
        res[f"{label}.abi: block reversed -> gs.abi (99af1775)"] = (
            md5b((pre + t[i:j].replace(NEW_PSP, OLD_PSP).replace(NEW_IXC_Q3, OLD_IXC)).encode()) == MD5["gs.abi"])
    for f in IPA_SRC:
        back = files[f"{IPA_REL}/{f}"].replace(NEW_PSP, OLD_PSP).replace(NEW_IXC_Q3, OLD_IXC)
        res[f"{f} reversed -> production {f} ({MD5[f][:8]})"] = md5b(back.encode()) == MD5[f]
    t2 = t2_wfk_input(src["T2K/nscf_ibz.abi"], T2_HEAD, "a1", "wfk_optics_fullbz", "nscf_ibzo_WFK")
    res["T2 transformation on KDP_a nscf_ibz.abi -> T2_KDP_a/inputs/a1.abi (39121211)"] = (
        md5b(t2.encode()) == MD5["T2K/a1.abi"])
    o = files[f"{IPA_REL}/optic_ipa_nbs924.in"]
    for a, b in zip(OPTIC_FILES_OLD, OPTIC_FILES_NEW):
        o = o.replace(b, a)
    res["optic_ipa_nbs924.in with the DDK file names -> optic_pbe.in (f191bd77)"] = md5b(o.encode()) == MD5["optic_pbe.in"]
    res["abinit_restart.py copy = systems/SA_NO3 (b966ded6)"] = (
        md5b(files["ipa/SA_NO3/abinit_restart.py"].encode()) == MD5["abinit_restart.py"])
    ok = all(res.values())
    for k, v in res.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    print(f"SELFTEST {'PASS' if ok else 'FAIL'} ({sum(res.values())}/{len(res)})")
    return ok, res


# ------------------------------------------------------------------------------------------------------------ inputs
def cmd_inputs(ngfft48):
    si, src, block, blk, psp, sym, files, diffs = build(ngfft48)
    ok, st = selftest(src, files, block, blk, ngfft48)
    if not ok:
        die("self-test failed: nothing written")
    os.makedirs(OUT, exist_ok=True)
    for n, t in files.items():
        p = os.path.join(OUT, n)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, "w") as f:
            f.write(t)
    names = sorted(files)
    with open(os.path.join(OUT, "MD5SUMS.txt"), "w") as f:
        f.write("".join(f"{md5f(os.path.join(OUT, n))}  {n}\n" for n in names))
    ipa = [n for n in names if n.startswith("ipa/SA_NO3/03_abinit_optics/")]
    with open(os.path.join(OUT, IPA_REL, "MD5SUMS.txt"), "w") as f:
        f.write("".join(f"{md5f(os.path.join(OUT, n))}  {os.path.basename(n)}\n" for n in ipa))
    with open(os.path.join(OUT, "INPUTS_DIFF.txt"), "w") as f:
        f.write("# make_q3_inputs.py --system SA_NO3: every changed line of every Q3 DFT input against its source "
                "(unified diff, no context)\n")
        for what, ch in diffs:
            f.write(f"\n== {what}: {len(ch)} changed lines\n" + "".join(ch))
    chk = {"generator": "make_q3_inputs.py --system SA_NO3", "generator_md5": md5f(os.path.abspath(__file__)),
           "sources_md5": MD5, "structure_block_md5": md5b(block.encode()), "structure_block_lda_md5": md5b(blk.encode()),
           "structure_block_change": [OLD_PSP.strip() + "  ->  " + NEW_PSP.strip(),
                                      OLD_IXC.strip() + "  ->  " + NEW_IXC_Q3.strip()],
           "frame": si["frame"]["definition"], "psp_LDA_v0.4": psp, "nelec": NELEC, "nband_dfpt": NOCC, **sym,
           "selftest": st, "ngfft48": ngfft48,
           "dfpt_inputs": {k: {"ngkpt": list(v[0]), "ecut_Ha": v[1], "ngfft": list(v[2] and [v[2]] * 3 or ngfft48),
                               "ibz_k": v[3], "half_BZ_k": v[4]} for k, v in DFPT.items()},
           "ipa_inputs": ipa, "m_allowed_components": M_ALLOWED,
           "inputs_md5": {n: md5f(os.path.join(OUT, n)) for n in names}}
    with open(os.path.join(HERE, "structure_check_q3_SA_NO3.json"), "w") as f:
        json.dump(chk, f, indent=1)
        f.write("\n")
    print(json.dumps({"spglib": {k: sym["spglib"][k] for k in ("international", "number", "pointgroup",
                                                                "n_operations")},
                      "k": {k: (v["n_ibz_kptopt1"], v["n_half_bz_kptopt2"]) for k, v in sym["kgrids_gamma"].items()},
                      "psp": {k: v["md5"][:8] for k, v in psp.items()}, "ngfft48": ngfft48}))
    print(f"wrote {len(names)} inputs + MD5SUMS.txt + INPUTS_DIFF.txt in {OUT}; structure_check_q3_SA_NO3.json")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--system", required=True, choices=SYSTEMS)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for c in ("inputs", "selftest"):
        p = sub.add_parser(c)
        p.add_argument("--ngfft48", type=int, nargs=3, default=None, metavar="N",
                       help="ngfft of the 48-Ha ecut check (ABINIT's default at 48 Ha, from the msi dry run)")
    p = sub.add_parser("jobs")
    p.add_argument("--placement", required=True, choices=("rithpc", "s6", "s6_a1"))
    p.add_argument("--after")
    a = ap.parse_args()
    if a.cmd in ("inputs", "selftest"):
        ng = a.ngfft48 or NGFFT48_DEFAULT
        if ng[0] != ng[1] or ng[2] % 2:
            die(f"ngfft48 {ng}: n1 = n2 and an even n3 are needed for the Cc glide")
        if a.cmd == "inputs":
            cmd_inputs(ng)
        else:
            ok, _ = selftest(ngfft48=ng)
            sys.exit(0 if ok else 1)
    else:
        import make_q3_jobs as J   # noqa: E402  (job files; kept separate so the inputs part stays small)
        J.cmd_jobs(a.placement, a.after)


NGFFT48_DEFAULT = [100, 100, 108]   # ABINIT 10.0.3 default at 48 Ha for this cell (msi --dry-run, 29 Nov: ec48_default_np1)

if __name__ == "__main__":
    main()
