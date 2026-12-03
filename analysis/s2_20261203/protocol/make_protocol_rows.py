#!/usr/bin/env python3
"""make_protocol_rows.py -- S2 track 'protocol' (3 Dec 2026): candidate results/summary.csv rows for the protocol
settings and acceptance criteria that the Methods, the SI and the table captions refer to ("a fixed step", "a preset
limit", "a fixed tolerance", "the code default") but could not print, because no row held them.

Stdlib only. No compute: every value is read, as written, from its authoritative source (an input of record, a script
constant, a decision record, HANDOVER/PLAN, or the Quantum ESPRESSO 7.5 source for the one code default), and every
source is pinned by md5 (table PINS). The only arithmetic is consistency checking (cell-volume ratios and element counts
for Z, (s +- 0.3 eV)/Ha for the scissor step, gap differences for delta_NC); nothing computed is written as a value.

Rows (58): Z per crystal (8); Stage-1 geometry-check criteria (4); the H-bond criterion of the descriptors and the
published-bond match tolerance (4); PDOS windows (3); scissor step and the delta_NC zero rule (2) with the raw
delta_NC of each system (8); the HSE06 screening parameter (1); the linear and SHG band-count rules (2); the (R+AR)/2
static check (1); the wfk route-check limits (6); the build-check limits (4); the local-field pilot test (1); the
route-R convergence settings (12); the SA_ClO4 band-scan counts (2).

After the independent verification (VERIFY.md, 3 Dec 2026): fixes F1 (linear band rule: which rows are relative to the
smaller count) and F2 (split-run static check: sources and the per-job caveat) and minor notes 1-9 are applied here;
no value changed (README 'Fixes after VERIFY').

Writes, in this folder: candidate_rows.csv (header = results/summary.csv line 1; csv.writer(lineterminator='\\r\\n');
ASCII; date 2026-12-03; git_commit PENDING_COMMIT), candidate_rows_map.json (row -> parsed source strings, files with
md5, rows that use it) and the row table between the ROWS markers of README.md.

Checks (every mode): md5 of every pinned source; results/summary.csv first 1333 lines md5 42d4c4f7...; the strings
quoted from the two living files (PROGRESS.md, reports/s2_20261202/S2_DEFAULTS.md: they grow, so they are checked by
string, not md5); header; every row complete and ASCII; (system, quantity) unique, not in results/summary.csv and not
in another analysis/s2_20261203/*/candidate_rows.csv; check_result.json (written by check_protocol_rows.py, an
independent route) all PASS, made by the current check script on the same pins, and its expected values equal to the
rows (same key set).

usage (paths resolved from this file):
  python3 -I make_protocol_rows.py              write candidate_rows.csv (PENDING_COMMIT), the map and README rows
  python3 -I make_protocol_rows.py --check      regenerate in memory; compare byte for byte with candidate_rows.csv
                                                (with the git_commit it carries), the map and the README row table
  python3 -I make_protocol_rows.py --commit H   --check, then verify that commit H holds every cited repository file
                                                with its md5 (and the living-file strings), then stamp git_commit = H
  python3 -I make_protocol_rows.py --list-files print every cited file with its md5 (pinned and current)
"""
import argparse
import csv
import fractions
import glob
import hashlib
import io
import json
import math
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
REL = "analysis/s2_20261203/protocol"
ARCH = "/root/sulfa-nlo-archive"
F_GEN, F_CHK, F_CHKJ = "make_protocol_rows.py", "check_protocol_rows.py", "check_result.json"
F_CSV, F_MAP, F_README, F_PINS = "candidate_rows.csv", "candidate_rows_map.json", "README.md", "pins.json"
DATE, PENDING = "2026-12-03", "PENDING_COMMIT"
SUMMARY, SUMMARY_LINES, SUMMARY_MD5 = "results/summary.csv", 1333, "b44959d4fbe66f85c48209e461465c1a"
BEGIN = "<!-- ROWS:BEGIN (written by make_protocol_rows.py; do not edit by hand) -->"
END = "<!-- ROWS:END -->"
QE_URL = "https://gitlab.com/QEF/q-e/-/raw/qe-7.5/"
QE_SRC = {"INPUT_PW.def": "PW/Doc/INPUT_PW.def", "dft_setting_routines.f90": "XClib/dft_setting_routines.f90",
          "qe_dft_list.f90": "XClib/qe_dft_list.f90", "input_parameters.f90": "Modules/input_parameters.f90",
          "input.f90": "PW/src/input.f90", "qe_version.h": "include/qe_version.h"}
BOHR_A = 0.529177210903  # CODATA 2018, only for the Z volume-ratio check and the A^-1 note of the screening row

SYS8 = ["KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH", "SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4"]
Z_ORDER = ["SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4", "KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH"]
COD = {"SA_Cl": "2226098", "SA_SO4": "2237608", "SA_NO3": "1577091", "SA_H2PO4": "2239894", "SA_ClO4": "2238404",
       "KDP_a_Fdd2": "1008193", "KDP_b_ice": "9010000", "KDP_c_midH": "9010000"}
EC_ID = {"SA_Cl": "SA_Cl", "SA_SO4": "SA_SO4", "SA_NO3": "SA_NO3", "SA_H2PO4": "SA_H2PO4", "SA_ClO4": "SA_ClO4",
         "KDP_b_ice": "KDP", "KDP_c_midH": "KDP", "KDP_a_Fdd2": None}
CLO4_COMP = ["shg112_lin22", "shg123_lin11", "shg211_lin33", "shg213_lin12", "shg222_lin23", "shg233_lin13", "shg312",
             "shg323"]
KDPB_COMP = ["lin11", "lin12", "lin13", "lin22", "lin23", "lin33", "shg123", "shg213", "shg312"]
VARIANTS = ["", "_plus300meV", "_minus300meV"]
RR = "results/conv"
RR_ARCH = {"KDP_c_midH": ARCH + "/v1_final/runs/conv", "SA_H2PO4": ARCH + "/r5_runs/conv"}
HSE_DIR = "validation/hse_nc_crosscheck"
HSE_OUT = {"SA_Cl": "hse_nc_e90.seg0-3.out", "SA_SO4": "hse_nc_e90.seg0-5.out"}
A8_W1 = "validation/optic1083/a8/W1_RESULT.md"  # SA_ClO4 split runs: whole-root static check (wave 1)
A8_ROOT = ["validation/optic1083/a8/w1/static_root.txt", "validation/optic1083/a8/w2/out/static_root.txt"]
A8_RB, A8_SR = "validation/optic1083/a8/w2/A9_RUNBOOK.md", "validation/optic1083/a8/scripts/static_root.py"
BCL = [f"results/stage3/{s}/msi_reruns_ar1083/band_check_linear.json" for s in ("SA_Cl", "SA_SO4")]
LIVING = {
    "PROGRESS.md": [
        "| 2026-10-30 | KDP_c, SA_NO3, SA_ClO4 | 1 DECISION |",
        "SA_ClO4 heavy RMSD 0.107 A (all from the ClO4- anion; cation 0.080 A)",
        "| 2026-10-30 | SA_Cl | 1 DECISION |",
        "\"SA_CI accept\": PBE+D3(BJ) geometry accepted (heavy RMSD 0.130 A",
        "Anantha: \"1 accept\": PBE+D3(BJ) geometry accepted (heavy RMSD 0.116 A;",
        "\"1. I will take your recommendation\" = rulings 1A + 2A",
        "2A: SA_Cl linear optics converged at 1632 bands by the HANDOVER Stage-3 rule (1224 → 1632 Re ε 0.50 % < 1 %)",
        "Approved per the recommendations: §7.2 (a)",
    ],
    "reports/s2_20261202/S2_DEFAULTS.md": [
        "H bonds: D···A ≤ 3.2 Å, H···A ≤ 2.5 Å, ∠D–H···A ≥ 120°, Cl⁻ the only Cl acceptor",
        "window 0.5 eV from the VBM / CBM (0.2 and 1.0 eV as sensitivity)",
    ],
}


def stop(msg):
    sys.exit("STOP: " + msg)


def md5b(b):
    return hashlib.md5(b).hexdigest()


def absp(path):
    return path if os.path.isabs(path) else os.path.join(REPO, path)


def md5f(path):
    with open(absp(path), "rb") as fh:
        return md5b(fh.read())


def read_csv_text(text):
    return list(csv.reader(io.StringIO(text, newline="")))


# ------------------------------------------------------------------------------------------------ cited files
def scissor_inputs(sid):
    """(repo copy or None, archived run input) for the base, +0.3 eV and -0.3 eV optic inputs of one system"""
    out = []
    if sid in ("KDP_a_Fdd2", "KDP_c_midH", "SA_NO3", "SA_H2PO4"):
        arch = {"KDP_a_Fdd2": "piserver/ar1083/KDP_a_Fdd2", "KDP_c_midH": "piserver/ar1083/KDP_c_midH",
                "SA_NO3": "skdt/s1/ar1083/SA_NO3", "SA_H2PO4": "msi/ar1083/SA_H2PO4"}[sid]
        for v in VARIANTS:
            n = f"optic_hse{v}.in"
            out.append((v, f"results/stage3/{sid}/production_ar1083/{n}", f"{ARCH}/{arch}/production_ar1083/{n}"))
    elif sid == "KDP_b_ice":
        for v in VARIANTS:
            for c in KDPB_COMP:
                n = f"optic_hse{v}_{c}.in"
                out.append((v, f"results/stage3/{sid}/production_ar1083/{n}",
                            f"{ARCH}/piserver/ar1083/KDP_b_ice/production_ar1083/{n}"))
    elif sid == "SA_ClO4":
        for v in VARIANTS:
            for c in CLO4_COMP:
                n = f"optic_hse{v}_nbs2024_{c}.in"
                out.append((v, f"results/stage3/SA_ClO4/a8_ar1083/{n}",
                            f"{ARCH}/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse{v}_nbs2024/{n}"))
    else:
        for v in VARIANTS:
            out.append((v, None, f"{ARCH}/msi/v4_reruns/{sid}/run/optic_hse{v}/optic_hse{v}.in"))
    return out


def clo4_scan_inputs(nb):
    return [(f"results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs{nb}_{c}.in",
             f"{ARCH}/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs{nb}/optic_hse_nbs{nb}_{c}.in")
            for c in CLO4_COMP]


def hse_files(sid):
    d = f"{HSE_DIR}/{sid}"
    ins = [f"{d}/hse_nc_e90.in"] + ([f"{d}/hse_nc_e90.restart.in"] if os.path.isfile(absp(f"{d}/hse_nc_e90.restart.in"))
                                    else [])
    return ins, f"{d}/{HSE_OUT.get(sid, 'hse_nc_e90.out')}"


def rr_files():
    out = {}
    for sid, tests in (("KDP_c_midH", ("k45", "ecut48", "ecut52", "broad")), ("SA_H2PO4", ("k45", "ecut48", "ecut52"))):
        for t in tests:
            for f in ("gs.abi", "nscf_fullbz.abi"):
                out.setdefault(sid, []).append(f"{RR_ARCH[sid]}/{t}/{sid}/03_abinit_optics/{f}")
    return out


def cited_files():
    f = ["structures/expected_cells.csv", "structures/ordered/KDP_a_Fdd2.cif", "HANDOVER.md", "PLAN.md",
         "reports/PLAN_2026-11-16_decisions.md", "scripts/compare_to_xrd.py", "scripts/stage1_summary_rows.py",
         "scripts/scissor.py", "analysis/s2_20261202/descriptors/struct_descriptors_s2.py",
         "analysis/s2_20261202/descriptors/out/struct_descriptors_s2.json", "analysis/s2_20261202/pdos/pdos_fragments.py",
         "analysis/s2_20261202/pdos/out/pdos_fragments.json",
         "reports/decisions/2026-11-27_rulings_SA_ClO4_phonons_SA_Cl_bands.md", "reports/decisions/2026-12-01_G8_ruling.md",
         "reports/decisions/2026-11-29_DECISIONS.md", "reports/decisions/2026-11-29_rulings_phonons_pyscf_lf.md",
         "validation/optic1083/RERUN_CHECKS.md", "validation/optic1083/reruns/check_rerun.py",
         "validation/optic1083/RESULT.md", "validation/optic1083/RESULT_piserver_arm64.md",
         "validation/optic_wfk_route/RESULT.md", "reference/plan_research_2026-11-14/efficiencies.md"]
    f += [f"structures/raw/{c}.cif" for c in sorted(set(COD.values()))]
    f += [f"results/stage1/{s}/relax_fixedcell.out" for s in SYS8]
    f += [f"results/stage2/{s}/scissor_nc.json" for s in SYS8]
    for s in SYS8:
        for v, r, a in scissor_inputs(s):
            f += ([r] if r else []) + [a]
        ins, out = hse_files(s)
        f += ins + [out]
    for nb in (1012, 1518):
        for r, a in clo4_scan_inputs(nb):
            f += [r, a]
    f += [f"{RR}/compare_{n}.json" for n in ("KDP_c_k", "KDP_c_ecut", "KDP_c_broadening", "SA_H2PO4_k",
                                               "SA_H2PO4_ecut")]
    f += [f"{RR}/k45/{s}/optic_pbe.log" for s in ("KDP_c_midH", "SA_H2PO4")]
    f += [f"{RR}/{t}/{s}/gs.abo" for t in ("ecut48", "ecut52") for s in ("KDP_c_midH", "SA_H2PO4")]
    f += [f"{RR}/{t}/{s}/optic_pbe.in" for t, s in (("k45", "KDP_c_midH"), ("k45", "SA_H2PO4"), ("ecut48", "KDP_c_midH"),
                                                     ("ecut52", "KDP_c_midH"), ("ecut48", "SA_H2PO4"),
                                                     ("ecut52", "SA_H2PO4"), ("broad", "KDP_c_midH"))]
    f += [f"{RR}/broad/KDP_c_midH/optic_pbe_b0p001.in", f"{RR}/broad/KDP_c_midH/optic_pbe_b0p004.in"]
    for v in rr_files().values():
        f += v
    f += [f"{REL}/sources/qe-7.5/{n}" for n in QE_SRC]
    f += [A8_W1] + A8_ROOT + [A8_RB, A8_SR] + BCL  # added after VERIFY (F1, F2)
    seen, out = set(), []
    for x in f:
        if x not in seen:
            seen.add(x)
            out.append(x)
    return out


# ------------------------------------------------------------------------------------------------ pins
def load_pins():
    p = os.path.join(HERE, F_PINS)
    if not os.path.isfile(p):
        stop(f"{F_PINS} missing")
    if md5f(p) != PINS_MD5:
        stop(f"{F_PINS}: md5 {md5f(p)} != pinned {PINS_MD5}")
    pins = json.load(open(p))
    want = cited_files()
    if sorted(pins) != sorted(want):
        stop(f"{F_PINS}: file list differs from cited_files() ({len(pins)} vs {len(want)})")
    bad = [f"{k}: {md5f(k)} != {m}" for k, m in pins.items() if md5f(k) != m]
    if bad:
        stop("pinned sources changed:\n" + "\n".join(bad))
    return pins


PINS_MD5 = "79a9a9d71cac0dafe5d1818347d7cb86"


def txt(path):
    return open(absp(path), encoding="utf-8").read()


def grab(path, pat, flags=0, n=1):
    m = re.search(pat, txt(path), flags)
    if not m:
        stop(f"{path}: pattern {pat!r} not found")
    return m.group(n) if isinstance(n, int) else m.groups()


def must(path, s):
    if s not in txt(path):
        stop(f"{path}: expected text {s!r} not found")
    return s


def living_checks():
    for p, ss in LIVING.items():
        for s in ss:
            must(p, s)


# ------------------------------------------------------------------------------------------------ summary.csv
def summary():
    raw = open(os.path.join(REPO, SUMMARY), "rb").read()
    lines = raw.splitlines(keepends=True)
    if len(lines) < SUMMARY_LINES or md5b(b"".join(lines[:SUMMARY_LINES])) != SUMMARY_MD5:
        stop(f"{SUMMARY}: first {SUMMARY_LINES} lines do not have md5 {SUMMARY_MD5}")
    rows = read_csv_text(raw.decode())
    return rows


SROWS = None


def L(system, quantity):
    """line number (1-based, header = line 1) of a row of results/summary.csv"""
    hits = [i for i, r in enumerate(SROWS[1:], start=2) if len(r) >= 2 and r[0] == system and r[1] == quantity]
    if len(hits) != 1:
        stop(f"summary.csv: ({system}, {quantity}) found {len(hits)} times")
    return hits[0]


def rows_where(pred):
    return [(i, r) for i, r in enumerate(SROWS[1:], start=2) if len(r) >= 9 and pred(r)]


def lrange(ls):
    ls = sorted(ls)
    out, a = [], None
    for i, x in enumerate(ls):
        if a is None:
            a = x
        if i + 1 == len(ls) or ls[i + 1] != x + 1:
            out.append(f"L{a}" if a == x else f"L{a}-L{x}")
            a = None
    return ", ".join(out)


# ------------------------------------------------------------------------------------------------ parsers
def cif_fields(path):
    t = txt(path)

    def one(tag):
        m = re.search(r"^" + re.escape(tag) + r"\s+(.+?)\s*$", t, re.M)
        if not m:
            stop(f"{path}: {tag} missing")
        return m.group(1).strip().strip("'\"")

    num = lambda s: float(re.sub(r"\(\d+\)$", "", s))
    sg = None
    for tag in ("_symmetry_space_group_name_H-M", "_space_group_name_H-M_alt"):
        m = re.search(r"^" + re.escape(tag) + r"\s+'?([^'\n]+?)'?\s*$", t, re.M)
        if m:
            sg = m.group(1).strip()
            break
    cell = [num(one(f"_cell_length_{x}")) for x in "abc"] + [num(one(f"_cell_angle_{x}")) for x in
                                                             ("alpha", "beta", "gamma")]
    return dict(Z=one("_cell_formula_units_Z"), formula=one("_chemical_formula_sum"), cell=cell, sg=sg)


def formula_counts(f):
    out = {}
    for tok in f.split():
        m = re.fullmatch(r"([A-Z][a-z]?)(\d*)", tok)
        if not m:
            stop(f"formula token {tok!r}")
        out[m.group(1)] = out.get(m.group(1), 0) + int(m.group(2) or 1)
    return out


def cell_volume(a, b, c, al, be, ga):
    ca, cb, cg = (math.cos(math.radians(x)) for x in (al, be, ga))
    return a * b * c * math.sqrt(1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg)


def qe_final(path):
    t = txt(path)
    vol = float(grab(path, r"unit-cell volume\s*=\s*([0-9.]+) \(a\.u\.\)\^3"))
    nat = int(grab(path, r"number of atoms/cell\s*=\s*(\d+)"))
    i, j = t.find("Begin final coordinates"), t.find("End final coordinates")
    if i < 0 or j < i:
        stop(f"{path}: no final coordinates block")
    blk = t[i:j].split("ATOMIC_POSITIONS", 1)[1].splitlines()[1:]
    cnt = {}
    for ln in blk:
        p = ln.split()
        if len(p) >= 4 and re.fullmatch(r"[A-Z][a-z]?\d*", p[0]):
            el = re.sub(r"\d+$", "", p[0])
            cnt[el] = cnt.get(el, 0) + 1
    if sum(cnt.values()) != nat:
        stop(f"{path}: final block has {sum(cnt.values())} atoms, header {nat}")
    return vol, nat, cnt


def fortran_param(path, key):
    return grab(path, r"^\s*" + re.escape(key) + r"\s*=\s*([^,\n]+?),?\s*$", re.M)


def ec_rows():
    rows = read_csv_text(txt("structures/expected_cells.csv"))
    return {r[0]: dict(zip(rows[0], r)) for r in rows[1:]}


# ------------------------------------------------------------------------------------------------ rows
def build(commit, pins):
    global SROWS
    SROWS = summary()
    living_checks()
    GEN_MD5 = md5f(os.path.join(HERE, F_GEN))
    CHK_MD5 = md5f(os.path.join(HERE, F_CHK))
    m8 = lambda p: pins[p][:8]
    S = lambda p, origin="repo": f"{p} (md5 {m8(p)}; {origin})"
    HEAD = {"protocol": "PROTOCOL ROW (S2 track 'protocol': a setting or acceptance criterion that the Methods, SI and "
                        "captions refer to, so that they print only rows; the value as written in its source, no new "
                        "compute)",
            "input": "INPUT SETTING (S2 track 'protocol': a setting of the calculations that the Methods or SI refer "
                     "to, so that they print only rows; the value as written in the input or code of record, no new "
                     "compute)",
            "structure": "STRUCTURE ROW (S2 track 'protocol': a crystallographic count that Table 1 refers to; the value "
                         "as written in structures/expected_cells.csv or the CIF, checked against the geometry of "
                         "record, no new compute)",
            "measured": "MEASURED ROW (S2 track 'protocol': an S1 output field that the delta_NC rule is applied to, "
                        "read as recorded, no new compute)"}
    TAIL = (f"generator {REL}/{F_GEN} (md5 {GEN_MD5[:8]}; Pi, stdlib), independent check {REL}/{F_CHK} (md5 "
            f"{CHK_MD5[:8]}); sources, checks and the sentence each row is meant for: {REL}/README.md")
    rows, rmap = [], []

    def add(system, quantity, value, unit, lot, source, note, files, parsed, used_by, target):
        kind = ("structure" if quantity.startswith("Z_") else "measured" if quantity == "delta_NC_raw" else
                "input" if quantity.startswith("input_") else "protocol")
        r = [system, quantity, value, unit, lot, source, DATE, commit, note + "; " + HEAD[kind] + "; " + TAIL]
        rows.append(r)
        rmap.append(dict(system=system, quantity=quantity, value=value, unit=unit,
                         files={("A:" if os.path.isabs(p) else "R:") + p: pins[p] for p in files},
                         parsed=parsed, used_by_rows=used_by, target=target))

    # ---------------------------------------------------------------- 1. Z per crystal
    EC = ec_rows()
    for sid in Z_ORDER:
        cifp = f"structures/raw/{COD[sid]}.cif"
        cf = cif_fields(cifp)
        fu = formula_counts(cf["formula"])
        nfu = sum(fu.values())
        files = ["structures/expected_cells.csv", cifp, f"results/stage1/{sid}/relax_fixedcell.out"]
        if EC_ID[sid]:
            ec = EC[EC_ID[sid]]
            z = ec["Z"]
            if z != cf["Z"]:
                stop(f"{sid}: expected_cells Z {z} != CIF Z {cf['Z']}")
            if int(ec["atoms_per_cell"]) != int(z) * nfu:
                stop(f"{sid}: expected_cells atoms_per_cell {ec['atoms_per_cell']} != Z x {nfu}")
            sg = ec["space_group"]
            zsrc = (f"Z = {z} in structures/expected_cells.csv (row '{EC_ID[sid]}', Z column; atoms_per_cell "
                    f"{ec['atoms_per_cell']} = {z} x {nfu}) and in the CIF (_cell_formula_units_Z {cf['Z']})")
        else:
            z = cf["Z"]
            o = cif_fields("structures/ordered/KDP_a_Fdd2.cif")
            if o["Z"] != z or formula_counts(o["formula"]) != {k: v * int(z) for k, v in fu.items()}:
                stop("KDP_a ordered CIF Z/formula disagree with COD 1008193")
            files.append("structures/ordered/KDP_a_Fdd2.cif")
            sg = re.sub(r"\s+S$", "", cf["sg"]).replace(" ", "")
            if sg != "Fdd2":
                stop(f"KDP_a space group {sg}")
            zsrc = (f"structures/expected_cells.csv lists only the I-42d cell (row 'KDP', Z 4) and names COD 1008193 for "
                    f"model a; Z = {z} from the CIF (_cell_formula_units_Z {cf['Z']}) and from "
                    f"structures/ordered/KDP_a_Fdd2.cif (md5 {m8('structures/ordered/KDP_a_Fdd2.cif')}; Z {o['Z']}, "
                    f"'{o['formula']}')")
        vol, nat, cnt = qe_final(f"results/stage1/{sid}/relax_fixedcell.out")
        vc = cell_volume(*cf["cell"]) / BOHR_A ** 3
        ratio = vc / vol
        mult = round(ratio)
        if abs(ratio - mult) > 1e-4 * mult:
            stop(f"{sid}: CIF/relaxed volume ratio {ratio}")
        if {k: v * mult for k, v in cnt.items()} != {k: v * int(z) for k, v in fu.items()}:
            stop(f"{sid}: element counts {cnt} x {mult} != {z} x {fu}")
        cell_word = {1: "the conventional cell itself", 2: "half the conventional cell (primitive cell of the centred "
                     "lattice)", 4: "a quarter of the conventional cell (primitive cell of the F lattice)"}[mult]
        cnt_s = " ".join(f"{k}{cnt[k]}" for k in sorted(cnt))
        lot = (f"experimental crystal structure (COD {COD[sid]}, space group {sg}; structure reference as "
               f"structures/expected_cells.csv); atom-count check on the PBE+D3(BJ) fixed-cell geometry of record at "
               f"the experimental cell (Quantum ESPRESSO pw.x, results/stage1)")
        if sid in ("KDP_b_ice", "KDP_c_midH"):
            lot += "; ordered-proton model of the I-42d structure in the same cell (structures/ordered)"
        note = (f"formula units per conventional cell of the experimental structure; formula unit '{cf['formula']}' "
                f"({nfu} atoms) as the CIF _chemical_formula_sum; {zsrc}; check against the geometry of record: "
                f"results/stage1/{sid}/relax_fixedcell.out has {nat} atoms ({cnt_s}, final coordinates) in "
                f"{vol:.4f} bohr^3, {cell_word} (CIF cell {vc:.4f} bohr^3, ratio {ratio:.6f}); {cnt_s} x {mult} = "
                f"{z} x {cf['formula'].replace(' ', '')}: PASS; for Table 1 (a Z entry per crystal) and the SI "
                f"structure table")
        add(sid, "Z_formula_units_per_conventional_cell", z, "-", lot,
            " + ".join([S("structures/expected_cells.csv", "repo; Z column"), S(cifp, f"repo; COD {COD[sid]}"),
                        S(f"results/stage1/{sid}/relax_fixedcell.out", "repo; atom-count check")]),
            note, files, dict(Z=z, cif_Z=cf["Z"], formula=cf["formula"], nat=nat, vol_bohr3=vol, ratio=round(ratio, 6)),
            [], "Table 1 (Z), SI structure table")

    # ---------------------------------------------------------------- 2. geometry check (Stage 1)
    H = "HANDOVER.md"
    rmsd_lim, da_tol = grab(H, r"heavy-atom RMSD < (\d\.\d+) Å, every H-bond D···A within "
                               r"(\d\.\d+) Å of X-ray", n=None)
    must("scripts/compare_to_xrd.py", f"heavy RMSD < {rmsd_lim} A,\nD...A within {da_tol} A, no proton transfer")
    must("scripts/stage1_summary_rows.py", f"criterion < {rmsd_lim} A (PLAN 5)")
    must("scripts/stage1_summary_rows.py", f'abs(h["DA_model"] - h["DA_ref"]) <= {da_tol} + 1e-9')
    ha_set, ang_set = grab("scripts/compare_to_xrd.py", r"if dHA < (\d\.\d+) and ang > (\d+):", n=None)
    rm = rows_where(lambda r: r[1].startswith("heavy_RMSD_vs_xray_"))
    over = [f"{r[0]} {r[1].replace('heavy_RMSD_vs_xray_', '')} {r[2]} A (L{i})" for i, r in rm
            if float(r[2]) >= float(rmsd_lim)]
    b88_in = [f"{r[0]} {r[2]} A (L{i})" for i, r in rm if r[1].endswith("_optB88") and float(r[2]) < float(rmsd_lim)]
    SALTS = ("SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4")
    hb = rows_where(lambda r: r[1].startswith(f"hbonds_DA_within_{da_tol}A_"))
    geo_lot = ("protocol: Stage-1 geometry check of the fixed-cell relaxations against the experimental structure "
               "(scripts/compare_to_xrd.py; PBE+D3(BJ) geometry of record and optB88-vdW sensitivity)")
    geo_files = [H, "scripts/compare_to_xrd.py", "scripts/stage1_summary_rows.py"]
    acc = ("each accepted by Anantha as the geometry of record: SA_ClO4 on 30 Oct 2026 with KDP_c and SA_NO3 (PROGRESS.md "
           "L103: 'all from the ClO4- anion; cation 0.080 A'), SA_Cl on 30 Oct (L133) and SA_SO4 on 31 Oct (L177, "
           "'1 accept'); PROGRESS.md is a living file, these entries are checked by string")
    add("all", "protocol_geometry_check_heavy_atom_RMSD_limit", rmsd_lim, "A", geo_lot,
        " + ".join([S(H, "repo; Stage 1 'Accept if compare_to_xrd.py gives'"), S("scripts/compare_to_xrd.py"),
                    S("scripts/stage1_summary_rows.py")]),
        f"Stage-1 acceptance target: heavy-atom (non-H) RMSD from the experimental positions < {rmsd_lim} A (strict), "
        f"after removing the free origin shift along polar directions (compare_to_xrd.py docstring); HANDOVER Stage 1 "
        f"'heavy-atom RMSD < {rmsd_lim} A, every H-bond D...A within {da_tol} A of X-ray, no proton transfer'; the RMSD "
        f"rows ({lrange([i for i, _ in rm])}) carry 'criterion < {rmsd_lim} A (PLAN 5)' in their notes; at or over the "
        f"limit: {'; '.join(over)}; {acc}; optB88-vdW sensitivity relaxations within it: {'; '.join(b88_in)}",
        geo_files, dict(handover=rmsd_lim), [i for i, _ in rm], "Section 3.1 (RMSD criterion), Table S-geometry caption")
    add("all", "protocol_geometry_check_hbond_DA_tolerance", da_tol, "A", geo_lot,
        " + ".join([S("scripts/stage1_summary_rows.py", "repo; the count"), S(H, "repo; Stage 1"),
                    S("scripts/compare_to_xrd.py")]),
        f"an H bond counts as reproduced when |D...A(relaxed) - D...A(X-ray)| <= {da_tol} A (inclusive; both distances "
        f"rounded to 0.001 A by compare_to_xrd.py; stage1_summary_rows.py '<= {da_tol} + 1e-9'); counted over the H "
        f"bonds that compare_to_xrd.py finds in BOTH structures under its own set definition (rows "
        f"protocol_geometry_check_hbond_set_HA_max and _angle_min: N/O-H...O/N/Cl, H...A < {ha_set} A, angle > "
        f"{ang_set} deg, covalent 1-2/1-3 contacts excluded), per cell; the agreement rows hbonds_DA_within_{da_tol}A_* "
        f"({lrange([i for i, _ in hb])}) are these counts; not the descriptor criterion of rows protocol_hbond_criterion_*; "
        f"HANDOVER asked for every bond within the tolerance; among the five salts only "
        f"{', '.join(f'{r[0]} {r[2]} (L{i})' for i, r in hb if r[0] in SALTS and r[1].endswith('PBE+D3(BJ)') and len(set(r[2].split('/'))) == 1)} "
        f"met it with PBE+D3(BJ) (the geometries were accepted as the RMSD row states)",
        geo_files, dict(handover=da_tol), [i for i, _ in hb], "Table 1 note b, Section 3.1, Table S-geometry, SI H-bond paragraph")
    add("all", "protocol_geometry_check_hbond_set_HA_max", ha_set, "A", geo_lot,
        S("scripts/compare_to_xrd.py", "repo; hbonds(): 'if dHA < 2.6 and ang > 120'"),
        f"H...A upper limit (strict <) of the H-bond set over which the D...A agreement counts are taken (row "
        f"protocol_geometry_check_hbond_DA_tolerance): donors N and O (H bonded to its nearest heavy atom), acceptors O, "
        f"N and Cl, 1-2/1-3 covalent contacts excluded, image-aware; it defines the denominators of rows "
        f"{lrange([i for i, _ in hb])}; differs from the descriptor criterion (H...A <= 2.5 A and D...A <= 3.2 A)",
        ["scripts/compare_to_xrd.py"], dict(compare_to_xrd=ha_set), [i for i, _ in hb], "Table 1 note b, Table S-geometry caption")
    add("all", "protocol_geometry_check_hbond_set_angle_min", ang_set, "deg", geo_lot,
        S("scripts/compare_to_xrd.py", "repo; hbonds(): 'if dHA < 2.6 and ang > 120'"),
        f"D-H...A angle lower limit (strict >) of the H-bond set of the Stage-1 D...A agreement counts (rows "
        f"{lrange([i for i, _ in hb])}); same set as row protocol_geometry_check_hbond_set_HA_max",
        ["scripts/compare_to_xrd.py"], dict(compare_to_xrd=ang_set), [i for i, _ in hb], "Table 1 note b, Table S-geometry caption")

    # ---------------------------------------------------------------- 3. descriptor H-bond criterion
    D = "analysis/s2_20261202/descriptors/struct_descriptors_s2.py"
    DJ = "analysis/s2_20261202/descriptors/out/struct_descriptors_s2.json"
    hb_ang = grab(D, r"^HB_ANGLE = (\d+\.\d+)$", re.M)
    hb_da, hb_ha = grab(D, r"^HB_DA_MAX, HB_HA_MAX = (\d\.\d+), (\d\.\d+)\s+# criterion of record \(D-9\)", re.M, n=None)
    match_tol = grab(D, r"np\.linalg\.norm\(\(np\.array\(u\[\"A_target_frac\"\]\) - fA\) @ raw\[\"lat\"\]\) < (\d\.\d+)\]")
    must(D, f"same H and A labels, A within\n    {match_tol} A of the published acceptor position")
    crit = json.load(open(absp(DJ)))["criteria"]["strict"]
    if crit != f"D...A <= {hb_da} A, H...A <= {hb_ha} A, angle D-H...A >= {hb_ang} deg":
        stop(f"{DJ}: criteria.strict {crit!r}")
    ang_v = hb_ang[:-2] if hb_ang.endswith(".0") else hb_ang
    dsc = rows_where(lambda r: f"DA{hb_da}_HA{hb_ha}_{ang_v}deg" in r[1])
    pub = rows_where(lambda r: r[1].startswith(f"hbonds_published_identity_matched_DA{hb_da}_HA{hb_ha}_{ang_v}deg"))
    d_lot = ("protocol: structural descriptors of the geometry of record (PBE+D3(BJ) positions in the experimental cell; "
             "analysis/s2_20261202/descriptors, S2 default D-9)")
    d_src = " + ".join([S(D, "repo; constants HB_DA_MAX, HB_HA_MAX, HB_ANGLE"),
                        S(DJ, "repo; criteria.strict; piserver run")])
    d_files = [D, DJ]
    d_used = [i for i, _ in dsc]
    d9 = ("criterion of record D-9 (reports/s2_20261202/S2_DEFAULTS.md, a living file, checked by string: 'H bonds: "
          "D...A <= 3.2 A, H...A <= 2.5 A, angle D-H...A >= 120 deg, Cl- the only Cl acceptor')")
    add("all", "protocol_hbond_criterion_DA_max", hb_da, "A", d_lot, d_src,
        f"donor-acceptor distance upper limit (inclusive <=) of the geometric H-bond criterion (N/O-H...A; acceptors all "
        f"O, the sulfonamide N and Cl- only); {d9}; the limit labels the rows *_DA{hb_da}_HA{hb_ha}_{ang_v}deg_* "
        f"({lrange(d_used)})",
        d_files, dict(script=hb_da, json=crit), d_used, "Methods H-bond sentence, SI H-bond paragraph, Table S-hbonds caption")
    miss = []  # the two published bonds the criterion misses: fail on the angle only (their notes)
    for s_ in ("SA_ClO4", "SA_SO4"):
        i_ = L(s_, f"hbonds_published_identity_matched_DA{hb_da}_HA{hb_ha}_{ang_v}deg_optgeom")
        mm = re.search(r"is not an H-bond of the model under the criterion: model H\.\.\.A (\d\.\d+), D\.\.\.A (\d\.\d+) A, "
                       r"angle (\d+\.\d+) deg", SROWS[i_ - 1][8])
        if not mm or not (float(mm.group(1)) <= float(hb_ha) and float(mm.group(2)) <= float(hb_da) and
                          float(mm.group(3)) < float(hb_ang)):
            stop(f"L{i_}: missed published bond does not fail on the angle only")
        miss.append(f"L{i_} {s_} {SROWS[i_ - 1][2]}: model angle {mm.group(3)} deg, H...A {mm.group(1)} A and D...A "
                    f"{mm.group(2)} A within the limits")
    add("all", "protocol_hbond_criterion_HA_max", hb_ha, "A", d_lot, d_src,
        f"H...acceptor distance upper limit (inclusive <=) of the geometric H-bond criterion; {d9}; label of rows "
        f"{lrange(d_used)}", d_files, dict(script=hb_ha, json=crit), d_used,
        "Methods H-bond sentence, SI H-bond paragraph, Table S-hbonds caption")
    add("all", "protocol_hbond_criterion_angle_min", ang_v, "deg", d_lot, d_src,
        f"D-H...A angle lower limit (inclusive >=; written {hb_ang} in the script) of the geometric criterion and of the "
        f"Bondi-sum sensitivity criterion; {d9}; label of rows {lrange(d_used)}; the two published bonds the criterion "
        f"misses fail it on this angle only (as the notes of those rows give): {'; '.join(miss)}", d_files,
        dict(script=hb_ang, json=crit), d_used, "Methods H-bond sentence, SI H-bond paragraph, Section 3.1")
    add("all", "protocol_hbond_published_match_acceptor_tolerance", match_tol, "A", d_lot,
        S(D, "repo; match_published()"),
        f"a published N/O-H...A bond (asymmetric unit of the structure paper) is matched to a symmetry-unique bond of the "
        f"relaxed structure when the H and A labels are equal and the model acceptor lies within {match_tol} A (strict <) "
        f"of the published acceptor position (symmetry operation and translation of the paper applied, relative to the "
        f"asymmetric-unit H); a double match stops the script; used by rows "
        f"hbonds_published_identity_matched_* ({lrange([i for i, _ in pub])}); a matching tolerance, not a "
        f"distance agreement (that is protocol_geometry_check_hbond_DA_tolerance)",
        [D], dict(script=match_tol), [i for i, _ in pub], "Table 1 note e, Section 3.1, Table S-hbonds")

    # ---------------------------------------------------------------- 4. PDOS windows
    P = "analysis/s2_20261202/pdos/pdos_fragments.py"
    PJ = "analysis/s2_20261202/pdos/out/pdos_fragments.json"
    win = [w.strip() for w in grab(P, r"^WINDOWS = \[([^\]]+)\]$", re.M).split(",")]
    if json.load(open(absp(PJ)))["windows_eV"] != [float(w) for w in win] or len(win) != 3:
        stop(f"{PJ}: windows_eV differ from {win}")
    pd = {w: rows_where(lambda r, w=w: "PDOS" in r[1] and f"_{w}eV_" in r[1]) for w in win}
    for k, (w, tag, what) in enumerate(zip(win, ("W1_narrow", "W2_primary", "W3_wide"),
                                           ("narrow (sensitivity)", "primary", "wide (sensitivity)"))):
        add("all", f"protocol_pdos_window_{tag}", w, "eV",
            "protocol: fragment PDOS of the band edges (PBE, Quantum ESPRESSO projwfc.x; analysis/s2_20261202/pdos, "
            "S2 default D-12)",
            " + ".join([S(P, "repo; WINDOWS"), S(PJ, "repo; windows_eV; piserver run")]),
            f"{what} window width W: the valence-band share integrates from E_VBM - W to mid-gap, the conduction-band share "
            f"from mid-gap to E_CBM + W (energy zero = the VBM of the DOS run); WINDOWS = [{', '.join(win)}] in the "
            f"script and windows_eV in its output; S2 default D-12 (S2_DEFAULTS.md, living file, checked by string: "
            f"'window 0.5 eV from the VBM / CBM (0.2 and 1.0 eV as sensitivity)'); label of {len(pd[w])} PDOS rows "
            f"({lrange([i for i, _ in pd[w]])})",
            [P, PJ], dict(script=w), [i for i, _ in pd[w]], "Methods PDOS paragraph, SI S-sec:pdos, Table S-pdos caption")

    # ---------------------------------------------------------------- 5. scissor step and delta_NC rule
    SC = "scripts/scissor.py"
    step = grab(SC, r"^D03_EV = (\d\.\d+)\s+# the \+-0\.3 eV scissor variants", re.M)
    rule = grab(SC, r"^NC_RULE_EV = (\d\.\d+)\s+# PLAN 2026-11-16 §1", re.M)
    ha_ev = float(grab(SC, r"^HA_EV = ([0-9.]+)", re.M))
    must(H, "scissor ±0.3 eV")
    PL = "reports/PLAN_2026-11-16_decisions.md"
    must(PL, f"**Rule: |δ_NC| < {rule} eV counts as 0.**")
    sc_files = [SC, H, PL]
    per, rec = [], {}
    for sid in SYS8:
        j = json.load(open(absp(f"results/stage2/{sid}/scissor_nc.json")))
        sc_files.append(f"results/stage2/{sid}/scissor_nc.json")
        exp = {"": j["scissor_Ha"], "_plus300meV": j["scissor_plus300meV_Ha"], "_minus300meV": j["scissor_minus300meV_Ha"]}
        if round(j["scissor_eV"] / ha_ev, 7) != j["scissor_Ha"]:
            stop(f"{sid}: scissor_Ha")
        for v, sgn in (("_plus300meV", 1), ("_minus300meV", -1)):
            if round((j["scissor_eV"] + sgn * float(step)) / ha_ev, 7) != exp[v]:
                stop(f"{sid}: scissor{v}_Ha != round((s {'+' if sgn > 0 else '-'} {step} eV)/Ha, 7)")
        n_in = 0
        for v, r, a in scissor_inputs(sid):
            if r and md5f(r) != md5f(a):
                stop(f"{r} differs from its archived run input {a}")
            val = float(fortran_param(a, "scissor"))
            if abs(val - exp[v]) > 5e-11:
                stop(f"{a}: scissor {val} != {exp[v]}")
            sc_files += ([r] if r else []) + [a]
            n_in += 1
        per.append(f"{sid} {j['scissor_Ha']}/{exp['_plus300meV']}/{exp['_minus300meV']} Ha ({n_in} inputs)")
        # scissor-of-record rows (VERIFY minor 2): scissor_NC (eV), scissor_NC_Ha (6 systems), input_optic_scissor
        i_nc, i_io = L(sid, "scissor_NC"), L(sid, "input_optic_scissor")
        i_ha = [i for i, r in rows_where(lambda r, s=sid: r[0] == s and r[1] == "scissor_NC_Ha")]
        if float(SROWS[i_nc - 1][2]) != j["scissor_eV"] or float(SROWS[i_io - 1][2]) != j["scissor_Ha"] or \
                any(float(SROWS[i - 1][2]) != j["scissor_Ha"] for i in i_ha):
            stop(f"{sid}: scissor-of-record rows differ from scissor_nc.json")
        for i in [i_nc] + i_ha:
            nt = SROWS[i - 1][8]
            if "0.0005 eV rule" not in nt or str(exp["_plus300meV"]) not in nt or str(exp["_minus300meV"]) not in nt:
                stop(f"L{i}: note lacks the 0.0005 eV rule or the +-0.3 eV Ha values")
        rec[sid] = dict(nc=[i_nc], ha=i_ha, io=[i_io])
    rec_nc = sorted(i for s in SYS8 for i in rec[s]["nc"] + rec[s]["ha"])
    rec_io = sorted(i for s in SYS8 for i in rec[s]["io"])
    rec_txt = (f"rows scissor_NC ({lrange([i for s in SYS8 for i in rec[s]['nc']])}; in Ha scissor_NC_Ha "
               f"{lrange([i for s in SYS8 for i in rec[s]['ha']])}) and input_optic_scissor ({lrange(rec_io)})")
    ssr = rows_where(lambda r: "scissor_sensitivity" in r[1] and "_ar1083" in r[1])
    add("all", "protocol_scissor_sensitivity_step", step, "eV",
        "protocol: scissor sensitivity of the optics (ABINIT 10.8.3 optic, (R+AR)/2 for SHG; NC HSE06 scissor of record "
        "raised and lowered)",
        " + ".join([S(SC, "repo; D03_EV, the optic_hse_{plus,minus}300meV variants"), S(H, "repo; sensitivity list 'scissor "
                    "+-0.3 eV'"), "the +-0.3 eV optic run inputs of the 8 systems (list and md5 in README and "
                    "candidate_rows_map.json)"]),
        f"the scissor of record s ({rec_txt}; equal to Delta_HSE_NC, since delta_NC = 0 for every system by row "
        f"protocol_scissor_delta_NC_zero_threshold) is raised and lowered by {step} eV: scissor_plus/"
        f"minus300meV_Ha = round((s +- {step} eV) / {ha_ev} eV/Ha, 7) in each results/stage2/<ID>/scissor_nc.json, checked "
        f"here, and equal to the 'scissor' of every archived run input (repo copies byte-identical where present): "
        f"{'; '.join(per)}; the scissor_NC and scissor_NC_Ha notes give the same +-{step} eV Ha values (checked); used by "
        f"the scissor-sensitivity rows ({lrange([i for i, _ in ssr])}); a sensitivity, not an error bar", sc_files,
        dict(script=step), sorted([i for i, _ in ssr] + rec_nc),
        "Methods 'a fixed step', SI S-sec:scissor l.39, Table 5 note a, Table S-scissor caption, SI l.295, Section 4")
    raw = {}
    for sid in SYS8:
        j = json.load(open(absp(f"results/stage2/{sid}/scissor_nc.json")))
        raw[sid] = j
        if j["delta_nc_eV"] != 0.0 or not abs(j["delta_nc_raw_eV"]) < float(rule):
            stop(f"{sid}: delta_NC rule not applied as recorded")
        if j["delta_nc_rule"].split(";")[0] != f"|delta_NC| < {rule} eV counts as 0":
            stop(f"{sid}: delta_nc_rule text")
    mx = max(abs(raw[s]["delta_nc_raw_eV"]) for s in SYS8)
    dn_used = [L(s, "Delta_HSE_NC") for s in SYS8]
    # the second route recorded in scissor_nc.json 'note' for the GSR-based values (VERIFY minor 6)
    eig = {}
    for sid in SYS8:
        mm = re.findall(r"the _EIG text \(1e-5 Ha\) gives ([+-]?\d\.\d+) eV", raw[sid].get("note", ""))
        if len(mm) > 1 or (mm and raw[sid]["sources"]["delta_abinit"].endswith("_EIG")):
            stop(f"{sid}: _EIG-route note ambiguous")
        if mm:
            if not abs(float(mm[0])) < float(rule):
                stop(f"{sid}: _EIG-route delta_NC {mm[0]} not below the rule")
            eig[sid] = mm[0]
    if not eig:
        stop("no _EIG-route value found in the scissor_nc.json notes")
    mx_eig = max(abs(float(v)) for v in eig.values())
    eig_txt = ", ".join(f"{s} {eig[s]}" for s in SYS8 if s in eig)
    l557 = L("SA_NO3", "delta_NC_optB88geom_ar1083")
    if "0.0005 eV counts as 0" not in SROWS[l557 - 1][8] or SROWS[l557 - 1][2] != "0":
        stop(f"L{l557}: optB88 delta_NC row")
    add("all", "protocol_scissor_delta_NC_zero_threshold", rule, "eV",
        "protocol: NC scissor recipe s = Delta_HSE^NC + delta_NC (reports/PLAN_2026-11-16_decisions.md section 1)",
        " + ".join([S(SC, "repo; NC_RULE_EV"), S(PL, "repo; section 1 'Rule'")]),
        f"delta_NC = E_g(PBE, QE NC) - E_g(PBE, ABINIT psp8) on a common k set; |delta_NC| < {rule} eV counts as 0, "
        f"otherwise it is used as measured, rounded to 1e-4 eV (QE prints eigenvalues to 1e-4 eV; {rule} eV moves d by "
        f"<= 0.02 %: PLAN 16 Nov section 1); every system is below it (rows delta_NC_raw, largest |delta_NC| "
        f"{mx:.6f} eV on the recorded route; where scissor_nc.json also records the _EIG-text route (1e-5 Ha) of a "
        f"GSR-based value, that route is below it too: {eig_txt} eV, largest {mx_eig:.6f} eV; the raw values sit at the "
        f"1e-4 eV print resolution of the QE gap), so delta_NC = 0 and the scissor of record ({rec_txt}) equals "
        f"Delta_HSE_NC ({', '.join('L' + str(x) for x in dn_used)}); the optB88-vdW SA_NO3 row L{l557} applies the same "
        f"rule", [SC, PL] + [f"results/stage2/{s}/scissor_nc.json" for s in SYS8],
        dict(script=rule), sorted(dn_used + [l557] + rec_nc + rec_io), "Methods l.80-82, SI S-sec:scissor l.24")
    for sid in SYS8:
        j = raw[sid]
        v = j["delta_nc_raw_eV"]
        val = f"{v:.6f}"
        if float(val) != v or round(j["gap_qe_kopt_eV"] - j["gap_abinit_kopt_eV"], 6) != v or j["qe_minus_abinit_eV"] != v:
            stop(f"{sid}: delta_nc_raw_eV {v} not exactly the gap difference")
        ks = j["delta_nc_kset"]
        src = [f"{p} (md5 {j['sources'][k + '_md5'][:8]})" for k, p in j["sources"].items()
               if k in ("delta_qe", "delta_abinit") and k + "_md5" in j["sources"]]
        srcp = [p for k, p in j["sources"].items() if k in ("delta_qe", "delta_abinit")]
        da_ = j["sources"].get("delta_abinit", "")
        prec = ("ABINIT eigenvalues from the _EIG text, printed to 1e-5 Ha" if da_.endswith("_EIG") else
                "ABINIT full-precision GSR eigenvalues")
        add(sid, "delta_NC_raw", val, "eV",
            f"E_g(PBE, Quantum ESPRESSO 7.5 NC, 90 Ry) - E_g(PBE, ABINIT 10.0.3 psp8, 42 Ha), PseudoDojo NC-SR v0.4 PBE "
            f"standard on both sides; band-edge gap over the same k set ('{ks['kset']}', {j['abinit_kpoints']} k); "
            f"PBE+D3(BJ) fixed-cell geometry of record",
            S(f"results/stage2/{sid}/scissor_nc.json", "repo; scripts/scissor.py --nc; delta_nc_raw_eV"),
            f"MEASURED in S1 (scissor_nc.json field delta_nc_raw_eV, not a protocol value): {j['gap_qe_kopt_eV']} - "
            f"{j['gap_abinit_kopt_eV']} eV = {val} eV (QE gap printed to 1e-4 eV, so the value sits at that print "
            f"resolution; {prec}"
            f"{'; the _EIG-text route (1e-5 Ha) recorded in the note of the same JSON gives ' + eig[sid] + ' eV' if sid in eig else ''}"
            f"); inputs {', '.join(src) if src else ', '.join(srcp)}; |delta_NC| < {rule} eV"
            f"{' on both routes' if sid in eig else ''}, so delta_NC = 0 by the rule (row "
            f"protocol_scissor_delta_NC_zero_threshold) and the scissor of record (scissor_NC "
            f"{lrange(rec[sid]['nc'])}{', scissor_NC_Ha ' + lrange(rec[sid]['ha']) if rec[sid]['ha'] else ''}, "
            f"input_optic_scissor {lrange(rec[sid]['io'])}) = Delta_HSE_NC (L{L(sid, 'Delta_HSE_NC')}, {j['scissor_eV']} eV "
            f"= {j['scissor_Ha']} Ha); written to 6 decimals, the exact value of the JSON field",
            [f"results/stage2/{sid}/scissor_nc.json"],
            dict(json=v, gap_qe=j["gap_qe_kopt_eV"], gap_abinit=j["gap_abinit_kopt_eV"], kset=ks["kset"],
                 eig_route=eig.get(sid)),
            sorted([L(sid, "Delta_HSE_NC")] + rec[sid]["nc"] + rec[sid]["ha"] + rec[sid]["io"]),
            "SI S-sec:scissor l.24 (the measured values behind 'below the rounding')")

    # ---------------------------------------------------------------- 6. HSE06 screening parameter
    q = lambda n: f"{REL}/sources/qe-7.5/{n}"
    scr = grab(q("INPUT_PW.def"), r"var screening_parameter -type REAL \{\s*default \{(\d\.\d+)\}")
    scr2 = grab(q("dft_setting_routines.f90"), r"! HSE\s*\n\s*IF \( igcx ==12 \.AND\. \.NOT\.is_libxc\(3\) \) THEN\s*\n\s*"
                                                 r"exx_fraction = 0\.25_DP\s*\n\s*screening_parameter = (\d\.\d+)_DP")
    if scr2 != scr:
        stop(f"QE: INPUT_PW.def default {scr} != dft_setting_routines HSE value {scr2}")
    must(q("qe_dft_list.f90"), "DATA dft_full(29)%name     / 'HSE'  /")
    must(q("qe_dft_list.f90"), "DATA dft_full(29)%IDs(1:6) / 1,4,12,4,0,0 /")
    must(q("qe_dft_list.f90"), f"The range separation in Gaussian is precisely 0.11 bohr^-1,\n  !   instead of {scr} "
                               f"bohr^-1 in this implementation")
    must(q("input_parameters.f90"), "REAL(DP) :: screening_parameter = -1.0_DP")
    must(q("input.f90"), "IF (screening_parameter >= 0.0_DP) &\n        & CALL set_screening_parameter(screening_parameter)")
    must(q("dft_setting_routines.f90"), "'EXX Screening parameter changed: '")
    must(q("qe_version.h"), "version_number = '7.5'")
    h_files, n_in, n_out = [q(n) for n in QE_SRC], 0, 0
    for sid in SYS8:
        ins, out = hse_files(sid)
        for p in ins:
            t = txt(p)
            if not re.search(r"input_dft\s*=\s*'hse'", t, re.I) or "screening" in t.lower():
                stop(f"{p}: input_dft not 'hse' or screening keyword present")
            n_in += 1
        t = txt(out)
        if ("Program PWSCF v.7.5 " not in t or not re.search(r"Exchange-correlation= HSE\s*\n\s*\(\s*1\s+4\s+12\s+4\s+0\s+"
                                                              r"0\s+0\)", t) or "EXX-fraction              =        0.25"
                not in t or "screening parameter changed" in t.lower()):
            stop(f"{out}: version / functional / EXX fraction / screening print")
        n_out += 1
        h_files += ins + [out]
    hse_used = rows_where(lambda r: r[1] in ("Delta_HSE_NC", "E_gap_Gamma_HSE06_NC") or r[1].startswith("input_qe_hse_nc_"))
    add("all", "input_qe_hse_nc_screening_parameter", scr, "bohr^-1",
        "Quantum ESPRESSO 7.5 pw.x HSE06 (input_dft 'hse'), PseudoDojo NC-SR v0.4 PBE standard, the NC HSE06 runs of "
        "record (validation/hse_nc_crosscheck)",
        " + ".join([S(q("INPUT_PW.def"), f"QE 7.5 source, {QE_URL}{QE_SRC['INPUT_PW.def']}; documented default"),
                    S(q("dft_setting_routines.f90"), f"QE 7.5 source, {QE_URL}{QE_SRC['dft_setting_routines.f90']}; "
                                                     "value set for HSE"),
                    f"the {n_in} HSE inputs and {n_out} outputs of record (list and md5 in README)"]),
        f"CODE DEFAULT, not set in any input: the HSE inputs of record ({n_in} files, initial and restart) set "
        f"input_dft = 'hse' and no screening_parameter; in QE 7.5 the namelist default is the sentinel -1.0 "
        f"(Modules/input_parameters.f90) and PW/src/input.f90 passes it on only if >= 0, so the value is the one the "
        f"functional sets: XClib/dft_setting_routines.f90 sets exx_fraction 0.25 and screening_parameter {scr} for HSE "
        f"(igcx 12, IDs 1 4 12 4 0 0 of 'HSE' in XClib/qe_dft_list.f90), and PW/Doc/INPUT_PW.def documents default "
        f"{{{scr}}}; the {n_out} outputs of record print 'PWSCF v.7.5', 'Exchange-correlation= HSE (1 4 12 4 0 0 0)' and "
        f"'EXX-fraction = 0.25' and never 'EXX Screening parameter changed', which a non-default value would print; the "
        f"value is therefore taken from the QE 7.5 source (sources/qe-7.5, fetched 3 Dec 2026 from the qe-7.5 tag, md5 "
        f"in README), not from an output; = {float(scr) / BOHR_A:.4f} A^-1 (information); QE's own note: 'The range "
        f"separation in Gaussian is precisely 0.11 bohr^-1, instead of {scr} bohr^-1 in this implementation' (qe_dft_list"
        f".f90), so {scr} is the QE value, not that of the Gaussian reference implementation; used by the NC HSE06 rows "
        f"({lrange([i for i, _ in hse_used])})",
        h_files, dict(INPUT_PW_def=scr, dft_setting_routines=scr2), [i for i, _ in hse_used],
        "Methods l.64 'screening parameter at the code default'")

    # ---------------------------------------------------------------- 7. band-count rules
    lin = grab(H, r"Re ε at\s+1064/532 nm change by < 10 % / < (\d+) %")
    RU = "reports/decisions/2026-11-27_rulings_SA_ClO4_phonons_SA_Cl_bands.md"
    must(RU, "**A (recommended):** use the brief's rule: SA_Cl linear optics reported as converged at 1,632 bands")
    lr = rows_where(lambda r: r[1].startswith("nband_sum_scan_max_rel_change_Re_eps_ii_1064nm_532nm_"))
    lin_vals = []
    for i, r in lr:
        a, b = (float(x) for x in r[2].split("/"))
        if not (a < float(lin) and b < float(lin)):
            stop(f"L{i}: linear band rule not met")
        if "relative to the smaller band count" not in r[8]:
            stop(f"L{i}: convention text")
        lin_vals.append(f"{r[0]} {r[2]} % (L{i})")
    # F1 (VERIFY): which rows of the band-check block use which reference count
    lo, hi = min(i for i, _ in lr), max(i for i, _ in lr)  # the block spanned by the five Re eps rule rows
    dn_rel = [(i, r) for i, r in rows_where(lambda r: r[1].startswith("nband_sum_scan_rel_change_Delta_n_1064nm_"))
              if lo <= i <= hi]
    dn_abs = [(i, r) for i, r in rows_where(lambda r: r[1].startswith("nband_sum_scan_abs_change_Delta_n_1064nm_"))
              if i - 1 in [k for k, _ in lr]]  # each follows its Re eps rule row (same step)
    dn_as = []  # each Delta n row names the SHG band row of its salt whose convention it shares
    for i, r in dn_rel:
        mm = re.findall(r"relative to the larger band count, as row L(\d+)\)", r[8])
        if len(mm) != 1 or r[3] != "%" or not SROWS[int(mm[0]) - 1][1].startswith("nband_sum_scan_rel_change_max_abs_d_") \
                or SROWS[int(mm[0]) - 1][0] != r[0]:
            stop(f"L{i}: Delta n half-to-full convention text")
        dn_as.append(f"L{i} as L{mm[0]}")
    for i, r in dn_abs:
        if r[3] != "-" or "relative to" in r[8]:
            stop(f"L{i}: absolute Delta n change expected")
    blk = sorted(i for i, _ in lr + dn_rel + dn_abs)
    if blk != list(range(blk[0], blk[-1] + 1)):
        stop(f"band-check rows not one block: {blk}")
    lsm = [f"L{i}" for i, _ in lr]
    lsm_txt = ", ".join(lsm[:-1]) + " and " + lsm[-1]
    for b in BCL:  # the per-component changes behind the SA_Cl and SA_SO4 rows: relative to the smaller count
        hit = [(i, r) for i, r in lr if r[0] == b.split("/")[2]]
        st = re.search(r"_(\d+)_(\d+)_v4_ar1083$", hit[0][1][1]) if len(hit) == 1 else None
        if not st:
            stop(f"{b}: no matching linear band-rule row")
        bj = json.load(open(absp(b)))["band_steps"][f"{st.group(1)}->{st.group(2)}"]
        got = []
        for p in ("1064", "532"):
            rf = max(abs(y - x) / x for x, y in zip(bj[p]["eps_from"], bj[p]["eps_to"]))
            if abs(rf - bj[p]["max_abs_eps_rel"]) > 1e-12:
                stop(f"{b}: {p} nm max_abs_eps_rel is not (to - from) / from")
            got.append(f"{100 * rf:.3f}")
        if "/".join(got) != hit[0][1][2]:
            stop(f"L{hit[0][0]}: value {hit[0][1][2]} != {'/'.join(got)} from {b}")
    add("all", "protocol_band_rule_linear_Re_eps_limit", lin, "%",
        "protocol: band-count convergence of the linear optics (ABINIT 10.8.3 optic, NC HSE06 scissor of record)",
        " + ".join([S(H, "repo; Stage 3 'Convergence'"), S(RU, "repo; question 2, option A")]),
        f"a step of the band scan (nband_sum x ~1.33, the last step of each scan) must change Re eps_ii at 1064 nm and at "
        f"532 nm by less than {lin} % for every diagonal component (HANDOVER Stage 3: 'raise nband ~1.3x until ... Re eps "
        f"at 1064/532 nm change by < 10 % / < {lin} %'; the 10 % there is the chi(2) part, superseded for SHG by the "
        f"stricter rule of row protocol_band_rule_SHG_max_abs_d_limit); Anantha ruling 2A (asked 27 Nov, answered 29 Nov "
        f"2026 06:44 IST, PROGRESS.md L639: '1A + 2A') confirmed it as the rule for SA_Cl; the change is taken relative "
        f"to the SMALLER band count (the notes of {lsm_txt}, and {S(BCL[0])}, {S(BCL[1])}: (to - from) / from); in the "
        f"same block {lrange(blk)}, the Delta n rows {lrange([i for i, _ in dn_rel])} are relative to the LARGER count "
        f"(the scan_doubling.py convention of the SHG band rows: {', '.join(dn_as)}) and "
        f"{', '.join('L' + str(i) for i, _ in dn_abs)} are absolute changes of Delta n; met by all five "
        f"salts: {'; '.join(lin_vals)}",
        [H, RU] + BCL, dict(handover=lin), [i for i, _ in lr], "SI S-sec:bands l.109 (\\open), Table S-bandlin")
    PLN = "PLAN.md"
    shg = grab(PLN, r"Accept when max \|d\| at 1064 nm changes < (\d+) % over the last doubling")
    must(PL, f"(a) accept on max|d| < {shg} % over the last doubling")
    G8 = "reports/decisions/2026-12-01_G8_ruling.md"
    must(G8, "**Ruling G8-A (Anantha, 1 Dec 2026, chat): \"G8: Lets go with A.\"**")
    sr = [(L(s, q_), s) for s, q_ in (("SA_NO3", "nband_sum_scan_rel_change_max_abs_d_1064nm_ar1083"),
                                      ("SA_H2PO4", "nband_sum_scan_rel_change_max_abs_d_1064nm_ar1083"),
                                      ("SA_ClO4", "nband_sum_scan_rel_change_max_abs_d_1064nm_a8_ar1083"),
                                      ("SA_NO3", "nband_sum_scan_rel_change_max_abs_d_1064nm_optB88geom_ar1083"),
                                      ("SA_NO3", "nband_sum_scan_rel_change_max_abs_d_1064nm_693_924_optB88geom_ar1083"))]
    sv = {i: SROWS[i - 1][2] for i, _ in sr}
    add("all", "protocol_band_rule_SHG_max_abs_d_limit", shg, "%",
        "protocol: band-count convergence of the second-harmonic response (ABINIT 10.8.3 optic, (R+AR)/2, NC HSE06 "
        "scissor of record)",
        " + ".join([S(PLN, "repo; section 6.3 'Accept when'"), S(PL, "repo; section 7 item 2 (a), approved 16 Nov 2026"),
                    S(G8, "repo; ruling G8-A")]),
        f"max|d| at 1064 nm must change by less than {shg} % over the last doubling of nband_sum (PLAN 6.3); change = "
        f"(max|d|_N - max|d|_N/2) / max|d|_N, relative to the LARGER band count (validation/optic1083/reruns/"
        f"scan_doubling.py convention, as the L613 note states); the Kleinman spread is reported beside it as an "
        f"uncertainty, not as a criterion (PLAN 16 Nov section 7 item 2 (a), approved by Anantha 16 Nov 2026, PROGRESS.md "
        f"L349); HANDOVER Stage 3's own SHG limit (|chi(2)| < 10 %) is superseded by this stricter rule; met by SA_NO3 "
        f"({sv[sr[0][0]]} %, L{sr[0][0]}) and SA_H2PO4 ({sv[sr[1][0]]} %, L{sr[1][0]}); not met by SA_ClO4 "
        f"({sv[sr[2][0]]} %, L{sr[2][0]}: reported as not band-converged); SA_NO3 optB88-vdW geometry: {sv[sr[3][0]]} % "
        f"(L{sr[3][0]}) fails as written and was accepted on the 693 -> 924 step ({sv[sr[4][0]]} %, L{sr[4][0]}) by "
        f"Anantha ruling G8-A (1 Dec 2026)", [PLN, PL, G8], dict(plan=shg), [i for i, _ in sr],
        "SI S-sec:bands l.133 (\\open), Section 3.4, Table S-bandshg, Table S-convergence note")

    # ---------------------------------------------------------------- 8. (R+AR)/2 static check
    RC = "validation/optic1083/RERUN_CHECKS.md"
    CR = "validation/optic1083/reruns/check_rerun.py"
    rar = grab(RC, r"\*\*Static\.\*\* max over the computed components of \|\(R\+AR\) − 2R\| / max\|2R\|\. Limit "
                   r"(\d\.\d+) %\.")
    lim = grab(CR, r"limit=(0\.\d+),")
    if abs(float(lim) * 100 - float(rar)) > 1e-12:
        stop(f"{CR}: limit {lim} != {rar} %")
    must(PL, f"the static R+AR − 2R check (within {rar} % of the largest 2R)")
    must(RC, "| **SA_ClO4 nbs506** (msi x86; 6817 s) | 0.0440294 (NC, new) | static | **0.425 % (233)** at ω1; "
             "0.035 % at ω = 0 |")
    must(RC, "**PASS** (ω = 0 decides; ω1 over 0.4 %, for the record)")
    # F2 (VERIFY): the split SA_ClO4 runs are decided per root (whole root, normalised by its largest component)
    must(RC, f"| {rar} % | 323 over as written (own normalisation); whole root decides |")
    w1t = re.sub(r"\s+", " ", txt(A8_W1))
    for s_ in (f"above {rar} % **as written per job**", "Over the whole root, normalised by the largest component as for "
               "every earlier unsplit run (P9, M5)", "`optic_hseUS_nbs1012` (US scissor 0.0439566 Ha, the 10.0.3 "
               "production scissor)", "The smallest component, 323 (d34, |2R| ~4 % of 222's)"):
        if s_ not in w1t:
            stop(f"{A8_W1}: {s_!r} not found")
    rbt = re.sub(r"\s+", " ", txt(A8_RB))
    for s_ in ("`static_root.py`: the whole-root static verdict, normalised by the largest component. **This decides**, "
               "as W1_RESULT.md did. The per-job values \"as written\" for 323 (d34, ~4 % of the largest) are recorded, "
               "but they do not decide.", f"`static_root.txt`: PASS × 4 at ω = 0, limit {rar} %. This decides."):
        if s_ not in rbt:
            stop(f"{A8_RB}: {s_!r} not found")
    roots, over_job, w0s, e1s = [], [], [], []
    for p in A8_ROOT:
        for ln in txt(p).splitlines():
            mm = re.fullmatch(r"(\S+): (\d+) jobs; whole root \(max\|2R\| of (\d+)\): omega=0 worst ([0-9.]+) % \((\d+)\), "
                              r"E1 worst ([0-9.]+) % \((\d+)\); limit ([0-9.]+) % -> (\w+); per job as written: (.+)", ln)
            if not mm:
                stop(f"{p}: line not parsed: {ln[:80]}")
            root, nj, big, w0, c0, e1, c1, lm, verdict, tail = mm.groups()
            jobs = re.findall(r"(\d{3}) ([0-9.]+) %", tail)
            if lm != rar or verdict != "PASS" or not float(w0) < float(rar) or len(jobs) != int(nj) or big != "222":
                stop(f"{p}: {root} limit/verdict/jobs/normalising component")
            roots.append(root)
            w0s.append((float(w0), w0, root))
            over_job += [f"{v} % ({root.replace('optic_', '')})" for c, v in jobs if float(v) >= float(rar) and
                         c == "323"]
            if any(float(v) >= float(rar) for c, v in jobs if c != "323"):
                stop(f"{p}: {root}: a component other than 323 over the limit per job")
            e1s.append((float(e1), f"{e1} % ({root.replace('optic_', '')}, component {c1})"))
    if sorted(roots) != sorted(set(roots)) or len(roots) != 7:
        stop(f"static_root roots {roots}")
    e1_max = max(e1s)[1]
    kb, kb_jobs = [], 0  # KDP_b one-component SHG jobs: checked per job (RERUN_CHECKS.md P6/P7 rows)
    for ln in txt(RC).splitlines():
        if re.match(r"\| (\*\*)?KDP_b optic_\w*shg", ln) and "static" in ln:
            vals = re.findall(r"\*\*([0-9.]+(?: / [0-9.]+)*) % at ω = 0\*\*", ln)
            nj_ = len(re.findall(r"shg\d{3}", ln.split("|")[1]))
            if len(vals) != 1 or "PASS" not in ln.split("|")[-2]:
                stop(f"{RC}: KDP_b static line {ln[:60]}")
            v_ = [float(x) for x in vals[0].split(" / ")]
            if not (len(v_) == nj_ or (len(v_) == 1 and "(each)" in ln)):
                stop(f"{RC}: KDP_b static line: {nj_} jobs, values {v_}")
            kb += v_
            kb_jobs += nj_
    if kb_jobs != 12 or max(kb) >= float(rar):
        stop(f"{RC}: KDP_b per-job static values {kb} ({kb_jobs} jobs)")
    w0s.sort()
    rar_src = [S(A8_W1, "repo; 'Per-rerun checks', whole-root rule for the split SA_ClO4 jobs"),
               S(A8_ROOT[0], "repo; wave 1 roots"), S(A8_ROOT[1], "repo; wave 2 roots"),
               S(A8_RB, "repo; wave 2 step 4 'This decides'"), S(A8_SR, "repo; the whole-root script")]
    add("all", "protocol_optic_RAR_static_check_limit", rar, "%",
        "protocol: (R+AR)/2 SHG route of ABINIT 10.8.3 optic (do_antiresonant .FALSE.), static check of every production "
        "and sensitivity run",
        " + ".join([S(RC, "repo; 'Checks and limits'"), S(CR, f"repo; limit={lim}"), S(PL, "repo; section 3 'Every "
                                                                                      "later rerun'")] + rar_src),
        f"max over the computed components of |(R+AR) - 2R| / max|2R| at the static end of the grid must be below {rar} % "
        f"(R = the resonant-only output, which carries a factor 2 for the antiresonant terms; at omega -> 0 (R+AR)/2 = R "
        f"exactly); decided at omega = 0 (grid index 0), the omega1 = one-grid-step value kept for the record (lead's "
        f"decision 16 Nov 2026, RERUN_CHECKS.md: SA_ClO4 nbs506 0.425 % at omega1, 0.035 % at omega = 0, accepted; "
        f"nbs759 0.422 % / 0.036 %); check_rerun.py (md5 {m8(CR)}) applies it to every rerun listed in RERUN_CHECKS.md "
        f"(md5 {m8(RC)}), normalising by the largest |2R| of the components in the run; split runs: KDP_b's one-component "
        f"SHG jobs pass per job ({kb_jobs} jobs, at most {max(kb)} % at omega = 0; RERUN_CHECKS.md P6/P7 rows); the "
        f"SA_ClO4 runs split into one job per SHG component ({len(roots)} roots of 8 jobs) are decided over the whole "
        f"root, normalised by its largest static component (d22, component 222) as for every unsplit run "
        f"({A8_W1} (md5 {m8(A8_W1)}); {A8_RB} (md5 {m8(A8_RB)}) step 4 'This decides'; {A8_SR} (md5 {m8(A8_SR)}); "
        f"values in {A8_ROOT[0]} (md5 {m8(A8_ROOT[0])}) and {A8_ROOT[1]} (md5 {m8(A8_ROOT[1])})): every root passes at "
        f"omega = 0 (worst value per root from {w0s[0][1]} % ({w0s[0][2].replace('optic_', '')}) to {w0s[-1][1]} % "
        f"({w0s[-1][2].replace('optic_', '')}); at omega1 up to {e1_max}, for the record); CAVEAT: taken per job as "
        f"written (each one-component job normalised by itself), the smallest component d34 (component 323, |2R| ~4 % "
        f"of d22's) exceeds {rar} % at omega = 0 in {len(over_job)} roots: {', '.join(over_job)} (hseUS_nbs1012 is the "
        f"G1.5 continuity root, run with the US scissor 0.0439566 Ha, not the NC scissor of record); so for the split "
        f"SA_ClO4 runs this row supports 'within {rar} % of the largest static component of the run', not a per-job "
        f"check", [RC, CR, PL, A8_W1, A8_RB, A8_SR] + A8_ROOT,
        dict(doc=rar, script=lim, roots_w0_worst=[w[1] for w in w0s], per_job_over=over_job, kdpb_max=max(kb)), [],
        "Methods l.116-117 'within a preset tolerance checked for every production run', SI split-runs paragraph")

    # ---------------------------------------------------------------- 9. wfk route-check limits
    WR = "validation/optic_wfk_route/RESULT.md"
    EF = "reference/plan_research_2026-11-14/efficiencies.md"
    wt = re.sub(r"\s+", " ", txt(WR))
    m = re.search(r"The limits: linear spectra max\|Δ\| ≤ (1e-\d+) × max\|y\|; SHG spectra \(total, inter, "
                  r"intra\) ≤ (1e-\d+) × max\|y\|; n and Δn at 532/1064/1550 nm and static, \|Δ\| < "
                  r"(1e-\d+); d_ij at 1064 and 1550 nm and ω→0, relative difference < (1e-\d+); powder "
                  r"⟨d²⟩ relative difference < (1e-\d+); eigenvalues up to nband_sum ≤ (1e-\d+) Ha",
                  wt)
    if not m:
        stop(f"{WR}: limits sentence not found")
    wl = m.groups()
    must(WR, "Acceptance limits approved by Anantha on 14 Nov.")
    et = re.sub(r"\s+", " ", txt(EF))
    for s in (f"max|Δ| ≤ {wl[0]} × max|y| (linear) and ≤ {wl[1]} × max|y| (SHG",
              f"static |Δ| < {wl[2]}", f"relative < {wl[3]}; powder ⟨d²⟩ < {wl[4]}",
              f"eigenvalues of the bands up to nband_sum ≤ {wl[5]} Ha"):
        if s not in et:
            stop(f"{EF}: {s!r} not found")
    w_lot = ("protocol: route checks of the wfk utilities of ABINIT 10.8.3 against the DFPT reference route (test "
             "crystals GaAs and Si, reduced and production-size KDP_a; validation/optic_wfk_route)")
    w_src = " + ".join([S(WR, "repo; 'The limits', approved by Anantha 14 Nov 2026"), S(EF, "repo; T1 'Acceptance'")])
    for s_ in ("5.4e-9", "3.6e-6", "9.46e-11", "7.07e-6",  # the numbers and the A1 verdict quoted in w_cav
               "**PASS on every optic limit; the 1e-10 Ha eigenvalue check fails because the reference breaks symmetry by "
               "5.4e-9 Ha**"):
        if s_ not in wt:
            stop(f"{WR}: {s_} not found")
    w_cav = ("the routes in use: wfk_ddk on the full-BZ WFK (A2, SA_ClO4), wfk_ddk on the IBZ WFK (A3, linear only, SA_Cl "
             "and SA_SO4) and wfk_optics_fullbz (A1, the IPA denominators of the static chi(2) pilot); at the default "
             "FFT grids A1 missed the eigenvalue limit on reduced KDP_a (5.4e-9 Ha, because the reference full-BZ run "
             "breaks the symmetry; A1 met every limit on the optical outputs) and A3 missed the linear limit on Si "
             "(3.6e-6); on finer grids and on production-size KDP_a every route met every limit (A1/A4 eigenvalues "
             "9.46e-11 Ha; SHG 7.07e-6 against 1e-5)")
    w_used = []
    # comparison as written in RESULT.md 'The limits:' (VERIFY minor 1): '<=' for spectra and eigenvalues, '<' otherwise
    for (tag, val, unit, cmp_, what) in (
            ("linear_spectra_limit", wl[0], "-", "at most", "linear optic spectra: max|Delta| / max|y| of every text file "
                                                            "and OPTIC.nc array"),
            ("SHG_spectra_limit", wl[1], "-", "at most", "SHG spectra (total, interband, intraband): max|Delta| / max|y|"),
            ("n_Delta_n_abs_limit", wl[2], "-", "below", "n and Delta n at 532, 1064, 1550 nm and static: |Delta| "
                                                         "(absolute)"),
            ("d_ij_rel_limit", wl[3], "-", "below", "d_ij at 1064 and 1550 nm and omega -> 0: relative difference"),
            ("powder_d2_rel_limit", wl[4], "-", "below", "powder <d^2>: relative difference"),
            ("eigenvalue_limit", wl[5], "Ha", "at most", "eigenvalues of the bands up to nband_sum after matching k with "
                                                         "k+G: |Delta|")):
        add("all", f"protocol_wfk_route_check_{tag}", val, unit, w_lot, w_src,
            f"{what} between a wfk route and the DFPT reference must be {cmp_} {val}{' Ha' if unit == 'Ha' else ''} "
            f"({'inclusive <=' if cmp_ == 'at most' else 'strict <'} as written in RESULT.md; limit set approved by "
            f"Anantha 14 Nov 2026); {w_cav}; written in exponent notation as in the source", [WR, EF],
            dict(result_md=val, comparison=cmp_), w_used,
            "Methods l.97 'within preset tolerances', SI S-sec:routes 'against preset limits'")

    # ---------------------------------------------------------------- 10. build checks
    BR = "validation/optic1083/RESULT.md"
    BA = "validation/optic1083/RESULT_piserver_arm64.md"
    b_a = grab(PL, r"\| linopt and ChiTotRe/Im within (1e-\d) of each file's maximum; energy within (\de-\d) eV; "
                   r"optic_analysis d \(static, 1550, 1064 nm\) within (1e-\d) relative;", n=None)
    b_b = grab(PL, r"\| Re χ within (\d\.\d) % at static, 1550 and 1064 nm per component;")
    must(BR, "The two formally missed limits\nare **accepted as build-neutral**, and the M1 gate is passed.")
    must(BA, "## Verdict: PASS")
    b_lot = ("protocol: validation of the ABINIT 10.8.3 optic builds (x86-64 on msi, ARM64 on piserver) against the "
             "archived 10.0.3 outputs (validation/optic1083)")
    b_src = " + ".join([S(PL, "repo; section 3 table, steps (a) and (b)"), S(BR, "repo; verdicts and lead's decision 16 "
                                                                                 "Nov"), S(BA, "repo; ARM64 verdict")])
    b_cav = ("the x86-64 M1 gate formally missed two limits, accepted as build-neutral by the lead on 16 Nov 2026 under "
             "Anantha's approval of the plan: the linopt energy column differs by one unit in the last printed digit "
             "(CODATA 2018 Ha->eV in 10.8.3, up to 1e-5 eV against the 2e-6 eV limit) and KDP_a d31 Re chi differs by "
             "-0.59 % against the 0.5 % limit (the 10.0.3 nlinopt-vs-nonlin2 offset of the reference itself); the ARM64 "
             "build (piserver) ran validations 1 and 2 of RESULT.md (AlP and KDP_c, verdict PASS) with SHG files "
             "byte-identical to the x86-64 build, so the x86-64 checks at 240/440 bands carry over to it (RESULT.md); "
             "RESULT_piserver_arm64.md lists the plan items it did not run itself")
    brt = re.sub(r"\s+", " ", txt(BR))
    for s_ in ("0.59 %", "1e-5 eV", "1 ulp", "Because the outputs are identical, the msi M1 checks at 240/440 bands "
               "carry over."):  # the deviations and the ARM64 carry-over quoted in b_cav
        if s_ not in brt:
            stop(f"{BR}: {s_!r} not found")
    must(BA, "This run covered validations 1 and 2 of `RESULT.md`")
    must(BA, "## Not covered here (plan §3, \"The piserver ARM64 build needs (a), (b) and (e) in full\")")
    for tag, val, unit, what in (("spectra_rel_limit", b_a[0], "-", "(a) linopt and ChiTotRe/Im values: max|Delta| / "
                                                                   "each file's maximum"),
                                 ("energy_column_limit", b_a[1], "eV", "(a) energy column of the optic outputs"),
                                 ("d_rel_limit", b_a[2], "-", "(a) optic_analysis.py d at static, 1550 and 1064 nm: "
                                                              "relative difference"),
                                 ("RAR_Re_chi_rel_limit", b_b, "%", "(b) Re chi of the (R+AR)/2 route against the "
                                                                    "10.0.3 nonlin2 route, per component at static, "
                                                                    "1550 and 1064 nm")):
        add("all", f"protocol_build_check_{tag}", val, unit, b_lot, b_src,
            f"{what} must stay within {val}{' eV' if unit == 'eV' else (' %' if unit == '%' else '')} (PLAN 16 Nov "
            f"section 3); {b_cav}", [PL, BR, BA], dict(plan=val), [], "SI builds paragraph 'within preset limits'")

    # ---------------------------------------------------------------- 11. local-field pilot test
    lf = grab(PLN, r"if R_LF differs between the salts and KDP by more than ~(\d+) %")
    DC = "reports/decisions/2026-11-29_DECISIONS.md"
    must(DC, f"the {lf} % test on the d ratio (not intensity)")
    RL = "reports/decisions/2026-11-29_rulings_phonons_pyscf_lf.md"
    must(RL, "## R3. Local-field χ(2) pilot (KDP_a): result and two choices")
    t_row = L("SA_NO3", "R_LF_static_LDA_KP_ratio_T_to_KDP_a")
    if "|T - 1| = 0.2486, |T - 1| > 0.20" not in SROWS[t_row - 1][8]:
        stop("L619 note")
    add("all", "protocol_lf_pilot_T_minus_1_limit", lf, "%",
        "protocol: PLAN 6.5 static local-field chi(2) pilot (LDA, DFPT vs IPA), test of whether ratios to KDP cancel "
        "local fields",
        " + ".join([S(PLN, "repo; section 6.5 'What it shows'"), S(DC, "repo; ruling R3")]),
        f"if R_LF differs between the salts and KDP by more than ~{lf} % (PLAN 6.5, written with '~'), ratios to KDP do "
        f"not cancel local fields; Anantha ruling R3 (29 Nov 2026) fixed it as the {lf} % test on the d ratio "
        f"T = R_LF(salt) / R_LF(KDP_a), not on the intensity T^2: |T - 1| > {int(lf) / 100:.2f} means no cancellation; "
        f"SA_NO3: T = {SROWS[t_row - 1][2]} (L{t_row}), |T - 1| = 0.2486 (L619 note) > {int(lf) / 100:.2f}",
        [PLN, DC, RL], dict(plan=lf), [t_row], "Methods l.205 (T), Section 3.5, SI S-sec:q3")

    # ---------------------------------------------------------------- 12. route-R convergence settings
    cj = lambda n: json.load(open(absp(f"{RR}/compare_{n}.json")))
    rr_lot = ("route R: ABINIT 10.0.3 GS/NSCF/DFPT-DDK and optic 10.0.3, PBE, no scissor, resonant terms only, 2.4 x nocc "
              "bands (superseded normalization; relative changes only); PBE+D3(BJ) fixed-cell geometry of record")
    arch = rr_files()

    def abi(sid, test, f, key):
        p = f"{RR_ARCH[sid]}/{test}/{sid}/03_abinit_optics/{f}"
        return grab(p, r"^\s*" + key + r"\s+([^\n#]+?)\s*$", re.M), p

    for sid, kn, en, used_k, used_e in (("KDP_c_midH", "KDP_c_k", "KDP_c_ecut", L("KDP_c_midH", "conv_k_maxd_rel_change_216_"
                                                                                       "729"),
                                         L("KDP_c_midH", "conv_ecut_maxd_rel_change_48_52")),
                                        ("SA_H2PO4", "SA_H2PO4_k", "SA_H2PO4_ecut",
                                         L("SA_H2PO4", "conv_k_maxd_rel_change_63_250"),
                                         L("SA_H2PO4", "conv_ecut_maxd_rel_change_48_52"))):
        K, E = cj(kn), cj(en)
        kb, kd = K["results"][0]["system"]["k_optics"], K["results"][1]["system"]["k_optics"]
        if not K["results"][1]["dir"].endswith(f"results/conv/k45/{sid}"):
            stop(f"compare_{kn}.json: dense run dir")
        ngk = "x".join(str(x) for x in kd)
        a_ng, a_p = abi(sid, "k45", "nscf_fullbz.abi", "ngkpt")
        a_kopt, _ = abi(sid, "k45", "nscf_fullbz.abi", "kptopt")
        if a_ng.split() != [str(x) for x in kd] or a_kopt != "3":
            stop(f"{a_p}: ngkpt {a_ng} kptopt {a_kopt}")
        nk = grab(f"{RR}/k45/{sid}/optic_pbe.log", r"nkpt\s+(\d+)\s+nsym")
        if int(nk) != kd[0] * kd[1] * kd[2]:
            stop(f"{sid}: nkpt {nk} != {kd}")
        nkb = kb[0] * kb[1] * kb[2]
        kused = [used_k] + ([L("SA_H2PO4", "conv_k_d31_rel_change_63_250")] if sid == "SA_H2PO4" else [])
        kfiles = [f"{RR}/compare_{kn}.json", a_p, f"{RR}/k45/{sid}/optic_pbe.log"]
        ksrc = " + ".join([S(f"{RR}/compare_{kn}.json", "repo; results[1].system.k_optics"),
                           S(a_p, "archived run input; ngkpt, kptopt 3"),
                           S(f"{RR}/k45/{sid}/optic_pbe.log", "repo = archived run copy; nkpt")])
        add(sid, "input_abinit_conv_routeR_ngkpt_dense", ngk, "-", rr_lot, ksrc,
            f"denser Gamma-centred k mesh of the route-R k test ('k45' run), full BZ (kptopt 3); starting mesh "
            f"{'x'.join(map(str, kb))} = the production mesh (input_abinit_ngkpt L{L(sid, 'input_abinit_ngkpt')}, "
            f"{nkb} k); result rows {', '.join('L' + str(x) for x in kused)}", kfiles,
            dict(compare=kd, abi=a_ng), kused, "Table S-convergence note b, SI S-sec:conv")
        add(sid, "input_abinit_conv_routeR_nkpt_dense", nk, "-", rr_lot, ksrc,
            f"k points of the denser route-R mesh ({ngk}, full BZ, as echoed 'nkpt' by optic in optic_pbe.log), against "
            f"{nkb} on the production mesh (input_abinit_nscf_nkpt L{L(sid, 'input_abinit_nscf_nkpt')}); the "
            f"'{nkb} -> {nk}' of row names {', '.join('L' + str(x) for x in kused)}", kfiles,
            dict(log=nk), kused, "Table S-convergence note b ('denser k mesh')")
        ec = [str(int(r["system"]["ecut_Ha"])) if float(r["system"]["ecut_Ha"]).is_integer() else None
              for r in E["results"]]
        if ec[0] != "42" or None in ec or len(ec) != 3:
            stop(f"compare_{en}.json ecut {ec}")
        for k_, test in ((1, "ecut48"), (2, "ecut52")):
            gs = f"{RR}/{test}/{sid}/gs.abo"
            echo = grab(gs, r"^\s+ecut\s+([0-9.E+]+) Hartree", re.M)
            a_ec, a_p2 = abi(sid, test, "gs.abi", "ecut")
            a_ec2, a_p3 = abi(sid, test, "nscf_fullbz.abi", "ecut")
            if float(echo) != float(ec[k_]) or a_ec != ec[k_] or a_ec2 != ec[k_]:
                stop(f"{sid} {test}: ecut {echo} / {a_ec} / {a_ec2} != {ec[k_]}")
            add(sid, f"input_abinit_conv_routeR_ecut_step{k_}", ec[k_], "Ha", rr_lot,
                " + ".join([S(f"{RR}/compare_{en}.json", f"repo; results[{k_}].system.ecut_Ha"),
                            S(gs, "repo = archived run copy; ecut echo"), S(a_p2, "archived run input"),
                            S(a_p3, "archived run input")]),
                f"plane-wave cutoff of the {'first' if k_ == 1 else 'second'} raised-cutoff route-R run ('{test}'), GS, "
                f"NSCF and DDK; production cutoff 42 Ha (input_abinit_optics_ecut L{L('all', 'input_abinit_optics_ecut')}"
                f"); the reported change is {ec[1]} -> {ec[2]} Ha (row L{used_e}, named _48_52), 42 -> {ec[1]} in its "
                f"note", [f"{RR}/compare_{en}.json", gs, a_p2, a_p3], dict(compare=ec[k_], echo=echo, abi=a_ec),
                [used_e], "Table S-convergence note b ('higher cutoff'), SI S-sec:conv")
        nbs = {r["optic_parameters"]["nband_sum"] for n in (kn, en) for r in cj(n)["results"]}
        if len(nbs) != 1:
            stop(f"{sid}: route-R nband_sum {nbs}")
        nb = str(nbs.pop())
        nocc = {r["system"]["nocc"] for n in (kn, en) for r in cj(n)["results"]}
        nbc = {r["system"]["nband_converged"] for n in (kn, en) for r in cj(n)["results"]}
        if len(nocc) != 1 or nbc != {int(nb)}:
            stop(f"{sid}: nocc {nocc} / nband_converged {nbc} vs nband_sum {nb}")
        nocc = nocc.pop()
        if math.ceil(fractions.Fraction("2.4") * nocc / 4) * 4 != int(nb):
            stop(f"{sid}: nband_sum {nb} != round_up4(2.4 x {nocc})")
        ins = [f"{RR}/{t}/{sid}/optic_pbe.in" for t in ("k45", "ecut48", "ecut52")] + (
            [f"{RR}/broad/{sid}/optic_pbe.in"] if sid == "KDP_c_midH" else [])
        for p in ins:
            if fortran_param(p, "nband_sum") != nb or float(fortran_param(p, "scissor")) != 0.0:
                stop(f"{p}: nband_sum/scissor")
        add(sid, "input_optic_conv_routeR_nband_sum", nb, "-", rr_lot,
            " + ".join([S(f"{RR}/compare_{kn}.json", "repo; results[i].optic_parameters.nband_sum, every i")] +
                       [S(p, "repo = archived run copy") for p in ins[:1]]),
            f"bands summed by optic in every route-R test run (k, cutoff{', broadening' if sid == 'KDP_c_midH' else ''};"
            f" {len(ins)} inputs, all nband_sum {nb}, scissor 0): the reduced band count of route R, 2.4 x nocc rounded "
            f"up to a multiple of 4 (nocc {nocc}; = results[i].system.nband_converged of compare_{kn}.json and "
            f"compare_{en}.json; production nband_sum L{L(sid, 'input_optic_nband_sum')}); result rows "
            f"{', '.join('L' + str(x) for x in kused + [used_e])}", [f"{RR}/compare_{kn}.json"] + ins,
            dict(compare=nb), kused + [used_e], "SI S-sec:conv 'a reduced number of bands', Table S-convergence (b)")
    B = cj("KDP_c_broadening")
    br = [r["optic_parameters"]["broadening"] for r in B["results"]]
    if br[1] != 0.002 or len(br) != 3:
        stop(f"compare_KDP_c_broadening.json broadening {br}")
    bu = L("KDP_c_midH", "conv_broadening_maxd_rel_change")
    for tag, k_, val, fn in (("low", 0, br[0], "optic_pbe_b0p001.in"), ("high", 2, br[2], "optic_pbe_b0p004.in")):
        p = f"{RR}/broad/KDP_c_midH/{fn}"
        s = fortran_param(p, "broadening")
        if float(s) != val:
            stop(f"{p}: broadening {s}")
        add("KDP_c_midH", f"input_optic_conv_routeR_broadening_{tag}", s, "Ha", rr_lot,
            " + ".join([S(f"{RR}/compare_KDP_c_broadening.json", f"repo; results[{k_}].optic_parameters.broadening"),
                        S(p, "repo = archived run copy")]),
            f"{'lower' if tag == 'low' else 'higher'} broadening of the route-R broadening test (optic only, same EVK; "
            f"base 0.002 Ha = the production broadening, input_optic_broadening L{L('all', 'input_optic_broadening')}); "
            f"result row L{bu} (d36 1.1851/1.1850/1.1843 pm/V at 0.001/0.002/0.004 Ha)",
            [f"{RR}/compare_KDP_c_broadening.json", p], dict(compare=val, input=s), [bu],
            "Table S-convergence note b ('broadening values'), SI S-sec:conv")

    # ---------------------------------------------------------------- 13. SA_ClO4 band-scan counts
    full = L("SA_ClO4", "input_optic_nband_sum")
    if SROWS[full - 1][2] != "2024":
        stop("SA_ClO4 production nband_sum is not 2024")
    for nb, tag, used in ((1012, "half", [L("SA_ClO4", "max_abs_d_1064nm_nbs1012_a8_ar1083"),
                                         L("SA_ClO4", "nband_sum_scan_rel_change_max_abs_d_1064nm_a8_ar1083"),
                                         L("SA_ClO4", "powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_a8_ar1083"),
                                         L("SA_ClO4", "nband_sum_scan_rel_change_Delta_n_1064nm_a8_ar1083")]),
                          (1518, "three_quarter", [L("SA_ClO4", "max_abs_d_1064nm_nbs1518_a8_ar1083"),
                                                   L("SA_ClO4", "nband_sum_scan_max_rel_change_Re_eps_ii_1064nm_532nm_"
                                                                "1518_2024_a8_ar1083"),
                                                   L("SA_ClO4", "nband_sum_scan_abs_change_Delta_n_1064nm_1518_2024_a8_"
                                                                "ar1083")])):
        fl = []
        for r, a in clo4_scan_inputs(nb):
            if md5f(r) != md5f(a):
                stop(f"{r} differs from {a}")
            if fortran_param(r, "nband_sum") != str(nb) or fortran_param(r, "scissor") != "0.0440294000":
                stop(f"{r}: nband_sum/scissor")
            fl += [r, a]
        r0, a0 = clo4_scan_inputs(nb)[0]
        add("SA_ClO4", f"input_optic_nband_sum_scan_{tag}_a8", str(nb), "-",
            "ABINIT 10.8.3 optic (IPA, length gauge), do_antiresonant .FALSE., SHG = (R+AR)/2; the SA_ClO4 EVKs of record "
            "(as rows L323 and L674 state); NC HSE06 scissor 0.0440294 Ha; PBE+D3(BJ) fixed-cell geometry at the X-ray "
            "cell",
            S(r0, f"repo; = archived run input {a0}"),
            f"number of bands summed in optic in the {tag.replace('_', '-')} step of the SA_ClO4 band scan (8 split "
            f"inputs, all nband_sum {nb}, scissor 0.0440294 Ha, each byte-identical to its archived run input; list in "
            f"README); the full step is the production nband_sum 2024 (row input_optic_nband_sum, L{full}); used by "
            f"{', '.join('L' + str(x) for x in used)}", fl, dict(nband_sum=nb), used,
            "Table S-convergence and Table S-bandshg ('half / three-quarter / full'), SI S-sec:bands")
    return rows, rmap


# ------------------------------------------------------------------------------------------------ render / check
def render(commit):
    pins = load_pins()
    rows, rmap = build(commit, pins)
    hdr = SROWS[0]
    have = {(r[0], r[1]) for r in SROWS[1:] if len(r) >= 2}
    chk = json.load(open(os.path.join(HERE, F_CHKJ)))
    if chk.get("n_fail") != 0 or chk.get("script_md5") != md5f(os.path.join(HERE, F_CHK)) or \
            chk.get("pins_md5") != PINS_MD5 or chk.get("summary_csv", {}).get("md5") != SUMMARY_MD5:
        stop(f"{F_CHKJ}: failures, or written by another check script / other pins / other summary.csv")
    exp = chk["expected_row_values"]
    keys = set()
    for r in rows:
        k = (r[0], r[1])
        if len(r) != len(hdr) or any(not x for x in r):
            stop(f"incomplete row {k}")
        bad = sorted({ch for x in r for ch in x if ord(ch) > 127})
        if bad:
            stop(f"non-ASCII in {k}: {bad}")
        if "[PENDING" in r[8]:
            stop(f"pending marker in {k}")
        if k in keys:
            stop(f"duplicate candidate {k}")
        keys.add(k)
        if k in have:
            stop(f"{k} already in {SUMMARY}")
        if exp.get(f"{r[0]}|{r[1]}") != [r[2], r[3]]:
            stop(f"{k}: value/unit {[r[2], r[3]]} != {F_CHKJ} {exp.get(f'{r[0]}|{r[1]}')}")
    if {f"{s}|{q}" for s, q in keys} != set(exp):
        stop(f"candidate rows and {F_CHKJ} expected_row_values have different key sets")
    for other in sorted(glob.glob(os.path.join(REPO, "analysis", "s2_20261203", "*", F_CSV)) +
                        sorted(glob.glob(os.path.join(REPO, "paper", "**", F_CSV), recursive=True))):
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
    map_text = json.dumps({"generator": f"{REL}/{F_GEN}", "generator_md5": md5f(os.path.join(HERE, F_GEN)),
                           "check": f"{REL}/{F_CHK}", "check_md5": md5f(os.path.join(HERE, F_CHK)),
                           "check_result_md5": md5f(os.path.join(HERE, F_CHKJ)), "pins": f"{REL}/{F_PINS}",
                           "pins_md5": PINS_MD5, "living_files_checked_by_string": LIVING,
                           "summary_csv": {"lines": SUMMARY_LINES, "md5": SUMMARY_MD5}, "rows": rmap},
                          indent=1, sort_keys=True, ensure_ascii=True) + "\n"
    tab = ["| # | system | quantity | value | unit | rows that use it | meant for |", "|---|---|---|---|---|---|---|"]
    for i, (r, m) in enumerate(zip(rows, rmap), 1):
        tab.append(f"| {i} | {r[0]} | {r[1]} | {r[2]} | {r[3]} | {lrange(m['used_by_rows']) or '-'} | {m['target']} |")
    block = BEGIN + "\n" + "\n".join(tab) + "\n" + END
    return csv_text, map_text, block, rows, pins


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
    csv_text, map_text, block, rows, pins = render(c)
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
          f"regeneration; {len(pins)} pinned sources unchanged")
    return pins


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--check", action="store_true")
    g.add_argument("--commit", metavar="HASH")
    g.add_argument("--list-files", action="store_true")
    a = ap.parse_args()
    if a.list_files:
        pins = json.load(open(os.path.join(HERE, F_PINS)))
        for p in cited_files():
            print(f"{pins.get(p, '-'):32s} {md5f(p)} {p}")
        return
    if a.check:
        check()
        return
    if a.commit:
        pins = check()
        h = a.commit
        if not re.fullmatch(r"[0-9a-f]{7,40}", h):
            stop(f"{h!r} is not a hex commit hash")
        if subprocess.run(["git", "-C", REPO, "cat-file", "-e", f"{h}^{{commit}}"]).returncode:
            stop(f"unknown commit {h}")
        want = {k: v for k, v in pins.items() if not os.path.isabs(k)}
        for fn in (F_GEN, F_CHK, F_CHKJ, F_PINS, F_MAP, F_README):
            want[f"{REL}/{fn}"] = md5f(os.path.join(HERE, fn))
        errs = []
        for path, m in sorted(want.items()):
            q = subprocess.run(["git", "-C", REPO, "show", f"{h}:{path}"], capture_output=True)
            if q.returncode:
                errs.append(f"{path}: not in {h}")
            elif md5b(q.stdout) != m:
                errs.append(f"{path}: md5 in {h} {md5b(q.stdout)} != {m}")
        for path, ss in LIVING.items():
            q = subprocess.run(["git", "-C", REPO, "show", f"{h}:{path}"], capture_output=True)
            if q.returncode or any(s not in q.stdout.decode("utf-8") for s in ss):
                errs.append(f"{path}: quoted strings not all in {h}")
        q = subprocess.run(["git", "-C", REPO, "show", f"{h}:{SUMMARY}"], capture_output=True)
        if q.returncode or md5b(b"".join(q.stdout.splitlines(keepends=True)[:SUMMARY_LINES])) != SUMMARY_MD5:
            errs.append(f"{SUMMARY}: first {SUMMARY_LINES} lines differ in {h}")
        if errs:
            stop("commit check FAILED:\n" + "\n".join(errs))
        csv_text, _, _, rows, _ = render(h)
        with open(os.path.join(HERE, F_CSV), "w", newline="") as fh:
            fh.write(csv_text)
        print(f"commit {h} holds the {len(want)} cited repository files with their current md5; stamped git_commit = "
              f"{h} in {F_CSV} ({len(rows)} rows)")
        return
    csv_text, map_text, block, rows, pins = render(PENDING)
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
        print(f"{i:3d} {r[0]:10s} {r[1]:58s} {r[2]:>12s} {r[3]}")


if __name__ == "__main__":
    main()
