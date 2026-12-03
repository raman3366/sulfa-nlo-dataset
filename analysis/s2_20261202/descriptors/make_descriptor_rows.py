#!/usr/bin/env python3
"""make_descriptor_rows.py -- S2 track 'descriptors': candidate summary.csv rows (stdlib only).

Reads out/struct_descriptors_s2.json (struct_descriptors_s2.py, piserver), out/independent_check.json
(check_descriptors_independent.py, piserver), out/hbonds_SI.csv, out/MD5SUMS.piserver, results/summary.csv (rows L1-L624
of record, md5 15681bcc) and the files the rows cite (md5 recorded), and writes
  candidate_rows.csv      header = summary.csv line 1, csv.writer(lineterminator='\\r\\n'), git_commit PENDING_COMMIT
  candidate_rows_map.json every row -> the struct_descriptors_s2.json fields its value comes from
Values are rounded once, from the full-precision numbers of struct_descriptors_s2.json.
Text fixes after VERIFY.md (F1 depth-0 protocol clauses + balanced parentheses, F2 optB88 mapping reference, F3 ERRATA
statement; minor notes m1-m4): README.md, section 'Fixes after VERIFY.md'. No value changed.

usage (from any directory; --root = a repository checkout or a mirror holding the cited files):
  python3 -I make_descriptor_rows.py --root REPO              write the two files next to this script (or --outdir)
  python3 -I make_descriptor_rows.py --root REPO --check      regenerate and compare byte for byte with the written
                                                              files, except the git_commit field
  python3 -I make_descriptor_rows.py --root REPO --commit H   verify that commit H holds every cited repository file with
                                                              the cited md5 (summary.csv: its first 624 lines), then write
                                                              candidate_rows.csv with git_commit = H (map unchanged)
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
ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True)
ap.add_argument("--outdir", default=HERE)
ap.add_argument("--check", action="store_true")
ap.add_argument("--commit", default=None)
A = ap.parse_args()
ROOT = os.path.abspath(A.root)

DATE = "2026-12-02"              # generation date (IST)
PENDING = "PENDING_COMMIT"
D = "analysis/s2_20261202/descriptors/"
PI = "piserver:/data/work/s2_20261202/descriptors/"
N_OF_RECORD, SUM_MD5 = 624, "dd238c49e0b1cae8fec84ceb8dc2ffe8"
CITED = {}                       # repo-relative path -> full md5 (every file a row or a check cites)


def stop(msg):
    sys.exit("STOP: " + msg)


def md5_bytes(b):
    return hashlib.md5(b).hexdigest()


def summary_prefix(data):
    idx = -1
    for _ in range(N_OF_RECORD):
        idx = data.index(b"\n", idx + 1)
    return data[:idx + 1]


def own(rel):          # this track's files: in the root when it holds them, else next to this script
    p = os.path.join(ROOT, D + rel)
    return p if os.path.exists(p) else os.path.join(HERE, rel)


def cite(rel):
    if rel not in CITED:
        p = own(rel[len(D):]) if rel.startswith(D) else os.path.join(ROOT, rel)
        with open(p, "rb") as fh:
            data = fh.read()
        CITED[rel] = md5_bytes(summary_prefix(data)) if rel == "results/summary.csv" else md5_bytes(data)
    return CITED[rel][:8]


# ---------------------------------------------------------------- inputs and checks
JS, ICJ, SI, M5 = D + "out/struct_descriptors_s2.json", D + "out/independent_check.json", D + "out/hbonds_SI.csv", \
    D + "out/MD5SUMS.piserver"
SCRIPT, CHECKER, RUNNER, ME = (D + "struct_descriptors_s2.py", D + "check_descriptors_independent.py",
                               D + "stage_and_run.sh", D + "make_descriptor_rows.py")
for f in (JS, ICJ, SI, M5, SCRIPT, CHECKER, RUNNER, ME):
    cite(f)
with open(own("out/struct_descriptors_s2.json")) as fh:
    V = json.load(fh)
with open(own("out/independent_check.json")) as fh:
    IC = json.load(fh)
pis = {}
for line in open(own("out/MD5SUMS.piserver")):
    m, f = line.split()
    pis[f] = m
for f in ("struct_descriptors_s2.json", "independent_check.json", "hbonds_SI.csv"):
    if pis.get(f) != CITED[D + "out/" + f]:
        stop(f"out/{f}: md5 differs from the piserver record MD5SUMS.piserver")
if V["script_md5"] != CITED[SCRIPT]:
    stop("struct_descriptors_s2.json was made by another struct_descriptors_s2.py")
if IC["verdict"] != "PASS" or IC["n_fail"] != 0 or IC["descriptors_json_md5"] != CITED[JS]:
    stop("independent check not PASS, or made from another struct_descriptors_s2.json")
if IC["script_md5"] != CITED[CHECKER]:
    stop("independent_check.json was made by another checker")
for rel, rec in V["inputs"].items():
    if cite(rel) != rec["md5"][:8] or CITED[rel] != rec["md5"]:
        stop(f"md5 of {rel} differs from struct_descriptors_s2.json")
if cite("results/summary.csv") != SUM_MD5[:8] or CITED["results/summary.csv"] != SUM_MD5:
    stop("first 624 lines of summary.csv differ from the state of record 15681bcc")
with open(os.path.join(ROOT, "results/summary.csv"), "rb") as fh:
    TXT = fh.read().decode()
ALL = [next(csv.reader(io.StringIO(l.rstrip("\r")))) for l in TXT.split("\n") if l]
HEADER = ALL[0]
if HEADER != ["system", "quantity", "value", "unit", "level_of_theory", "source_file", "date", "git_commit", "note"]:
    stop("summary.csv header")
ROW = {i: r for i, r in enumerate(ALL[:N_OF_RECORD], 1)}
HAVE = {(r[0], r[1]) for r in ALL[:N_OF_RECORD]}
LATER = {(r[0], r[1]): r for r in ALL[N_OF_RECORD:]}


def L(n, system, quantity, value=None):
    r = ROW[n]
    if r[0] != system or r[1] != quantity or (value is not None and r[2] != value):
        stop(f"L{n} is {r[:3]}, expected {system} {quantity} {value}")
    return r


SALTS = ["SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4"]
POLAR = ["SA_NO3", "SA_H2PO4", "SA_ClO4"]
CENTRIC = ["SA_Cl", "SA_SO4"]
SY = V["systems"]
# rows of record: linear optics (indicatrix), SHG, stage-1 geometry checks
LIN = {"SA_NO3": (183, "Delta_n_1064nm_production_ar1083"), "SA_H2PO4": (172, "Delta_n_1064nm_production_ar1083"),
       "SA_ClO4": (326, "Delta_n_1064nm_a8_ar1083"), "SA_Cl": (349, "Delta_n_1064nm_v4_ar1083"),
       "SA_SO4": (544, "Delta_n_1064nm_v4_ar1083")}
SHG = {"SA_NO3": (180, "max_abs_d_1064nm_production_ar1083"), "SA_H2PO4": (169, "max_abs_d_1064nm_production_ar1083"),
       "SA_ClO4": (323, "max_abs_d_1064nm_a8_ar1083")}
RMSD = {"SA_NO3": 103, "SA_H2PO4": 100, "SA_ClO4": 94, "SA_Cl": 88, "SA_SO4": 109}
RMSD_OB = {"SA_NO3": 106, "SA_ClO4": 97, "SA_Cl": 91}
XRDHB = {"SA_NO3": 104, "SA_H2PO4": 101, "SA_ClO4": 95, "SA_Cl": 89, "SA_SO4": 110}
for s in SALTS:
    n, q = LIN[s]
    r = L(n, s, q)
    ind = SY[s]["indicatrix_1064"]
    if r[2] != f"{ind['delta_n_1064']:.5f}" or not r[5].startswith(ind["json"]) or ind["rows"]["linear"] != f"L{n}":
        stop(f"{s}: indicatrix JSON / Delta n differ from row L{n}")
    L(RMSD[s], s, "heavy_RMSD_vs_xray_PBE+D3(BJ)")
    L(XRDHB[s], s, "hbonds_DA_within_0.05A_PBE+D3(BJ)")
    if "relax_fixedcell.out" not in ROW[RMSD[s]][5]:
        stop(f"L{RMSD[s]} source")
for s in POLAR:
    n, q = SHG[s]
    r = L(n, s, q)
    dc = SY[s]["dft_comparison"]
    if not r[5].startswith(dc["json"]) or dc["row_shg"] != f"L{n}" or dc["json"] != SY[s]["indicatrix_1064"]["json"]:
        stop(f"{s}: d tensor JSON differs from the source of L{n}")
for s, n in RMSD_OB.items():
    L(n, s, "heavy_RMSD_vs_xray_optB88")
for s in SALTS:
    gc = V["geometry_checks"][s]
    for k in ("chain_gs", "systems_gs"):
        if gc[k]["max_abs_dcell_A"] > 1e-6 or gc[k]["max_abs_dpos_A"] > 1e-6:
            stop(f"{s}: relax final frame differs from the optics gs.abi ({k})")
L(322, "SA_ClO4", "nband_sum_scan_rel_change_max_abs_d_1064nm_a8_ar1083", "19.15")
L(191, "SA_NO3", "nband_sum_scan_rel_change_max_abs_d_1064nm_ar1083", "2.41")
L(196, "SA_H2PO4", "nband_sum_scan_rel_change_max_abs_d_1064nm_ar1083", "4.05")
GEO_BASE = "QE PBE+D3(BJ) (two-body) fixed-cell relax at the X-ray cell; SSSP 1.3 70/560 Ry; forces 1e-4 Ry/bohr"
OB_BASE = "QE optB88-vdW fixed-cell relax at the X-ray cell (sensitivity check); SSSP 1.3 70/560 Ry; forces 1e-4 Ry/bohr"
for s in SALTS:
    if not ROW[RMSD[s]][4].startswith(GEO_BASE):
        stop(f"L{RMSD[s]} level_of_theory")
for s, n in RMSD_OB.items():
    if not ROW[n][4].startswith(OB_BASE):
        stop(f"L{n} level_of_theory")

DEC, DEF, A7, ERR, EXP = ("reports/decisions/2026-12-02_S2_start.md", "reports/s2_20261202/S2_DEFAULTS.md",
                          "reports/s2_20261202/inventory/A7_descriptor_inputs.md", "results/ERRATA.md",
                          "structures/expected_cells.csv")
OLD = "analysis/quality_2026-11-17/struct_descriptors.py"
OPTA = "validation/optic1083/a8/DECISION_SHG_REPORTING.md"
MKI = "scripts/make_inputs.py"
for p in (DEC, DEF, A7, ERR, EXP, OLD, OPTA, MKI):
    cite(p)
with open(os.path.join(ROOT, EXP), newline="") as fh:
    EXPC = {r["id"]: r for r in csv.DictReader(fh)}
with open(os.path.join(ROOT, MKI)) as fh:
    if 'XH = {"C": 1.083, "N": 1.009, "O": 0.983}' not in fh.read():
        stop("make_inputs.py X-H lengths")
with open(own("out/hbonds_SI.csv"), newline="") as fh:
    SIROWS = list(csv.DictReader(fh))

G = {k: cite(v) for k, v in dict(script=SCRIPT, json=JS, checker=CHECKER, icjs=ICJ, rows=ME, si=SI, run=RUNNER).items()}
GEN = (f"generator {SCRIPT} (md5 {G['script']}; piserver, python {V['python']}, numpy {V['numpy']}; staged and run by "
       f"{RUNNER} md5 {G['run']}, inputs md5-checked on both ends) -> {JS} (md5 {G['json']}); independent check "
       f"{CHECKER} (md5 {G['checker']}; ASE readers and neighbour lists, indicatrix re-diagonalised from Re eps, exact "
       f"Gauss quadrature for Phi, union-find dimensionality, published bonds placed from the raw CIFs) -> {ICJ} (md5 "
       f"{G['icjs']}): {IC['n_compared']} comparisons PASS (largest difference of a real-valued descriptor "
       f"{max(v for v in IC['max_diff'].values() if v is not None):.1e}); rows {ME} (md5 {G['rows']})")
DER = (f"DERIVED ROW (S2-2 'yes', Anantha 2 Dec 2026, {DEC} md5 {cite(DEC)}; definitions D-9 of {DEF} md5 {cite(DEF)}, "
       f"approved S2-5): post-processing of archived geometries and optic JSONs, no new compute; value from the "
       f"full-precision JSON field, rounded once")
NOTCONV = (f"NOT BAND-CONVERGED (option A, Anantha 25 Nov 2026; {OPTA} md5 {cite(OPTA)}); the d tensor compared here is "
           "the A8 2024-band tensor of record (L323), band uncertainty 19.15 % on max|d| at 1064 nm (L322)")


def fmt(x, nd):
    s = f"{x:.{nd}f}"
    return s[1:] if s.startswith("-") and float(s) == 0.0 else s


def trip(xs, nd):
    return "/".join(fmt(x, nd) for x in xs)


AX = ("n_alpha", "n_beta", "n_gamma")
SG = {"SA_NO3": "Cc", "SA_H2PO4": "Pc", "SA_ClO4": "P2_1", "SA_Cl": "Pbnb", "SA_SO4": "Pbcn"}
PGT = {"SA_NO3": "m", "SA_H2PO4": "m", "SA_ClO4": "2", "SA_Cl": "mmm", "SA_SO4": "mmm"}


def frame(s):
    t = f"Cartesian frame x || a, y || b, z = x cross y ({SG[s]}, point group {PGT[s]}"
    if s == "SA_NO3":
        t += "; the calculation cell is the C-centred primitive cell, written in the same frame"
    if s == "SA_Cl":
        t += "; the CIF's Pbnb setting, a 7.4608, b 7.7278, c 31.694 A, z || c"
    if s == "SA_SO4":
        t += "; z || c"
    return t + ")"


def ind_axes(s):
    """the indicatrix axes in the frame, from the JSON (axis angles to a, b, c)"""
    av = SY[s]["indicatrix_1064"]["axes_vs_lattice_deg"]
    out = []
    for k in AX:
        par = [x for x in "abc" if av[k][x] < 1e-6]
        if par:
            out.append(f"{k} || {par[0]}")
        else:
            out.append(f"{k} in the a-c plane at {av[k]['a']:.1f} deg from a and {av[k]['c']:.1f} deg from c")
    return "; ".join(out)


def balanced(t):
    """True when every '(' of t is closed by a later ')' and no ')' comes first"""
    d = 0
    for ch in t:
        d += (ch == "(") - (ch == ")")
        if d < 0:
            return False
    return d == 0


def depth0_split(t):
    """split t at the '; ' separators that lie outside every parenthesis (VERIFY.md F1)"""
    out, d, start, i = [], 0, 0, 0
    while i < len(t):
        if t[i] == "(":
            d += 1
        elif t[i] == ")":
            d -= 1
        elif d == 0 and t.startswith("; ", i):
            out.append(t[start:i])
            start = i = i + 2
            continue
        i += 1
    out.append(t[start:])
    if not balanced(t) or "; ".join(out) != t:
        stop(f"depth-0 split of '{t[:60]}...'")
    return out


PROT_KEEP = ("ABINIT 10.8.3 optic", "NC HSE scissor", "nband_sum", "k ")


def prot_clauses(n):
    """the optic protocol of row L<n>: its whole depth-0 clauses that start with PROT_KEEP, one each, in row order"""
    keep = [c for c in depth0_split(ROW[n][4]) if c.startswith(PROT_KEEP)]
    t = "; ".join(keep)
    if ("vc-relax" in t or [sum(c.startswith(p) for c in keep) for p in PROT_KEEP] != [1, 1, 1, 1]
            or not all(balanced(c) for c in keep)):
        stop(f"protocol clauses of L{n}")
    return t


# geometry label: the optic rows whose level_of_theory says 'vc-relaxed' (results/ERRATA.md, 27 Nov 2026: rows 169-175 and
# 323-331 of summary.csv; the optics inputs are the fixed-cell relax at the X-ray cell)
VC = {n for n in (169, 172, 180, 183, 323, 326, 349, 544) if "vc-relax" in ROW[n][4]}
if VC != {169, 172, 323, 326}:
    stop(f"rows with a 'vc-relaxed' geometry label {sorted(VC)}, expected L169/L172/L323/L326 (ERRATA)")


def geo_clause(n):
    """the geometry clause of the optic protocol of L<n>, with the ERRATA pointer where the row's label is wrong"""
    t = "PBE+D3(BJ) fixed-cell geometry at the X-ray cell"
    if n in VC:
        t += f" (geometry label of L{n} corrected: {ERR} md5 {cite(ERR)}, 27 Nov 2026)"
    return t


def sci(x):
    return "0" if x == 0 else f"{x:.1e}"


def errtxt(s, n):
    """VERIFY.md F3: the note of a row that restates the protocol of a row with the wrong geometry label says so"""
    gc = V["geometry_checks"][s]
    dcell = max(gc[k]["max_abs_dcell_A"] for k in ("chain_gs", "systems_gs"))
    dpos = max(gc[k]["max_abs_dpos_A"] for k in ("chain_gs", "systems_gs"))
    return (f"geometry label of L{n} corrected: the level_of_theory of L{n} names a variable-cell relaxed geometry; {ERR} "
            f"(md5 {cite(ERR)}, 27 Nov 2026) records that the optics inputs of that row are the fixed-cell relax at the "
            f"X-ray cell (results/stage1/{s}/relax_fixedcell.out), and this generator verifies it again (the final relax "
            f"frame equals the optics gs.abi to {sci(dcell)} A in the cell and {sci(dpos)} A in the positions)")


def origin(n):
    sf = ROW[n][5]
    m = re.search(r"\(([a-z0-9-]+:/data/[^,;){]*)", sf)
    a = re.search(r"archive (/root/sulfa-nlo-archive/[^,;)]*)", sf)
    if not m or not a:
        stop(f"origin of L{n}")
    return f"{m.group(1).rstrip('/')}; archive {a.group(1)}"


def ind_text(s):
    n, q = LIN[s]
    i = SY[s]["indicatrix_1064"]
    return (f"indicatrix = principal axes of the IPA Re eps at 1064 nm (n_alpha < n_beta < n_gamma: "
            f"{trip(i['n_principal_1064'], 5)}) of row L{n} {q} ({prot_clauses(n)}; {geo_clause(n)})")


def ind_src(s):
    n, _ = LIN[s]
    p = SY[s]["indicatrix_1064"]["json"]
    return f"{p} (md5 {cite(p)}; {origin(n)})"


def ind_note(s):
    i = SY[s]["indicatrix_1064"]
    rot = max(i["axis_angle_1064_532_deg"].values())
    return (f"indicatrix axes in this frame: {ind_axes(s)} (Re eps diagonalised at 1064 nm; the axes turn by "
            f"{rot:.2f} deg between 1064 and 532 nm)")


DESC_SRC = f"{JS} (md5 {G['json']}; {PI}out/struct_descriptors_s2.json)"
SI_SRC = f"{SI} (md5 {G['si']}; {PI}out/hbonds_SI.csv)"


def geo_src(s, g="optgeom"):
    if g == "optgeom":
        p = f"results/stage1/{s}/relax_fixedcell.out"
        return f"{p} (md5 {cite(p)}; repository stage-1 output, the geometry behind L{RMSD[s]})"
    if g == "optB88":
        p = f"results/stage1/{s}/relax_optb88.out"
        return f"{p} (md5 {cite(p)}; repository stage-1 output, the geometry behind L{RMSD_OB[s]})"
    p = f"systems/{s}/00_structure/{s}_Hnorm_cell.xyz"
    cif = f"structures/raw/{EXPC[s]['cod_id']}.cif"
    return f"{p} (md5 {cite(p)}; written by {MKI} from {cif} md5 {cite(cif)})"


def geo_lot(s, g="optgeom"):
    cod = EXPC[s]["cod_id"]
    if g == "optgeom":
        return (f"geometric descriptor of the {GEO_BASE} (COD {cod}): the final frame of "
                f"results/stage1/{s}/relax_fixedcell.out, identical to the geometry of the optics chain of record "
                f"(cell <= 1e-6 A, positions <= 1e-6 A); post-processing only, no new compute")
    if g == "optB88":
        return (f"geometric descriptor of the {OB_BASE} (COD {cod}): the final frame of "
                f"results/stage1/{s}/relax_optb88.out; geometry-sensitivity value; post-processing only, no new compute")
    return (f"geometric descriptor of the X-ray structure (COD {cod}; {EXPC[s]['structure_reference'].split(';')[0]}) "
            f"with X-H set to neutron-normalised lengths (C-H 1.083, N-H 1.009, O-H 0.983 A; {MKI}), in the calculation "
            f"cell; geometry-sensitivity value; post-processing only, no new compute")


CT_DEF = ("CT axis u = unit vector N(ammonium) -> S of each cation (N(ammonium) = the N carrying three H; D-9; HANDOVER's "
          "'C1 -> S' is label-dependent)")


def polar_def(s):
    if PGT[s] == "m":
        return ("polar reference p = <u>/|<u>|, the mean CT vector over the cations of the cell, in the a-c mirror plane "
                "by symmetry (D-9, point group m)")
    return "polar reference p = b (the 2-fold axis of P2_1), with the sense that makes <u>.p > 0 (D-9)"


PHI_DEF = ("Zyss-Oudar oriented-gas tensor F_IJK = <u_I u_J u_K> over the cations of the cell (Zyss & Oudar, Phys. Rev. "
           "A 26 (1982) 2028); Phi = sqrt(7 <F_par^2>) with <F_par^2> the orientational average of (F:eee)^2 over unit "
           "vectors e, in closed form (2|F|^2 + 3|v|^2)/35, v_I = F_IJJ = <u_I>, so Phi = sqrt((2|F|^2 + 3|v|^2)/5); "
           "Phi = 1 for parallel CT axes, 0 for a centrosymmetric arrangement; the 17 Nov definition "
           f"({OLD} md5 {cite(OLD)}: the same average over 40,000 Fibonacci directions)")
RING_DEF = ("ring normal n = normal of the least-squares plane of the six ring C of each cation (sign irrelevant); order "
            "tensor Q = <(3 n n - 1)/2> over the cations of the cell; S_ring = largest eigenvalue of Q (1 = all rings "
            "parallel; -0.5 bound for normals all perpendicular to one axis); director = its eigenvector (the 'mean ring "
            "normal')")
HB_DEF = ("N-H...A and O-H...A with D...A <= 3.2 A, H...A <= 2.5 A and angle D-H...A >= 120 deg (D-9); donor = the N or "
          "O within 1.3 A of the H; acceptors: all O, the sulfonamide N, and Cl- only (never the Cl of ClO4-)")
BONDI_DEF = ("H...A < r_vdW(H) + r_vdW(A) (Bondi 1964: O 2.72, N 2.75, Cl 2.95 A) and angle D-H...A >= 120 deg, the 17 Nov "
             "criterion, with the corrected acceptor set (all O, the sulfonamide N, Cl- only)")
DIM_DEF = ("network dimensionality = rank of the lattice translations of the closed cycles of the periodic graph whose "
           "nodes are the molecule copies and whose edges are the H-bonds (3 = 3D network, 2 = layers, 1 = chains, "
           "0 = finite)")

ROWS = []


def row(system, quantity, value, unit, lot, source, note, fields):
    if system == "SA_ClO4" and "Kleinman_d" in quantity and not note.startswith("NOT BAND-CONVERGED (option A"):
        stop(f"{quantity}: SA_ClO4 note must start with the option-A flag")
    if (system, quantity) in HAVE:
        stop(f"({system}, {quantity}) already in summary.csv L1-L{N_OF_RECORD}")
    if any((r["system"], r["quantity"]) == (system, quantity) for r in ROWS):
        stop(f"duplicate candidate {system} {quantity}")
    for bad in ("vc-relax", "Pccn", "[PENDING", "\n", "\r", "{", "}"):
        if bad in lot + source + note:
            stop(f"{system} {quantity}: '{bad}' in a text field")
    for name, t in (("level_of_theory", lot), ("source_file", source), ("note", note)):     # VERIFY.md F1
        if not balanced(t):
            stop(f"{system} {quantity}: unbalanced parentheses in {name}")
    ROWS.append(dict(system=system, quantity=quantity, value=value, unit=unit, lot=lot, source=source, note=note,
                     fields=fields))


def GE(s, g="optgeom"):
    return SY[s]["geometries"][g]


def F(s, g="optgeom"):
    return f"systems['{s}']['geometries']['{g}']"


def geoms(s):
    return [g for g in ("optgeom", "xray_Hnorm", "optB88") if g in SY[s]["geometries"]]


GLAB = {"optgeom": "PBE+D3(BJ) (of record)", "xray_Hnorm": "X-ray (H-normalised)", "optB88": "optB88-vdW"}


def across(s, fn, nd):
    return ", ".join(f"{GLAB[g]} {fmt(fn(GE(s, g)), nd)}" for g in geoms(s))


# ================================================================ A. polar order (SA_NO3, SA_H2PO4, SA_ClO4)
for s in POLAR:
    og = GE(s)["oriented_gas"]
    if og["theta_p_spread_deg"] > 1e-9:
        stop(f"{s}: theta_p not single-valued")
    base_note = (f"{CT_DEF}; {polar_def(s)}; {frame(s)}; all cations symmetry-equivalent (Z' = 1), so theta_p is one "
                 f"value; {DER}; {GEN}")
    if PGT[s] == "m":
        p = og["p"]
        row(s, "polar_reference_azimuth_ac_from_a_optgeom", fmt(og["p_azimuth_ac_from_a_deg"], 2), "deg", geo_lot(s),
            f"{DESC_SRC}; {geo_src(s)}",
            f"direction of p = <u>/|<u>| in the a-c mirror plane: atan2(p_z, p_x) = {og['p_azimuth_ac_from_a_deg']:.4f} deg "
            f"from +a toward +z (z = x cross y = c* direction; range -180 to 180); p = ({p[0]:.5f}, {p[1]:.1e}, {p[2]:.5f}); "
            f"|<u>| = {og['mean_CT_vector_norm']:.4f}; angle of p to c {og['p_angle_to_c_deg']:.2f} deg; p axis angles to "
            f"the indicatrix of L{LIN[s][0]} (n_alpha/n_beta/n_gamma) "
            f"{trip([og['p_axis_angles_to_indicatrix_deg'][k] for k in AX], 2)} deg; the polar axis carries a sense only "
            f"through the u = N -> S convention (it flips with the absolute structure); other geometries: "
            f"{across(s, lambda x: x['oriented_gas']['p_azimuth_ac_from_a_deg'], 2)} deg; {base_note}",
            {"value": F(s) + "['oriented_gas']['p_azimuth_ac_from_a_deg']"})
    th = og["theta_p_deg"]
    row(s, "theta_CT_NS_to_polar_axis_optgeom", fmt(th, 2), "deg", geo_lot(s), f"{DESC_SRC}; {geo_src(s)}",
        f"theta_p = angle between u and p = {th:.4f} deg (the same for every cation); cos theta_p = {og['mean_cos']:.5f}; "
        f"N...S distance {og['d_NS_A'][0]:.3f} A; p axis angles to n_alpha/n_beta/n_gamma (L{LIN[s][0]}) "
        f"{trip([og['p_axis_angles_to_indicatrix_deg'][k] for k in AX], 2)} deg; geometry sensitivity in rows "
        f"theta_CT_NS_to_polar_axis_xray" + ("/_optB88geom" if "optB88" in SY[s]["geometries"] else "") +
        f"; {base_note}",
        {"value": F(s) + "['oriented_gas']['theta_p_deg']"})
    row(s, "ZO_mean_cos_cos3_cos_sin2_CT_NS_to_polar_axis_optgeom",
        trip([og["mean_cos"], og["mean_cos3"], og["mean_cos_sin2"]], 4), "-/-/-", geo_lot(s), f"{DESC_SRC}; {geo_src(s)}",
        f"oriented-gas order parameters of the CT axes about p: <cos theta> {og['mean_cos']:.6f}, <cos^3 theta> "
        f"{og['mean_cos3']:.6f}, <cos theta sin^2 theta> {og['mean_cos_sin2']:.6f} (theta = theta_p, row "
        f"theta_CT_NS_to_polar_axis_optgeom; <cos^3> weights the beta_zzz-like, <cos sin^2> the beta_zxx-like projection "
        f"of a 1D CT unit onto the polar axis); other geometries <cos theta>: "
        f"{across(s, lambda x: x['oriented_gas']['mean_cos'], 4)}; {base_note}",
        {"value": [F(s) + f"['oriented_gas']['{k}']" for k in ("mean_cos", "mean_cos3", "mean_cos_sin2")]})

# ================================================================ B. Zyss-Oudar Phi (all salts)
for s in SALTS:
    og = GE(s)["oriented_gas"]
    if PGT[s] == "mmm":
        if og["Phi"] > 1e-12 or og["F_norm"] > 1e-12:
            stop(f"{s}: Phi not 0")
        v, extra = "0", (f"exactly 0 by symmetry (centrosymmetric point group mmm: the eight cations of the cell carry "
                         f"+-u in pairs, so F = 0 and <u> = 0; computed |F| {og['F_norm']:.1e}); the polar order of single "
                         f"cation sheets is in row sheet_polar_order_CT_NS_optgeom")
    else:
        v = fmt(og["Phi"], 4)
        extra = (f"Phi = {og['Phi']:.6f}; |F| {og['F_norm']:.5f}; |<u>| {og['mean_CT_vector_norm']:.5f}; dipolar (l = 1) "
                 f"share of |F|^2 {og['dipolar_fraction_F']:.4f} (= 3|v|^2/(5|F|^2)); the 40,000-direction average gives "
                 f"{og['Phi_17Nov_quadrature']:.6f}; other geometries: {across(s, lambda x: x['oriented_gas']['Phi'], 4)}; "
                 f"{polar_def(s)}; comparison with the DFT d tensor in row ZO_F_cos_sim_vs_Kleinman_d_1064nm_"
                 f"{SY[s]['indicatrix_1064']['protocol']}")
    row(s, "ZO_Phi_CT_NS_optgeom", v, "-", geo_lot(s), f"{DESC_SRC}; {geo_src(s)}",
        f"{PHI_DEF}; {extra}; {CT_DEF}; F and u in the {frame(s)} (Phi is rotation-invariant); {DER}; {GEN}",
        {"value": F(s) + "['oriented_gas']['Phi']"})

# ================================================================ C. comparison with the DFT d tensor (polar salts)
for s in POLAR:
    dc = SY[s]["dft_comparison"]
    og = GE(s)["oriented_gas"]
    n, q = SHG[s]
    prot = SY[s]["indicatrix_1064"]["protocol"]
    lot = f"{geo_lot(s)}; compared with Re d at 1064 nm of row L{n} {q} ({prot_clauses(n)}; {geo_clause(n)})"
    err = f"{errtxt(s, n)}; " if n in VC else ""
    src = f"{DESC_SRC}; {geo_src(s)}; {dc['json']} (md5 {cite(dc['json'])}; {origin(n)})"
    kdef = ("K(d) = Kleinman (full permutation) symmetrisation of Re d_ijk (d_ijk = d_il, Voigt l(jk)), K_ijk = (d_ijk + "
            "d_jki + d_kij)/3; dipolar part P1_ijk = (delta_ij w_k + delta_ik w_j + delta_jk w_i)/5 with w_i = T_ijj")
    band = (f"band check MET over 462 -> 924 (L191 +2.41 %)" if s == "SA_NO3" else
            f"band check MET over 506 -> 1012 (L196 +4.05 %)" if s == "SA_H2PO4" else "")
    pre = NOTCONV + "; " if s == "SA_ClO4" else ""
    sym = (" (both vector parts lie along b by the symmetry of P2_1, so their angle is 0 by symmetry and is not a row)"
           if PGT[s] == "2" else "")
    row(s, f"ZO_F_cos_sim_vs_Kleinman_d_1064nm_{prot}", fmt(dc["cos_sim_F_Kd"], 3), "-", lot, src,
        pre + f"Frobenius cosine sum(F_ijk K_ijk)/(|F| |K|) = {dc['cos_sim_F_Kd']:.5f} between the oriented-gas tensor F "
        f"(row ZO_Phi_CT_NS_optgeom) and K(d); with the raw Re d {dc['cos_sim_F_d']:.4f}; {kdef}; dipolar share of |K|^2 "
        f"{dc['dipolar_fraction_Kd']:.4f}, of |F|^2 {dc['dipolar_fraction_F']:.4f}; cosine of the dipolar parts "
        f"{dc['cos_sim_dipolar_parts']:.4f}, of the octupolar (l = 3) parts {dc['cos_sim_octupolar_parts']:.4f}: the "
        f"vector parts agree in direction{sym}, the octupolar parts, which carry most of |K|^2, are anticorrelated; "
        f"|K(d)|/|d| {dc['Kd_norm_over_d_norm']:.4f}; max|Im d|/max|Re d| {dc['max_abs_Im_over_max_abs_Re']:.4f}; the "
        f"sign of the cosine depends on the u = N -> S convention, on the sign of the cation's beta_uuu and on the chi(2) "
        f"sign convention of optic; |cos| measures the shape agreement; both tensors in the {frame(s)}; "
        + (f"{band}; " if band else "")
        + (f"the 17 Nov file compared the superseded production_ar1083 1012-band tensor (cosine "
           f"{SY[s]['regression_vs_17Nov']['cos_sim_F_Kd_17Nov_superseded_tensor']:.3f}, defect 2 of D-9); it is "
           f"not an input; " if s == "SA_ClO4" else "")
        + f"{err}{DER}; {GEN}",
        {"value": f"systems['{s}']['dft_comparison']['cos_sim_F_Kd']"})
    if PGT[s] == "m":
        wv = dc["vector_part_Kd"]
        wn = sum(x * x for x in wv) ** 0.5
        row(s, f"angle_mean_CT_NS_vs_Kleinman_d_vector_part_1064nm_{prot}",
            fmt(dc["angle_mean_u_vs_Kd_vector_part_signed_deg"], 1), "deg", lot, src,
            f"D-9 check of the polar reference: angle between <u> (p, row polar_reference_azimuth_ac_from_a_optgeom, "
            f"azimuth {og['p_azimuth_ac_from_a_deg']:.2f} deg) and the vector part w_i = K_ijj of K(d) = "
            f"{dc['angle_mean_u_vs_Kd_vector_part_signed_deg']:.3f} deg (as vectors; as axes the same); w = "
            f"({wv[0]:.4f}, 0, {wv[2]:.4f}) pm/V, azimuth "
            f"{dc['Kd_vector_part_azimuth_ac_from_a_deg']:.2f} deg from +a toward +z"
            + (" (= row d_Kleinman_sym_vector_part_angle_from_a_1064nm_production_ar1083 of the S2 shg track)"
               if s == "SA_NO3" else "")
            + f"; |w| = {wn:.4f} pm/V, and the l = 1 tensor part P1 has norm sqrt(3/5)|w| = {(0.6 ** 0.5) * wn:.4f} pm/V"
            + (" (the S2 shg track's row d_Kleinman_sym_vector_part_norm_1064nm_production_ar1083 is this |P1|)"
               if s == "SA_NO3" else "")
            + f"; with the raw Re d (w_i = d_ijj) {dc['angle_mean_u_vs_raw_d_vector_part_signed_deg']:.2f} deg; {kdef}; "
            f"the vector part is a small share of K(d) ({dc['dipolar_fraction_Kd']:.4f} of |K|^2), so its direction is "
            f"sensitive to the tensor details; both in the {frame(s)}; {band}; {err}{DER}; {GEN}",
            {"value": f"systems['{s}']['dft_comparison']['angle_mean_u_vs_Kd_vector_part_signed_deg']"})

# ================================================================ D. ring order and the indicatrix (all salts)
for s in SALTS:
    ro = GE(s)["ring_order"]
    prot = SY[s]["indicatrix_1064"]["protocol"]
    ilot = f"{geo_lot(s)}; {ind_text(s)}"
    isrc = f"{DESC_SRC}; {geo_src(s)}; {ind_src(s)}"
    common = f"{frame(s)}; {ind_note(s)}; " + (f"{errtxt(s, LIN[s][0])}; " if LIN[s][0] in VC else "") + f"{DER}; {GEN}"
    row(s, "ring_normal_order_S_ring_optgeom", fmt(ro["S_ring"], 4), "-", geo_lot(s), f"{DESC_SRC}; {geo_src(s)}",
        f"{RING_DEF}; S_ring = {ro['S_ring']:.6f}; eigenvalues of Q {trip(ro['Q_eigenvalues'], 4)}; director axis angles "
        f"to n_alpha/n_beta/n_gamma of L{LIN[s][0]} {trip([ro['director_axis_angles_deg'][k] for k in AX], 2)} deg (row "
        f"ring_director_angle_to_n_alpha_n_beta_n_gamma_1064nm_{prot}); largest out-of-plane deviation of a ring C "
        f"{ro['ring_max_out_of_plane_A']:.4f} A; geometry sensitivity in rows ring_normal_order_S_ring_xray"
        + ("/_optB88geom" if "optB88" in SY[s]["geometries"] else "") + f"; {frame(s)}; {DER}; {GEN}",
        {"value": F(s) + "['ring_order']['S_ring']"})
    row(s, f"ring_director_angle_to_n_alpha_n_beta_n_gamma_1064nm_{prot}",
        trip([ro["director_axis_angles_deg"][k] for k in AX], 2), "deg/deg/deg", ilot, isrc,
        f"axis angles (0-90 deg) between the ring director (eigenvector of the largest eigenvalue of Q, the mean ring "
        f"normal; row ring_normal_order_S_ring_optgeom) and n_alpha, n_beta, n_gamma; {RING_DEF}"
        + ("; in mmm the director and the indicatrix axes lie along a, b or c by symmetry; here the director || b || "
           "n_alpha" if PGT[s] == "mmm" else "; b is a principal axis of Q and of eps by symmetry (n_beta || b); the "
                                             "director lies in the a-c plane")
        + f"; {common}",
        {"value": [F(s) + f"['ring_order']['director_axis_angles_deg']['{k}']" for k in AX]})
    row(s, f"ring_normal_cos2_to_n_alpha_n_beta_n_gamma_1064nm_{prot}",
        trip([ro["mean_cos2_normal"][k] for k in AX], 4), "-/-/-", ilot, isrc,
        f"<cos^2> of the angle between each cation's ring normal and n_alpha, n_beta, n_gamma (sum = 1: "
        f"{sum(ro['mean_cos2_normal'].values()):.6f}); rings face-on to n_alpha when <cos^2(n, n_alpha)> -> 1 (in-plane "
        f"ring polarisability then along n_beta and n_gamma); {RING_DEF}; {common}",
        {"value": [F(s) + f"['ring_order']['mean_cos2_normal']['{k}']" for k in AX]})
    row(s, f"CT_NS_cos2_to_n_alpha_n_beta_n_gamma_1064nm_{prot}",
        trip([ro["mean_cos2_CT"][k] for k in AX], 4), "-/-/-", ilot, isrc,
        f"<cos^2> of the angle between each cation's CT axis u and n_alpha, n_beta, n_gamma (sum = 1: "
        f"{sum(ro['mean_cos2_CT'].values()):.6f}); {CT_DEF}; {common}",
        {"value": [F(s) + f"['ring_order']['mean_cos2_CT']['{k}']" for k in AX]})
    og = GE(s)["oriented_gas"]
    a = og["angle_CT_vs_CipsoN_CipsoS_deg"]
    if max(a) - min(a) > 1e-9:
        stop(f"{s}: check angle not single-valued")
    row(s, "angle_CT_NS_vs_CipsoN_CipsoS_axis_optgeom", fmt(a[0], 2), "deg", geo_lot(s), f"{DESC_SRC}; {geo_src(s)}",
        f"D-9 definition check: angle between u = N(ammonium) -> S and the ring para axis C(ipso-N) -> C(ipso-S) = "
        f"{a[0]:.4f} deg (all cations symmetry-equivalent); other geometries "
        f"{across(s, lambda x: x['oriented_gas']['angle_CT_vs_CipsoN_CipsoS_deg'][0], 2)} deg; the two axis "
        f"definitions give the same descriptors to this angle; {frame(s)}; {DER}; {GEN}",
        {"value": F(s) + "['oriented_gas']['angle_CT_vs_CipsoN_CipsoS_deg'][0]"})

# ================================================================ E. packing
for s in SALTS:
    g, o = GE(s, "xray_Hnorm"), GE(s)        # VERIFY.md m1: the value of the '_xray_cell' row from the X-ray cell itself
    vals = {gg: GE(s, gg)["cation_number_density_nm3"] for gg in geoms(s)}
    if max(vals.values()) - min(vals.values()) > 1e-5:          # X-ray cell; the cells agree to < 1e-5 A
        stop(f"{s}: cell differs between geometries")
    if fmt(g["cation_number_density_nm3"], 4) != fmt(o["cation_number_density_nm3"], 4) or g["fragments"] != o["fragments"]:
        stop(f"{s}: N_cat of the X-ray cell and of the QE cell differ at row precision")
    row(s, "cation_number_density_xray_cell", fmt(g["cation_number_density_nm3"], 4), "nm^-3",
        f"cation count / cell volume of the X-ray cell (COD {EXPC[s]['cod_id']}; every geometry here keeps the X-ray "
        f"cell: fixed-cell relaxations); post-processing only, no new compute",
        f"{DESC_SRC}; {geo_src(s, 'xray_Hnorm')}",
        f"N_cat = {g['fragments']['cation']} cations / V_cell {g['V_cell_A3']:.3f} A^3 (X-ray cell, as written in the "
        f"calculation cell) = {g['cation_number_density_nm3']:.6f} nm^-3; V per cation {g['V_per_cation_A3']:.2f} A^3; "
        f"density {g['density_g_cm3']:.4f} g cm^-3 ({g['natoms']} atoms of the calculation cell); the QE-printed cell of "
        f"the geometry of record ({geo_src(s)}) gives V_cell {o['V_cell_A3']:.3f} A^3 and N_cat "
        f"{o['cation_number_density_nm3']:.6f} nm^-3 (QE output precision; the same row value); packing coefficient C_k "
        f"of the geometry of record {o['packing_C_k_info']['C_k']:.3f} (17 Nov grid method, Bondi radii; information "
        f"only, not a row); {frame(s)}; {DER}; {GEN}",
        {"value": F(s, "xray_Hnorm") + "['cation_number_density_nm3']"})

# ================================================================ F. H-bonds (strict criterion of record; Bondi sensitivity)
def si_bonds(s, g, crit):
    k = "strict_DA3.2_HA2.5_120" if crit == "strict" else "bondi_sum_120"
    return [r for r in SIROWS if r["system"] == s and r["geometry"] == g and r[k] == "Y"]


def hb_common(s):
    return (f"bonds per cation = all bonds of the cell / {GE(s)['fragments']['cation']} cations; {frame(s)} (distances "
            f"and angles are frame-free); CIF labels and symmetry codes of the structure paper "
            f"({EXPC[s]['structure_reference'].split(';')[0]}, COD {EXPC[s]['cod_id']}); per-bond list (symmetry-unique "
            f"bonds, both criteria, {len(geoms(s))} geometries of this salt): {SI_SRC}; {DER}; {GEN}")


for s in SALTS:
    h = GE(s)["hbonds"]["strict"]
    hb = GE(s)["hbonds"]["bondi"]
    for x in (h, hb):
        if abs(x["per_cation"] - round(x["per_cation"])) > 1e-12 or abs(x["bifurcated_H_per_cation"] -
                                                                       round(x["bifurcated_H_per_cation"])) > 1e-12:
            stop(f"{s}: non-integer count per cation")
    ub = si_bonds(s, "optgeom", "strict")
    if abs(sum(float(r["per_cation"]) for r in ub) - h["per_cation"]) > 1e-9:
        stop(f"{s}: SI table does not sum to the per-cation count")
    others = {gg: GE(s, gg)["hbonds"]["strict"]["per_cation"] for gg in geoms(s)}
    if len(set(others.values())) != 1:
        stop(f"{s}: strict count differs between geometries (rewrite the note)")
    grp = ", ".join(f"{k} {v:g}" for k, v in sorted(h["per_cation_by_group"].items()))
    cls = ", ".join(f"{k} {v['per_cation']:g} per cation (mean D...A {v['mean_d_DA']:.3f} A)"
                    for k, v in sorted(h["per_class"].items()))
    lst = "; ".join(f"{r['D']}-{r['H']}...{r['A']} {r['A_symmetry_code_CIF']} ({r['donor_group']} -> {r['acceptor_group']}, "
                    f"H...A {r['d_HA_A']}, D...A {r['d_DA_A']} A, {r['angle_DHA_deg']} deg)" for r in ub)
    common = hb_common(s)
    old = (f"; not the same quantity as L{XRDHB[s]} hbonds_DA_within_0.05A_PBE+D3(BJ) (an X-ray agreement count of "
           f"compare_to_xrd.py over a union list, H...A < 2.6 A)")
    row(s, "hbonds_per_cation_DA3.2_HA2.5_120deg_optgeom", f"{round(h['per_cation'])}", "-", f"{geo_lot(s)}; {HB_DEF}",
        f"{DESC_SRC}; {SI_SRC}; {geo_src(s)}",
        f"{HB_DEF}; {h['n_total']} bonds per cell; by donor -> acceptor group per cation: {grp}; by class: {cls}; mean "
        f"H...A {h['d_HA_mean']:.3f} A, mean D...A {h['d_DA_mean']:.3f} A; fraction of N-H hydrogens H-bonded "
        f"{h['NH_H_bonded_fraction']:.2f}; symmetry-unique bonds: {lst}; the same count in every geometry ("
        + ", ".join(f"{GLAB[gg]} {others[gg]:g}" for gg in geoms(s))
        + f"); Bondi-criterion count in row hbonds_per_cation_Bondi_vdW_120deg_optgeom{old}; {common}",
        {"value": F(s) + "['hbonds']['strict']['per_cation']"})
    pa = h["per_anion"]
    row(s, "hbonds_per_anion_accepted_donated_distinct_donor_ions_DA3.2_HA2.5_120deg_optgeom",
        f"{pa['accepted']}/{pa['donated']}/{pa['distinct_donor_ions']}", "-/-/-", f"{geo_lot(s)}; {HB_DEF}",
        f"{DESC_SRC}; {SI_SRC}; {geo_src(s)}",
        f"per {h['anion']} anion: H-bonds accepted / H-bonds donated / distinct donor ions (ion copies, lattice "
        f"translates counted separately: the anion's bridging number); equal for every anion of the cell (asserted); "
        f"distinct acceptor ions of the donated bonds {pa['distinct_acceptor_ions']}; {h['n_anions']} anions per cell; "
        f"{HB_DEF}; {common}",
        {"value": [F(s) + f"['hbonds']['strict']['per_anion']['{k}']" for k in ("accepted", "donated", "distinct_donor_ions")]})
    hcount = {}
    for r in ub:
        hcount[r["H"]] = hcount.get(r["H"], 0) + 1
    bifH = sorted(k for k, v in hcount.items() if v > 1)
    if len(bifH) != round(h["bifurcated_H_per_cation"]):
        stop(f"{s}: bifurcated H from the SI table {bifH} vs JSON")
    row(s, "bifurcated_H_per_cation_DA3.2_HA2.5_120deg_optgeom", f"{round(h['bifurcated_H_per_cation'])}", "-",
        f"{geo_lot(s)}; {HB_DEF}", f"{DESC_SRC}; {SI_SRC}; {geo_src(s)}",
        f"H atoms per cation with more than one acceptor under the criterion"
        + (f" ({', '.join(bifH)}: " + "; ".join(f"{r['H']}...{r['A']} {r['A_symmetry_code_CIF']} H...A {r['d_HA_A']} A, "
                                               f"{r['angle_DHA_deg']} deg" for r in ub if r["H"] in bifH) + ")"
           if bifH else "")
        + f"; under the Bondi criterion {hb['bifurcated_H_per_cation']:g}; {HB_DEF}; {common}",
        {"value": F(s) + "['hbonds']['strict']['bifurcated_H_per_cation']"})
    nd = h["network_dimensionality"]
    dims = [nd[k]["dimensionality"] for k in ("all", "cation-anion", "cation-cation", "anion-anion")]
    ndb = hb["network_dimensionality"]
    dimsb = [ndb[k]["dimensionality"] for k in ("all", "cation-anion", "cation-cation", "anion-anion")]
    row(s, "hbond_network_dim_all_catan_catcat_anan_DA3.2_HA2.5_120deg_optgeom", "/".join(str(x) for x in dims),
        "-/-/-/-", f"{geo_lot(s)}; {HB_DEF}", f"{DESC_SRC}; {SI_SRC}; {geo_src(s)}",
        f"{DIM_DEF}; for all bonds / cation-anion bonds only / cation-cation bonds only / anion-anion bonds only (bonds "
        f"per cell {nd['all']['n_bonds']}/{nd['cation-anion']['n_bonds']}/{nd['cation-cation']['n_bonds']}/"
        f"{nd['anion-anion']['n_bonds']}); Bondi criterion {'/'.join(str(x) for x in dimsb)}; {HB_DEF}; {common}",
        {"value": [F(s) + f"['hbonds']['strict']['network_dimensionality']['{k}']['dimensionality']"
                   for k in ("all", "cation-anion", "cation-cation", "anion-anion")]})
    extra_b = [r for r in si_bonds(s, "optgeom", "bondi") if r["strict_DA3.2_HA2.5_120"] == "N"]
    reg = SY[s]["regression_vs_17Nov"]
    row(s, "hbonds_per_cation_Bondi_vdW_120deg_optgeom", f"{round(hb['per_cation'])}", "-", f"{geo_lot(s)}; {BONDI_DEF}",
        f"{DESC_SRC}; {SI_SRC}; {geo_src(s)}",
        f"sensitivity of row hbonds_per_cation_DA3.2_HA2.5_120deg_optgeom to the criterion: {BONDI_DEF}; {hb['n_total']} "
        f"bonds per cell; bonds added to the strict list: "
        + ("; ".join(f"{r['D']}-{r['H']}...{r['A']} {r['A_symmetry_code_CIF']} ({r['donor_group']} -> {r['acceptor_group']}, "
                     f"H...A {r['d_HA_A']}, D...A {r['d_DA_A']} A, {r['angle_DHA_deg']} deg)" for r in extra_b)
           if extra_b else "none")
        + f"; per anion accepted/donated/distinct donors {hb['per_anion']['accepted']}/{hb['per_anion']['donated']}/"
        f"{hb['per_anion']['distinct_donor_ions']}; other geometries "
        + ", ".join(f"{GLAB[gg]} {GE(s, gg)['hbonds']['bondi']['per_cation']:g}" for gg in geoms(s))
        + f"; the 17 Nov file had {reg['bondi_n_total_17Nov']} bonds per cell under this criterion"
        + (" (it counted the central Cl of ClO4- as an acceptor: two artefact contacts per cell, defect 1 of D-9)"
           if reg["bondi_n_total_17Nov"] != reg["bondi_n_total_S2"] else " (unchanged)")
        + f"; {common}",
        {"value": F(s) + "['hbonds']['bondi']['per_cation']"})

# published N/O-H...A lists (identity match; no list in the SA_NO3 CIF)
for s in ["SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4"]:
    common = hb_common(s)
    pm = GE(s)["hbonds"]["strict"]["published_match"]
    cif = f"structures/raw/{EXPC[s]['cod_id']}.cif"
    un = [b for b in pm["bonds"] if not b["matched"]]
    mo = pm["model_only"]
    det = []
    for b in un:
        mc = b["model_contact"]
        det.append(f"published {b['D']}-{b['H']}...{b['A']} {b['code']} (H...A {b['published_d_HA']:.2f}, D...A "
                   f"{b['published_d_DA']:.3f} A, {b['published_angle']:g} deg) is not an H-bond of the model under the "
                   f"criterion: model H...A {mc['d_HA']:.3f}, D...A {mc['d_DA']:.3f} A, angle {mc['angle']:.1f} deg")
    for e in mo:
        det.append(f"model-only bond {e['D']}-{e['H']}...{e['A']} {e['A_symcode']} (H...A {e['d_HA']:.3f}, D...A "
                   f"{e['d_DA']:.3f} A, {e['angle']:.1f} deg; not in the published list)")
    xr = GE(s, "xray_Hnorm")["hbonds"]
    xtxt = (f"in the H-normalised X-ray geometry: strict {xr['strict']['published_match']['n_matched']}/"
            f"{xr['strict']['published_match']['n_published']}, Bondi {xr['bondi']['published_match']['n_matched']}/"
            f"{xr['bondi']['published_match']['n_published']}")
    for b in un:
        x = [c for c in xr["strict"]["published_match"]["bonds"] if (c["D"], c["H"], c["A"], c["code"]) ==
             (b["D"], b["H"], b["A"], b["code"])][0]["model_contact"]
        xtxt += (f" (the {b['H']}...{b['A']} contact there: H...A {x['d_HA']:.3f}, D...A {x['d_DA']:.3f} A, "
                 f"{x['angle']:.1f} deg)")
    cnt = (f"the count per cation agrees ({round(GE(s)['hbonds']['strict']['per_cation'])} model, {pm['n_published']} "
           f"published)" if round(GE(s)["hbonds"]["strict"]["per_cation"]) == pm["n_published"] else
           f"the count per cation differs ({round(GE(s)['hbonds']['strict']['per_cation'])} model, {pm['n_published']} "
           f"published)")
    row(s, "hbonds_published_identity_matched_DA3.2_HA2.5_120deg_optgeom", f"{pm['n_matched']}/{pm['n_published']}", "-",
        f"{geo_lot(s)}; {HB_DEF}; compared bond by bond with the published N/O-H...A list (_geom_hbond loop of the "
        f"structure paper's CIF, COD {EXPC[s]['cod_id']})",
        f"{DESC_SRC}; {SI_SRC}; {geo_src(s)}; {cif} (md5 {cite(cif)}; COD {EXPC[s]['cod_id']})",
        f"published N/O-H...A bonds (per formula cation, asymmetric unit) found among the model's H-bonds: matched when "
        f"the H and A labels agree and the model acceptor lies within 0.8 A of the published acceptor position (CIF "
        f"operator and translation applied to the asymmetric-unit atoms); {cnt}; "
        + ("every published bond is matched" if not det else "; ".join(det))
        + f"; {xtxt}; the inventory report {A7} (md5 {cite(A7)}) compared counts only ("
        + {"SA_H2PO4": "7 = 7", "SA_ClO4": "6 = 6", "SA_Cl": "5 = 5", "SA_SO4": "5 of 6"}[s]
        + "); published distances use the CIF's riding H (N-H about 0.86-0.89 A), the model's are DFT N-H (about 1.03 A); "
        f"structure paper: {EXPC[s]['structure_reference'].split(';')[0]}; {common}",
        {"value": [F(s) + "['hbonds']['strict']['published_match']['n_matched']",
                   F(s) + "['hbonds']['strict']['published_match']['n_published']"]})

# ================================================================ G. sheet polar order (centrosymmetric salts)
def half_sheet_separation(s):
    """VERIFY.md m2: distance along c between the two half-sheets of one SA_SO4 sheet (non-H centroids), from the JSON;
    asserted equal to the smallest cyclic gap between the distinct full-precision centroid heights"""
    sh = GE(s)["sheets"]
    c = sum(x * x for x in GE(s)["lattice_A"][2]) ** 0.5
    hs = sorted({round(h, 6) for h in sh["sorted_height_A"]})
    gaps = [b - a for a, b in zip(hs, hs[1:])] + [hs[0] + c - hs[-1]]
    if abs(min(gaps) - sh["max_gap_inside_sheet_A"]) > 1e-5 or sh["max_gap_inside_sheet_A"] > sh["gap_threshold_A"]:
        stop(f"{s}: half-sheet separation")
    return sh["max_gap_inside_sheet_A"]


for s in CENTRIC:
    sh = GE(s)["sheets"]
    rng = f"any gap threshold from {sh['max_gap_inside_sheet_A']:.2f} to {sh['min_gap_between_sheets_A']:.2f} A gives the same sheets"
    sdef = (f"sheet = cations whose centroid (non-H atoms) heights along c differ by gaps <= {sh['gap_threshold_A']} A "
            f"(heights sorted cyclically, split at every larger gap); {rng}; sheet polar order = |<u>| over the cations "
            f"of one sheet (the same in every sheet, asserted); u = N(ammonium) -> S")
    if s == "SA_SO4":
        if sh["sheet_polar_order"] > 1e-12:
            stop("SA_SO4 sheet order")
        v = "0"
        tail = (f"exactly 0 by symmetry (each sheet of {sh['cations_per_sheet'][0]} cations contains inversion centres; "
                f"computed {sh['sheet_polar_order']:.1e}): the sheet is two half-sheets at heights "
                f"{half_sheet_separation(s):.2f} A apart along c (non-H centroids) with opposite u.c, whose N...S spans along c overlap by {sh['half_sheet_NS_span_overlap_along_c_A'][0]:.2f} "
                f"A (interdigitated antiparallel cations, not separate layers); the half-sheet order "
                f"{sh['half_sheet_polar_order'][0]:.4f} is row half_sheet_polar_order_CT_NS_optgeom; the inventory "
                f"diagnostic ({A7} md5 {cite(A7)}, section 8) binned the cations in slabs of c/4 and so reported 0.972, "
                f"the half-sheet value")
    else:
        v = fmt(sh["sheet_polar_order"], 4)
        tail = (f"|<u>| = {sh['sheet_polar_order']:.6f}; the sheets alternate in sign along c (u.c per sheet "
                f"{trip(sh['sheet_mean_u_dot_c'], 4)}), so the crystal is built of polar cation sheets stacked "
                f"antiparallel; spacings {trip(sh['sheet_spacings_A'], 3)} A alternate (the S ends of neighbouring sheets "
                f"face each other across the shorter gap, the N(ammonium) ends across the longer one; N and S heights along "
                f"c in the JSON); the inventory "
                f"diagnostic ({A7} md5 {cite(A7)}, section 8) gave the same 0.816 with slabs of c/4")
    row(s, "sheet_polar_order_CT_NS_optgeom", v, "-", f"{geo_lot(s)}; {sdef}", f"{DESC_SRC}; {geo_src(s)}",
        f"layer polar order added by D-9 for the centrosymmetric salts; {sdef}; {sh['n_sheets']} sheets per cell of "
        f"{sh['cations_per_sheet'][0]} cations, a-b area per cation of a sheet {sh['ab_area_per_cation_in_sheet_A2'][0]:.2f} "
        f"A^2; {tail}; other geometries {across(s, lambda x: x['sheets']['sheet_polar_order'], 4)}; {frame(s)}; "
        f"{DER}; {GEN}",
        {"value": F(s) + "['sheets']['sheet_polar_order']"})
sh = GE("SA_SO4")["sheets"]
if max(sh["half_sheet_polar_order"]) - min(sh["half_sheet_polar_order"]) > 1e-9:
    stop("SA_SO4 half-sheet orders differ")
row("SA_SO4", "half_sheet_polar_order_CT_NS_optgeom", fmt(sh["half_sheet_polar_order"][0], 4), "-",
    f"{geo_lot('SA_SO4')}; half-sheet = cations of equal centroid height along c (within 0.01 A)",
    f"{DESC_SRC}; {geo_src('SA_SO4')}",
    f"|<u>| over the {sh['half_sheet_sizes'][0]} cations of equal centroid height (heights "
    f"{trip(sh['half_sheet_heights_A'], 2)} A along c = {GE('SA_SO4')['lattice_A'][2][2]:.3f} A) = "
    f"{sh['half_sheet_polar_order'][0]:.6f}; NOT a separate layer: two half-sheets {half_sheet_separation('SA_SO4'):.2f} A "
    f"apart (non-H centroids) with opposite u.c form "
    f"one sheet (row sheet_polar_order_CT_NS_optgeom, 0 by symmetry), and their N...S spans along c overlap by "
    f"{sh['half_sheet_NS_span_overlap_along_c_A'][0]:.2f} A (interdigitated antiparallel cations); the gap between "
    f"sheets is {sh['min_gap_between_sheets_A']:.2f} A; the inventory diagnostic's 'layer polar order 0.972' (slabs of c/4) "
    f"is this quantity; other geometries {across('SA_SO4', lambda x: x['sheets']['half_sheet_polar_order'][0], 4)}; "
    f"which of the two the text calls the layer polar order is an owner question (README); {frame('SA_SO4')}; {DER}; {GEN}",
    {"value": F("SA_SO4") + "['sheets']['half_sheet_polar_order'][0]"})

# ================================================================ H. geometry sensitivity (X-ray, optB88): theta_p and S_ring
SUF = {"xray_Hnorm": "xray", "optB88": "optB88geom"}
for s in SALTS:
    for g in ("xray_Hnorm", "optB88"):
        if g not in SY[s]["geometries"]:
            continue
        x, o = GE(s, g), GE(s)
        mp, mo = x["atom_mapping"], o["atom_mapping"]
        # VERIFY.md F2: both mappings are to the H-normalised X-ray structure (same index), not to the geometry of record
        if mo["reference"] != "xray_Hnorm (same index)" or not mo["same_atom_order"] or (
                g == "optB88" and (mp["reference"] != "xray_Hnorm (same index)" or not mp["same_atom_order"])):
            stop(f"{s} {g}: atom mapping reference")
        mtxt = (f"same atom order as the H-normalised X-ray structure and the geometry of record; nearest-atom mapping to "
                f"the H-normalised X-ray structure: this optB88-vdW geometry lies within {mp['max_distance_A']:.3f} A of it "
                f"(heavy atoms {mp['max_distance_heavy_A']:.3f} A), the geometry of record within {mo['max_distance_A']:.3f} "
                f"A (heavy atoms {mo['max_distance_heavy_A']:.3f} A)" if g == "optB88" else
                "same atom order as every input; the optics geometry lies within "
                f"{mo['max_distance_A']:.3f} A of it (heavy atoms {mo['max_distance_heavy_A']:.3f} A)")
        hb = x["hbonds"]["strict"]["per_cation"]
        if PGT[s] != "mmm":
            row(s, f"theta_CT_NS_to_polar_axis_{SUF[g]}", fmt(x["oriented_gas"]["theta_p_deg"], 2), "deg", geo_lot(s, g),
                f"{DESC_SRC}; {geo_src(s, g)}",
                f"geometry sensitivity of row theta_CT_NS_to_polar_axis_optgeom ({o['oriented_gas']['theta_p_deg']:.2f} deg): "
                f"theta_p = {x['oriented_gas']['theta_p_deg']:.4f} deg here, change "
                f"{x['oriented_gas']['theta_p_deg'] - o['oriented_gas']['theta_p_deg']:+.2f} deg; in this geometry Phi "
                f"{x['oriented_gas']['Phi']:.4f} (record {o['oriented_gas']['Phi']:.4f}), <cos theta> "
                f"{x['oriented_gas']['mean_cos']:.4f}, H-bonds per cation (strict) {hb:g}; {polar_def(s)} (recomputed in "
                f"this geometry); {mtxt}; {CT_DEF}; {frame(s)}; {DER}; {GEN}",
                {"value": F(s, g) + "['oriented_gas']['theta_p_deg']"})
        row(s, f"ring_normal_order_S_ring_{SUF[g]}", fmt(x["ring_order"]["S_ring"], 4), "-", geo_lot(s, g),
            f"{DESC_SRC}; {geo_src(s, g)}",
            f"geometry sensitivity of row ring_normal_order_S_ring_optgeom ({o['ring_order']['S_ring']:.4f}): S_ring = "
            f"{x['ring_order']['S_ring']:.6f} here, change {x['ring_order']['S_ring'] - o['ring_order']['S_ring']:+.4f}; "
            f"in this geometry <cos^2(ring normal, n_alpha)> {x['ring_order']['mean_cos2_normal']['n_alpha']:.4f} (record "
            f"{o['ring_order']['mean_cos2_normal']['n_alpha']:.4f}; same indicatrix L{LIN[s][0]}), H-bonds per cation "
            f"(strict) {hb:g}"
            + (f", sheet polar order {x['sheets']['sheet_polar_order']:.4f}" if PGT[s] == "mmm" else "")
            + f"; {RING_DEF}; {mtxt}; {frame(s)}; {DER}; {GEN}",
            {"value": F(s, g) + "['ring_order']['S_ring']"})


# ---------------------------------------------------------------- write / check / commit
def build(commit):
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\r\n")
    w.writerow(HEADER)
    for r in ROWS:
        w.writerow([r["system"], r["quantity"], r["value"], r["unit"], r["lot"], r["source"], DATE, commit, r["note"]])
    return buf.getvalue()


MAP = {"generated": DATE, "n_rows": len(ROWS), "cited_files": dict(sorted(CITED.items())),
       "summary_csv_state_of_record": {"lines": N_OF_RECORD, "md5_of_those_lines": SUM_MD5},
       "rows": [{"system": r["system"], "quantity": r["quantity"], "value": r["value"], "unit": r["unit"],
                 "struct_descriptors_s2_json_fields": r["fields"]} for r in ROWS]}
MAPTXT = json.dumps(MAP, indent=1, sort_keys=True) + "\n"
CAND, MAPF = os.path.join(A.outdir, "candidate_rows.csv"), os.path.join(A.outdir, "candidate_rows_map.json")


def strip_commit(text):
    rows = list(csv.reader(io.StringIO(text)))
    for r in rows[1:]:
        r[7] = ""
    return rows


if A.check:
    old = open(CAND, newline="").read()
    old_rows = list(csv.reader(io.StringIO(old)))
    commits = {r[7] for r in old_rows[1:]}
    if len(commits) != 1:
        stop(f"git_commit not uniform: {commits}")
    if build(commits.pop()) != old:
        stop("--check: candidate_rows.csv differs from the regeneration")
    if open(MAPF).read() != MAPTXT:
        stop("--check: candidate_rows_map.json differs")
    for r in ROWS:
        if (r["system"], r["quantity"]) in LATER:
            later = LATER[(r["system"], r["quantity"])]
            if later[:7] + later[8:] != [r["system"], r["quantity"], r["value"], r["unit"], r["lot"], r["source"],
                                         DATE, r["note"]]:
                stop(f"summary.csv holds a different appended row {r['quantity']}")
    print(f"CHECK OK: {len(ROWS)} rows reproduced byte for byte (git_commit field aside); map reproduced")
elif A.commit:
    H = A.commit
    if subprocess.run(["git", "-C", ROOT, "cat-file", "-e", H + "^{commit}"]).returncode:
        stop(f"unknown commit {H}")
    for rel, m in sorted(CITED.items()):
        blob = subprocess.run(["git", "-C", ROOT, "show", f"{H}:{rel}"], capture_output=True)
        if blob.returncode:
            stop(f"{rel} is not in commit {H}")
        got = md5_bytes(summary_prefix(blob.stdout)) if rel == "results/summary.csv" else md5_bytes(blob.stdout)
        if got != m:
            stop(f"{rel} in commit {H} has md5 {got}, cited {m}")
    for rel in (D + "candidate_rows.csv", D + "candidate_rows_map.json"):
        blob = subprocess.run(["git", "-C", ROOT, "show", f"{H}:{rel}"], capture_output=True)
        if blob.returncode:
            stop(f"{rel} is not in commit {H}")
    if strip_commit(build(PENDING)) != strip_commit(open(CAND, newline="").read()):
        stop("candidate_rows.csv differs from the regeneration")
    head = subprocess.run(["git", "-C", ROOT, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    with open(CAND, "w", newline="") as fh:
        fh.write(build(H))
    print(f"STAMPED git_commit = {H} in {CAND}: {len(CITED)} cited files verified in {H} (HEAD {head}"
          f"{'' if head.startswith(H) or H.startswith(head) else ' -- NOTE: not HEAD'})")
else:
    with open(CAND, "w", newline="") as fh:
        fh.write(build(PENDING))
    with open(MAPF, "w") as fh:
        fh.write(MAPTXT)
    print(f"wrote {CAND} ({len(ROWS)} rows, md5 {md5_bytes(build(PENDING).encode())}) and {MAPF}")
