#!/usr/bin/env python3
"""struct_descriptors_s2.py -- S2 structural descriptors of the five 4-sulfamoylanilinium salts (HANDOVER Stage 4).

S2 version (2 Dec 2026) of analysis/quality_2026-11-17/struct_descriptors.py (md5 c56b3c7d, 17 Nov, lane 1d; that file
is kept unchanged as the 17 Nov record). Post-processing of archived geometries and optic JSONs only: no new compute.

Fixes of the 17 Nov defects (reports/s2_20261202/S2_DEFAULTS.md D-9; reports/s2_20261202/inventory/A7_descriptor_inputs.md):
  (1) Cl acceptors: only Cl- (the chloride anion of SA_Cl) is a Cl acceptor; the central Cl of ClO4- is not.
  (2) SA_ClO4 is compared with the A8 2024-band d tensor of record (summary.csv L323 source
      results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json, md5 ae795c50), never with the superseded
      production_ar1083 1012-band file (md5 5a7d2991).
  (3) SA_Cl and SA_SO4 are referred to the V4 indicatrix axes of their production rows (L349 source md5 e85efcea,
      L544 source md5 c6a6cf81); SA_Cl in the CIF's Pbnb setting (a 7.4608, b 7.7278, c 31.694 A; never "Pccn").
  (4) H-bond criterion of record: D...A <= 3.2 A, H...A <= 2.5 A, angle D-H...A >= 120 deg; donors N-H and O-H;
      acceptors O (all), the sulfonamide N, and Cl- only. The 17 Nov Bondi-sum criterion (H...A < r_vdW(H) + r_vdW(A),
      Bondi 1964: O 2.72, N 2.75, Cl 2.95 A; angle >= 120 deg) is kept as a sensitivity, with the corrected acceptor set.

Geometry of record ("optgeom"): the final frame ("Begin/End final coordinates") of results/stage1/<ID>/relax_fixedcell.out
  (QE PBE+D3(BJ) fixed-cell relax at the X-ray cell). Its fractional coordinates are asserted identical (<= 1e-6 A) to the
  gs.abi of the optics chain of record (and of systems/<ID>/03_abinit_optics/gs.abi), its cell equal to theirs (<= 1e-4 A;
  QE prints the cell to 6 decimals in alat units); Cartesian positions use the gs.abi cell. Sensitivity geometries:
  "xray_Hnorm" = systems/<ID>/00_structure/<ID>_Hnorm_cell.xyz (X-ray structure, H normalised: C-H 1.083, N-H 1.009,
  O-H 0.983 A; calculation cell with the frame preserved, same atom order as every input; checked equal to <ID>_Hnorm.cif,
  whose cell parameters alone would let a reader re-orient SA_NO3's primitive cell); "optB88" = final frame of results/stage1/<ID>/relax_optb88.out (QE optB88-vdW fixed-cell relax at the
  X-ray cell), converged only for SA_NO3, SA_ClO4 and SA_Cl.
Frame (systems/<ID>/system_info.json "frame"): x || a, y || b, z = x cross y (SA_Cl and SA_SO4: z || c).

Molecules: periodic covalent connectivity (Cordero 2008 radii + 0.40 A), unwrapped across cells; fragments checked
against the formulas. Per cation:
  CT axis u = unit(S - N(ammonium)); N(ammonium) = the N with three H; check axis C(ipso-N) -> C(ipso-S) and the angle
  between the two; ring normal n = SVD normal of the six ring C (sign arbitrary); centroid of the non-H atoms.
Polar reference p (rule of D-9): point group 2 (SA_ClO4, P2_1): p = b, with the sign that makes <u>.p > 0;
  point group m (SA_NO3 Cc, SA_H2PO4 Pc; mirror perpendicular to b): p = <u>/|<u>| (in the a-c mirror plane by symmetry),
  with its angle to the vector part of the Kleinman-symmetrised DFT d tensor (Re d at 1064 nm, row of record) as a check;
  mmm (SA_Cl Pbnb, SA_SO4 Pbcn): no polar axis (<u> = 0 and F = 0 by symmetry; asserted).
Order parameters to p: theta_p = angle(u, p) per cation (Z' = 1: one value); <cos theta>, <cos^3 theta>,
  <cos theta sin^2 theta>.
Zyss-Oudar (Phys. Rev. A 26, 2028 (1982)) oriented-gas geometric tensor of 1D CT units: F_IJK = <u_I u_J u_K> over the
  cations of the cell; its vector part v_I = F_IJJ = <u_I>; powder (projection) factor Phi = sqrt(7 <F_par^2>) with
  <F_par^2> the orientational average of (e.F:ee)^2 (the 17 Nov definition; Phi = 1 for parallel CT axes, 0 for a
  centrosymmetric arrangement). Evaluated in closed form, <F_par^2> = (2|F|^2 + 3|v|^2)/35, so Phi = sqrt((2|F|^2 + 3|v|^2)/5);
  the 17 Nov numerical average (scripts/optics_tools.py powder(), 40,000 Fibonacci directions) is kept as a check.
  Dipolar (l = 1) / octupolar split of a fully symmetric rank-3 tensor: P1_ijk = (d_ij v_k + d_ik v_j + d_jk v_i)/5.
DFT comparison (polar salts): Frobenius cosine of F with Re d and with its Kleinman-symmetrised K(d); dipolar fraction
  |P1(K(d))|^2/|K(d)|^2; cosines of the dipolar and octupolar parts; angle between <u> and the vector part K(d)_IJJ
  (also the raw d_IJJ). The overall sign of d relative to u = N -> S is not fixed by this comparison (sign of the cation
  beta along N -> S and of the optic convention): read |cos| for shapes.
Indicatrix: principal axes X (n_alpha), Y (n_beta), Z (n_gamma) of the IPA eps at 1064 nm in the optic JSON of record
  (columns of principal_axes_columns); ring-normal order tensor Q = <(3 n n - 1)/2>: S_ring = largest eigenvalue, the
  director = its eigenvector (the "mean ring normal"); director axis angles (0-90 deg) and <cos^2> of ring normals and of
  CT axes with X, Y, Z. The 1064 -> 532 nm rotation of the axes is recorded.
Layer (sheet) polar order (SA_Cl, SA_SO4): cations grouped into sheets normal to c by the height of their centroid
  (non-H atoms) along c, sorted cyclically and split at every gap > SHEET_GAP_A (2.0 A; the largest gap inside a sheet
  and the smallest gap between sheets are recorded, so the range of thresholds giving the same sheets is explicit);
  sheet polar order = |<u>| over the cations of one sheet (equal in every sheet; asserted); the sign sequence of <u>.c,
  the sheet spacings and the a-b area per cation of a sheet are recorded. For information also the "half-sheet" order:
  |<u>| over cations of equal centroid height (<= 0.01 A).
H-bonds (both criteria): per cell, per cation (all N-H...A and O-H...A bonds of the cell / number of cations), by
  donor -> acceptor group, bifurcated H (an H with > 1 acceptor), per anion (accepted / donated / distinct donor ion
  copies), mean D...A by class, network dimensionality = rank of the cycle translations of the periodic molecular graph
  (all bonds; cation-anion only; cation-cation only; anion-anion only); symmetry-unique bonds with CIF labels of the
  structure paper (raw CIF atom_site loop and symmetry operators) and a CIF-style symmetry code; identity match to the
  published _geom_hbond N/O-H...A lists (raw CIFs; none in the SA_NO3 CIF).
Packing: V_cell, V per cation, cation number density, density, Kitaigorodskii C_k (17 Nov grid method; information only).

usage (piserver, python = ~/.venvs/sulfa/bin/python; --root = a mirror of the repository holding the input files):
  python -I struct_descriptors_s2.py --root MIRROR --outdir OUT
writes OUT/struct_descriptors_s2.json, .txt, hbonds_SI.csv (symmetry-unique H-bonds, all geometries, both criteria) and
cations_s2.csv; stops on any failed assertion.
"""
import argparse
import csv
import hashlib
import io
import itertools
import json
import math
import os
import platform
import re
import sys
import time
from collections import Counter, deque

import numpy as np

T0 = time.time()
ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True)
ap.add_argument("--outdir", required=True)
A = ap.parse_args()
ROOT = os.path.abspath(A.root)
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import optic_analysis as oa  # noqa: E402  (read_abinit_structure, point_group)
from optics_tools import powder  # noqa: E402

SALTS = ["SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4"]
PG = {"SA_NO3": "m", "SA_H2PO4": "m", "SA_ClO4": "2", "SA_Cl": "mmm", "SA_SO4": "mmm"}
# expected md5 prefixes: A7 report sections 2, 3, 4.1 and 9; summary.csv source fields of the rows of record
RELAX = {"SA_NO3": "2ce0cff2", "SA_H2PO4": "1e45efc9", "SA_ClO4": "d88d65da", "SA_Cl": "ba8fe6ad", "SA_SO4": "9533fb95"}
OPTB88 = {"SA_NO3": "9eefe38a", "SA_ClO4": "bcad4039", "SA_Cl": "d3acad9e"}
CHAIN_GS = {"SA_NO3": ("systems/SA_NO3/03_abinit_optics/gs.abi", "99af1775"),
            "SA_H2PO4": ("systems/SA_H2PO4/03_abinit_optics/gs.abi", "77f05e7e"),
            "SA_ClO4": ("stage_a/nb22/SA_ClO4/03_abinit_optics/gs.abi", "d996f280"),
            "SA_Cl": ("stage_v4/nb6/SA_Cl/03_abinit_optics/gs.abi", "1a455a19"),
            "SA_SO4": ("stage_v4/nb6/SA_SO4/03_abinit_optics/gs.abi", "5c918425")}
SYS_GS = {"SA_NO3": "99af1775", "SA_H2PO4": "77f05e7e", "SA_ClO4": "646bcff3", "SA_Cl": "5d38950f", "SA_SO4": "e610c0ab"}
OPTIC = {"SA_NO3": ("results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json", "81730d4e", "production_ar1083",
                    {"linear": 183, "shg": 180}),
         "SA_H2PO4": ("results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json", "0c13fb5e", "production_ar1083",
                      {"linear": 172, "shg": 169}),
         "SA_ClO4": ("results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json", "ae795c50", "a8_ar1083",
                     {"linear": 326, "shg": 323}),
         "SA_Cl": ("results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_analysis.json", "e85efcea", "v4_ar1083",
                   {"linear": 349}),
         "SA_SO4": ("results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_analysis.json", "c6a6cf81", "v4_ar1083",
                    {"linear": 544})}
SUPERSEDED_CLO4 = "results/stage3/SA_ClO4/production_ar1083/optic_hse_analysis.json"   # 1012 bands, md5 5a7d2991
COD = {"SA_NO3": ("1577091", "76c50416"), "SA_H2PO4": ("2239894", "7b85a519"), "SA_ClO4": ("2238404", "04190d7c"),
       "SA_Cl": ("2226098", "58eb262f"), "SA_SO4": ("2237608", "3c6813ad")}
HNORM = {"SA_NO3": "079d91f9", "SA_H2PO4": "76ffa42e", "SA_ClO4": "4c1bf365", "SA_Cl": "a3d084ef", "SA_SO4": "8e3bbbba"}
HNORM_XYZ = {"SA_NO3": "88f84b94", "SA_H2PO4": "82475c93", "SA_ClO4": "35086169", "SA_Cl": "05bd79d2", "SA_SO4": "22c58007"}
OLD17 = ("analysis/quality_2026-11-17/struct_descriptors.json", "f3e19b97")
HELPERS = {"scripts/optic_analysis.py": "f0726aba", "scripts/optics_tools.py": "1196a3fe"}
# published N/O-H...A counts per asymmetric unit (A7 section 3; the raw CIFs' _geom_hbond loops, C-H...A excluded)
PUBLISHED_NOH = {"SA_H2PO4": 7, "SA_ClO4": 6, "SA_Cl": 5, "SA_SO4": 6}

SYM = {1: "H", 6: "C", 7: "N", 8: "O", 15: "P", 16: "S", 17: "Cl", 19: "K"}
ZNUM = {v: k for k, v in SYM.items()}
MASS = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "P": 30.974, "S": 32.06, "Cl": 35.45, "K": 39.098}
RCOV = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "P": 1.07, "S": 1.05, "Cl": 1.02, "K": 2.03}   # Cordero 2008
RVDW = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "P": 1.80, "S": 1.80, "Cl": 1.75, "K": 2.75}   # Bondi 1964
BOND_TOL = 0.40
HB_ANGLE = 120.0
HB_DA_MAX, HB_HA_MAX = 3.2, 2.5          # criterion of record (D-9)
SHEET_GAP_A = 2.0                         # A: a gap in cation centroid height along c above this separates sheets
BOHR = 0.529177210903
NA = 6.02214076e23
CRITERIA = ("strict", "bondi")


def stop(msg):
    sys.exit(f"[struct_descriptors_s2] STOP: {msg}")


def md5(rel):
    with open(os.path.join(ROOT, rel), "rb") as f:
        return hashlib.md5(f.read()).hexdigest()


def need(rel, prefix):
    m = md5(rel)
    if not m.startswith(prefix):
        stop(f"{rel}: md5 {m}, expected {prefix}")
    return m


INPUTS = {}


def inp(rel, prefix, role):
    INPUTS[rel] = dict(md5=need(rel, prefix), role=role)
    return os.path.join(ROOT, rel)


def unit(v):
    return v / np.linalg.norm(v)


def ang(a, b):
    return math.degrees(math.acos(max(-1.0, min(1.0, float(unit(a) @ unit(b))))))


def axis_ang(a, b):
    t = ang(a, b)
    return min(t, 180.0 - t)


# ------------------------------------------------------------------------------------------------ geometry readers
def read_qe_final(rel):
    """fixed-cell QE relax: alat = celldm(1), crystal axes (first block) and the single 'Begin/End final coordinates'
    block"""
    txt = open(os.path.join(ROOT, rel)).read()
    if txt.count("Begin final coordinates") != 1 or txt.count("End final coordinates") != 1:
        stop(f"{rel}: not exactly one final-coordinates block")
    if not re.search(r"bfgs converged in\s+\d+ scf cycles and\s+\d+ bfgs steps", txt):
        stop(f"{rel}: no 'bfgs converged' line")
    alat = float(re.search(r"celldm\(1\)=\s*([0-9.]+)", txt).group(1)) * BOHR       # 6 decimals (bohr)
    m = re.search(r"crystal axes: \(cart\. coord\. in units of alat\)\s*\n"
                  r"\s*a\(1\) = \(\s*(\S+)\s+(\S+)\s+(\S+)\s*\)\s*\n\s*a\(2\) = \(\s*(\S+)\s+(\S+)\s+(\S+)\s*\)\s*\n"
                  r"\s*a\(3\) = \(\s*(\S+)\s+(\S+)\s+(\S+)\s*\)", txt)
    lat = np.array([float(x) for x in m.groups()]).reshape(3, 3) * alat
    blk = txt.split("Begin final coordinates")[1].split("End final coordinates")[0]
    if "CELL_PARAMETERS" in blk:
        stop(f"{rel}: CELL_PARAMETERS in the final block (not a fixed-cell relax)")
    if "ATOMIC_POSITIONS (crystal)" not in blk:
        stop(f"{rel}: final positions not crystal")
    el, fr = [], []
    for line in blk.split("ATOMIC_POSITIONS (crystal)")[1].splitlines():
        t = line.split()
        if len(t) >= 4:
            el.append(re.match(r"[A-Z][a-z]?", t[0]).group(0))
            fr.append([float(x) for x in t[1:4]])
    nat = int(re.search(r"number of atoms/cell\s+=\s+(\d+)", txt).group(1))
    if len(el) != nat:
        stop(f"{rel}: {len(el)} final positions, {nat} atoms")
    return lat, np.array(fr), el


def read_gs(rel):
    lat, xred, num, u = oa.read_abinit_structure(os.path.join(ROOT, rel))
    lat = np.array(lat, float) * (BOHR if u.startswith("bohr") else 1.0)
    return lat, np.array(xred, float), [SYM[z] for z in num]


def cif_tokens(text):
    toks = []                         # (string, quoted?)
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith(";"):
            buf = [line[1:]]
            i += 1
            while i < len(lines) and not lines[i].startswith(";"):
                buf.append(lines[i])
                i += 1
            toks.append(("\n".join(buf), True))
            i += 1
            continue
        j = 0
        while j < len(line):
            c = line[j]
            if c.isspace():
                j += 1
                continue
            if c == "#":
                break
            if c in "'\"":
                k = j + 1
                while k < len(line) and not (line[k] == c and (k + 1 == len(line) or line[k + 1].isspace())):
                    k += 1
                toks.append((line[j + 1:k], True))
                j = k + 1
            else:
                k = j
                while k < len(line) and not line[k].isspace():
                    k += 1
                toks.append((line[j:k], False))
                j = k
        i += 1
    return toks


def read_cif(path):
    """-> (items {tag: value}, loops [ {tag: [values]} ]) of the first data block"""
    toks = cif_tokens(open(path).read())
    items, loops = {}, []
    i, n = 0, len(toks)
    while i < n:
        t, q = toks[i]
        tl = t.lower()
        if not q and tl.startswith("data_"):
            i += 1
        elif not q and tl == "loop_":
            tags = []
            i += 1
            while i < n and not toks[i][1] and toks[i][0].startswith("_"):
                tags.append(toks[i][0].lower())
                i += 1
            vals = []
            while i < n and not (not toks[i][1] and (toks[i][0].startswith("_") or toks[i][0].lower() in ("loop_",)
                                                    or toks[i][0].lower().startswith("data_"))):
                vals.append(toks[i][0])
                i += 1
            if len(vals) % len(tags):
                stop(f"{path}: loop {tags[0]} has {len(vals)} values for {len(tags)} tags")
            loops.append({tg: vals[k::len(tags)] for k, tg in enumerate(tags)})
        elif not q and t.startswith("_"):
            items[tl] = toks[i + 1][0]
            i += 2
        else:
            i += 1
    return items, loops


def cnum(s):
    return float(re.sub(r"\(\d+\)$", "", s))


def loop_with(loops, tag):
    hit = [lp for lp in loops if tag in lp]
    if len(hit) != 1:
        stop(f"loop with {tag}: {len(hit)} found")
    return hit[0]


def cell_lattice(a, b, c, al, be, ga):
    """lattice rows in the project frame: x || a, y in the a-b plane, z = x cross y"""
    al, be, ga = (math.radians(x) for x in (al, be, ga))
    va = [a, 0.0, 0.0]
    vb = [b * math.cos(ga), b * math.sin(ga), 0.0]
    cx = c * math.cos(be)
    cy = c * (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga)
    vc = [cx, cy, math.sqrt(c * c - cx * cx - cy * cy)]
    return np.array([va, vb, vc])


def cif_cell(items):
    return cell_lattice(*[cnum(items[f"_cell_length_{k}"]) for k in "abc"],
                        *[cnum(items[f"_cell_angle_{k}"]) for k in ("alpha", "beta", "gamma")])


def element_of(label, typ=None):
    s = typ if typ not in (None, ".", "?") else label
    return re.match(r"[A-Z][a-z]?", s).group(0)


def read_hnorm_cif(rel):
    """H-normalised calculation cell as CIF: cell parameters and fractional coordinates (a CIF keeps no frame)"""
    items, loops = read_cif(os.path.join(ROOT, rel))
    lp = loop_with(loops, "_atom_site_fract_x")
    par = [cnum(items[f"_cell_length_{k}"]) for k in "abc"] + [cnum(items[f"_cell_angle_{k}"])
                                                               for k in ("alpha", "beta", "gamma")]
    el = [element_of(lb, ty) for lb, ty in zip(lp["_atom_site_label"], lp["_atom_site_type_symbol"])]
    fr = np.array([[cnum(lp[f"_atom_site_fract_{k}"][i]) for k in "xyz"] for i in range(len(el))])
    return par, fr, el


def read_extxyz(rel):
    """H-normalised calculation cell, extxyz with the frame preserved (Lattice rows, Cartesian positions in A)"""
    lines = open(os.path.join(ROOT, rel)).read().splitlines()
    nat = int(lines[0])
    lat = np.array([float(x) for x in re.search(r'Lattice="([^"]+)"', lines[1]).group(1).split()]).reshape(3, 3)
    if "Properties=species:S:1:pos:R:3" not in lines[1]:
        stop(f"{rel}: unexpected extxyz properties")
    el = [ln.split()[0] for ln in lines[2:2 + nat]]
    cart = np.array([[float(x) for x in ln.split()[1:4]] for ln in lines[2:2 + nat]])
    return lat, cart @ np.linalg.inv(lat), el


def cellpar(lat):
    ln = [float(np.linalg.norm(v)) for v in lat]
    return ln + [ang(lat[1], lat[2]), ang(lat[0], lat[2]), ang(lat[0], lat[1])]


def parse_op(s):
    R, t = np.zeros((3, 3)), np.zeros(3)
    for row, expr in enumerate(s.replace(" ", "").lower().split(",")):
        for m in re.finditer(r"([+-]?)([^+-]+)", expr):
            sg = -1.0 if m.group(1) == "-" else 1.0
            term = m.group(2)
            if term in ("x", "y", "z"):
                R[row, "xyz".index(term)] = sg
            elif "/" in term:
                p, q = term.split("/")
                t[row] += sg * float(p) / float(q)
            else:
                t[row] += sg * float(term)
    if abs(abs(np.linalg.det(R)) - 1) > 1e-9:
        stop(f"symmetry operator {s}")
    return R, t


def parse_symcode(code):
    if code in (".", "?"):
        return 1, np.zeros(3, int)
    m = re.fullmatch(r"(\d+)(?:_(\d)(\d)(\d))?", code)
    if not m:
        stop(f"symmetry code {code}")
    k = int(m.group(1))
    T = np.array([int(m.group(i)) - 5 for i in (2, 3, 4)], int) if m.group(2) else np.zeros(3, int)
    return k, T


def read_raw_cif(s):
    cod, pre = COD[s]
    rel = f"structures/raw/{cod}.cif"
    items, loops = read_cif(inp(rel, pre, f"structure paper CIF (COD {cod}): atom labels, symmetry operators, "
                                          "published _geom_hbond list"))
    lp = loop_with(loops, "_atom_site_fract_x")
    labels = lp["_atom_site_label"]
    typ = lp.get("_atom_site_type_symbol", [None] * len(labels))
    occ = lp.get("_atom_site_occupancy", ["1"] * len(labels))
    dis = lp.get("_atom_site_disorder_group", ["."] * len(labels))
    if any(abs(cnum(o) - 1) > 1e-9 for o in occ if o not in (".", "?")) or any(d not in (".", "?") for d in dis):
        stop(f"{rel}: partial occupancy or disorder")
    asym = {lb: dict(el=element_of(lb, ty), f=np.array([cnum(lp[f"_atom_site_fract_{k}"][i]) for k in "xyz"]))
            for i, (lb, ty) in enumerate(zip(labels, typ))}
    opl = [lp2 for lp2 in loops if "_space_group_symop_operation_xyz" in lp2 or "_symmetry_equiv_pos_as_xyz" in lp2]
    if len(opl) != 1:
        stop(f"{rel}: symmetry operator loop")
    ops = [parse_op(x) for x in opl[0].get("_space_group_symop_operation_xyz", opl[0].get("_symmetry_equiv_pos_as_xyz"))]
    hb = [lp2 for lp2 in loops if "_geom_hbond_atom_site_label_d" in lp2]
    pub = []
    if hb:
        h = hb[0]
        for i in range(len(h["_geom_hbond_atom_site_label_d"])):
            D, H, Acc = (h[f"_geom_hbond_atom_site_label_{k}"][i] for k in ("d", "h", "a"))
            if asym[D]["el"] not in ("N", "O"):
                continue                               # C-H...A contacts are not counted
            k, T = parse_symcode(h["_geom_hbond_site_symmetry_a"][i])
            pub.append(dict(D=D, H=H, A=Acc, code=h["_geom_hbond_site_symmetry_a"][i], op=k, T=T.tolist(),
                            d_DH=cnum(h["_geom_hbond_distance_dh"][i]), d_HA=cnum(h["_geom_hbond_distance_ha"][i]),
                            d_DA=cnum(h["_geom_hbond_distance_da"][i]), angle=cnum(h["_geom_hbond_angle_dha"][i])))
    return dict(rel=rel, lat=cif_cell(items), asym=asym, ops=ops, published=pub)


def min_image(df):
    return df - np.round(df)


def label_hnorm(raw, cart, el):
    """each H-normalised atom (Cartesian, project frame) -> (CIF label, operator index (1-based), integer translation,
    distance); the raw CIF cell built in the same frame (x || a, y in the a-b plane)"""
    lat = raw["lat"]
    frc = cart @ np.linalg.inv(lat)
    out = []
    for j in range(len(el)):
        best = None
        for lb, a in raw["asym"].items():
            if a["el"] != el[j]:
                continue
            for k, (R, t) in enumerate(raw["ops"], 1):
                f = R @ a["f"] + t
                n = np.round(frc[j] - f)
                d = float(np.linalg.norm((frc[j] - f - n) @ lat))
                if best is None or d < best[3] - 1e-9:
                    best = (lb, k, n.astype(int), d)
        lim = 0.35 if el[j] == "H" else 0.05
        if best is None or best[3] > lim:
            stop(f"{raw['rel']}: H-normalised atom {j} ({el[j]}) has no CIF image within {lim} A ({best})")
        out.append(best)
    return out


def map_to_ref(lat, fr, el, rlat, rfr, rel_):
    """each atom -> nearest atom of the same element in the reference structure (same Cartesian frame); returns
    (index, distance, margin to the second-nearest)"""
    cart = fr @ lat
    rinv = np.linalg.inv(rlat)
    out = []
    for i in range(len(el)):
        f = cart[i] @ rinv
        cand = [j for j in range(len(rel_)) if rel_[j] == el[i]]
        d = [float(np.linalg.norm(min_image(rfr[j] - f) @ rlat)) for j in cand]
        o = np.argsort(d)
        out.append((cand[o[0]], d[o[0]], (d[o[1]] - d[o[0]]) if len(d) > 1 else 99.0))
    return out


# ------------------------------------------------------------------------------------------------ 17 Nov functions
def neighbours(lat, xred, el, cutoff_fn, rmax, nimg=2):
    """list of (i, j, image t (3,), distance) with d < cutoff_fn(i, j), j at r_j + L^T t"""
    cart = xred @ lat
    imgs = np.array(list(itertools.product(range(-nimg, nimg + 1), repeat=3)))
    shifts = imgs @ lat
    out = []
    for i in range(len(el)):
        d = cart[None, :, :] + shifts[:, None, :] - cart[i][None, None, :]
        r = np.linalg.norm(d, axis=2)
        ii, jj = np.nonzero(r < rmax)
        for k, j in zip(ii, jj):
            if j == i and not imgs[k].any():
                continue
            c = cutoff_fn(i, j)
            if c is not None and r[k, j] < c:
                out.append((i, int(j), imgs[k], float(r[k, j])))
    return out


def molecules(lat, xred, el):
    def cut(i, j):
        if "K" in (el[i], el[j]) or (el[i] == "H" and el[j] == "H"):
            return None
        return RCOV[el[i]] + RCOV[el[j]] + BOND_TOL
    bonds = neighbours(lat, xred, el, cut, 2.6)
    adj = {i: [] for i in range(len(el))}
    for i, j, t, d in bonds:
        adj[i].append((j, t))
    img, mol_of, mols = {}, {}, []
    for s0 in range(len(el)):
        if s0 in img:
            continue
        img[s0] = np.zeros(3, int)
        q = deque([s0])
        members = [s0]
        mol_of[s0] = len(mols)
        while q:
            i = q.popleft()
            for j, t in adj[i]:
                n = img[i] + t
                if j not in img:
                    img[j] = n
                    mol_of[j] = len(mols)
                    members.append(j)
                    q.append(j)
                elif (img[j] != n).any():
                    stop(f"atom {j} bonded to its own periodic image: polymeric covalent network")
        mols.append(sorted(members))
    cart = xred @ lat
    pos = {i: cart[i] + img[i] @ lat for i in img}
    return mols, mol_of, img, pos, adj


def classify(m, el):
    c = Counter(el[i] for i in m)
    f = "".join(f"{k}{c[k] if c[k] > 1 else ''}" for k in sorted(c))
    table = {"C6H9N2O2S": "cation", "NO3": "NO3-", "H2O4P": "H2PO4-", "ClO4": "ClO4-", "Cl": "Cl-", "O4S": "SO4 2-"}
    return table.get(f, f"unknown {f}"), f


def cation_geometry(m, el, pos, adj):
    hcount = {i: sum(1 for j, _ in adj[i] if el[j] == "H") for i in m}
    S = [i for i in m if el[i] == "S"][0]
    n_amm = [i for i in m if el[i] == "N" and hcount[i] == 3]
    n_amide = [i for i in m if el[i] == "N" and any(j == S for j, _ in adj[i])]
    if len(n_amm) != 1 or len(n_amide) != 1:
        stop(f"cation atoms not identified (NH3+ {n_amm}, SO2NH2 N {n_amide})")
    N1 = n_amm[0]
    ring = [i for i in m if el[i] == "C"]
    if len(ring) != 6:
        stop("cation ring")
    c_n = [j for j, _ in adj[N1] if el[j] == "C"][0]
    c_s = [j for j, _ in adj[S] if el[j] == "C"][0]
    P = np.array([pos[i] for i in ring])
    _, _, vt = np.linalg.svd(P - P.mean(0))
    normal = vt[2]
    u = unit(pos[S] - pos[N1])
    u2 = unit(pos[c_s] - pos[c_n])
    heavy = np.array([pos[i] for i in m if el[i] != "H"])
    return dict(N_amm=N1, N_amide=n_amide[0], S=S, ring=ring, C_ipsoN=c_n, C_ipsoS=c_s, u=u, u_ring_axis=u2,
                angle_u_ringaxis_deg=ang(u, u2), normal=normal,
                ring_max_dev_A=float(np.abs((P - P.mean(0)) @ normal).max()), centroid=heavy.mean(0),
                d_NS_A=float(np.linalg.norm(pos[S] - pos[N1])))


def tensorF(us):
    F = np.zeros((3, 3, 3))
    for u in us:
        F += np.einsum("i,j,k->ijk", u, u, u)
    return F / len(us)


def kleinman_sym(T):
    return sum(np.transpose(T, p) for p in itertools.permutations(range(3))) / 6.0


def l1_l3(T):
    """fully symmetric rank-3 T -> (dipolar l=1 part, octupolar l=3 part): P1_ijk = (d_ij v_k + d_ik v_j + d_jk v_i)/5,
    v_i = T_ijj (a single 1D unit u u u has |P1|^2/|T|^2 = 3/5)"""
    v = np.einsum("ijj->i", T)
    I = np.eye(3)
    P1 = (np.einsum("ij,k->ijk", I, v) + np.einsum("ik,j->ijk", I, v) + np.einsum("jk,i->ijk", I, v)) / 5.0
    return P1, T - P1


def d_tensor(J):
    r = J["results"][0]
    d, di = np.zeros((3, 3, 3)), np.zeros((3, 3, 3))
    for k, v in r["chi2"]["at"]["1064"]["d_pm_V"].items():
        i = int(k[1]) - 1
        j, l = {1: (0, 0), 2: (1, 1), 3: (2, 2), 4: (1, 2), 5: (0, 2), 6: (0, 1)}[int(k[2])]
        d[i, j, l] = d[i, l, j] = v[0]
        di[i, j, l] = di[i, l, j] = v[1]
    return d, di


def hbonds(lat, xred, el, mol_of, img, acceptors, crit):
    """acceptors: set of atom indices allowed as acceptors (all O, Cl-, sulfonamide N); crit 'strict' or 'bondi'"""
    def cut(i, j):
        if el[i] != "H" or j not in acceptors:
            return None
        return HB_HA_MAX + 1e-9 if crit == "strict" else RVDW["H"] + RVDW[el[j]]
    cands = neighbours(lat, xred, el, cut, 3.2)
    cart = xred @ lat
    donors = {}
    for i, j, t, d in neighbours(lat, xred, el, lambda a, b: 1.3 if el[a] == "H" and el[b] in ("N", "O", "C") else None,
                                 1.4):
        if i not in donors or d < donors[i][2]:
            donors[i] = (j, t, d)
    out = []
    for h, a, t, dha in cands:
        dn = donors.get(h)
        if dn is None or el[dn[0]] not in ("N", "O"):
            continue
        D, tD, dDH = dn
        if D == a and (tD == t).all():
            continue
        rH = cart[h]
        rD = cart[D] + tD @ lat
        rA = cart[a] + t @ lat
        dDA = float(np.linalg.norm(rA - rD))
        theta = ang(rD - rH, rA - rH)
        if theta < HB_ANGLE:
            continue
        if crit == "strict" and not (dha <= HB_HA_MAX and dDA <= HB_DA_MAX):
            continue
        T = t - img[a] + img[h]
        out.append(dict(H=h, D=D, A=a, tA=t.tolist(), tD=tD.tolist(), d_DH=float(dDH), d_HA=dha, d_DA=dDA, angle=theta,
                        mol_D=mol_of[h], mol_A=mol_of[a], T=T.tolist()))
    return out


def dimensionality(nmol, edges):
    """edges: (m1, m2, T) meaning copy of m2 at translation T is bonded to m1 at 0; rank of cycle translations"""
    adj = {m: [] for m in range(nmol)}
    for a, b, T in edges:
        T = np.array(T, int)
        adj[a].append((b, T))
        adj[b].append((a, -T))
    pos, vecs = {}, []
    for s0 in range(nmol):
        if s0 in pos:
            continue
        pos[s0] = np.zeros(3, int)
        q = deque([s0])
        while q:
            i = q.popleft()
            for j, T in adj[i]:
                n = pos[i] + T
                if j not in pos:
                    pos[j] = n
                    q.append(j)
                else:
                    v = n - pos[j]
                    if v.any():
                        vecs.append(v)
    return int(np.linalg.matrix_rank(np.array(vecs))) if vecs else 0


def packing(lat, xred, el, spacing=0.15):
    from scipy.spatial import cKDTree
    n = [max(8, int(math.ceil(np.linalg.norm(lat[k]) / spacing))) for k in range(3)]
    g = np.stack(np.meshgrid(*[(np.arange(n[k]) + 0.5) / n[k] for k in range(3)], indexing="ij"), -1).reshape(-1, 3)
    pts = g @ lat
    occ = np.zeros(len(pts), bool)
    imgs = np.array(list(itertools.product((-1, 0, 1), repeat=3)))
    cart = xred @ lat
    for e in sorted(set(el)):
        idx = [i for i, x in enumerate(el) if x == e]
        atoms = (cart[idx][None, :, :] + (imgs @ lat)[:, None, :]).reshape(-1, 3)
        tree = cKDTree(atoms)
        for c0 in range(0, len(pts), 200000):
            d, _ = tree.query(pts[c0:c0 + 200000], k=1, distance_upper_bound=RVDW[e])
            occ[c0:c0 + 200000] |= np.isfinite(d)
    return dict(C_k=float(occ.mean()), grid=n)


# ------------------------------------------------------------------------------------------------ analysis of one geometry
def analyse(s, gname, lat, xred, el, axes_, raw, labels, conv_lat):
    xred = np.array(xred) % 1.0
    num = [ZNUM[e] for e in el]
    pg = sg = None
    for sp in (1e-3, 1e-2, 5e-2):
        pg, sg, _ = oa.point_group(lat, xred, num, sp)
        if pg == PG[s]:
            break
    if pg != PG[s]:
        stop(f"{s} {gname}: point group {pg}, expected {PG[s]}")
    mols, mol_of, img, pos, adj = molecules(lat, xred, el)
    kinds = [classify(m, el)[0] for m in mols]
    cnt = Counter(kinds)
    if any(k.startswith("unknown") for k in cnt) or set(cnt) - {"cation", "NO3-", "H2PO4-", "ClO4-", "Cl-", "SO4 2-"}:
        stop(f"{s} {gname}: fragments {cnt}")
    ncat = cnt["cation"]
    anion = [k for k in cnt if k != "cation"][0]
    V = abs(np.linalg.det(lat))
    mass = sum(MASS[e] for e in el)
    rec = dict(geometry=gname, point_group=pg, space_group_spglib=sg, fragments=dict(cnt), natoms=len(el), V_cell_A3=V,
               density_g_cm3=mass / NA / (V * 1e-24), V_per_cation_A3=V / ncat,
               cation_number_density_nm3=ncat / (V * 1e-3), lattice_A=lat.tolist())
    cats = []
    for mi, m in enumerate(mols):
        if kinds[mi] == "cation":
            g = cation_geometry(m, el, pos, adj)
            g["mol"] = mi
            g["pos_N_amm"], g["pos_S"] = pos[g["N_amm"]], pos[g["S"]]
            cats.append(g)
    us = np.array([c["u"] for c in cats])
    mu = us.mean(0)
    F = tensorF(us)
    Fn = float(np.linalg.norm(F))
    v = np.einsum("ijj->i", F)
    if float(np.abs(v - mu).max()) > 1e-12:
        stop("vector part of F != <u>")
    phi_exact = math.sqrt((2 * Fn ** 2 + 3 * float(v @ v)) / 5.0)
    powF, _ = powder(F)
    og = dict(mean_CT_vector=mu.tolist(), mean_CT_vector_norm=float(np.linalg.norm(mu)), F_norm=Fn,
              Phi=phi_exact, Phi_17Nov_quadrature=math.sqrt(7.0 * powF), F_par2_exact=(2 * Fn ** 2 + 3 * float(v @ v)) / 35.0,
              F_par2_quadrature=powF,
              angle_CT_vs_CipsoN_CipsoS_deg=[c["angle_u_ringaxis_deg"] for c in cats],
              d_NS_A=[c["d_NS_A"] for c in cats])
    a_hat, b_hat, c_hat = (unit(v) for v in conv_lat)       # conventional axes (the calculation cell of SA_NO3 is primitive)
    if np.abs(b_hat - np.array([0.0, 1.0, 0.0])).max() > 1e-9 or np.abs(a_hat - np.array([1.0, 0.0, 0.0])).max() > 1e-9:
        stop(f"{s}: frame is not x || a, y || b")
    n_ac = np.array([0.0, 0.0, 1.0])                           # normal of a and b = z
    if pg == "mmm":
        if og["mean_CT_vector_norm"] > 1e-6 or Fn > 1e-6:
            stop(f"{s} {gname}: centrosymmetric but |<u>| {og['mean_CT_vector_norm']}, |F| {Fn}")
        og.update(polar_reference=None, note="F = 0 and <u> = 0 by symmetry (centrosymmetric point group mmm)")
    else:
        if pg == "2":
            p = b_hat * (1.0 if mu @ b_hat > 0 else -1.0)
            if abs(mu @ a_hat) > 1e-6 or abs(mu @ n_ac) > 1e-6:
                stop(f"{s} {gname}: <u> not along b")
            ref = "p = b (2-fold axis), sign with <u>.p > 0"
        else:
            p = unit(mu)
            if abs(mu @ b_hat) > 1e-6:
                stop(f"{s} {gname}: <u> not in the a-c mirror plane")
            ref = "p = <u>/|<u>| (in the a-c mirror plane by symmetry)"
        cosv = us @ p
        th = np.degrees(np.arccos(np.clip(cosv, -1, 1)))
        if th.max() - th.min() > 1e-6:
            stop(f"{s} {gname}: theta_p differs between cations {th}")
        F1, F3 = l1_l3(F)
        og.update(polar_reference=ref, p=p.tolist(),
                  p_azimuth_ac_from_a_deg=math.degrees(math.atan2(p[2], p[0])) if pg == "m" else None,
                  p_angle_to_c_deg=ang(p, c_hat),
                  theta_p_deg=float(th.mean()), theta_p_spread_deg=float(th.max() - th.min()),
                  mean_cos=float(cosv.mean()), mean_cos3=float((cosv ** 3).mean()),
                  mean_cos_sin2=float((cosv * (1 - cosv ** 2)).mean()),
                  dipolar_fraction_F=float(np.sum(F1 ** 2) / Fn ** 2),
                  CT_azimuth_about_b_ac_from_a_deg=[math.degrees(math.atan2(u[2], u[0])) for u in us] if pg == "2" else None,
                  angle_ring_director_to_p_deg=None)
    # ring order and the indicatrix of record
    nrm = np.array([c["normal"] for c in cats])
    Q = sum(1.5 * np.outer(n, n) - 0.5 * np.eye(3) for n in nrm) / len(nrm)
    w, vv = np.linalg.eigh(Q)
    director = vv[:, -1]
    ro = dict(S_ring=float(w[-1]), Q_eigenvalues=w.tolist(), director=director.tolist(),
              director_axis_angles_deg={k: axis_ang(director, a) for k, a in axes_.items()},
              mean_cos2_normal={k: float(np.mean([(n @ a) ** 2 for n in nrm])) for k, a in axes_.items()},
              mean_cos2_CT={k: float(np.mean([(u @ a) ** 2 for u in us])) for k, a in axes_.items()},
              ring_max_out_of_plane_A=max(c["ring_max_dev_A"] for c in cats))
    if pg != "mmm":
        og["angle_ring_director_to_p_deg"] = axis_ang(director, np.array(og["p"]))
        og["p_axis_angles_to_indicatrix_deg"] = {k: axis_ang(np.array(og["p"]), a) for k, a in axes_.items()}
    rec["oriented_gas"] = og
    rec["ring_order"] = ro
    no3 = [m for mi, m in enumerate(mols) if kinds[mi] == "NO3-"]
    if no3:
        ns = []
        for m in no3:
            P = np.array([pos[i] for i in m if el[i] == "O"])
            _, _, vt = np.linalg.svd(P - P.mean(0))
            ns.append(vt[2])
        rec["NO3_normals"] = dict(mean_cos2={k: float(np.mean([(n @ a) ** 2 for n in ns])) for k, a in axes_.items()})
    # sheet polar order (centrosymmetric salts): cation sheets normal to c
    if pg == "mmm":
        cinv = np.linalg.inv(lat)
        clen = float(np.linalg.norm(conv_lat[2]))
        z = np.array([(c["centroid"] @ cinv)[2] % 1.0 for c in cats]) * clen      # height along c, A
        o = np.argsort(z)
        zs = z[o]
        gaps = np.diff(np.r_[zs, zs[0] + clen])
        cuts = [k for k in range(len(zs)) if gaps[k] > SHEET_GAP_A]
        if not cuts:
            stop(f"{s} {gname}: no sheet gaps")
        sheets = [[int(o[(k + 1) % len(zs)]) for k in range(a_, b_)] for a_, b_ in zip(cuts, cuts[1:] + [cuts[0] + len(zs)])]
        # heights unwrapped along each sheet (a sheet may straddle z = 0); the sheet centre is their mean, folded into [0, c)
        zun = {}
        for a_, b_ in zip(cuts, cuts[1:] + [cuts[0] + len(zs)]):
            for k in range(a_, b_):
                zun[int(o[(k + 1) % len(zs)])] = float(zs[(k + 1) % len(zs)] + clen * ((k + 1) // len(zs)))
        centre = [float(np.mean([zun[k] for k in L]) % clen) for L in sheets]
        lu = [np.mean([cats[k]["u"] for k in L], axis=0) for L in sheets]
        lnorm = [float(np.linalg.norm(x)) for x in lu]
        if max(lnorm) - min(lnorm) > 1e-6:
            stop(f"{s} {gname}: sheet polar orders differ {lnorm}")
        inside = [gaps[k] for k in range(len(zs)) if k not in cuts]
        half = {}
        for k in range(len(zs)):
            key = round(float(zs[k]), 2)
            half.setdefault(key, []).append(int(o[k]))
        hnorm = [float(np.linalg.norm(np.mean([cats[k]["u"] for k in L], axis=0))) for L in half.values()]
        area = float(np.linalg.norm(np.cross(conv_lat[0], conv_lat[1])))
        # N(ammonium) and S heights along c of each cation, on the same branch as its centroid height
        ends = [(z[k] + float((c["pos_N_amm"] - c["centroid"]) @ c_hat), z[k] + float((c["pos_S"] - c["centroid"]) @ c_hat))
                for k, c in enumerate(cats)]
        half_list = list(half.values())
        overlap = None
        if len(half_list) == 2 * len(sheets):          # two half-sheets per sheet: overlap of their N...S spans along c
            ov = []
            for L_ in sheets:
                hs = [H for H in half_list if set(H) <= set(L_)]
                if len(hs) != 2:
                    stop(f"{s} {gname}: half-sheets do not pair into sheets")
                spans = []
                for H in hs:
                    zz = [x for k in H for x in ends[k]]
                    zc = centre[sheets.index(L_)]
                    zz = [x - clen * round((x - zc) / clen) for x in zz]
                    spans.append((min(zz), max(zz)))
                ov.append(min(spans[0][1], spans[1][1]) - max(spans[0][0], spans[1][0]))
            overlap = ov
        rec["sheets"] = dict(
            axis="c", gap_threshold_A=SHEET_GAP_A,
            definition=f"cations grouped by the height of the centroid (non-H atoms) along c, sorted cyclically and split "
                       f"at gaps > {SHEET_GAP_A} A",
            n_sheets=len(sheets), cations_per_sheet=[len(L) for L in sheets],
            sheet_centre_height_A=centre, sorted_height_A=zs.tolist(),
            max_gap_inside_sheet_A=float(max(inside)) if inside else 0.0,
            min_gap_between_sheets_A=float(min(gaps[k] for k in cuts)),
            sheet_spacings_A=[float(gaps[k]) for k in cuts],
            sheet_mean_u=[x.tolist() for x in lu], sheet_polar_order=lnorm[0],
            sign_sequence_u_dot_c=[int(np.sign(round(float(x @ c_hat), 12))) for x in lu],
            sheet_mean_u_dot_c=[float(x @ c_hat) for x in lu],
            ab_area_per_cation_in_sheet_A2=[area / len(L) for L in sheets],
            half_sheet_polar_order=hnorm, half_sheet_sizes=[len(L) for L in half.values()],
            half_sheet_heights_A=list(half.keys()),
            N_S_heights_A=[list(e) for e in ends],
            half_sheet_NS_span_overlap_along_c_A=overlap)
    # H-bonds
    acc = ({i for i, e in enumerate(el) if e == "O"} | {c["N_amide"] for c in cats}
           | {i for i, e in enumerate(el) if e == "Cl" and kinds[mol_of[i]] == "Cl-"})
    rec["acceptor_set"] = dict(n_O=sum(1 for i in acc if el[i] == "O"), n_N_amide=len(cats),
                               n_Cl=sum(1 for i in acc if el[i] == "Cl"),
                               n_Cl_excluded=sum(1 for i, e in enumerate(el) if e == "Cl" and i not in acc))
    cat_set = {c["mol"] for c in cats}
    cat_of_mol = {c["mol"]: c for c in cats}

    def group_of_H(h):
        m = mol_of[h]
        if kinds[m] == "cation":
            g = cat_of_mol[m]
            D = next(j for j, _ in adj[h])
            return "NH3+" if D == g["N_amm"] else ("SO2NH2" if D == g["N_amide"] else "cation-other")
        return f"{kinds[m]} OH"

    def group_of_A(a):
        m = mol_of[a]
        if kinds[m] == "cation":
            return "sulfonyl O" if el[a] == "O" else ("sulfonamide N" if a == cat_of_mol[m]["N_amide"] else f"cation {el[a]}")
        return kinds[m]
    cart = xred @ lat
    nH_NH = sum(1 for i, e in enumerate(el) if e == "H" and kinds[mol_of[i]] == "cation" and
                any(el[j] == "N" for j, _ in adj[i]))
    anion_mols = [mi for mi, k in enumerate(kinds) if k != "cation"]
    hb_all = {}
    for crit in CRITERIA:
        hb = hbonds(lat, xred, el, mol_of, img, acc, crit)
        for b in hb:
            b["donor_group"] = group_of_H(b["H"])
            b["acceptor_group"] = group_of_A(b["A"])
            b["class"] = ("cation->anion" if b["mol_D"] in cat_set and b["mol_A"] not in cat_set else
                          "cation->cation" if b["mol_D"] in cat_set else
                          "anion->cation" if b["mol_A"] in cat_set else "anion->anion")
            if b["mol_D"] == b["mol_A"] and not any(b["T"]):
                b["class"] += " (intramolecular)"
            if labels is not None:
                b["label_D"], b["label_H"], b["label_A"] = (labels[b["D"]][0], labels[b["H"]][0], labels[b["A"]][0])
        classes = Counter((b["donor_group"], b["acceptor_group"]) for b in hb)
        donorsH = Counter(b["H"] for b in hb)
        per_an = []
        for m in anion_mols:
            acc_b = [b for b in hb if b["mol_A"] == m]
            don_b = [b for b in hb if b["mol_D"] == m]
            per_an.append((len(acc_b), len(don_b), len({(b["mol_D"], tuple(-np.array(b["T"]))) for b in acc_b}),
                           len({(b["mol_A"], tuple(b["T"])) for b in don_b})))
        if len(set(per_an)) != 1:
            stop(f"{s} {gname} {crit}: anions differ {per_an}")
        dims = {}
        for lab, sel in (("all", lambda b: True),
                         ("cation-anion", lambda b: b["class"] in ("cation->anion", "anion->cation")),
                         ("cation-cation", lambda b: b["class"].startswith("cation->cation")),
                         ("anion-anion", lambda b: b["class"].startswith("anion->anion"))):
            E = [(b["mol_D"], b["mol_A"], b["T"]) for b in hb if sel(b)]
            dims[lab] = dict(n_bonds=len(E), dimensionality=dimensionality(len(mols), E) if E else 0)
        per_class = {}
        for c_ in sorted({b["class"] for b in hb}):
            sel = [b for b in hb if b["class"] == c_]
            per_class[c_] = dict(n=len(sel), per_cation=len(sel) / ncat, mean_d_HA=float(np.mean([b["d_HA"] for b in sel])),
                                 mean_d_DA=float(np.mean([b["d_DA"] for b in sel])))
        hb_all[crit] = dict(
            n_total=len(hb), per_cation=len(hb) / ncat,
            donated_by_cations_per_cation=sum(1 for b in hb if b["mol_D"] in cat_set) / ncat,
            donated_by_anions_per_cation=sum(1 for b in hb if b["mol_D"] not in cat_set) / ncat,
            per_cation_by_group={f"{k[0]} -> {k[1]}": v_ / ncat for k, v_ in sorted(classes.items())},
            NH_donor_H_per_cation=nH_NH / ncat,
            NH_H_bonded_fraction=len({b["H"] for b in hb if b["donor_group"] in ("NH3+", "SO2NH2")}) / nH_NH,
            bifurcated_H_per_cell=sum(1 for h, n in donorsH.items() if n > 1),
            bifurcated_H_per_cation=sum(1 for h, n in donorsH.items() if n > 1) / ncat,
            per_anion=dict(zip(("accepted", "donated", "distinct_donor_ions", "distinct_acceptor_ions"), per_an[0])),
            n_anions=len(anion_mols), anion=anion,
            d_HA_mean=float(np.mean([b["d_HA"] for b in hb])), d_DA_mean=float(np.mean([b["d_DA"] for b in hb])),
            per_class=per_class, network_dimensionality=dims,
            n_intramolecular=sum(1 for b in hb if "intramolecular" in b["class"]),
            bonds=hb)
    rec["hbonds"] = hb_all
    rec["cations"] = [dict(mol=c["mol"], u=c["u"].tolist(), normal=c["normal"].tolist(), centroid=c["centroid"].tolist(),
                           angle_u_ringaxis_deg=c["angle_u_ringaxis_deg"], ring_max_dev_A=c["ring_max_dev_A"],
                           N_amm=c["N_amm"], S=c["S"], C_ipsoN=c["C_ipsoN"], C_ipsoS=c["C_ipsoS"],
                           label_N_amm=labels[c["N_amm"]][0] if labels else None,
                           label_S=labels[c["S"]][0] if labels else None) for c in cats]
    return rec, dict(cart=cart, lat=lat)


def unique_bonds(s, gname, bonds, raw, labels, cart, lat, ncat):
    """symmetry-unique bonds: back-rotate the H -> A vector by the CIF operator that generates the H, group by
    (H label, A label, vector); CIF-style symmetry code of A relative to the asymmetric-unit H of the structure paper"""
    clat = raw["lat"]
    cinv = np.linalg.inv(clat)
    groups = []
    for b in bonds:
        lh, mh, nh, _ = labels[b["H"]]
        la = labels[b["A"]][0]
        rH = cart[b["H"]]
        rA = cart[b["A"]] + np.array(b["tA"]) @ lat
        df = (rA - rH) @ cinv
        R = raw["ops"][mh - 1][0]
        dback = np.linalg.solve(R, df)
        for g in groups:
            if g["H"] == lh and g["A"] == la and np.linalg.norm((g["dback"] - dback) @ clat) < 0.3:
                g["members"].append(b)
                break
        else:
            groups.append(dict(H=lh, A=la, D=labels[b["D"]][0], dback=dback, members=[b]))
    out = []
    for g in groups:
        target = raw["asym"][g["H"]]["f"] + g["dback"]
        best = None
        for k, (R, t) in enumerate(raw["ops"], 1):
            f = R @ raw["asym"][g["A"]]["f"] + t
            T = np.round(target - f)
            r = float(np.linalg.norm((f + T - target) @ clat))
            if best is None or r < best[2] - 1e-6:
                best = (k, T.astype(int), r)
        if best[2] > 0.8:
            stop(f"{s} {gname}: no CIF image for the acceptor of {g['D']}-{g['H']}...{g['A']} ({best})")
        code = f"{best[0]}_{best[1][0] + 5}{best[1][1] + 5}{best[1][2] + 5}"
        m0 = g["members"]
        rng = lambda key: (min(x[key] for x in m0), max(x[key] for x in m0))
        out.append(dict(D=g["D"], H=g["H"], A=g["A"], A_symcode=code, A_symcode_residual_A=best[2],
                        A_target_frac=target.tolist(), dback=g["dback"].tolist(),
                        donor_group=m0[0]["donor_group"], acceptor_group=m0[0]["acceptor_group"], cls=m0[0]["class"],
                        copies_in_cell=len(m0), per_cation=len(m0) / ncat,
                        d_DH=float(np.mean([x["d_DH"] for x in m0])), d_HA=float(np.mean([x["d_HA"] for x in m0])),
                        d_DA=float(np.mean([x["d_DA"] for x in m0])), angle=float(np.mean([x["angle"] for x in m0])),
                        spread_d_HA=rng("d_HA")[1] - rng("d_HA")[0], spread_angle=rng("angle")[1] - rng("angle")[0]))
    return out


def contact_geometry(raw, p, cart, lat, labels):
    """model geometry of a published D-H...A contact (whether or not it passes a criterion): take one H atom of that
    label (generated by CIF operator m), its donor = the nearest atom of label D, and the acceptor = the atom of label A
    nearest to r_D + R_m (f_A - f_D)_published (fractional differences of the structure-paper CIF, its cell)"""
    clat, linv = raw["lat"], np.linalg.inv(lat)
    h = [i for i, l in enumerate(labels) if l[0] == p["H"]][0]
    R = raw["ops"][labels[h][1] - 1][0]

    def nearest(label, r):
        best = None
        for j, l in enumerate(labels):
            if l[0] == label:
                rj = cart[j] - np.round((cart[j] - r) @ linv) @ lat
                d = float(np.linalg.norm(rj - r))
                if best is None or d < best[1]:
                    best = (rj, d)
        return best
    rD, dd = nearest(p["D"], cart[h])
    Rk, tk = raw["ops"][p["op"] - 1]
    dfa = Rk @ raw["asym"][p["A"]]["f"] + tk + np.array(p["T"]) - raw["asym"][p["D"]]["f"]
    rA, da = nearest(p["A"], rD + (R @ dfa) @ clat)
    if dd > 1.3 or da > 0.8:
        stop(f"published contact {p['D']}-{p['H']}...{p['A']} {p['code']} not located ({dd:.3f}, {da:.3f})")
    rH = cart[h]
    return dict(d_DH=dd, d_HA=float(np.linalg.norm(rA - rH)), d_DA=float(np.linalg.norm(rA - rD)),
                angle=ang(rD - rH, rA - rH), acceptor_located_within_A=da)


def match_published(raw, ub, gname, cart, lat, labels):
    """identity match of each published N/O-H...A bond to a symmetry-unique bond (same H and A labels, A within
    0.8 A of the published acceptor position relative to the asymmetric-unit H); the model geometry of every published
    contact is recorded (contact_geometry)"""
    res = []
    for p in raw["published"]:
        R, t = raw["ops"][p["op"] - 1]
        fA = R @ raw["asym"][p["A"]]["f"] + t + np.array(p["T"])
        hit = [u for u in ub if u["H"] == p["H"] and u["A"] == p["A"] and
               np.linalg.norm((np.array(u["A_target_frac"]) - fA) @ raw["lat"]) < 0.8]
        if len(hit) > 1:
            stop(f"{gname}: published bond {p} matched twice")
        cg = contact_geometry(raw, p, cart, lat, labels)
        if hit and (abs(cg["d_HA"] - hit[0]["d_HA"]) > 1e-6 or abs(cg["angle"] - hit[0]["angle"]) > 1e-4):
            stop(f"{gname}: contact geometry of {p['H']}...{p['A']} differs from the matched bond")
        res.append(dict(D=p["D"], H=p["H"], A=p["A"], code=p["code"], published_d_HA=p["d_HA"], published_d_DA=p["d_DA"],
                        published_angle=p["angle"], matched=len(hit) == 1,
                        model_key=[hit[0]["D"], hit[0]["H"], hit[0]["A"], hit[0]["A_symcode"]] if hit else None,
                        model_contact=cg))
    keys = {tuple(r["model_key"]) for r in res if r["matched"]}
    extra = [dict(D=u["D"], H=u["H"], A=u["A"], A_symcode=u["A_symcode"], d_HA=u["d_HA"], d_DA=u["d_DA"], angle=u["angle"],
                  donor_group=u["donor_group"], acceptor_group=u["acceptor_group"])
             for u in ub if (u["D"], u["H"], u["A"], u["A_symcode"]) not in keys]
    return res, extra


# ------------------------------------------------------------------------------------------------ main
for rel, pre in HELPERS.items():
    inp(rel, pre, "imported helper (read_abinit_structure, point_group; powder)")
if OPTIC["SA_ClO4"][0] == SUPERSEDED_CLO4:
    stop("superseded SA_ClO4 tensor")
old = json.load(open(inp(*OLD17, "17 Nov descriptor output, regression comparison only")))
res, geomchk, SI = {}, {}, []
for s in SALTS:
    info = json.load(open(inp(f"systems/{s}/system_info.json", "", "frame definition, conventional cell")))
    # optics geometry of record: relax final frame on the chain gs.abi cell
    rel_relax = f"results/stage1/{s}/relax_fixedcell.out"
    qlat, qfr, qel = read_qe_final(rel_relax)
    inp(rel_relax, RELAX[s], "geometry of record (final frame, PBE+D3(BJ) fixed cell at the X-ray cell)")
    gs_rel, gs_pre = CHAIN_GS[s]
    glat, gfr, gel = read_gs(gs_rel)
    inp(gs_rel, gs_pre, "gs.abi of the optics chain of record (cell of the descriptor geometry)")
    slat, sfr, sel = read_gs(f"systems/{s}/03_abinit_optics/gs.abi")
    inp(f"systems/{s}/03_abinit_optics/gs.abi", SYS_GS[s], "gs.abi read by the 17 Nov script")
    chk = {}
    for nm, (L_, F_, E_) in (("chain_gs", (glat, gfr, gel)), ("systems_gs", (slat, sfr, sel))):
        if E_ != qel:
            stop(f"{s}: species order of {nm} differs from the relax")
        chk[nm] = dict(max_abs_dcell_A=float(np.abs(L_ - qlat).max()),
                       max_abs_dpos_A=float(np.abs(min_image(F_ - qfr) @ glat).max()))
        if chk[nm]["max_abs_dcell_A"] > 1e-4 or chk[nm]["max_abs_dpos_A"] > 1e-6:
            stop(f"{s}: {nm} differs from the relax final frame {chk[nm]}")
    chk["chain_vs_systems_gs_max_abs_dcell_A"] = float(np.abs(glat - slat).max())
    chk["chain_vs_systems_gs_max_abs_dxred"] = float(np.abs(min_image(gfr - sfr)).max())
    geomchk[s] = chk
    conv_lat = np.array(info["frame"]["conventional_lattice_A"])
    # optic JSON of record: indicatrix axes (1064 nm; 532 nm rotation), d tensor
    orel, opre, oprot, orows = OPTIC[s]
    J = json.load(open(inp(orel, opre, f"optic JSON of record (rows {', '.join(f'L{v}' for v in orows.values())})")))
    Lin = J["results"][0]["linear"]["at"]
    cols = np.array(Lin["1064"]["principal_axes_columns"])
    axes_ = {"n_alpha": cols[:, 0], "n_beta": cols[:, 1], "n_gamma": cols[:, 2]}
    if abs(abs(np.linalg.det(cols)) - 1) > 1e-9:
        stop(f"{s}: indicatrix axes not orthonormal")
    c532 = np.array(Lin["532"]["principal_axes_columns"])
    indic = dict(json=orel, rows={k: f"L{v}" for k, v in orows.items()}, protocol=oprot,
                 n_principal_1064=Lin["1064"]["n_principal"], delta_n_1064=Lin["1064"]["delta_n"],
                 axes_1064={k: v.tolist() for k, v in axes_.items()},
                 axis_angle_1064_532_deg={k: axis_ang(axes_[k], c532[:, i]) for i, k in enumerate(axes_)},
                 axes_vs_lattice_deg={k: {ax: axis_ang(v, conv_lat[i]) for i, ax in enumerate("abc")}
                                      for k, v in axes_.items()})
    raw = read_raw_cif(s)
    if np.abs(raw["lat"] - conv_lat).max() > 2e-3:
        stop(f"{s}: structure-paper CIF cell differs from the conventional cell of system_info.json")
    xrel = f"systems/{s}/00_structure/{s}_Hnorm_cell.xyz"
    hlat, hfr, hel = read_extxyz(xrel)
    inp(xrel, HNORM_XYZ[s], "X-ray structure, H-normalised, calculation cell, frame preserved (sensitivity geometry)")
    cpar, cfr, cel = read_hnorm_cif(f"systems/{s}/00_structure/{s}_Hnorm.cif")
    inp(f"systems/{s}/00_structure/{s}_Hnorm.cif", HNORM[s], "the same X-ray structure as CIF (consistency check)")
    calc_lat = np.array(info["frame"]["calc_lattice_A"])
    xchk = dict(xyz_vs_calc_lattice_A=float(np.abs(hlat - calc_lat).max()),
                xyz_vs_chain_gs_lattice_A=float(np.abs(hlat - glat).max()),
                cif_vs_xyz_cellpar=float(np.abs(np.array(cpar) - np.array(cellpar(hlat))).max()),
                cif_vs_xyz_max_dfrac=float(np.abs(min_image(cfr - hfr)).max()), species_order_equal=(cel == hel == qel))
    if (xchk["xyz_vs_calc_lattice_A"] > 1e-6 or xchk["xyz_vs_chain_gs_lattice_A"] > 1e-4 or xchk["cif_vs_xyz_cellpar"] > 1e-5
            or xchk["cif_vs_xyz_max_dfrac"] > 1e-6 or not xchk["species_order_equal"]):
        stop(f"{s}: X-ray H-normalised files inconsistent {xchk}")
    geomchk[s]["xray_Hnorm"] = xchk
    hlabels = label_hnorm(raw, hfr @ hlat, hel)
    geoms = {"optgeom": (glat, qfr, qel), "xray_Hnorm": (hlat, hfr, hel)}
    if s in OPTB88:
        rel_o = f"results/stage1/{s}/relax_optb88.out"
        olat, ofr, oel = read_qe_final(rel_o)
        inp(rel_o, OPTB88[s], "optB88-vdW fixed-cell relax at the X-ray cell (sensitivity geometry)")
        if oel != qel or np.abs(olat - qlat).max() > 1e-4:
            stop(f"{s}: optB88 species or cell differ from the PBE+D3(BJ) relax")
        geoms["optB88"] = (glat, ofr, oel)
    rs = dict(cod=COD[s][0], frame=info["frame"]["definition"], indicatrix_1064=indic, geometries={})
    for gname, (L_, F_, E_) in geoms.items():
        if gname == "xray_Hnorm":
            lab = hlabels
            mapinfo = dict(reference="itself")
        else:
            # same atom order as the H-normalised X-ray cell (every input is generated in that order): check that
            # the nearest same-element X-ray atom of every atom is the atom of the same index, unambiguously
            mp = map_to_ref(L_, F_, E_, hlat, hfr, hel)
            same_order = all(j == i for i, (j, _, _) in enumerate(mp))
            mapinfo = dict(reference="xray_Hnorm (same index)", max_distance_A=max(d for _, d, _ in mp),
                           min_margin_A=min(m for _, _, m in mp), same_atom_order=same_order,
                           max_distance_heavy_A=max(d for (j, d, _), e in zip(mp, E_) if e != "H"))
            if not same_order or mapinfo["max_distance_A"] > 0.6 or mapinfo["min_margin_A"] < 0.5:
                stop(f"{s} {gname}: atom mapping to the X-ray structure ambiguous {mapinfo}")
            lab = hlabels
        rec, cg = analyse(s, gname, L_, F_, E_, axes_, raw, lab, conv_lat)
        rec["atom_mapping"] = mapinfo
        for crit in CRITERIA:
            ub = unique_bonds(s, gname, rec["hbonds"][crit]["bonds"], raw, lab, cg["cart"], cg["lat"],
                              rec["fragments"]["cation"])
            rec["hbonds"][crit]["unique"] = ub
            if raw["published"]:
                mt, extra = match_published(raw, ub, gname, cg["cart"], cg["lat"], lab)
                rec["hbonds"][crit]["published_match"] = dict(n_published=len(mt), n_matched=sum(m["matched"] for m in mt),
                                                              n_model_only_unique=len(extra), bonds=mt, model_only=extra)
        # SI rows: union of both criteria, keyed by the unique-bond identity
        keyd = {}
        for crit in CRITERIA:
            for u in rec["hbonds"][crit]["unique"]:
                k = (u["D"], u["H"], u["A"], u["A_symcode"])
                keyd.setdefault(k, dict(u=u, crit=set()))["crit"].add(crit)
        pubk = {}                                   # unique-bond key -> the published bond it matches
        if raw["published"]:
            for crit in CRITERIA:
                for m_ in rec["hbonds"][crit]["published_match"]["bonds"]:
                    if m_["matched"]:
                        pubk[tuple(m_["model_key"])] = m_
        for k, x in sorted(keyd.items(), key=lambda kv: (kv[0][1], kv[0][2], kv[0][3])):
            u = x["u"]
            pm = pubk.get(k)
            SI.append([s, gname, u["D"], u["H"], u["A"], u["A_symcode"], u["donor_group"], u["acceptor_group"], u["cls"],
                       f"{u['d_DH']:.3f}", f"{u['d_HA']:.3f}", f"{u['d_DA']:.3f}", f"{u['angle']:.1f}",
                       u["copies_in_cell"], f"{u['per_cation']:g}", "Y" if "strict" in x["crit"] else "N",
                       "Y" if "bondi" in x["crit"] else "N",
                       (pm["code"] if pm else ("-" if raw["published"] else "no list")),
                       f"{pm['published_d_HA']:.2f}" if pm else "", f"{pm['published_d_DA']:.3f}" if pm else "",
                       f"{pm['published_angle']:.0f}" if pm else ""])
        for crit in CRITERIA:
            for b in rec["hbonds"][crit]["bonds"]:
                for k_ in ("d_DH", "d_HA", "d_DA", "angle"):
                    b[k_] = round(b[k_], 6)
        rs["geometries"][gname] = rec
    # DFT comparison (polar salts, optics geometry)
    og = rs["geometries"]["optgeom"]["oriented_gas"]
    if PG[s] != "mmm":
        d, di = d_tensor(J)
        cats_u = np.array([c["u"] for c in rs["geometries"]["optgeom"]["cations"]])
        F = tensorF(cats_u)
        Fn = np.linalg.norm(F)
        Kd = kleinman_sym(d)
        F1, F3 = l1_l3(F)
        K1, K3 = l1_l3(Kd)
        vF, vK, vd = (np.einsum("ijj->i", T) for T in (F, Kd, d))
        p = np.array(og["p"])
        sang = ang(vF, vK)
        rs["dft_comparison"] = dict(
            json=orel, row_shg=f"L{orows['shg']}", tensor="Re d(1064 nm), pm/V, calculation frame",
            max_abs_Im_over_max_abs_Re=float(np.abs(di).max() / np.abs(d).max()),
            cos_sim_F_d=float(np.sum(F * d) / (Fn * np.linalg.norm(d))),
            cos_sim_F_Kd=float(np.sum(F * Kd) / (Fn * np.linalg.norm(Kd))),
            Kd_norm_over_d_norm=float(np.linalg.norm(Kd) / np.linalg.norm(d)),
            dipolar_fraction_Kd=float(np.sum(K1 ** 2) / np.sum(Kd ** 2)), dipolar_fraction_F=float(np.sum(F1 ** 2) / Fn ** 2),
            cos_sim_dipolar_parts=float(np.sum(F1 * K1) / (np.linalg.norm(F1) * np.linalg.norm(K1))),
            cos_sim_octupolar_parts=float(np.sum(F3 * K3) / (np.linalg.norm(F3) * np.linalg.norm(K3))),
            vector_part_Kd=vK.tolist(), vector_part_d_raw=vd.tolist(),
            angle_mean_u_vs_Kd_vector_part_signed_deg=sang, angle_mean_u_vs_Kd_vector_part_axis_deg=min(sang, 180 - sang),
            angle_mean_u_vs_raw_d_vector_part_signed_deg=ang(vF, vd),
            angle_p_vs_Kd_vector_part_axis_deg=axis_ang(p, vK),
            Kd_vector_part_azimuth_ac_from_a_deg=math.degrees(math.atan2(vK[2], vK[0])) if PG[s] == "m" else None)
    # regression against the 17 Nov file (quantities the S2 fixes do not touch)
    o17 = old["systems"][s]
    g = rs["geometries"]["optgeom"]
    reg = dict(F_norm=abs(g["oriented_gas"]["F_norm"] - o17["oriented_gas"]["F_norm"]),
               Phi_vs_17Nov_quadrature=abs(g["oriented_gas"]["Phi_17Nov_quadrature"] - o17["oriented_gas"]["Phi"]),
               S_ring=abs(g["ring_order"]["S_ring"] - o17["ring_order"]["S_ring"]),
               N_cat=abs(g["cation_number_density_nm3"] - o17["cation_number_density_nm3"]),
               bondi_n_total_17Nov=o17["hbonds"]["n_total"], bondi_n_total_S2=g["hbonds"]["bondi"]["n_total"])
    if PG[s] != "mmm":
        reg["theta_p"] = abs(g["oriented_gas"]["theta_p_deg"] - o17["oriented_gas"]["theta_p_deg"][0])
        reg["mean_cos"] = abs(g["oriented_gas"]["mean_cos"] - o17["oriented_gas"]["mean_cos"])
    if s in ("SA_NO3", "SA_H2PO4"):
        reg["cos_sim_F_Kd"] = abs(rs["dft_comparison"]["cos_sim_F_Kd"] - o17["dft_comparison"]["cos_sim_F_Kd"])
    if s == "SA_ClO4":
        reg["cos_sim_F_Kd_17Nov_superseded_tensor"] = o17["dft_comparison"]["cos_sim_F_Kd"]
    rs["regression_vs_17Nov"] = reg
    res[s] = rs
    print(f"{s}: done ({time.time() - T0:.1f} s)", flush=True)

# packing coefficient (information only; 17 Nov grid method), optics geometry
for s in SALTS:
    gs_rel = CHAIN_GS[s][0]
    glat, gfr, gel = read_gs(gs_rel)
    res[s]["geometries"]["optgeom"]["packing_C_k_info"] = packing(glat, gfr % 1.0, gel)

out = dict(script="analysis/s2_20261202/descriptors/struct_descriptors_s2.py",
           script_md5=hashlib.md5(open(os.path.abspath(__file__), "rb").read()).hexdigest(),
           derived_from="analysis/quality_2026-11-17/struct_descriptors.py (md5 c56b3c7d)",
           host=platform.node(), python=sys.version.split()[0], numpy=np.__version__,
           criteria=dict(strict=f"D...A <= {HB_DA_MAX} A, H...A <= {HB_HA_MAX} A, angle D-H...A >= {HB_ANGLE} deg",
                         bondi=f"H...A < r_vdW(H) + r_vdW(A) (Bondi 1964: O 2.72, N 2.75, Cl 2.95 A), angle >= {HB_ANGLE} deg",
                         acceptors="all O, the sulfonamide N, Cl- only (not the central Cl of ClO4-)",
                         donors="N-H and O-H (H within 1.3 A of N or O, nearest heavy atom)"),
           method=__doc__.split("usage")[0].strip(), inputs=dict(sorted(INPUTS.items())), geometry_checks=geomchk,
           systems=res)
os.makedirs(A.outdir, exist_ok=True)
JS = os.path.join(A.outdir, "struct_descriptors_s2.json")
with open(JS, "w") as f:
    json.dump(out, f, indent=1, sort_keys=True, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    f.write("\n")
# SI table of symmetry-unique H-bonds
with open(os.path.join(A.outdir, "hbonds_SI.csv"), "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["system", "geometry", "D", "H", "A", "A_symmetry_code_CIF", "donor_group", "acceptor_group", "class",
                "d_DH_A", "d_HA_A", "d_DA_A", "angle_DHA_deg", "copies_in_cell", "per_cation", "strict_DA3.2_HA2.5_120",
                "bondi_sum_120", "published_symmetry_code", "published_d_HA_A", "published_d_DA_A",
                "published_angle_deg"])
    for r in SI:
        w.writerow(r)
with open(os.path.join(A.outdir, "cations_s2.csv"), "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["system", "geometry", "mol", "N_ammonium_label", "S_label", "CT_axis_u_calc_frame", "ring_normal_calc_frame",
                "centroid_A", "angle_u_vs_CipsoN_CipsoS_deg", "ring_max_out_of_plane_A"])
    for s in SALTS:
        for gname, g in res[s]["geometries"].items():
            for c in g["cations"]:
                w.writerow([s, gname, c["mol"], c["label_N_amm"], c["label_S"], " ".join(f"{x:+.6f}" for x in c["u"]),
                            " ".join(f"{x:+.6f}" for x in c["normal"]), " ".join(f"{x:.4f}" for x in c["centroid"]),
                            f"{c['angle_u_ringaxis_deg']:.4f}", f"{c['ring_max_dev_A']:.4f}"])
# text summary
L = ["Structural descriptors, S2 (2 Dec 2026), struct_descriptors_s2.py; frame x || a, y || b, z = x cross y", ""]
for s in SALTS:
    r = res[s]
    for gname, g in r["geometries"].items():
        og, ro = g["oriented_gas"], g["ring_order"]
        L.append(f"== {s} [{gname}] {g['space_group_spglib']} ({g['point_group']}); fragments {g['fragments']}; "
                 f"N_cat {g['cation_number_density_nm3']:.4f} nm^-3; V/cation {g['V_per_cation_A3']:.2f} A^3")
        if og.get("polar_reference"):
            L.append(f"   p {og['polar_reference']} = {np.round(og['p'], 5).tolist()}; theta_p {og['theta_p_deg']:.3f} deg; "
                     f"<cos> {og['mean_cos']:.4f} <cos^3> {og['mean_cos3']:.4f} <cos sin^2> {og['mean_cos_sin2']:.4f}; "
                     f"Phi {og['Phi']:.4f} (17 Nov quadrature {og['Phi_17Nov_quadrature']:.5f}); |F| {og['F_norm']:.4f}")
        else:
            L.append(f"   {og['note']}; |<u>| {og['mean_CT_vector_norm']:.2e}; |F| {og['F_norm']:.2e}")
        L.append(f"   S_ring {ro['S_ring']:.4f}; director angles " + ", ".join(f"{k} {v:.2f}" for k, v in
                 ro["director_axis_angles_deg"].items()) + "; <cos^2 normal> " + ", ".join(
                 f"{k} {v:.4f}" for k, v in ro["mean_cos2_normal"].items()) + "; <cos^2 CT> " + ", ".join(
                 f"{k} {v:.4f}" for k, v in ro["mean_cos2_CT"].items()))
        if "sheets" in g:
            ly = g["sheets"]
            L.append(f"   sheets: {ly['n_sheets']} x {ly['cations_per_sheet']} cations; sheet |<u>| {ly['sheet_polar_order']:.4f};"
                     f" signs u.c {ly['sign_sequence_u_dot_c']}; heights {np.round(ly['sorted_height_A'], 3).tolist()} A; "
                     f"gap inside <= {ly['max_gap_inside_sheet_A']:.3f}, between >= {ly['min_gap_between_sheets_A']:.3f} A; "
                     f"half-sheet |<u>| {np.round(ly['half_sheet_polar_order'], 4).tolist()}")
        for crit in CRITERIA:
            h = g["hbonds"][crit]
            pm = h.get("published_match")
            L.append(f"   H-bonds [{crit}]: {h['n_total']} per cell, {h['per_cation']:g} per cation; bifurcated H per cation "
                     f"{h['bifurcated_H_per_cation']:g}; per anion {h['per_anion']}; dims " + "/".join(
                         str(h["network_dimensionality"][k]["dimensionality"]) for k in
                         ("all", "cation-anion", "cation-cation", "anion-anion"))
                     + (f"; published matched {pm['n_matched']}/{pm['n_published']}" if pm else ""))
            L.append("      by group per cation: " + ", ".join(f"{k} {v:g}" for k, v in h["per_cation_by_group"].items()))
    if "dft_comparison" in r:
        dc = r["dft_comparison"]
        L.append(f"   vs DFT {dc['row_shg']}: cos-sim(F, K(d)) {dc['cos_sim_F_Kd']:+.4f}; dipolar fraction K(d) "
                 f"{dc['dipolar_fraction_Kd']:.4f}, F {dc['dipolar_fraction_F']:.4f}; angle <u> vs K(d)_IJJ "
                 f"{dc['angle_mean_u_vs_Kd_vector_part_signed_deg']:.2f} deg")
    L.append("")
with open(os.path.join(A.outdir, "struct_descriptors_s2.txt"), "w") as f:
    f.write("\n".join(L) + "\n")
print("\n".join(L))
print(f"wall {time.time() - T0:.2f} s")
