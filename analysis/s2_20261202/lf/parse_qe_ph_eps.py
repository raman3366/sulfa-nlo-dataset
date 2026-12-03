#!/usr/bin/env python3
"""parse_qe_ph_eps.py -- S2 lf track (2 Dec 2026): read the static dielectric tensors printed by QE 7.5 ph.x (epsil)
in the archived local-field runs (full RPA+xc local fields, lrpa = Hartree only, lnoloc = no local fields) and write
them, with the md5 of every file read, to one JSON. Parsing only: no arithmetic beyond float() of the printed digits.

Headings (one per variant, QE 7.5 ph.x; as validation/s7_ph_lane/SA_ClO4_eps/eps_clo4_lf.py):
  full    'Dielectric constant in cartesian axis'
  lrpa    'RPA dielectric constant in cartesian axis (DV_xc=0)'
  lnoloc  'Dielectric constant in cartesian axis (DV_Hxc=0)'
A file must hold exactly one dielectric heading, except a file listed with allow_repeat (KDP_a ph_gamma.out, the
source of summary.csv L225/L228: the recovered segment prints the same tensor twice); there every block must be
identical to the first, digit for digit.

usage (piserver, staged copies under ROOT at their archive-relative paths, md5 checked first):
  python3 -I parse_qe_ph_eps.py --root /data/work/s2_20261202/lf/qe --archive /root/sulfa-nlo-archive --json OUT
"""
import argparse
import hashlib
import json
import os
import re
import sys

# (system, variant, archive-relative path, allow_repeat, role)
FILES = [
    ("KDP_a_Fdd2", "full", "msi/runs/KDP_a_Fdd2/04_phonons_rescue_20261120/a1/ph_rescue_a1.out", False,
     "primary (source of row L306, the re-sourced full tensor; fresh rescue chunk a1)"),
    ("KDP_a_Fdd2", "full_L228_source", "msi/runs/KDP_a_Fdd2/04_phonons_20261119/ph_gamma.out", True,
     "cross-check only (source cited by L225/L228; the recovered segment, same tensor)"),
    ("KDP_a_Fdd2", "lrpa", "msi/runs/KDP_a_Fdd2/04_phonons_20261119/ph_eps_lrpa.out", False, "primary (L226)"),
    ("KDP_a_Fdd2", "lnoloc", "msi/runs/KDP_a_Fdd2/04_phonons_20261119/ph_eps_lnoloc.out", False, "primary (L227)"),
    ("KDP_b_ice", "full", "skdt3/s7/runs/KDP_b_ice/04_phonons_20261119/ph_gamma.seg0.out", False, "primary (L229/L232)"),
    ("KDP_b_ice", "lrpa", "skdt3/s7/runs/KDP_b_ice/04_phonons_20261119/ph_eps_lrpa.out", False, "primary (L230)"),
    ("KDP_b_ice", "lnoloc", "skdt3/s7/runs/KDP_b_ice/04_phonons_20261119/ph_eps_lnoloc.out", False, "primary (L231)"),
    ("KDP_c_midH", "full", "msi/runs/KDP_c_midH/04_phonons_20261120/ph_gamma.seg1.out", False, "primary (L233/L236)"),
    ("KDP_c_midH", "lrpa", "msi/runs/KDP_c_midH/04_phonons_20261120/ph_eps_lrpa.out", False, "primary (L234)"),
    ("KDP_c_midH", "lnoloc", "msi/runs/KDP_c_midH/04_phonons_20261120/ph_eps_lnoloc.out", False, "primary (L235)"),
    ("SA_H2PO4", "full", "skdt3/s7/runs/SA_H2PO4/04_phonons_20261120/ph_eps_full.out", False, "primary (L237/L240)"),
    ("SA_H2PO4", "lrpa", "skdt3/s7/runs/SA_H2PO4/04_phonons_20261120/ph_eps_lrpa.out", False, "primary (L238)"),
    ("SA_H2PO4", "lnoloc", "skdt3/s7/runs/SA_H2PO4/04_phonons_20261120/ph_eps_lnoloc.out", False, "primary (L239)"),
    ("SA_ClO4", "full", "skdt3/s7/runs/SA_ClO4/04_phonons_20261120/ph_eps_full.out", False,
     "control (L274/L275; must reproduce L305)"),
    ("SA_ClO4", "lrpa", "skdt3/s7/runs/SA_ClO4/04_phonons_lf_20261120/ph_eps_lrpa.out", False, "control (L303)"),
    ("SA_ClO4", "lnoloc", "skdt3/s7/runs/SA_ClO4/04_phonons_lf_20261120/ph_eps_lnoloc.out", False, "control (L304)"),
    ("SA_NO3", "full", "skdt3/s7/runs/SA_NO3/04_phonons_20261120/ph_eps_full.out", False,
     "control (L307/L308; must reproduce L311)"),
    ("SA_NO3", "lrpa", "skdt3/s7/runs/SA_NO3/04_phonons_20261120/ph_eps_lrpa.out", False, "control (L309)"),
    ("SA_NO3", "lnoloc", "skdt3/s7/runs/SA_NO3/04_phonons_20261120/ph_eps_lnoloc.out", False, "control (L310)"),
]
HEAD = {"full": r"Dielectric constant in cartesian axis[ \t]*\n",
        "lrpa": r"RPA dielectric constant in cartesian axis \(DV_xc=0\)[ \t]*\n",
        "lnoloc": r"Dielectric constant in cartesian axis \(DV_Hxc=0\)[ \t]*\n"}
NUM = re.compile(r"-?\d+\.\d+")


def stop(msg):
    sys.exit(f"[parse_qe_ph_eps] STOP: {msg}")


def tensor(path, variant, allow_repeat):
    txt = open(path).read()
    nhead = len(re.findall(r"dielectric constant in cartesian axis", txt, re.I))
    blocks = re.findall(HEAD[variant] + r"\s*\n((?:\s*\(.*\)\s*\n){3})", txt)
    if not blocks:
        stop(f"{path}: no '{variant}' dielectric block")
    if not allow_repeat and (nhead != 1 or len(blocks) != 1):
        stop(f"{path}: {nhead} dielectric headings / {len(blocks)} blocks, expected exactly one")
    if allow_repeat and (nhead != len(blocks) or any(b != blocks[0] for b in blocks)):
        stop(f"{path}: repeated dielectric blocks are not identical")
    rows = [[float(x) for x in NUM.findall(ln)] for ln in blocks[0].strip().splitlines()]
    if len(rows) != 3 or any(len(r) != 3 for r in rows):
        stop(f"{path}: block is not 3x3")
    return rows, nhead, [ln.strip() for ln in blocks[0].strip().splitlines()]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True, help="folder holding the staged copies at archive-relative paths")
    ap.add_argument("--archive", default="/root/sulfa-nlo-archive", help="archive root on the Pi (recorded only)")
    ap.add_argument("--json", required=True)
    A = ap.parse_args()
    out = dict(script="analysis/s2_20261202/lf/parse_qe_ph_eps.py",
               note="QE 7.5 ph.x epsil static dielectric tensors (PBE, no scissor) as printed (9 decimals), raw "
                    "(unsymmetrised), Cartesian calculation frame of each system (see the summary.csv rows); "
                    "variants: full = RPA + xc local fields, lrpa = Hartree local fields only (DV_xc = 0), "
                    "lnoloc = no local fields (DV_Hxc = 0)",
               archive_root=A.archive, files=[])
    for system, variant, rel, rep, role in FILES:
        p = os.path.join(A.root, rel)
        with open(p, "rb") as f:
            m = hashlib.md5(f.read()).hexdigest()
        base = "full" if variant.startswith("full") else variant
        rows, nhead, text = tensor(p, base, rep)
        out["files"].append(dict(system=system, variant=variant, archive_path=os.path.join(A.archive, rel), md5=m,
                                 role=role, n_dielectric_headings=nhead, printed_rows=text, tensor=rows))
    with open(A.json, "w") as f:
        json.dump(out, f, indent=1, sort_keys=True)
        f.write("\n")
    print(f"wrote {A.json}: {len(out['files'])} tensors")


if __name__ == "__main__":
    main()
