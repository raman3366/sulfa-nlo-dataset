#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Anantha Raman Lakshmipathi
"""Export the relaxed structures of this dataset to CIF and to native QE / ABINIT coordinate blocks.

Run from the dataset root:  python3 tools/export_structures.py [--out structures/relaxed]
Needs numpy, ase and spglib (versions used: ase 3.29.0, spglib 2.8.0, numpy 2.5.4).

Inputs (all in this dataset):
  results/stage1/<ID>/{relax_fixedcell,relax_optb88,vc_relax}.out    Quantum ESPRESSO 7.5 relaxation outputs
  systems/<ID>/01_qe_relax/{relax_fixedcell,relax_optb88}.in          the pw.x inputs (cell of the fixed-cell runs)
  systems/<ID>/03_abinit_optics/gs.abi                                ABINIT ground-state input of the optics chain
  structures/expected_cells.csv                                       original structure papers and COD ids
Outputs (in --out):
  <ID>_<run>.cif                   last ionic step, P1 setting of the calculation cell, provenance in the header
  <ID>_<run>.pw.in-coords          CELL_PARAMETERS + ATOMIC_POSITIONS of the last ionic step (pw.x syntax)
  <ID>_relax_fixedcell.abinit-geometry.txt   acell/rprim/natom/ntypat/znucl/typat/xred block of gs.abi
  README.md                        table of the exported structures (space group from spglib, cell, source md5)
Only relaxations that QE reports as converged ("bfgs converged" and "End final coordinates") are exported.
"""
import argparse
import csv
import hashlib
import os
import re
import sys

import numpy as np
import ase.io
import spglib

SYSTEMS = ["SA_Cl", "SA_SO4", "SA_NO3", "SA_H2PO4", "SA_ClO4", "KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH"]
RUNS = {
    "relax_fixedcell": "PBE-D3(BJ) (pw.x vdw_corr='dft-d3', dftd3_version=4); atomic positions relaxed in the fixed "
                       "experimental cell; the geometry of record for all optics calculations",
    "relax_optb88": "optB88-vdW (pw.x input_dft='vdw-df-obk8'); atomic positions relaxed in the fixed experimental "
                    "cell (functional cross-check)",
    "vc_relax": "PBE-D3(BJ) (pw.x vdw_corr='dft-d3', dftd3_version=4); cell and atomic positions relaxed "
                "(variable-cell cross-check; not used for the optics)",
}
SYMPREC = 1e-3  # Angstrom, the tolerance used by scripts/make_inputs.py


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def references():
    ref = {}
    with open("structures/expected_cells.csv", newline="") as f:
        for r in csv.DictReader(f):
            ref[r["id"]] = r
    return ref


# Original structure papers (the same as in structures/expected_cells.csv; each DOI is checked against that file).
REFS = {
    "SA_Cl": ("Zaouali Zgolli, Boughzala & Driss, Acta Cryst. E66 (2010) o1488, doi:10.1107/S1600536810019471",
              "2226098"),
    "SA_SO4": ("Ravikumar, Pandiarajan & Athimoolam, Acta Cryst. E69 (2013) o596, doi:10.1107/S1600536813007216",
               "2237608"),
    "SA_NO3": ("Zhang et al., Chem. Sci. (2026), doi:10.1039/d5sc09306f (first structure: Pandiarajan et al., "
               "Acta Cryst. E67 (2011) o2788, doi:10.1107/S1600536811038827)", "1577091"),
    "SA_H2PO4": ("Muthuselvi, Mala, Srinivasan, Pandiarajan & Krishnakumar, Acta Cryst. E70 (2014) o997, "
                 "doi:10.1107/S1600536814017462 (CCDC 1016950)", "2239894"),
    "SA_ClO4": ("Anitha, Athimoolam, Gunasekaran & Sridhar, Acta Cryst. E69 (2013) o1236, "
                "doi:10.1107/S1600536813017972", "2238404"),
    "KDP_a_Fdd2": ("ordered Fdd2 model (a) built by scripts/build_kdp_models.py from Levy, Peterson & Simonsen, "
                   "Phys. Rev. 93 (1954) 1120-1121, doi:10.1103/PhysRev.93.1120", "1008193"),
    "KDP_b_ice": ("ordered model (b) built by scripts/build_kdp_models.py from Nelmes, Meyer & Tibballs, "
                  "J. Phys. C 15 (1982) 59-75, doi:10.1088/0022-3719/15/1/005", "9010000"),
    "KDP_c_midH": ("ordered model (c) built by scripts/build_kdp_models.py from Nelmes, Meyer & Tibballs, "
                   "J. Phys. C 15 (1982) 59-75, doi:10.1088/0022-3719/15/1/005", "9010000"),
}


def ref_for(sysid, ref):
    key = "KDP" if sysid.startswith("KDP") else sysid
    r = ref[key]
    text, cod = REFS[sysid]
    for doi in re.findall(r"doi:(\S+?)[),;]?(?:\s|$)", text):
        if doi not in r["structure_reference"]:
            raise SystemExit(f"{sysid}: {doi} is not in structures/expected_cells.csv")
    if cod not in r["cod_id"]:
        raise SystemExit(f"{sysid}: COD {cod} is not in structures/expected_cells.csv")
    return r["compound"], text, cod


def last_block(lines, key, stop_keys):
    """Return the last block that starts with a line beginning with `key`."""
    start = None
    for i, ln in enumerate(lines):
        if ln.startswith(key):
            start = i
    if start is None:
        return None
    out = [lines[start].rstrip()]
    for ln in lines[start + 1:]:
        s = ln.strip()
        if not s or any(s.startswith(k) for k in stop_keys):
            break
        out.append(ln.rstrip())
    return out


def input_cell_block(inp):
    with open(inp) as f:
        lines = f.read().splitlines()
    blk = last_block(lines, "CELL_PARAMETERS", ["ATOMIC_", "K_POINTS", "&", "/"])
    return blk


def export(sysid, run, outdir, ref, table):
    out = os.path.join("results", "stage1", sysid, run + ".out")
    if not os.path.exists(out):
        return
    with open(out, errors="replace") as f:
        text = f.read()
    if "bfgs converged" not in text or "End final coordinates" not in text:
        print(f"skip {out}: relaxation not converged in this output", file=sys.stderr)
        return
    lines = text.splitlines()
    version = re.search(r"Program PWSCF (v\.\S+)", text)
    version = version.group(1) if version else "unknown"
    atoms = ase.io.read(out, format="espresso-out", index=-1)
    # pw.x-native blocks of the last ionic step
    fin = text[text.rfind("Begin final coordinates"):text.rfind("End final coordinates")].splitlines()
    pos = last_block(fin, "ATOMIC_POSITIONS", ["End final", "CELL_PARAMETERS"])
    cell = last_block(fin, "CELL_PARAMETERS", ["ATOMIC_", "End final"])
    cell_note = "printed in the final coordinates of the output"
    if cell is None:
        inp = os.path.join("systems", sysid, "01_qe_relax", run + ".in")
        cell = input_cell_block(inp)
        cell_note = f"fixed cell, from {inp} (md5 {md5(inp)})"
        # the input cell must be the cell ASE reads from the output
        c_in = np.array([[float(x) for x in ln.split()[:3]] for ln in cell[1:4]])
        if "angstrom" not in cell[0].lower() or np.abs(c_in - atoms.cell.array).max() > 1e-5:
            raise SystemExit(f"{sysid} {run}: input cell and output cell differ")
    if pos is None or len(pos) - 1 != len(atoms):
        raise SystemExit(f"{sysid} {run}: could not read the final ATOMIC_POSITIONS block")
    # the structure ASE returns must be the final block printed by pw.x
    if "crystal" in pos[0].lower():
        frac = np.array([[float(x) for x in ln.split()[1:4]] for ln in pos[1:]])
        d = frac - atoms.get_scaled_positions(wrap=False)
        d -= np.round(d)
        if np.abs(d).max() > 1e-6 or [ln.split()[0] for ln in pos[1:]] != atoms.get_chemical_symbols():
            raise SystemExit(f"{sysid} {run}: ASE structure differs from the final ATOMIC_POSITIONS block")
    else:
        raise SystemExit(f"{sysid} {run}: final ATOMIC_POSITIONS not in crystal units: {pos[0]}")
    cellt = (atoms.cell.array, atoms.get_scaled_positions(), atoms.numbers)
    sg = spglib.get_spacegroup(cellt, symprec=SYMPREC)
    sg2 = spglib.get_spacegroup(cellt, symprec=1e-2)
    a, b, c, al, be, ga = atoms.cell.cellpar()
    compound, refstr, cod = ref_for(sysid, ref)
    src_md5 = md5(out)
    head = [
        f"# {sysid}: {compound}",
        f"# {RUNS[run]}",
        f"# Source: {out} (md5 {src_md5}), Quantum ESPRESSO pw.x {version}, last ionic step",
        f"# Starting structure from: {refstr} (COD {cod}); positions relaxed by the authors.",
        f"# Space group of the relaxed structure (spglib, symprec {SYMPREC} A): {sg}; at 1e-2 A: {sg2}",
        "# Cell setting: the calculation cell; tensor frames in this dataset refer to it (systems/<ID>/system_info.json).",
        "# Written by tools/export_structures.py (dataset sulfa-nlo-dataset); licence CC BY 4.0.",
    ]
    stem = os.path.join(outdir, f"{sysid}_{run}")
    tmp = stem + ".cif.tmp"
    ase.io.write(tmp, atoms, format="cif")
    with open(tmp) as f:
        body = f.read()
    os.remove(tmp)
    # name the data block; drop ASE's per-site formula string (the summed formula stays)
    body = body.replace("data_image0", f"data_{sysid}_{run}", 1)
    body = "\n".join(ln for ln in body.split("\n") if not ln.startswith("_chemical_formula_structural"))
    with open(stem + ".cif", "w") as f:
        f.write("\n".join(head) + "\n" + body)
    with open(stem + ".pw.in-coords", "w") as f:
        f.write("\n".join(head).replace("# Written by", "# CELL_PARAMETERS: " + cell_note + "\n# Written by") + "\n")
        f.write("\n".join(cell) + "\n\n" + "\n".join(pos) + "\n")
    table.append([sysid, run, len(atoms), sg, sg2, f"{a:.4f}", f"{b:.4f}", f"{c:.4f}", f"{al:.3f}", f"{be:.3f}",
                  f"{ga:.3f}", f"{atoms.get_volume():.3f}", out, src_md5])


def abinit_block(sysid, outdir, ref):
    gs = os.path.join("systems", sysid, "03_abinit_optics", "gs.abi")
    with open(gs) as f:
        lines = f.read().splitlines()
    i0 = next(i for i, ln in enumerate(lines) if ln.startswith("acell"))
    i1 = next(i for i, ln in enumerate(lines) if ln.startswith("pp_dirpath"))
    compound, refstr, cod = ref_for(sysid, ref)
    head = [f"# {sysid}: {compound}",
            f"# Geometry block of {gs} (md5 {md5(gs)}): the PBE-D3(BJ) fixed-cell relaxed structure",
            "# (results/stage1/<ID>/relax_fixedcell.out) in the ABINIT calculation cell, as used by the optics chain.",
            f"# Starting structure from: {refstr} (COD {cod}); positions relaxed by the authors.",
            "# Written by tools/export_structures.py (dataset sulfa-nlo-dataset); licence CC BY 4.0."]
    with open(os.path.join(outdir, f"{sysid}_relax_fixedcell.abinit-geometry.txt"), "w") as f:
        f.write("\n".join(head) + "\n" + "\n".join(lines[i0:i1]).rstrip() + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=os.path.join("structures", "relaxed"))
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    ref = references()
    table = []
    for s in SYSTEMS:
        for run in RUNS:
            export(s, run, args.out, ref, table)
        abinit_block(s, args.out, ref)
    with open(os.path.join(args.out, "README.md"), "w") as f:
        f.write("# Relaxed structures\n\n"
                "Written by `tools/export_structures.py` from the Quantum ESPRESSO relaxation outputs in "
                "`results/stage1/` (last ionic step of each converged relaxation) and from the ABINIT inputs in "
                "`systems/<ID>/03_abinit_optics/gs.abi`.\n\n"
                "- **Geometries of record:** `<ID>_relax_fixedcell.*` (PBE-D3(BJ), atomic positions relaxed in the "
                "fixed experimental cell). Every optics calculation of the article uses these geometries.\n"
                "- `<ID>_relax_optb88.*`: optB88-vdW fixed-cell relaxations (functional cross-check, SA_Cl, SA_NO3, "
                "SA_ClO4).\n"
                "- `<ID>_vc_relax.*`: PBE-D3(BJ) variable-cell relaxations (cross-check). The SA_Cl and SA_SO4 "
                "variable-cell runs did not converge and are not exported; their outputs stay in `results/stage1/`.\n"
                "- `.cif`: P1 listing of the calculation cell. `.pw.in-coords`: pw.x `CELL_PARAMETERS` and "
                "`ATOMIC_POSITIONS` blocks. `.abinit-geometry.txt`: the ABINIT geometry block.\n"
                "- Starting structures come from the original structure papers listed in each file header and in "
                "`structures/expected_cells.csv`. The experimental structures are not ours; the relaxed positions "
                "are.\n"
                f"- Space groups from spglib {spglib.__version__} (symprec 1e-3 A and 1e-2 A), cells in A and "
                "degrees, volume in A^3.\n\n")
        cols = ["ID", "run", "atoms", "space group (1e-3)", "space group (1e-2)", "a", "b", "c", "alpha", "beta",
                "gamma", "volume", "source", "source md5"]
        f.write("| " + " | ".join(cols) + " |\n|" + "---|" * len(cols) + "\n")
        for r in table:
            f.write("| " + " | ".join(str(x) if i != 12 else f"`{x}`" for i, x in enumerate(r)) + " |\n")
    print(f"wrote {len(table)} relaxed structures + {len(SYSTEMS)} ABINIT blocks to {args.out}")


if __name__ == "__main__":
    main()
