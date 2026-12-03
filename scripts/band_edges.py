#!/usr/bin/env python3
"""Band edges of one system from its pw.x outputs at the same geometry (scf, nscf_dos, bands, nscf_kopt, ...).

    python3 scripts/band_edges.py results/stage2/ID/scf.out results/stage2/ID/nscf_dos.out \
        results/stage2/ID/bands.out results/stage2/ID/nscf_kopt.out [--json out.json]

Every k block ('k = ... bands (ev):') of every file is read; HOMO = band nocc = nelec/2 (insulator, no spin). The
non-SCF runs reuse the SCF density, so their eigenvalues share one reference and the extrema can be taken over the
union of all k-points: the VBM and CBM found this way are the best estimate of the true band edges (the on-grid gap of a
single file is an upper bound). Positions are given in crystal coordinates of the reciprocal lattice (k . a_i, with k
in 2pi/alat and a_i in alat as pw.x prints them), folded into (-0.5, 0.5]. Reported gaps are PBE gaps; the HSE06 gap
of the paper adds the Delta_HSE of the same system (D5: Gamma-only for the salts).
"""
import argparse
import json
import re
import sys
from pathlib import Path

FLOAT = re.compile(r"-?\d+\.\d+")
KHEAD = re.compile(r"^\s*k =\s*([-\d.\s]+?)\s*\(\s*\d+ PWs\)\s+bands \(ev\):")


def read_pw(path):
    """(nocc, [(k_cryst, [eigenvalues eV])]) of the last eigenvalue listing in a pw.x output."""
    text = Path(path).read_text(errors="replace")
    m = re.search(r"number of electrons\s*=\s*([\d.]+)", text)
    nb = re.search(r"number of Kohn-Sham states=\s*(\d+)", text)
    if not m or not nb:
        sys.exit(f"{path}: no 'number of electrons' / 'number of Kohn-Sham states'")
    nelec, nbnd = float(m.group(1)), int(nb.group(1))
    if abs(nelec / 2 - round(nelec / 2)) > 1e-6:
        sys.exit(f"{path}: odd electron count {nelec}")
    a = [[float(x) for x in FLOAT.findall(l)[:3]]
         for l in re.findall(r"^\s*a\(\d\) = \(([^)]*)\)", text, re.M)[:3]]
    if len(a) != 3:
        sys.exit(f"{path}: no a(1..3) lines")
    # the eigenvalue listing after the last 'End of ... calculation'
    ends = [mm.end() for mm in re.finditer(r"End of (self-consistent|band structure) calculation", text)]
    if not ends:
        sys.exit(f"{path}: no 'End of ... calculation' line (unfinished run?)")
    lines = text[ends[-1]:].splitlines()
    blocks, i = [], 0
    while i < len(lines):
        h = KHEAD.match(lines[i])
        if not h:
            i += 1
            continue
        kc = [float(x) for x in FLOAT.findall(h.group(1))]
        if len(kc) != 3:
            sys.exit(f"{path}: cannot read k in '{lines[i].strip()}'")
        ev, i = [], i + 1
        while len(ev) < nbnd and i < len(lines):
            ev += [float(x) for x in FLOAT.findall(lines[i])]
            i += 1
        if len(ev) != nbnd:
            sys.exit(f"{path}: {len(ev)} eigenvalues for k = {kc}, expected {nbnd}")
        kf = [sum(kc[j] * a[n][j] for j in range(3)) for n in range(3)]
        kf = [round(x - round(x) + (1.0 if x - round(x) <= -0.49995 else 0.0), 4) + 0.0 for x in kf]   # in (-0.5, 0.5]
        blocks.append((kf, ev))
    if not blocks:
        sys.exit(f"{path}: no k blocks")
    return int(round(nelec / 2)), nbnd, blocks


def edges(blocks, nocc):
    vb = max(blocks, key=lambda b: b[1][nocc - 1])
    cb = min(blocks, key=lambda b: b[1][nocc])
    dr = min(blocks, key=lambda b: b[1][nocc] - b[1][nocc - 1])
    return {"VBM_eV": round(vb[1][nocc - 1], 4), "VBM_k_cryst": vb[0],
            "CBM_eV": round(cb[1][nocc], 4), "CBM_k_cryst": cb[0],
            "gap_eV": round(cb[1][nocc] - vb[1][nocc - 1], 4),
            "direct_gap_eV": round(dr[1][nocc] - dr[1][nocc - 1], 4), "direct_gap_k_cryst": dr[0]}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("outputs", nargs="+", help="pw.x outputs of one geometry")
    ap.add_argument("--json")
    a = ap.parse_args()
    per, union, nocc0 = {}, [], None
    for p in a.outputs:
        nocc, nbnd, blocks = read_pw(p)
        if nocc0 is not None and nocc != nocc0:
            sys.exit(f"{p}: nocc {nocc} differs from {nocc0}")
        if nbnd <= nocc:
            sys.exit(f"{p}: only {nbnd} bands for nocc {nocc}")
        nocc0 = nocc
        per[p] = dict(edges(blocks, nocc), nk=len(blocks))
        union += blocks
    tot = edges(union, nocc0)
    tot["nk_total"] = len(union)
    tot["kind"] = "direct" if tot["VBM_k_cryst"] == tot["CBM_k_cryst"] else "indirect"
    tot["VBM_from"] = [p for p in per if per[p]["VBM_eV"] == tot["VBM_eV"]]
    tot["CBM_from"] = [p for p in per if per[p]["CBM_eV"] == tot["CBM_eV"]]
    out = {"nocc": nocc0, "union": tot, "per_file": per,
           "note": "PBE eigenvalues; gap over the union of all k-points of these files (best estimate of the true gap)"}
    s = json.dumps(out, indent=1)
    print(s)
    if a.json:
        Path(a.json).write_text(s + "\n")


if __name__ == "__main__":
    main()
