#!/usr/bin/env python3
"""Which relaxation is the optics geometry? Compares the ABINIT optics gs.abi (cell + xred) with the final cell and
positions of results/stage1/<ID>/relax_fixedcell.out (fixed cell at the X-ray cell) and vc_relax.out (vc-relax).
Light, numpy only. Reviewer note on summary.csv rows labelled 'PBE+D3(BJ) vc-relaxed geometry' (27 Nov 2026).
usage: python3 geometry_label_check.py GS_ABI RELAX_FIXEDCELL_OUT VC_RELAX_OUT"""
import re
import sys

import numpy as np

SYM = {1: "H", 6: "C", 7: "N", 8: "O", 15: "P", 16: "S", 17: "Cl"}


def abinit(path):
    t = re.sub(r"[#!].*", "", open(path).read()).split()

    def vals(k, n):
        i = t.index(k)
        out = []
        for x in t[i + 1:]:
            m = re.fullmatch(r"(\d+)\*(.+)", x)
            try:
                out += [float(m.group(2))] * int(m.group(1)) if m else [float(x)]
            except ValueError:
                break
            if len(out) >= n:
                break
        return out[:n]
    nat = int(vals("natom", 1)[0])
    nt = int(vals("ntypat", 1)[0])
    ac = np.array(vals("acell", 3))
    lat = np.array(vals("rprim", 9)).reshape(3, 3) * ac[:, None]        # acell in angstrom (checked below)
    assert "angstrom" in t[t.index("acell"):t.index("acell") + 6]
    xred = np.array(vals("xred", 3 * nat)).reshape(nat, 3)
    typ = [int(x) for x in vals("typat", nat)]
    zn = [int(x) for x in vals("znucl", nt)]
    return lat, xred, [SYM[zn[i - 1]] for i in typ]


def qe_final(path):
    L = open(path).read().splitlines()
    alat = None
    cells, pos = [], []
    for i, l in enumerate(L):
        m = re.search(r"lattice parameter \(alat\)\s*=\s*([\d.]+)\s*a\.u\.", l)
        if m and alat is None:
            alat = float(m.group(1)) * 0.529177210903
        if l.startswith("CELL_PARAMETERS"):
            u = l
            M = np.array([[float(x) for x in L[i + j].split()] for j in (1, 2, 3)])
            if "alat" in u:
                f = float(re.search(r"alat=\s*([\d.]+)", u).group(1)) * 0.529177210903 if "alat=" in u else alat
                M = M * f
            elif "bohr" in u:
                M = M * 0.529177210903
            cells.append(M)
        if l.startswith("ATOMIC_POSITIONS"):
            assert "crystal" in l
            P, S = [], []
            for x in L[i + 1:]:
                s = x.split()
                if len(s) < 4 or not re.fullmatch(r"[A-Z][a-z]?\d*", s[0]):
                    break
                S.append(re.sub(r"\d+$", "", s[0]))
                P.append([float(v) for v in s[1:4]])
            pos.append((S, np.array(P)))
    return (cells[-1] if cells else None), pos[-1]


def cell_of(path):
    """initial cell from the 'crystal axes' block (fixed-cell runs print no CELL_PARAMETERS)"""
    L = open(path).read().splitlines()
    alat = None
    for i, l in enumerate(L):
        m = re.search(r"lattice parameter \(alat\)\s*=\s*([\d.]+)\s*a\.u\.", l)
        if m and alat is None:
            alat = float(m.group(1)) * 0.529177210903
        if "crystal axes: (cart. coord. in units of alat)" in l:
            return np.array([[float(v) for v in L[i + j].split("(")[2].split(")")[0].split()] for j in (1, 2, 3)]) * alat


def match(lat, xa, sa, xb, sb):
    """max Cartesian displacement (A) after species-wise minimum-image matching, b onto a"""
    worst = 0.0
    used = set()
    for i in range(len(xa)):
        best, bj = 1e9, None
        for j in range(len(xb)):
            if sb[j] != sa[i] or j in used:
                continue
            d = xb[j] - xa[i]
            d -= np.round(d)
            r = np.linalg.norm(d @ lat)
            if r < best:
                best, bj = r, j
        used.add(bj)
        worst = max(worst, best)
    return worst


def main():
    gs, fx, vc = sys.argv[1:4]
    lat, xred, sp = abinit(gs)
    cf = cell_of(fx)
    _, (sf, pf) = qe_final(fx)
    cvc, (sv, pv) = qe_final(vc)
    abc = lambda M: np.linalg.norm(M, axis=1)  # noqa: E731
    print(f"gs.abi {gs}: |a|,|b|,|c| = {np.round(abc(lat), 5).tolist()} A, natom {len(sp)}")
    print(f"relax_fixedcell.out cell: {np.round(abc(cf), 5).tolist()} A; max |cell diff vs gs.abi| "
          f"{np.abs(cf - lat).max():.2e} A; final-position max displacement vs gs.abi {match(lat, xred, sp, pf, sf):.2e} A")
    if cvc is not None:
        print(f"vc_relax.out last cell: {np.round(abc(cvc), 5).tolist()} A; max |cell diff vs gs.abi| "
              f"{np.abs(cvc - lat).max():.3f} A; vol ratio {abs(np.linalg.det(cvc)) / abs(np.linalg.det(lat)):.5f}; "
              f"last-position max displacement vs gs.abi (fractional, in the gs.abi cell) {match(lat, xred, sp, pv, sv):.3f} A")


if __name__ == "__main__":
    main()
