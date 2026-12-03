#!/usr/bin/env python3
"""check_pdos_independent.py -- independent check of pdos_fragments.py (S2 track pdos, 2 Dec 2026). Written separately;
shares no code with pdos_fragments.py or check_fragments.py, and uses no ASE:
  geometry   own parser of the relax_fixedcell.out final frame ('Begin final coordinates', ATOMIC_POSITIONS crystal;
             cell from 'lattice parameter (alat)' and 'crystal axes');
  fragments  own union-find bond graph with a different criterion: d < r_i + r_j + 0.40 A (Cordero covalent radii,
             additive tolerance instead of x 1.15), minimum image over the 27 neighbouring cells; K left out for KDP;
             KDP_c_midH by element; cation sub-groups by nearest-neighbour rules (H -> its nearest non-H atom; N -> its
             nearest C or S; O -> its nearest S / P / N / Cl);
  route B    pdos files read from the tarballs extracted on piserver with tar(1) (or the copied KDP_b / KDP_c files)
             with numpy.loadtxt; window integrals by interpolating the cumulative trapezoid integral at the window ends
             (a different quadrature from pdos_fragments.py's exact piecewise-linear integral);
  route A    own line-by-line parser of projwfc.out and of the nscf_dos.out k weights;
  edges      VBM / CBM from the projwfc e(n) lines and nocc from nscf_dos.out, against band_edges.json;
  curves     the figure files re-derived (cation, anion columns) and compared to the print precision.
Pass criteria: identical atom classes; route B fractions within 1e-3 (absolute); route A within 1e-9; spilling string
equal; edges within 1e-4 eV; curve columns within 1e-3 of each column's maximum.

usage (piserver):
  ~/.venvs/sulfa/bin/python -I check_pdos_independent.py --root MIRROR --extract EXTRACT_DIR --main OUT/pdos_fragments.json
      --out OUT/independent_check.json
"""
import argparse
import hashlib
import json
import os
import re
import sys

import numpy as np

SYS = ["KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH", "SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4"]
RCOV = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "P": 1.07, "Cl": 1.02, "K": 2.03}
TOL = 0.40
BOHR = 0.529177210903
WS = ["0.2", "0.5", "1.0"]


def md5f(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def final_frame(path):
    t = open(path).read().splitlines()
    alat = None
    for l in t:
        if "lattice parameter (alat)" in l:
            alat = float(l.split("=")[1].split()[0]) * BOHR
            break
    cell = []
    for i, l in enumerate(t):
        if "crystal axes: (cart. coord. in units of alat)" in l:
            for k in range(1, 4):
                inside = t[i + k].split("(")[2].split(")")[0]
                cell.append([float(x) * alat for x in inside.split()])
            break
    cell = np.array(cell)
    b = max(i for i, l in enumerate(t) if "Begin final coordinates" in l)
    j = next(i for i in range(b, len(t)) if t[i].startswith("ATOMIC_POSITIONS"))
    assert "crystal" in t[j]
    sym, frac = [], []
    for l in t[j + 1:]:
        if "End final coordinates" in l or not l.strip():
            break
        p = l.split()
        sym.append(p[0])
        frac.append([float(x) for x in p[1:4]])
    return sym, np.array(frac), cell


def bonds(sym, frac, cell, skip=()):
    n = len(sym)
    imgs = np.array([[a, b, c] for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)])
    cart = frac @ cell
    shifts = imgs @ cell
    D = np.full((n, n), np.inf)
    for s in shifts:
        d = np.linalg.norm(cart[:, None, :] - (cart[None, :, :] + s), axis=2)
        D = np.minimum(D, d)
    np.fill_diagonal(D, np.inf)
    R = np.array([RCOV[s] for s in sym])
    B = D < (R[:, None] + R[None, :] + TOL)
    for i in range(n):
        if sym[i] in skip:
            B[i, :] = False
            B[:, i] = False
    return B, D


def components(B):
    n = len(B)
    par = list(range(n))

    def f(i):
        while par[i] != i:
            par[i] = par[par[i]]
            i = par[i]
        return i
    for i, j in zip(*np.nonzero(B)):
        a, b = f(i), f(j)
        if a != b:
            par[a] = b
    return [f(i) for i in range(n)]


def labels(sid, sym, frac, cell):
    n = len(sym)
    if sid == "KDP_c_midH":
        return ["cation" if s == "K" else "anion" for s in sym], ["K" if s == "K" else "H2PO4" for s in sym]
    if sid.startswith("KDP"):
        B, _ = bonds(sym, frac, cell, skip=("K",))
        comp = components(B)
        for r in set(comp[i] for i in range(n) if sym[i] != "K"):
            el = sorted(sym[i] for i in range(n) if comp[i] == r)
            assert el == ["H", "H", "O", "O", "O", "O", "P"], el
        return ["cation" if s == "K" else "anion" for s in sym], ["K" if s == "K" else "H2PO4" for s in sym]
    B, D = bonds(sym, frac, cell)
    comp = components(B)
    ion = [None] * n
    for r in set(comp):
        mem = [i for i in range(n) if comp[i] == r]
        el = sorted(sym[i] for i in mem)
        is_cat = el == sorted(["C"] * 6 + ["H"] * 9 + ["N"] * 2 + ["O"] * 2 + ["S"])
        assert is_cat or len(el) <= 7, (sid, el)   # anions: Cl, SO4, NO3, H2PO4, ClO4 (at most 7 atoms)
        for i in mem:
            ion[i] = "cation" if is_cat else "anion"
    sub = [None] * n

    def nearest(i, allowed):
        cand = [j for j in range(n) if sym[j] in allowed and j != i]
        return min(cand, key=lambda j: D[i, j])
    for i in range(n):
        if ion[i] == "anion":
            sub[i] = "anion"
    for i in range(n):
        if ion[i] != "cation":
            continue
        s = sym[i]
        if s == "C":
            sub[i] = "ring_C6H4"
        elif s == "S":
            sub[i] = "SO2NH2"
        elif s == "O":
            sub[i] = "SO2NH2" if sym[nearest(i, ("S", "P", "N", "Cl"))] == "S" else "?"
        elif s == "N":
            sub[i] = "NH3" if sym[nearest(i, ("C", "S"))] == "C" else "SO2NH2"
    for i in range(n):
        if ion[i] == "cation" and sym[i] == "H":
            j = nearest(i, ("C", "N", "O", "S", "P", "Cl"))
            sub[i] = "ring_C6H4" if sym[j] == "C" else sub[j]
    return ion, sub


def read_projwfc(path, state_cls, ncls):
    """Line-by-line state machine."""
    E, S, tot, psi2, kk = [], [], [], [], []
    spill = None
    cur = None
    in_psi = False
    for line in open(path):
        s = line.strip()
        if s.startswith("k =") and "==== e(" not in s:
            kk.append([float(x) for x in s[3:].split()])
            E.append([]); S.append([]); tot.append([]); psi2.append([])
            continue
        if s.startswith("==== e("):
            e = float(s.split(") =")[1].split()[0])
            E[-1].append(e)
            cur = np.zeros(ncls)
            S[-1].append(cur)
            tot[-1].append(0.0)
            in_psi = True
            continue
        if in_psi and s.startswith("|psi|^2"):
            psi2[-1].append(float(s.split("=")[1]))
            in_psi = False
            continue
        if in_psi and ("*[#" in s):
            body = s.replace("psi =", "")
            for term in body.split("+"):
                term = term.strip()
                if not term:
                    continue
                c, st = term.split("*[#")
                c = float(c)
                st = int(st.rstrip("]").strip())
                cur[state_cls[st - 1]] += c
                tot[-1][-1] += c
            continue
        if s.startswith("Spilling Parameter:"):
            spill = s.split(":")[1].strip()
    return (np.array(E), np.array(S), np.array(tot), np.array(psi2), np.array(kk), spill)


def read_header_states(path):
    out = []
    for line in open(path):
        if line.strip().startswith("state #"):
            a = int(line.split("atom")[1].split("(")[0])
            out.append(a)
        if line.startswith(" k ="):
            break
    return out


def read_wk(path):
    t = open(path).read()
    nk = int(t.split("number of k points=")[1].split()[0])
    nel = float(t.split("number of electrons")[1].split("=")[1].split()[0])
    w, kc = [], []
    for line in t.splitlines():
        if "wk =" in line and len(w) < nk:
            w.append(float(line.split("wk =")[1]))
            kc.append([float(x) for x in line.split("= (")[1].split(")")[0].split()])
    return np.array(w), np.array(kc), nel


def cumint(E, y, a, b):
    C = np.concatenate([[0.0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(E))])
    return float(np.interp(b, E, C) - np.interp(a, E, C))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--extract", required=True)
    ap.add_argument("--main", required=True)
    ap.add_argument("--out", required=True)
    A = ap.parse_args()
    M = json.load(open(A.main))
    out = {"script": "analysis/s2_20261202/pdos/check_pdos_independent.py",
           "script_md5": md5f(os.path.abspath(__file__)), "main_json_md5": md5f(A.main),
           "criteria": {"route_B_abs": 1e-3, "route_A_abs": 1e-9, "edges_eV": 1e-4, "curves_rel_to_col_max": 1e-3},
           "systems": {}}
    allok = True
    for sid in SYS:
        m = M["systems"][sid]
        r = {}
        sym, frac, cell = final_frame(os.path.join(A.root, f"results/stage1/{sid}/relax_fixedcell.out"))
        ion, sub = labels(sid, sym, frac, cell)
        r["n_atoms"] = len(sym)
        r["ion_class_mismatches"] = sum(1 for x, y in zip(ion, m["fragments"]["atom_ion_class"]) if x != y)
        r["subgroup_mismatches"] = sum(1 for x, y in zip(sub, m["fragments"]["atom_subgroup"]) if x != y)
        if sid.startswith("SA"):
            fine = ["ring_C6H4", "NH3", "SO2NH2", "anion"]
            agg = {"cation": ["ring_C6H4", "NH3", "SO2NH2"], "anion": ["anion"]}
        else:
            fine = ["K", "H2PO4"]
            agg = {"cation": ["K"], "anion": ["H2PO4"]}
        for f_ in fine:
            agg[f_] = [f_]
        # files
        if sid in ("KDP_b_ice", "KDP_c_midH"):
            d = os.path.join(A.root, f"analysis/s2_20261202/pdos/inputs/{sid}")
        else:
            d = os.path.join(A.extract, sid)
        pw = os.path.join(d, "projwfc.out")
        r["projwfc_out_md5"] = md5f(pw)
        st_atom = read_header_states(pw)
        state_cls = np.array([fine.index(sub[a - 1]) for a in st_atom])
        E, S, tot, psi2, kk, spill = read_projwfc(pw, state_cls, len(fine))
        wk, kc, nel = read_wk(os.path.join(A.root, f"results/stage2/{sid}/nscf_dos.out"))
        r["k_max_diff"] = float(np.abs(kk - kc).max())
        nocc = int(round(nel / 2))
        be = json.load(open(os.path.join(A.root, f"results/stage2/{sid}/band_edges.json")))
        pf = be["per_file"][f"results/stage2/{sid}/nscf_dos.out"]
        VBM, CBM = pf["VBM_eV"], pf["CBM_eV"]
        r["VBM_projwfc_minus_json_eV"] = float(E[:, nocc - 1].max() - VBM)
        r["CBM_projwfc_minus_json_eV"] = float(E[:, nocc].min() - CBM)
        r["spilling"] = spill
        r["spilling_equal"] = spill == m["projwfc"]["spilling_printed"]
        nb = E.shape[1]
        bidx = np.arange(nb)[None, :] + np.zeros_like(E, dtype=int)
        Wk = wk[:, None] + 0 * E
        dA = 0.0
        for W in WS:
            w = float(W)
            for side, mask in (("VB", (bidx < nocc) & (E >= VBM - w)), ("CB", (bidx >= nocc) & (E <= CBM + w))):
                for c, ix in agg.items():
                    num = np.sum(Wk[mask] * S[mask][:, [fine.index(x) for x in ix]].sum(axis=1) / tot[mask])
                    fa = float(num / Wk[mask].sum())
                    dA = max(dA, abs(fa - m["routeA"][W][side]["fraction"][c]))
        r["routeA_max_abs_diff"] = dA
        # route B
        files = sorted(f for f in os.listdir(d) if ".pdos_atm#" in f)
        Eg = None
        curves = {}
        for f in files:
            a = int(re.search(r"pdos_atm#(\d+)\(", f).group(1))
            dat = np.loadtxt(os.path.join(d, f))
            if Eg is None:
                Eg = dat[:, 0]
                curves = {x: np.zeros_like(Eg) for x in fine}
            curves[sub[a - 1]] += dat[:, 1]
        for c, ix in agg.items():
            if c not in curves:
                curves[c] = sum(curves[x] for x in ix)
        Emid = 0.5 * (VBM + CBM)
        dB = 0.0
        frB = {}
        for W in WS:
            w = float(W)
            for side, (lo, hi) in (("VB", (VBM - w, Emid)), ("CB", (Emid, CBM + w))):
                I = {c: cumint(Eg, curves[c], lo, hi) for c in agg}
                tot_ = sum(I[x] for x in fine)
                for c in agg:
                    fb = I[c] / tot_
                    frB[f"{W}_{side}_{c}"] = fb
                    dB = max(dB, abs(fb - m["routeB"]["windows"][W][side]["fraction"][c]))
        r["routeB_max_abs_diff"] = dB
        r["routeB_fractions_independent"] = frB
        # curves
        cpath = os.path.join(os.path.dirname(os.path.abspath(A.main)), "curves", f"{sid}_fragment_pdos.dat")
        cdat = np.loadtxt(cpath)
        hdr = [l for l in open(cpath) if l.startswith("# E_minus_VBM_eV")][0].split()[1:]
        keep = np.isin(np.rint((Eg - VBM) * 1e4).astype(np.int64), np.rint(cdat[:, 0] * 1e4).astype(np.int64))
        cmax = 0.0
        for c in ["cation", "anion"] + (["ring_C6H4", "NH3", "SO2NH2"] if sid.startswith("SA") else []):
            col = cdat[:, hdr.index(c)]
            ref = curves[c][keep]
            cmax = max(cmax, float(np.abs(col - ref).max() / ref.max()))
        r["curve_rows_matched"] = int(keep.sum()) == len(cdat)
        r["curves_max_rel_diff"] = cmax
        ok = (r["ion_class_mismatches"] == 0 and r["subgroup_mismatches"] == 0 and r["k_max_diff"] < 1e-6 and
              abs(r["VBM_projwfc_minus_json_eV"]) <= 1e-4 and abs(r["CBM_projwfc_minus_json_eV"]) <= 1e-4 and
              r["spilling_equal"] and dA <= 1e-9 and dB <= 1e-3 and r["curve_rows_matched"] and cmax <= 1e-3)
        r["PASS"] = bool(ok)
        allok &= ok
        out["systems"][sid] = r
        print(f"{sid}: PASS={ok} classes {r['ion_class_mismatches']}/{r['subgroup_mismatches']} A {dA:.2e} "
              f"B {dB:.2e} curves {cmax:.2e} VBM {r['VBM_projwfc_minus_json_eV']:+.1e}", flush=True)
    out["ALL_PASS"] = bool(allok)
    with open(A.out, "w") as fh:
        json.dump(out, fh, indent=1)
        fh.write("\n")
    if not allok:
        sys.exit("independent check FAILED")


if __name__ == "__main__":
    main()
