#!/usr/bin/env python3
"""pdos_fragments.py -- S2 track pdos (2 Dec 2026): fragment-resolved PDOS and PBE band-edge character for the eight
systems (KDP_a_Fdd2, KDP_b_ice, KDP_c_midH, SA_NO3, SA_H2PO4, SA_ClO4, SA_Cl, SA_SO4). Post-processing only: parsing,
sums and energy integrals of archived projwfc.x 7.5 output (no DFT, no new projwfc run).

Method (S2_DEFAULTS D-12; inventory report reports/s2_20261202/inventory/A6_pdos_inputs.md section 8):
  fragments  bonding graph of the relax_fixedcell.out final frame (= scf.in = scf.out atom order; verified):
             molecules() of analysis/pyscf_prod_20261126/check_fragments.py (ASE natural cutoffs x 1.15), loaded from
             that file after an md5 check; K excluded from the graph for KDP (monatomic cation); KDP_c_midH (mid-H):
             classes by element (K = cation; P, O, H = the H2PO4 network). Salt cation sub-groups from the same bond
             graph: ring C6H4 (6 ring C + the 4 H on ring C), NH3+ (the N bonded to a ring C + its 3 H), SO2NH2 (S, the
             2 O and the N bonded to S, the 2 H on that N). Classes are re-derived at x 1.10 and x 1.25 (must not change).
  route B    (primary) P_X(E) = sum of the ldos column of every pdos_atm file of the atoms of X (projwfc.x already
             applied its Gaussian, degauss 0.005 Ry). F_X(VB, W) = int_{VBM-W}^{Emid} P_X / int_{VBM-W}^{Emid} sum_X P_X;
             F_X(CB, W) = int_{Emid}^{CBM+W} P_X / ...; Emid = (VBM + CBM)/2; exact integrals of the piecewise-linear
             curves (trapezoid, linear interpolation at the window ends). W = 0.2, 0.5, 1.0 eV.
  route A    (check) per state (k, n) the printed Loewdin weights c_i of projwfc.out; w_X = sum_{i in X} c_i /
             sum_i c_i (printed); F_X = sum_{k,n in window} wk w_X / sum wk; wk = the first nk 'wk =' of nscf_dos.out
             (same k order, checked). Window: VB bands n <= nocc with E >= VBM - W; CB bands n > nocc with
             E <= CBM + W. Truncation residual r = |psi|^2 - sum printed c_i, reported (wk-weighted mean, max) with the
             bound r/|psi|^2 on w_X.
  energy zero  the DOS-set VBM: results/stage2/<ID>/band_edges.json per_file '.../nscf_dos.out' (never the nscf
             'Fermi energy'); checked against max_k e(nocc) of projwfc.out. The CB is complete only below
             min_k e(nbnd) (ceiling); every window must lie at least 0.5 eV below it; curves are cut at ceiling - 0.2 eV.
Outputs (in --out): pdos_fragments.json (every number at full precision, md5 of every input), curves/<ID>_fragment_
pdos.dat (figure-ready curves vs E - VBM), curves/MD5SUMS.

usage (piserver, in a mirror holding the repo-relative input paths):
  ~/.venvs/sulfa/bin/python -I pdos_fragments.py --root MIRROR --out OUTDIR
"""
import argparse
import hashlib
import importlib.util
import io
import json
import os
import platform
import re
import sys
import tarfile
from collections import Counter

import numpy as np
import ase
from ase.io import read
from ase.neighborlist import NeighborList, natural_cutoffs

REL = "analysis/s2_20261202/pdos"
CF_PATH, CF_MD5 = "analysis/pyscf_prod_20261126/check_fragments.py", "b6ac0c055281f39d1a604c80ac408af2"
SYSTEMS = ["KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH", "SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4"]
SALTS = ["SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4"]
WINDOWS = [0.2, 0.5, 1.0]
CATION = Counter({"C": 6, "H": 9, "N": 2, "O": 2, "S": 1})
H2PO4 = Counter({"H": 2, "P": 1, "O": 4})
ANION = {"SA_Cl": Counter({"Cl": 1}), "SA_SO4": Counter({"S": 1, "O": 4}), "SA_NO3": Counter({"N": 1, "O": 3}),
         "SA_H2PO4": H2PO4, "SA_ClO4": Counter({"Cl": 1, "O": 4})}
ION_COUNTS = {"SA_Cl": (8, 8), "SA_SO4": (8, 4), "SA_NO3": (2, 2), "SA_H2PO4": (2, 2), "SA_ClO4": (2, 2),
              "KDP_a_Fdd2": (2, 2), "KDP_b_ice": (4, 4), "KDP_c_midH": (2, 2)}
# Inputs with their md5 (A6 inventory tables, re-checked on the Pi on 2 Dec 2026). Tarballs: repo, git-tracked.
TAR_MD5 = {"KDP_a_Fdd2": "b50e419ace8290a29a39bf06637eb140", "SA_NO3": "7ad0b2fa386da2417e71c2ca74e1c524",
           "SA_H2PO4": "53de281e5d2e87244a94685baac4079a", "SA_ClO4": "de46f4e3bf4b69c4862a6d2e841bb97e",
           "SA_Cl": "1a42b51ffc41d7be5b550f5c65f88a00", "SA_SO4": "348b488e89fbe6205f30d346ad221117"}
# projwfc.out md5 = the copy in the archived run directory of each system (md5 taken on the Pi, 2 Dec 2026)
PROJWFC_MD5 = {"KDP_a_Fdd2": "cbed04a72db95ff2552c417d801ecedb", "KDP_b_ice": "73cb8a7134dd626a9127fd59cd531f09",
               "KDP_c_midH": "17ab9e5b182aecf9fd310edc29029dc0", "SA_NO3": "a4ba8c41e81b47e3eca06e4022043ac2",
               "SA_H2PO4": "266951049a52c878365d331835009c5a", "SA_ClO4": "3fd7f1b3c53e9be73d5c9202ca5c6ff9",
               "SA_Cl": "56c770dc7d375d3914c858c7d4f88bc8", "SA_SO4": "2b5a30044fcaeee94d8b7f81eb30b6db"}
RUN_DIR = {"KDP_a_Fdd2": ("snlo-r1", "/root/sulfa-nlo-archive/r1_final/runs/KDP_a_Fdd2/02_qe_electronic"),
           "KDP_b_ice": ("snlo-v1", "/root/sulfa-nlo-archive/v1_runs/KDP_b_ice/02_qe_electronic"),
           "KDP_c_midH": ("snlo-v1", "/root/sulfa-nlo-archive/v1_runs/KDP_c_midH/02_qe_electronic"),
           "SA_NO3": ("snlo-v1", "/root/sulfa-nlo-archive/v1_final/runs/SA_NO3/02_qe_electronic"),
           "SA_H2PO4": ("snlo-r1", "/root/sulfa-nlo-archive/r1_final/runs/SA_H2PO4/02_qe_electronic"),
           "SA_ClO4": ("snlo-v1", "/root/sulfa-nlo-archive/v1_final/runs/SA_ClO4/02_qe_electronic"),
           "SA_Cl": ("snlo-v1", "/root/sulfa-nlo-archive/v1_final/runs/SA_Cl/02_qe_electronic"),
           "SA_SO4": ("snlo-r1", "/root/sulfa-nlo-archive/r1_final/runs/SA_SO4/02_qe_electronic")}
RY_EV = 13.605693122994
EDGE_TOL_EV = 1e-4       # band_edges.json (4 decimals) vs projwfc e(n) (5 decimals)
EDGE_SET_EV = 1e-3       # states within 1 meV of an edge form the edge-state set (route A)
CURVE_MARGIN_EV = 0.2    # curves cut at ceiling - 0.2 eV (Gaussian tails of the missing bands above nbnd)


def md5b(b):
    return hashlib.md5(b).hexdigest()


class Src:
    """Reads inputs as bytes and records md5s."""

    def __init__(self, root):
        self.root, self.md5 = root, {}

    def file(self, rel, expect=None):
        b = open(os.path.join(self.root, rel), "rb").read()
        m = md5b(b)
        if expect is not None and m != expect:
            sys.exit(f"STOP: md5 {rel} = {m}, expected {expect}")
        self.md5[rel] = m
        return b

    def tar_members(self, rel, expect):
        b = self.file(rel, expect)
        out = {}
        with tarfile.open(fileobj=io.BytesIO(b), mode="r:gz") as tf:
            for m in tf.getmembers():
                if m.isfile():
                    out[m.name.split("/")[-1]] = tf.extractfile(m).read()
        return out


def load_cf(root):
    p = os.path.join(root, CF_PATH)
    if md5b(open(p, "rb").read()) != CF_MD5:
        sys.exit("STOP: check_fragments.py md5 differs")
    spec = importlib.util.spec_from_file_location("check_fragments", p)
    cf = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cf)
    return cf


# ------------------------------------------------------------------ geometry and fragments
def max_pos_diff(a, b):
    assert a.get_chemical_symbols() == b.get_chemical_symbols()
    d = a.get_scaled_positions() - b.get_scaled_positions()
    d -= np.round(d)
    return float(np.abs(d @ a.cell.array).max()), float(np.abs(a.cell.array - b.cell.array).max())


def classes(cf, at, sid, mult):
    """Per atom: (ion class, sub-group, ion index). Salts: cation/anion; sub-groups ring_C6H4/NH3/SO2NH2/anion.
    KDP: K/H2PO4 (K excluded from the graph); KDP_c_midH: by element."""
    sym = at.get_chemical_symbols()
    n = len(at)
    ion, sub, idx = [None] * n, [None] * n, [-1] * n
    info = {}
    if sid == "KDP_c_midH":
        for i, s in enumerate(sym):
            ion[i] = "cation" if s == "K" else "anion"
            sub[i] = "K" if s == "K" else "H2PO4"
        groups, _, _ = cf.molecules(at[[i for i in range(n) if sym[i] != "K"]], mult=mult)
        noK = [i for i in range(n) if sym[i] != "K"]
        info["graph_fragments_without_K"] = sorted(Counter(
            "".join(f"{e}{c}" for e, c in sorted(Counter(sym[noK[j]] for j in g).items())) for g in groups).items())
        return ion, sub, idx, info
    if sid.startswith("KDP"):
        noK = [i for i in range(n) if sym[i] != "K"]
        groups, _, _ = cf.molecules(at[noK], mult=mult)
        for gi, g in enumerate(groups):
            c = Counter(sym[noK[j]] for j in g)
            if c != H2PO4:
                raise AssertionError(f"{sid} x{mult}: fragment {dict(c)} is not H2PO4")
            for j in g:
                ion[noK[j]], sub[noK[j]], idx[noK[j]] = "anion", "H2PO4", gi
        for k, i in enumerate(i for i in range(n) if sym[i] == "K"):
            ion[i], sub[i], idx[i] = "cation", "K", len(groups) + k
        assert (sum(1 for s in sym if s == "K"), len(groups)) == ION_COUNTS[sid], sid
        return ion, sub, idx, info
    groups, mol, _ = cf.molecules(at, mult=mult)
    nl = NeighborList(natural_cutoffs(at, mult=mult), self_interaction=False, bothways=True, skin=0.0)
    nl.update(at)
    nb = [sorted(set(int(j) for j in nl.get_neighbors(i)[0])) for i in range(n)]
    ncat = nan = 0
    for gi, g in enumerate(groups):
        c = Counter(sym[i] for i in g)
        if c == CATION:
            ncat += 1
            for i in g:
                ion[i], idx[i] = "cation", gi
            ring = {i for i in g if sym[i] == "C"}
            S = [i for i in g if sym[i] == "S"]
            assert len(S) == 1
            S = S[0]
            nS = [j for j in nb[S] if sym[j] == "N"]
            oS = [j for j in nb[S] if sym[j] == "O"]
            nC = [i for i in g if sym[i] == "N" and any(sym[j] == "C" for j in nb[i])]
            assert len(nS) == 1 and len(oS) == 2 and len(nC) == 1 and nS[0] != nC[0], (sid, gi)
            for i in g:
                if sym[i] == "C":
                    sub[i] = "ring_C6H4"
                elif sym[i] == "H":
                    hb = nb[i]
                    assert len(hb) == 1, (sid, i, hb)
                    sub[i] = ("ring_C6H4" if hb[0] in ring else "NH3" if hb[0] == nC[0] else
                              "SO2NH2" if hb[0] == nS[0] else None)
                elif i == nC[0]:
                    sub[i] = "NH3"
                elif i in (S, nS[0], *oS):
                    sub[i] = "SO2NH2"
            cs = Counter((sub[i], sym[i]) for i in g)
            assert cs == Counter({("ring_C6H4", "C"): 6, ("ring_C6H4", "H"): 4, ("NH3", "N"): 1, ("NH3", "H"): 3,
                                  ("SO2NH2", "S"): 1, ("SO2NH2", "O"): 2, ("SO2NH2", "N"): 1,
                                  ("SO2NH2", "H"): 2}), (sid, gi, cs)
        elif c == ANION[sid]:
            nan += 1
            for i in g:
                ion[i], sub[i], idx[i] = "anion", "anion", gi
        else:
            raise AssertionError(f"{sid} x{mult}: fragment {dict(c)}")
    assert (ncat, nan) == ION_COUNTS[sid], (sid, ncat, nan)
    assert None not in ion and None not in sub
    return ion, sub, idx, info


# ------------------------------------------------------------------ projwfc.out (route A)
RX_STATE = re.compile(r"state #\s*(\d+): atom\s+(\d+) \((\w+)\s*\), wfc\s+(\d+) \(l=(\d) m=\s*(\d+)\)")
RX_K = re.compile(r"^ k =\s+(\S+)\s+(\S+)\s+(\S+)\s*$", re.M)
RX_E = re.compile(r"==== e\(\s*(\d+)\) =\s+(\S+) eV ====")
RX_C = re.compile(r"(\d+\.\d+)\*\[#\s*(\d+)\]")
RX_P2 = re.compile(r"\|psi\|\^2 = (\S+)")


def parse_projwfc(text, cls_of_state, ncls):
    head = text.split(" k = ")[0]
    sizes = {k: int(re.search(rf"{k}\s*=\s*(\d+)", head).group(1)) for k in ("natomwfc", "nbnd", "nkstot")}
    states = [(int(a), int(b), c, int(w), int(l), int(m)) for a, b, c, w, l, m in RX_STATE.findall(head)]
    assert [s[0] for s in states] == list(range(1, sizes["natomwfc"] + 1))
    kpos = [m for m in RX_K.finditer(text)]
    assert len(kpos) == sizes["nkstot"], (len(kpos), sizes)
    nk, nb = sizes["nkstot"], sizes["nbnd"]
    E = np.zeros((nk, nb))
    S = np.zeros((nk, nb, ncls))
    tot = np.zeros((nk, nb))
    psi2 = np.zeros((nk, nb))
    kc = np.zeros((nk, 3))
    ends = [m.start() for m in kpos[1:]] + [text.index("Lowdin Charges:")]
    for ik, (m, end) in enumerate(zip(kpos, ends)):
        kc[ik] = [float(x) for x in m.groups()]
        blk = text[m.end():end]
        parts = RX_E.split(blk)[1:]
        assert len(parts) == 3 * nb, (ik, len(parts))
        for j in range(nb):
            n, e, body = int(parts[3 * j]), float(parts[3 * j + 1]), parts[3 * j + 2]
            assert n == j + 1
            E[ik, j] = e
            cs = RX_C.findall(body)
            c = np.array([float(x) for x, _ in cs])
            st = np.array([int(y) for _, y in cs], int)
            S[ik, j] = np.bincount(cls_of_state[st - 1], weights=c, minlength=ncls)
            tot[ik, j] = c.sum()
            p2 = RX_P2.findall(body)
            assert len(p2) == 1, (ik, j)
            psi2[ik, j] = float(p2[0])
    tail = text.split("Lowdin Charges:")[-1]
    spill = re.search(r"Spilling Parameter:\s+(\S+)", tail).group(1)
    mm = re.search(r"ngauss,degauss=\s+(\S+)\s+(\S+)", text)
    return {"sizes": sizes, "states": states, "E": E, "S": S, "tot": tot, "psi2": psi2, "k_cart": kc,
            "spilling_str": spill, "ngauss": int(mm.group(1)), "degauss_Ry": float(mm.group(2))}


def parse_nscf(text):
    nk = int(re.search(r"number of k points=\s+(\d+)", text).group(1))
    rx = re.compile(r"k\(\s*\d+\) = \(\s*(\S+)\s+(\S+)\s+(\S+)\), wk =\s+(\S+)")
    allk = rx.findall(text)
    assert len(allk) >= nk
    first = np.array([[float(x) for x in r] for r in allk[:nk]])
    nel = float(re.search(r"number of electrons\s*=\s*(\S+)", text).group(1))
    nbnd = int(re.search(r"number of Kohn-Sham states=\s*(\d+)", text).group(1))
    fermi = re.findall(r"the Fermi energy is\s+(\S+) ev", text)
    return {"nk": nk, "k_cart": first[:, :3], "wk": first[:, 3], "nelec": nel, "nbnd": nbnd,
            "fermi_printed_eV": float(fermi[-1]) if fermi else None}


# ------------------------------------------------------------------ pdos files (route B)
RX_ATM = re.compile(r"\.pdos_atm#(\d+)\((\w+)\)_wfc#(\d+)\((\w)\)$")


def parse_pdos(b):
    lines = b.decode().splitlines()
    assert lines[0].lstrip().startswith("#")
    a = np.array(" ".join(lines[1:]).split(), float)
    ncol = len(lines[1].split())
    return a.reshape(-1, ncol)


def integ(E, y, a, b):
    """Exact integral over [a, b] of the piecewise-linear curve through (E, y)."""
    assert E[0] <= a < b <= E[-1]
    ya, yb = np.interp(a, E, y), np.interp(b, E, y)
    inside = (E > a) & (E < b)
    x = np.concatenate([[a], E[inside], [b]])
    v = np.concatenate([[ya], y[inside], [yb]])
    return float(np.sum(0.5 * (v[1:] + v[:-1]) * np.diff(x)))


# ------------------------------------------------------------------ per system
def run_system(root, sid, cf, outdir):
    src = Src(root)
    rec = {"system": sid}
    if sid in TAR_MD5:
        tar_rel = f"results/stage2/{sid}/pdos_projwfc.tar.gz"
        mem = src.tar_members(tar_rel, TAR_MD5[sid])
        rec["pdos_source"] = {"kind": "tarball", "path": tar_rel, "md5": TAR_MD5[sid],
                              "members_md5": {k: md5b(v) for k, v in sorted(mem.items())}}
    else:
        base = f"{REL}/inputs/{sid}"
        sums = {}
        for l in src.file(f"{REL}/inputs/MD5SUMS").decode().splitlines():
            m5, p = l.split("  ", 1)
            sums[p] = m5
        mem = {}
        for p, m5 in sums.items():
            if p.startswith(sid + "/"):
                name = p.split("/", 1)[1]
                if name == "projwfc.out" or ".pdos." in name or name == "nscf_dos.out":
                    mem[name] = src.file(f"{base}/{name}", m5)
        rec["pdos_source"] = {"kind": "copied loose files", "path": base, "md5sums": f"{REL}/inputs/MD5SUMS",
                              "md5sums_md5": src.md5[f"{REL}/inputs/MD5SUMS"],
                              "members_md5": {k: md5b(v) for k, v in sorted(mem.items())}}
    rec["origin"] = {"vm": RUN_DIR[sid][0], "run_dir": f"{RUN_DIR[sid][0]}:/data/runs/{sid}/02_qe_electronic",
                     "archive_copy": RUN_DIR[sid][1]}
    pw = mem["projwfc.out"]
    if md5b(pw) != PROJWFC_MD5[sid]:
        sys.exit(f"STOP: {sid} projwfc.out md5 {md5b(pw)} != archived run-dir copy {PROJWFC_MD5[sid]}")
    rec["projwfc_out_md5"] = md5b(pw)
    # geometry: relax final frame = scf.in = scf.out (symbols, positions, cell)
    p_rel = f"results/stage1/{sid}/relax_fixedcell.out"
    p_in = f"systems/{sid}/02_qe_electronic/scf.in"
    p_so = f"results/stage2/{sid}/scf.out"
    for p in (p_rel, p_in, p_so):
        src.file(p)
    at = read(os.path.join(root, p_rel), format="espresso-out", index=-1)
    a_in = read(os.path.join(root, p_in), format="espresso-in")
    a_so = read(os.path.join(root, p_so), format="espresso-out", index=-1)
    dpos_in, dcell_in = max_pos_diff(at, a_in)
    dpos_so, dcell_so = max_pos_diff(at, a_so)
    assert dpos_in < 1e-6 and dcell_in < 1e-4 and dpos_so < 1e-4 and dcell_so < 1e-4, (sid, dpos_in, dcell_in,
                                                                                         dpos_so, dcell_so)
    sym = at.get_chemical_symbols()
    nat = len(at)
    rec["geometry"] = {"relax_fixedcell_out": p_rel, "natoms": nat, "formula": at.get_chemical_formula(),
                       "max_pos_diff_A_vs_scf_in": dpos_in, "max_cell_diff_A_vs_scf_in": dcell_in,
                       "max_pos_diff_A_vs_scf_out": dpos_so, "max_cell_diff_A_vs_scf_out": dcell_so}
    # fragments
    ion, sub, idx, info = classes(cf, at, sid, 1.15)
    sens = {}
    for mlt in (1.10, 1.25):
        try:
            i2, s2, _, inf2 = classes(cf, at, sid, mlt)
            sens[f"x{mlt:.2f}"] = {"same_classes": (i2 == ion and s2 == sub), **inf2}
        except AssertionError as e:
            sens[f"x{mlt:.2f}"] = {"same_classes": False, "error": str(e)}
    if sid != "KDP_c_midH":
        assert all(v["same_classes"] for v in sens.values()), (sid, sens)
    subs = ["ring_C6H4", "NH3", "SO2NH2", "anion"] if sid in SALTS else ["K", "H2PO4"]
    cls = {"cation": [i for i in range(nat) if ion[i] == "cation"], "anion": [i for i in range(nat) if ion[i] == "anion"]}
    for s_ in subs:
        cls[s_] = [i for i in range(nat) if sub[i] == s_]
    fine = subs  # disjoint, cover all atoms
    assert sorted(i for s_ in fine for i in cls[s_]) == list(range(nat))
    rec["fragments"] = {
        "method": ("by element (K = cation; P, O, H = H2PO4 network)" if sid == "KDP_c_midH" else
                   "bonding graph, molecules() of check_fragments.py, ASE natural cutoffs x 1.15" +
                   (", K excluded from the graph" if sid.startswith("KDP") else "")),
        "n_cation": ION_COUNTS[sid][0], "n_anion": ION_COUNTS[sid][1],
        "class_counts_by_element": {c: dict(sorted(Counter(sym[i] for i in cls[c]).items())) for c in cls},
        "atom_ion_class": ion, "atom_subgroup": sub, "atom_ion_index": idx,
        "cutoff_sensitivity": sens, **info}
    # projwfc.out header: state -> atom -> element; state -> fine class
    hdr = pw.decode()
    pre = hdr.split(" k = ")[0]
    st = [(int(a), int(b), c) for a, b, c, *_ in RX_STATE.findall(pre)]
    assert all(sym[a - 1] == el for _, a, el in st), sid
    assert sorted({a for _, a, _ in st}) == list(range(1, nat + 1))
    fidx = {s_: k for k, s_ in enumerate(fine)}
    cls_of_state = np.array([fidx[sub[a - 1]] for _, a, _ in st], int)
    P = parse_projwfc(hdr, cls_of_state, len(fine))
    nscf_rel = f"results/stage2/{sid}/nscf_dos.out"
    nscf_b = src.file(nscf_rel)
    if "nscf_dos.out" in mem:
        assert md5b(mem["nscf_dos.out"]) == md5b(nscf_b), sid
    N = parse_nscf(nscf_b.decode())
    nk, nb = P["sizes"]["nkstot"], P["sizes"]["nbnd"]
    assert N["nk"] == nk and N["nbnd"] == nb
    dk = float(np.abs(N["k_cart"] - P["k_cart"]).max())
    assert dk < 1e-6, (sid, dk)
    wk = N["wk"]
    assert abs(wk.sum() - 2.0) < 1e-5, wk.sum()
    nocc = int(round(N["nelec"] / 2))
    be_rel = f"results/stage2/{sid}/band_edges.json"
    be = json.loads(src.file(be_rel))
    pf = be["per_file"][nscf_rel]
    assert be["nocc"] == nocc
    VBM, CBM = float(pf["VBM_eV"]), float(pf["CBM_eV"])
    E = P["E"]
    vbm_p, cbm_p = float(E[:, nocc - 1].max()), float(E[:, nocc].min())
    assert abs(vbm_p - VBM) <= EDGE_TOL_EV and abs(cbm_p - CBM) <= EDGE_TOL_EV, (sid, vbm_p, VBM, cbm_p, CBM)
    ceiling = float(E[:, nb - 1].min())
    Emid = 0.5 * (VBM + CBM)
    assert CBM + max(WINDOWS) + 0.5 < ceiling, (sid, CBM, ceiling)
    kmesh = None
    nin = open(os.path.join(root, f"systems/{sid}/02_qe_electronic/nscf_dos.in")).read()
    src.file(f"systems/{sid}/02_qe_electronic/nscf_dos.in")
    mk = re.search(r"K_POINTS\s*\{?\s*automatic\s*\}?\s*\n\s*(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)", nin)
    kmesh = [int(x) for x in mk.groups()]
    rec["edges"] = {"band_edges_json": be_rel, "VBM_eV": VBM, "CBM_eV": CBM, "gap_dos_set_eV": CBM - VBM,
                    "E_mid_eV": Emid, "VBM_projwfc_eV": vbm_p, "CBM_projwfc_eV": cbm_p,
                    "union_VBM_eV": be["union"]["VBM_eV"], "union_CBM_eV": be["union"]["CBM_eV"],
                    "union_gap_eV": be["union"]["gap_eV"], "CB_ceiling_min_k_e_nbnd_eV": ceiling,
                    "CB_ceiling_minus_CBM_eV": ceiling - CBM, "nscf_fermi_printed_eV_not_used": N["fermi_printed_eV"]}
    rec["projwfc"] = {"natomwfc": P["sizes"]["natomwfc"], "nbnd": nb, "nkstot": nk, "nocc": nocc,
                      "nelec": N["nelec"], "ngauss": P["ngauss"], "degauss_Ry": P["degauss_Ry"],
                      "degauss_eV": P["degauss_Ry"] * RY_EV, "spilling_printed": P["spilling_str"],
                      "nscf_dos_out": nscf_rel, "k_mesh_nscf_dos_in": kmesh, "max_k_diff_vs_nscf": dk,
                      "sum_wk": float(wk.sum())}
    # ---------------- route A
    S, tot, psi2 = P["S"], P["tot"], P["psi2"]
    res = psi2 - tot
    # projwfc.x's spilling = 1 - k-weighted mean of |psi|^2 over the occupied bands (checked from the printed |psi|^2)
    spill_re = float(1.0 - np.sum(wk[:, None] * psi2[:, :nocc]) / (nocc * wk.sum()))
    assert abs(spill_re - float(P["spilling_str"])) <= 2e-4, (sid, spill_re, P["spilling_str"])
    rec["projwfc"]["spilling_recomputed_occupied_from_printed_psi2"] = spill_re
    rec["projwfc"]["one_minus_mean_psi2_all_bands_from_printed"] = float(
        1.0 - np.sum(wk[:, None] * psi2) / (nb * wk.sum()))
    W2 = np.broadcast_to(wk[:, None], E.shape)
    band = np.broadcast_to(np.arange(nb)[None, :], E.shape)
    agg = {"cation": [fidx[s_] for s_ in fine if s_ in (("ring_C6H4", "NH3", "SO2NH2") if sid in SALTS else ("K",))],
           "anion": [fidx[s_] for s_ in fine if s_ in (("anion",) if sid in SALTS else ("H2PO4",))]}
    for s_ in fine:
        agg[s_] = [fidx[s_]]

    def fracA(mask):
        w = W2[mask]
        sS, st_, r, p2 = S[mask], tot[mask], res[mask], psi2[mask]
        out = {"n_states": int(mask.sum()), "n_k": int(mask.any(axis=1).sum()), "sum_wk": float(w.sum())}
        out["fraction"] = {c: float(np.sum(w * sS[:, ix].sum(axis=1) / st_) / w.sum()) for c, ix in agg.items()}
        out["fraction_unnormalised_printed_weight"] = {c: float(np.sum(w * sS[:, ix].sum(axis=1)) / np.sum(w * st_))
                                                       for c, ix in agg.items()}
        out["trunc_residual_wmean"] = float(np.sum(w * r) / w.sum())
        out["trunc_residual_max"] = float(r.max())
        out["trunc_bound_r_over_psi2_wmean"] = float(np.sum(w * r / p2) / w.sum())
        out["trunc_bound_r_over_psi2_max"] = float((r / p2).max())
        out["psi2_min"], out["psi2_max"] = float(p2.min()), float(p2.max())
        return out

    rA = {}
    for W in WINDOWS:
        vb = (band < nocc) & (E >= VBM - W)
        cb = (band >= nocc) & (E <= CBM + W)
        rA[f"{W:.1f}"] = {"VB": fracA(vb), "CB": fracA(cb)}
    rA["all_states_trunc_residual_max"] = float(res.max())
    # edge states and the nearest state of the other majority fragment (route A; JSON diagnostics only)
    wcat = S[:, :, agg["cation"]].sum(axis=2) / tot

    def edge(kind):
        if kind == "VB":
            m_edge = (band < nocc) & (E >= vbm_p - EDGE_SET_EV)
        else:
            m_edge = (band >= nocc) & (E <= cbm_p + EDGE_SET_EV)
        w = W2[m_edge]
        fc = float(np.sum(w * wcat[m_edge]) / w.sum())
        maj = "cation" if fc > 0.5 else "anion"
        other = (wcat <= 0.5) if maj == "cation" else (wcat > 0.5)
        if kind == "VB":
            mo = (band < nocc) & other
            eo = float(E[mo].max()) if mo.any() else None
            off = (vbm_p - eo) if eo is not None else None
        else:
            mo = (band >= nocc) & other
            eo = float(E[mo].min()) if mo.any() else None
            off = (eo - cbm_p) if eo is not None else None
        ks = sorted({int(k) for k in np.nonzero(m_edge)[0]})
        return {"edge_set_tol_eV": EDGE_SET_EV, "n_states": int(m_edge.sum()), "k_index_1based": [k + 1 for k in ks],
                "k_cart_2pi_over_alat": [P["k_cart"][k].tolist() for k in ks],
                "cation_fraction_routeA": fc, "majority": maj,
                "nearest_other_majority_state_E_eV": eo, "offset_from_edge_eV": off}

    rA["edge_state_VBM"] = edge("VB")
    rA["edge_state_CBM"] = edge("CB")
    rec["routeA"] = rA
    # ---------------- route B
    atm = {}
    Egrid = None
    nfiles = 0
    per_atom = np.zeros(0)
    for name in sorted(mem):
        m = RX_ATM.search(name)
        if not m:
            continue
        a, el = int(m.group(1)), m.group(2)
        assert sym[a - 1] == el, (sid, name)
        arr = parse_pdos(mem[name])
        if Egrid is None:
            Egrid = arr[:, 0].copy()
            per_atom = np.zeros((nat, len(Egrid)))
        assert np.array_equal(arr[:, 0], Egrid), name
        per_atom[a - 1] += arr[:, 1]
        atm.setdefault(a, 0)
        atm[a] += 1
        nfiles += 1
    assert sorted(atm) == list(range(1, nat + 1)), sid
    tot_name = [k for k in mem if k.endswith(".pdos_tot")]
    assert len(tot_name) == 1
    T = parse_pdos(mem[tot_name[0]])
    assert np.array_equal(T[:, 0], Egrid)
    dos_tot, pdos_tot = T[:, 1], T[:, 2]
    psum = per_atom.sum(axis=0)
    chk = float(np.abs(psum - pdos_tot).max() / pdos_tot.max())
    curves = {c: per_atom[ix].sum(axis=0) for c, ix in cls.items()}
    dE = float(np.round(Egrid[1] - Egrid[0], 6))
    assert np.allclose(np.diff(Egrid), dE, atol=1.5e-3), sid
    rB = {}
    for W in WINDOWS:
        win = {"VB": (VBM - W, Emid), "CB": (Emid, CBM + W)}
        rB[f"{W:.1f}"] = {}
        for side, (lo, hi) in win.items():
            I = {c: integ(Egrid, y, lo, hi) for c, y in curves.items()}
            Itot = sum(I[s_] for s_ in fine)
            assert abs(Itot - (I["cation"] + I["anion"])) < 1e-9 * max(1.0, Itot)
            Idos = integ(Egrid, dos_tot, lo, hi)
            rB[f"{W:.1f}"][side] = {"window_eV": [lo, hi], "integral_states": I, "integral_projected_sum": Itot,
                                    "integral_total_dos": Idos, "projected_over_total": Itot / Idos,
                                    "fraction": {c: I[c] / Itot for c in curves}}
    rec["routeB"] = {"n_pdos_atm_files": nfiles, "pdos_tot_member": tot_name[0], "grid_step_eV": dE,
                     "grid_eV": [float(Egrid[0]), float(Egrid[-1]), len(Egrid)],
                     "sum_atm_ldos_vs_pdos_tot_max_rel": chk, "windows": rB}
    # A - B at every W
    rec["routeA_minus_routeB"] = {f"{W:.1f}": {side: {c: rA[f"{W:.1f}"][side]["fraction"][c] -
                                                       rB[f"{W:.1f}"][side]["fraction"][c] for c in agg}
                                               for side in ("VB", "CB")} for W in WINDOWS}
    # ---------------- figure-ready curves (relative to the DOS-set VBM; cut at ceiling - 0.2 eV)
    keep = Egrid <= ceiling - CURVE_MARGIN_EV
    cols = ["E_minus_VBM_eV", "dos_total", "pdos_projected_sum", "cation", "anion"] + (
        ["ring_C6H4", "NH3", "SO2NH2"] if sid in SALTS else [])
    data = [Egrid - VBM, dos_tot, psum, curves["cation"], curves["anion"]] + (
        [curves["ring_C6H4"], curves["NH3"], curves["SO2NH2"]] if sid in SALTS else [])
    buf = io.StringIO()
    buf.write(f"# {sid}: fragment-resolved PBE PDOS (QE 7.5 projwfc.x Loewdin pdos_atm ldos summed by fragment; "
              f"Gaussian degauss {P['degauss_Ry']} Ry = {P['degauss_Ry'] * RY_EV:.4f} eV applied by projwfc.x; "
              f"grid step {dE} eV)\n")
    buf.write(f"# units: states/eV per cell, spin-summed; cell = {ION_COUNTS[sid][0]} cation + {ION_COUNTS[sid][1]} "
              f"anion ({at.get_chemical_formula()}, {nat} atoms)\n")
    buf.write(f"# energy zero: DOS-set VBM {VBM:.4f} eV ({be_rel} per_file {nscf_rel}, md5 {src.md5[be_rel]}); "
              f"DOS-set CBM at E - VBM = {CBM - VBM:.4f} eV; never the nscf 'Fermi energy'\n")
    buf.write(f"# CB complete only below min_k e(nbnd) = {ceiling:.5f} eV (E - VBM = {ceiling - VBM:.4f}); rows "
              f"above E - VBM = {ceiling - VBM - CURVE_MARGIN_EV:.4f} eV are omitted\n")
    srcdesc = (f"{rec['pdos_source']['path']} (md5 {TAR_MD5[sid]})" if sid in TAR_MD5 else
               f"{rec['pdos_source']['path']}/ (inputs/MD5SUMS md5 {rec['pdos_source']['md5sums_md5']})")
    buf.write(f"# source: {nfiles} pdos_atm files + {tot_name[0]} of {srcdesc}; origin {rec['origin']['run_dir']}; "
              f"projwfc.out md5 {PROJWFC_MD5[sid]}\n")
    buf.write(f"# fragments: {rec['fragments']['method']}; dos_total = column 2 (dos) of {tot_name[0]}; "
              f"pdos_projected_sum = sum of the ldos of all atoms (= its column 3 to the print precision); "
              f"cation + anion = pdos_projected_sum\n")
    if sid in SALTS:
        buf.write("# cation = ring_C6H4 + NH3 + SO2NH2 (6 ring C + 4 H on ring C; N on ring C + 3 H; S + 2 O + N on "
                  "S + 2 H on that N)\n")
    buf.write("# " + " ".join(cols) + "\n")
    for row in zip(*[d[keep] for d in data]):
        buf.write(f"{row[0]:.4f} " + " ".join(f"{v:.4e}" for v in row[1:]) + "\n")
    cname = f"{sid}_fragment_pdos.dat"
    cb = buf.getvalue().encode()
    with open(os.path.join(outdir, "curves", cname), "wb") as fh:
        fh.write(cb)
    rec["curve_file"] = {"path": f"{REL}/out/curves/{cname}", "md5": md5b(cb), "columns": cols,
                         "n_rows": int(keep.sum()), "E_minus_VBM_range_eV": [float((Egrid - VBM)[keep][0]),
                                                                             float((Egrid - VBM)[keep][-1])]}
    rec["inputs_md5"] = dict(sorted(src.md5.items()))
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--systems", nargs="*", default=SYSTEMS)
    A = ap.parse_args()
    os.makedirs(os.path.join(A.out, "curves"), exist_ok=True)
    cf = load_cf(A.root)
    me = os.path.abspath(__file__)
    res = {"script": f"{REL}/pdos_fragments.py", "script_md5": md5b(open(me, "rb").read()),
           "check_fragments": {"path": CF_PATH, "md5": CF_MD5},
           "env": {"python": platform.python_version(), "numpy": np.__version__, "ase": ase.__version__,
                   "machine": platform.machine(), "host": platform.node()},
           "windows_eV": WINDOWS, "edge_tol_eV": EDGE_TOL_EV, "curve_margin_eV": CURVE_MARGIN_EV, "systems": {}}
    for sid in A.systems:
        res["systems"][sid] = run_system(A.root, sid, cf, A.out)
        r = res["systems"][sid]
        b, a = r["routeB"]["windows"]["0.5"], r["routeA"]["0.5"]
        print(f"{sid}: VB0.5 B cat {b['VB']['fraction']['cation']:.4f} A {a['VB']['fraction']['cation']:.4f} | "
              f"CB0.5 B cat {b['CB']['fraction']['cation']:.4f} A {a['CB']['fraction']['cation']:.4f} | "
              f"spill {r['projwfc']['spilling_printed']}", flush=True)
    lines = []
    for sid in A.systems:
        cf_ = res["systems"][sid]["curve_file"]
        lines.append(f"{cf_['md5']}  {os.path.basename(cf_['path'])}\n")
    with open(os.path.join(A.out, "curves", "MD5SUMS"), "w") as fh:
        fh.writelines(lines)
    with open(os.path.join(A.out, "pdos_fragments.json"), "w") as fh:
        json.dump(res, fh, indent=1)
        fh.write("\n")


if __name__ == "__main__":
    main()
