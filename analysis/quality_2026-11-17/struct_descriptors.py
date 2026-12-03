#!/usr/bin/env python3
"""Structural descriptors of the five 4-sulfamoylanilinium salts (and KDP_a for packing) from the relaxed geometries
used for the optics (systems/<ID>/03_abinit_optics/gs.abi = PBE+D3(BJ) fixed-cell relax, results/stage1/<ID>/
relax_fixedcell.out; calculation frame x || a, y || b, z = x cross y). Lane 1d, 17 Nov 2026; no new compute.

Molecules: periodic covalent connectivity (Cordero 2008 covalent radii + 0.40 A; K+ never bonded), unwrapped across
cells. Cation = C6H9N2O2S+ (H3N+-C6H4-SO2NH2); anions NO3-, H2PO4-, ClO4-, Cl-, SO4 2-. Checked against the formula.
Per cation:
  CT axis u = unit vector N(ammonium) -> S (para axis of the push-pull cation; the dipole of a charged ion depends on
    the origin, so the geometric charge-transfer axis is used as the dipole/beta axis); also C(ipso-N) -> C(ipso-S) and
    the angle between the two; ring normal from the SVD of the six ring C atoms.
  Polar reference: point group 2 (SA_ClO4, 2 || b): the b axis; point group m (SA_NO3 Cc, SA_H2PO4 Pc; mirror _|_ b):
    the polar plane a-c; angle of u to the mirror plane and its azimuth from a toward z in that plane. Centrosymmetric
    mmm (SA_Cl Pccn, SA_SO4 Pbcn): no polar axis (the oriented-gas tensor vanishes; checked).
Oriented-gas (Zyss & Oudar, Phys. Rev. A 26, 2028 (1982)) geometric tensor for 1D charge-transfer units:
    F_IJK = (1/Z_cat) sum_s u_I u_J u_K  (= d_IJK / (N b_zzz f-factors) of the oriented-gas model)
  polar reference p = <u>/|<u>| (the mean CT vector = vector part F_IJJ; || b for pg 2, in the a-c mirror plane for
  pg m, by symmetry); theta_p = angle(u, p) per cation; <cos theta_p> (= |<u>|), <cos^3>, <cos sin^2> (the Zyss-Oudar
  projection factors of the longitudinal and transverse oriented-gas components);
  A_max = max_e F(e,e,e) over unit e, with e* (longitudinal maximum; 1 = all CT axes parallel);
  dipolar (l = 1) / octupolar (l = 3) split of a fully symmetric rank-3 tensor: P1_ijk = (d_ij v_k + d_ik v_j +
    d_jk v_i)/5 with v_i = T_ijj; a single 1D unit has a dipolar fraction |P1|^2/|T|^2 = 3/5;
  powder alignment factor Phi = sqrt(<F_par^2> / (1/7)) with <F_par^2> the orientational average of (e.F:ee)^2
    (scripts/optics_tools.py powder(), as the non-PM powder ratio); Phi = 1 for perfectly parallel CT axes;
  comparison with the DFT d(1064 nm) tensor (Re, (R+AR)/2, results/stage3 production JSON): Frobenius cosine similarity
    of F and d (27 components) and of F and the Kleinman-symmetrised K(d), and of their dipolar and octupolar parts (the
    overall sign is the unknown sign of the cation beta_zzz along N -> S and of the d convention: read |cos-sim|, and
    the sign only relative between parts); angles between the vector parts: F_IJJ (= mean CT vector) vs K(d)_IJJ
    (= acos of the dipolar-part cos-sim) and vs the raw d_IJJ, and between e* and the direction of max |d(e,e,e)|; oriented-gas powder estimate
    N_cat * Phi * f(2w) f(w)^2 (Lorentz f = (n^2+2)/3 with the mean IPA n at 532 / 1064 nm) against the DFT
    sqrt(<d_par^2>), both relative to SA_NO3 (same cation beta assumed: a geometric + local-field estimate only).
  Indicatrix: <cos^2> of ring normals and of CT axes with the 1064-nm principal axes X (n_alpha), Y, Z (n_gamma) of the
    production IPA eps (SA_NO3, SA_H2PO4, SA_ClO4); with a, b, c for the orthorhombic SA_Cl, SA_SO4 (principal axes ||
    a, b, c by symmetry; their production indices are pending, V4). Ring-normal order tensor
    Q = <(3 n n - 1)/2>: largest eigenvalue S_ring and its axis. Planar NO3- normals likewise.
H-bonds: D-H...A with D in {N, O}, A in {O, Cl, N}, H...A < r_vdW(H) + r_vdW(A) (Bondi: 2.72 A for O, 2.95 A for Cl,
  2.75 A for N) and angle D-H...A >= 120 deg; classes by donor group (NH3+, SO2NH2, anion OH) and acceptor group
  (anion, sulfonyl O, ...); per cation counts, H...A, D...A, angles; network dimensionality = rank of the cycle
  translation vectors of the periodic molecular graph (0D-3D), for all H-bonds, cation-anion only, cation-cation only.
Packing: V_cell, V per formula unit, density, cation number density, Kitaigorodskii packing coefficient
  C_k = V(union of Bondi vdW spheres) / V_cell by grid sampling (0.15 A; Bondi 1964 radii, H 1.20 A).

usage (msi py env, repo mirror root as cwd):
  python -I analysis/quality_2026-11-17/struct_descriptors.py --out-json analysis/quality_2026-11-17/struct_descriptors.json \
      --out-txt analysis/quality_2026-11-17/struct_descriptors.txt --out-csv analysis/quality_2026-11-17/struct_cations.csv
"""
import argparse
import csv
import hashlib
import itertools
import json
import math
import os
import platform
import sys
from collections import Counter, deque

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import optic_analysis as oa  # noqa: E402
from optics_tools import powder  # noqa: E402

SYSTEMS = ["SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4", "KDP_a_Fdd2"]
PROD_JSON = {"SA_NO3": "results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json",
             "SA_H2PO4": "results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json",
             "SA_ClO4": "results/stage3/SA_ClO4/production_ar1083/optic_hse_analysis.json"}
SYM = {1: "H", 6: "C", 7: "N", 8: "O", 15: "P", 16: "S", 17: "Cl", 19: "K"}
MASS = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "P": 30.974, "S": 32.06, "Cl": 35.45, "K": 39.098}
RCOV = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "P": 1.07, "S": 1.05, "Cl": 1.02, "K": 2.03}   # Cordero 2008
RVDW = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "P": 1.80, "S": 1.80, "Cl": 1.75, "K": 2.75}   # Bondi 1964
BOND_TOL = 0.40
HB_ANGLE = 120.0
BOHR = 0.529177210903
NA = 6.02214076e23


def stop(msg):
    sys.exit(f"[struct_descriptors] STOP: {msg}")


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def unit(v):
    return v / np.linalg.norm(v)


def ang(a, b):
    return math.degrees(math.acos(max(-1.0, min(1.0, float(unit(a) @ unit(b))))))


def load_structure(s):
    p = os.path.join(REPO, "systems", s, "03_abinit_optics", "gs.abi")
    lat, xred, num, u = oa.read_abinit_structure(p)
    lat = np.array(lat, float) * (BOHR if u.startswith("bohr") else 1.0)
    return p, lat, np.array(xred, float) % 1.0, [SYM[z] for z in num], list(num)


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
    img = {}
    mol_of = {}
    mols = []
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
    table = {"C6H9N2O2S": "cation", "NO3": "NO3-", "H2O4P": "H2PO4-", "ClO4": "ClO4-", "Cl": "Cl-", "O4S": "SO4 2-",
             "K": "K+"}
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
    c_n = [j for j, _ in adj[N1] if el[j] == "C"][0]
    c_s = [j for j, _ in adj[S] if el[j] == "C"][0]
    P = np.array([pos[i] for i in ring])
    _, _, vt = np.linalg.svd(P - P.mean(0))
    normal = vt[2]
    u = unit(pos[S] - pos[N1])
    u2 = unit(pos[c_s] - pos[c_n])
    planarity = float(np.abs((P - P.mean(0)) @ normal).max())
    return dict(N_amm=N1, N_amide=n_amide[0], S=S, ring=ring, u=u, u_ring_axis=u2, angle_u_ringaxis_deg=ang(u, u2),
                normal=normal, ring_max_dev_A=planarity)


def tensorF(us):
    F = np.zeros((3, 3, 3))
    for u in us:
        F += np.einsum("i,j,k->ijk", u, u, u)
    return F / len(us)


def max_long(T, n=20000):
    from scipy.optimize import minimize
    e = oa_sphere(n)
    v = np.einsum("ijk,ni,nj,nk->n", T, e, e, e)
    k = int(np.argmax(v))

    def g(x):
        th, ph = x
        ee = np.array([math.sin(th) * math.cos(ph), math.sin(th) * math.sin(ph), math.cos(th)])
        return -float(np.einsum("ijk,i,j,k->", T, ee, ee, ee))
    x0 = [math.acos(max(-1, min(1, e[k, 2]))), math.atan2(e[k, 1], e[k, 0])]
    r = minimize(g, x0, method="Nelder-Mead", options=dict(xatol=1e-9, fatol=1e-12, maxiter=2000))
    th, ph = r.x
    ee = np.array([math.sin(th) * math.cos(ph), math.sin(th) * math.sin(ph), math.cos(th)])
    return -float(r.fun), ee


def oa_sphere(n):
    k = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * k / n)
    th = np.pi * (1 + 5 ** 0.5) * k
    return np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]


def kleinman_sym(T):
    return sum(np.transpose(T, p) for p in itertools.permutations(range(3))) / 6.0


def l1_l3(T):
    """fully symmetric rank-3 T -> (dipolar l=1 part, octupolar l=3 part): P1_ijk = (d_ij v_k + d_ik v_j + d_jk v_i)/5,
    v_i = T_ijj (a single 1D unit u u u has |P1|^2/|T|^2 = 3/5)"""
    v = np.einsum("ijj->i", T)
    I = np.eye(3)
    P1 = (np.einsum("ij,k->ijk", I, v) + np.einsum("ik,j->ijk", I, v) + np.einsum("jk,i->ijk", I, v)) / 5.0
    return P1, T - P1


def d_tensor(js):
    r = json.load(open(os.path.join(REPO, js)))["results"][0]
    d = np.zeros((3, 3, 3))
    for k, v in r["chi2"]["at"]["1064"]["d_pm_V"].items():
        i = int(k[1]) - 1
        j, l = {1: (0, 0), 2: (1, 1), 3: (2, 2), 4: (1, 2), 5: (0, 2), 6: (0, 1)}[int(k[2])]
        d[i, j, l] = d[i, l, j] = v[0]
    L = r["linear"]["at"]
    axes_cols = np.array(L["1064"]["principal_axes_columns"])
    return d, L, axes_cols


def hbonds(lat, xred, el, mol_of, img, acceptors):
    """acceptors: set of atom indices allowed as acceptors (O, Cl-, sulfonamide N)"""
    def cut(i, j):
        if el[i] != "H" or j not in acceptors:
            return None
        return RVDW["H"] + RVDW[el[j]]
    cands = neighbours(lat, xred, el, cut, 3.2)
    cart = xred @ lat
    # covalent partner of each H: nearest N/O/C within 1.3 A (only N-H and O-H are donors)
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
        theta = ang(rD - rH, rA - rH)
        if theta < HB_ANGLE:
            continue
        T = t - img[a] + img[h]          # translation between the molecule copies (see dimensionality)
        out.append(dict(H=h, D=D, A=a, d_HA=dha, d_DA=float(np.linalg.norm(rA - rD)), angle=theta,
                        mol_D=mol_of[h], mol_A=mol_of[a], T=T.tolist()))
    return out


def dimensionality(nmol, edges):
    """edges: (m1, m2, T) meaning copy of m2 at translation T is bonded to m1 at 0; rank of cycle translations"""
    adj = {m: [] for m in range(nmol)}
    for a, b, T in edges:
        T = np.array(T, int)
        adj[a].append((b, T))
        adj[b].append((a, -T))
    pos = {}
    vecs = []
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
    comps = 0
    seen = set()
    for s0 in range(nmol):          # connected components (finite molecular clusters per cell)
        if s0 in seen:
            continue
        comps += 1
        q = deque([s0])
        seen.add(s0)
        while q:
            i = q.popleft()
            for j, _ in adj[i]:
                if j not in seen:
                    seen.add(j)
                    q.append(j)
    rank = int(np.linalg.matrix_rank(np.array(vecs))) if vecs else 0
    return rank, comps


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
    V = abs(np.linalg.det(lat))
    return dict(C_k=float(occ.mean()), grid=n, V_cell_A3=V)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--out-txt", required=True)
    ap.add_argument("--out-csv", required=True)
    A = ap.parse_args()
    res = {}
    rows = []
    for s in SYSTEMS:
        info = json.load(open(os.path.join(REPO, "systems", s, "system_info.json")))
        p, lat, xred, el, num = load_structure(s)
        pg, sg, rots = oa.point_group(lat, xred, num, 1e-3)
        mols, mol_of, img, pos, adj = molecules(lat, xred, el)
        kinds = [classify(m, el) for m in mols]
        cnt = Counter(k[0] for k in kinds)
        if any(k.startswith("unknown") for k in cnt):
            stop(f"{s}: unidentified fragments {cnt}")
        V = abs(np.linalg.det(lat))
        mass = sum(MASS[e] for e in el)
        ncat = cnt.get("cation", 0)
        rec = dict(structure=os.path.relpath(p, REPO), structure_md5=md5(p), point_group=pg, space_group=sg,
                   fragments=dict(cnt), natoms=len(el), V_cell_A3=V,
                   density_g_cm3=mass / NA / (V * 1e-24),
                   frame=info["frame"]["definition"].split(".")[0])
        if ncat:
            rec["V_per_cation_A3"] = V / ncat
            rec["cation_number_density_nm3"] = ncat / (V * 1e-3)
        rec["packing"] = (packing(lat, xred, el) if "K" not in el else
                          dict(C_k=None, grid=None, V_cell_A3=V, note="not computed: the Bondi radius of K (2.75 A) is an "
                                                                      "atomic, not an ionic (K+) radius"))
        # ---------------- cations
        cats = []
        for mi, m in enumerate(mols):
            if kinds[mi][0] != "cation":
                continue
            g = cation_geometry(m, el, pos, adj)
            g["mol"] = mi
            cats.append(g)
        if cats:
            us = [c["u"] for c in cats]
            F = tensorF(us)
            Fn = float(np.linalg.norm(F))
            powF, _ = powder(F)
            og = dict(F_norm=Fn, powder_F_par2=powF, Phi=math.sqrt(powF * 7.0),
                      mean_CT_vector=np.mean(us, axis=0).round(5).tolist(),
                      mean_CT_vector_norm=float(np.linalg.norm(np.mean(us, axis=0))))
            if Fn > 1e-8:
                Amax, estar = max_long(F)
                ref = unit(np.mean(us, axis=0))
                ref_name = ("p = <u>/|<u>| = b (2-fold axis) by symmetry" if pg == "2" else
                            "p = <u>/|<u>| (in the a-c mirror plane by symmetry)" if pg == "m" else "p = <u>/|<u>|")
                cos = np.array([float(u @ ref) for u in us])
                F1, F3 = l1_l3(F)
                og.update(A_max=Amax, e_star=estar.round(5).tolist(),
                          e_star_angle_to_a_deg=ang(estar, np.array([1.0, 0, 0])),
                          e_star_angle_to_b_deg=ang(estar, np.array([0, 1.0, 0])),
                          dipolar_fraction_F=float(np.sum(F1 ** 2) / Fn ** 2),
                          polar_reference=ref_name, polar_reference_vector=ref.round(5).tolist(),
                          polar_reference_angle_to_a_deg=ang(ref, np.array([1.0, 0, 0])),
                          polar_reference_angle_to_c_deg=ang(ref, lat[2]),
                          theta_p_deg=[math.degrees(math.acos(max(-1, min(1, c)))) for c in cos],
                          mean_cos=float(cos.mean()), mean_cos3=float((cos ** 3).mean()),
                          mean_cos_sin2=float((cos * (1 - cos ** 2)).mean()))
            else:
                og.update(A_max=0.0, note="F = 0 (centrosymmetric arrangement of the CT axes)")
            rec["oriented_gas"] = og
            # DFT comparison and indicatrix
            if s in PROD_JSON:
                d, L, cols = d_tensor(PROD_JSON[s])
                Kd = kleinman_sym(d)
                dmax, ed = max_long(Kd)
                vF = np.einsum("ijj->i", F)
                vd = np.einsum("ijj->i", d)
                powd, _ = powder(d)
                n1 = float(np.mean(L["1064"]["n_principal"]))
                n2 = float(np.mean(L["532"]["n_principal"]))
                f1, f2 = (n1 ** 2 + 2) / 3, (n2 ** 2 + 2) / 3
                K1, K3 = l1_l3(Kd)
                rec["dft_comparison"] = dict(
                    json=PROD_JSON[s], json_md5=md5(os.path.join(REPO, PROD_JSON[s])),
                    cos_sim_F_d=float(np.sum(F * d) / (Fn * np.linalg.norm(d))),
                    cos_sim_F_Kd=float(np.sum(F * Kd) / (Fn * np.linalg.norm(Kd))),
                    Kd_norm_over_d_norm=float(np.linalg.norm(Kd) / np.linalg.norm(d)),
                    dipolar_fraction_Kd=float(np.sum(K1 ** 2) / np.sum(Kd ** 2)),
                    cos_sim_dipolar_parts=float(np.sum(F1 * K1) / (np.linalg.norm(F1) * np.linalg.norm(K1))),
                    cos_sim_octupolar_parts=float(np.sum(F3 * K3) / (np.linalg.norm(F3) * np.linalg.norm(K3))),
                    angle_vector_parts_deg=ang(vF, vd) if np.linalg.norm(vF) > 1e-8 else None,
                    angle_vector_parts_note="angle_vector_parts_deg: F_IJJ vs the RAW (non-symmetrised) d_IJJ; "
                                            "angle_dipolar_parts_F_Kd_deg: F_IJJ vs K(d)_IJJ (= acos of "
                                            "cos_sim_dipolar_parts, the dipolar part being fixed by the vector part)",
                    angle_dipolar_parts_F_Kd_deg=math.degrees(math.acos(max(-1.0, min(1.0, float(
                        np.sum(F1 * K1) / (np.linalg.norm(F1) * np.linalg.norm(K1))))))),
                    max_long_Kd_pm_V=dmax, e_d=ed.round(5).tolist(),
                    angle_e_star_e_d_deg=ang(np.array(og["e_star"]), ed) if "e_star" in og else None,
                    dft_powder_d_par2=powd, dft_rms_d_par=math.sqrt(powd),
                    lorentz_f_1064=f1, lorentz_f_532=f2,
                    og_powder_estimate_rel_units=rec["cation_number_density_nm3"] * og["Phi"] * f2 * f1 ** 2)
                X, Y, Z = cols[:, 0], cols[:, 1], cols[:, 2]
                axes_ = {"X(n_alpha)": X, "Y(n_beta)": Y, "Z(n_gamma)": Z}
                rec["indicatrix_axes_1064"] = {k: v.round(5).tolist() for k, v in axes_.items()}
            else:
                axes_ = {"a": np.array([1.0, 0, 0]), "b": np.array([0, 1.0, 0]), "c": np.array([0, 0, 1.0])}
            nrm = [c["normal"] for c in cats]
            Q = sum(1.5 * np.outer(n, n) - 0.5 * np.eye(3) for n in nrm) / len(nrm)
            w, v = np.linalg.eigh(Q)
            rec["ring_order"] = dict(S_ring=float(w[-1]), axis=v[:, -1].round(5).tolist(),
                                     axis_angles_deg={k: min(ang(v[:, -1], a), 180 - ang(v[:, -1], a))
                                                      for k, a in axes_.items()},
                                     mean_cos2_normal={k: float(np.mean([(n @ a) ** 2 for n in nrm]))
                                                       for k, a in axes_.items()},
                                     mean_cos2_CT={k: float(np.mean([(u @ a) ** 2 for u in us])) for k, a in axes_.items()},
                                     axes_used=list(axes_))
            for c in cats:
                u = c["u"]
                row = dict(system=s, mol=c["mol"], u=u.round(5).tolist(), normal=c["normal"].round(5).tolist(),
                           angle_u_ringaxis_deg=c["angle_u_ringaxis_deg"], ring_max_dev_A=c["ring_max_dev_A"],
                           angle_u_a=ang(u, np.array([1.0, 0, 0])), angle_u_b=ang(u, np.array([0, 1.0, 0])),
                           angle_u_c=ang(u, lat[2]), angle_u_mirror_plane=math.degrees(math.asin(min(1, abs(u[1])))),
                           azimuth_in_ac_from_a_deg=math.degrees(math.atan2(u[2], u[0])),
                           normal_angle_to_axes={k: min(ang(c["normal"], a), 180 - ang(c["normal"], a))
                                                 for k, a in axes_.items()},
                           u_angle_to_axes={k: ang(u, a) for k, a in axes_.items()})
                rows.append(row)
            rec["cations"] = [r for r in rows if r["system"] == s]
            # nitrate planes
            no3 = [m for mi, m in enumerate(mols) if kinds[mi][0] == "NO3-"]
            if no3:
                ns = []
                for m in no3:
                    P = np.array([pos[i] for i in m if el[i] == "O"])
                    _, _, vt = np.linalg.svd(P - P.mean(0))
                    ns.append(vt[2])
                rec["NO3_normals"] = dict(normals=[n.round(5).tolist() for n in ns],
                                          mean_cos2={k: float(np.mean([(n @ a) ** 2 for n in ns])) for k, a in axes_.items()},
                                          angle_to_ring_normals_deg=[min(ang(n, c["normal"]), 180 - ang(n, c["normal"]))
                                                                     for n in ns for c in cats])
        # ---------------- H-bonds
        acc = {i for i, e in enumerate(el) if e in ("O", "Cl")} | {c["N_amide"] for c in cats}
        hb = hbonds(lat, xred, el, mol_of, img, acc)
        cat_set = {c["mol"] for c in cats}

        def group_of_H(h):
            m = mol_of[h]
            if kinds[m][0] == "cation":
                g = next(c for c in cats if c["mol"] == m)
                D = next(j for j, _ in adj[h])
                return "NH3+" if D == g["N_amm"] else ("SO2NH2" if D == g["N_amide"] else "cation-other")
            return f"{kinds[m][0]} OH"

        def group_of_A(a):
            m = mol_of[a]
            if kinds[m][0] == "cation":
                return "sulfonyl O" if el[a] == "O" else f"cation {el[a]}"
            return kinds[m][0]
        for b in hb:
            b["donor_group"] = group_of_H(b["H"])
            b["acceptor_group"] = group_of_A(b["A"])
            b["class"] = ("cation->anion" if b["mol_D"] in cat_set and b["mol_A"] not in cat_set else
                          "cation->cation" if b["mol_D"] in cat_set else
                          "anion->cation" if b["mol_A"] in cat_set else "anion->anion")
        nfu = max(ncat, 1)
        classes = Counter((b["donor_group"], b["acceptor_group"]) for b in hb)
        nH_NH = sum(1 for i, e in enumerate(el) if e == "H" and kinds[mol_of[i]][0] == "cation" and
                    any(el[j] == "N" for j, _ in adj[i]))
        donorsH = {b["H"] for b in hb}
        dims = {}
        for lab, sel in (("all", lambda b: True), ("cation-anion", lambda b: b["class"] in ("cation->anion", "anion->cation")),
                         ("cation-cation", lambda b: b["class"] == "cation->cation"),
                         ("anion-anion", lambda b: b["class"] == "anion->anion")):
            E = [(b["mol_D"], b["mol_A"], b["T"]) for b in hb if sel(b)]
            r, comps = dimensionality(len(mols), E) if E else (0, None)
            dims[lab] = dict(n_bonds=len(E), dimensionality=r)
        rec["hbonds"] = dict(
            n_total=len(hb), per_cation=(len(hb) / nfu if ncat else None),
            by_class={f"{k[0]} -> {k[1]}": v for k, v in sorted(classes.items())},
            per_cation_by_class={f"{k[0]} -> {k[1]}": v / nfu for k, v in sorted(classes.items())} if ncat else None,
            NH_donor_H_per_cation=(nH_NH / nfu if ncat else None),
            NH_H_bonded_fraction=(len({b['H'] for b in hb if b['donor_group'] in ('NH3+', 'SO2NH2')}) / nH_NH
                                  if nH_NH else None),
            bifurcated_H=sum(1 for h in donorsH if sum(1 for b in hb if b["H"] == h) > 1),
            d_HA_A=dict(mean=float(np.mean([b["d_HA"] for b in hb])) if hb else None,
                        min=float(min(b["d_HA"] for b in hb)) if hb else None),
            d_DA_A=dict(mean=float(np.mean([b["d_DA"] for b in hb])) if hb else None,
                        min=float(min(b["d_DA"] for b in hb)) if hb else None),
            angle_deg_mean=float(np.mean([b["angle"] for b in hb])) if hb else None,
            short_HA_lt_2p0=sum(1 for b in hb if b["d_HA"] < 2.0),
            per_class_geometry={c: dict(n=sum(1 for b in hb if b["class"] == c),
                                        mean_d_HA=float(np.mean([b["d_HA"] for b in hb if b["class"] == c])),
                                        mean_d_DA=float(np.mean([b["d_DA"] for b in hb if b["class"] == c])))
                                for c in sorted({b["class"] for b in hb})},
            network_dimensionality=dims,
            list=[{k: (round(v, 4) if isinstance(v, float) else v) for k, v in b.items()} for b in hb])
        res[s] = rec
        print(f"{s}: {dict(cnt)} pg {pg}; C_k {rec['packing']['C_k']}; H-bonds {len(hb)}", flush=True)
    # relative oriented-gas vs DFT (to SA_NO3)
    ref = res["SA_NO3"]["dft_comparison"]
    for s in PROD_JSON:
        dc = res[s]["dft_comparison"]
        dc["og_estimate_rel_SA_NO3"] = dc["og_powder_estimate_rel_units"] / ref["og_powder_estimate_rel_units"]
        dc["dft_rms_d_par_rel_SA_NO3"] = dc["dft_rms_d_par"] / ref["dft_rms_d_par"]
        dc["N_Phi_rel_SA_NO3"] = (res[s]["cation_number_density_nm3"] * res[s]["oriented_gas"]["Phi"]) / \
            (res["SA_NO3"]["cation_number_density_nm3"] * res["SA_NO3"]["oriented_gas"]["Phi"])
    out = dict(script="analysis/quality_2026-11-17/struct_descriptors.py", script_md5=md5(os.path.abspath(__file__)),
               host=platform.node(), python=sys.version.split()[0], numpy=np.__version__,
               method=__doc__.split("usage")[0].strip(), systems=res)
    json.dump(out, open(A.out_json, "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    with open(A.out_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["system", "mol", "CT_axis_u_calc_frame", "ring_normal_calc_frame", "angle_u_a", "angle_u_b",
                    "angle_u_c", "angle_u_mirror_plane_ac", "azimuth_in_ac_from_a", "angle_CT_vs_ringaxis",
                    "ring_max_dev_A", "normal_angle_to_axes", "u_angle_to_axes"])
        for r in rows:
            w.writerow([r["system"], r["mol"], " ".join(f"{x:+.5f}" for x in r["u"]),
                        " ".join(f"{x:+.5f}" for x in r["normal"]), f"{r['angle_u_a']:.2f}", f"{r['angle_u_b']:.2f}",
                        f"{r['angle_u_c']:.2f}", f"{r['angle_u_mirror_plane']:.2f}", f"{r['azimuth_in_ac_from_a_deg']:.2f}",
                        f"{r['angle_u_ringaxis_deg']:.2f}", f"{r['ring_max_dev_A']:.4f}",
                        "; ".join(f"{k} {v:.1f}" for k, v in r["normal_angle_to_axes"].items()),
                        "; ".join(f"{k} {v:.1f}" for k, v in r["u_angle_to_axes"].items())])
    # ---------------- text
    L = ["Structural descriptors (lane 1d, 17 Nov 2026) from the optics geometries systems/<ID>/03_abinit_optics/gs.abi "
         "(PBE+D3(BJ) fixed-cell relax); calculation frame x || a, y || b, z = x cross y",
         "CT axis u = N(ammonium) -> S; oriented-gas tensor F = <u u u> (Zyss & Oudar 1982); Phi = sqrt(7 <F_par^2>) "
         "(1 = parallel CT axes); H-bonds: H...A < sum of Bondi radii, angle >= 120 deg", ""]
    for s, r in res.items():
        L.append(f"== {s} ({r['space_group']}, {r['point_group']}): fragments {r['fragments']}; {r['natoms']} atoms; "
                 f"V {r['V_cell_A3']:.2f} A^3; density {r['density_g_cm3']:.4f} g/cm^3; packing C_k "
                 + (f"{r['packing']['C_k']:.4f} (grid {r['packing']['grid']})" if r["packing"]["C_k"] is not None
                    else f"n/a ({r['packing']['note']})")
                 + (f"; V/cation {r['V_per_cation_A3']:.2f} A^3; N_cation {r['cation_number_density_nm3']:.4f} nm^-3"
                    if "V_per_cation_A3" in r else ""))
        if "cations" in r:
            for c in r["cations"]:
                L.append(f"   cation {c['mol']}: u {c['u']} (to a {c['angle_u_a']:.1f}, b {c['angle_u_b']:.1f}, c "
                         f"{c['angle_u_c']:.1f} deg; to the a-c plane {c['angle_u_mirror_plane']:.1f} deg, azimuth in a-c "
                         f"from a {c['azimuth_in_ac_from_a_deg']:.1f}); u vs C-C ring axis {c['angle_u_ringaxis_deg']:.1f} "
                         f"deg; ring normal {c['normal']}")
            og = r["oriented_gas"]
            if "e_star" in og:
                L.append(f"   oriented gas: polar reference {og['polar_reference']} = {og['polar_reference_vector']} (to a "
                         f"{og['polar_reference_angle_to_a_deg']:.1f}, to c {og['polar_reference_angle_to_c_deg']:.1f} deg): "
                         f"theta_p " + ", ".join(f"{x:.1f}" for x in og["theta_p_deg"]) + f" deg; <cos> {og['mean_cos']:.4f}, "
                         f"<cos^3> {og['mean_cos3']:.4f}, <cos sin^2> {og['mean_cos_sin2']:.4f}; Phi {og['Phi']:.4f}; "
                         f"longitudinal max A_max {og['A_max']:.4f} along e* {og['e_star']}; dipolar fraction of |F|^2 "
                         f"{og['dipolar_fraction_F']:.3f}")
            else:
                L.append(f"   oriented gas: {og.get('note')}; Phi {og['Phi']:.4f}; |<u>| {og['mean_CT_vector_norm']:.4f}")
            if "dft_comparison" in r:
                dc = r["dft_comparison"]
                L.append(f"   vs DFT d(1064): cos-sim(F, d) {dc['cos_sim_F_d']:+.3f}, cos-sim(F, K(d)) {dc['cos_sim_F_Kd']:+.3f} "
                         f"(|K(d)|/|d| {dc['Kd_norm_over_d_norm']:.3f}); dipolar fraction of |K(d)|^2 "
                         f"{dc['dipolar_fraction_Kd']:.3f}; cos-sim dipolar parts (F vs K(d)) {dc['cos_sim_dipolar_parts']:+.3f} "
                         f"(angle F_IJJ vs K(d)_IJJ {dc['angle_dipolar_parts_F_Kd_deg']:.1f} deg), octupolar parts "
                         f"{dc['cos_sim_octupolar_parts']:+.3f}; angle(F_IJJ, raw d_IJJ) "
                         + (f"{dc['angle_vector_parts_deg']:.1f}" if dc['angle_vector_parts_deg'] is not None else "n/a")
                         + f" deg; angle(e*, e_d) {dc['angle_e_star_e_d_deg']:.1f} deg (max K(d)(e,e,e) "
                         f"{dc['max_long_Kd_pm_V']:.4f} pm/V); rel. to SA_NO3: oriented-gas N Phi f^3 "
                         f"{dc['og_estimate_rel_SA_NO3']:.3f} (N Phi only {dc['N_Phi_rel_SA_NO3']:.3f}) vs DFT rms d_par "
                         f"{dc['dft_rms_d_par_rel_SA_NO3']:.3f}")
            ro = r["ring_order"]
            L.append(f"   ring normals: S_ring {ro['S_ring']:.3f} along {ro['axis']} (angles " + ", ".join(
                f"{k} {v:.1f}" for k, v in ro["axis_angles_deg"].items()) + "); <cos^2(normal, axis)> " + ", ".join(
                f"{k} {v:.3f}" for k, v in ro["mean_cos2_normal"].items()) + "; <cos^2(CT, axis)> " + ", ".join(
                f"{k} {v:.3f}" for k, v in ro["mean_cos2_CT"].items()))
            if "NO3_normals" in r:
                L.append("   NO3- normals: <cos^2(normal, axis)> " + ", ".join(
                    f"{k} {v:.3f}" for k, v in r["NO3_normals"]["mean_cos2"].items()) + "; angle to ring normals "
                    + ", ".join(f"{x:.1f}" for x in r["NO3_normals"]["angle_to_ring_normals_deg"]) + " deg")
        h = r["hbonds"]
        L.append(f"   H-bonds: {h['n_total']} in the cell" + (f" ({h['per_cation']:.2f} per cation; N-H donor H per cation "
                 f"{h['NH_donor_H_per_cation']:.0f}, H-bonded fraction {h['NH_H_bonded_fraction']:.2f})"
                                                         if h["per_cation"] is not None else "")
                 + f"; H...A mean {h['d_HA_A']['mean']:.3f} (min {h['d_HA_A']['min']:.3f}) A; D...A mean "
                 f"{h['d_DA_A']['mean']:.3f} (min {h['d_DA_A']['min']:.3f}) A; angle mean {h['angle_deg_mean']:.1f} deg; "
                 f"H...A < 2.0 A: {h['short_HA_lt_2p0']}; bifurcated H {h['bifurcated_H']}")
        L.append("      by class (donor -> acceptor, per cation): " + ", ".join(
            f"{k} {v:.2f}" for k, v in (h["per_cation_by_class"] or h["by_class"]).items()))
        L.append("      per class: " + "; ".join(f"{k} n {v['n']}, H...A {v['mean_d_HA']:.3f}, D...A {v['mean_d_DA']:.3f}"
                                                 for k, v in h["per_class_geometry"].items()))
        L.append("      network dimensionality: " + ", ".join(f"{k} {v['dimensionality']}D ({v['n_bonds']} bonds)"
                                                           for k, v in h["network_dimensionality"].items()))
        L.append("")
    open(A.out_txt, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
