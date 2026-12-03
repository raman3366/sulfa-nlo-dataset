#!/usr/bin/env python3
"""check_descriptors_independent.py -- independent check of struct_descriptors_s2.json (S2 track 'descriptors').

A second implementation that shares no code with struct_descriptors_s2.py or the 17 Nov script:
  geometry      ASE readers (espresso-out final image of relax_fixedcell.out / relax_optb88.out; extxyz of the
                H-normalised X-ray cell), with ASE's own parse of the QE cell (not the gs.abi cell; the two agree to
                < 1e-10 A for these five outputs)
  molecules     ase.neighborlist.neighbor_list with pair cut-offs (Cordero radii sum + 0.40 A), scipy connected
                components, unwrapping by a BFS over bond vectors
  cation axes   u = S - N(ammonium) on the unwrapped molecule; ring normal = eigenvector of the smallest eigenvalue of
                the ring-C covariance (eigh, not SVD)
  indicatrix    principal axes re-derived by diagonalising Re eps(1064 nm) of the optic JSON (re_eps), not read from
                principal_axes_columns
  Phi           exact product Gauss quadrature on the sphere (Gauss-Legendre 8 points in cos theta x 16 azimuths,
                exact for the degree-6 polynomial (F:eee)^2), not the closed form or the Fibonacci average
  d tensor      Voigt map written out here; Kleinman symmetrisation by the explicit formula K_ijk = (d_ijk + d_jki + d_kij)/3
  H-bonds       ase neighbour list H...A <= 3.3 A; donor = the nearest heavy atom of the H (N or O within 1.3 A);
                acceptors = O, the N bonded to S, isolated Cl
  dimensionality weighted union-find over molecule copies (rank of the closed-cycle offsets), not a BFS
  sheets        single-linkage clustering of centroid heights by a union-find over all pairs (cyclic distance)
  published     the published N/O-H...A bonds placed with ASE-free CIF parsing here (asymmetric-unit D/H, operator +
                translation for A); matched when a model bond has its H within 0.6 A of the asymmetric-unit H (any
                lattice translation) and its H -> A vector within 0.8 A of the published one (no labels, no inverse
                operators)
Compares every quantity the candidate rows use with the main JSON (tolerances below) and writes a verdict.

usage (piserver): python -I check_descriptors_independent.py --root MIRROR --descriptors JSON --out OUT.json
"""
import argparse
import hashlib
import json
import math
import os
import re
import sys

import numpy as np
from ase.io import read
from ase.neighborlist import neighbor_list
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True)
ap.add_argument("--descriptors", required=True)
ap.add_argument("--out", required=True)
A = ap.parse_args()
ROOT = A.root
MAIN = json.load(open(A.descriptors))
SALTS = ["SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4"]
PGS = {"SA_NO3": "m", "SA_H2PO4": "m", "SA_ClO4": "2", "SA_Cl": "mmm", "SA_SO4": "mmm"}
OPTIC = {"SA_NO3": "results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json",
         "SA_H2PO4": "results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json",
         "SA_ClO4": "results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json",
         "SA_Cl": "results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_analysis.json",
         "SA_SO4": "results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_analysis.json"}
COD = {"SA_H2PO4": "2239894", "SA_ClO4": "2238404", "SA_Cl": "2226098", "SA_SO4": "2237608"}
RCOV = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "P": 1.07, "S": 1.05, "Cl": 1.02}
RVDW = {"H": 1.20, "N": 1.55, "O": 1.52, "Cl": 1.75}
TOL_ANG, TOL_NUM = 2e-3, 2e-5          # deg; dimensionless (ASE cell has 6-decimal alat units: ~1e-5 A)
CMP = []


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def cmp(s, g, q, mine, theirs, tol):
    ok = abs(mine - theirs) <= tol
    CMP.append(dict(system=s, geometry=g, quantity=q, independent=mine, main=theirs, diff=abs(mine - theirs), tol=tol, ok=ok))


def cmp_exact(s, g, q, mine, theirs):
    CMP.append(dict(system=s, geometry=g, quantity=q, independent=mine, main=theirs, diff=None, tol="exact",
                    ok=(mine == theirs)))


def deg(a, b):
    c = float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b)))
    return math.degrees(math.acos(max(-1.0, min(1.0, c))))


def axdeg(a, b):
    t = deg(a, b)
    return min(t, 180 - t)


def geometry(s, g):
    if g == "optgeom":
        return read(os.path.join(ROOT, f"results/stage1/{s}/relax_fixedcell.out"), format="espresso-out", index=-1)
    if g == "optB88":
        return read(os.path.join(ROOT, f"results/stage1/{s}/relax_optb88.out"), format="espresso-out", index=-1)
    return read(os.path.join(ROOT, f"systems/{s}/00_structure/{s}_Hnorm_cell.xyz"), format="extxyz")


def analyse(s, g, at):
    sym = at.get_chemical_symbols()
    n = len(at)
    cut = {}
    for a_ in set(sym):
        for b_ in set(sym):
            if not (a_ == "H" and b_ == "H"):
                cut[(a_, b_)] = RCOV[a_] + RCOV[b_] + 0.40
    i, j, D = neighbor_list("ijD", at, cut)
    G = coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n))
    ncomp, comp = connected_components(G, directed=False)
    nb = [[] for _ in range(n)]
    for a_, b_, d_ in zip(i, j, D):
        nb[a_].append((b_, d_))
    upos = {}
    for c in range(ncomp):
        root = int(np.where(comp == c)[0][0])
        upos[root] = at.positions[root].copy()
        stack = [root]
        while stack:
            k = stack.pop()
            for m, d_ in nb[k]:
                if m not in upos:
                    upos[m] = upos[k] + d_
                    stack.append(m)
    cell = at.cell.array
    off = {k: np.round((upos[k] - at.positions[k]) @ np.linalg.inv(cell)).astype(int) for k in range(n)}
    members = [list(np.where(comp == c)[0]) for c in range(ncomp)]
    formula = ["".join(f"{e}{sum(1 for k in m if sym[k] == e)}" for e in sorted({sym[k] for k in m})) for m in members]
    is_cat = [f == "C6H9N2O2S1" for f in formula]
    cats = []
    for c, m in enumerate(members):
        if not is_cat[c]:
            continue
        Hn = {k: sum(1 for q, _ in nb[k] if sym[q] == "H") for k in m}
        Sx = [k for k in m if sym[k] == "S"][0]
        Nam = [k for k in m if sym[k] == "N" and Hn[k] == 3][0]
        Nsf = [k for k in m if sym[k] == "N" and any(q == Sx for q, _ in nb[k])][0]
        C = [k for k in m if sym[k] == "C"]
        P = np.array([upos[k] for k in C])
        w, v = np.linalg.eigh(np.cov((P - P.mean(0)).T))
        cN = [q for q, _ in nb[Nam] if sym[q] == "C"][0]
        cS = [q for q, _ in nb[Sx] if sym[q] == "C"][0]
        u = upos[Sx] - upos[Nam]
        cats.append(dict(comp=c, u=u / np.linalg.norm(u), n=v[:, 0], Nam=Nam, Nsf=Nsf,
                         chk=deg(upos[Sx] - upos[Nam], upos[cS] - upos[cN]),
                         cen=np.mean([upos[k] for k in m if sym[k] != "H"], axis=0)))
    out = dict(ncat=len(cats), V=at.get_volume())
    U = np.array([c["u"] for c in cats])
    NN = np.array([c["n"] for c in cats])
    mu = U.mean(0)
    out["mean_u_norm"] = float(np.linalg.norm(mu))
    out["check_angle_max"] = max(c["chk"] for c in cats)
    F = np.einsum("si,sj,sk->ijk", U, U, U) / len(U)
    # exact Gauss product quadrature of <(F:eee)^2>
    x, wx = np.polynomial.legendre.leggauss(8)
    ph = np.arange(16) * 2 * np.pi / 16
    acc = 0.0
    for ct, wt in zip(x, wx):
        st = math.sqrt(1 - ct * ct)
        E = np.c_[st * np.cos(ph), st * np.sin(ph), np.full(16, ct)]
        val = np.einsum("ijk,ni,nj,nk->n", F, E, E, E)
        acc += wt * np.mean(val ** 2) / 2.0
    out["Phi"] = math.sqrt(7 * acc)
    out["F_norm"] = float(np.linalg.norm(F))
    pg = PGS[s]
    if pg != "mmm":
        p = mu / np.linalg.norm(mu) if pg == "m" else np.array([0.0, np.sign(mu[1]), 0.0])
        cs = U @ p
        out.update(theta_p=float(np.degrees(np.arccos(cs)).mean()), mean_cos=float(cs.mean()),
                   mean_cos3=float((cs ** 3).mean()), mean_cos_sin2=float((cs - cs ** 3).mean()), p=p,
                   p_azimuth=math.degrees(math.atan2(p[2], p[0])))
    Q = (1.5 * np.einsum("si,sj->ij", NN, NN) / len(NN)) - 0.5 * np.eye(3)
    w, v = np.linalg.eigh(Q)
    out["S_ring"] = float(w[-1])
    out["director"] = v[:, -1]
    out["normals"] = NN
    out["U"] = U
    # H-bonds
    inv = np.linalg.inv(cell)
    i2, j2, d2, D2, S2 = neighbor_list("ijdDS", at, 3.3)
    nearest_heavy = {}
    for a_, b_, d_ in zip(i2, j2, d2):
        if sym[a_] == "H" and sym[b_] != "H" and (a_ not in nearest_heavy or d_ < nearest_heavy[a_][1]):
            nearest_heavy[a_] = (b_, d_)
    accset = {k for k in range(n) if sym[k] == "O"} | {c["Nsf"] for c in cats} | \
        {k for k in range(n) if sym[k] == "Cl" and len(members[comp[k]]) == 1}
    Dvec = {}
    for a_, b_, d_, v_ in zip(i2, j2, d2, D2):
        if sym[a_] == "H" and a_ in nearest_heavy and b_ == nearest_heavy[a_][0] and d_ == nearest_heavy[a_][1]:
            Dvec[a_] = v_
    res = {}
    for crit in ("strict", "bondi"):
        bonds = []
        for a_, b_, d_, v_, S_ in zip(i2, j2, d2, D2, S2):
            if sym[a_] != "H" or b_ not in accset or a_ not in nearest_heavy:
                continue
            dn, ddh = nearest_heavy[a_]
            if sym[dn] not in ("N", "O") or ddh > 1.3 or (b_ == dn and np.linalg.norm(v_ - Dvec[a_]) < 1e-6):
                continue
            hd = Dvec[a_]                       # H -> D
            angle = deg(hd, v_)
            dda = float(np.linalg.norm(v_ - hd))
            if angle < 120.0:
                continue
            if crit == "strict" and not (d_ <= 2.5 and dda <= 3.2):
                continue
            if crit == "bondi" and not (d_ < RVDW["H"] + RVDW[sym[b_]]):
                continue
            # molecule copies: H's molecule copy at -off[a_]; A's copy at S_ - off[b_]
            bonds.append(dict(H=int(a_), A=int(b_), D=int(dn), cH=int(comp[a_]), cA=int(comp[b_]),
                              T=(np.array(S_) - off[b_] + off[a_]).astype(int), vHA=v_, dHA=float(d_), dDA=dda))
        ncat = len(cats)
        catc = {c["comp"] for c in cats}
        anions = [c for c in range(ncomp) if c not in catc]
        acc_ = {an: sum(1 for b in bonds if b["cA"] == an) for an in anions}
        don_ = {an: sum(1 for b in bonds if b["cH"] == an) for an in anions}
        dist = {an: len({(b["cH"], tuple(-b["T"])) for b in bonds if b["cA"] == an}) for an in anions}
        hc = {}
        for b in bonds:
            hc[b["H"]] = hc.get(b["H"], 0) + 1

        def rank(sel):
            """weighted union-find: offs[c] = translation of molecule copy c relative to its parent's copy"""
            parent = list(range(ncomp))
            offs = [np.zeros(3, int) for _ in range(ncomp)]

            def find(c):
                if parent[c] == c:
                    return c, np.zeros(3, int)
                r_, o_ = find(parent[c])
                offs[c] = offs[c] + o_
                parent[c] = r_
                return r_, offs[c]
            cyc = []
            for b in bonds:
                if not sel(b):
                    continue
                rx, ox = find(b["cH"])          # the A copy sits at translation T from the H copy
                ry, oy = find(b["cA"])
                if rx == ry:
                    v = ox + b["T"] - oy
                    if v.any():
                        cyc.append(v)
                else:
                    parent[ry] = rx
                    offs[ry] = ox + b["T"] - oy
            return int(np.linalg.matrix_rank(np.array(cyc))) if cyc else 0
        catcat = lambda b: b["cH"] in catc and b["cA"] in catc
        an_an = lambda b: b["cH"] not in catc and b["cA"] not in catc
        catan = lambda b: (b["cH"] in catc) != (b["cA"] in catc)
        res[crit] = dict(per_cation=len(bonds) / ncat, n=len(bonds), bif=sum(1 for v_ in hc.values() if v_ > 1) / ncat,
                         acc=sorted(set(acc_.values())), don=sorted(set(don_.values())), dist=sorted(set(dist.values())),
                         dims=[rank(lambda b: True), rank(catan), rank(catcat), rank(an_an)],
                         bonds=bonds)
    out["hb"] = res
    # sheets (centric salts): single linkage of heights along c, cyclic
    if pg == "mmm":
        cvec = cell[2]
        clen = float(np.linalg.norm(cvec))
        h = np.array([((c["cen"] @ inv)[2] % 1.0) * clen for c in cats])
        par = list(range(len(h)))

        def fd(k):
            while par[k] != k:
                k = par[k]
            return k
        for a_ in range(len(h)):
            for b_ in range(a_ + 1, len(h)):
                dz = abs(h[a_] - h[b_])
                if min(dz, clen - dz) <= 2.0:
                    par[fd(a_)] = fd(b_)
        groups = {}
        for k in range(len(h)):
            groups.setdefault(fd(k), []).append(k)
        orders = [float(np.linalg.norm(U[g_].mean(0))) for g_ in groups.values()]
        out["sheets"] = dict(n=len(groups), order=max(orders), spread=max(orders) - min(orders))
    out["N_cat"] = len(cats) / (at.get_volume() * 1e-3)
    out["atoms"] = at
    out["cats"] = cats
    return out


def cif_published(s):
    """published N/O-H...A bonds: Cartesian H (asymmetric unit) and the H -> A vector, in the project frame"""
    txt = open(os.path.join(ROOT, f"structures/raw/{COD[s]}.cif")).read()
    num = lambda x: float(re.sub(r"\(\d+\)", "", x))
    cp = {k: num(re.search(rf"^_cell_{k}\s+(\S+)", txt, re.M).group(1)) for k in
          ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma")}
    from ase.geometry import cellpar_to_cell
    cell = cellpar_to_cell([cp["length_a"], cp["length_b"], cp["length_c"], cp["angle_alpha"], cp["angle_beta"],
                            cp["angle_gamma"]])
    lines = txt.splitlines()
    ops = []
    for k, ln in enumerate(lines):
        if ln.strip() in ("_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz"):
            q = k + 1
            while q < len(lines) and lines[q].strip().startswith("'"):
                ops.append(lines[q].strip().strip("'"))
                q += 1
    def apply(op, f):
        x, y, z = f
        return np.array([eval(e.replace("x", f"({x})").replace("y", f"({y})").replace("z", f"({z})"), {}, {})
                         for e in op.split(",")])
    # atom sites
    k0 = [k for k, ln in enumerate(lines) if ln.strip() == "_atom_site_label"][0]
    while lines[k0 - 1].strip().startswith("_atom_site"):
        k0 -= 1
    hdr = []
    q = k0
    while lines[q].strip().startswith("_atom_site"):
        hdr.append(lines[q].strip())
        q += 1
    pos = {}
    while q < len(lines) and lines[q].strip() and not lines[q].strip().startswith(("loop_", "_")):
        t = lines[q].split()
        if len(t) == len(hdr):
            pos[t[hdr.index("_atom_site_label")]] = np.array([num(t[hdr.index(f"_atom_site_fract_{c}")]) for c in "xyz"])
        q += 1
    k0 = [k for k, ln in enumerate(lines) if ln.strip() == "_geom_hbond_atom_site_label_D"][0]
    q = k0
    while lines[q].strip().startswith("_geom_hbond"):
        q += 1
    pub = []
    while q < len(lines) and lines[q].strip() and not lines[q].startswith(("loop_", "_")):
        t = lines[q].split()
        if t[0][0] in "NO":
            code = t[3]
            if code in (".",):
                k, T = 1, np.zeros(3)
            else:
                k = int(code.split("_")[0])
                T = np.array([int(c) - 5 for c in code.split("_")[1]]) if "_" in code else np.zeros(3)
            fA = apply(ops[k - 1], pos[t[2]]) + T
            rH = pos[t[1]] @ cell
            pub.append(dict(lab=f"{t[0]}-{t[1]}...{t[2]} {code}", rH=rH, vHA=fA @ cell - rH))
        q += 1
    return pub


for s in SALTS:
    M = MAIN["systems"][s]
    J = json.load(open(os.path.join(ROOT, OPTIC[s])))["results"][0]
    re_ = J["linear"]["at"]["1064"]["re_eps"]
    E = np.array([[re_["xx"], re_["xy"], re_["xz"]], [re_["xy"], re_["yy"], re_["yz"]], [re_["xz"], re_["yz"], re_["zz"]]])
    w, V = np.linalg.eigh(E)
    axes = {"n_alpha": V[:, 0], "n_beta": V[:, 1], "n_gamma": V[:, 2]}
    for g, MG in M["geometries"].items():
        r = analyse(s, g, geometry(s, g))
        og, ro = MG["oriented_gas"], MG["ring_order"]
        cmp(s, g, "N_cat_nm3", r["N_cat"], MG["cation_number_density_nm3"], 1e-4)
        cmp(s, g, "Phi", r["Phi"], og["Phi"], TOL_NUM)
        cmp(s, g, "F_norm", r["F_norm"], og["F_norm"], TOL_NUM)
        cmp(s, g, "mean_u_norm", r["mean_u_norm"], og["mean_CT_vector_norm"], TOL_NUM)
        cmp(s, g, "angle_CT_vs_ring_axis_max", r["check_angle_max"], max(og["angle_CT_vs_CipsoN_CipsoS_deg"]), TOL_ANG)
        if PGS[s] != "mmm":
            for k in ("theta_p", "mean_cos", "mean_cos3", "mean_cos_sin2"):
                cmp(s, g, k, r[k], og[k + ("_deg" if k == "theta_p" else "")], TOL_ANG if k == "theta_p" else TOL_NUM)
            if PGS[s] == "m":
                cmp(s, g, "p_azimuth", r["p_azimuth"], og["p_azimuth_ac_from_a_deg"], TOL_ANG)
            for k, a in axes.items():
                cmp(s, g, f"p_angle_{k}", axdeg(r["p"], a), og["p_axis_angles_to_indicatrix_deg"][k], TOL_ANG)
        cmp(s, g, "S_ring", r["S_ring"], ro["S_ring"], TOL_NUM)
        for k, a in axes.items():
            cmp(s, g, f"director_angle_{k}", axdeg(r["director"], a), ro["director_axis_angles_deg"][k], TOL_ANG)
            cmp(s, g, f"cos2_normal_{k}", float(np.mean((r["normals"] @ a) ** 2)), ro["mean_cos2_normal"][k], TOL_NUM)
            cmp(s, g, f"cos2_CT_{k}", float(np.mean((r["U"] @ a) ** 2)), ro["mean_cos2_CT"][k], TOL_NUM)
        for crit in ("strict", "bondi"):
            h, hm = r["hb"][crit], MG["hbonds"][crit]
            cmp_exact(s, g, f"{crit}_per_cation", h["per_cation"], hm["per_cation"])
            cmp_exact(s, g, f"{crit}_bifurcated_per_cation", h["bif"], hm["bifurcated_H_per_cation"])
            cmp_exact(s, g, f"{crit}_per_anion_accepted", h["acc"], [hm["per_anion"]["accepted"]])
            cmp_exact(s, g, f"{crit}_per_anion_donated", h["don"], [hm["per_anion"]["donated"]])
            cmp_exact(s, g, f"{crit}_per_anion_distinct_donors", h["dist"], [hm["per_anion"]["distinct_donor_ions"]])
            cmp_exact(s, g, f"{crit}_dims", h["dims"], [hm["network_dimensionality"][k]["dimensionality"] for k in
                                                       ("all", "cation-anion", "cation-cation", "anion-anion")])
            cmp(s, g, f"{crit}_mean_DA", float(np.mean([b["dDA"] for b in h["bonds"]])), hm["d_DA_mean"], 1e-4)
            if s in COD:
                pub = cif_published(s)
                at = r["atoms"]
                inv = np.linalg.inv(at.cell.array)
                nm = 0
                for p in pub:
                    hit = 0
                    for b in h["bonds"]:
                        dH = (at.positions[b["H"]] - p["rH"]) @ inv
                        dH = (dH - np.round(dH)) @ at.cell.array
                        if np.linalg.norm(dH) < 0.6 and np.linalg.norm(b["vHA"] - p["vHA"]) < 0.8:
                            hit += 1
                    nm += hit == 1
                cmp_exact(s, g, f"{crit}_published_matched", nm, hm["published_match"]["n_matched"])
                cmp_exact(s, g, f"{crit}_published_n", len(pub), hm["published_match"]["n_published"])
        if "sheets" in r:
            cmp(s, g, "sheet_polar_order", r["sheets"]["order"], MG["sheets"]["sheet_polar_order"], TOL_NUM)
            cmp_exact(s, g, "n_sheets", r["sheets"]["n"], MG["sheets"]["n_sheets"])
    # DFT comparison (polar salts, optics geometry)
    if PGS[s] != "mmm":
        r = analyse(s, "optgeom", geometry(s, "optgeom"))
        U = r["U"]
        F = np.einsum("si,sj,sk->ijk", U, U, U) / len(U)
        voigt = {"1": (0, 0), "2": (1, 1), "3": (2, 2), "4": (1, 2), "5": (0, 2), "6": (0, 1)}
        d = np.zeros((3, 3, 3))
        for k, v in J["chi2"]["at"]["1064"]["d_pm_V"].items():
            a_, b_ = voigt[k[2]]
            d[int(k[1]) - 1, a_, b_] = d[int(k[1]) - 1, b_, a_] = v[0]
        K = (d + np.transpose(d, (1, 2, 0)) + np.transpose(d, (2, 0, 1))) / 3.0
        vK = np.array([K[i, j, j] for i in range(3) for j in range(3)]).reshape(3, 3).sum(1)
        P1 = lambda T, v: (np.einsum("ij,k->ijk", np.eye(3), v) + np.einsum("ik,j->ijk", np.eye(3), v)
                           + np.einsum("jk,i->ijk", np.eye(3), v)) / 5.0
        dc = M["dft_comparison"]
        cmp(s, "optgeom", "cos_sim_F_Kd", float(np.sum(F * K) / np.linalg.norm(F) / np.linalg.norm(K)), dc["cos_sim_F_Kd"], 1e-5)
        cmp(s, "optgeom", "dipolar_fraction_Kd", float(np.sum(P1(K, vK) ** 2) / np.sum(K ** 2)), dc["dipolar_fraction_Kd"], 1e-6)
        vF = U.mean(0)
        cmp(s, "optgeom", "dipolar_fraction_F", float(np.sum(P1(F, vF) ** 2) / np.sum(F ** 2)), dc["dipolar_fraction_F"], 1e-5)
        cmp(s, "optgeom", "angle_u_vs_Kd_vector_axis", axdeg(vF, vK), dc["angle_mean_u_vs_Kd_vector_part_axis_deg"], TOL_ANG)
        cmp(s, "optgeom", "angle_u_vs_Kd_vector_signed", deg(vF, vK), dc["angle_mean_u_vs_Kd_vector_part_signed_deg"], TOL_ANG)
    print(f"{s}: checked", flush=True)

nfail = sum(1 for c in CMP if not c["ok"])
out = dict(script="analysis/s2_20261202/descriptors/check_descriptors_independent.py",
           script_md5=md5(os.path.abspath(__file__)), descriptors_json_md5=md5(A.descriptors), n_compared=len(CMP),
           n_fail=nfail, verdict="PASS" if nfail == 0 else "FAIL",
           max_diff={k: max((c["diff"] for c in CMP if c["quantity"].startswith(k) and c["diff"] is not None), default=None)
                     for k in ("theta_p", "mean_cos", "Phi", "S_ring", "director", "cos2", "p_", "cos_sim", "dipolar",
                               "angle", "sheet", "N_cat")},
           comparisons=CMP)
json.dump(out, open(A.out, "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
for c in CMP:
    if not c["ok"]:
        print("FAIL", c)
print(f"{out['verdict']}: {len(CMP)} comparisons, {nfail} failed")
sys.exit(0 if nfail == 0 else 1)
