#!/usr/bin/env python3
"""Cut the QM cation and its point-charge environment from the relaxed SA_NO3 crystal (DESIGN.md sections 2-3).

No coordinates are typed: positions come from the QE relax output (last frame, ASE), checked against the scf.in that
the later stages used; charges are Loewdin populations from the project's projwfc.out, renormalised per ion.
Light numpy work (run on msi, env 'py'):

  python cut_cluster.py --relax-out inputs/relax_fixedcell.out --scf-in inputs/scf.in \
      --projwfc-out inputs/projwfc.out --rc 15 --out cluster_rc15.json
"""
import argparse, hashlib, json, math, sys
from collections import Counter, deque
import numpy as np
from ase.io import read
from ase.neighborlist import NeighborList, natural_cutoffs

BOHR = 0.52917721092  # Angstrom
ZVAL = {"H": 1, "C": 4, "N": 5, "O": 6, "S": 6}   # QE pseudopotential valences (system_info electrons.qe.zval)
CATION = Counter({"C": 6, "H": 9, "N": 2, "O": 2, "S": 1})
ANION = Counter({"N": 1, "O": 3})


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def molecules(atoms, mult):
    cut = natural_cutoffs(atoms, mult=mult)
    nl = NeighborList(cut, self_interaction=False, bothways=True, skin=0.0)
    nl.update(atoms)
    n = len(atoms)
    mol = -np.ones(n, int)
    shift = np.zeros((n, 3), int)
    groups = []
    for s in range(n):
        if mol[s] >= 0:
            continue
        g = len(groups)
        mol[s] = g
        q = deque([s])
        members = [s]
        while q:
            i = q.popleft()
            idx, offs = nl.get_neighbors(i)
            for j, o in zip(idx, offs):
                sj = shift[i] + o
                if mol[j] < 0:
                    mol[j] = g
                    shift[j] = sj
                    members.append(j)
                    q.append(j)
                elif not np.array_equal(shift[j], sj):
                    sys.exit(f"ring closure through a periodic image at atoms {i}-{j}: not a molecular crystal cut")
        groups.append(sorted(members))
    pos = atoms.positions + shift @ atoms.cell.array
    return groups, pos


def parse_lowdin(path, n):
    lines = open(path).read().split("Lowdin Charges:")[-1].splitlines()
    tot = {}
    for l in lines:
        if "Atom #" in l and "total charge" in l:
            i = int(l.split("Atom #")[1].split(":")[0])
            if i not in tot:
                tot[i] = float(l.split("total charge =")[1].split(",")[0])
        if "Spilling" in l:
            spill = float(l.split()[-1])
            break
    assert sorted(tot) == list(range(1, n + 1)), "Loewdin block does not list every atom"
    return np.array([tot[i] for i in range(1, n + 1)]), spill


def ewald_potential(cell_b, pos_b, q, targets, eta, rcut, gcut):
    """Tin-foil Ewald potential (a.u.) at target sites (indices into pos_b), excluding self; neutral cell."""
    assert abs(q.sum()) < 1e-8
    V = abs(np.linalg.det(cell_b))
    rec = 2 * np.pi * np.linalg.inv(cell_b).T
    nr = [int(math.ceil(rcut * np.linalg.norm(np.linalg.inv(cell_b)[:, i]))) + 1 for i in range(3)]
    ng = [int(math.ceil(gcut / (2 * np.pi) * np.linalg.norm(cell_b[i]))) + 1 for i in range(3)]
    T = np.array([[a, b, c] for a in range(-nr[0], nr[0] + 1) for b in range(-nr[1], nr[1] + 1)
                  for c in range(-nr[2], nr[2] + 1)]) @ cell_b
    G = np.array([[a, b, c] for a in range(-ng[0], ng[0] + 1) for b in range(-ng[1], ng[1] + 1)
                  for c in range(-ng[2], ng[2] + 1) if (a, b, c) != (0, 0, 0)]) @ rec
    G2 = (G ** 2).sum(1)
    keep = G2 <= gcut ** 2
    G, G2 = G[keep], G2[keep]
    from scipy.special import erfc
    out = []
    for t in targets:
        r = pos_b[t]
        d = r[None, None, :] - pos_b[None, :, :] - T[:, None, :]       # (nT, nat, 3)
        dist = np.linalg.norm(d, axis=2)
        mask = dist > 1e-8
        real = (q[None, :] * np.where(mask, erfc(eta * dist) / np.where(mask, dist, 1), 0)).sum()
        phase = (r[None, :] - pos_b) @ G.T                              # (nat, nG)
        recip = (4 * np.pi / V) * (np.exp(-G2 / (4 * eta ** 2)) / G2 * (q[:, None] * np.cos(phase)).sum(0)).sum()
        out.append(real + recip - 2 * eta / math.sqrt(math.pi) * q[t])
    return np.array(out)


def ewald_selftest():
    a = 2.0  # nearest-neighbour distance 1 (bohr) in a conventional rock-salt cell of edge 2
    cell = np.eye(3) * a
    fr = np.array([[0, 0, 0], [.5, .5, 0], [.5, 0, .5], [0, .5, .5], [.5, 0, 0], [0, .5, 0], [0, 0, .5], [.5, .5, .5]])
    q = np.array([1, 1, 1, 1, -1, -1, -1, -1.0])
    phi = ewald_potential(cell, fr @ cell, q, [0], eta=1.5, rcut=6.0, gcut=15.0)[0]
    return -phi  # Madelung constant M = -phi(+1 site) * r_nn


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--relax-out", required=True)
    ap.add_argument("--scf-in", required=True)
    ap.add_argument("--projwfc-out", required=True)
    ap.add_argument("--rc", type=float, default=15.0)
    ap.add_argument("--diag-radii", default="10,15,20,25")
    ap.add_argument("--bond-mult", type=float, default=1.15)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    at = read(a.relax_out, format="espresso-out", index=-1)
    sc = read(a.scf_in, format="espresso-in")
    assert at.get_chemical_symbols() == sc.get_chemical_symbols(), "species order differs from scf.in"
    assert np.allclose(at.cell.array, sc.cell.array, atol=1e-5), "cell differs from scf.in"
    dfrac = at.get_scaled_positions() - sc.get_scaled_positions()
    dfrac -= np.round(dfrac)
    dmax = float(np.abs(dfrac @ at.cell.array).max())
    assert dmax < 1e-4, f"relax positions differ from scf.in by {dmax} A"

    sym = at.get_chemical_symbols()
    n = len(at)
    groups, pos = molecules(at, a.bond_mult)
    kinds = []
    for g in groups:
        c = Counter(sym[i] for i in g)
        kinds.append("cation" if c == CATION else "anion" if c == ANION else None)
    assert None not in kinds, f"unexpected fragment {[Counter(sym[i] for i in g) for g in groups]}"

    pops, spill = parse_lowdin(a.projwfc_out, n)
    qraw = np.array([ZVAL[s] for s in sym]) - pops
    q = qraw.copy()
    ion_raw = []
    for g, k in zip(groups, kinds):
        formal = 1.0 if k == "cation" else -1.0
        s = qraw[g].sum()
        ion_raw.append({"kind": k, "atoms": [int(i) for i in g], "raw_sum": round(float(s), 5)})
        q[g] += (formal - s) / len(g)

    qm_idx = groups[kinds.index("cation")]
    qm_pos = pos[qm_idx]
    qm_cent = qm_pos.mean(0)
    cell = at.cell.array

    # all ion images
    imgs = []  # (dist, kind, gi, n, positions, charges)
    R = 6
    dplane = 1.0 / np.linalg.norm(np.linalg.inv(cell), axis=0)    # lattice-plane spacings (A)
    ext = max(float(np.linalg.norm(pos[g] - pos[g].mean(0), axis=1).max()) for g in groups)
    assert R * dplane.min() > 26.0 + 2 * ext, "image range too small for the 26 A selection sphere"
    for gi, (g, k) in enumerate(zip(groups, kinds)):
        cen = pos[g].mean(0)
        for n1 in range(-R, R + 1):
            for n2 in range(-R, R + 1):
                for n3 in range(-R, R + 1):
                    t = np.array([n1, n2, n3]) @ cell
                    if g == qm_idx and (n1, n2, n3) == (0, 0, 0):
                        continue
                    d = float(np.linalg.norm(cen + t - qm_cent))
                    if d <= 26.0:
                        imgs.append((d, k, gi, (n1, n2, n3), pos[g] + t, q[g]))
    imgs.sort(key=lambda x: x[0])

    def cluster(rc):
        sel = [x for x in imgs if x[0] <= rc]
        removed = []
        tot = lambda s: sum(1 if x[1] == "cation" else -1 for x in s)
        while tot(sel) != -1:
            excess = "cation" if tot(sel) > -1 else "anion"
            j = max(i for i, x in enumerate(sel) if x[1] == excess)
            removed.append({"kind": excess, "centroid_dist_A": round(sel[j][0], 3)})
            sel.pop(j)
        P = np.concatenate([x[4] for x in sel])
        Q = np.concatenate([x[5] for x in sel])
        return sel, P, Q, removed

    # Ewald reference at the QM atoms (bohr, a.u.)
    m_test = ewald_selftest()
    cell_b = cell / BOHR
    pos_b = pos / BOHR
    eta, rcut, gcut = 0.30, 22.0, 3.2
    phi_full = ewald_potential(cell_b, pos_b, q, qm_idx, eta, rcut, gcut)
    # convergence check of the Ewald parameters
    phi_chk = ewald_potential(cell_b, pos_b, q, qm_idx, 0.25, 26.0, 2.8)
    qm_b = pos_b[qm_idx]
    own = np.array([sum(q[j] / np.linalg.norm(qm_b[ii] - qm_b[jj]) for jj, j in enumerate(qm_idx) if jj != ii)
                    for ii in range(len(qm_idx))])
    phi_ew = phi_full - own          # environment only (QM cation's own origin-image atoms removed)
    X = np.hstack([np.ones((len(qm_idx), 1)), qm_b])

    def field_fit(phi):
        c, *_ = np.linalg.lstsq(X, phi, rcond=None)
        res = phi - X @ c
        return -c[1:], float(np.sqrt((res ** 2).mean()))

    E_ew, res_ew = field_fit(phi_ew)
    diag = {"ewald_selftest_rocksalt_madelung": round(float(m_test), 6),
            "ewald_param_check_max_abs_diff_au": float(np.abs(phi_full - phi_chk).max()),
            "ewald_env_potential_at_qm_atoms_au": [round(float(x), 6) for x in phi_ew],
            "ewald_env_uniform_field_au": [round(float(x), 6) for x in E_ew],
            "ewald_env_rms_after_field_fit_au": round(res_ew, 6),
            "ewald_env_rms_meanremoved_au": round(float(np.std(phi_ew)), 6),
            "radii": {}}
    for rc in [float(x) for x in a.diag_radii.split(",")]:
        sel, P, Q, removed = cluster(rc)
        Pb = P / BOHR
        phi_cl = np.array([(Q / np.linalg.norm(Pb - r, axis=1)).sum() for r in qm_b])
        E_d, res_d = field_fit(phi_cl - phi_ew)
        diag["radii"][f"{rc:g}"] = {"n_ions": len(sel), "n_charges": int(len(Q)),
                                    "mm_charge": round(float(Q.sum()), 8), "removed_for_neutrality": removed,
                                    "uniform_field_diff_cluster_minus_ewald_au": [round(float(x), 6) for x in E_d],
                                    "uniform_field_diff_norm_au": round(float(np.linalg.norm(E_d)), 6),
                                    "rms_diff_after_const_and_field_fit_au": round(res_d, 6),
                                    "rms_diff_meanremoved_au": round(float(np.std(phi_cl - phi_ew)), 6)}

    sel, P, Q, removed = cluster(a.rc)
    dmin = float(min(np.linalg.norm(P - r, axis=1).min() for r in qm_pos))
    mm_dip = float(np.linalg.norm(((P - qm_cent) * Q[:, None]).sum(0) / BOHR))
    out = {
        "system": "SA_NO3",
        "sources": {
            "relax_out": {"path": a.relax_out, "md5": md5(a.relax_out), "frame": "last (ASE espresso-out index -1)"},
            "scf_in": {"path": a.scf_in, "md5": md5(a.scf_in), "max_pos_diff_vs_relax_A": dmax},
            "projwfc_out": {"path": a.projwfc_out, "md5": md5(a.projwfc_out), "spilling": spill},
        },
        "frame": "crystal Cartesian frame of the calculation cell: x || a, y || b, z = x cross y (system_info 'frame')",
        "cell_A": cell.tolist(),
        "bond_mult": a.bond_mult,
        "fragments": [{"kind": k, "n_atoms": len(g), "atoms_0based": [int(i) for i in g]} for g, k in zip(groups, kinds)],
        "ion_charge_raw_sums": ion_raw,
        "charge_scheme": "q = Zval - Loewdin total (projwfc.out), renormalised per ion to +1/-1 by an equal shift per atom",
        "qm": {"atoms_0based": [int(i) for i in qm_idx], "symbols": [sym[i] for i in qm_idx],
               "positions_A": qm_pos.round(8).tolist(), "charge": 1,
               "centroid_A": qm_cent.round(6).tolist(),
               "loewdin_charges_renorm": [round(float(q[i]), 6) for i in qm_idx]},
        "mm": {"rc_A": a.rc, "selection": "whole ions with centroid within rc of the QM centroid; QM cation excluded",
               "n_ions": len(sel), "n_cations": sum(1 for x in sel if x[1] == "cation"),
               "n_anions": sum(1 for x in sel if x[1] == "anion"), "removed_for_neutrality": removed,
               "total_charge": round(float(Q.sum()), 10), "min_qm_mm_distance_A": round(dmin, 4),
               "dipole_about_qm_centroid_au": round(mm_dip, 4),
               "positions_A": P.round(8).tolist(), "charges": Q.round(8).tolist()},
        "embedding_diagnostic": diag,
    }
    # equivalent-atom check: the two cations of the primitive cell are glide images; their charges should match
    cats = [g for g, k in zip(groups, kinds) if k == "cation"]
    if len(cats) == 2:
        out["charge_equivalence_check_max_abs_diff"] = float(np.abs(np.sort(q[cats[0]]) - np.sort(q[cats[1]])).max())
    json.dump(out, open(a.out, "w"), indent=1)
    with open(a.out.replace(".json", "_qm.xyz"), "w") as f:
        f.write(f"{len(qm_idx)}\nSA_NO3 QM cation, crystal Cartesian frame (A), from {a.relax_out}\n")
        for s, r in zip(out["qm"]["symbols"], qm_pos):
            f.write(f"{s} {r[0]:.8f} {r[1]:.8f} {r[2]:.8f}\n")
    print(json.dumps({k: out[k] for k in ("sources", "ion_charge_raw_sums")}, indent=1))
    print(json.dumps({k: v for k, v in out["mm"].items() if k not in ("positions_A", "charges")}, indent=1))
    print(json.dumps({k: v for k, v in diag.items() if k != "ewald_env_potential_at_qm_atoms_au"}, indent=1))
    print("qm charges", out["qm"]["loewdin_charges_renorm"], "sum", round(sum(out["qm"]["loewdin_charges_renorm"]), 6))
    print("charge equivalence", out.get("charge_equivalence_check_max_abs_diff"))


if __name__ == "__main__":
    main()
