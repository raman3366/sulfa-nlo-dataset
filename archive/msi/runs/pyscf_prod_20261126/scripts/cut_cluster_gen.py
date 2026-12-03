#!/usr/bin/env python3
"""Generalised cluster cutter for the PySCF production (DESIGN.md section 6.1; owner decisions OD-1..OD-4, TD-2).

Derived from analysis/pyscf_cpks_validation_20261120/cut_cluster.py (the gate cutter, SA_NO3 only). The algorithm is
kept: geometry = last frame of the QE relax output (ASE), checked against the scf.in that the later stages used; ions
by connectivity (ASE natural cutoffs x 1.15, unwrapped by BFS, ring closure through an image stops the script); whole
ions with centroid <= R_c of the QM centroid; neutrality by removing the farthest ions of the excess sign (the gate
order: images generated gi, n1, n2, n3 and stably sorted by centroid distance); tin-foil Ewald reference potential of
the infinite point-charge crystal; constant + uniform-field fit of phi_cluster - phi_Ewald.

What is new (DESIGN.md 6.1-6.5):
  - all five salts: anion composition and formal charge per salt; ZVAL with P 5, Cl 7 (system_info electrons.qe.zval);
  - QM = first cation, first anion, or (SA_H2PO4, OD-5) the first anion + the anion its O-H...O(anion) H bond reaches;
  - MM charge = -q_QM exactly (+2 for SO4 2-): neutrality loop generalised to formal charges, asserted to terminate;
  - charge models: 'loewdin' (gate: q = Zval - N_Loewdin, equal shift per atom to the formal ion charge) and 'espsc'
    (per-atom charges of the QM cation / QM anion, mapped onto every symmetry image by the atom correspondence of the
    space-group operation; averaged over the ion's site group, order 2 for SO4 2-);
  - Ewald correction (OD-2 = E2): uniform field E_fit fitted on two point sets, (a) the QM nuclei (the gate's set;
    undetermined for a 1-atom ion) and (b) the QM nuclei + 26-point Lebedev spheres of 1.0 A around each nucleus
    (TD-2 default); the correction written for the SCF is F0 = -E_fit(b) ('ewald_correction_field_au'); both fits,
    |E_fit(b) - E_fit(a)| and the implied |beta_vec| shift at the gate slope are recorded;
  - the Ewald potential is evaluated through a kernel K (targets x cell atoms), linear in the charges, so the SC-ESP
    loop (sc_esp_charges.py) reuses it for every charge update; at a QM nucleus it equals the gate's formula.
  - output: the gate's cluster JSON schema (qm.symbols, qm.positions_A, qm.charge, mm.positions_A, mm.charges, sources,
    frame), read unchanged by cpks_ff_validate.py (md5 0693a55d); positions and charges at full precision (the MM sum
    is -q_QM to ~1e-13; the gate rounded to 8 decimals).
Frame: crystal Cartesian frame of the calculation cell (x || a, y in the a-b plane (|| b), z = x cross y).
Light numpy work; no PySCF.

usage:
  cut_cluster_gen.py --salt SA_NO3 --relax-out R --scf-in S --projwfc-out P --qm cation --charges loewdin --rc 15 \
      [--espsc-json charges/SA_NO3/espsc_final.json] [--fit-set spheres|nuclei] [--diag-radii 10,15,20,25] --out X.json
"""
import argparse, hashlib, json, math, sys
from collections import Counter, deque
import numpy as np

BOHR = 0.52917721092  # Angstrom (the gate's value)
ZVAL = {"H": 1, "C": 4, "N": 5, "O": 6, "S": 6, "P": 5, "Cl": 7}     # system_info electrons.qe.zval
CATION = Counter({"C": 6, "H": 9, "N": 2, "O": 2, "S": 1})
ANIONS = {"SA_Cl": (Counter({"Cl": 1}), -1), "SA_SO4": (Counter({"S": 1, "O": 4}), -2),
          "SA_NO3": (Counter({"N": 1, "O": 3}), -1), "SA_H2PO4": (Counter({"P": 1, "O": 4, "H": 2}), -1),
          "SA_ClO4": (Counter({"Cl": 1, "O": 4}), -1)}
SALTS = ["SA_Cl", "SA_SO4", "SA_NO3", "SA_H2PO4", "SA_ClO4"]
FRAME = "crystal Cartesian frame of the calculation cell: x || a, y || b, z = x cross y (system_info 'frame')"
EWALD = dict(eta=0.30, rcut=22.0, gcut=3.2)            # gate parameters (bohr units)
EWALD_CHECK = dict(eta=0.25, rcut=26.0, gcut=2.8)      # gate convergence check
# gate slope (DESIGN.md 6.3): |beta_vec| 294.024 (pc) -> 126.867 a.u. (pc + field (0.007319, 0.001772, -0.005195) a.u.)
GATE_SLOPE_BETA_PER_FIELD = (294.024 - 126.867) / math.sqrt(0.007319 ** 2 + 0.001772 ** 2 + 0.005195 ** 2)
_s2, _s3 = 1 / math.sqrt(2), 1 / math.sqrt(3)
LEBEDEV26 = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]]
                     + [[a * _s2, b * _s2, 0] for a in (1, -1) for b in (1, -1)]
                     + [[a * _s2, 0, b * _s2] for a in (1, -1) for b in (1, -1)]
                     + [[0, a * _s2, b * _s2] for a in (1, -1) for b in (1, -1)]
                     + [[a * _s3, b * _s3, c * _s3] for a in (1, -1) for b in (1, -1) for c in (1, -1)], float)


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


# ------------------------------------------------------------------------------------------------ crystal
def molecules(atoms, mult):
    """The gate's connectivity search (cut_cluster.py l.27-56), unchanged."""
    from ase.neighborlist import NeighborList, natural_cutoffs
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
        groups.append(sorted(int(i) for i in members))     # plain ints (ASE returns numpy int64)
    pos = atoms.positions + shift @ atoms.cell.array
    return groups, pos


def parse_lowdin(path, n):
    """The gate's Loewdin parser (cut_cluster.py l.59-71), unchanged."""
    lines = open(path).read().split("Lowdin Charges:")[-1].splitlines()
    tot = {}
    spill = None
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


class Crystal:
    """One salt's calculation cell: ions, formal charges, symmetry maps, Loewdin charges."""

    def __init__(self, salt, relax_out, scf_in, projwfc_out=None, bond_mult=1.15, symprec=1e-3, map_tol=0.02):
        from ase.io import read
        if salt not in ANIONS:
            raise SystemExit(f"unknown salt {salt}")
        self.salt = salt
        self.paths = {"relax_out": relax_out, "scf_in": scf_in, "projwfc_out": projwfc_out}
        at = read(relax_out, format="espresso-out", index=-1)
        sc = read(scf_in, format="espresso-in")
        assert at.get_chemical_symbols() == sc.get_chemical_symbols(), "species order differs from scf.in"
        assert np.allclose(at.cell.array, sc.cell.array, atol=1e-5), "cell differs from scf.in"
        dfrac = at.get_scaled_positions() - sc.get_scaled_positions()
        dfrac -= np.round(dfrac)
        self.dmax = float(np.abs(dfrac @ at.cell.array).max())
        assert self.dmax < 1e-4, f"relax positions differ from scf.in by {self.dmax} A"
        self.atoms = at
        self.cell = at.cell.array.copy()
        self.sym = at.get_chemical_symbols()
        self.n = len(at)
        self.bond_mult = bond_mult
        self.groups, self.pos = molecules(at, bond_mult)
        an_comp, an_q = ANIONS[salt]
        self.anion_formal = an_q
        self.kinds, self.formal = [], []
        for g in self.groups:
            c = Counter(self.sym[i] for i in g)
            k = "cation" if c == CATION else "anion" if c == an_comp else None
            assert k is not None, f"unexpected fragment {c} in {salt}"
            self.kinds.append(k)
            self.formal.append(1 if k == "cation" else an_q)
        assert sum(self.formal) == 0, "cell is not neutral in formal charges"
        self.atom_ion = np.empty(self.n, int)
        self.local = np.empty(self.n, int)
        for gi, g in enumerate(self.groups):
            for li, i in enumerate(g):
                self.atom_ion[i], self.local[i] = gi, li
        self.ref = {k: self.kinds.index(k) for k in ("cation", "anion")}
        self.symprec, self.map_tol = symprec, map_tol
        self._maps = None
        self.loewdin = None
        if projwfc_out:
            pops, spill = parse_lowdin(projwfc_out, self.n)
            qraw = np.array([ZVAL[s] for s in self.sym], float) - pops
            q = qraw.copy()
            raw = []
            for g, k, f in zip(self.groups, self.kinds, self.formal):
                s = qraw[g].sum()
                raw.append({"kind": k, "atoms": [int(i) for i in g], "raw_sum": round(float(s), 5)})
                q[g] += (f - s) / len(g)
            self.loewdin = {"q": q, "raw_sums": raw, "spilling": spill}

    # -------------------------------------------------------------------------------------- symmetry
    def symmetry_ops(self):
        import spglib
        ds = spglib.get_symmetry_dataset((self.cell, self.atoms.get_scaled_positions(),
                                          self.atoms.get_atomic_numbers()), symprec=self.symprec)
        return ds.international, [np.array(W, float) for W in ds.rotations], [np.array(t, float) for t in
                                                                               ds.translations]

    def cart_rotation(self, W):
        """R = A^T W A^-T (A: lattice vectors as rows): r' = R r for the linear part of the operation."""
        A = self.cell
        return A.T @ W @ np.linalg.inv(A).T

    def maps(self):
        """For each ion k: the first operation g (spglib order) that maps the reference ion of its kind onto k atom by
        atom (<= map_tol A, minimum image, same species), the atom permutation, the RMSD and R_g; plus the site group
        of each reference ion (all operations mapping it onto itself)."""
        if self._maps is not None:
            return self._maps
        sg, Ws, ts = self.symmetry_ops()
        frac = self.atoms.get_scaled_positions()
        inv = np.linalg.inv(self.cell)
        out = {"spacegroup": sg, "n_ops": len(Ws), "ions": {}, "site_group": {}, "max_R_orth_err": 0.0}
        for kind, ref in self.ref.items():
            g_atoms = self.groups[ref]
            xr = self.pos[g_atoms] @ inv
            for gidx, (W, t) in enumerate(zip(Ws, ts)):
                xp = xr @ W.T + t
                perm, dists = [], []
                for i, x in enumerate(xp):
                    d = frac - x
                    d -= np.round(d)
                    dist = np.linalg.norm(d @ self.cell, axis=1)
                    j = int(np.argmin(dist))
                    if dist[j] > self.map_tol or self.sym[j] != self.sym[g_atoms[i]]:
                        perm = None
                        break
                    perm.append(j)
                    dists.append(float(dist[j]))
                if perm is None:
                    continue
                ions = {int(self.atom_ion[j]) for j in perm}
                if len(ions) != 1:
                    continue
                k = ions.pop()
                R = self.cart_rotation(W)
                err = float(np.abs(R @ R.T - np.eye(3)).max())
                out["max_R_orth_err"] = max(out["max_R_orth_err"], err)
                rec = {"op": gidx, "perm": perm, "rmsd_A": float(np.sqrt(np.mean(np.square(dists)))),
                       "R": R, "det": float(np.linalg.det(R))}
                if k == ref:
                    out["site_group"].setdefault(kind, []).append(rec)
                if k not in out["ions"]:
                    out["ions"][k] = rec
        missing = [k for k in range(len(self.groups)) if k not in out["ions"]]
        assert not missing, f"ions not mapped from the reference ion by any operation: {missing} (Z' > 1?)"
        assert out["max_R_orth_err"] < 1e-10, f"R R^T != 1: {out['max_R_orth_err']}"
        self._maps = out
        return out

    def site_symmetrise_charges(self, kind, q_ref):
        """Average per-atom charges of the reference ion over its site group (order 2 for SO4 2-)."""
        m = self.maps()
        q_ref = np.asarray(q_ref, float)
        acc = np.zeros_like(q_ref)
        hs = m["site_group"][kind]
        for h in hs:
            loc = [int(self.local[j]) for j in h["perm"]]       # ref-local index of the image of atom i
            acc += q_ref[loc]
        assert all(self.atom_ion[j] == self.ref[kind] for h in hs for j in h["perm"])
        return acc / len(hs), len(hs)

    def espsc_cell_charges(self, q_cat, q_an):
        """Cell charges from per-atom charges of the reference cation / anion (their atom order = group order)."""
        m = self.maps()
        q = np.full(self.n, np.nan)
        for kind, qr in (("cation", q_cat), ("anion", q_an)):
            qr, _ = self.site_symmetrise_charges(kind, qr)
            for k, rec in m["ions"].items():
                if self.kinds[k] != kind:
                    continue
                for i, j in enumerate(rec["perm"]):
                    q[j] = qr[i]
        assert np.isfinite(q).all()
        return q

    def charges(self, model, espsc=None):
        if model == "loewdin":
            assert self.loewdin is not None, "loewdin charges need --projwfc-out"
            return self.loewdin["q"].copy()
        if model == "espsc":
            return self.espsc_cell_charges(espsc["cation"]["q"], espsc["anion"]["q"])
        raise SystemExit(f"unknown charge model {model}")

    # -------------------------------------------------------------------------------------- QM choice
    def qm_set(self, which):
        """List of (ion index, lattice shift (3,) int) forming the QM region."""
        if which in ("cation", "anion"):
            return [(self.ref[which], (0, 0, 0))]
        if which == "anionpair":
            ref = self.ref["anion"]
            hs = [self.pos[i] for i in self.groups[ref] if self.sym[i] == "H"]
            assert hs, "anion pair needs an anion with H (SA_H2PO4)"
            best = (9e9, None)
            for gi, k in enumerate(self.kinds):
                if k != "anion":
                    continue
                for n in np.ndindex(5, 5, 5):
                    n = tuple(int(x) - 2 for x in n)
                    if gi == ref and n == (0, 0, 0):
                        continue
                    t = np.array(n) @ self.cell
                    for j in self.groups[gi]:
                        if self.sym[j] != "O":
                            continue
                        d = min(float(np.linalg.norm(self.pos[j] + t - h)) for h in hs)
                        if d < best[0]:
                            best = (d, (gi, n))
            assert best[0] < 2.0, f"no anion-anion O-H...O contact below 2.0 A (shortest {best[0]:.3f})"
            self.pair_contact_A = best[0]
            return [(ref, (0, 0, 0)), best[1]]
        raise SystemExit(f"unknown QM choice {which}")

    def qm_atoms(self, qmset):
        """cell atom indices, positions (A), symbols of the QM region (ion by ion, group order)."""
        idx, P, S = [], [], []
        for gi, n in qmset:
            t = np.array(n) @ self.cell
            for i in self.groups[gi]:
                idx.append(int(i))
                P.append(self.pos[i] + t)
                S.append(self.sym[i])
        return idx, np.array(P), S

    def images(self, qmset, qm_cent, r_sel):
        """Gate image list (cut_cluster.py l.155-172): (dist, kind, gi, n, positions, cell atom indices), sorted."""
        dplane = 1.0 / np.linalg.norm(np.linalg.inv(self.cell), axis=0)
        ext = max(float(np.linalg.norm(self.pos[g] - self.pos[g].mean(0), axis=1).max()) for g in self.groups)
        off = max(float(np.linalg.norm(qm_cent - self.pos[g].mean(0))) for g in self.groups)
        R = max(6, int(math.ceil((r_sel + 2 * ext + off) / dplane.min())) + 1)
        assert R * dplane.min() > r_sel + 2 * ext, "image range too small for the selection sphere"
        skip = {(gi, tuple(n)) for gi, n in qmset}
        imgs = []
        for gi, (g, k) in enumerate(zip(self.groups, self.kinds)):
            cen = self.pos[g].mean(0)
            for n1 in range(-R, R + 1):
                for n2 in range(-R, R + 1):
                    for n3 in range(-R, R + 1):
                        if (gi, (n1, n2, n3)) in skip:
                            continue
                        t = np.array([n1, n2, n3]) @ self.cell
                        d = float(np.linalg.norm(cen + t - qm_cent))
                        if d <= r_sel:
                            imgs.append((d, k, gi, (n1, n2, n3), self.pos[g] + t, list(g)))
        imgs.sort(key=lambda x: x[0])
        return imgs


def select(imgs, crystal, rc, target):
    """Whole ions with centroid <= rc; then remove the farthest ions of the excess sign until the formal MM charge is
    `target` (= -q_QM). The gate rule (cut_cluster.py l.174-185) generalised to formal charges; must terminate."""
    sel = [x for x in imgs if x[0] <= rc]
    removed = []
    qf = lambda x: crystal.formal[x[2]]
    tot = sum(qf(x) for x in sel)
    for _ in range(10000):
        if tot == target:
            break
        sign = 1 if tot > target else -1          # remove an ion carrying the excess sign
        j = max(i for i, x in enumerate(sel) if qf(x) * sign > 0)
        removed.append({"kind": sel[j][1], "centroid_dist_A": round(sel[j][0], 3), "formal": qf(sel[j])})
        tot -= qf(sel[j])
        sel.pop(j)
    else:
        raise AssertionError("neutrality loop did not terminate")
    assert tot == target
    return sel, removed


# ------------------------------------------------------------------------------------------------ Ewald
def ewald_potential(cell_b, pos_b, q, targets, eta, rcut, gcut):
    """The gate's tin-foil Ewald potential at atom sites (cut_cluster.py l.74-99), unchanged (self-test only)."""
    assert abs(q.sum()) < 1e-8
    from scipy.special import erfc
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
    out = []
    for t in targets:
        r = pos_b[t]
        d = r[None, None, :] - pos_b[None, :, :] - T[:, None, :]
        dist = np.linalg.norm(d, axis=2)
        mask = dist > 1e-8
        real = (q[None, :] * np.where(mask, erfc(eta * dist) / np.where(mask, dist, 1), 0)).sum()
        phase = (r[None, :] - pos_b) @ G.T
        recip = (4 * np.pi / V) * (np.exp(-G2 / (4 * eta ** 2)) / G2 * (q[:, None] * np.cos(phase)).sum(0)).sum()
        out.append(real + recip - 2 * eta / math.sqrt(math.pi) * q[t])
    return np.array(out)


def ewald_selftest():
    """Rock-salt Madelung constant (the gate's self-test): must be 1.747565."""
    a = 2.0
    cell = np.eye(3) * a
    fr = np.array([[0, 0, 0], [.5, .5, 0], [.5, 0, .5], [0, .5, .5], [.5, 0, 0], [0, .5, 0], [0, 0, .5], [.5, .5, .5]])
    q = np.array([1, 1, 1, 1, -1, -1, -1, -1.0])
    return -ewald_potential(cell, fr @ cell, q, [0], eta=1.5, rcut=6.0, gcut=15.0)[0]


def ewald_kernel(cell_b, pos_b, targets_b, eta, rcut, gcut):
    """K (ntarget, nat): phi(r_t) = sum_j K[t, j] q_j for a neutral cell q (tin-foil Ewald, a.u.). A term whose
    distance is < 1e-8 bohr (target on an atom image) is left out and replaced by the self term -2 eta/sqrt(pi), as in
    the gate, so at an atom site K q = lim (phi - q_atom/|r - r_atom|). The real-space image range covers every
    (target, atom) pair: n_i = ceil(max |frac_i(r_t - r_j)| + rcut |A^-1 col i|) + 1."""
    from scipy.special import erfc
    V = abs(np.linalg.det(cell_b))
    inv = np.linalg.inv(cell_b)
    rec = 2 * np.pi * inv.T
    span = np.abs((targets_b[:, None, :] - pos_b[None, :, :]) @ inv).reshape(-1, 3).max(0)
    nr = [int(math.ceil(span[i] + rcut * np.linalg.norm(inv[:, i]))) + 1 for i in range(3)]
    ng = [int(math.ceil(gcut / (2 * np.pi) * np.linalg.norm(cell_b[i]))) + 1 for i in range(3)]
    T = np.array([[a, b, c] for a in range(-nr[0], nr[0] + 1) for b in range(-nr[1], nr[1] + 1)
                  for c in range(-nr[2], nr[2] + 1)]) @ cell_b
    G = np.array([[a, b, c] for a in range(-ng[0], ng[0] + 1) for b in range(-ng[1], ng[1] + 1)
                  for c in range(-ng[2], ng[2] + 1) if (a, b, c) != (0, 0, 0)]) @ rec
    G2 = (G ** 2).sum(1)
    keep = G2 <= gcut ** 2
    G, G2 = G[keep], G2[keep]
    wG = (4 * np.pi / V) * np.exp(-G2 / (4 * eta ** 2)) / G2
    nat = len(pos_b)
    K = np.zeros((len(targets_b), nat))
    for it, r in enumerate(targets_b):
        d = r[None, None, :] - pos_b[None, :, :] - T[:, None, :]
        dist = np.linalg.norm(d, axis=2)
        near = dist < rcut + 1.0                       # erfc(eta (rcut + 1)) < 1e-20 for the parameters used
        mask = dist > 1e-8
        use = near & mask
        K[it] = np.where(use, erfc(eta * dist) / np.where(mask, dist, 1), 0).sum(0)
        K[it] -= 2 * eta / math.sqrt(math.pi) * (~mask).sum(0)
        phase = (r[None, :] - pos_b) @ G.T
        K[it] += np.cos(phase) @ wG
    return K


def qm_subtraction(targets_b, qm_pos_b, qm_idx, nat):
    """S (ntarget, nat): sum over QM atoms a (cell atom j(a), actual position R_a) of 1/|r_t - R_a| (0 when r_t is on
    R_a, whose term the kernel already replaced by the self term). phi_env = (K - S) q (gate: phi_full - own)."""
    S = np.zeros((len(targets_b), nat))
    for a, j in enumerate(qm_idx):
        d = np.linalg.norm(targets_b - qm_pos_b[a], axis=1)
        m = d > 1e-8
        S[m, j] += 1.0 / d[m]
    return S


def cluster_kernel(targets_b, sel, nat):
    """C (ntarget, nat): phi_cluster(r_t) = sum over the MM sites m (image of cell atom j(m)) q_j/|P_m - r_t|."""
    C = np.zeros((len(targets_b), nat))
    for x in sel:
        Pb = x[4] / BOHR
        for p, j in zip(Pb, x[5]):
            C[:, j] += 1.0 / np.linalg.norm(targets_b - p, axis=1)
    return C


def fit_points(qm_pos_A, which):
    if which == "nuclei":
        return qm_pos_A.copy()
    if which == "spheres":
        pts = [qm_pos_A]
        for r in qm_pos_A:
            pts.append(r + 1.0 * LEBEDEV26)
        return np.vstack(pts)
    raise SystemExit(f"unknown fit set {which}")


def field_fit(pts_b, phi, min_extent_b=0.2):
    """Constant + uniform-field least squares of phi on the points; returns E = -grad (a.u.), rms, rank. A field
    component is only determined if the points extend in every direction: the smallest singular value of the centred
    point matrix / sqrt(n) (an RMS extent) must be >= min_extent_b bohr, else (None, None, rank) (a 1-atom ion, or the
    nuclei of a planar ion such as NO3-)."""
    X = np.hstack([np.ones((len(pts_b), 1)), pts_b])
    rank = int(np.linalg.matrix_rank(X))
    cen = pts_b - pts_b.mean(0)
    smin = float(np.linalg.svd(cen, compute_uv=False).min()) / math.sqrt(len(pts_b)) if len(pts_b) >= 3 else 0.0
    if rank < 4 or smin < min_extent_b:
        return None, None, min(rank, 3)
    c, *_ = np.linalg.lstsq(X, phi, rcond=None)
    res = phi - X @ c
    return -c[1:], float(np.sqrt((res ** 2).mean())), rank


# ------------------------------------------------------------------------------------------------ one cluster
class ClusterBuilder:
    """Selection + kernels for one QM choice of one crystal; charges can change (SC-ESP loop) without recomputing."""

    def __init__(self, cr, which, rc, diag_radii=(), ewald=EWALD, check=True):
        self.cr, self.which, self.rc = cr, which, float(rc)
        self.qmset = cr.qm_set(which)
        self.qm_idx, self.qm_pos, self.qm_sym = cr.qm_atoms(self.qmset)
        self.qm_charge = sum(cr.formal[gi] for gi, _ in self.qmset)
        self.qm_cent = self.qm_pos.mean(0)
        self.diag_radii = sorted({float(x) for x in diag_radii} | {self.rc})
        r_sel = max(26.0, max(self.diag_radii) + 1.0)
        imgs = cr.images(self.qmset, self.qm_cent, r_sel)
        self.sel = {}
        for r in self.diag_radii:
            self.sel[r] = select(imgs, cr, r, -self.qm_charge)
        cell_b, pos_b = cr.cell / BOHR, cr.pos / BOHR
        self.pts = {k: fit_points(self.qm_pos, k) for k in ("nuclei", "spheres")}
        self.K, self.C = {}, {}
        for k, pts in self.pts.items():
            tb = pts / BOHR
            S = qm_subtraction(tb, self.qm_pos / BOHR, self.qm_idx, cr.n)
            self.K[k] = ewald_kernel(cell_b, pos_b, tb, **ewald) - S
            if check and k == "nuclei":
                self.K_check = ewald_kernel(cell_b, pos_b, tb, **EWALD_CHECK) - S
            self.C[k] = {r: cluster_kernel(tb, self.sel[r][0], cr.n) for r in self.diag_radii}

    def mm(self, q_cell, rc=None):
        sel, removed = self.sel[self.rc if rc is None else float(rc)]
        P = np.concatenate([x[4] for x in sel])
        Q = np.concatenate([q_cell[x[5]] for x in sel])
        return sel, P, Q, removed

    def fields(self, q_cell):
        """Ewald diagnostics for every radius on both point sets (a.u.)."""
        assert abs(q_cell.sum()) < 1e-10, f"cell of charges not neutral: {q_cell.sum()}"
        out = {"cell_charge_sum": float(q_cell.sum()), "radii": {}}
        phi_env = {k: self.K[k] @ q_cell for k in self.K}
        out["ewald_param_check_max_abs_diff_au"] = float(np.abs((self.K_check - self.K["nuclei"]) @ q_cell).max()) \
            if hasattr(self, "K_check") else None
        En, rn, rk = field_fit(self.pts["nuclei"] / BOHR, phi_env["nuclei"])
        out["ewald_env_potential_at_qm_atoms_au"] = phi_env["nuclei"].tolist()
        out["ewald_env_uniform_field_nuclei_au"] = None if En is None else En.tolist()
        for r in self.diag_radii:
            sel, removed = self.sel[r]
            rec = {"n_ions": len(sel), "n_charges": int(sum(len(x[5]) for x in sel)),
                   "mm_formal_charge": int(sum(self.cr.formal[x[2]] for x in sel)),
                   "removed_for_neutrality": removed}
            for k in ("nuclei", "spheres"):
                diff = self.C[k][r] @ q_cell - phi_env[k]
                E, rms, rank = field_fit(self.pts[k] / BOHR, diff)
                rec[k] = {"n_points": len(self.pts[k]), "rank": rank,
                          "uniform_field_diff_cluster_minus_ewald_au": None if E is None else E.tolist(),
                          "uniform_field_diff_norm_au": None if E is None else float(np.linalg.norm(E)),
                          "rms_diff_after_const_and_field_fit_au": rms,
                          "rms_diff_meanremoved_au": float(np.std(diff))}
            if rec["nuclei"]["uniform_field_diff_cluster_minus_ewald_au"] is not None:
                dE = np.array(rec["spheres"]["uniform_field_diff_cluster_minus_ewald_au"]) - \
                    np.array(rec["nuclei"]["uniform_field_diff_cluster_minus_ewald_au"])
                rec["fit_set_difference_norm_au"] = float(np.linalg.norm(dE))
                rec["implied_beta_vec_shift_au_at_gate_slope"] = float(np.linalg.norm(dE) * GATE_SLOPE_BETA_PER_FIELD)
            else:
                rec["fit_set_difference_norm_au"] = None
                rec["implied_beta_vec_shift_au_at_gate_slope"] = None
            out["radii"][f"{r:g}"] = rec
        return out

    def correction_field(self, q_cell, fit_set="spheres", rc=None):
        """F0 = -E_fit (a.u.): the static uniform field that cancels the cluster-vs-Ewald field (OD-2 = E2)."""
        r = self.rc if rc is None else float(rc)
        phi_env = self.K[fit_set] @ q_cell
        E, rms, rank = field_fit(self.pts[fit_set] / BOHR, self.C[fit_set][r] @ q_cell - phi_env)
        if E is None:
            raise SystemExit(f"fit set {fit_set} cannot determine a field for this QM region (rank {rank})")
        return -E, rms

    def to_json(self, q_cell, model, fit_set="spheres", espsc_src=None, extra=None, rc=None):
        cr = self.cr
        rc = self.rc if rc is None else float(rc)
        sel, P, Q, removed = self.mm(q_cell, rc)
        F0, rms = self.correction_field(q_cell, fit_set, rc)
        dmin = float(min(np.linalg.norm(P - r, axis=1).min() for r in self.qm_pos))
        mm_dip = float(np.linalg.norm(((P - self.qm_cent) * Q[:, None]).sum(0) / BOHR))
        diag = self.fields(q_cell)
        diag["ewald_selftest_rocksalt_madelung"] = round(float(ewald_selftest()), 6)
        src = {"relax_out": {"path": cr.paths["relax_out"], "md5": md5(cr.paths["relax_out"]),
                             "frame": "last (ASE espresso-out index -1)"},
               "scf_in": {"path": cr.paths["scf_in"], "md5": md5(cr.paths["scf_in"]),
                          "max_pos_diff_vs_relax_A": cr.dmax}}
        if cr.paths["projwfc_out"]:
            src["projwfc_out"] = {"path": cr.paths["projwfc_out"], "md5": md5(cr.paths["projwfc_out"]),
                                  "spilling": cr.loewdin["spilling"]}
        if espsc_src:
            src["espsc_charges"] = {"path": espsc_src, "md5": md5(espsc_src)}
        scheme = {"loewdin": "q = Zval - Loewdin total (projwfc.out), renormalised per ion to its formal charge by an "
                             "equal shift per atom (C1, the gate scheme)",
                  "espsc": "self-consistent embedded ESP charges of the QM cation and QM anion (C3, OD-1), mapped onto "
                           "every image by the space-group atom correspondence, site-symmetrised"}[model]
        m = cr.maps()
        out = {
            "system": cr.salt, "qm_choice": self.which, "charge_model": model, "sources": src, "frame": FRAME,
            "cell_A": cr.cell.tolist(), "bond_mult": cr.bond_mult,
            "fragments": [{"kind": k, "formal_charge": f, "n_atoms": len(g), "atoms_0based": [int(i) for i in g]}
                          for g, k, f in zip(cr.groups, cr.kinds, cr.formal)],
            "ion_charge_raw_sums": cr.loewdin["raw_sums"] if cr.loewdin else None,
            "charge_scheme": scheme,
            "cell_charges": q_cell.tolist(), "cell_charge_sum": float(q_cell.sum()),
            "symmetry": {"spacegroup_spglib": m["spacegroup"], "n_ops": m["n_ops"],
                         "max_map_rmsd_A": max(r["rmsd_A"] for r in m["ions"].values()),
                         "site_group_order": {k: len(v) for k, v in m["site_group"].items()}},
            "qm": {"ions": [{"ion": int(gi), "shift": [int(x) for x in n], "kind": cr.kinds[gi]} for gi, n in self.qmset],
                   "atoms_0based": self.qm_idx, "symbols": self.qm_sym, "positions_A": self.qm_pos.tolist(),
                   "charge": int(self.qm_charge), "centroid_A": self.qm_cent.tolist(),
                   "model_charges": [float(q_cell[i]) for i in self.qm_idx]},
            "mm": {"rc_A": rc,
                   "selection": "whole ions with centroid within rc of the QM centroid; QM ion(s) excluded",
                   "n_ions": len(sel), "n_cations": sum(1 for x in sel if x[1] == "cation"),
                   "n_anions": sum(1 for x in sel if x[1] == "anion"), "removed_for_neutrality": removed,
                   "total_charge": float(Q.sum()), "target_charge": -int(self.qm_charge),
                   "min_qm_mm_distance_A": dmin, "dipole_about_qm_centroid_au": mm_dip,
                   "positions_A": P.tolist(), "charges": Q.tolist(),
                   "cell_atom_of_site": [int(j) for x in sel for j in x[5]]},
            "ewald_correction_field_au": F0.tolist(),
            "ewald_correction": {"fit_set": fit_set, "definition": "F0 = -E_fit, E_fit = -grad of the constant + "
                                 "uniform-field fit of phi_cluster - phi_Ewald(tin foil) on the fit set; pass as "
                                 "--uniform-field (h = h0 + F.r)", "rms_after_fit_au": rms},
            "embedding_diagnostic": diag,
        }
        if self.which == "anionpair":
            out["qm"]["pair_OH_O_contact_A"] = cr.pair_contact_A
        if extra:
            out.update(extra)
        return out


def write_xyz(path, cl, note):
    with open(path, "w") as f:
        f.write(f"{len(cl['qm']['symbols'])}\n{note}\n")
        for s, r in zip(cl["qm"]["symbols"], cl["qm"]["positions_A"]):
            f.write(f"{s} {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--salt", required=True, choices=SALTS)
    ap.add_argument("--relax-out", required=True)
    ap.add_argument("--scf-in", required=True)
    ap.add_argument("--projwfc-out", default=None)
    ap.add_argument("--qm", default="cation", choices=["cation", "anion", "anionpair"])
    ap.add_argument("--charges", default="loewdin", choices=["loewdin", "espsc"])
    ap.add_argument("--espsc-json", default=None)
    ap.add_argument("--rc", type=float, default=20.0)
    ap.add_argument("--diag-radii", default="10,15,20,25")
    ap.add_argument("--fit-set", default="spheres", choices=["spheres", "nuclei"])
    ap.add_argument("--bond-mult", type=float, default=1.15)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    if a.fit_set == "nuclei" and a.qm == "anion" and a.salt == "SA_Cl":
        raise SystemExit("a 1-atom QM ion cannot fit a field on its nuclei: use --fit-set spheres")
    cr = Crystal(a.salt, a.relax_out, a.scf_in, a.projwfc_out, a.bond_mult)
    esp = json.load(open(a.espsc_json)) if a.espsc_json else None
    q = cr.charges(a.charges, esp)
    radii = [float(x) for x in a.diag_radii.split(",") if x.strip()]
    cb = ClusterBuilder(cr, a.qm, a.rc, radii)
    out = cb.to_json(q, a.charges, a.fit_set, espsc_src=a.espsc_json)
    json.dump(out, open(a.out, "w"), indent=1)
    write_xyz(a.out.replace(".json", "_qm.xyz"), out,
              f"{a.salt} QM {a.qm}, crystal Cartesian frame (A), from {a.relax_out}")
    show = {k: v for k, v in out["mm"].items() if k not in ("positions_A", "charges", "cell_atom_of_site")}
    print(json.dumps({"system": a.salt, "qm": a.qm, "charges": a.charges, "qm_charge": out["qm"]["charge"],
                      "ewald_correction_field_au": out["ewald_correction_field_au"], "mm": show}, indent=1))
    print(json.dumps({k: v for k, v in out["embedding_diagnostic"].items()
                      if k != "ewald_env_potential_at_qm_atoms_au"}, indent=1))


if __name__ == "__main__":
    main()
