#!/usr/bin/env python3
"""Design-time facts for DESIGN.md (no PySCF, no SCF; seconds of numpy on the Pi).

For each salt, from the geometry of record (results/stage1/<ID>/relax_fixedcell.out, last frame, as
systems/<ID>/system_info.json geometry_per_stage lists it) and the project's PBE projwfc.out (read straight from
results/stage2/<ID>/pdos_projwfc.tar.gz):
  - md5 of the sources; positions vs systems/<ID>/02_qe_electronic/scf.in (minimum image, same species order);
  - ions by connectivity (ASE natural cutoffs x 1.15, as analysis/pyscf_cpks_validation_20261120/cut_cluster.py);
  - space group (spglib, symprec 1e-3) and the symmetry orbits of the ions: Z' and the site-symmetry order of the
    first cation and the first anion (operations mapping the ion onto itself);
  - raw Loewdin ion sums q = Zval - N_Loewdin (before the gate's per-ion renormalisation) and the spilling;
  - shortest contacts between the first cation / first anion and atoms of other ions (all atoms, and H only);
  - AO / auxiliary function counts of the QM fragments for aug-cc-pVDZ, d-aug-cc-pVDZ and aug-cc-pVTZ, and the
    size of one DF 3-index tensor (8 B x naux x nao(nao+1)/2), from per-element counts of msi's PySCF 2.14.0 basis
    files (see BASIS_COUNTS below).

usage (Pi):  /root/.venvs/sulfa/bin/python -I analysis/pyscf_prod_20261126/check_fragments.py \
                 --root /root/workspace/R012_sulfa-nlo --out analysis/pyscf_prod_20261126/check_fragments.json
"""
import argparse, hashlib, io, json, tarfile
from collections import Counter, deque
import numpy as np
from ase.io import read
from ase.neighborlist import NeighborList, natural_cutoffs
import spglib

SALTS = ["SA_Cl", "SA_SO4", "SA_NO3", "SA_H2PO4", "SA_ClO4"]
ZVAL = {"H": 1, "C": 4, "N": 5, "O": 6, "S": 6, "P": 5, "Cl": 7}      # system_info electrons.qe.zval
CATION = Counter({"C": 6, "H": 9, "N": 2, "O": 2, "S": 1})
ANION = {"SA_Cl": (Counter({"Cl": 1}), -1), "SA_SO4": (Counter({"S": 1, "O": 4}), -2),
         "SA_NO3": (Counter({"N": 1, "O": 3}), -1), "SA_H2PO4": (Counter({"P": 1, "O": 4, "H": 2}), -1),
         "SA_ClO4": (Counter({"Cl": 1, "O": 4}), -1)}
# Spherical functions per element, counted from msi:/data/miniforge3/envs/py/lib/python3.12/site-packages/pyscf/gto/
# basis/{aug-cc-pvdz.dat (md5 f71ea531), aug-cc-pvtz.dat (c059e69f), aug-cc-pvdz-jkfit.dat (a25420df),
# aug-cc-pvtz-jkfit.dat (6edb2679)} on 26 Nov 2026. d-aug-cc-pVDZ = aug-cc-pVDZ + one more diffuse shell per angular
# momentum present (H: s, p; C/N/O/S/P/Cl: s, p, d); it is not in PySCF's library (DESIGN.md section 5).
BASIS_COUNTS = {
    "aug-cc-pvdz":       {"H": 9,  "C": 23,  "N": 23,  "O": 23,  "S": 27,  "P": 27,  "Cl": 27},
    "d-aug-cc-pvdz":     {"H": 13, "C": 32,  "N": 32,  "O": 32,  "S": 36,  "P": 36,  "Cl": 36},
    "aug-cc-pvtz":       {"H": 23, "C": 46,  "N": 46,  "O": 46,  "S": 50,  "P": 50,  "Cl": 50},
    "aug-cc-pvdz-jkfit": {"H": 32, "C": 86,  "N": 86,  "O": 86,  "S": 128, "P": 128, "Cl": 128},
    "aug-cc-pvtz-jkfit": {"H": 46, "C": 104, "N": 104, "O": 104, "S": 146, "P": 146, "Cl": 146},
}
PAIRS = [("aug-cc-pvdz", "aug-cc-pvdz-jkfit"), ("d-aug-cc-pvdz", "aug-cc-pvtz-jkfit"),
         ("aug-cc-pvtz", "aug-cc-pvtz-jkfit")]


def md5b(b):
    return hashlib.md5(b).hexdigest()


def molecules(atoms, mult=1.15):
    nl = NeighborList(natural_cutoffs(atoms, mult=mult), self_interaction=False, bothways=True, skin=0.0)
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
                if mol[j] < 0:
                    mol[j] = g
                    shift[j] = shift[i] + o
                    members.append(j)
                    q.append(j)
        groups.append(sorted(members))
    pos = atoms.positions + shift @ atoms.cell.array
    return groups, mol, pos


def lowdin(text, n):
    blk = text.split("Lowdin Charges:")[-1].splitlines()
    tot, spill = {}, None
    for l in blk:
        if "Atom #" in l and "total charge" in l:
            i = int(l.split("Atom #")[1].split(":")[0])
            tot.setdefault(i, float(l.split("total charge =")[1].split(",")[0]))
        if "Spilling" in l:
            spill = float(l.split()[-1])
            break
    assert sorted(tot) == list(range(1, n + 1)), "Loewdin block does not list every atom"
    return np.array([tot[i] for i in range(1, n + 1)]), spill


def site_order(frac, cell, mol, gi, g, ds):
    cnt = 0
    for Rm, t in zip(ds.rotations, ds.translations):
        ok = True
        for p in frac[g] @ Rm.T + t:
            d = frac - p
            d -= np.round(d)
            dist = np.linalg.norm(d @ cell, axis=1)
            k = int(np.argmin(dist))
            if mol[k] != gi or dist[k] > 2e-2:
                ok = False
                break
        cnt += ok
    return cnt


def contacts(at, groups, pos, gi, sym):
    """Shortest distance from atoms of ion gi (unwrapped) to atoms of any other ion or image (all / H only)."""
    cell = at.cell.array
    own = pos[groups[gi]]
    best_all, best_h = (9e9, None), (9e9, None)
    rng = range(-2, 3)
    for n1 in rng:
        for n2 in rng:
            for n3 in rng:
                t = np.array([n1, n2, n3]) @ cell
                for j in range(len(at)):
                    if j in groups[gi] and (n1, n2, n3) == (0, 0, 0):
                        continue       # the QM ion itself; its periodic images count as environment
                    r = pos[j] + t
                    d = np.linalg.norm(own - r, axis=1)
                    k = int(np.argmin(d))
                    rec = (float(d[k]), f"{sym[groups[gi][k]]}(QM)...{sym[j]}(env)")
                    if rec[0] < best_all[0]:
                        best_all = rec
                    if sym[j] == "H" and rec[0] < best_h[0]:
                        best_h = rec
    return {"min_any_A": round(best_all[0], 4), "pair_any": best_all[1],
            "min_H_A": round(best_h[0], 4), "pair_H": best_h[1]}


def counts(symbols):
    out = {}
    for b, aux in PAIRS:
        nao = sum(BASIS_COUNTS[b][s] for s in symbols)
        naux = sum(BASIS_COUNTS[aux][s] for s in symbols)
        gb = 8 * naux * nao * (nao + 1) / 2 / 1e9
        out[b] = {"nao": nao, "auxbasis": aux, "naux": naux, "cderi_one_tensor_GB": round(gb, 3),
                  "cderi_full_plus_LR_GB": round(2 * gb, 3)}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    R = a.root
    res = {"script": "analysis/pyscf_prod_20261126/check_fragments.py", "salts": {}}
    for s in SALTS:
        p_rel = f"{R}/results/stage1/{s}/relax_fixedcell.out"
        p_scf = f"{R}/systems/{s}/02_qe_electronic/scf.in"
        p_tar = f"{R}/results/stage2/{s}/pdos_projwfc.tar.gz"
        at = read(p_rel, format="espresso-out", index=-1)
        sc = read(p_scf, format="espresso-in")
        assert at.get_chemical_symbols() == sc.get_chemical_symbols()
        d = at.get_scaled_positions() - sc.get_scaled_positions()
        d -= np.round(d)
        dmax = float(np.abs(d @ at.cell.array).max())
        with tarfile.open(p_tar) as tf:
            m = [x for x in tf.getmembers() if x.name.split("/")[-1] == "projwfc.out"]
            assert len(m) == 1
            raw = tf.extractfile(m[0]).read()
        sym = at.get_chemical_symbols()
        groups, mol, pos = molecules(at)
        kinds = []
        for g in groups:
            c = Counter(sym[i] for i in g)
            kinds.append("cation" if c == CATION else "anion" if c == ANION[s][0] else None)
        assert None not in kinds, s
        ds = spglib.get_symmetry_dataset((at.cell.array, at.get_scaled_positions(), at.get_atomic_numbers()),
                                         symprec=1e-3)
        eq = ds.equivalent_atoms
        orbits = Counter()
        for gi, g in enumerate(groups):
            orbits[(kinds[gi], tuple(sorted(set(int(eq[i]) for i in g))))] += 1
        pops, spill = lowdin(raw.decode(), len(at))
        q = np.array([ZVAL[x] for x in sym]) - pops
        frac = at.get_scaled_positions()
        rec = {"sources": {"relax_out": {"path": p_rel.replace(R + "/", ""), "md5": md5b(open(p_rel, "rb").read())},
                           "scf_in": {"path": p_scf.replace(R + "/", ""), "md5": md5b(open(p_scf, "rb").read()),
                                      "max_pos_diff_vs_relax_A": dmax},
                           "pdos_tar": {"path": p_tar.replace(R + "/", ""), "md5": md5b(open(p_tar, "rb").read()),
                                        "projwfc_out_md5": md5b(raw), "spilling": spill}},
               "natoms": len(at), "spacegroup_spglib": ds.international, "n_symops": int(len(ds.rotations)),
               "ions": dict(Counter(kinds)), "anion_formal_charge": ANION[s][1],
               "ion_orbits": {f"{k[0]}_orbit{i}": v for i, (k, v) in enumerate(orbits.items())},
               "site_symmetry_order": {}, "contacts_of_first_ion": {},
               "loewdin_raw_ion_sum": {}, "loewdin_raw_total": round(float(q.sum()), 4),
               "basis_counts": {}}
        for kind in ("cation", "anion"):
            gi = kinds.index(kind)
            g = groups[gi]
            rec["site_symmetry_order"][kind] = site_order(frac, at.cell.array, mol, gi, g, ds)
            rec["loewdin_raw_ion_sum"][kind] = sorted({round(float(q[gg].sum()), 4)
                                                       for gg, k in zip(groups, kinds) if k == kind})
            rec["contacts_of_first_ion"][kind] = contacts(at, groups, pos, gi, sym)
            rec["basis_counts"][kind] = counts([sym[i] for i in g])
        res["salts"][s] = rec
        print(s, json.dumps({k: rec[k] for k in ("spacegroup_spglib", "ions", "ion_orbits", "site_symmetry_order",
                                                  "loewdin_raw_ion_sum", "contacts_of_first_ion")}))
    json.dump(res, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
