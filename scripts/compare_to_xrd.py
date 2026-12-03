#!/usr/bin/env python3
"""Validate a relaxed SAP structure against the X-ray reference.

usage: python3 compare_to_xrd.py  ref.cif  relaxed.(out|cif|xyz)  [--json out.json]
  ref.cif      00_structure/SAP_Hnorm.cif  (same atom order as every generated input)
  relaxed      pw.x output (relax/vc-relax), CP2K frame (extxyz with cell), or CIF

Reports: cell deviation (%), heavy-atom RMSD after removing the free origin shift along the polar directions
(the vectors left invariant by every rotation of the reference's space group, from spglib: x,z for Pc/Cc, y for
P2_1, z for Fdd2, none for P2_12_12_1, I-42d and the centrosymmetric cells), every N/O-H...O/N/Cl hydrogen bond,
and the salt-vs-cocrystal check: does each acidic proton stay on N1 (NH3+) or move
to a phosphate O (neutral sulfanilamide + H3PO4)?
Acceptance targets for the paper: |dV| < 3 % (0 K vs 294 K), heavy RMSD < 0.10 A,
D...A within 0.05 A, no proton transfer.
"""
import sys, json, numpy as np
import spglib
from ase.io import read
from ase.neighborlist import neighbor_list

ref = read(sys.argv[1])
mod = read(sys.argv[2], index=-1)
assert len(ref) == len(mod) and ref.get_chemical_symbols() == mod.get_chemical_symbols(), "atom order differs"
sym = np.array(ref.get_chemical_symbols())
out = {}

# --- cell ---
cr, cm = ref.cell.cellpar(), mod.cell.cellpar()
out["cell_ref"] = [round(float(x), 4) for x in cr]
out["cell_model"] = [round(float(x), 4) for x in cm]
out["cell_dev_pct"] = {k: round(float((m - r) / r * 100), 2) for k, r, m in zip("a b c alpha beta gamma".split(), cr, cm)}
out["volume_dev_pct"] = round(float((mod.get_volume() - ref.get_volume()) / ref.get_volume() * 100), 2)

# --- heavy-atom RMSD in fractional space mapped onto the reference cell ---
heavy = np.where(sym != "H")[0]
df = mod.get_scaled_positions(wrap=False)[heavy] - ref.get_scaled_positions(wrap=False)[heavy]
df -= np.round(df)
# polar subspace (fractional): null space of the stacked (R - 1) over all rotations of the reference
rot = spglib.get_symmetry((ref.cell[:], ref.get_scaled_positions(), ref.get_atomic_numbers()), symprec=1e-3)["rotations"]
_, sv, vt = np.linalg.svd(np.vstack([r - np.eye(3) for r in rot]))
basis = vt[np.sum(sv > 1e-8):]                     # rows span the invariant (polar) directions
out["spacegroup_ref"] = spglib.get_spacegroup((ref.cell[:], ref.get_scaled_positions(), ref.get_atomic_numbers()), symprec=1e-3)
out["free_origin_dirs_frac"] = [[round(float(x), 6) for x in b] for b in basis]
P = basis.T @ basis if len(basis) else np.zeros((3, 3))
df -= df.mean(0) @ P                               # remove the free origin shift only
dc = df @ ref.cell[:]
out["heavy_RMSD_A"] = round(float(np.sqrt((dc ** 2).sum(1).mean())), 3)
out["heavy_maxdev_A"] = round(float(np.sqrt((dc ** 2).sum(1)).max()), 3)

# --- hydrogen bonds (geometric criterion; D...A from the actual image, 1-3 contacts excluded) ---
def hbonds(at):
    """N/O-H...O/N/Cl bonds (Cl- acceptor for SA_Cl); D...A uses the actual acceptor image; 1-2/1-3 contacts excluded
    image-aware (with Z=2 a translated neighbour shares atom indices with the home molecule)."""
    s = np.array(at.get_chemical_symbols())
    ci, cj, cS = neighbor_list("ijS", at, {(x, y): 1.1 * (R[x] + R[y]) for x in R for y in R})
    bonds = {}
    for x, y, S in zip(ci, cj, cS): bonds.setdefault(x, []).append((y, tuple(S)))
    i, j, D, S = neighbor_list("ijDS", at, 2.7)
    cov = {}
    for x, y, v, sh in zip(i, j, D, S):
        if s[x] == "H" and s[y] != "H":
            d = np.linalg.norm(v)
            if x not in cov or d < cov[x][1]: cov[x] = (y, d, v, tuple(sh))
    hb = {}
    for x, y, v, sh in zip(i, j, D, S):
        if s[x] != "H" or s[y] not in ("O", "N", "Cl") or x not in cov: continue     # Cl-: SA_Cl N-H...Cl
        don, dDH, vDH, shD = cov[x]
        if s[don] not in ("N", "O") or (y == don and tuple(sh) == shD): continue
        rel = tuple(int(q) for q in (np.array(sh) - np.array(shD)))             # acceptor image relative to donor
        near = {(n, tuple(s1)) for n, s1 in bonds.get(don, [])}
        near |= {(m, tuple(np.array(s1) + np.array(s2))) for n, s1 in bonds.get(don, []) for m, s2 in bonds.get(n, [])}
        if (y, rel) in near: continue                             # covalent 1-2 / 1-3 neighbour
        dHA = np.linalg.norm(v)
        ang = np.degrees(np.arccos(np.clip(np.dot(vDH, v) / dDH / dHA, -1, 1)))
        if dHA < 2.6 and ang > 120:
            key = (int(don), int(x), int(y), rel)
            hb[key] = dict(D=f"{s[don]}{don}", H=f"H{x}", A=f"{s[y]}{y}{'' if rel == (0, 0, 0) else str(rel).replace(' ', '')}",
                           DH=round(float(dDH), 3), HA=round(float(dHA), 3), DA=round(float(np.linalg.norm(v - vDH)), 3),
                           ang=round(float(ang), 1))
    return hb, {k: v[:3] for k, v in cov.items()}
R = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "P": 1.07, "S": 1.05, "Cl": 1.02, "K": 2.03}
hr, covr = hbonds(ref); hm, covm = hbonds(mod)
out["hbonds"] = []
for k in sorted(set(hr) | set(hm)):
    r, m = hr.get(k), hm.get(k)
    out["hbonds"].append(dict(bond=f"{(r or m)['D']}-{(r or m)['H']}...{(r or m)['A']}",
                              DA_ref=r["DA"] if r else None, DA_model=m["DA"] if m else None,
                              HA_ref=r["HA"] if r else None, HA_model=m["HA"] if m else None))

# --- proton transfer check: covalent partner of every N/O-bound H, ref vs model ---
moved = []
for h, (p, d, _) in covr.items():
    if sym[p] in ("N", "O"):
        pm = covm[h][0] if h in covm else None
        if pm != p:
            moved.append(dict(H=int(h), ref_partner=f"{sym[p]}{p}", model_partner=(f"{sym[pm]}{pm}" if pm is not None else None)))
out["proton_transfer_events"] = moved
out["verdict"] = "salt retained (no proton transfer)" if not moved else "PROTON TRANSFER - check salt/cocrystal"

txt = json.dumps(out, indent=1)
if "--json" in sys.argv: open(sys.argv[sys.argv.index("--json") + 1], "w").write(txt)
print(f"volume dev {out['volume_dev_pct']} % | cell dev {out['cell_dev_pct']}")
print(f"space group {out['spacegroup_ref']}; free origin directions (fractional) {out['free_origin_dirs_frac']}")
print(f"heavy RMSD {out['heavy_RMSD_A']} A (max {out['heavy_maxdev_A']} A) | {out['verdict']}")
print(f"{'H-bond':24s} {'D..A xrd':>9s} {'D..A model':>11s} {'H..A xrd':>9s} {'H..A model':>11s}")
for r in out["hbonds"]:
    f = lambda x: f"{x:.3f}" if x is not None else "  -  "
    print(f"{r['bond']:24s} {f(r['DA_ref']):>9s} {f(r['DA_model']):>11s} {f(r['HA_ref']):>9s} {f(r['HA_model']):>11s}")
