#!/usr/bin/env python3
"""HANDOVER Stage 0.6 / PLAN 6.6: three ordered KDP (KH2PO4) models built programmatically from COD CIFs.

usage (from anywhere; defaults follow the repository layout):
  python3 -I scripts/build_kdp_models.py [--rt structures/raw/9010000.cif] [--fe structures/raw/1008193.cif]
                                         [--out structures/ordered]
  python3 -I scripts/build_kdp_models.py --diagnose FILE.cif [FILE.cif ...]   # crystal-chemistry check only

Inputs (raw COD downloads, never modified):
  --rt    tetragonal I-42d KDP at 295 K with half-occupied H (COD 9010000, Nelmes, Meyer & Tibballs 1982)
  --fe    ferroelectric Fdd2 KDP with ordered H (COD 1008193, Levy, Peterson & Simonsen 1954, 113 K)

Models written to --out (conventional cell: CIF + extxyz; primitive cell of centred lattices: extxyz only,
because a CIF stores only cell parameters and a reader re-orients the cell, losing the tensor frame):
  KDP_a_Fdd2       Fdd2 ferroelectric structure as published (64-atom F cell, 16-atom primitive)
  KDP_b_ice        ice-rule ordered H in the 295 K I-42d cell: one of each pair of half-occupied H sites;
                   all 2^8 choices are enumerated, those obeying the ice rules (2 H per PO4, 1 H per O-H...O bond)
                   are classified with spglib; the non-polar class of highest point-group order is taken
  KDP_c_midH       paraelectric I-42d with H at the O...O midpoint (on the 2-fold axis, Wyckoff 8d)
  kdp_models.json  everything the README quotes: sources, md5s, checks, space groups, atom counts, frames,
                   the full ice-rule enumeration and the rotation that takes Fdd2 tensors to the tetragonal frame

Symmetry expansion is done here from the CIF symop loop (gemmi.Op), merging only images closer than 0.01 A:
gemmi's get_all_unit_cell_sites() merges the two half-H sites of one bond (0.37 A apart) into one.
"""
import argparse, datetime, hashlib, itertools, json, math, re, sys, warnings
from collections import Counter
from pathlib import Path

import numpy as np
import gemmi
import spglib
from ase import Atoms
from ase.io import read as ase_read, write as ase_write
from scipy.optimize import linear_sum_assignment

ROOT = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser()
ap.add_argument("--rt", default=str(ROOT / "structures/raw/9010000.cif"))
ap.add_argument("--fe", default=str(ROOT / "structures/raw/1008193.cif"))
ap.add_argument("--out", default=str(ROOT / "structures/ordered"))
ap.add_argument("--diagnose", nargs="+", metavar="CIF")
A = ap.parse_args()

ZNUM = {"H": 1, "O": 8, "P": 15, "K": 19}
DUP_TOL = 0.01          # A, images closer than this are one site (special positions)
SYMPREC = 1e-3          # A, spglib tolerance (models are built exactly; also reported at 1e-2)
POLAR_PG = {"1", "2", "m", "mm2", "4", "4mm", "3", "3m", "6", "6mm"}
PG_ORDER = {"1": 1, "2": 2, "m": 2, "-1": 2, "222": 4, "mm2": 4, "2/m": 4, "4": 4, "-4": 4, "mmm": 8, "4/m": 8,
            "422": 8, "4mm": 8, "-42m": 8, "4/mmm": 16}


def rel(p):
    try:
        return str(Path(p).resolve().relative_to(ROOT))
    except ValueError:
        return str(p)


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def cval(b, tag):
    v = b.find_value(tag)
    return None if v is None else gemmi.cif.as_string(v).strip()


# ------------------------------------------------------------------ reading and expansion
def read_cif(path):
    b = gemmi.cif.read(str(path)).sole_block()
    cp = [gemmi.cif.as_number(b.find_value(f"_cell_{k}")) for k in
          ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma")]
    ops = [gemmi.cif.as_string(o) for o in b.find_values("_space_group_symop_operation_xyz")] or \
          [gemmi.cif.as_string(o) for o in b.find_values("_symmetry_equiv_pos_as_xyz")]
    labs = [gemmi.cif.as_string(x) for x in b.find_values("_atom_site_label")]
    types = [gemmi.cif.as_string(x) for x in b.find_values("_atom_site_type_symbol")] or labs
    occ = [gemmi.cif.as_number(x) for x in b.find_values("_atom_site_occupancy")] or [1.0] * len(labs)
    occ = [1.0 if math.isnan(o) else o for o in occ]
    xyz = np.array([[gemmi.cif.as_number(v) for v in b.find_values(f"_atom_site_fract_{c}")] for c in "xyz"]).T
    els = [re.match(r"[A-Z][a-z]?", t).group(0) for t in types]
    go = gemmi.GroupOps([gemmi.Op(o.replace(" ", "")) for o in ops])
    sg = gemmi.find_spacegroup_by_ops(go)
    return dict(path=Path(path), block=b, cellpar=cp, M=np.array(Atoms(cell=cp).cell[:]),
                ops=[gemmi.Op(o.replace(" ", "")) for o in ops], op_strings=ops,
                sites=[dict(label=l, el=e, frac=x, occ=o) for l, e, x, o in zip(labs, els, xyz, occ)],
                hm=cval(b, "_symmetry_space_group_name_H-M") or cval(b, "_space_group_name_H-M_alt"),
                sg_by_ops=(sg.xhm() if sg else None))


def pbc_d(f1, f2, M):
    d = np.asarray(f1) - np.asarray(f2)
    d -= np.round(d)
    return min(np.linalg.norm((d + np.array(s)) @ M) for s in itertools.product((-1, 0, 1), repeat=3))


def expand(c):
    els, fr, labs, occ = [], [], [], []
    for s in c["sites"]:
        mine = []
        for op in c["ops"]:
            g = np.array(op.apply_to_xyz(list(s["frac"]))) % 1.0
            if not any(pbc_d(g, h, c["M"]) < DUP_TOL for h in mine):
                mine.append(g)
        els += [s["el"]] * len(mine); fr += mine; labs += [s["label"]] * len(mine); occ += [s["occ"]] * len(mine)
    return np.array(els), np.array(fr) % 1.0, labs, np.array(occ)


def to_atoms(els, fr, M):
    return Atoms(list(els), scaled_positions=fr, cell=M, pbc=True)


def sgdata(at, symprec=SYMPREC):
    ds = spglib.get_symmetry_dataset((at.cell[:], at.get_scaled_positions(), [ZNUM[e] for e in at.get_chemical_symbols()]),
                                     symprec=symprec)
    return ds


# ------------------------------------------------------------------ crystal chemistry
def chemistry(at, ordered=True):
    """P-O, O-H, H...O, O...O(H-bond), K-O and shortest contacts; ice rules when every H has one donor O."""
    s = np.array(at.get_chemical_symbols())
    D = at.get_all_distances(mic=True)
    np.fill_diagonal(D, 99.0)
    P, O, H, K = (np.where(s == e)[0] for e in "P O H K".split())
    po = {int(p): sorted(O, key=lambda o: D[p, o])[:4] for p in P}
    owner = {int(o): int(min(P, key=lambda p: D[o, p])) for o in O}
    out = dict(formula=at.get_chemical_formula(), natoms=len(at),
               P_O=sorted({round(float(D[p, o]), 3) for p in P for o in po[int(p)]}),
               K_O_min=round(float(D[np.ix_(K, O)].min()), 3) if len(K) else None,
               O_O_min=round(float(D[np.ix_(O, O)].min()), 3),
               min_distance=round(float(D.min()), 3))
    # O...O hydrogen bonds: O pairs from different PO4 closer than 2.7 A
    hb = sorted({(min(i, j), max(i, j)) for i in O for j in O if i < j and owner[int(i)] != owner[int(j)] and D[i, j] < 2.7})
    out["O_O_hbond"] = sorted({round(float(D[i, j]), 3) for i, j in hb})
    out["n_hbond"] = len(hb)
    if len(H):
        near = {int(h): sorted(O, key=lambda o: D[h, o])[:2] for h in H}
        out["O_H"] = sorted({round(float(D[h, near[h][0]]), 3) for h in near})
        out["H_O_acceptor"] = sorted({round(float(D[h, near[h][1]]), 3) for h in near})
        out["H_H_min"] = round(float(D[np.ix_(H, H)].min()), 3) if len(H) > 1 else None
        if ordered:
            perP = Counter(owner[int(near[h][0])] for h in near)
            perbond = Counter(tuple(sorted(int(x) for x in near[h])) for h in near)
            out["H_per_PO4"] = sorted(perP[int(p)] for p in P)
            out["H_per_bond"] = sorted(perbond.get(b, 0) for b in [tuple(int(x) for x in b) for b in hb])
            out["ice_rules"] = all(perP[int(p)] == 2 for p in P) and all(v == 1 for v in out["H_per_bond"])
    ok = (all(1.45 < d < 1.65 for d in out["P_O"]) and out["O_O_min"] > 2.3 and out["min_distance"] > 0.9
          and (out["K_O_min"] or 9) > 2.6 and all(2.4 < d < 2.6 for d in out["O_O_hbond"]))
    if len(H) and ordered:
        ok = ok and all(0.9 < d < 1.2 for d in out["O_H"]) and out.get("ice_rules", False)
    out["sane"] = bool(ok)
    return out


# ------------------------------------------------------------------ primitive cells in the conventional frame
CENTRING = {"P": None,
            "I": np.array([[-.5, .5, .5], [.5, -.5, .5], [.5, .5, -.5]]),
            "F": np.array([[0, .5, .5], [.5, 0, .5], [.5, .5, 0]]),
            "C": np.array([[.5, -.5, 0], [.5, .5, 0], [0, 0, 1]])}


def primitive(at, letter):
    """Primitive cell whose vectors are written in the SAME Cartesian frame as the conventional cell."""
    T = CENTRING[letter]
    if T is None:
        return None
    Mc = np.array(at.cell[:])
    Mp = T @ Mc
    f = (at.get_positions() @ np.linalg.inv(Mp)) % 1.0
    keep, els = [], []
    for e, x in zip(at.get_chemical_symbols(), f):
        if not any(e == e2 and pbc_d(x, y, Mp) < DUP_TOL for e2, y in zip(els, keep)):
            keep.append(x); els.append(e)
    p = Atoms(els, scaled_positions=np.array(keep), cell=Mp, pbc=True)
    assert abs(len(at) / len(p) - abs(np.linalg.det(Mc) / np.linalg.det(Mp))) < 1e-6, "primitive cell atom count"
    return p


# ------------------------------------------------------------------ output
def write_cif(path, at, name, header_lines):
    """Minimal P1 CIF (6-decimal fractional coordinates, occupancy 1) with a provenance comment block."""
    a, b, c, al, be, ga = at.cell.cellpar()
    cnt = Counter()
    rows = []
    for e, f in zip(at.get_chemical_symbols(), at.get_scaled_positions()):
        cnt[e] += 1
        rows.append(f"{e}{cnt[e]:<4d} {e:2s} {f[0]:10.6f} {f[1]:10.6f} {f[2]:10.6f} 1.0")
    txt = "\n".join("# " + h for h in header_lines) + f"""
data_{name}
_symmetry_space_group_name_H-M   'P 1'
_symmetry_Int_Tables_number      1
_cell_length_a     {a:.6f}
_cell_length_b     {b:.6f}
_cell_length_c     {c:.6f}
_cell_angle_alpha  {al:.6f}
_cell_angle_beta   {be:.6f}
_cell_angle_gamma  {ga:.6f}
_cell_formula_units_Z  {len(at) // 8}
_chemical_formula_sum  '{' '.join(f'{e}{n}' for e, n in sorted(Counter(at.get_chemical_symbols()).items()))}'
loop_
_symmetry_equiv_pos_as_xyz
'x, y, z'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
""" + "\n".join(rows) + "\n"
    Path(path).write_text(txt)


def roundtrip(path, at, fmt):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        b = ase_read(str(path), format=fmt)
    if fmt == "cif":   # CIF re-orients from cell parameters: compare cell parameters and fractional coordinates
        dcell = float(np.abs(b.cell.cellpar() - at.cell.cellpar()).max())
        df = b.get_scaled_positions() - at.get_scaled_positions()
    else:              # extxyz keeps the Cartesian lattice vectors: compare them directly
        dcell = float(np.abs(np.array(b.cell[:]) - np.array(at.cell[:])).max())
        df = b.get_scaled_positions() - at.get_scaled_positions()
    df -= np.round(df)
    dpos = float(np.abs(df @ np.array(at.cell[:])).max())
    same = b.get_chemical_symbols() == at.get_chemical_symbols()
    if fmt == "cif":
        occ = [s.occ for s in gemmi.read_small_structure(str(path)).sites]
        same = same and all(o == 1.0 for o in occ)
    return dict(ok=bool(same and dcell < 1e-5 and dpos < 1e-4), max_cell_dev=dcell, max_pos_dev_A=dpos)


def model_record(at, name, outdir, header, frame, rotation):
    ds, ds2 = sgdata(at), sgdata(at, 1e-2)
    letter = ds.international[0]
    prim = primitive(at, letter)
    rec = dict(name=name, conventional=dict(natoms=len(at), formula=at.get_chemical_formula(),
                                            cellpar=[round(float(x), 6) for x in at.cell.cellpar()],
                                            lattice_vectors_A=np.round(at.cell[:], 6).tolist(),
                                            volume_A3=round(float(at.get_volume()), 4),
                                            spacegroup=ds.international, number=int(ds.number),
                                            spacegroup_symprec_1em2=ds2.international, pointgroup=ds.pointgroup,
                                            hall=ds.hall, wyckoffs="".join(sorted(set(ds.wyckoffs)))),
               frame=frame, rotation_to_tetragonal_frame=rotation, chemistry=chemistry(at, ordered=name != "KDP_c_midH"))
    cif_p, xyz_p = Path(outdir) / f"{name}.cif", Path(outdir) / f"{name}.extxyz"
    write_cif(cif_p, at, name, header)
    at2 = at.copy(); at2.info = dict(model=name, spacegroup=ds.international, frame=frame)
    ase_write(str(xyz_p), at2, format="extxyz")
    rec["files"] = {rel(cif_p): roundtrip(cif_p, at, "cif"), rel(xyz_p): roundtrip(xyz_p, at, "extxyz")}
    if prim is not None:
        dp = sgdata(prim)
        pp = Path(outdir) / f"{name}_primitive.extxyz"
        p2 = prim.copy(); p2.info = dict(model=name + "_primitive", spacegroup=dp.international, frame=frame)
        ase_write(str(pp), p2, format="extxyz")
        rec["primitive"] = dict(natoms=len(prim), formula=prim.get_chemical_formula(),
                                lattice_vectors_A=np.round(prim.cell[:], 6).tolist(),
                                transformation_rows_in_conventional_basis=CENTRING[letter].tolist(),
                                spacegroup=dp.international, number=int(dp.number),
                                same_spacegroup=int(dp.number) == int(ds.number))
        rec["files"][rel(pp)] = roundtrip(pp, prim, "extxyz")
    else:
        rec["primitive"] = dict(natoms=len(at), note="lattice not centred: the conventional cell is primitive")
    nprim = len(spglib.find_primitive((at.cell[:], at.get_scaled_positions(),
                                       [ZNUM[e] for e in at.get_chemical_symbols()]), symprec=SYMPREC)[2])
    rec["primitive"]["spglib_find_primitive_natoms"] = nprim
    return rec


def assign_rmsd(fa, ea, fb, eb, M, shift=np.zeros(3)):
    out = {}
    for el in sorted(set(ea)):
        ia = [i for i, e in enumerate(ea) if e == el]; ib = [i for i, e in enumerate(eb) if e == el]
        if len(ia) != len(ib):
            return None
        d = fa[ia][:, None, :] + shift - fb[ib][None, :, :]
        d -= np.round(d)
        Dm = np.linalg.norm(d @ M, axis=2)
        r, c = linear_sum_assignment(Dm)
        out[el] = Dm[r, c]
    return out


# ================================================================== --diagnose mode
if A.diagnose:
    for f in A.diagnose:
        c = read_cif(f)
        els, fr, labs, occ = expand(c)
        at = to_atoms(els, fr, c["M"])
        print(f"== {f}: CIF symbol {c['hm']!r}, symops -> {c['sg_by_ops']}, {len(at)} sites, "
              f"occupancies {sorted(set(occ.round(3)))}, spglib {sgdata(at).international}")
        print("   " + json.dumps(chemistry(at, ordered=bool((occ > 0.99).all()))))
    sys.exit(0)

# ================================================================== build
out = Path(A.out); out.mkdir(parents=True, exist_ok=True)
today = datetime.date.today().isoformat()
REPORT = dict(generated=today, script=rel(__file__), inputs={}, models={})
for tag, p in (("rt", A.rt), ("fe", A.fe)):
    if Path(p).exists():
        b = gemmi.cif.read(str(p)).sole_block()
        REPORT["inputs"][tag] = dict(file=rel(p), md5=md5(p), cod_id=cval(b, "_cod_database_code"),
                                     url=f"https://www.crystallography.net/cod/{cval(b, '_cod_database_code')}.cif",
                                     authors=[gemmi.cif.as_string(x) for x in b.find_values("_publ_author_name")],
                                     journal=cval(b, "_journal_name_full"), volume=cval(b, "_journal_volume"),
                                     page=cval(b, "_journal_page_first"), year=cval(b, "_journal_year"),
                                     doi=cval(b, "_journal_paper_doi"),
                                     T_K=cval(b, "_diffrn_ambient_temperature"),
                                     title=(cval(b, "_publ_section_title") or "").replace("\n", " "))
    else:
        sys.exit(f"[build_kdp_models] STOP: {p} missing")

# ---------------- (i) room-temperature tetragonal KDP
rt = read_cif(A.rt)
e_rt, f_rt, l_rt, o_rt = expand(rt)
M_rt = rt["M"]
n_gemmi = len(gemmi.read_small_structure(A.rt).get_all_unit_cell_sites())
iH = np.where(e_rt == "H")[0]
assert rt["sg_by_ops"] == "I -4 2 d" and len(e_rt) == 40 and len(iH) == 16 and np.allclose(o_rt[iH], 0.5), \
    "expected I-42d with 16 half-occupied H sites"
heavy = [i for i in range(len(e_rt)) if e_rt[i] != "H"]
pairs, used = [], set()
for h in iH:
    if h in used:
        continue
    k = min((x for x in iH if x != h and x not in used), key=lambda x: pbc_d(f_rt[h], f_rt[x], M_rt))
    pairs.append((int(h), int(k))); used |= {h, k}
sep = [pbc_d(f_rt[a], f_rt[b], M_rt) for a, b in pairs]
iO, iP = np.where(e_rt == "O")[0], np.where(e_rt == "P")[0]
donor = {int(h): int(min(iO, key=lambda o: pbc_d(f_rt[h], f_rt[o], M_rt))) for h in iH}
owner = {int(o): int(min(iP, key=lambda p: pbc_d(f_rt[o], f_rt[p], M_rt))) for o in iO}
REPORT["rt_expansion"] = dict(own_sites=len(e_rt), gemmi_get_all_unit_cell_sites=n_gemmi, n_H_half_sites=len(iH),
                              n_bonds=len(pairs), half_site_separation_A=[round(min(sep), 4), round(max(sep), 4)],
                              O_H_half_site_A=round(float(np.mean([pbc_d(f_rt[h], f_rt[donor[h]], M_rt) for h in donor])), 4))


def config_atoms(chosen):
    idx = heavy + list(chosen)
    return to_atoms(e_rt[idx], f_rt[idx], M_rt)


# parent symmetry ops as permutations of the 16 half-H sites (to group configurations into domain classes)
def site_index(f, cand):
    d = [pbc_d(f, f_rt[c], M_rt) for c in cand]
    j = int(np.argmin(d)); assert d[j] < 1e-3
    return int(cand[j])


perms = [{int(h): site_index(np.array(op.apply_to_xyz(list(f_rt[h]))) % 1.0, iH) for h in iH} for op in rt["ops"]]

def pair_types(chosen):
    """Per PO4: 'polar' if both protonated O lie on the same side of P along c (both upper or both lower),
    'lateral' otherwise; also the summed unit vectors P->O(H) over the cell (a proxy for the dipole direction)."""
    side, vec = {}, np.zeros(3)
    for h in chosen:
        o, p = donor[h], owner[donor[h]]
        d = f_rt[o] - f_rt[p]; d -= np.round(d)
        v = d @ M_rt
        side.setdefault(p, []).append(np.sign(v[2])); vec += v / np.linalg.norm(v)
    kinds = Counter("polar" if len(set(x)) == 1 else "lateral" for x in side.values())
    return dict(kinds), np.round(vec, 3).tolist()


configs = []
for bits in itertools.product((0, 1), repeat=len(pairs)):
    chosen = tuple(p[b] for p, b in zip(pairs, bits))
    cnt = Counter(owner[donor[h]] for h in chosen)
    if not all(cnt[int(p)] == 2 for p in iP):
        continue
    ds = sgdata(config_atoms(chosen))
    kinds, vec = pair_types(chosen)
    configs.append(dict(bits="".join(map(str, bits)), chosen=chosen, spacegroup=ds.international, number=int(ds.number),
                        pointgroup=ds.pointgroup, polar=ds.pointgroup in POLAR_PG, PO4_pairs=kinds, dipole_proxy=vec))
classes = []
for c in configs:
    orbit = {tuple(sorted(pm[h] for h in c["chosen"])) for pm in perms}
    for cl in classes:
        if tuple(sorted(cl["rep"]["chosen"])) in orbit:
            cl["members"].append(c["bits"]); break
    else:
        classes.append(dict(rep=c, members=[c["bits"]]))
REPORT["ice_rule_enumeration"] = dict(
    n_choices=2 ** len(pairs), n_ice_rule=len(configs),
    classes=[dict(spacegroup=cl["rep"]["spacegroup"], number=cl["rep"]["number"], pointgroup=cl["rep"]["pointgroup"],
                  polar=cl["rep"]["polar"], n_configs=len(cl["members"]), configs=cl["members"],
                  PO4_proton_pairs=cl["rep"]["PO4_pairs"], dipole_proxy_of_first_config=cl["rep"]["dipole_proxy"])
             for cl in classes],
    note="bits: per O-H...O bond (order of REPORT pairs), which of the two half-occupied H sites is kept; "
         "classes = orbits under the 16 symmetry operations of I-42d (domain states of one ordering)")
nonpolar = [cl for cl in classes if not cl["rep"]["polar"]]
best = max(PG_ORDER[cl["rep"]["pointgroup"]] for cl in nonpolar)
pick = [cl for cl in nonpolar if PG_ORDER[cl["rep"]["pointgroup"]] == best]
if len(pick) != 1:
    sys.exit(f"[build_kdp_models] STOP: {len(pick)} non-polar classes of order {best}; choose manually")
chosen_b = pick[0]["rep"]["chosen"]
REPORT["ice_rule_enumeration"]["selected"] = dict(
    bits=pick[0]["rep"]["bits"], spacegroup=pick[0]["rep"]["spacegroup"],
    rule="ice rules; non-polar point group (like the real paraelectric phase); highest point-group order among "
         "non-polar classes; first configuration of that class in enumeration order (the others are domain states)")

# ---------------- model (b)
at_b = config_atoms(chosen_b)
# ---------------- model (c): H at the O...O midpoint (also reported: distance to the mean of the two half sites)
mid, dmid = [], []
for a, b in pairs:
    oa, ob = donor[a], donor[b]
    assert oa != ob
    do = f_rt[ob] - f_rt[oa]; do -= np.round(do)
    mo = (f_rt[oa] + do / 2) % 1.0
    d = f_rt[b] - f_rt[a]; d -= np.round(d)
    mh = (f_rt[a] + d / 2) % 1.0
    mid.append(mo); dmid.append(pbc_d(mh, mo, M_rt))
at_c = to_atoms(list(e_rt[heavy]) + ["H"] * len(mid), np.vstack([f_rt[heavy], np.array(mid)]), M_rt)
ds_c = sgdata(at_c)
wy_H = sorted({w for w, e in zip(ds_c.wyckoffs, at_c.get_chemical_symbols()) if e == "H"})
REPORT["model_c_construction"] = dict(H_position="midpoint of the two O atoms of each O-H...O bond",
                                      half_site_mean_to_OO_midpoint_A=round(float(max(dmid)), 6),
                                      note="both points lie on the 2-fold axis through the bond (Wyckoff 8d); "
                                           "the experimental O-H...O bond is slightly bent",
                                      H_wyckoff=wy_H)

# ---------------- model (a): Fdd2 as published
fe = read_cif(A.fe)
e_fe, f_fe, l_fe, o_fe = expand(fe)
at_a = to_atoms(e_fe, f_fe, fe["M"])
assert (o_fe > 0.99).all() and len(at_a) == 64, "expected 64 fully occupied sites in the Fdd2 F cell"

# frame of (a): find the proper rotation that maps the Fdd2 structure onto the 295 K I-42d framework.
# Pseudo-tetragonal I-cell of the F lattice: A1 = L[k], A2 = L[k+1] with L the four lattice vectors
# (a_o+b_o)/2, (-a_o+b_o)/2, (-a_o-b_o)/2, (a_o-b_o)/2 (A1 turned by k x ~90 deg; A2 ~90 deg from A1), A3 = c;
# optionally with the polar axis reversed (A2 -> -A2, A3 -> -A3; a proper C2 about A1).
ao, bo, co = np.array(at_a.cell[:])
L = [(ao + bo) / 2, (-ao + bo) / 2, (-ao - bo) / 2, (ao - bo) / 2]
cands = []
heavy_rt_f = f_rt[heavy]; heavy_rt_e = list(e_rt[heavy])
H_rt = f_rt[iH]
for k in range(4):
    A1 = L[k]
    for flip in (False, True):
        A2 = L[(k + 1) % 4].copy()
        A3 = co.copy()
        if flip:
            A2, A3 = -A2, -A3
        Ab = np.array([A1, A2, A3])
        u = (at_a.get_positions() @ np.linalg.inv(Ab)) % 1.0
        keep, ek = [], []
        for e, x in zip(at_a.get_chemical_symbols(), u):
            if not any(e == e2 and pbc_d(x, y, M_rt) < 0.02 for e2, y in zip(ek, keep)):
                keep.append(x); ek.append(e)
        keep = np.array(keep)
        hv = [i for i, e in enumerate(ek) if e != "H"]
        best_r = None
        for t in f_rt[iP]:                      # origin choices: any P site of the I-42d cell
            r = assign_rmsd(keep[hv], [ek[i] for i in hv], heavy_rt_f, heavy_rt_e, M_rt, shift=t)
            if r is None:
                continue
            allv = np.concatenate(list(r.values()))
            rms = float(np.sqrt((allv ** 2).mean()))
            if best_r is None or rms < best_r[0]:
                hH = keep[[i for i, e in enumerate(ek) if e == "H"]] + t
                dH = [min(pbc_d(h, g, M_rt) for g in H_rt) for h in hH]
                kept = sorted({int(iH[int(np.argmin([pbc_d(h, g, M_rt) for g in H_rt]))]) for h in hH})
                best_r = (rms, float(allv.max()), t, float(max(dH)), kept)
        ex = Ab[0] / np.linalg.norm(Ab[0]); ez = Ab[2] / np.linalg.norm(Ab[2]); ey = np.cross(ez, ex)
        R = np.array([ex, ey, ez])
        theta = math.degrees(math.atan2(ex[1], ex[0]))
        cands.append(dict(k90=k, polar_axis_reversed=flip, heavy_RMSD_A=round(best_r[0], 4), heavy_max_A=round(best_r[1], 4),
                          origin_shift=np.round(best_r[2], 4).tolist(), H_to_nearest_half_site_max_A=round(best_r[3], 4),
                          matched_half_sites=best_r[4], theta_deg=round(theta, 3), R_exact=R.tolist()))
cands.sort(key=lambda c: c["heavy_RMSD_A"])
good_set = [c for c in cands if c["heavy_RMSD_A"] < cands[0]["heavy_RMSD_A"] + 1e-3]
good = min(good_set, key=lambda c: (c["polar_axis_reversed"], abs(c["theta_deg"])))
good_set = [c for c in cands if c["heavy_RMSD_A"] < 0.1]
# snap to an exact 45 deg rotation (a_o and b_o differ by 0.9 %, so A1 is 0.25 deg away from 45 deg)
th = round(good["theta_deg"] / 45.0) * 45.0
ct, st = math.cos(math.radians(th)), math.sin(math.radians(th))
R45 = np.array([[ct, st, 0], [-st, ct, 0], [0, 0, 1.0]])
if good["polar_axis_reversed"]:
    R45 = np.diag([1.0, -1.0, -1.0]) @ R45
fe_cfg = [c for c in configs if tuple(sorted(c["chosen"])) == tuple(good["matched_half_sites"])]
REPORT["model_a_frame"] = dict(
    candidates=cands, chosen=dict(k90=good["k90"], polar_axis_reversed=good["polar_axis_reversed"],
                                  heavy_RMSD_A=good["heavy_RMSD_A"], theta_exact_deg=good["theta_deg"],
                                  theta_used_deg=th, R=R45.tolist()),
    angle_A1_A2_deg=round(float(np.degrees(np.arccos(np.dot(ao + bo, bo - ao) / np.linalg.norm(ao + bo) / np.linalg.norm(bo - ao)))), 3),
    H_pattern_matches_ice_config=(fe_cfg[0]["bits"] + " (" + fe_cfg[0]["spacegroup"] + ")") if fe_cfg else None,
    note="R rows = tetragonal x_t, y_t, z_t axes written in the Fdd2 Cartesian frame (x||a_o, y||b_o, z||c); "
         "vectors v_t = R v_o, rank-3 tensors d_t[i,j,k] = R[i,l] R[j,m] R[k,n] d_o[l,m,n]. Candidates whose heavy-atom "
         "RMSD is small differ only by proper operations of -42m (E, C2x, C2y, C2z), which leave d14 and d36 unchanged")

# ---------------- write the three models
src = REPORT["inputs"]
cite = lambda t: f"COD {src[t]['cod_id']}: {', '.join(src[t]['authors'])}, {src[t]['journal']} {src[t]['volume']}, " \
                 f"{src[t]['page']} ({src[t]['year']})" + (f", doi:{src[t]['doi']}" if src[t]["doi"] else "")
common = [f"Built by {rel(__file__)} on {today}; see structures/ordered/README.md. Not a COD entry: a model."]
REPORT["models"]["KDP_a_Fdd2"] = model_record(
    at_a, "KDP_a_Fdd2", out,
    ["KDP model (a): ferroelectric Fdd2, ordered H, as published (113 K cell)",
     "source " + cite("fe") + ", doi:10.1103/PhysRev.93.1120 (same paper; DOI from Crossref)",
     "expanded with the symop loop of COD 1008193 (non-standard origin setting 'F d d 2 S')"] + common,
    frame="Cartesian x||a_o, y||b_o, z||c of the Fdd2 cell (a_o, b_o along the tetragonal [110], [-110])",
    rotation=dict(R=R45.tolist(), theta_deg=th, note=REPORT["model_a_frame"]["note"]))
REPORT["models"]["KDP_b_ice"] = model_record(
    at_b, "KDP_b_ice", out,
    [f"KDP model (b): ice-rule ordered H in the 295 K I-42d cell, configuration {pick[0]['rep']['bits']} "
     f"({pick[0]['rep']['spacegroup']})", "source " + cite("rt"),
     "heavy atoms and the kept H sites exactly as published; one H of each half-occupied pair removed"] + common,
    frame="Cartesian x||a, y||b, z||c of the tetragonal cell", rotation=dict(R=np.eye(3).tolist(), theta_deg=0.0))
REPORT["models"]["KDP_c_midH"] = model_record(
    at_c, "KDP_c_midH", out,
    ["KDP model (c): paraelectric I-42d, H at the O...O midpoint (mean of the two half-occupied sites)",
     "source " + cite("rt"), "as used by Jia et al. 2020 (doi:10.1039/d0ra03136d) and Materials Project mp-696752"] + common,
    frame="Cartesian x||a, y||b, z||c of the tetragonal cell", rotation=dict(R=np.eye(3).tolist(), theta_deg=0.0))
REPORT["pairs"] = pairs

# ---------------- consistency checks (hard)
m = REPORT["models"]
checks = {
    "a_spacegroup_Fdd2": m["KDP_a_Fdd2"]["conventional"]["number"] == 43,
    "a_chemistry_and_ice_rules": m["KDP_a_Fdd2"]["chemistry"]["sane"],
    # 4 of the 8 candidates must match (R0 times the proper ops E, C2x, C2y, C2z of -42m: theta = theta0 mod 180),
    # the 4 rotated by 90 deg (the inverted framework) must not
    "a_frame_unique_match": len(good_set) == 4 and all(c["heavy_RMSD_A"] > 0.3 for c in cands if c not in good_set)
                            and all(abs(((c["theta_deg"] - good["theta_deg"] + 90) % 180) - 90) < 1 for c in good_set),
    "a_H_pattern_is_ferroelectric_ice_config": bool(fe_cfg) and fe_cfg[0]["number"] == 43,
    "b_chemistry_and_ice_rules": m["KDP_b_ice"]["chemistry"]["sane"],
    "b_nonpolar": not pick[0]["rep"]["polar"],
    "c_spacegroup_I-42d": m["KDP_c_midH"]["conventional"]["number"] == 122,
    "c_chemistry": m["KDP_c_midH"]["chemistry"]["sane"],
    "c_H_on_8d_and_symmetric": wy_H == ["d"] and len(m["KDP_c_midH"]["chemistry"]["O_H"]) == 1 and max(dmid) < 0.02,
    "files_roundtrip": all(v["ok"] for r in m.values() for v in r["files"].values()),
    "primitive_same_spacegroup": all(r["primitive"].get("same_spacegroup", True) for r in m.values()),
    "primitive_count_matches_spglib": all(r["primitive"]["natoms"] == r["primitive"]["spglib_find_primitive_natoms"]
                                          for r in m.values()),
}
REPORT["checks"] = checks
(out / "kdp_models.json").write_text(json.dumps(REPORT, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)))

# ---------------- print
print(f"(i) {rel(A.rt)}: own expansion {len(e_rt)} sites ({len(iH)} half-occupied H, {len(pairs)} bonds, "
      f"half-site separation {min(sep):.3f} A); gemmi get_all_unit_cell_sites gives {n_gemmi} (merges each pair)")
print(f"ice-rule configurations: {len(configs)} of {2 ** len(pairs)}")
for cl in classes:
    print(f"   {cl['rep']['spacegroup']:12s} (#{cl['rep']['number']:3d}, pg {cl['rep']['pointgroup']:4s}, "
          f"{'polar' if cl['rep']['polar'] else 'non-polar'}): {len(cl['members'])} configs {cl['members']}; "
          f"PO4 proton pairs {cl['rep']['PO4_pairs']}, dipole proxy {cl['rep']['dipole_proxy']}")
print(f"selected for (b): {pick[0]['rep']['bits']} {pick[0]['rep']['spacegroup']}")
print(f"(a) frame: best candidate theta {good['theta_deg']} deg (used {th}), heavy RMSD {good['heavy_RMSD_A']} A vs 295 K I-42d; "
      f"H pattern = ice config {REPORT['model_a_frame']['H_pattern_matches_ice_config']}")
for c in cands:
    print(f"      k90={c['k90']} flip={c['polar_axis_reversed']!s:5s} theta {c['theta_deg']:8.3f}  heavy RMSD {c['heavy_RMSD_A']:.4f} A")
print(f"\n{'model':12s} {'SG conv':10s} {'#':>4s} {'N conv':>6s} {'N prim':>6s} {'P-O':>14s} {'O-H':>12s} {'O..O':>14s} {'ice':>5s}")
for n, r in m.items():
    ch = r["chemistry"]
    print(f"{n:12s} {r['conventional']['spacegroup']:10s} {r['conventional']['number']:>4d} {r['conventional']['natoms']:>6d} "
          f"{r['primitive']['natoms']:>6d} {str(ch['P_O']):>14s} {str(ch.get('O_H')):>12s} {str(ch['O_O_hbond']):>14s} "
          f"{str(ch.get('ice_rules', 'n/a')):>5s}")
print("\nchecks: " + ", ".join(f"{k} {'ok' if v else 'FAIL'}" for k, v in checks.items()))
print(f"wrote {rel(out)}/KDP_*.cif, *.extxyz, kdp_models.json")
sys.exit(0 if all(checks.values()) else 1)
