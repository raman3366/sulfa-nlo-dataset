#!/usr/bin/env python3
"""HANDOVER Stage 0.5: verify the five COD salt CIFs against structures/expected_cells.csv.

usage (from anywhere; paths default to the repository layout):
  python3 -I scripts/check_cifs.py [--raw structures/raw] [--csv structures/expected_cells.csv]
                                   [--ref reference/SAP_prelim/SAP_CCDC1016950_xray.cif]
                                   [--json structures/check_cifs.json]

Per CIF (<raw>/<cod_id>.cif):
  * space group four ways: CSV symbol, the CIF's own H-M symbol and IT number, the CIF's symop loop
    (gemmi.find_spacegroup_by_ops) and spglib on the symmetry-expanded cell; all must give the same IT number
  * formula and Z: CIF _chemical_formula_sum = cation/anion composition implied by the compound,
    expanded cell = Z x formula, Z and atoms/cell as in the CSV
  * cell a, b, c, beta within 0.5 % of the CSV (alpha, gamma = 90)
  * H atoms present: H count = Z x formula H, each H within 1.3 A of a C/N/O (what make_inputs.py needs)
  * no partial occupancy, no disorder assembly/group, no atoms closer than 0.70 A
  * every published bond (_geom_bond) and H-bond (_geom_hbond) recomputed from the coordinates with the CIF's
    own symmetry codes (catches sign/transcription errors, HANDOVER section 8 pitfall 1)
  * expansion checked three ways: own expansion of the asymmetric unit with the CIF symops, ASE (what
    make_inputs.py reads) and gemmi; ASE is compared atom-by-atom by optimal assignment, never by index
    (pitfall 2: ASE orders expanded atoms site by site)
  * bibliography: COD code, DOI/journal/volume/page/year and authors against the CSV reference
SA_H2PO4 (COD 2239894) is also cross-checked against the validated rebuild in reference/SAP_prelim/:
same cell and symops, same asymmetric unit by label, signs of N1/H1A/H6 z, 54-atom cells matched by
assignment (heavy-atom and H RMSD), and the 9 published H-bonds recomputed in both files.
Writes a JSON report and prints a table. Exit code 1 if any system fails a hard check.
"""
import argparse, datetime, hashlib, itertools, json, math, re, sys, warnings
from collections import Counter
from pathlib import Path

import numpy as np
import gemmi
import spglib
from ase import Atoms
from ase.io import read as ase_read
from ase.neighborlist import neighbor_list
from scipy.optimize import linear_sum_assignment

ROOT = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser()
ap.add_argument("--raw", default=str(ROOT / "structures/raw"))
ap.add_argument("--csv", default=str(ROOT / "structures/expected_cells.csv"))
ap.add_argument("--ref", default=str(ROOT / "reference/SAP_prelim/SAP_CCDC1016950_xray.cif"))
ap.add_argument("--json", default=str(ROOT / "structures/check_cifs.json"))
A = ap.parse_args()

CELL_TOL_PCT = 0.5          # HANDOVER 0.5 / task: a, b, c, beta within 0.5 %
GEOM_TOL = 0.01             # A: recomputed vs published distance. H coordinates are often given to 2-3 decimals and
                            # H...A / X-H to 2 decimals (rounding alone reaches ~0.008 A); a sign or digit error is >> 0.05 A
ANG_TOL = 1.0               # deg: published H-bond angles are given to 1 or 0.1 deg
DUP_TOL = 0.05              # A: symmetry images closer than this are the same site (special positions)
UEQ_NOTE = 0.08             # A^2: non-H U_eq above this is reported as a note (possible unresolved disorder)

# Expected composition from the compound names in the CSV: 4-sulfamoylanilinium = H2N-SO2-C6H4-NH3(+) = C6H9N2O2S
CATION = Counter(C=6, H=9, N=2, O=2, S=1)
ANION = {"SA_Cl": (1, Counter(Cl=1)), "SA_SO4": (2, Counter(S=1, O=4)), "SA_NO3": (1, Counter(N=1, O=3)),
         "SA_H2PO4": (1, Counter(H=2, P=1, O=4)), "SA_ClO4": (1, Counter(Cl=1, O=4))}  # (cations per formula, anion)


def rel(p):
    try:
        return str(Path(p).resolve().relative_to(ROOT))
    except ValueError:
        return str(p)


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def num(s):
    """CIF value -> float (esd stripped); None for '.', '?'."""
    if s is None:
        return None
    s = gemmi.cif.as_string(s)
    if s in (".", "?", ""):
        return None
    return float(re.sub(r"\(.*?\)", "", s))


def strv(s):
    """CIF value -> str; None for null values ('.', '?': gemmi returns '' for both)."""
    if s is None:
        return None
    v = gemmi.cif.as_string(s)
    return None if v in ("", ".", "?") else v


def element_of(label, type_symbol):
    raw = type_symbol if type_symbol not in (None, ".", "?") else label
    m = re.match(r"([A-Z][a-z]?)", raw)
    e = m.group(1)
    if len(e) == 2 and not gemmi.Element(e).atomic_number:     # e.g. label 'Co1' would be ambiguous: be strict
        e = e[0]
    return e


def parse_formula(s):
    c = Counter()
    for el, n in re.findall(r"([A-Z][a-z]?)\s*([0-9.]*)", s):
        c[el] += float(n) if n else 1.0
    return Counter({k: int(round(v)) for k, v in c.items()})


class Cif:
    """Minimal, explicit reader: cell, symops (in file order: SHELX symmetry codes refer to it), sites."""

    def __init__(self, path):
        self.path = Path(path)
        self.block = gemmi.cif.read(str(path)).sole_block()
        b = self.block
        self.cellpar = [num(b.find_value(f"_cell_{k}")) for k in
                        ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma")]
        ops = [strv(v) for v in b.find_values("_space_group_symop_operation_xyz")] or \
              [strv(v) for v in b.find_values("_symmetry_equiv_pos_as_xyz")]
        if not ops:
            sys.exit(f"[check_cifs] STOP: no symop loop in {path}")
        self.op_strings = ops
        self.ops = [gemmi.Op(o.replace(" ", "")) for o in ops]
        cols = ["_atom_site_label", "_atom_site_type_symbol", "_atom_site_fract_x", "_atom_site_fract_y",
                "_atom_site_fract_z", "_atom_site_occupancy", "_atom_site_disorder_assembly",
                "_atom_site_disorder_group", "_atom_site_U_iso_or_equiv", "_atom_site_calc_flag",
                "_atom_site_adp_type"]
        self.sites = []
        loop_cols = {c: list(b.find_values(c)) for c in cols}
        n = len(loop_cols["_atom_site_label"])
        for i in range(n):
            g = lambda c: loop_cols[c][i] if len(loop_cols[c]) == n else None
            lab = strv(g("_atom_site_label"))
            occ = num(g("_atom_site_occupancy"))
            self.sites.append(dict(
                label=lab, el=element_of(lab, strv(g("_atom_site_type_symbol"))),
                frac=np.array([num(g("_atom_site_fract_x")), num(g("_atom_site_fract_y")), num(g("_atom_site_fract_z"))]),
                occ=1.0 if occ is None else occ,
                dis_assembly=strv(g("_atom_site_disorder_assembly")), dis_group=strv(g("_atom_site_disorder_group")),
                ueq=num(g("_atom_site_U_iso_or_equiv")), calc=strv(g("_atom_site_calc_flag"))))
        self.by_label = {s["label"]: s for s in self.sites}
        at = Atoms(cell=self.cellpar, pbc=True)
        self.M = np.array(at.cell[:])                      # rows = a, b, c in Cartesian (ASE convention: a || x)

    def val(self, tag):
        v = self.block.find_value(tag)
        return None if v is None else gemmi.cif.as_string(v).strip()

    def loop(self, *tags):
        cols = [list(self.block.find_values(t)) for t in tags]
        if not cols[0]:
            return []
        n = len(cols[0])
        return [[gemmi.cif.as_string(c[i]) if len(c) == n else None for c in cols] for i in range(n)]

    def expand(self):
        """Apply every symop to every site, wrap to [0,1), merge images closer than DUP_TOL (special positions).
        Returns (elements, fractional coords, site label per atom, cross-site overlaps)."""
        els, fr, labs = [], [], []
        overlaps = []
        for s in self.sites:
            mine = []
            for op in self.ops:
                f = np.array(op.apply_to_xyz(list(s["frac"]))) % 1.0
                if any(self.pbc_dist(f, g) < DUP_TOL for g in mine):
                    continue
                for g, lab in zip(fr, labs):
                    if self.pbc_dist(f, g) < DUP_TOL:
                        overlaps.append((s["label"], lab))
                mine.append(f)
            for f in mine:
                els.append(s["el"]); fr.append(f); labs.append(s["label"])
        return els, np.array(fr), labs, overlaps

    def pbc_dist(self, f1, f2):
        d = np.asarray(f1) - np.asarray(f2)
        d -= np.round(d)
        best = min(np.linalg.norm((d + np.array(sh)) @ self.M) for sh in itertools.product((-1, 0, 1), repeat=3))
        return best

    def pos(self, label, code):
        """Cartesian position of `label` transformed by a SHELX symmetry code like '1_554', '2', '.'."""
        f = self.by_label[label]["frac"]
        if code in (None, ".", "?", ""):
            return f @ self.M
        m = re.fullmatch(r"(\d+)(?:_(\d)(\d)(\d))?", code)
        if not m:
            raise ValueError(f"bad symmetry code {code!r}")
        op = self.ops[int(m.group(1)) - 1]
        t = np.array([int(m.group(k)) - 5 for k in (2, 3, 4)]) if m.group(2) else np.zeros(3)
        return (np.array(op.apply_to_xyz(list(f))) + t) @ self.M


def assign(fa, ea, fb, eb, M):
    """Optimal one-to-one matching of two cells' atoms per element (PBC). Returns per-atom distances (A) by element."""
    out = {}
    for el in sorted(set(ea)):
        ia = [i for i, e in enumerate(ea) if e == el]
        ib = [i for i, e in enumerate(eb) if e == el]
        if len(ia) != len(ib):
            return None
        d = fa[ia][:, None, :] - fb[ib][None, :, :]
        d -= np.round(d)
        D = np.min(np.stack([np.linalg.norm((d + np.array(sh)) @ M, axis=2)
                             for sh in itertools.product((-1, 0, 1), repeat=3)]), axis=0)
        r, c = linear_sum_assignment(D)
        out[el] = D[r, c]
    return out


def angle(a, b, c):
    v1, v2 = a - b, c - b
    return math.degrees(math.acos(np.clip(np.dot(v1, v2) / np.linalg.norm(v1) / np.linalg.norm(v2), -1, 1)))


def geom_checks(cif):
    """Recompute every published bond and H-bond from the coordinates and the CIF's own symmetry codes."""
    bonds = cif.loop("_geom_bond_atom_site_label_1", "_geom_bond_atom_site_label_2", "_geom_bond_distance",
                     "_geom_bond_site_symmetry_1", "_geom_bond_site_symmetry_2")
    bres = []
    for a1, a2, d, s1, s2 in bonds:
        dc = float(np.linalg.norm(cif.pos(a1, s1) - cif.pos(a2, s2)))
        bres.append(dict(bond=f"{a1}-{a2}" + (f" [{s2}]" if s2 not in (None, "", ".", "?") else ""),
                         published=num(d), computed=round(dc, 4), delta=round(dc - num(d), 4)))
    hb = cif.loop("_geom_hbond_atom_site_label_D", "_geom_hbond_atom_site_label_H", "_geom_hbond_atom_site_label_A",
                  "_geom_hbond_site_symmetry_A", "_geom_hbond_distance_DH", "_geom_hbond_distance_HA",
                  "_geom_hbond_distance_DA", "_geom_hbond_angle_DHA")
    hres = []
    for D, H, Acc, sA, dh, ha, da, ang in hb:
        pD, pH, pA = cif.pos(D, "."), cif.pos(H, "."), cif.pos(Acc, sA)
        r = dict(hbond=f"{D}-{H}...{Acc}" + (f" [{sA}]" if sA not in (None, "", ".", "?") else ""),
                 DA_published=num(da), DA_computed=round(float(np.linalg.norm(pD - pA)), 4),
                 HA_published=num(ha), HA_computed=round(float(np.linalg.norm(pH - pA)), 4),
                 DH_published=num(dh), DH_computed=round(float(np.linalg.norm(pD - pH)), 4),
                 DHA_published=num(ang), DHA_computed=round(angle(pD, pH, pA), 1))
        r["dDA"] = round(r["DA_computed"] - r["DA_published"], 4)
        r["dHA"] = round(r["HA_computed"] - r["HA_published"], 4)
        r["dDHA"] = round(r["DHA_computed"] - r["DHA_published"], 1)
        hres.append(r)
    return bres, hres


def sg_number_from_name(s):
    if not s:
        return None
    sg = gemmi.find_spacegroup_by_name(s.replace("(", "").replace(")", ""))
    return sg.number if sg else None


def check_one(row, cif_path):
    sid = row["id"]
    cif = Cif(cif_path)
    res = dict(id=sid, cod_id=row["cod_id"], file=rel(cif_path), md5=md5(cif_path),
               url=f"https://www.crystallography.net/cod/{row['cod_id']}.cif", checks={}, notes=[])
    C = res["checks"]

    def put(name, ok, **kw):
        C[name] = dict(ok=bool(ok), **kw)

    # ---------------- bibliography
    authors = [a for (a,) in cif.loop("_publ_author_name")]
    bib = dict(cod_database_code=cif.val("_cod_database_code"), journal=cif.val("_journal_name_full"),
               volume=cif.val("_journal_volume"), year=cif.val("_journal_year"), page_first=cif.val("_journal_page_first"),
               doi=cif.val("_journal_paper_doi"), authors=authors,
               title=(cif.val("_publ_section_title") or "").replace("\n", " ").strip(),
               T_K=num(cif.block.find_value("_diffrn_ambient_temperature")),
               H_treatment=cif.val("_refine_ls_hydrogen_treatment"),
               flack=cif.val("_refine_ls_abs_structure_Flack"))
    res["bibliography"] = bib
    ref = row["structure_reference"]
    first = ref.split(";")[0]                                   # SA_NO3 lists a second (older) structure after ';'
    csv_doi = re.search(r"doi:\s*(10\.[^\s,;)]+)", first)
    csv_doi = csv_doi.group(1) if csv_doi else None
    m_auth = re.match(r"(.*?),\s*(Acta|Chem)", first)
    surnames_csv = [s.strip() for s in re.split(r",|&", (m_auth.group(1) if m_auth else "").replace(" et al.", ""))
                    if s.strip()]
    cif_surn = " ".join(authors).lower()
    surn_ok = bool(surnames_csv) and all(s.lower() in cif_surn for s in surnames_csv)
    doi_ok = csv_doi is None or (bib["doi"] or "").lower() == csv_doi.lower()
    actae = "Acta Crystallographica Section E" in (bib["journal"] or "")
    # Acta E refs in the CSV carry volume and page ("E66 (2010) o1488"); the Chem. Sci. ref carries year and DOI only
    vol_ok = (bib["year"] or "?") in first and (not actae or f"E{bib['volume']}" in first)
    page_ok = not actae or (bib["page_first"] or "?") in first
    put("bibliography", bib["cod_database_code"] == row["cod_id"] and doi_ok and surn_ok and vol_ok and page_ok,
        cod_code=bib["cod_database_code"], cif_doi=bib["doi"], csv_doi=csv_doi, csv_surnames=surnames_csv,
        surnames_found=surn_ok, volume_year_match=vol_ok, first_page_match=page_ok)
    if csv_doi is None:
        res["notes"].append(f"CSV reference has no DOI; the CIF gives doi:{bib['doi']} (journal/volume/year/page match the CSV text)")
    csv_T = row["T_K"].strip()
    if not csv_T:
        res["notes"].append(f"CSV T_K is empty; CIF _diffrn_ambient_temperature = {bib['T_K']} K")
    elif csv_T.replace("~", "") and abs(float(csv_T.replace("~", "")) - (bib["T_K"] or 0)) > 0.6:
        res["notes"].append(f"T differs: CSV {csv_T} K, CIF {bib['T_K']} K")

    # ---------------- symmetry expansion three ways
    els, fr, labs, overlaps = cif.expand()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        at_ase = ase_read(str(cif_path))
    ss = gemmi.read_small_structure(str(cif_path))
    n_gemmi = len(ss.get_all_unit_cell_sites())
    m = assign(fr, els, at_ase.get_scaled_positions(), at_ase.get_chemical_symbols(), cif.M) \
        if len(at_ase) == len(els) else None
    ase_cell_dev = float(np.abs(np.array(at_ase.cell[:]) - cif.M).max())
    ase_max = None if m is None else round(float(max(v.max() for v in m.values())), 5)
    put("expansion_consistent", len(els) == len(at_ase) == n_gemmi and not overlaps and ase_max is not None
        and ase_max < 1e-3 and ase_cell_dev < 1e-6,
        own=len(els), ase=len(at_ase), gemmi=n_gemmi, ase_vs_own_max_dev_A=ase_max, cross_site_overlaps=overlaps)

    # ---------------- space group, four ways
    n_csv = sg_number_from_name(row["space_group"])
    hm_cif = cif.val("_space_group_name_H-M_alt") or cif.val("_symmetry_space_group_name_H-M")
    it_cif = cif.val("_space_group_IT_number") or cif.val("_symmetry_Int_Tables_number")
    sg_ops = gemmi.find_spacegroup_by_ops(gemmi.GroupOps(cif.ops))
    numbers = np.array([gemmi.Element(e).atomic_number for e in els])
    ds = spglib.get_symmetry_dataset((cif.M, fr, numbers), symprec=1e-3)
    ds2 = spglib.get_symmetry_dataset((cif.M, fr, numbers), symprec=1e-2)
    centro = any(np.array_equal(R, -np.eye(3, dtype=int)) for R in ds.rotations)
    prim = spglib.find_primitive((cif.M, fr, numbers), symprec=1e-3)
    sgv = dict(csv=row["space_group"], csv_number=n_csv, cif_HM=hm_cif, cif_HM_number=sg_number_from_name(hm_cif),
               cif_IT_number=int(it_cif) if it_cif else None,
               cif_symops=(sg_ops.xhm() if sg_ops else None), cif_symops_number=(sg_ops.number if sg_ops else None),
               spglib=ds.international, spglib_number=int(ds.number), spglib_1e2=ds2.international,
               pointgroup=ds.pointgroup, centrosymmetric=centro, csv_centrosymmetric=row["centrosymmetric"],
               primitive_atoms=len(prim[2]))
    nums = {sgv["csv_number"], sgv["cif_HM_number"], sgv["cif_IT_number"], sgv["cif_symops_number"],
            sgv["spglib_number"], int(ds2.number)}
    put("space_group", len(nums) == 1 and None not in nums and centro == (row["centrosymmetric"] == "yes"), **sgv)

    # ---------------- formula, Z, atoms per cell
    ncat, anion = ANION[sid]
    expected = Counter({k: v * ncat for k, v in CATION.items()}) + anion
    f_cif = parse_formula(cif.val("_chemical_formula_sum"))
    Z_cif = int(num(cif.block.find_value("_cell_formula_units_Z")))
    comp = Counter(els)
    put("formula_Z", f_cif == expected and Z_cif == int(row["Z"]) and
        comp == Counter({k: v * Z_cif for k, v in f_cif.items()}) and len(els) == int(row["atoms_per_cell"]),
        expected_formula="".join(f"{k}{v}" for k, v in sorted(expected.items())),
        cif_formula_sum=cif.val("_chemical_formula_sum"), Z_cif=Z_cif, Z_csv=int(row["Z"]),
        expanded="".join(f"{k}{v}" for k, v in sorted(comp.items())), atoms=len(els),
        atoms_csv=int(row["atoms_per_cell"]))

    # ---------------- cell
    keys = ["a", "b", "c", "alpha", "beta", "gamma"]
    csvv = [float(row["a_A"]), float(row["b_A"]), float(row["c_A"]), 90.0, float(row["beta_deg"]), 90.0]
    dev = {k: round((c - e) / e * 100, 4) for k, c, e in zip(keys, cif.cellpar, csvv)}
    put("cell", all(abs(dev[k]) <= CELL_TOL_PCT for k in ("a", "b", "c", "beta")) and
        abs(cif.cellpar[3] - 90) < 1e-6 and abs(cif.cellpar[5] - 90) < 1e-6,
        cif=dict(zip(keys, cif.cellpar)), csv=dict(zip(keys, csvv)), dev_pct=dev, tol_pct=CELL_TOL_PCT)

    # ---------------- hydrogens
    at = Atoms(els, scaled_positions=fr, cell=cif.M, pbc=True)
    i, j, d = neighbor_list("ijd", at, 1.3)
    sym = np.array(els)
    orphan = [labs[h] for h in np.where(sym == "H")[0] if not any((i == h) & np.isin(sym[j], ["C", "N", "O"]))]
    nH = int((sym == "H").sum())
    calc = Counter(s["calc"] for s in cif.sites if s["el"] == "H")
    put("hydrogens", nH > 0 and nH == Z_cif * f_cif["H"] and not orphan, n_H=nH, expected=Z_cif * f_cif["H"],
        H_without_CNO_partner=orphan, H_calc_flags=dict(calc), H_treatment=bib["H_treatment"])

    # ---------------- occupancy / disorder / close contacts
    partial = [s["label"] for s in cif.sites if abs(s["occ"] - 1.0) > 1e-3]
    put("full_occupancy", not partial, partial_sites=partial)
    dis = [s["label"] for s in cif.sites if s["dis_assembly"] is not None or s["dis_group"] is not None]
    Dm = at.get_all_distances(mic=True); np.fill_diagonal(Dm, 9.0)
    put("no_disorder", not dis and Dm.min() > 0.70, disorder_sites=dis, min_distance_A=round(float(Dm.min()), 3),
        disorder_columns_present=[c for c in ("_atom_site_disorder_assembly", "_atom_site_disorder_group")
                                  if list(cif.block.find_values(c))])
    big = [(s["label"], s["ueq"]) for s in cif.sites if s["el"] != "H" and s["ueq"] and s["ueq"] > UEQ_NOTE]
    if big:
        res["notes"].append(f"large non-H U_eq (> {UEQ_NOTE} A^2, no disorder modelled): " +
                            ", ".join(f"{l} {u}" for l, u in big))

    # ---------------- published geometry
    bres, hres = geom_checks(cif)
    bmax = max((abs(r["delta"]) for r in bres), default=None)
    hmax = max((max(abs(r["dDA"]), abs(r["dHA"])) for r in hres), default=None)
    amax = max((abs(r["dDHA"]) for r in hres), default=None)
    if not hres:
        res["notes"].append("CIF has no _geom_hbond loop: published H-bond geometry cannot be recomputed")
    put("published_geometry", bool(bres) and bmax <= GEOM_TOL and (not hres or (hmax <= GEOM_TOL and amax <= ANG_TOL)),
        n_bonds=len(bres), bond_max_abs_delta_A=bmax, n_hbonds=len(hres), hbond_max_abs_delta_A=hmax,
        hbond_angle_max_abs_delta_deg=amax, tol_A=GEOM_TOL, tol_deg=ANG_TOL)
    res["hbonds"] = hres
    res["bond_outliers"] = [r for r in bres if abs(r["delta"]) > GEOM_TOL]
    res["pass"] = all(v["ok"] for v in C.values())
    return res, cif


def sap_crosscheck(cod, ref_path):
    ref = Cif(ref_path)
    out = dict(cod_file=rel(cod.path), ref_file=rel(ref_path), ref_md5=md5(ref_path), checks={})
    C = out["checks"]
    dcell = [abs(a - b) for a, b in zip(cod.cellpar, ref.cellpar)]
    C["cell_identical"] = dict(ok=max(dcell) < 1e-4, cod=cod.cellpar, ref=ref.cellpar)
    so = lambda c: sorted(gemmi.Op(o.replace(" ", "")).triplet() for o in c.op_strings)
    C["symops_identical"] = dict(ok=so(cod) == so(ref), cod=so(cod), ref=so(ref))
    # asymmetric unit, label by label (min-image Cartesian difference)
    rows, missing = [], sorted(set(cod.by_label) ^ set(ref.by_label))
    for lab, s in cod.by_label.items():
        if lab not in ref.by_label:
            continue
        r = ref.by_label[lab]
        rows.append(dict(label=lab, same_element=s["el"] == r["el"], d_A=round(cod.pbc_dist(s["frac"], r["frac"]), 5),
                         raw_frac_identical=bool(np.allclose(s["frac"], r["frac"], atol=6e-5))))
    C["asym_unit_by_label"] = dict(ok=not missing and all(x["same_element"] for x in rows) and
                                   max(x["d_A"] for x in rows) < 1e-3,
                                   n=len(rows), labels_only_in_one_file=missing,
                                   max_d_A=max(x["d_A"] for x in rows),
                                   all_raw_frac_identical=all(x["raw_frac_identical"] for x in rows))
    signs = {lab: dict(cod_z=float(cod.by_label[lab]["frac"][2]), ref_z=float(ref.by_label[lab]["frac"][2]))
             for lab in ("N1", "H1A", "H6")}
    C["negative_z_signs"] = dict(ok=all(v["cod_z"] < 0 and v["ref_z"] < 0 for v in signs.values()), **signs)
    # full cells, matched by assignment (never by index)
    e1, f1, _, _ = cod.expand()
    e2, f2, _, _ = ref.expand()
    m = assign(f1, e1, f2, e2, cod.M)
    heavy = np.concatenate([v for k, v in m.items() if k != "H"])
    C["expanded_cells_match"] = dict(ok=len(e1) == len(e2) == 54 and float(heavy.max()) < 1e-3 and float(m["H"].max()) < 1e-3,
                                     n_cod=len(e1), n_ref=len(e2),
                                     heavy_RMSD_A=round(float(np.sqrt((heavy ** 2).mean())), 6),
                                     heavy_max_A=round(float(heavy.max()), 6),
                                     H_RMSD_A=round(float(np.sqrt((m["H"] ** 2).mean())), 6),
                                     H_max_A=round(float(m["H"].max()), 6))
    # the 9 published H-bonds (codes from the COD CIF; the reference rebuild has no geom loops)
    hb = cod.loop("_geom_hbond_atom_site_label_D", "_geom_hbond_atom_site_label_H", "_geom_hbond_atom_site_label_A",
                  "_geom_hbond_site_symmetry_A", "_geom_hbond_distance_DA", "_geom_hbond_distance_HA")
    rows = []
    for D, H, Acc, sA, da, ha in hb:
        r = dict(hbond=f"{D}-{H}...{Acc} [{sA}]", DA_published=num(da), HA_published=num(ha))
        for tag, c in (("cod", cod), ("ref", ref)):
            r[f"DA_{tag}"] = round(float(np.linalg.norm(c.pos(D, ".") - c.pos(Acc, sA))), 4)
            r[f"HA_{tag}"] = round(float(np.linalg.norm(c.pos(H, ".") - c.pos(Acc, sA))), 4)
        rows.append(r)
    dmax = max(max(abs(r["DA_cod"] - r["DA_published"]), abs(r["DA_ref"] - r["DA_published"]),
                   abs(r["HA_cod"] - r["HA_published"]), abs(r["HA_ref"] - r["HA_published"])) for r in rows)
    C["published_hbonds"] = dict(ok=len(rows) == 9 and dmax <= GEOM_TOL, n=len(rows), max_abs_delta_A=round(dmax, 4),
                                 tol_A=GEOM_TOL, rows=rows)
    out["pass"] = all(v["ok"] for v in C.values())
    return out


# ============================================================ main
import csv
rows = [r for r in csv.DictReader(open(A.csv)) if r["cod_id"].strip().isdigit()]
report = dict(generated=datetime.date.today().isoformat(), script=rel(__file__), csv=rel(A.csv), csv_md5=md5(A.csv),
              tolerances=dict(cell_pct=CELL_TOL_PCT, geom_A=GEOM_TOL, angle_deg=ANG_TOL, duplicate_site_A=DUP_TOL),
              systems={})
cifs = {}
for r in rows:
    p = Path(A.raw) / f"{r['cod_id']}.cif"
    if not p.exists():
        sys.exit(f"[check_cifs] STOP: {p} missing; download https://www.crystallography.net/cod/{r['cod_id']}.cif")
    res, cifs[r["id"]] = check_one(r, p)
    report["systems"][r["id"]] = res

if "SA_H2PO4" in cifs:
    report["SA_H2PO4_vs_SAP_prelim"] = sap_crosscheck(cifs["SA_H2PO4"], A.ref)

# ---------------- table
hdr = f"{'ID':9s} {'COD':8s} {'SG csv/cif/ops/spglib':30s} {'#':>4s} {'Z':>2s} {'atoms own/ase/gemmi':>19s} " \
      f"{'max|dcell|%':>11s} {'nH':>3s} {'occ':>4s} {'dis':>4s} {'bond/hb max d':>14s} {'bib':>4s} {'PASS':>5s}"
print(hdr); print("-" * len(hdr))
for sid, s in report["systems"].items():
    c = s["checks"]; sg = c["space_group"]; ex = c["expansion_consistent"]; g = c["published_geometry"]
    dmax = max(abs(c["cell"]["dev_pct"][k]) for k in ("a", "b", "c", "beta"))
    yn = lambda k: "ok" if c[k]["ok"] else "FAIL"
    print(f"{sid:9s} {s['cod_id']:8s} {sg['csv'] + '/' + (sg['cif_HM'] or '?').replace(' ', '') + '/' + (sg['cif_symops'] or '?').replace(' ', '') + '/' + sg['spglib']:30s} "
          f"{sg['spglib_number']:>4d} {c['formula_Z']['Z_cif']:>2d} {str(ex['own']) + '/' + str(ex['ase']) + '/' + str(ex['gemmi']):>19s} "
          f"{dmax:>11.4f} {c['hydrogens']['n_H']:>3d} {yn('full_occupancy'):>4s} {yn('no_disorder'):>4s} "
          f"{(str(g['bond_max_abs_delta_A']) + '/' + str(g['hbond_max_abs_delta_A'])):>14s} {yn('bibliography'):>4s} "
          f"{'yes' if s['pass'] else 'NO':>5s}")
print()
for sid, s in report["systems"].items():
    b = s["bibliography"]
    print(f"{sid}: {', '.join(b['authors'])}; {b['journal']} {b['volume']} ({b['year']}) {b['page_first']}; "
          f"doi:{b['doi']}; T = {b['T_K']} K; centrosymmetric={s['checks']['space_group']['centrosymmetric']}; "
          f"primitive cell {s['checks']['space_group']['primitive_atoms']} atoms")
    for n in s["notes"]:
        print(f"   note: {n}")
    for k, v in s["checks"].items():
        if not v["ok"]:
            print(f"   FAIL {k}: {json.dumps(v)[:400]}")
if "SA_H2PO4_vs_SAP_prelim" in report:
    x = report["SA_H2PO4_vs_SAP_prelim"]; c = x["checks"]
    print(f"\nSA_H2PO4 (COD 2239894) vs {x['ref_file']}: " + ", ".join(f"{k} {'ok' if v['ok'] else 'FAIL'}" for k, v in c.items()))
    print(f"   asym unit max d {c['asym_unit_by_label']['max_d_A']} A; expanded heavy RMSD {c['expanded_cells_match']['heavy_RMSD_A']} A "
          f"(max {c['expanded_cells_match']['heavy_max_A']}), H RMSD {c['expanded_cells_match']['H_RMSD_A']} A; "
          f"N1/H1A/H6 z = " + ", ".join(f"{k} {v['cod_z']:+.5f}/{v['ref_z']:+.5f}" for k, v in c['negative_z_signs'].items() if k != 'ok'))
    print(f"   {'H-bond':24s} {'D..A pub':>8s} {'COD':>7s} {'ref':>7s} {'H..A pub':>8s} {'COD':>7s} {'ref':>7s}")
    for r in c["published_hbonds"]["rows"]:
        print(f"   {r['hbond']:24s} {r['DA_published']:8.3f} {r['DA_cod']:7.3f} {r['DA_ref']:7.3f} "
              f"{r['HA_published']:8.2f} {r['HA_cod']:7.3f} {r['HA_ref']:7.3f}")

allpass = all(s["pass"] for s in report["systems"].values()) and report.get("SA_H2PO4_vs_SAP_prelim", {}).get("pass", True)
report["all_pass"] = allpass
Path(A.json).write_text(json.dumps(report, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)))
print(f"\nwrote {rel(A.json)}; all checks pass: {allpass}")
sys.exit(0 if allpass else 1)
