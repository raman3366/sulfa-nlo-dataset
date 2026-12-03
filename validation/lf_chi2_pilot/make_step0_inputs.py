#!/usr/bin/env python3
"""PLAN.md section 6.5, step 0: inputs for the reproduction of Trinquet et al.'s static d of KDP mp-696752 by ABINIT
nonlinear DFPT (LDA, PseudoDojo NC v0.3, ecut 44 Ha, k 4x4x4 with 2 shifts), ABINIT 10.0.3 (the production build).

Nothing is typed by hand. The structure is the CIF string of the nlodb.json entry mp-696752 (Trinquet et al., Sci. Data
11, 757 (2024), doi:10.1038/s41597-024-03590-9; data doi:10.24435/materialscloud:w5-d6). ecut, ngkpt, nshiftk and
shiftk are read from the same entry. The datasets follow the validated AlP pipeline
(../optic_antiresonant/normalisation/make_norm_inputs.py = ABINIT tutorial tnlo_6.abi / tnlo_2.abi, electric-field
perturbations only).

Cell: the CIF is the Materials Project primitive cell in P1 (a = b = c, alpha = beta, gamma). The same fractional
coordinates are put on the body-centred-tetragonal vectors
    v1 = (-a/2, a/2, c/2), v2 = (a/2, -a/2, c/2), v3 = (a/2, a/2, -c/2)
with a, c solved from the CIF metric. The metric (all six cell parameters) is checked to 1e-9 relative, so the crystal
is the CIF's crystal up to a proper rotation (det > 0 in both). Cartesian frame of every tensor: x || a_conv,
y || b_conv, z || c_conv (the -4 axis), i.e. the conventional -42m form in which Trinquet's dte is given (their
Methods: tensors "rotated in order to recover this conventional form"). A 90-degree rotation about z is also a
proper rotation with the same metric and flips the sign of d14/d36, so the sign is frame-specific: compare |d36|.

usage (Pi or msi, any python3 with numpy; the checks also need spglib and ase, e.g. /root/.venvs/sulfa/bin/python):
  python3 make_step0_inputs.py extract /path/to/nlodb.json   # md5 4b4f533d...; writes source/nlodb_KDP_entries.json
  python3 make_step0_inputs.py inputs                         # writes inputs/, structure_check.json
  python3 make_step0_inputs.py jobs [--after-msi ID[,ID]] [--after-s2 ID[,ID]]   # DRAFT job files in jobs/
"""
import argparse
import hashlib
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NLODB_MD5 = "4b4f533d7248daa937ca78482c3eb1ed"
EXTRACT = HERE / "source" / "nlodb_KDP_entries.json"
MPIDS = ["mp-696752", "mp-23959"]          # I-42d midpoint-H (step 0); Fdd2 (reference values for step 1 only)
MPID = "mp-696752"
PSPDIR = "ONCVPSP-LDA-PDv0.3_c5fe331"
ELEMENTS = ["H", "K", "O", "P"]           # order of the entry's pseudopotential_md5 list
PSP = {"H": "H.psp8", "K": "K-sp.psp8", "O": "O.psp8", "P": "P.psp8"}
ZNUCL = {"H": 1, "K": 19, "O": 8, "P": 15}
ZION = {"H": 1, "K": 9, "O": 6, "P": 5}   # from the psp8 headers (psp/SOURCE.txt)
BOHR_A = 0.529177210903
RUNBASE = "/data/runs/validation/lf_chi2_pilot"


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# ----------------------------------------------------------------------------------------------------------- extract
def cmd_extract(nlodb):
    got = md5(nlodb)
    if got != NLODB_MD5:
        sys.exit(f"nlodb.json md5 {got} != {NLODB_MD5}")
    data = json.load(open(nlodb))
    entries = {e["MP_id"]: e for e in data if e.get("MP_id") in MPIDS}
    missing = [m for m in MPIDS if m not in entries]
    if missing:
        sys.exit(f"entries missing: {missing}")
    out = {
        "source": {
            "file": "nlodb.json (Materials Cloud Archive, doi:10.24435/materialscloud:w5-d6)",
            "md5": got,
            "n_entries": len(data),
            "paper": "Trinquet et al., Sci. Data 11, 757 (2024), doi:10.1038/s41597-024-03590-9",
            "units": "dte: static SHG tensor d_ijk in pm/V (paper Table 3); eps_inf: electronic dielectric tensor",
            "note": "entries copied verbatim (json.load -> json.dump); nothing else changed",
        },
        "entries": [entries[m] for m in MPIDS],
    }
    EXTRACT.parent.mkdir(exist_ok=True)
    EXTRACT.write_text(json.dumps(out, indent=1) + "\n")
    print(f"wrote {EXTRACT} ({', '.join(MPIDS)})")


# ------------------------------------------------------------------------------------------------------------ inputs
def load_entry():
    d = json.loads(EXTRACT.read_text())
    assert d["source"]["md5"] == NLODB_MD5
    e = [x for x in d["entries"] if x["MP_id"] == MPID]
    assert len(e) == 1
    return e[0]


def parse_cif(cif):
    def num(key):
        m = re.search(rf"^{re.escape(key)}\s+([-0-9.]+)\s*$", cif, flags=re.M)
        assert m, key
        return float(m.group(1))
    cellpar = [num("_cell_length_a"), num("_cell_length_b"), num("_cell_length_c"),
               num("_cell_angle_alpha"), num("_cell_angle_beta"), num("_cell_angle_gamma")]
    vol = num("_cell_volume")
    ops = re.findall(r"^\s*\d+\s+'([^']+)'\s*$", cif, flags=re.M)
    assert ops == ["x, y, z"], ops                     # P1 listing: no symmetry expansion needed
    atoms = []
    for line in cif.splitlines():
        t = line.split()
        if len(t) == 7 and t[0] in ZNUCL and t[2] == "1" and t[6] == "1":
            atoms.append((t[0], t[1], float(t[3]), float(t[4]), float(t[5])))
    assert len(atoms) == 16, len(atoms)
    return cellpar, vol, atoms


def bct_lattice(cellpar):
    L, Lb, Lc, al, be, ga = cellpar
    assert abs(L - Lb) < 1e-9 and abs(L - Lc) < 1e-9 and abs(al - be) < 1e-9, cellpar
    ca, cg = math.cos(math.radians(al)), math.cos(math.radians(ga))
    c2 = -4.0 * L * L * ca
    a2 = (c2 - 4.0 * L * L * cg) / 2.0
    a, c = math.sqrt(a2), math.sqrt(c2)
    lat = np.array([[-a / 2, a / 2, c / 2], [a / 2, -a / 2, c / 2], [a / 2, a / 2, -c / 2]])
    # metric check against all six CIF parameters
    lens = np.linalg.norm(lat, axis=1)
    def ang(i, j):
        return math.degrees(math.acos(np.dot(lat[i], lat[j]) / (lens[i] * lens[j])))
    got = [lens[0], lens[1], lens[2], ang(1, 2), ang(0, 2), ang(0, 1)]
    err = max(abs(g - r) / r for g, r in zip(got, cellpar))
    assert err < 1e-9, (got, cellpar)
    return lat, a, c, got, err


def kgrid(ngkpt, shifts):
    pts = []
    for s in shifts:
        for i in range(ngkpt[0]):
            for j in range(ngkpt[1]):
                for k in range(ngkpt[2]):
                    pts.append(((i + s[0]) / ngkpt[0], (j + s[1]) / ngkpt[1], (k + s[2]) / ngkpt[2]))
    return np.array(pts)


def wrap(k):
    k = k - np.floor(k + 1e-9)
    k[np.abs(k - 1.0) < 1e-9] = 0.0
    return k


def kgrid_symmetry(rots_direct, ngkpt, shifts):
    """Is the shifted grid closed under the point group (reciprocal reduced coords: k' = R^-T k)? Count stars."""
    K = wrap(kgrid(ngkpt, shifts))
    keys = {tuple(np.round(k, 8)) for k in K}
    rk = [np.linalg.inv(R).T for R in rots_direct]
    closed = all(tuple(np.round(wrap(R @ k), 8)) in keys for R in rk for k in K)
    def nstars(ops):
        seen, n = set(), 0
        for k in K:
            t = tuple(np.round(k, 8))
            if t in seen:
                continue
            n += 1
            for R in ops:
                seen.add(tuple(np.round(wrap(R @ k), 8)))
        return n
    I = np.eye(3)
    with_tr = rk + [-R for R in rk]
    return {"n_full_bz": len(K), "closed_under_point_group": bool(closed),
            "n_ibz_kptopt1": nstars(with_tr) if closed else None,
            "n_half_bz_kptopt2": nstars([I, -I])}


def structure_checks(cif, lat, frac, symbols, vol_cif, ecut, ngkpt, shifts):
    out = {}
    vol = abs(np.linalg.det(lat))
    out["volume_A3"] = {"bct_cell": vol, "cif": vol_cif, "rel_diff": abs(vol - vol_cif) / vol_cif}
    out["det_sign_bct"] = float(np.sign(np.linalg.det(lat)))
    cart = frac @ lat
    def mind(s1, s2):
        best = []
        for i, a in enumerate(symbols):
            if a != s1:
                continue
            d = min(np.linalg.norm(cart[j] + np.array([n1, n2, n3]) @ lat - cart[i])
                    for j, b in enumerate(symbols) if b == s2 and j != i
                    for n1 in (-1, 0, 1) for n2 in (-1, 0, 1) for n3 in (-1, 0, 1))
            best.append(round(float(d), 4))
        return sorted(best)
    out["nearest_A"] = {"H-O per H": mind("H", "O"), "P-O per P": mind("P", "O"), "K-O per K": mind("K", "O")}
    npw = vol / BOHR_A ** 3 * (2 * ecut) ** 1.5 / (6 * math.pi ** 2)
    out["npw_estimate_per_k"] = round(npw)
    try:
        import spglib
        nums = [ZNUCL[s] for s in symbols]
        ds = spglib.get_symmetry_dataset((lat, frac, nums), symprec=1e-4)
        rots = ds.rotations
        out["spglib"] = {"version": spglib.__version__, "symprec": 1e-4, "international": ds.international,
                         "number": int(ds.number), "pointgroup": ds.pointgroup, "n_operations": int(len(rots))}
        ks = kgrid_symmetry(rots, ngkpt, shifts)
        out["kgrid"] = {"ngkpt": ngkpt, "shiftk": shifts, **ks}
        for n in (2, 3):
            out[f"kgrid_dry_k{n}"] = {"ngkpt": [n] * 3, **kgrid_symmetry(rots, [n] * 3, shifts)}
    except ImportError:
        out["spglib"] = "not available in this python: rerun with /root/.venvs/sulfa/bin/python"
    try:
        import io
        from ase.io import read
        at = read(io.StringIO(cif), format="cif")
        G_ase = at.cell.array @ at.cell.array.T
        G_bct = lat @ lat.T
        D_ase = at.get_all_distances(mic=True)
        from ase import Atoms
        b = Atoms(symbols=symbols, scaled_positions=frac, cell=lat, pbc=True)
        D_bct = b.get_all_distances(mic=True)
        same_order = list(at.get_chemical_symbols()) == list(symbols)
        out["ase_cross_check"] = {"ase": __import__("ase").__version__,
                                  "max_abs_metric_diff_A2": float(np.max(np.abs(G_ase - G_bct))),
                                  "same_atom_order": same_order,
                                  "max_abs_distance_diff_A": float(np.max(np.abs(D_ase - D_bct))) if same_order else None}
    except ImportError:
        out["ase_cross_check"] = "ase not available in this python"
    return out


STRUCT_HDR = """# Structure: KDP mp-696752 (Materials Project PBE-relaxed cell; I-42d, H at the O-H-O midpoint) as stored in
# Trinquet et al.'s nlodb.json (md5 {md5}; doi:10.24435/materialscloud:w5-d6). Fractional coordinates = the CIF's,
# cell vectors = body-centred-tetragonal form with the CIF metric (make_step0_inputs.py; structure_check.json).
# Cartesian frame of every tensor: x || a_conv, y || b_conv, z || c_conv; a_conv = {a:.8f} A, c_conv = {c:.8f} A.
"""


def structure_block(lat, a, c, atoms, ecut, ngkpt, shifts, psp_rel, kcomment="nlodb entry input_params"):
    types = [ELEMENTS.index(s) + 1 for s, *_ in atoms]
    nel = sum(ZION[s] for s, *_ in atoms)
    assert nel % 2 == 0
    lines = [STRUCT_HDR.format(md5=NLODB_MD5, a=a, c=c).rstrip("\n")]
    lines.append("acell 3*1.0 Angstrom")
    lines.append("rprim")
    for v in lat:
        lines.append("  " + "  ".join(f"{x:16.10f}" for x in v))
    lines.append(f"natom {len(atoms)}")
    lines.append(f"ntypat {len(ELEMENTS)}")
    lines.append("znucl " + " ".join(str(ZNUCL[s]) for s in ELEMENTS) + "   # " + " ".join(ELEMENTS))
    lines.append(f'pp_dirpath "{psp_rel}"   # PseudoDojo NC-SR LDA v0.3 (md5 = the entry\'s pseudopotential_md5)')
    lines.append('pseudos "' + ", ".join(PSP[s] for s in ELEMENTS) + '"')
    lines.append("typat " + " ".join(str(t) for t in types))
    lines.append("xred   # CIF labels: " + " ".join(lab for _, lab, *_ in atoms))
    for s, lab, x, y, z in atoms:
        lines.append(f"  {x:.8f}  {y:.8f}  {z:.8f}   # {lab}")
    lines.append(f"nband {nel // 2}   # = number of occupied bands ({nel} valence electrons), required by optdriver 5")
    lines.append("nbdbuf 0")
    lines.append(f"ecut {ecut:g}   # Ha, nlodb entry input_params")
    lines.append("ngkpt " + " ".join(str(n) for n in ngkpt) + f"   # {kcomment}")
    lines.append(f"nshiftk {len(shifts)}")
    lines.append("shiftk " + "\n       ".join(" ".join(f"{x:5.2f}" for x in s) for s in shifts))
    lines.append("# ixc not set: taken from the psp8 files (pspxc -1012 = libxc Slater + PW92 LDA; allowed for optdriver 5)")
    lines.append("nstep 100")
    lines.append("paral_atom 0   # nonlinear driver: no parallelisation over atoms")
    lines.append("prtwf 0\nprtden 0\nprteig 0")
    return "\n".join(lines) + "\n"


DS_COMMON = """#DS1 SCF (IBZ)
   prtden1    1
    prtwf1    1
   kptopt1    1
   tolvrs1    1.0d-18     # tutorial: toldfe 1e-12; tighter SCF density for the 3rd-order step
#DS2 NSCF half BZ
   getden2    1
   kptopt2    2
   getwfk2    1
     iscf2   -2
   tolwfr2    1.0d-22
    prtwf2    1
#DS3 DDK (fully converged Sternheimer; needed by the E-field and the 2nd-order datasets)
   getwfk3    2
   kptopt3    2
   rfelfd3    2
   tolwfr3    1.0d-22
    prtwf3    1
#DS4 electric field (all 3 directions and all half-BZ k-points kept: prepanl 1); gives eps_inf; no scissor
   getwfk4    2
   kptopt4    2
   getddk4    3
   rfelfd4    3
   tolvrs4    1.0d-12
  prepanl4    1
    prtwf4    1
   prtden4    1
"""

DS_FULL_TAIL = """#DS5 d2/dkdk (directions selected by prepanl 1 from the crystal symmetry)
 rf2_dkdk5    1
   getwfk5    2
   kptopt5    2
   getddk5    3
  prepanl5    1
   tolwfr5    1.0d-22
    prtwf5    1
#DS6 d2/dkde
 rf2_dkde6    1
   getwfk6    2
   getddk6    3
  get1den6    4
 getdelfd6    4
  getdkdk6    5
  prepanl6    1
   tolwfr6    1.0d-22
   kptopt6    2
    prtwf6    1
#DS7 3rd-order energy, full DFPT (usepead 0)
   getwfk7    2
   getddk7    3
  get1den7    4
   get1wf7    4
  getdkde7    6
   kptopt7    2
optdriver7    5
  usepead7    0
  d3e_pert1_elfd7 1
  d3e_pert2_elfd7 1
  d3e_pert3_elfd7 1
nonlinear_info7 1        # print the separate contributions to E(3) (documented as not time consuming)
#DS8 3rd-order energy, PEAD (usepead 1; Veithen 2005, the route of Trinquet's Abiflows workflow)
   getwfk8    2
  get1den8    4
   get1wf8    4
   kptopt8    2
optdriver8    5
  usepead8    1
  d3e_pert1_elfd8 1
  d3e_pert2_elfd8 1
  d3e_pert3_elfd8 1
"""

DS_PEAD_TAIL = """#DS5 3rd-order energy, PEAD (usepead 1; Veithen 2005, the route of Trinquet's Abiflows workflow)
   getwfk5    2
  get1den5    4
   get1wf5    4
   kptopt5    2
optdriver5    5
  usepead5    1
  d3e_pert1_elfd5 1
  d3e_pert2_elfd5 1
  d3e_pert3_elfd5 1
"""


def mrgddb(label, prefix, ds3, route):
    return (f"{label}_{route}.ddb\nKDP mp-696752 {label}: 2nd-order (DS4 E-field) + 3rd-order (DS{ds3}, {route}) DDB\n2\n"
            f"../dfpt/{prefix}o_DS4_DDB\n../dfpt/{prefix}o_DS{ds3}_DDB\n")


def anaddb(label, route):
    return ("# anaddb: d (pm/V) only (nlflag 3), as the validated AlP pipeline; eps_inf is read from the abinit DS4 output\n"
            "   dieflag  0\n    nlflag  3\n   ramansr  0\n       asr  0\n    chneut  0\n"
            f'ddb_filepath "{label}_{route}.ddb"\noutput_file "anaddb_{label}_{route}.abo"\n')


def cmd_inputs():
    e = load_entry()
    ip = e["input_params"]
    cif = ip["structure"]
    cellpar, vol_cif, atoms = parse_cif(cif)
    assert [a[0] for a in atoms] == ["H"] * 4 + ["K"] * 2 + ["O"] * 8 + ["P"] * 2
    lat, a, c, got, err = bct_lattice(cellpar)
    frac = np.array([[x, y, z] for _, _, x, y, z in atoms])
    symbols = [s for s, *_ in atoms]
    ecut, ngkpt, shifts = float(ip["ecut"]), list(ip["ngkpt"]), [list(s) for s in ip["shiftk"]]
    assert int(ip["nshiftk"]) == len(shifts) == 2
    # psp md5 check against the entry
    psp_md5 = [md5(HERE / "psp" / PSPDIR / PSP[s]) for s in ELEMENTS]
    assert psp_md5 == ip["pseudopotential_md5"], (psp_md5, ip["pseudopotential_md5"])

    chk = {"generator": "make_step0_inputs.py", "entry": MPID, "nlodb_md5": NLODB_MD5,
           "cif_cellpar": cellpar, "bct_cellpar": got, "max_rel_metric_err": err,
           "a_conv_A": a, "c_conv_A": c, "psp_md5_match_entry": True, "psp_md5": dict(zip(ELEMENTS, psp_md5)),
           "trinquet_reference": {"d_xyz_pm_per_V": e["dte_output"]["dte"][0][1][2],
                                  "d_zxy_pm_per_V": e["dte_output"]["dte"][2][0][1],
                                  "eps_inf_xx_yy_zz": [e["dte_output"]["eps_inf"][i][i] for i in range(3)]}}
    chk.update(structure_checks(cif, lat, frac, symbols, vol_cif, ecut, ngkpt, shifts))
    (HERE / "structure_check.json").write_text(json.dumps(chk, indent=1) + "\n")

    inp = HERE / "inputs"
    inp.mkdir(exist_ok=True)
    psp_rel = f"../../psp/{PSPDIR}"       # run dirs are RUNBASE/<label>/dfpt
    files = {}
    def abi(name, title, ds_text, ndtset, kmesh):
        kc = "nlodb entry input_params" if kmesh == ngkpt else f"memory dry run (step 0: {ngkpt})"
        sb = structure_block(lat, a, c, atoms, ecut, kmesh, shifts, psp_rel, kc)
        files[name] = f"# {title}\n# generated by make_step0_inputs.py (PLAN.md 6.5 step 0); ABINIT 10.0.3\nndtset {ndtset}\n" \
                      + ds_text + "\n" + sb
    chains = {"full": ("full DFPT (DS7, usepead 0) and PEAD (DS8, usepead 1)", DS_COMMON + DS_FULL_TAIL, 8,
                       [("full", 7), ("pead", 8)]),
              "pead": ("PEAD only (DS5, usepead 1)", DS_COMMON + DS_PEAD_TAIL, 5, [("pead", 5)])}
    for ch, (what, ds, nds, routes) in chains.items():
        for n in (None, 2, 3):
            lab = f"step0_{ch}" if n is None else f"step0_{ch}_dry_k{n}"
            if n is None:
                title = f"KDP mp-696752 static d: {what}, E-field only (the step-0 reproduction mesh)"
            else:
                title = (f"KDP mp-696752 {what} at ngkpt {n}^3 x 2 shifts: memory calibration (RSS per k-point) "
                         "and a coarse point of the k-series (not the reproduction)")
            abi(f"{lab}.abi", title, ds, nds, ngkpt if n is None else [n] * 3)
            for route, d3 in routes:
                files[f"mrgddb_{lab}_{route}.in"] = mrgddb(lab, lab, d3, route)
                files[f"anaddb_{lab}_{route}.abi"] = anaddb(lab, route)
    for n, t in files.items():
        (inp / n).write_text(t)
    (inp / "MD5SUMS.txt").write_text("".join(f"{md5(inp / n)}  {n}\n" for n in sorted(files)))
    print(json.dumps({k: chk[k] for k in ("a_conv_A", "c_conv_A", "max_rel_metric_err", "nearest_A",
                                          "npw_estimate_per_k")}, indent=1))
    print(json.dumps({k: chk.get(k) for k in ("spglib", "kgrid", "kgrid_dry_k2", "kgrid_dry_k3",
                                              "ase_cross_check")}, indent=1))
    print("wrote", ", ".join(sorted(files)))


# -------------------------------------------------------------------------------------------------------------- jobs
def job(job_id, cmds, ranks, after, workdir, note, timeout_h):
    return {"job_id": job_id, "commands": cmds, "cores": ranks, "ranks": ranks, "threads": 1, "depends_on": after,
            "env": "abinit", "note": "DRAFT, NOT SUBMITTED (lead submits). " + note, "rerun_on_interrupt": True,
            "restartable": False, "timeout_h": timeout_h, "workdir": workdir}


def cmd_jobs(after_msi, after_s2):
    out = HERE / "jobs"
    out.mkdir(exist_ok=True)
    am = after_msi.split(",") if after_msi else ["<SET-AT-SUBMIT: last queued msi job>"]
    a2 = after_s2.split(",") if after_s2 else ["<SET-AT-SUBMIT: last queued s2 job>"]
    s = "bash ../step.sh"
    def steps(lab, routes, memlimit=None):
        ml = f"MEMLIMIT_KB={memlimit} " if memlimit else ""
        c = [f"{ml}{s} abinit {lab}.abi dfpt"]
        for r in routes:
            c += [f"{s} mrgddb mrgddb_{lab}_{r}.in ddb", f"{s} anaddb anaddb_{lab}_{r}.abi ddb"]
        return c
    gate = "python3 -I ../mem_extrapolate.py dfpt/{p}_dry_k2.abi.time:8 dfpt/{p}_dry_k3.abi.time:27 64 {lim}"
    jobs = [
        job("LFC2-KDP0-peaddry",
            steps("step0_pead_dry_k2", ["pead"], 3000000) + steps("step0_pead_dry_k3", ["pead"], 3500000)
            + [gate.format(p="step0_pead", lim=4.5)],
            1, am, f"{RUNBASE}/peaddry",
            "PLAN 6.5 step 0, msi, 1 rank: the PEAD chain at ngkpt 2^3 and 3^3 (x2 shifts; 8 and 27 half-BZ k). "
            "Measures RSS per k-point and extrapolates to the 64-k mesh: exits 3 (so LFC2-KDP0-pead does not start) "
            "if 1.15 x the predicted peak exceeds 4.5 GB. The same runs give PEAD d and eps_inf at k 2^3 and 3^3 "
            "(k-series). Est. 2-7 core-h (35/64 of the PEAD chain), <= ~2.5 GB, disk ~3 GB.", 12.0),
        job("LFC2-KDP0-pead", steps("step0_pead", ["pead"], 4900000),
            1, ["LFC2-KDP0-peaddry"], f"{RUNBASE}/pead",
            "PLAN 6.5 step 0 (Trinquet KDP mp-696752 reproduction, PEAD), msi, 1 rank, beside one 1-rank M8 job "
            "(~1.5 GB): est. 4-12 core-h, 3-4 GB (peaddry gates it; step.sh stops abinit above 4.9 GB summed RSS). "
            "Disk ~5.5 GB (WFK + 3 DDK + 3 E-field 1WF).", 24.0),
        job("LFC2-KDP0-fulldry",
            steps("step0_full_dry_k2", ["full", "pead"]) + steps("step0_full_dry_k3", ["full", "pead"])
            + [gate.format(p="step0_full", lim=14.0)],
            4, a2, f"{RUNBASE}/fulldry",
            "PLAN 6.5 step 0, s2 (t2d-standard-4, 16 GB), 4 ranks, behind s2's queue: the full chain (DFPT usepead 0 "
            "+ PEAD) at ngkpt 2^3 and 3^3. Memory gate for LFC2-KDP0-full (exits 3 if 1.15 x the predicted 64-k peak "
            "exceeds 14 GB) and the coarse points of the full-DFPT k-series. Est. 4-14 core-h (1-4 h wall).", 8.0),
        job("LFC2-KDP0-full", steps("step0_full", ["full", "pead"]),
            4, ["LFC2-KDP0-fulldry"], f"{RUNBASE}/full",
            "PLAN 6.5 step 0, s2, 4 ranks (k-parallel): full DFPT (usepead 0) + PEAD on the same run at the "
            "reproduction mesh. Est. 8-26 core-h (2-7 h wall), 5-9 GB summed over ranks (gated by fulldry), disk "
            "~17 GB (WFK + 3 DDK + 3 E-field 1WF + <=6 dkdk + <=9 dkde 2WF).", 12.0),
    ]
    for j in jobs:
        (out / f"{j['job_id']}.json").write_text(json.dumps(j, indent=1) + "\n")
    (out / "ORDER.txt").write_text("# msi: LFC2-KDP0-peaddry -> LFC2-KDP0-pead (after M4; beside one 1-rank M8 job)\n"
                                   "# s2:  LFC2-KDP0-fulldry -> LFC2-KDP0-full (behind the last queued s2 job)\n"
                                   + "".join(j["job_id"] + "\n" for j in jobs))
    print("wrote", ", ".join(j["job_id"] for j in jobs), "(DRAFTS)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("extract"); p.add_argument("nlodb")
    sub.add_parser("inputs")
    p = sub.add_parser("jobs"); p.add_argument("--after-msi"); p.add_argument("--after-s2")
    a = ap.parse_args()
    if a.cmd == "extract":
        cmd_extract(a.nlodb)
    elif a.cmd == "inputs":
        cmd_inputs()
    else:
        cmd_jobs(a.after_msi, a.after_s2)


if __name__ == "__main__":
    main()
