#!/usr/bin/env python3
"""PLAN.md 6.5 LF chi(2) pilot, step 1, KDP_a part: the DESIGN_step1.md section 5 gates G1-G11 and the reported items
R1-R7, as fixed before any run. Runs on msi (py env: numpy, h5py), nice 10; light text parsing only. Writes OUT.json.

usage:
  python -I analyse_step1.py RUNS_DIR OUT.json [--repo REPO]
     RUNS_DIR = copy of s5:/data/runs/validation/lf_chi2_pilot/step1 with dry/, main/, ec48/ (each: dfpt/, ddb/ and
                _queue/<JOB>/logs/ as pulled for step 0), and, once the IPA chain has run, ipa/run/ (ipa_*.abo,
                nscf_ibzo_GSR.nc, optic_ipa_nbs{440,330,220}_*-ChiTotRe.out / -linopt.out, starspread_A1.txt).
     Without ipa/run the DFPT-side gates are applied and G5, G6, G10, G11, R1-R3, R6 are 'pending'.
  python -I analyse_step1.py --list-refs [--repo REPO]     # repo files read here (rsync -R them to msi with this script)
  python -I analyse_step1.py --selftest-parsers STEP0_FULL_DIR T2_RUN_DIR
     parser check on outputs that exist: step 0's s5 run full/ (must give RESULT_step0_full.json's d36 and eps exactly)
     and T2's run/ (optic text format: 18 SHG + 6 linear files of optic_A1, first rows at 0.008163 / 0.016327 eV).
Parsers: analyse_step0.py (cart_d_blocks, eps_block, voigt) and report_step0_full.py (converged_lines), imported
unchanged from the repo; G5 (moved here from the s3 ipa_check job, lf1 verifier item 8) compares the IPA GS energy
with main's DS1.

Frame: the Fdd2 calculation frame (x || a_o, y || b_o, z || c). Tetragonal values (d36, d14) use R (theta = -45 deg
about c) from systems/KDP_a_Fdd2/system_info.json: d_t[i,j,k] = R[i,l] R[j,m] R[k,n] d_o[l,m,n].
Static IPA d (DESIGN_step1.md 2.1): optic 10.0.3 is resonant-only (R); R has a term linear in omega, so
chi_static = 2 chi(w1) - chi(2 w1) from the first two rows of ChiTotRe column 3 (pm/V), and d = chi/2; this is the
static (R+AR)/2 (normalisation RESULT.md l.70, l.93-95). No scissor on either side: ABINIT's third-order DFPT has no
scissor term (DESIGN.md 1, 4), so R_LF is at the LDA gap on both sides.
"""
import glob
import hashlib
import importlib.util
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
HA_EV = 27.211386245988
MM2 = ["113", "223", "311", "322", "333"]
SEL = 0.10                     # components >= 10 % of the largest (DESIGN_step1.md 5)
SYM_TOL = 1e-4
HALF_ULP = 5e-7                # anaddb prints Voigt d with 6 decimals
PSPNAME = "ONCVPSP-LDA-PDv0.4_ed48f67"
PSPFILES = ["H.psp8", "O.psp8", "P.psp8", "K-sp.psp8"]
RUNS = {  # job dir, label, half-BZ k, IBZ k (DS1), ecut, ngfft
    "k3": ("dry", "step1_k3", 14, 8, 42, 96),
    "k4": ("dry", "step1_k4", 36, 18, 42, 96),
    "k6": ("main", "step1_k6", 112, 46, 42, 96),
    "k4_ec48": ("ec48", "step1_k4_ec48", 36, 18, 48, 108),
}
JOBID = {"dry": "LFC2-KDPa1-dry", "main": "LFC2-KDPa1-main", "ec48": "LFC2-KDPa1-ec48"}
REFS = {  # repo-relative path -> pinned md5 (None: recorded, not pinned)
    "validation/lf_chi2_pilot/analyse_step0.py": "4621ed1003f020b656282122c5a4c533",
    "validation/lf_chi2_pilot/report_step0_full.py": "91f0e8e44e7ac9cea4b49da95c5dd576",
    "validation/lf_chi2_pilot/report_step0_pead.py": "64e6d7aa3e9d6d1093b77be963cf9944",
    "validation/lf_chi2_pilot/psp/CHECK_LDA04_ed48f67.json": None,
    "validation/lf_chi2_pilot/inputs_step1/MD5SUMS.txt": None,
    "validation/lf_chi2_pilot/structure_check_step1.json": None,
    "validation/lf_chi2_pilot/source/nlodb_KDP_entries.json": None,
    "systems/KDP_a_Fdd2/system_info.json": None,
    "results/stage5/KDP_a_Fdd2/s5_nc/eps_inf_lf_vs_ipa.json": "cebc6bdc315684a662f139dcf16c10a7",
    "results/stage2/KDP_a_Fdd2/scissor.json": "401973d0453ab5e0863e98285ea8eb17",
    "scripts/optics_tools.py": "1196a3febe8477ecc1b953755cdfc899",
}


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def load_mod(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def refs(repo):
    got = {}
    for rel, want in REFS.items():
        p = os.path.join(repo, rel)
        m = md5(p)
        if want and m != want:
            sys.exit(f"STOP: {rel} md5 {m} != pinned {want}")
        got[rel] = m
    os.environ["STEP0_DIR"] = os.path.join(repo, "validation", "lf_chi2_pilot")
    sys.path.insert(0, os.environ["STEP0_DIR"])
    A = load_mod("analyse_step0", os.path.join(repo, REFS_KEY("analyse_step0.py")))
    RF = load_mod("report_step0_full", os.path.join(repo, REFS_KEY("report_step0_full.py")))
    OT = load_mod("optics_tools", os.path.join(repo, "scripts", "optics_tools.py"))
    return got, A, RF, OT


def REFS_KEY(f):
    return os.path.join("validation", "lf_chi2_pilot", f)


# ------------------------------------------------------------------------------------------------- abo parsing
def datasets(txt):
    parts = re.split(r"^== DATASET\s+(\d+)\s=+$", txt, flags=re.M)
    return {int(parts[i]): parts[i + 1] for i in range(1, len(parts), 2)}


def last_etot(section):
    e = re.findall(r"^ ETOT\s+\d+\s+(-?\d+\.\d+)", section, flags=re.M)
    return float(e[-1]) if e else None


def abo_facts(abo, ndt_expected=None):
    txt = open(abo).read()
    head = txt.split("== DATASET", 1)[0] if "== DATASET" in txt else txt
    groups = re.findall(r"space group (.+?) \(#\s*(\d+)\)", head)
    nsym = [int(x) for x in re.findall(r"nsym =\s+(\d+)", head)]
    psp = re.findall(r"psp file is (\S+)", txt)
    pspxc = re.findall(r"^\s*(\d+)\s+(-?\d+)\s+\d+\s+\d+\s+\d+\s+\S+\s+pspcod,pspxc", txt, flags=re.M)
    nelect = sorted({float(x) for x in re.findall(r"nelect:\s+([0-9.E+-]+)", txt)})
    ixc = re.findall(r"^\s+ixc\s+(-?\d+)\s*$", txt, flags=re.M)
    ngfft = re.findall(r"^\s+ngfft\s+(\d+)\s+(\d+)\s+(\d+)\s*$", txt, flags=re.M)
    notenough = len(re.findall(r"was not enough SCF cycles", txt))
    return {"abo": abo, "md5": md5(abo), "space_groups": sorted({f"{g.strip()} #{n}" for g, n in groups}),
            "space_group_numbers": sorted({int(n) for _, n in groups}), "n_space_group_lines": len(groups),
            "nsym": sorted(set(nsym)), "psp_files": sorted(set(psp)), "pspcod_pspxc": sorted(set(pspxc)),
            "nelect": nelect, "ixc": sorted(set(ixc)), "ngfft": sorted({" ".join(n) for n in ngfft}),
            "not_enough_scf_warnings": notenough, "completed": "Calculation completed." in txt}


def g1_ok(f):
    want = {f"{PSPNAME}/{p}" for p in PSPFILES}
    files = {"/".join(p.split("/")[-2:]) for p in f["psp_files"]}
    return (files == want and f["pspcod_pspxc"] == [("8", "-1012")] and f["nelect"] == [80.0]
            and f["ixc"] == ["-1012"])


def g2_abo_ok(f, nds):
    return f["space_group_numbers"] == [43] and f["nsym"] == [4] and f["n_space_group_lines"] >= nds


# ------------------------------------------------------------------------------------------------ DFPT points
def tensor(block):
    d = np.zeros((3, 3, 3))
    for (i, j, k), v in block.items():
        d[i - 1, j - 1, k - 1] = v
    return d


def comp(d, c):
    return float(d[int(c[0]) - 1, int(c[1]) - 1, int(c[2]) - 1])


def sym_check(block):
    big = max(abs(v) for v in block.values())
    groups = {}
    for k, v in block.items():
        groups.setdefault(tuple(sorted(k)), []).append(v)
    spread = max(max(g) - min(g) for g in groups.values()) / big
    forb = max((abs(v) for k, v in block.items() if k.count(1) % 2 or k.count(2) % 2), default=0.0) / big
    return {"perm_spread_rel": spread, "max_forbidden_rel_mm2": forb,
            "pass": spread <= SYM_TOL and forb <= SYM_TOL}


def voigt_vs_cart(v, block):
    pairs = {0: (1, 1), 1: (2, 2), 2: (3, 3), 3: (2, 3), 4: (1, 3), 5: (1, 2)}
    return max(abs(v[i][J] - block[(i + 1,) + pairs[J]]) for i in range(3) for J in range(6))


def dfpt_point(A, RF, runs, key):
    job, label, nk, nibz, ecut, nfft = RUNS[key]
    rd = os.path.join(runs, job)
    abo = os.path.join(rd, "dfpt", f"{label}.abo")
    if not os.path.isfile(abo):
        return None
    bl = A.cart_d_blocks(abo)
    if len(bl) != 2:
        return {"error": f"{abo}: {len(bl)} d blocks, expected 2 (DS7 full, DS8 PEAD)"}
    full, pead = bl
    eps = A.eps_block(abo)
    txt = open(abo).read()
    ds = datasets(txt)
    nk_ds = {n: int(m) for n, m in re.findall(r"^\s+nkpt(\d)\s+(\d+)\s*$", txt, flags=re.M)}
    an = {}
    for route, blk in (("full", full), ("pead", pead)):
        f = os.path.join(rd, "ddb", f"anaddb_{label}_{route}.abo")
        if os.path.isfile(f):
            v = A.voigt(f)
            an[route] = {"file": f, "md5": md5(f), "max_abs_voigt_minus_cart": voigt_vs_cart(v, blk)}
    conv = RF.converged_lines(abo)
    c = conv["datasets"]
    tol_ok = (c["DS1"]["n_converged"] >= 1 and c["DS1"]["tol"] == ["1.00E-18"]
              and (c["DS2"]["nscf_residm_max"] or 1.0) <= 1e-22
              and c["DS3"]["n_converged"] == 3 and c["DS3"]["tol"] == ["1.00E-22"]
              and c["DS4"]["n_converged"] == 3 and c["DS4"]["tol"] == ["1.00E-12"]
              and c["DS5"]["n_converged"] >= 1 and c["DS5"]["tol"] == ["1.00E-22"]
              and c["DS6"]["n_converged"] >= 1 and c["DS6"]["tol"] == ["1.00E-22"] and conv["completed"])
    facts = abo_facts(abo)
    inp = os.path.join(rd, "dfpt", f"{label}.abi")
    return {"label": label, "job": JOBID[job], "half_BZ_k": nk, "ecut_Ha": ecut, "ngfft": nfft,
            "nkpt_by_dataset": nk_ds, "nkpt_ok": nk_ds.get("1") == nibz and all(nk_ds.get(str(n)) == nk for n in range(2, 9)),
            "d_full_DS7": {c_: comp(tensor(full), c_) for c_ in MM2}, "d_pead_DS8": {c_: comp(tensor(pead), c_) for c_ in MM2},
            "sym_full": sym_check(full), "sym_pead": sym_check(pead), "anaddb": an,
            "eps_inf_DS4": [eps[0][0], eps[1][1], eps[2][2]] if eps else None, "eps_offdiag_max": (
                max(abs(eps[i][j]) for i in range(3) for j in range(3) if i != j) if eps else None),
            "etot_DS1_Ha": last_etot(ds.get(1, "")), "convergence": conv, "convergence_ok": tol_ok and
            facts["not_enough_scf_warnings"] == 0, "abo_facts": facts,
            "input_copy_md5": md5(inp) if os.path.isfile(inp) else None,
            "memkill": sorted(glob.glob(os.path.join(rd, "dfpt", "*.memkill"))),
            "_full": full, "_pead": pead}


def queue_log_grep(runs, job, pattern):
    hits = []
    for p in sorted(glob.glob(os.path.join(runs, job, "_queue", JOBID[job], "logs", "*.log"))):
        for line in open(p, errors="replace"):
            if re.search(pattern, line):
                hits.append((os.path.basename(p), line.strip()))
    return hits


# ------------------------------------------------------------------------------------------------------ IPA side
def optic_blocks(path):
    res, cur, hdr = [], [], ""
    for line in open(path):
        s = line.strip()
        if not s:
            continue
        if s.startswith("#"):
            if cur:
                res.append((hdr, np.array(cur)))
                cur = []
            hdr = s
            continue
        cur.append([float(x) for x in s.split()])
    if cur:
        res.append((hdr, np.array(cur)))
    return res


def optic_static(rd, stem, comps):
    """chi_static = 2 chi(w1) - chi(2 w1) (column 3, pm/V); d = chi/2. Returns {comp: d}, row energies."""
    out, rows = {}, None
    for c in comps:
        p = os.path.join(rd, f"{stem}_{int(c[0]):04d}_{int(c[1]):04d}_{int(c[2]):04d}-ChiTotRe.out")
        if not os.path.isfile(p):
            return None, None
        arr = optic_blocks(p)[-1][1]
        rows = [float(arr[0, 0]), float(arr[1, 0])]
        out[c] = (2.0 * arr[0, 2] - arr[1, 2]) / 2.0
    return out, rows


def optic_eps_w1(rd, stem):
    e = []
    for i in (1, 2, 3):
        p = os.path.join(rd, f"{stem}_{i:04d}_{i:04d}-linopt.out")
        if not os.path.isfile(p):
            return None
        re_blk = [a for h, a in optic_blocks(p) if "Re(eps(w))" in h]
        e.append(float(re_blk[0][0, 1]))
    return e


ALL18 = ["111", "122", "133", "123", "113", "112", "211", "222", "233", "223", "213", "212",
         "311", "322", "333", "323", "313", "312"]


def full_tensor_from_optic(dd):
    d = np.zeros((3, 3, 3))
    for c, v in dd.items():
        i, j, k = (int(x) - 1 for x in c)
        d[i, j, k] = d[i, k, j] = v
    return d


def ipa_side(rd):
    if not os.path.isdir(rd):
        return None
    r = {"dir": rd}
    for f in ("ipa_gs", "ipa_nscf_ibz", "ipa_a1"):
        p = os.path.join(rd, f + ".abo")
        r[f] = abo_facts(p) if os.path.isfile(p) else None
    gs = os.path.join(rd, "ipa_gs.abo")
    r["etot_gs_Ha"] = last_etot(open(gs).read()) if os.path.isfile(gs) else None
    conv = {}
    for f in ("ipa_gs", "ipa_nscf_ibz"):
        p = os.path.join(rd, f + ".abo")
        if os.path.isfile(p):
            t = open(p).read()
            conv[f] = {"converged_lines": re.findall(r"(vres2|max residual)\s*=\s*([0-9.E+-]+)\s*<\s*(tolvrs|tolwfr)", t),
                       "residm": [float(x) for x in re.findall(r"residm:\s*([0-9.E+-]+)", t)]}
    r["convergence"] = conv
    gsr = os.path.join(rd, "nscf_ibzo_GSR.nc")
    if os.path.isfile(gsr):
        try:
            import h5py
            with h5py.File(gsr, "r") as h:
                e = np.array(h["eigenvalues"])[0]          # (nkpt, mband), Ha
            r["gap_LDA_eV"] = {"fundamental": float((e[:, 40].min() - e[:, 39].max()) * HA_EV),
                               "direct_min": float(((e[:, 40] - e[:, 39]).min()) * HA_EV), "nkpt": int(e.shape[0]),
                               "source": gsr, "md5": md5(gsr)}
        except Exception as ex:  # noqa: BLE001
            r["gap_LDA_eV"] = {"error": str(ex)}
    ss = sorted(glob.glob(os.path.join(rd, "starspread*A1*.txt")) + glob.glob(os.path.join(rd, "..", "starspread*A1*.txt")))
    if ss:
        m = re.search(r"\(bands <= (\d+)\)\s+([0-9.eE+-]+) Ha", open(ss[0]).read())
        r["starspread"] = {"file": ss[0], "bands": int(m.group(1)), "max_spread_Ha": float(m.group(2))} if m else None
    r["optic"] = {}
    for nbs in (440, 330, 220):
        comps = ALL18 if nbs == 440 else MM2
        st, rows = optic_static(rd, f"optic_ipa_nbs{nbs}", comps)
        if st is None:
            continue
        r["optic"][nbs] = {"d_static": st, "row_energies_eV": rows,
                           "eps_w1_xx_yy_zz": optic_eps_w1(rd, f"optic_ipa_nbs{nbs}")}
    return r


# ------------------------------------------------------------------------------------------------------- analysis
def rel(a, b):
    return a / b - 1.0


def selected(dd):
    big = max(abs(v) for v in dd.values())
    return [c for c in MM2 if abs(dd[c]) >= SEL * big]


def rotate(R, d):
    return np.einsum("il,jm,kn,lmn->ijk", R, R, R, d)


def analyse(runs, out, repo):
    got, A, RF, OT = refs(repo)
    J = lambda rel_: json.load(open(os.path.join(repo, rel_)))  # noqa: E731
    si = J("systems/KDP_a_Fdd2/system_info.json")
    R = np.array(si["frame"]["rotation_to_reference_frame"]["R"])
    lf = J("results/stage5/KDP_a_Fdd2/s5_nc/eps_inf_lf_vs_ipa.json")
    case = {c["case"]: c for c in lf["cases"]}
    sc = J("results/stage2/KDP_a_Fdd2/scissor.json")
    chk = J("validation/lf_chi2_pilot/structure_check_step1.json")
    inmd5 = dict(l.split()[::-1] for l in open(os.path.join(repo, "validation/lf_chi2_pilot/inputs_step1/MD5SUMS.txt"))
                 if l.strip())
    psprep = open(os.path.join(repo, "validation/lf_chi2_pilot/psp/CHECK_LDA04_ed48f67.json")).read()

    P = {k: dfpt_point(A, RF, runs, k) for k in RUNS}
    if any(isinstance(p, dict) and "error" in p for p in P.values()):
        sys.exit(json.dumps({k: p["error"] for k, p in P.items() if p and "error" in p}))
    have = {k: p is not None for k, p in P.items()}
    ipa = ipa_side(os.path.join(runs, "ipa", "run"))
    G, Rp = {}, {}
    pts = [p for p in P.values() if p]

    # G1 pseudopotentials
    staged = {j: bool(queue_log_grep(runs, j, r"^STAGED_MD5_OK$")) for j in ("dry", "main", "ec48")
              if os.path.isdir(os.path.join(runs, j))}
    abos = [p["abo_facts"] for p in pts] + ([ipa[f] for f in ("ipa_gs", "ipa_nscf_ibz", "ipa_a1") if ipa[f]] if ipa else [])
    G["G1_pseudopotentials"] = {"check_lda04": psprep.rstrip().splitlines()[-1],
                                "every_abo_LDA_v04_pspxc_-1012_nelect_80_ixc_-1012": all(g1_ok(f) for f in abos),
                                "staged_md5_ok_logged": staged,
                                "pass": psprep.rstrip().endswith("CHECK_LDA04 PASS") and all(g1_ok(f) for f in abos)
                                and all(staged.values()) and bool(staged)}
    # G2 structure
    inputs_ok = {p["label"]: p["input_copy_md5"] == inmd5.get(p["label"] + ".abi") for p in pts}
    G["G2_structure"] = {"selftest_generator": all(chk["selftest"].values()), "spglib": chk["spglib"],
                         "input_copies_md5_eq_generated": inputs_ok,
                         "every_abo_space_group_43_nsym_4": {p["label"]: g2_abo_ok(p["abo_facts"], 8) for p in pts},
                         "nkpt_per_dataset_ok": {p["label"]: p["nkpt_ok"] for p in pts}}
    if ipa:
        G["G2_structure"]["ipa_abo_space_group_43_nsym_4"] = {f: g2_abo_ok(ipa[f], 1) for f in ("ipa_gs", "ipa_nscf_ibz", "ipa_a1")
                                                              if ipa[f]}
    G["G2_structure"]["pass"] = (all(chk["selftest"].values()) and chk["spglib"]["number"] == 43
                                 and all(inputs_ok.values()) and all(G["G2_structure"]["every_abo_space_group_43_nsym_4"].values())
                                 and all(G["G2_structure"]["nkpt_per_dataset_ok"].values())
                                 and all(G["G2_structure"].get("ipa_abo_space_group_43_nsym_4", {}).values()))
    # G3 convergence
    g3 = {p["label"]: p["convergence_ok"] for p in pts}
    if ipa and ipa["convergence"]:
        cg = ipa["convergence"].get("ipa_gs", {})
        cn = ipa["convergence"].get("ipa_nscf_ibz", {})
        g3["ipa_gs"] = any(t == "tolvrs" and float(v) < 1e-18 for _, v, t in cg.get("converged_lines", [])) and \
            ipa["ipa_gs"]["not_enough_scf_warnings"] == 0
        g3["ipa_nscf_ibz (bands <= 440, nbdbuf 44)"] = bool(cn.get("residm")) and max(cn["residm"]) <= 1e-20 and \
            ipa["ipa_nscf_ibz"]["not_enough_scf_warnings"] == 0
        g3["ipa_a1 completed"] = bool(ipa["ipa_a1"] and ipa["ipa_a1"]["completed"])
    G["G3_convergence"] = {**g3, "pass": all(g3.values())}
    # G4 DFPT tensor (main 6^3, both routes; the others reported)
    g4 = {}
    for p in pts:
        g4[p["label"]] = {"full": p["sym_full"], "pead": p["sym_pead"],
                          "anaddb_max_abs_diff": {r: a["max_abs_voigt_minus_cart"] for r, a in p["anaddb"].items()}}
    m = P["k6"]
    G["G4_dfpt_tensor"] = {"per_run": g4, "pass": None if not m else (
        m["sym_full"]["pass"] and m["sym_pead"]["pass"] and len(m["anaddb"]) == 2
        and all(a["max_abs_voigt_minus_cart"] <= HALF_ULP for a in m["anaddb"].values()))}
    # G5 same density (IPA GS vs main DS1), here on msi (verifier item 8)
    if ipa and m and ipa.get("etot_gs_Ha") is not None:
        dE = ipa["etot_gs_Ha"] - m["etot_DS1_Ha"]
        G["G5_same_density"] = {"E_ipa_gs_Ha": ipa["etot_gs_Ha"], "E_main_DS1_Ha": m["etot_DS1_Ha"], "diff_Ha": dE,
                                "limit_Ha": 1e-8, "pass": abs(dE) <= 1e-8}
    else:
        G["G5_same_density"] = {"pass": None, "status": "pending (needs main and the IPA GS)"}
    # G6 A1 star spread
    sp = ipa.get("starspread") if ipa else None
    G["G6_A1_star_spread"] = ({**sp, "limit_Ha": 1e-10, "pass": sp["max_spread_Ha"] <= 1e-10 and sp["bands"] == 440}
                              if sp else {"pass": None, "status": "pending (starspread_A1.txt from the IPA chain)"})
    # G7 memory
    gate = [json.loads(l[l.index("{"):]) for _, l in queue_log_grep(runs, "dry", r'\{"peak_kB"')] if have["k4"] else []
    memk = sorted(sum((p["memkill"] for p in pts), []))
    # step1.sh deletes a stale INPUT.memkill before a rerun, so also count MEMLIMIT stops in the queue logs
    memk += [f"{j}:{fn}: {ln}" for j in ("dry", "main", "ec48") for fn, ln in queue_log_grep(runs, j, r"> MEMLIMIT_KB \d+: SIGTERM")]
    G["G7_memory"] = {"dry_gate": gate[-1] if gate else None, "memkill_files": memk,
                      "measured_summed_peak_kB_6cubed": None, "pass": bool(gate) and gate[-1]["pass"] and not memk}
    if m:
        t = RF.RP.timing(os.path.join(runs, "main", "dfpt", "step1_k6.abi.time"),
                         os.path.join(runs, "main", "dfpt", "step1_k6.abi.log"))
        G["G7_memory"]["measured_summed_peak_kB_6cubed"] = t["summed_rss_peak_kB"]
        G["G7_memory"]["timing_main"] = t
    # G8 k (4^3 -> 6^3), G9 ecut (42 -> 48 Ha at 4^3)

    def conv_gate(a, b, dlim, elim, label):
        sel = selected(b["d_full_DS7"])
        dch = {c: rel(b["d_full_DS7"][c], a["d_full_DS7"][c]) for c in sel}
        ech = [rel(b["eps_inf_DS4"][i], a["eps_inf_DS4"][i]) for i in range(3)]
        return {"label": label, "selected_components": sel, "d_change_rel": dch, "eps_change_rel_xx_yy_zz": ech,
                "limits": {"d": dlim, "eps": elim},
                "pass": all(abs(x) < dlim for x in dch.values()) and all(abs(x) < elim for x in ech)}
    G["G8_k_convergence"] = (conv_gate(P["k4"], P["k6"], 0.05, 0.005,
                                       "PLAN 6.3 threshold applied to 4^3 -> 6^3; no denser mesh")
                             if P["k4"] and P["k6"] else {"pass": None, "status": "pending"})
    G["G9_ecut"] = (conv_gate(P["k4"], P["k4_ec48"], 0.03, 0.005, "PLAN 6.3: 42 -> 48 Ha at 4^3; a FAIL stops step 1 "
                              "(the ecut check would then need the IPA side too: a new design)")
                    if P["k4"] and P["k4_ec48"] else {"pass": None, "status": "pending"})
    # G10 IPA bands (reported: a FAIL is a pass with the trend stated; lf1 verifier item 5)
    op = ipa["optic"] if ipa else {}
    if all(n in op for n in (440, 330, 220)):
        big = {n: max(abs(op[n]["d_static"][c]) for c in MM2) for n in (440, 330, 220)}
        ch = rel(big[440], big[220])
        G["G10_ipa_bands_reported"] = {"largest_static_abs_d": big, "change_220_to_440": ch,
                                       "change_330_to_440": rel(big[440], big[330]), "limit": 0.05,
                                       "within_limit": abs(ch) < 0.05,
                                       "status": "within 5 %" if abs(ch) < 0.05 else
                                       "outside 5 %: R_LF is reported with this band trend (no stop)"}
    else:
        G["G10_ipa_bands_reported"] = {"status": "pending"}
    # G11 sign
    d_ipa = op[440]["d_static"] if 440 in op else None
    if d_ipa and m:
        sel = selected(m["d_full_DS7"])
        signs = {c: (np.sign(m["d_full_DS7"][c]), np.sign(d_ipa[c])) for c in sel}
        G["G11_sign"] = {"selected_components": sel, "sign_dfpt_ipa": {c: [int(a), int(b)] for c, (a, b) in signs.items()},
                         "pass": all(a == b for a, b in signs.values())}
    else:
        G["G11_sign"] = {"pass": None, "status": "pending"}

    # ------------------------------------------------------------------------------------------- reported items
    if m and d_ipa and G["G11_sign"]["pass"]:
        sel = G["G11_sign"]["selected_components"]
        Rp["R1_R_LF_per_component_Fdd2_frame"] = {c: {"d_DFPT_full": m["d_full_DS7"][c], "d_IPA_static": d_ipa[c],
                                                      "R_LF": m["d_full_DS7"][c] / d_ipa[c],
                                                      "R_LF_PEAD_numerator": m["d_pead_DS8"][c] / d_ipa[c]} for c in sel}
        dD, dI = tensor(m["_full"]), full_tensor_from_optic(d_ipa)
        tD, tI = rotate(R, dD), rotate(R, dI)
        pD, pI = OT.powder(dD)[0], OT.powder(dI)[0]
        Rp["R2_tetragonal_and_KP"] = {"d36_DFPT": float(tD[2, 0, 1]), "d36_IPA": float(tI[2, 0, 1]),
                                      "R_LF_d36": float(tD[2, 0, 1] / tI[2, 0, 1]),
                                      "d14_DFPT": float(tD[0, 1, 2]), "d14_IPA": float(tI[0, 1, 2]),
                                      "R_LF_d14": float(tD[0, 1, 2] / tI[0, 1, 2]),
                                      "dpar2_DFPT": pD, "dpar2_IPA": pI, "R_LF_KP": float((pD / pI) ** 0.5),
                                      "R": R.tolist()}
    elif G["G11_sign"]["pass"] is False:
        Rp["R1_R2"] = "NOT WRITTEN: sign flip (G11); convention check against the AlP normalisation first"
    if d_ipa:
        Rp["R3_IPA_Kleinman_static"] = {str(n): {"d15/d31 = d113/d311": op[n]["d_static"]["113"] / op[n]["d_static"]["311"],
                                                 "d24/d32 = d223/d322": op[n]["d_static"]["223"] / op[n]["d_static"]["322"]}
                                        for n in op}
        allowed = max(abs(d_ipa[c]) for c in MM2)
        forb = {c: d_ipa[c] for c in ALL18 if c not in ("113", "223", "311", "322", "333", "131", "232")}
        Rp["R3b_IPA_forbidden_nbs440_max_rel"] = max(abs(v) for v in forb.values()) / allowed
        Rp["IPA_row_energies_eV"] = op[440]["row_energies_eV"]
    r4 = {}
    for k in ("k3", "k4", "k6"):
        if P[k]:
            r4[k] = {"full": P[k]["d_full_DS7"], "pead": P[k]["d_pead_DS8"],
                     "full_minus_pead_rel": {c: rel(P[k]["d_full_DS7"][c], P[k]["d_pead_DS8"][c]) for c in MM2
                                             if abs(P[k]["d_pead_DS8"][c]) > 0}}
    Rp["R4_full_minus_PEAD_and_k_trend"] = r4
    pbe = case["sciss0"]["dfpt"]["eps_cart"]
    if m:
        Rp["R5_LDA_eps_inf_and_gap"] = {"eps_LDA_DS4": m["eps_inf_DS4"], "eps_PBE_sciss0": [pbe["xx"], pbe["yy"], pbe["zz"]],
                                        "LDA_minus_PBE_rel": [rel(m["eps_inf_DS4"][i], [pbe["xx"], pbe["yy"], pbe["zz"]][i])
                                                              for i in range(3)],
                                        "gap_LDA_eV": ipa.get("gap_LDA_eV") if ipa else "pending",
                                        "gap_PBE_ABINIT_kopt_eV": sc["gap_abinit_kopt_eV"]}
    r1pbe = {c: (case["sciss0"]["ipa"]["eps_cart"][c] - 1) / (case["sciss0"]["dfpt"]["eps_cart"][c] - 1) for c in ("xx", "yy", "zz")}
    r1hse = {c: (case["hse"]["ipa"]["eps_cart"][c] - 1) / (case["hse"]["dfpt"]["eps_cart"][c] - 1) for c in ("xx", "yy", "zz")}
    if m and d_ipa and op[440]["eps_w1_xx_yy_zz"]:
        e_i = op[440]["eps_w1_xx_yy_zz"]
        r1lda = {c: (e_i[i] - 1) / (m["eps_inf_DS4"][i] - 1) for i, c in enumerate(("xx", "yy", "zz"))}
        Rp["R6_R1_LDA_vs_PBE"] = {"R1_LDA": r1lda, "R1_PBE_sciss0": r1pbe,
                                  "diff_rel": {c: rel(r1lda[c], r1pbe[c]) for c in r1lda},
                                  "over_3pct": [c for c in r1lda if abs(rel(r1lda[c], r1pbe[c])) > 0.03]}
    Rp["gap_dependence_evidence_linear"] = {
        "statement": "The nonlinear (third-order) DFPT term carries no scissor in ABINIT (no 'sciss' in m_nonlinear, "
                     "m_dfptnl_loop, m_pead_nl_loop, m_dfptnl_pert; DESIGN.md 1), so R_LF is measured at the LDA gap on "
                     "both sides and its gap dependence is not tested by step 1. The available evidence is linear: R1 = "
                     "(eps_IPA(w1) - 1)/(eps_DFPT - 1) of KDP_a (PBE) at the NC HSE scissor against scissor 0.",
        "R1_PBE_sciss0": r1pbe, "R1_PBE_hse": r1hse, "change_rel": {c: rel(r1hse[c], r1pbe[c]) for c in r1hse},
        "scissor_hse_Ha": case["hse"]["scissor_Ha"], "source": "results/stage5/KDP_a_Fdd2/s5_nc/eps_inf_lf_vs_ipa.json"}
    tr = J("validation/lf_chi2_pilot/source/nlodb_KDP_entries.json")
    e = [x for x in tr["entries"] if x["MP_id"] == "mp-23959"][0]
    Rp["R7_Trinquet_mp-23959_context"] = {"dte_pm_per_V": e["dte_output"]["dte"], "eps_inf": e["dte_output"]["eps_inf"],
                                          "note": "LDA v0.3, 44 Ha, MP cell; geometry, psp and a/b labels differ"}

    gates = {k: v.get("pass") for k, v in G.items() if k != "G10_ipa_bands_reported"}
    if any(v is False for v in gates.values()):
        verdict = "FAIL: " + ", ".join(k for k, v in gates.items() if v is False)
    elif any(v is None for v in gates.values()):
        verdict = "INCOMPLETE: pending " + ", ".join(k for k, v in gates.items() if v is None)
    else:
        verdict = "PASS (G1-G9, G11; G10 reported)"
    for p in pts:
        p.pop("_full", None)
        p.pop("_pead", None)
    doc = {"what": "PLAN.md 6.5 LF chi(2) pilot, step 1, KDP_a part: R_LF = d_DFPT / d_IPA,static (LDA both sides, no "
                   "scissor, KDP_a PBE+D3 geometry, LDA v0.4, ecut 42 Ha, k 6x6x6, ngfft 96)",
           "frame": "Fdd2 calculation frame x || a_o, y || b_o, z || c (R2: tetragonal frame by R, theta = -45 deg)",
           "verdict": verdict, "gates": G, "reported": Rp, "dfpt_points": P, "ipa": ipa,
           "refs_md5": got, "script_md5": md5(os.path.abspath(__file__))}
    with open(out, "w") as f:
        json.dump(doc, f, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    print(json.dumps({"verdict": verdict, "gates": gates,
                      "R_LF": {c: v["R_LF"] for c, v in Rp.get("R1_R_LF_per_component_Fdd2_frame", {}).items()},
                      "R_LF_KP": Rp.get("R2_tetragonal_and_KP", {}).get("R_LF_KP")}, indent=1, default=str))


# ------------------------------------------------------------------------------------------------ parser self-test
def selftest_parsers(step0_full, t2run, repo):
    _, A, RF, _ = refs(repo)
    res0 = json.load(open(os.path.join(repo, "validation/lf_chi2_pilot/RESULT_step0_full.json")))
    abo = os.path.join(step0_full, "dfpt", "step0_full.abo")
    full, pead = A.cart_d_blocks(abo)
    eps = A.eps_block(abo)
    ref = res0["analyse_step0_on_full"]
    ok = {"d36 full (DS7) = RESULT_step0_full": full[(3, 1, 2)] == ref["abinit_d"]["full_DFPT_DS7"]["d36_zxy"],
          "d36 PEAD (DS8) = RESULT_step0_full": pead[(3, 1, 2)] == ref["abinit_d"]["PEAD_DS8"]["d36_zxy"],
          "eps xx/zz = RESULT_step0_full": [eps[0][0], eps[2][2]] == [ref["eps_inf"]["xx"], ref["eps_inf"]["zz"]],
          "anaddb Voigt vs Cartesian <= 5e-7 (full)": voigt_vs_cart(
              A.voigt(os.path.join(step0_full, "ddb", "anaddb_step0_full_full.abo")), full) <= HALF_ULP,
          "perm symmetry 1e-4 (full)": sym_check(full)["perm_spread_rel"] <= SYM_TOL,
          "DS1 last ETOT parsed": last_etot(datasets(open(abo).read())[1]) is not None,
          "converged_lines completed": RF.converged_lines(abo)["completed"]}
    f = abo_facts(abo)
    ok["abo facts: #122, nsym 8, pspxc -1012, nelect 80"] = (f["space_group_numbers"] == [122] and f["nsym"] == [8]
                                                            and f["pspcod_pspxc"] == [("8", "-1012")] and f["nelect"] == [80.0])
    st, rows = optic_static(t2run, "optic_A1", ALL18)
    ok["optic_A1: 18 ChiTotRe parsed, rows 0.008163/0.016327 eV"] = (st is not None and len(st) == 18
                                                                     and abs(rows[0] - 0.008163) < 2e-6
                                                                     and abs(rows[1] - 0.016327) < 2e-6)
    e = optic_eps_w1(t2run, "optic_A1")
    ok["optic_A1: Re eps(w1) xx/yy/zz parsed"] = e is not None and all(1.5 < x < 4 for x in e)
    g = abo_facts(os.path.join(t2run, "gs.abo"))
    ok["T2 gs.abo: space group 43, nsym 4"] = g["space_group_numbers"] == [43] and g["nsym"] == [4]
    for k, v in ok.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    print("example static d (T2 optic_A1, PBE + HSE scissor; format check only):",
          {c: round(st[c], 6) for c in MM2} if st else None, "eps(w1):", e)
    print(f"SELFTEST_PARSERS {'PASS' if all(ok.values()) else 'FAIL'} ({sum(ok.values())}/{len(ok)})")
    return all(ok.values())


def main():
    a = sys.argv[1:]
    repo = os.path.abspath(os.path.join(HERE, "..", ".."))
    if "--repo" in a:
        i = a.index("--repo")
        repo = os.path.abspath(a[i + 1])
        a = a[:i] + a[i + 2:]
    if a[:1] == ["--list-refs"]:
        print("\n".join(list(REFS) + ["validation/lf_chi2_pilot/analyse_step1.py",
                                     "validation/lf_chi2_pilot/RESULT_step0_full.json"]))
    elif a[:1] == ["--selftest-parsers"] and len(a) == 3:
        sys.exit(0 if selftest_parsers(a[1], a[2], repo) else 1)
    elif len(a) == 2:
        analyse(a[0], a[1], repo)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
