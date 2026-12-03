#!/usr/bin/env python3
"""verify_protocol.py -- independent verifier of S2 track 'protocol' (3 Dec 2026).

Stdlib only, read-only on everything outside this folder. Recomputes / re-reads every candidate value from the primary
sources with its own parsing (not the builder's code), checks md5 of every cited file, the row format, the key
uniqueness, the L-number claims in the notes, and writes verify_result.json here.
usage: python3 -I verify_protocol.py
"""
import csv, glob, hashlib, io, json, math, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
TRACK = os.path.join(REPO, "analysis/s2_20261203/protocol")
ARCH = "/root/sulfa-nlo-archive"
HA_EV = 27.211386245988
BOHR = 0.529177210903
RES = []


def chk(name, ok, detail=""):
    RES.append(dict(check=name, ok=bool(ok), detail=str(detail)))
    if not ok:
        print("FAIL", name, detail)


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def R(p):
    return p if p.startswith("/") else os.path.join(REPO, p)


def txt(p):
    return open(R(p), encoding="utf-8", errors="replace").read()


# ---------------------------------------------------------------- summary.csv
sraw = open(os.path.join(REPO, "results/summary.csv"), "rb").read()
slines = sraw.splitlines(keepends=True)
chk("summary.csv has 1333 physical lines", len(slines) == 1333, len(slines))
chk("summary.csv first 1333 lines md5 42d4c4f7", hashlib.md5(b"".join(slines[:1333])).hexdigest().startswith("42d4c4f7"))
srows = list(csv.reader(io.StringIO(sraw.decode("utf-8"), newline="")))
header = srows[0]
S = {i + 1: r for i, r in enumerate(srows)}  # physical line == csv record here (checked below)
chk("summary.csv: one csv record per physical line", len(srows) == 1333, len(srows))
skeys = {(r[0], r[1]) for r in srows[1:]}

# ---------------------------------------------------------------- candidate rows: format
craw = open(os.path.join(TRACK, "candidate_rows.csv"), "rb").read()
chk("candidates ASCII", all(b < 128 for b in craw))
cl = craw.split(b"\r\n")
chk("candidates CRLF everywhere (no bare LF)", craw.count(b"\n") == craw.count(b"\r\n") and craw.endswith(b"\r\n"))
crows = list(csv.reader(io.StringIO(craw.decode("ascii"), newline="")))
chk("candidates header == summary.csv line 1", crows[0] == header)
rows = crows[1:]
chk("58 candidate rows", len(rows) == 58, len(rows))
for r in rows:
    if len(r) != 9 or any(x == "" for x in r) or r[6] != "2026-12-03" or r[7] != "PENDING_COMMIT":
        chk("row complete/date/commit " + r[1], False, r[:4])
keys = [(r[0], r[1]) for r in rows]
chk("candidate keys unique", len(set(keys)) == len(keys))
chk("no candidate key in summary.csv", not (set(keys) & skeys), set(keys) & skeys)
others = sorted(set(glob.glob(os.path.join(REPO, "analysis/**/candidate_rows.csv"), recursive=True) +
                    glob.glob(os.path.join(REPO, "paper/**/candidate_rows.csv"), recursive=True)))
for o in others:
    if os.path.samefile(o, os.path.join(TRACK, "candidate_rows.csv")):
        continue
    ok = {(r[0], r[1]) for r in list(csv.reader(open(o, newline="", encoding="utf-8", errors="replace")))[1:] if len(r) > 1}
    chk("no key collision with " + os.path.relpath(o, REPO), not (set(keys) & ok), set(keys) & ok)
V = {(r[0], r[1]): r for r in rows}

# ---------------------------------------------------------------- md5 of every cited file
pat = re.compile(r"((?:/root/sulfa-nlo-archive/|[A-Za-z0-9_.-]+/)[A-Za-z0-9_./+-]*[A-Za-z0-9_+-]) \(md5 ([0-9a-f]{8})")
seen = {}
for r in rows:
    for fld in (r[5], r[8]):
        for p, m in pat.findall(fld):
            seen.setdefault((p, m), 0)
            seen[(p, m)] += 1
bad = []
for (p, m) in seen:
    q = R(p)
    if not os.path.isfile(q):
        bad.append((p, m, "missing"))
    elif not md5(q).startswith(m):
        bad.append((p, m, md5(q)[:8]))
chk("md5 prefixes of %d cited (path, md5) pairs" % len(seen), not bad, bad)
pins = json.load(open(os.path.join(TRACK, "pins.json")))
pins_items = pins.items() if isinstance(pins, dict) else [(x["path"], x["md5"]) for x in pins]
pbad = []
npin = 0
for p, m in pins_items:
    if isinstance(m, dict):
        m = m.get("md5")
    npin += 1
    q = R(p)
    if not os.path.isfile(q) or md5(q) != m:
        pbad.append(p)
chk("pins.json: %d files, full md5 equal" % npin, not pbad, pbad[:5])

# ---------------------------------------------------------------- Z per crystal
ec = {}
with open(os.path.join(REPO, "structures/expected_cells.csv"), newline="") as f:
    for line in csv.reader(f):
        ec[line[0]] = line


def cif_field(t, key):
    m = re.search(r"^" + re.escape(key) + r"\s+(.+)$", t, re.M)
    return m.group(1).strip().strip("'\"") if m else None


def num(s):
    return float(re.sub(r"\(.*\)", "", s))


def cif_vol_A3(t):
    a, b, c = (num(cif_field(t, "_cell_length_" + x)) for x in "abc")
    al, be, ga = (math.radians(num(cif_field(t, "_cell_angle_" + x))) for x in ("alpha", "beta", "gamma"))
    return a * b * c * math.sqrt(1 - math.cos(al) ** 2 - math.cos(be) ** 2 - math.cos(ga) ** 2
                                 + 2 * math.cos(al) * math.cos(be) * math.cos(ga))


def formula(s):
    d = {}
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", s.replace(" ", "")):
        d[el] = d.get(el, 0) + (int(n) if n else 1)
    return d


def final_atoms(p):
    L = open(p).read().splitlines()
    i = max(k for k, x in enumerate(L) if x.startswith("Begin final coordinates"))
    j = next(k for k in range(i, len(L)) if L[k].startswith("ATOMIC_POSITIONS"))
    cnt = {}
    for x in L[j + 1:]:
        if not x.strip() or x.startswith("End final"):
            break
        el = re.match(r"([A-Z][a-z]?)", x.split()[0]).group(1)
        cnt[el] = cnt.get(el, 0) + 1
    vol = float(re.search(r"unit-cell volume\s*=\s*([\d.]+)", open(p).read()).group(1))
    return cnt, vol


COD = {"SA_Cl": "2226098", "SA_SO4": "2237608", "SA_NO3": "1577091", "SA_H2PO4": "2239894", "SA_ClO4": "2238404",
       "KDP_a_Fdd2": "1008193", "KDP_b_ice": "9010000", "KDP_c_midH": "9010000"}
for s, cod in COD.items():
    t = open(os.path.join(REPO, "structures/raw/%s.cif" % cod)).read()
    zc = int(cif_field(t, "_cell_formula_units_Z"))
    fu = formula(cif_field(t, "_chemical_formula_sum"))
    eid = "KDP" if s.startswith("KDP") else s
    ze = int(ec[eid][9])
    if s == "KDP_a_Fdd2":
        to = open(os.path.join(REPO, "structures/ordered/KDP_a_Fdd2.cif")).read()
        ze_used = int(cif_field(to, "_cell_formula_units_Z"))
        chk("Z KDP_a: expected_cells row KDP is the I-42d cell (Z 4) and 1008193 is listed", ze == 4 and "1008193" in ec["KDP"][12])
    else:
        ze_used = ze
    cnt, vol = final_atoms(os.path.join(REPO, "results/stage1/%s/relax_fixedcell.out" % s))
    vc = cif_vol_A3(t) / BOHR ** 3
    ratio = vc / vol
    nr = round(ratio)
    ok_ratio = abs(ratio - nr) < 2e-4
    ok_counts = all(cnt.get(e, 0) * nr == zc * n for e, n in fu.items()) and set(cnt) == set(fu)
    val = V[(s, "Z_formula_units_per_conventional_cell")][2]
    chk("Z %s: row %s == CIF %d == expected/ordered %d; relaxed cell %d atoms, vol ratio %.6f, counts x%d == Z x FU"
        % (s, val, zc, ze_used, sum(cnt.values()), ratio, nr),
        val == str(zc) == str(ze_used) and ok_ratio and ok_counts, (cnt, fu, ratio))
    natoms = int(ec[eid][11])
    chk("Z %s: atoms_per_cell %d == Z x atoms per FU" % (s, natoms),
        s == "KDP_a_Fdd2" or natoms == zc * sum(fu.values()))

# ---------------------------------------------------------------- geometry check criteria (HANDOVER Stage 1 + scripts)
ho = txt("HANDOVER.md")
m = re.search(r"\*\*Accept\*\* if `compare_to_xrd.py` gives: heavy-atom RMSD < ([\d.]+) Å, every H-bond D···A within ([\d.]+) Å", ho)
chk("HANDOVER Stage 1: RMSD < 0.10 A, D...A within 0.05 A", m and m.group(1) == V[("all", "protocol_geometry_check_heavy_atom_RMSD_limit")][2]
    and m.group(2) == V[("all", "protocol_geometry_check_hbond_DA_tolerance")][2], m and m.groups())
cx = txt("scripts/compare_to_xrd.py")
m = re.search(r"if dHA < ([\d.]+) and ang > ([\d.]+):", cx)
chk("compare_to_xrd hbonds(): dHA < 2.6 and ang > 120", m and m.group(1) == V[("all", "protocol_geometry_check_hbond_set_HA_max")][2]
    and m.group(2) == V[("all", "protocol_geometry_check_hbond_set_angle_min")][2], m and m.groups())
s1 = txt("scripts/stage1_summary_rows.py")
chk("stage1_summary_rows counts |dDA| <= 0.05 over bonds in both structures",
    "<= 0.05 + 1e-9" in s1 and 'h.get("DA_ref") is not None and h.get("DA_model") is not None' in s1)
# claims in notes 9/10 against summary rows
rm = {i: S[i][2] for i in (79, 82, 85, 88, 91, 94, 97, 100, 103, 106, 109)}
over = sorted(S[i][0] + " " + S[i][1].split("_")[-1] for i in rm if float(rm[i]) >= 0.10)
chk("RMSD >= 0.10 only SA_Cl, SA_ClO4, SA_SO4 (PBE+D3(BJ))", over == sorted(["SA_ClO4 PBE+D3(BJ)", "SA_Cl PBE+D3(BJ)", "SA_SO4 PBE+D3(BJ)"]), over)
full = [S[i][0] for i in (80, 83, 86, 89, 92, 95, 98, 101, 104, 107, 110)
        if "PBE+D3" in S[i][1] and S[i][0].startswith("SA_") and S[i][2].split("/")[0] == S[i][2].split("/")[1]]
chk("only SA_H2PO4 has every D...A within 0.05 A among PBE+D3(BJ) salts", full == ["SA_H2PO4"], full)

# ---------------------------------------------------------------- descriptors D-9 and match tolerance
sd = txt("analysis/s2_20261202/descriptors/struct_descriptors_s2.py")
m = re.search(r"^HB_ANGLE = ([\d.]+)\s*\nHB_DA_MAX, HB_HA_MAX = ([\d.]+), ([\d.]+)", sd, re.M)
chk("D-9 constants 3.2 / 2.5 / 120", m and float(m.group(2)) == float(V[("all", "protocol_hbond_criterion_DA_max")][2])
    and float(m.group(3)) == float(V[("all", "protocol_hbond_criterion_HA_max")][2])
    and float(m.group(1)) == float(V[("all", "protocol_hbond_criterion_angle_min")][2]), m and m.groups())
chk("D-9 inclusive (theta < HB_ANGLE skipped; dha <= / dDA <=)", "if theta < HB_ANGLE:" in sd and "dha <= HB_HA_MAX and dDA <= HB_DA_MAX" in sd)
mp = sd[sd.index("def match_published"):]
mp = mp[:mp.index("\ndef ")] if "\ndef " in mp else mp[:4000]
m = re.search(r'u\["A"\] == p\["A"\] and\s+np\.linalg\.norm\(\(np\.array\(u\["A_target_frac"\]\) - fA\) @ raw\["lat"\]\) < ([\d.]+)\]', mp)
chk("match_published tolerance < 0.8 A", m and m.group(1) == V[("all", "protocol_hbond_published_match_acceptor_tolerance")][2], m and m.groups())
sdj = json.load(open(R("analysis/s2_20261202/descriptors/out/struct_descriptors_s2.json")))
chk("descriptor json criteria.strict string", sdj["criteria"]["strict"] == "D...A <= 3.2 A, H...A <= 2.5 A, angle D-H...A >= 120.0 deg")
dfl = txt("reports/s2_20261202/S2_DEFAULTS.md")
chk("S2_DEFAULTS D-9 string", "H bonds: D···A ≤ 3.2 Å, H···A ≤ 2.5 Å, ∠D–H···A ≥ 120°, Cl⁻ the only Cl acceptor" in dfl)

# ---------------------------------------------------------------- PDOS windows
pf = txt("analysis/s2_20261202/pdos/pdos_fragments.py")
m = re.search(r"^WINDOWS = \[([\d., ]+)\]", pf, re.M)
w = [x.strip() for x in m.group(1).split(",")]
pj = json.load(open(R("analysis/s2_20261202/pdos/out/pdos_fragments.json")))
chk("PDOS windows 0.2/0.5/1.0 (script and json)",
    w == [V[("all", "protocol_pdos_window_W1_narrow")][2], V[("all", "protocol_pdos_window_W2_primary")][2],
          V[("all", "protocol_pdos_window_W3_wide")][2]] and pj["windows_eV"] == [0.2, 0.5, 1.0], (w, pj["windows_eV"]))
chk("S2_DEFAULTS D-12 primary 0.5 eV", "0.5 eV" in dfl and "0.2 and 1.0 eV" in dfl)

# ---------------------------------------------------------------- scissor step from the archived run inputs
sc = txt("scripts/scissor.py")
chk("scissor.py D03_EV 0.3, NC_RULE_EV 0.0005",
    re.search(r"^D03_EV = 0\.3\b", sc, re.M) and re.search(r"^NC_RULE_EV = 0\.0005\b", sc, re.M))
pl16 = txt("reports/PLAN_2026-11-16_decisions.md")
chk("PLAN 16 Nov s1 rule |delta_NC| < 0.0005 eV", "**Rule: |δ_NC| < 0.0005 eV counts as 0.**" in pl16)
chk("HANDOVER sensitivity 'scissor ±0.3 eV'", "scissor ±0.3 eV" in ho)
SC_DIRS = {
    "KDP_a_Fdd2": ARCH + "/piserver/ar1083/KDP_a_Fdd2/production_ar1083",
    "KDP_b_ice": ARCH + "/piserver/ar1083/KDP_b_ice/production_ar1083",
    "KDP_c_midH": ARCH + "/piserver/ar1083/KDP_c_midH/production_ar1083",
    "SA_NO3": ARCH + "/skdt/s1/ar1083/SA_NO3/production_ar1083",
    "SA_H2PO4": ARCH + "/msi/ar1083/SA_H2PO4/production_ar1083",
    "SA_ClO4": ARCH + "/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs",
    "SA_Cl": ARCH + "/msi/v4_reruns/SA_Cl/run",
    "SA_SO4": ARCH + "/msi/v4_reruns/SA_SO4/run",
}


def sc_of(p):
    return float(re.search(r"scissor\s*=\s*([0-9.Ee+-]+)", open(p).read()).group(1))


n_in = 0
steps = []
for s, d in SC_DIRS.items():
    files = sorted(glob.glob(d + "/**/optic_hse*.in", recursive=True))
    files = [f for f in files if s == "SA_ClO4" or re.match(r"^optic_hse(_plus300meV|_minus300meV)?(_(lin|shg)\d+)?\.in$", os.path.basename(f))]
    if s == "SA_ClO4":
        files = [f for f in files if "nbs2024" in os.path.basename(f) and "/optic_hse" in f
                 and re.search(r"/optic_hse(_plus300meV|_minus300meV)?_nbs2024/", f)]
    base = [f for f in files if "300meV" not in f]
    plus = [f for f in files if "plus300meV" in f]
    minus = [f for f in files if "minus300meV" in f]
    n_in += len(base) + len(plus) + len(minus)
    sb = {sc_of(f) for f in base}
    sp = {sc_of(f) for f in plus}
    sm = {sc_of(f) for f in minus}
    js = json.load(open(R("results/stage2/%s/scissor_nc.json" % s)))
    ok = (len(sb) == len(sp) == len(sm) == 1 and len(plus) == len(minus) == len(base) and len(base) > 0)
    if ok:
        b, p, m_ = sb.pop(), sp.pop(), sm.pop()
        dp, dm = (p - b) * HA_EV, (b - m_) * HA_EV
        steps += [dp, dm]
        ok = (abs(dp - 0.3) < 1.0e-5 and abs(dm - 0.3) < 1.0e-5 and b == js["scissor_Ha"]
              and p == js["scissor_plus300meV_Ha"] and m_ == js["scissor_minus300meV_Ha"])
    chk("scissor step %s: %d/%d/%d inputs, (s+ - s) Ha and (s - s-) Ha = 0.3 eV within 1e-5 eV, = scissor_nc.json"
        % (s, len(base), len(plus), len(minus)), ok)
chk("69 scissor inputs in total", n_in == 69, n_in)
chk("scissor step row 0.3 eV", V[("all", "protocol_scissor_sensitivity_step")][2] == "0.3" and max(abs(x - 0.3) for x in steps) < 1e-5,
    max(abs(x - 0.3) for x in steps))
chk("delta_NC threshold row 0.0005 eV", V[("all", "protocol_scissor_delta_NC_zero_threshold")][2] == "0.0005")

# ---------------------------------------------------------------- delta_NC raw
for s in ["KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH", "SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4"]:
    js = json.load(open(R("results/stage2/%s/scissor_nc.json" % s)))
    raw = js["delta_nc_raw_eV"]
    rec = js["gap_qe_kopt_eV"] - js["gap_abinit_kopt_eV"]
    row = V[(s, "delta_NC_raw")]
    lot = row[4]
    kset = js["delta_nc_kset"]["kset"]
    nk = len(js["delta_nc_kset"]["abinit_k_reduced"])
    chk("delta_NC_raw %s: row %s == json %r == gap_qe - gap_abinit (%.6f); |.| < 0.0005; delta_nc_eV 0; LOT k set '%s', %d k"
        % (s, row[2], raw, rec, kset, nk),
        float(row[2]) == raw and abs(rec - raw) < 5e-7 and abs(raw) < 0.0005 and js["delta_nc_eV"] == 0.0
        and ("'%s', %d k" % (kset, nk)) in lot and row[3] == "eV")

# ---------------------------------------------------------------- HSE screening parameter (QE 7.5 source, refetched)
qd = os.path.join(HERE, "qe_fetch")
QE_MD5 = {"INPUT_PW.def": "88e1b2b24ee035dd7e0ead38fce032a5", "dft_setting_routines.f90": "695456c56f4b9971b8de0e3703850c0e",
          "qe_dft_list.f90": "46dac1713dcdc688703283ba5ae45c7b", "input_parameters.f90": "045430f94aac0c171aecfac6bbe54472",
          "input.f90": "a0b0448122c61349bfdbe2e1b830c202", "qe_version.h": "0b5a02323aa546eb018da1c777a9a25d"}
for f, m_ in QE_MD5.items():
    chk("QE 7.5 %s refetched == track copy (md5)" % f,
        md5(os.path.join(qd, f)) == m_ == md5(os.path.join(TRACK, "sources/qe-7.5", f)))
ipw = open(os.path.join(qd, "INPUT_PW.def")).read()
dsr = open(os.path.join(qd, "dft_setting_routines.f90")).read()
chk("INPUT_PW.def screening_parameter default {0.106}", re.search(r"var screening_parameter -type REAL \{\s*default \{0\.106\}", ipw))
chk("dft_setting_routines: HSE (igcx 12) -> 0.106", re.search(r"! HSE\s*\n\s*IF \( igcx ==12 .*\n.*exx_fraction = 0\.25_DP\s*\n\s*screening_parameter = 0\.106_DP", dsr))
chk("input_parameters sentinel -1.0; input.f90 sets only if >= 0",
    "screening_parameter = -1.0_DP" in open(os.path.join(qd, "input_parameters.f90")).read()
    and "IF (screening_parameter >= 0.0_DP) &" in open(os.path.join(qd, "input.f90")).read())
hin = sorted(glob.glob(os.path.join(REPO, "validation/hse_nc_crosscheck/*/hse_nc_e90*.in")))
bad = [h for h in hin if "screening" in open(h).read().lower() or "input_dft = 'hse'" not in open(h).read()]
chk("%d hse_nc_e90*.in: input_dft 'hse', no screening keyword" % len(hin), not bad and len(hin) == 12, bad)
houts = ["KDP_a_Fdd2/hse_nc_e90.out", "KDP_b_ice/hse_nc_e90.out", "KDP_c_midH/hse_nc_e90.out", "SA_NO3/hse_nc_e90.out",
         "SA_H2PO4/hse_nc_e90.out", "SA_ClO4/hse_nc_e90.out", "SA_Cl/hse_nc_e90.seg0-3.out", "SA_SO4/hse_nc_e90.seg0-5.out"]
bad = []
for h in houts:
    t = open(os.path.join(REPO, "validation/hse_nc_crosscheck", h)).read()
    if ("Screening parameter changed" in t or "Program PWSCF v.7.5" not in t
            or not re.search(r"Exchange-correlation= HSE\s*\n\s*\(\s*1\s+4\s+12\s+4\s+0\s+0\s+0\)", t)
            or "EXX-fraction              =        0.25" not in t):
        bad.append(h)
chk("8 HSE outputs: v7.5, HSE (1 4 12 4 0 0 0), EXX-fraction 0.25, no 'Screening parameter changed'", not bad, bad)
row = V[("all", "input_qe_hse_nc_screening_parameter")]
chk("screening row 0.106 bohr^-1", row[2] == "0.106" and row[3] == "bohr^-1")

# ---------------------------------------------------------------- band rules
chk("HANDOVER Stage 3: Re eps change < 1 %", "Re ε at\n  1064/532 nm change by < 10 % / < 1 %" in ho or
    re.search(r"Re ε at\s+1064/532 nm change by < 10 % / < 1 %", ho))
r27 = txt("reports/decisions/2026-11-27_rulings_SA_ClO4_phonons_SA_Cl_bands.md")
chk("ruling question 2 option A uses the brief's rule (~1.3x, Re eps < 1 %)", "~1.3× more bands changes Re ε < 1 %" in r27 and "**A (recommended):** use the brief's rule" in r27)
pr = txt("PROGRESS.md")
chk("PROGRESS 29 Nov 06:44 '1A + 2A'", "| 2026-11-29 06:44 IST |" in pr and "rulings 1A + 2A" in pr)
chk("linear rule row 1 %", V[("all", "protocol_band_rule_linear_Re_eps_limit")][2:4] == ["1", "%"])
lin = {783: "SA_Cl", 785: "SA_SO4", 790: "SA_NO3", 792: "SA_H2PO4", 794: "SA_ClO4"}
mx = max(float(x) for i in lin for x in S[i][2].split("/"))
chk("linear rows L783/785/790/792/794 all < 1 %% (max %.3f) and 'relative to the smaller' in L783/L785" % mx,
    mx < 1 and "relative to the smaller band count" in S[783][8] and "relative to the smaller band count" in S[785][8])
chk("L790/L792/L794 divide by the smaller count too", all(re.search(r"\| / Re eps_ii\((693|759|1518)\)", S[i][8]) for i in (790, 792, 794)))
plan = txt("PLAN.md")
chk("PLAN 6.3: max |d| at 1064 nm changes < 5 % over the last doubling", "Accept when max |d| at 1064 nm changes < 5 % over the last doubling" in plan)
chk("PLAN 16 Nov s7.2 (a) max|d| < 5 %", "accept on max|d| < 5 % over the last doubling" in pl16)
chk("SHG rule row 5 %", V[("all", "protocol_band_rule_SHG_max_abs_d_limit")][2:4] == ["5", "%"])
for i, exp in ((191, "SA_NO3"), (196, "SA_H2PO4"), (322, "SA_ClO4"), (613, "SA_NO3"), (683, "SA_NO3")):
    chk("L%d system %s, value %s" % (i, exp, S[i][2]), S[i][0] == exp)
chk("SHG verdicts: L191 2.41, L196 4.05 < 5; L322 19.15 > 5; L613 5.19 > 5; L683 0.56 < 5",
    [abs(float(S[i][2])) for i in (191, 196, 322, 613, 683)] == [2.41, 4.05, 19.15, 5.19, 0.56],
    [S[i][2] for i in (191, 196, 322, 613, 683)])

# ---------------------------------------------------------------- (R+AR)/2 static check, wfk and build limits, LF
rc = txt("validation/optic1083/RERUN_CHECKS.md")
chk("RERUN_CHECKS static limit 0.4 %", "max over the computed components of |(R+AR) − 2R| / max|2R|. Limit 0.4 %." in rc)
cr = txt("validation/optic1083/reruns/check_rerun.py")
chk("check_rerun.py limit=0.004", "limit=0.004" in cr and "<= 0.004" in cr)
chk("PLAN 16 Nov s3 'Every later rerun' 0.4 %", "**Every later rerun:** the static R+AR − 2R check (within 0.4 % of the largest 2R)" in pl16)
chk("RAR row 0.4 %", V[("all", "protocol_optic_RAR_static_check_limit")][2:4] == ["0.4", "%"])
wr = txt("validation/optic_wfk_route/RESULT.md")
m = re.search(r"The limits: linear spectra max\|Δ\| ≤ (\S+) × max\|y\|; SHG spectra \(total, inter, intra\) ≤ (\S+) × max\|y\|; n and Δn at\s+"
              r"532/1064/1550 nm and static, \|Δ\| < (\S+); d_ij at 1064 and 1550 nm and ω→0, relative difference < (\S+); powder ⟨d²⟩\s+"
              r"relative difference < (\S+); eigenvalues up to nband_sum ≤ (\S+) Ha", wr)
got = list(m.groups()) if m else None
want = [V[("all", "protocol_wfk_route_check_%s_limit" % k)][2] for k in
        ("linear_spectra", "SHG_spectra", "n_Delta_n_abs", "d_ij_rel", "powder_d2_rel", "eigenvalue")]
chk("wfk route limits (RESULT.md) == rows", got == want, (got, want))
ef = txt("reference/plan_research_2026-11-14/efficiencies.md")
chk("efficiencies.md carries the same six limits", all(x in ef for x in ("1e-6", "1e-5", "1e-4", "1e-10")))
chk("wfk claims: A1 5.4e-9 Ha, Si 3.6e-6, A1/A4 9.46e-11 Ha, SHG 7.07e-6", all(x in wr for x in ("5.4e-9 Ha", "3.6e-6", "9.46e-11 Ha", "7.07e-6 / 1e-5")))
m = re.search(r"\| linopt and ChiTotRe/Im within (\S+) of each file's maximum; energy within (\S+) eV; optic_analysis d \(static, 1550, 1064 nm\) within (\S+) relative;", pl16)
m2 = re.search(r"\| Re χ within ([\d.]+) % at static, 1550 and 1064 nm per component;", pl16)
got = (list(m.groups()) + [m2.group(1)]) if (m and m2) else None
want = [V[("all", "protocol_build_check_%s_limit" % k)][2] for k in ("spectra_rel", "energy_column", "d_rel", "RAR_Re_chi_rel")]
chk("build limits (PLAN 16 Nov s3 table) == rows", got == want, (got, want))
r1083 = txt("validation/optic1083/RESULT.md")
chk("x86 build: KDP_a d31 -0.59 % and linopt 1e-5 eV accepted as build-neutral",
    "−0.59 %" in r1083 and "linopt up to 1e-5 eV" in r1083 and "accepted as build-neutral" in r1083)
chk("ARM64 verdict PASS", "## Verdict: PASS" in txt("validation/optic1083/RESULT_piserver_arm64.md"))
chk("PLAN 6.5 '~20 %'", "if R_LF differs between the salts and KDP by more than ~20 %, ratios to KDP do not cancel local" in plan.replace("\n  ", " "))
dec = txt("reports/decisions/2026-11-29_DECISIONS.md")
chk("ruling R3: the 20 % test on the d ratio", "the 20 % test on the d ratio (not intensity)" in dec)
chk("L619 T 0.7514, note |T - 1| = 0.2486 > 0.20", S[619][2] == "0.7514" and "|T - 1| = 0.2486, |T - 1| > 0.20" in S[619][8])
chk("LF row 20 %", V[("all", "protocol_lf_pilot_T_minus_1_limit")][2:4] == ["20", "%"])

# ---------------------------------------------------------------- route R
def abi(p, key):
    m = re.search(r"^\s*" + key + r"\s+([^\n#]+)", open(p).read(), re.M)
    return m.group(1).split() if m else None


for s, base, mesh, nk in (("KDP_c_midH", ARCH + "/v1_final/runs/conv", "9x9x9", 729),
                          ("SA_H2PO4", ARCH + "/r5_runs/conv", "10x5x5", 250)):
    nf = base + "/k45/%s/03_abinit_optics/nscf_fullbz.abi" % s
    g = abi(nf, "ngkpt")
    abo = open(base + "/k45/%s/03_abinit_optics/nscf_fullbz.abo" % s).read() if os.path.exists(base + "/k45/%s/03_abinit_optics/nscf_fullbz.abo" % s) else ""
    nko = re.findall(r"^\s+nkpt\s+(\d+)", abo, re.M)
    chk("route R %s: ngkpt %s kptopt %s; abo nkpt %s" % (s, g, abi(nf, "kptopt"), sorted(set(nko))),
        "x".join(g) == mesh == V[(s, "input_abinit_conv_routeR_ngkpt_dense")][2] and abi(nf, "kptopt") == ["3"]
        and set(nko) == {str(nk)} and V[(s, "input_abinit_conv_routeR_nkpt_dense")][2] == str(nk))
    for tag, q in (("ecut48", "step1"), ("ecut52", "step2")):
        e = {abi(base + "/%s/%s/03_abinit_optics/%s" % (tag, s, f), "ecut")[0] for f in ("gs.abi", "nscf_fullbz.abi")}
        echo = re.findall(r"^\s+ecut\s+([\d.E+]+)", open(R("results/conv/%s/%s/gs.abo" % (tag, s))).read(), re.M)
        chk("route R %s %s: archived ecut %s, gs.abo echo %s" % (s, tag, e, sorted(set(echo))),
            e == {tag[4:]} and V[(s, "input_abinit_conv_routeR_ecut_%s" % q)][2] == tag[4:]
            and all(abs(float(x) - float(tag[4:])) < 1e-9 for x in echo) and V[(s, "input_abinit_conv_routeR_ecut_%s" % q)][3] == "Ha")
    nbs = set()
    for f in [g for t in ("k45", "ecut48", "ecut52", "broad") for g in glob.glob(R("results/conv/%s/%s/optic_pbe*.in" % (t, s)))]:
        t = open(f).read()
        nbs.add(re.search(r"nband_sum\s*=\s*(\d+)", t).group(1))
        if float(re.search(r"scissor\s*=\s*([\d.]+)", t).group(1)) != 0.0:
            nbs.add("SCISSOR!=0")
    chk("route R %s optic nband_sum %s (scissor 0)" % (s, nbs), nbs == {V[(s, "input_optic_conv_routeR_nband_sum")][2]})
b = {os.path.basename(f): re.search(r"broadening\s*=\s*([\d.]+)", open(f).read()).group(1)
     for f in glob.glob(R("results/conv/broad/KDP_c_midH/optic_pbe*.in"))}
chk("route R broadening KDP_c %s" % b, b == {"optic_pbe.in": "0.002", "optic_pbe_b0p001.in": "0.001", "optic_pbe_b0p004.in": "0.004"}
    and V[("KDP_c_midH", "input_optic_conv_routeR_broadening_low")][2] == "0.001"
    and V[("KDP_c_midH", "input_optic_conv_routeR_broadening_high")][2] == "0.004")

# ---------------------------------------------------------------- SA_ClO4 scan
for n, q in (("1012", "half"), ("1518", "three_quarter")):
    fs = sorted(glob.glob(R("results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs%s_*.in" % n)))
    vals = {re.search(r"nband_sum\s*=\s*(\d+)", open(f).read()).group(1) for f in fs}
    same = all(md5(f) == md5(ARCH + "/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs%s/%s" % (n, os.path.basename(f))) for f in fs)
    chk("SA_ClO4 nbs%s: %d inputs, nband_sum %s, repo == archive" % (n, len(fs), vals),
        len(fs) == 8 and vals == {n} and same and V[("SA_ClO4", "input_optic_nband_sum_scan_%s_a8" % q)][2] == n)
chk("L1259 SA_ClO4 input_optic_nband_sum 2024 exists", S[1259][:3] == ["SA_ClO4", "input_optic_nband_sum", "2024"])
chk("1012 = half of 2024, 1518 = three quarters", 2 * 1012 == 2024 and 4 * 1518 == 3 * 2024)

# ---------------------------------------------------------------- L-number references used in notes: spot check
spot = {88: ("SA_Cl", "0.130"), 94: ("SA_ClO4", "0.107"), 109: ("SA_SO4", "0.116"), 91: ("SA_Cl", "0.067"),
        97: ("SA_ClO4", "0.066"), 106: ("SA_NO3", "0.040"), 101: ("SA_H2PO4", "14/14"), 162: ("KDP_a_Fdd2", "1.8109"),
        161: ("KDP_b_ice", "1.7489"), 150: ("KDP_c_midH", "1.7781"), 153: ("SA_NO3", "1.6259"), 151: ("SA_H2PO4", "1.2225"),
        152: ("SA_ClO4", "1.1981"), 156: ("SA_Cl", "1.3951"), 159: ("SA_SO4", "1.3950")}
badl = [i for i, (s, v) in spot.items() if S[i][0] != s or S[i][2] != v]
chk("note L-number spot checks", not badl, badl)

nf = sum(1 for x in RES if not x["ok"])
json.dump(dict(n_checks=len(RES), n_fail=nf, checks=RES), open(os.path.join(HERE, "verify_result.json"), "w"), indent=1)
print("%d checks, %d FAIL" % (len(RES), nf))
