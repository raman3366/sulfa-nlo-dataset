#!/usr/bin/env python3
"""check_protocol_rows.py -- independent check of the S2 'protocol' rows (3 Dec 2026).

Stdlib only. Re-derives the value of every candidate row by a route of its own, without importing or reading
make_protocol_rows.py:
  - script constants through the Python syntax tree (ast), not regular expressions;
  - Z from structures/expected_cells.csv (csv.DictReader) or the ordered KDP_a CIF, checked against the LAST
    ATOMIC_POSITIONS block of the relaxation and a cell volume from the printed crystal axes and alat;
  - the scissor step from the scissor values of the archived run inputs ((s+ - s) and (s - s-) in eV);
  - the route-R settings from the run outputs and inputs (ABINIT echoes, optic logs, archived .abi);
  - the wfk route limits from the plan's acceptance list (reference/plan_research_2026-11-14/efficiencies.md);
  - the build limits by splitting the plan's markdown table into cells.
Writes check_result.json: n_fail, the checks, expected_row_values {"system|quantity": [value, unit]}, the md5 of this
script, of pins.json and of the first 1333 lines of results/summary.csv. make_protocol_rows.py refuses to write rows
that differ from expected_row_values.

usage: python3 -I check_protocol_rows.py
"""
import ast
import csv
import hashlib
import io
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
ARCH = "/root/sulfa-nlo-archive"
SUMMARY, SUMMARY_LINES, SUMMARY_MD5 = "results/summary.csv", 1333, "b44959d4fbe66f85c48209e461465c1a"
HA_EV_CODATA2018 = 27.211386245988
BOHR_A = 0.529177210903
SYS8 = ["KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH", "SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4"]

checks, expected = [], {}


def p_(path):
    return path if os.path.isabs(path) else os.path.join(REPO, path)


def md5(path):
    return hashlib.md5(open(p_(path), "rb").read()).hexdigest()


def text(path):
    return open(p_(path), encoding="utf-8").read()


def ok(name, cond, detail=""):
    checks.append(dict(check=name, result="PASS" if cond else "FAIL", detail=str(detail)))
    return cond


def expect(system, quantity, value, unit):
    k = f"{system}|{quantity}"
    if k in expected:
        ok(f"unique key {k}", False)
    expected[k] = [value, unit]


def const(path, name):
    """module-level constant(s) of a Python file through ast"""
    tree = ast.parse(text(path))
    for node in tree.body:
        if isinstance(node, ast.Assign):
            for t in node.targets:
                if isinstance(t, ast.Name) and t.id == name:
                    return ast.literal_eval(node.value)
                if isinstance(t, ast.Tuple) and name in [e.id for e in t.elts if isinstance(e, ast.Name)]:
                    i = [e.id for e in t.elts].index(name)
                    return ast.literal_eval(node.value.elts[i])
    raise SystemExit(f"{path}: no constant {name}")


def compares(path, func=None):
    """(left name, op, constant) of every comparison with a numeric constant on the right"""
    tree = ast.parse(text(path))
    nodes = tree
    if func:
        nodes = [n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef) and n.name == func][0]
    out = []
    for n in ast.walk(nodes):
        if isinstance(n, ast.Compare) and len(n.ops) == 1 and isinstance(n.comparators[0], ast.Constant):
            left = n.left.id if isinstance(n.left, ast.Name) else ast.unparse(n.left)
            out.append((left, type(n.ops[0]).__name__, n.comparators[0].value))
    return out


def fmt(x):
    s = repr(float(x))
    return s[:-2] if s.endswith(".0") else s


def opt_param(path, key):
    for ln in text(path).splitlines():
        t = ln.strip().rstrip(",")
        if t.split("=")[0].strip() == key:
            return t.split("=", 1)[1].strip()
    raise SystemExit(f"{path}: {key} missing")


# ----------------------------------------------------------------------------------- summary.csv
raw = open(p_(SUMMARY), "rb").read()
lines = raw.splitlines(keepends=True)
ok("summary.csv first 1333 lines md5", hashlib.md5(b"".join(lines[:SUMMARY_LINES])).hexdigest() == SUMMARY_MD5)
SR = list(csv.reader(io.StringIO(raw.decode(), newline="")))


def row(system, quantity):
    h = [r for r in SR[1:] if len(r) > 2 and r[0] == system and r[1] == quantity]
    return h[0] if len(h) == 1 else None


# ----------------------------------------------------------------------------------- 1. Z
ec = {r["id"]: r for r in csv.DictReader(open(p_("structures/expected_cells.csv"), newline=""))}
cod = {"SA_Cl": "2226098", "SA_SO4": "2237608", "SA_NO3": "1577091", "SA_H2PO4": "2239894", "SA_ClO4": "2238404",
       "KDP_a_Fdd2": "1008193", "KDP_b_ice": "9010000", "KDP_c_midH": "9010000"}


def cif_kv(path):
    d = {}
    for ln in text(path).splitlines():
        t = ln.split(None, 1)
        if len(t) == 2 and t[0].startswith("_"):
            d[t[0]] = t[1].strip().strip("'")
    return d


def qe_last_block(path):
    t = text(path).splitlines()
    alat = float(re.search(r"lattice parameter \(alat\)\s*=\s*([0-9.]+)", text(path)).group(1))
    i = [k for k, ln in enumerate(t) if "crystal axes: (cart. coord. in units of alat)" in ln][0]
    vec = [[float(x) for x in re.search(r"\(\s*([-0-9.]+)\s+([-0-9.]+)\s+([-0-9.]+)\s*\)", t[i + 1 + j]).groups()]
           for j in range(3)]
    det = (vec[0][0] * (vec[1][1] * vec[2][2] - vec[1][2] * vec[2][1]) - vec[0][1] * (vec[1][0] * vec[2][2] - vec[1][2]
           * vec[2][0]) + vec[0][2] * (vec[1][0] * vec[2][1] - vec[1][1] * vec[2][0]))
    j = max(k for k, ln in enumerate(t) if ln.startswith("ATOMIC_POSITIONS"))
    cnt = {}
    for ln in t[j + 1:]:
        f = ln.split()
        if len(f) < 4 or not f[0][0].isalpha():
            break
        el = f[0].rstrip("0123456789")
        cnt[el] = cnt.get(el, 0) + 1
    return abs(det) * alat ** 3, cnt


for sid in ["SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4", "KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH"]:
    raw_cif = cif_kv(f"structures/raw/{cod[sid]}.cif")
    if sid == "KDP_a_Fdd2":
        z = cif_kv("structures/ordered/KDP_a_Fdd2.cif")["_cell_formula_units_Z"]
        ok("KDP_a Z: ordered CIF = COD CIF", z == raw_cif["_cell_formula_units_Z"], z)
    else:
        z = ec["KDP" if sid.startswith("KDP") else sid]["Z"]
        ok(f"{sid} Z: expected_cells = CIF", z == raw_cif["_cell_formula_units_Z"], z)
    fu = {}
    for tok in raw_cif["_chemical_formula_sum"].split():
        m = re.fullmatch(r"([A-Za-z]+?)(\d*)", tok)
        fu[m.group(1)] = int(m.group(2) or 1)
    a, b, c, al, be, ga = (float(re.sub(r"\(.*\)", "", raw_cif[k])) for k in (
        "_cell_length_a", "_cell_length_b", "_cell_length_c", "_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma"))
    ca, cb, cg = math.cos(math.radians(al)), math.cos(math.radians(be)), math.cos(math.radians(ga))
    vcif = a * b * c * math.sqrt(1 - ca ** 2 - cb ** 2 - cg ** 2 + 2 * ca * cb * cg) / BOHR_A ** 3
    vrel, cnt = qe_last_block(f"results/stage1/{sid}/relax_fixedcell.out")
    mult = vcif / vrel
    n = round(mult)
    ok(f"{sid} cell ratio integer", abs(mult - n) < 1e-4 * n, f"{mult:.6f}")
    ok(f"{sid} last-block counts x {n} = Z x formula", {k: v * n for k, v in cnt.items()} ==
       {k: v * int(z) for k, v in fu.items()}, f"{cnt} x {n} vs {z} x {fu}")
    expect(sid, "Z_formula_units_per_conventional_cell", z, "-")

# ----------------------------------------------------------------------------------- 2. geometry check
hl = [ln for ln in text("HANDOVER.md").splitlines() if ln.startswith("- **Accept** if `compare_to_xrd.py` gives:")][0]
m = re.search(r"heavy-atom RMSD < ([0-9.]+) \S+, every H-bond D\S+A within ([0-9.]+) \S+ of X-ray", hl)
cx = compares("scripts/compare_to_xrd.py", "hbonds")
ok("compare_to_xrd hbonds(): dHA < 2.6", ("dHA", "Lt", 2.6) in cx, cx)
ok("compare_to_xrd hbonds(): ang > 120", ("ang", "Gt", 120) in cx, cx)
s1 = text("scripts/stage1_summary_rows.py")
ok("stage1_summary_rows uses <= 0.05 + 1e-9", "<= 0.05 + 1e-9" in s1)
ok("stage1_summary_rows note 'criterion < 0.10 A'", "criterion < 0.10 A" in s1)
ok("HANDOVER Stage-1 accept line", m and m.groups() == ("0.10", "0.05"), m and m.groups())
expect("all", "protocol_geometry_check_heavy_atom_RMSD_limit", m.group(1), "A")
expect("all", "protocol_geometry_check_hbond_DA_tolerance", m.group(2), "A")
expect("all", "protocol_geometry_check_hbond_set_HA_max", fmt(2.6), "A")
expect("all", "protocol_geometry_check_hbond_set_angle_min", fmt(120), "deg")
over = sorted(r[0] + " " + r[2] for r in SR[1:] if len(r) > 2 and r[1] == "heavy_RMSD_vs_xray_PBE+D3(BJ)" and
              float(r[2]) >= 0.10)
ok("PBE+D3(BJ) RMSD over 0.10 A: SA_Cl, SA_ClO4, SA_SO4", over == ["SA_Cl 0.130", "SA_ClO4 0.107", "SA_SO4 0.116"], over)

# ----------------------------------------------------------------------------------- 3. descriptors
D = "analysis/s2_20261202/descriptors/struct_descriptors_s2.py"
da, ha, an = const(D, "HB_DA_MAX"), const(D, "HB_HA_MAX"), const(D, "HB_ANGLE")
mp = [c for c in compares(D, "match_published") if c[1] == "Lt"]
ok("match_published: one '< const' comparison", len(mp) == 1, mp)
js = json.load(open(p_("analysis/s2_20261202/descriptors/out/struct_descriptors_s2.json")))["criteria"]["strict"]
ok("descriptor JSON criterion", js == f"D...A <= {da} A, H...A <= {ha} A, angle D-H...A >= {an} deg", js)
expect("all", "protocol_hbond_criterion_DA_max", fmt(da), "A")
expect("all", "protocol_hbond_criterion_HA_max", fmt(ha), "A")
expect("all", "protocol_hbond_criterion_angle_min", fmt(an), "deg")
expect("all", "protocol_hbond_published_match_acceptor_tolerance", fmt(mp[0][2]), "A")
ok("S2_DEFAULTS D-9 text", "D···A ≤ 3.2 Å, H···A ≤ 2.5 Å, ∠D–H"
   "···A ≥ 120°" in text("reports/s2_20261202/S2_DEFAULTS.md"))

# ----------------------------------------------------------------------------------- 4. PDOS
W = const("analysis/s2_20261202/pdos/pdos_fragments.py", "WINDOWS")
ok("PDOS JSON windows", json.load(open(p_("analysis/s2_20261202/pdos/out/pdos_fragments.json")))["windows_eV"] == W, W)
for w, tag in zip(sorted(W), ("W1_narrow", "W2_primary", "W3_wide")):
    expect("all", f"protocol_pdos_window_{tag}", repr(float(w)), "eV")  # as written in WINDOWS (1.0, not 1)
ok("S2_DEFAULTS D-12 text", "window 0.5 eV from the VBM / CBM (0.2 and 1.0 eV as sensitivity)" in
   text("reports/s2_20261202/S2_DEFAULTS.md"))

# ----------------------------------------------------------------------------------- 5. scissor
d03, rule, ha = (const("scripts/scissor.py", k) for k in ("D03_EV", "NC_RULE_EV", "HA_EV"))
ok("scissor.py HA_EV = CODATA 2018", ha == HA_EV_CODATA2018, ha)
arch_in = {
    "KDP_a_Fdd2": [f"{ARCH}/piserver/ar1083/KDP_a_Fdd2/production_ar1083/optic_hse{v}.in" for v in
                   ("", "_plus300meV", "_minus300meV")],
    "KDP_c_midH": [f"{ARCH}/piserver/ar1083/KDP_c_midH/production_ar1083/optic_hse{v}.in" for v in
                   ("", "_plus300meV", "_minus300meV")],
    "KDP_b_ice": [f"{ARCH}/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse{v}_lin11.in" for v in
                  ("", "_plus300meV", "_minus300meV")],
    "SA_NO3": [f"{ARCH}/skdt/s1/ar1083/SA_NO3/production_ar1083/optic_hse{v}.in" for v in
               ("", "_plus300meV", "_minus300meV")],
    "SA_H2PO4": [f"{ARCH}/msi/ar1083/SA_H2PO4/production_ar1083/optic_hse{v}.in" for v in
                 ("", "_plus300meV", "_minus300meV")],
    "SA_ClO4": [f"{ARCH}/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse{v}_nbs2024/optic_hse{v}_nbs2024_shg312.in"
                for v in ("", "_plus300meV", "_minus300meV")],
    "SA_Cl": [f"{ARCH}/msi/v4_reruns/SA_Cl/run/optic_hse{v}/optic_hse{v}.in" for v in ("", "_plus300meV", "_minus300meV")],
    "SA_SO4": [f"{ARCH}/msi/v4_reruns/SA_SO4/run/optic_hse{v}/optic_hse{v}.in" for v in
               ("", "_plus300meV", "_minus300meV")],
}
for sid in SYS8:
    s0, sp, sm = (float(opt_param(f, "scissor")) for f in arch_in[sid])
    up, dn = (sp - s0) * ha, (s0 - sm) * ha
    ok(f"{sid} step from run inputs = {d03} eV (two 7-decimal Ha roundings: <= 1e-7 Ha)",
       abs(up - d03) <= 1e-7 * ha and abs(dn - d03) <= 1e-7 * ha, f"{up:.7f}/{dn:.7f}")
    j = json.load(open(p_(f"results/stage2/{sid}/scissor_nc.json")))
    ok(f"{sid} base scissor = Delta_HSE_NC row", abs(s0 * ha - float(row(sid, "Delta_HSE_NC")[2])) < 3e-6,
       f"{s0 * ha:.6f} vs {row(sid, 'Delta_HSE_NC')[2]}")
    dr = j["gap_qe_kopt_eV"] - j["gap_abinit_kopt_eV"]
    v = f"{dr:.6f}"
    ok(f"{sid} |delta_NC| below the rule, recorded 0", abs(dr) < rule and j["delta_nc_eV"] == 0, v)
    expect(sid, "delta_NC_raw", v, "eV")
    # after VERIFY (minor 2): the scissor-of-record rows equal the run-input scissor and Delta_HSE_NC
    nc_r, io_r = row(sid, "scissor_NC"), row(sid, "input_optic_scissor")
    ok(f"{sid} scissor_NC row = Delta_HSE_NC row, input_optic_scissor = base run-input scissor",
       nc_r is not None and io_r is not None and float(nc_r[2]) == float(row(sid, "Delta_HSE_NC")[2]) and
       float(io_r[2]) == s0, (nc_r and nc_r[2], io_r and io_r[2], s0))
    ok(f"{sid} scissor_NC note applies the 0.0005 eV rule", nc_r is not None and "0.0005 eV rule" in nc_r[8])
    eg = re.findall(r"_EIG text \(1e-5 Ha\) gives (\S+) eV", j.get("note", ""))
    ok(f"{sid} _EIG-route value (if recorded) below the rule", all(abs(float(x)) < rule for x in eg), eg)
expect("all", "protocol_scissor_sensitivity_step", fmt(d03), "eV")
expect("all", "protocol_scissor_delta_NC_zero_threshold", fmt(rule), "eV")
ok("PLAN 16 Nov section 1 rule text", "Rule: |δ_NC| < 0.0005 eV counts as 0." in
   text("reports/PLAN_2026-11-16_decisions.md"))

# ----------------------------------------------------------------------------------- 6. screening parameter
q = lambda n: f"analysis/s2_20261203/protocol/sources/qe-7.5/{n}"
t = text(q("INPUT_PW.def")).splitlines()
i = [k for k, ln in enumerate(t) if ln.strip().startswith("var screening_parameter")][0]
dflt = re.search(r"default \{([^}]*)\}", t[i + 1]).group(1)
t2 = text(q("dft_setting_routines.f90")).splitlines()
i2 = [k for k, ln in enumerate(t2) if "IF ( igcx ==12 .AND. .NOT.is_libxc(3) ) THEN" in ln][0]
hse_val = re.search(r"screening_parameter = ([0-9.]+)_DP", t2[i2 + 2]).group(1)
ok("QE 7.5: INPUT_PW.def default = HSE value in dft_setting_routines", dflt == hse_val == "0.106", (dflt, hse_val))
ok("QE 7.5 version file", "'7.5'" in text(q("qe_version.h")))
ok("QE 7.5 sentinel -1 and >= 0 guard", "screening_parameter = -1.0_DP" in text(q("input_parameters.f90")) and
   "IF (screening_parameter >= 0.0_DP)" in text(q("input.f90")))
nin = nout = 0
for sid in SYS8:
    d = f"validation/hse_nc_crosscheck/{sid}"
    for f in ("hse_nc_e90.in", "hse_nc_e90.restart.in"):
        if os.path.isfile(p_(f"{d}/{f}")):
            tt = text(f"{d}/{f}").lower()
            ok(f"{d}/{f}: input_dft hse, no screening keyword", "input_dft = 'hse'" in tt and "screening" not in tt)
            nin += 1
    o = {"SA_Cl": "hse_nc_e90.seg0-3.out", "SA_SO4": "hse_nc_e90.seg0-5.out"}.get(sid, "hse_nc_e90.out")
    tt = text(f"{d}/{o}")
    ok(f"{d}/{o}: v7.5, HSE (1 4 12 4 0 0 0), no screening change", "PWSCF v.7.5" in tt and
       re.search(r"\(\s*1\s+4\s+12\s+4\s+0\s+0\s+0\s*\)", tt) is not None and "Screening parameter changed" not in tt)
    nout += 1
ok("HSE inputs and outputs counted", (nin, nout) == (12, 8), (nin, nout))
expect("all", "input_qe_hse_nc_screening_parameter", hse_val, "bohr^-1")

# ----------------------------------------------------------------------------------- 7. band rules
hl = [ln for ln in text("HANDOVER.md").splitlines() if ln.strip().startswith("1064/532 nm change by")][0]
lin = re.search(r"< 10 % / < (\d+) %", hl).group(1)
expect("all", "protocol_band_rule_linear_Re_eps_limit", lin, "%")
lv = [(r[0], r[2]) for r in SR[1:] if len(r) > 2 and r[1].startswith("nband_sum_scan_max_rel_change_Re_eps_ii_")]
ok("linear rule met by the 5 salts", len(lv) == 5 and all(float(x) < float(lin) for _, v in lv for x in v.split("/")),
   lv)
# after VERIFY (F1): reference count per row of the band-check block L783-L795, from the notes and names
grp = {}
for k in range(783, 796):
    r = SR[k - 1]
    g = ("smaller" if "relative to the smaller band count" in r[8] else "larger" if
         "relative to the larger band count" in r[8] else "absolute" if "_abs_change_" in r[1] and r[3] == "-" else "?")
    grp.setdefault(g, []).append(k)
ok("L783-L795: Re eps rows relative to the smaller count, Delta n rel rows to the larger, the rest absolute",
   grp == {"smaller": [783, 785, 790, 792, 794], "absolute": [784, 786, 791, 793, 795], "larger": [787, 788, 789]}, grp)
ok("the smaller-count rows are exactly the Re eps rule rows", sorted(
    k for k, r in enumerate(SR[1:], 2) if len(r) > 2 and r[1].startswith("nband_sum_scan_max_rel_change_Re_eps_ii_")) ==
   grp.get("smaller"))
for sid, st in (("SA_Cl", "1224->1632"), ("SA_SO4", "1368->1824")):
    bj = json.load(open(p_(f"results/stage3/{sid}/msi_reruns_ar1083/band_check_linear.json")))["band_steps"][st]
    rel = [[(t - f) / f for f, t in zip(bj[p]["eps_from"], bj[p]["eps_to"])] for p in ("1064", "532")]
    same = all(abs(a - b) < 1e-14 for p, rr in zip(("1064", "532"), rel) for a, b in zip(rr, bj[p]["eps_rel"]))
    v = "/".join(f"{max(abs(x) for x in rr) * 100:.3f}" for rr in rel)
    rv = [r[2] for r in SR[1:] if len(r) > 2 and r[0] == sid and r[1].startswith("nband_sum_scan_max_rel_change_Re_eps")]
    ok(f"{sid} band_check_linear.json eps_rel = (to - from)/from, max = row value", same and rv == [v], (rv, v))
pl = [ln for ln in text("PLAN.md").splitlines() if "Accept when max |d| at 1064 nm changes <" in ln][0]
shg = re.search(r"changes < (\d+) % over the last doubling", pl).group(1)
expect("all", "protocol_band_rule_SHG_max_abs_d_limit", shg, "%")
v = {r[0]: float(r[2]) for r in SR[1:] if len(r) > 2 and r[1] in ("nband_sum_scan_rel_change_max_abs_d_1064nm_ar1083",
                                                                    "nband_sum_scan_rel_change_max_abs_d_1064nm_a8_ar1083")}
ok("SHG rule: SA_NO3 and SA_H2PO4 met, SA_ClO4 not", v["SA_NO3"] < 5 and v["SA_H2PO4"] < 5 and v["SA_ClO4"] > 5, v)

# ----------------------------------------------------------------------------------- 8. (R+AR)/2 static
lim = [kw.value.value for n in ast.walk(ast.parse(text("validation/optic1083/reruns/check_rerun.py")))
       if isinstance(n, ast.Call) for kw in n.keywords if kw.arg == "limit" and isinstance(kw.value, ast.Constant)]
ok("check_rerun.py static limit 0.004", 0.004 in lim, lim)
expect("all", "protocol_optic_RAR_static_check_limit", fmt(round(0.004 * 100, 10)), "%")
ok("RERUN_CHECKS 'Limit 0.4 %'", "/ max|2R|. Limit 0.4 %." in text("validation/optic1083/RERUN_CHECKS.md"))
# after VERIFY (F2): split SA_ClO4 runs decided per root; per job as written, d34 (323) is over in some roots
per_root = {}
for f in ("validation/optic1083/a8/w1/static_root.txt", "validation/optic1083/a8/w2/out/static_root.txt"):
    for ln in text(f).splitlines():
        head, rest = ln.split(": ", 1)
        parts = rest.split("; ")
        w0 = float(parts[1].split("omega=0 worst ")[1].split(" %")[0])
        lim_ = float(parts[2].split("limit ")[1].split(" %")[0])
        jobs = {c: float(x) for c, x in (s.strip().rstrip(" %").split() for s in parts[3].split(": ", 1)[1].split(","))}
        per_root[head] = (w0, lim_, parts[2].endswith("PASS"), jobs)
ok("7 SA_ClO4 roots, each PASS over the whole root at omega = 0 below 0.4 %", len(per_root) == 7 and all(
    p and lm == 0.4 and w < 0.4 for w, lm, p, _ in per_root.values()), {k: v[0] for k, v in per_root.items()})
over = {k: v[3]["323"] for k, v in per_root.items() if any(x >= 0.4 for x in v[3].values())}
ok("per job as written: only component 323 exceeds 0.4 %, in hse 1012 / hseUS 1012 / hse 1518 / hse 2024",
   over == {"optic_hse_nbs1012": 0.562, "optic_hseUS_nbs1012": 0.588, "optic_hse_nbs1518": 1.704,
            "optic_hse_nbs2024": 1.04} and all(x < 0.4 for v in per_root.values() for c, x in v[3].items() if c != "323"),
   over)
w1 = " ".join(text("validation/optic1083/a8/W1_RESULT.md").split())
ok("W1_RESULT: per job over 'as written'; the whole root normalised by the largest component",
   "**as written per job**" in w1 and "normalised by the largest component as for every earlier unsplit run" in w1)
rb = " ".join(text("validation/optic1083/a8/w2/A9_RUNBOOK.md").split())
ok("A9_RUNBOOK: whole-root verdict decides in wave 2", "**This decides**, as W1_RESULT.md did." in rb)
kb = [float(x) for ln in text("validation/optic1083/RERUN_CHECKS.md").splitlines()
      if ln.lstrip("| *").startswith("KDP_b optic_") and "_shg" in ln.split("|")[1] and "static" in ln
      for g in re.findall(r"([0-9.]+(?: / [0-9.]+)*) % at ω = 0\*\*", ln) for x in g.split(" / ")]
ok("KDP_b one-component SHG jobs pass per job at omega = 0 (10 values for 12 jobs; one value given for each of 3)",
   len(kb) == 10 and max(kb) < 0.4, kb)

# ----------------------------------------------------------------------------------- 9. wfk route limits
ef = re.sub(r"\s+", " ", text("reference/plan_research_2026-11-14/efficiencies.md"))
m1 = re.search(r"max\|Δ\| ≤ (\S+) × max\|y\| \(linear\) and ≤ (\S+) × max\|y\| \(SHG", ef)
m2 = re.search(r"static \|Δ\| < (\S+?); d_ij at 1064, 1550 nm and ω→0 relative < (\S+?); powder "
               r"⟨d²⟩ < (\S+?);", ef)
m3 = re.search(r"eigenvalues of the bands up to nband_sum ≤ (\S+) Ha", ef)
ok("efficiencies.md acceptance list parsed", bool(m1 and m2 and m3))
for tag, val, unit in (("linear_spectra_limit", m1.group(1), "-"), ("SHG_spectra_limit", m1.group(2), "-"),
                       ("n_Delta_n_abs_limit", m2.group(1), "-"), ("d_ij_rel_limit", m2.group(2), "-"),
                       ("powder_d2_rel_limit", m2.group(3), "-"), ("eigenvalue_limit", m3.group(1), "Ha")):
    expect("all", f"protocol_wfk_route_check_{tag}", val, unit)
ok("wfk RESULT.md: limits approved 14 Nov", "Acceptance limits approved by Anantha on 14 Nov." in
   text("validation/optic_wfk_route/RESULT.md"))

# ----------------------------------------------------------------------------------- 10. build limits
tab = [ln for ln in text("reports/PLAN_2026-11-16_decisions.md").splitlines() if ln.startswith("| (a) .TRUE. vs archived")]
cell_a = tab[0].split("|")[4]
tab = [ln for ln in text("reports/PLAN_2026-11-16_decisions.md").splitlines() if ln.startswith("| (b) .FALSE./2 vs")]
cell_b = tab[0].split("|")[4]
ma = re.search(r"within (\S+) of each file's maximum; energy within (\S+) eV; .* within (\S+) relative", cell_a)
mb = re.search(r"Re χ within (\S+) %", cell_b)
ok("PLAN 16 Nov section 3 (a)/(b) accept cells parsed", bool(ma and mb), (cell_a, cell_b))
expect("all", "protocol_build_check_spectra_rel_limit", ma.group(1), "-")
expect("all", "protocol_build_check_energy_column_limit", ma.group(2), "eV")
expect("all", "protocol_build_check_d_rel_limit", ma.group(3), "-")
expect("all", "protocol_build_check_RAR_Re_chi_rel_limit", mb.group(1), "%")
ok("optic1083 RESULT.md: two limits missed, accepted build-neutral", "accepted as build-neutral" in
   text("validation/optic1083/RESULT.md"))

# ----------------------------------------------------------------------------------- 11. LF test
dl = [ln for ln in text("reports/decisions/2026-11-29_DECISIONS.md").splitlines() if ln.startswith("| R3 |")][0]
lf = re.search(r"the (\d+) % test on the d ratio", dl).group(1)
ok("PLAN 6.5 '~20 %'", f"by more than ~{lf} %" in text("PLAN.md"))
expect("all", "protocol_lf_pilot_T_minus_1_limit", lf, "%")
t_ = float(row("SA_NO3", "R_LF_static_LDA_KP_ratio_T_to_KDP_a")[2])
ok("SA_NO3 |T - 1| > 0.20", abs(t_ - 1) > int(lf) / 100, f"{abs(t_ - 1):.4f}")

# ----------------------------------------------------------------------------------- 12. route R
RR = "results/conv"
RA = {"KDP_c_midH": f"{ARCH}/v1_final/runs/conv", "SA_H2PO4": f"{ARCH}/r5_runs/conv"}
for sid in ("KDP_c_midH", "SA_H2PO4"):
    ab = text(f"{RA[sid]}/k45/{sid}/03_abinit_optics/nscf_fullbz.abi")
    ng = re.search(r"^\s*ngkpt\s+(\d+)\s+(\d+)\s+(\d+)", ab, re.M).groups()
    nk = re.search(r"nkpt\s+(\d+)\s+nsym", text(f"{RR}/k45/{sid}/optic_pbe.log")).group(1)
    ok(f"{sid} dense nkpt = product of ngkpt", int(nk) == int(ng[0]) * int(ng[1]) * int(ng[2]), (ng, nk))
    expect(sid, "input_abinit_conv_routeR_ngkpt_dense", "x".join(ng), "-")
    expect(sid, "input_abinit_conv_routeR_nkpt_dense", nk, "-")
    for k, test in ((1, "ecut48"), (2, "ecut52")):
        e = float(re.search(r"^\s+ecut\s+(\S+) Hartree", text(f"{RR}/{test}/{sid}/gs.abo"), re.M).group(1))
        ea = re.search(r"^\s*ecut\s+(\S+)", text(f"{RA[sid]}/{test}/{sid}/03_abinit_optics/nscf_fullbz.abi"), re.M).group(1)
        ok(f"{sid} {test} echo = archived NSCF input", e == float(ea), (e, ea))
        expect(sid, f"input_abinit_conv_routeR_ecut_step{k}", fmt(e), "Ha")
    nb = {opt_param(f"{RR}/{tt}/{sid}/optic_pbe.in", "nband_sum") for tt in ("k45", "ecut48", "ecut52")}
    ok(f"{sid} route-R nband_sum one value", len(nb) == 1, nb)
    expect(sid, "input_optic_conv_routeR_nband_sum", nb.pop(), "-")
for tag, fn in (("low", "optic_pbe_b0p001.in"), ("high", "optic_pbe_b0p004.in")):
    expect("KDP_c_midH", f"input_optic_conv_routeR_broadening_{tag}", opt_param(f"{RR}/broad/KDP_c_midH/{fn}",
                                                                                "broadening"), "Ha")
ok("route-R base broadening 0.002 Ha", opt_param(f"{RR}/broad/KDP_c_midH/optic_pbe.in", "broadening") == "0.002")

# ----------------------------------------------------------------------------------- 13. SA_ClO4 scan
for nb, tag in ((1012, "half"), (1518, "three_quarter")):
    d = f"{ARCH}/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs{nb}"
    vals = {opt_param(f"{d}/{f}", "nband_sum") for f in sorted(os.listdir(d)) if f.endswith(".in")}
    n_in = len([f for f in os.listdir(d) if f.endswith(".in")])
    ok(f"SA_ClO4 nbs{nb}: 8 archived inputs, one nband_sum", n_in == 8 and vals == {str(nb)}, (n_in, vals))
    expect("SA_ClO4", f"input_optic_nband_sum_scan_{tag}_a8", vals.pop(), "-")
ok("SA_ClO4 production nband_sum row 2024", row("SA_ClO4", "input_optic_nband_sum")[2] == "2024")

# ----------------------------------------------------------------------------------- write
n_fail = sum(1 for c in checks if c["result"] != "PASS")
res = dict(script=os.path.relpath(os.path.abspath(__file__), REPO), script_md5=md5(os.path.abspath(__file__)),
           pins_md5=md5(os.path.join(HERE, "pins.json")),
           summary_csv=dict(path=SUMMARY, lines=SUMMARY_LINES, md5=SUMMARY_MD5), n_checks=len(checks), n_fail=n_fail,
           n_rows=len(expected), expected_row_values=expected, checks=checks)
open(os.path.join(HERE, "check_result.json"), "w").write(json.dumps(res, indent=1, ensure_ascii=True) + "\n")
print(f"{len(checks)} checks, {n_fail} FAIL, {len(expected)} expected rows")
for c in checks:
    if c["result"] != "PASS":
        print("FAIL", c["check"], c["detail"][:300])
sys.exit(1 if n_fail else 0)
