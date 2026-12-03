#!/usr/bin/env python3
"""make_rows.py -- S2 track 'shg': candidate summary.csv rows (stdlib only).

Reads shg_values.json (compute_shg.py, piserver), independent_check.json (independent_check.py), results/summary.csv
(rows L1-L624 of record, md5 15681bcc) and the files the rows cite (md5 recorded), and writes
  candidate_rows.csv      header = summary.csv line 1, csv.writer(lineterminator='\\r\\n'), git_commit PENDING_COMMIT
  candidate_rows_map.json every row -> the shg_values.json fields its value and note numbers come from
Values are rounded once, from the full-precision numbers of shg_values.json, with the decimals of comparable rows.

usage (from any directory; --root = a repository checkout or a mirror holding the cited files):
  python3 -I make_rows.py --root REPO              write the two files next to this script (or --outdir)
  python3 -I make_rows.py --root REPO --check      regenerate and compare byte for byte with the written files, except
                                                   the git_commit field (PENDING_COMMIT or a stamped hash)
  python3 -I make_rows.py --root REPO --commit H   verify that commit H holds every cited repository file with the
                                                   cited md5 (summary.csv: its first 624 lines), then write
                                                   candidate_rows.csv with git_commit = H (the map is unchanged)
"""
import argparse
import csv
import hashlib
import io
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True)
ap.add_argument("--outdir", default=HERE)
ap.add_argument("--check", action="store_true")
ap.add_argument("--commit", default=None)
A = ap.parse_args()
ROOT = os.path.abspath(A.root)

DATE = "2026-12-02"              # generation date (IST)
PENDING = "PENDING_COMMIT"
D = "analysis/s2_20261202/shg/"
N_OF_RECORD, SUM_MD5 = 624, "dd238c49e0b1cae8fec84ceb8dc2ffe8"
CITED = {}                       # repo-relative path -> full md5 (every file a row cites)


def stop(msg):
    sys.exit("STOP: " + msg)


def md5_bytes(b):
    return hashlib.md5(b).hexdigest()


def summary_prefix(data):
    """bytes of the first 624 physical lines (the state of record; summary.csv is append-only)"""
    idx = -1
    for _ in range(N_OF_RECORD):
        idx = data.index(b"\n", idx + 1)
    return data[:idx + 1]


def cite(rel):
    if rel not in CITED:
        with open(os.path.join(ROOT, rel), "rb") as fh:
            data = fh.read()
        CITED[rel] = md5_bytes(summary_prefix(data)) if rel == "results/summary.csv" else md5_bytes(data)
    return CITED[rel][:8]


def own(name):           # this track's files are read next to the script when --root is a mirror without them
    p = os.path.join(ROOT, D + name)
    return p if os.path.exists(p) else os.path.join(HERE, name)


def cite_own(name):
    rel = D + name
    if rel not in CITED:
        with open(own(name), "rb") as fh:
            CITED[rel] = md5_bytes(fh.read())
    return CITED[rel][:8]


# ---------------------------------------------------------------- inputs
with open(own("shg_values.json")) as fh:
    V = json.load(fh)
with open(own("independent_check.json")) as fh:
    IC = json.load(fh)
if IC["verdict"] != "PASS" or IC["n_fail"] or IC["n_differs_beyond_rounding"]:
    stop("independent check not PASS")
if IC["values_md5"] != md5_bytes(open(own("shg_values.json"), "rb").read()):
    stop("independent_check.json was made from another shg_values.json")
for k, v in V["inputs"].items():
    if cite(v["path"]) != v["md5"][:8] or CITED[v["path"]] != v["md5"]:
        stop(f"md5 of {v['path']} differs from shg_values.json")
if cite("results/summary.csv") != SUM_MD5[:8] or CITED["results/summary.csv"] != SUM_MD5:
    stop("first 624 lines of summary.csv differ from the state of record 15681bcc")
with open(os.path.join(ROOT, "results/summary.csv"), "rb") as fh:
    SUMDATA = fh.read()
TXT = SUMDATA.decode()
ALL = [next(csv.reader(io.StringIO(l.rstrip("\r")))) for l in TXT.split("\n") if l]
HEADER = ALL[0]
if HEADER != ["system", "quantity", "value", "unit", "level_of_theory", "source_file", "date", "git_commit", "note"]:
    stop("summary.csv header")
ROW = {i: r for i, r in enumerate(ALL[:N_OF_RECORD], 1)}
HAVE = {(r[0], r[1]) for r in ALL[:N_OF_RECORD]}
LATER = {(r[0], r[1]): r for r in ALL[N_OF_RECORD:]}


def L(n, system, quantity, value=None):
    """assert that row L<n> is (system, quantity[, value]) and return it"""
    r = ROW[n]
    if r[0] != system or r[1] != quantity or (value is not None and r[2] != value):
        stop(f"L{n} is {r[:3]}, expected {system} {quantity} {value}")
    return r


S, R_, ST, TET, PM = V["sources"], V["ratios"], V["steps"], V["KDP_a_tetragonal"]["points"], V["phase_matched"]
PTS = [("1064nm", "1064", "1064 nm"), ("1550nm", "1550", "1550 nm"), ("lowest_omega", "static", "the lowest optic energy 0.008163 eV")]
G = dict(compute=cite_own("compute_shg.py"), values=cite_own("shg_values.json"), rows=cite_own("make_rows.py"),
         icpy=cite_own("independent_check.py"), icjs=cite_own("independent_check.json"))
DEC = "reports/decisions/2026-12-02_S2_start.md"
DEF = "reports/s2_20261202/S2_DEFAULTS.md"
GON = "reports/gonogo/GONOGO_TABLE.md"
ERR = "results/ERRATA.md"
OPTA = "validation/optic1083/a8/DECISION_SHG_REPORTING.md"
G8R = "reports/decisions/2026-12-01_G8_ruling.md"
OT = "scripts/optics_tools.py"
GT = "scripts/gonogo_table.py"
KM = "structures/ordered/kdp_models.json"
for p in (DEC, DEF, GON, ERR, OPTA, G8R, OT, GT, KM):
    cite(p)
GEN = (f"generator {D}compute_shg.py (md5 {G['compute']}; piserver, numpy {V['numpy']}) -> {D}shg_values.json (md5 "
       f"{G['values']}); rows {D}make_rows.py (md5 {G['rows']}); independent check {D}independent_check.py (md5 "
       f"{G['icpy']}; stdlib: exact pairing-sum powder average, explicit formulas, earlier derived files, printed values) "
       f"-> {D}independent_check.json (md5 {G['icjs']}): {IC['n_checks']} checks PASS")
S21 = (f"DERIVED ROW (S2-1, Anantha 2 Dec 2026, {DEC} md5 {cite(DEC)}): post-processing of archived files, no new "
       "compute; value from full-precision JSON fields, rounded once")
NOTCONV = (f"NOT BAND-CONVERGED (option A, Anantha 25 Nov 2026; {OPTA} md5 {cite(OPTA)}); "
           "band uncertainty 19.15 % on max|d| at 1064 nm (L322 nband_sum_scan_rel_change_max_abs_d_1064nm_a8_ar1083; "
           "~19 % in running text)")
GEOM_FIX = ("PBE+D3(BJ) fixed-cell geometry at the X-ray cell (" + ERR + " md5 " + cite(ERR) + ", 27 Nov 2026: the "
            "optics inputs match relax_fixedcell.out; geometry label of the source row corrected)")

# origin text of each source (from the source_file field of its row of record)
ORIGIN = {
    "NO3": ("snlo-s1:/data/runs/ar1083/SA_NO3/production_ar1083, optic c038e3cd, 4 ranks; archive "
            "/root/sulfa-nlo-archive/skdt/s1/ar1083/SA_NO3/production_ar1083", 180),
    "NO3_693": ("snlo-s1:/data/runs/ar1083/SA_NO3/production_ar1083 (nband_sum scan input optic_hse_nbs693.in), 4 ranks "
                "(mpi_procs in the archived log); archive /root/sulfa-nlo-archive/skdt/s1/ar1083/SA_NO3/production_ar1083", 191),
    "NO3_462": ("snlo-s1:/data/runs/ar1083/SA_NO3/production_ar1083 (nband_sum scan input optic_hse_nbs462.in), 4 ranks "
                "(mpi_procs in the archived log); archive /root/sulfa-nlo-archive/skdt/s1/ar1083/SA_NO3/production_ar1083", 191),
    "H2PO4": ("msi:/data/runs/ar1083/SA_H2PO4/production_ar1083, optic c038e3cd, 1 rank; archive "
              "/root/sulfa-nlo-archive/msi/ar1083/SA_H2PO4/production_ar1083", 169),
    "ClO4": ("snlo-s4:/data/runs/conv/nb22/SA_ClO4/a8/runs, optic c038e3cd, 1 rank per job; archive "
             "/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs, MD5SUMS.w1", 323),
    "ClO4_1012": ("snlo-s4:/data/runs/conv/nb22/SA_ClO4/a8/runs, optic c038e3cd, 1 rank per job; archive "
                  "/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs, MD5SUMS.w1", 323),
    "ClO4_1518": ("snlo-s4:/data/runs/conv/nb22/SA_ClO4/a8/runs, optic c038e3cd, 1 rank per job; archive "
                  "/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs, MD5SUMS.w2", 331),
    "KDP_a": ("piserver:/data/runs/ar1083/KDP_a_Fdd2/production_ar1083, ARM64 optic f311c739, 1 rank; archive "
              "/root/sulfa-nlo-archive/piserver/ar1083/KDP_a_Fdd2/production_ar1083", 164),
    "KDP_b": ("piserver:/data/runs/ar1083/KDP_b_ice/production_ar1083, ARM64 optic f311c739, 1 rank; archive "
              "/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083", 197),
    "KDP_c": ("piserver ARM64 optic 10.8.3 f311c739, 1 rank, 16 Nov 2026, EVK from piserver:/data/runs/ar1083/ref/KDP_c_midH "
              "(run_meta_optic_hse.txt); archive /root/sulfa-nlo-archive/piserver/ar1083/KDP_c_midH/production_ar1083", None),
    "OB": ("snlo-s8:/data/runs/item36/SA_NO3/optb88_ar1083/optic_hse, optic c038e3cd, 6 ranks; archive "
           "/root/sulfa-nlo-archive/skdt/s8/item36/final/item36/SA_NO3/optb88_ar1083/optic_hse", 560),
    "OB_462": ("O3: snlo-s8:/data/runs/item36/SA_NO3/optb88_ar1083/optic_hse_nbs462, 4 ranks; archive "
               "/root/sulfa-nlo-archive/skdt/s8/item36/final/item36/SA_NO3/optb88_ar1083/optic_hse_nbs462", 613),
    "OB_693": ("O4: piserver ARM64 optic 10.8.3 f311c739, 1 rank; archive /root/sulfa-nlo-archive/piserver/item36_g8/"
               "o4_nbs693", None),
}
for k, (o, n) in ORIGIN.items():         # the run directory part must appear in the cited row's source_file
    if n is not None and o.split(",")[0].split(" (")[0].replace("O3: ", "") not in ROW[n][5]:
        stop(f"origin of {k} not in the source_file of L{n}")


def src(k):
    p = V["inputs"][k]["path"]
    return f"{p} (md5 {cite(p)}; {ORIGIN[k][0]})"


def srcs(*ks):
    return "; ".join(src(k) for k in ks)


NAME = {"NO3": "SA_NO3", "H2PO4": "SA_H2PO4", "ClO4": "SA_ClO4", "KDP_a": "KDP_a_Fdd2", "KDP_b": "KDP_b_ice",
        "KDP_c": "KDP_c_midH", "OB": "SA_NO3"}
FRAME = {"NO3": "calculation frame x||a, y||b, z = x cross y (Cc, point group m)",
         "H2PO4": "calculation frame x||a, y||b, z = x cross y (Pc, point group m)",
         "ClO4": "calculation frame x||a, y||b, z = x cross y (P2_1, point group 2)",
         "KDP_a_O": "KDP_a Fdd2 calculation frame x||a_o, y||b_o, z||c (point group mm2)",
         "KDP_a_T": ("KDP tetragonal frame = R x Fdd2 calculation frame, R = structures/ordered/kdp_models.json "
                     "rotation_to_tetragonal_frame (rows x_t = (1,-1,0)/sqrt2, y_t = (1,1,0)/sqrt2, z_t = (0,0,1) in "
                     "the Fdd2 frame; theta_deg -45: the tetragonal axes are the Fdd2 axes turned by -45 deg about +c; "
                     "as a matrix acting on components, v_t = R v_o, R = Rz(+45 deg), the '45 deg about c' of L164)"),
         "KDP_b": "KDP tetragonal frame = calculation frame (P2_12_12_1 ice-rule model)",
         "KDP_c": "KDP tetragonal frame x||a y||b z||c (I-42d)"}
FRAME["OB"] = FRAME["NO3"]
KFR = {"KDP_a": "KDP tetragonal frame = R x Fdd2 calculation frame (structures/ordered/kdp_models.json)",
       "KDP_b": FRAME["KDP_b"]}
COMPS = {"m": ["d11", "d12", "d13", "d15", "d24", "d26", "d31", "d32", "d33", "d35"],
         "2": ["d14", "d16", "d21", "d22", "d23", "d25", "d34", "d36"],
         "mm2": ["d15", "d24", "d31", "d32", "d33"], "222": ["d14", "d25", "d36"]}
TETC = ["d14", "d15", "d24", "d25", "d31", "d32", "d33", "d36"]
BAND = {"NO3": "band check MET over 462 -> 924 (L191 +2.41 % at 1064 nm); the largest component changes with the band "
               "count (d12 at 462, d33 at 693, d11 at 924 bands; L191 note)",
        "H2PO4": "band check MET over 506 -> 1012 (L196 +4.05 % at 1064 nm; band extension 1012 -> 1288 -1.04 %, L242)",
        "ClO4": (f"band trend of max|d| at 1064 nm {S['ClO4_1012']['points']['1064']['max_abs_d']:.4f} / "
                 f"{S['ClO4_1518']['points']['1064']['max_abs_d']:.4f} / {S['ClO4']['points']['1064']['max_abs_d']:.4f} pm/V at "
                 "nband_sum 1012 / 1518 / 2024 (rows max_abs_d_1064nm_nbs1012_a8_ar1083, L331, L323)"),
        "KDP_a": "band convergence not tested on the 10.8.3 route (nband_sum 440 = F11 from the route-R KDP_c band test, "
                 "L57/L68)",
        "KDP_b": "band convergence not tested on the 10.8.3 route (nband_sum 880 = F11 from the route-R KDP_c band test; "
                 "L197 note)"}
# the band caveat of the KDP reference, in every ratio row (VERIFY.md minor note 3)
KBAND = {"KDP_a": "KDP reference KDP_a_Fdd2: " + BAND["KDP_a"], "KDP_b": "KDP reference KDP_b_ice: " + BAND["KDP_b"]}
_n7 =S["NO3"]["points"]["1064"]
D7 = (f"D-7 ({DEF} md5 {cite(DEF)}): quote d11 and d33 together, 1.5 % apart (|d11| {_n7['abs_d']['d11']:.4f}, |d33| "
      f"{_n7['abs_d']['d33']:.4f} pm/V as complex moduli; Re d11 {_n7['d']['d11'][0]:.4f}, Re d33 {_n7['d']['d33'][0]:.4f}; "
      "D-7 prints 0.9578 (|d11|) with 0.9431 (Re d33))")
KLEIN = {"NO3": "Kleinman spread at the lowest omega 29.6 % (L186; an uncertainty)",
         "H2PO4": "Kleinman spread at the lowest omega 57.9 % (L175; an uncertainty)",
         "ClO4": "Kleinman spread at the lowest omega 107.8 % (L329; an uncertainty)"}
OF_RECORD = {"NO3": (180, "SA_NO3", "max_abs_d_1064nm_production_ar1083"),
             "H2PO4": (169, "SA_H2PO4", "max_abs_d_1064nm_production_ar1083"),
             "ClO4": (323, "SA_ClO4", "max_abs_d_1064nm_a8_ar1083"),
             "KDP_a": (164, "KDP_a_Fdd2", "d36_1064nm_production_ar1083"),
             "KDP_b": (197, "KDP_b_ice", "d36_1064nm_production_ar1083")}
for k, (n, s_, q_) in OF_RECORD.items():
    L(n, s_, q_)
L(166, "KDP_a_Fdd2", "d36_lowest_omega_production_ar1083")
L(199, "KDP_b_ice", "d36_lowest_omega_production_ar1083")
L(191, "SA_NO3", "nband_sum_scan_rel_change_max_abs_d_1064nm_ar1083", "2.41")
L(196, "SA_H2PO4", "nband_sum_scan_rel_change_max_abs_d_1064nm_ar1083", "4.05")
L(322, "SA_ClO4", "nband_sum_scan_rel_change_max_abs_d_1064nm_a8_ar1083", "19.15")
L(186, "SA_NO3", "Kleinman_spread_lowest_omega_production_ar1083", "29.6")
L(242, "SA_H2PO4", "nband_sum_rel_change_max_abs_d_1064nm_nb14_1012_1288_ar1083", "-1.04")
L(175, "SA_H2PO4", "Kleinman_spread_lowest_omega_production_ar1083", "57.9")
L(329, "SA_ClO4", "Kleinman_spread_lowest_omega_a8_ar1083", "107.8")
L(187, "SA_NO3", "powder_SHG_x_KDP_1064nm_production_ar1083", "6.00")
L(203, "SA_NO3", "powder_SHG_x_KDP_b_1064nm_production_ar1083", "6.38")
L(204, "SA_NO3", "max_abs_d_over_KDP_b_d36_1064nm_production_ar1083", "2.288")
L(205, "SA_H2PO4", "max_abs_d_over_KDP_b_d36_1064nm_production_ar1083", "2.036")
L(192, "SA_NO3", "powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_ar1083", "1.14")
L(331, "SA_ClO4", "max_abs_d_1064nm_nbs1518_a8_ar1083", "0.2081")
L(560, "SA_NO3", "max_abs_d_1064nm_optB88geom_ar1083", "1.0317")
L(559, "SA_NO3", "Re_d_1064nm_d11_d12_d13_d15_d24_d26_d31_d32_d33_d35_optB88geom_ar1083")
L(572, "SA_NO3", "powder_SHG_x_KDP_1064nm_optB88geom_ar1083", "6.44")
L(573, "SA_NO3", "powder_SHG_x_KDP_b_1064nm_optB88geom_ar1083", "6.85")
L(574, "SA_NO3", "powder_SHG_PM_x_KDP_a_1064nm_IPA_optB88geom_ar1083", "0.734")
L(613, "SA_NO3", "nband_sum_scan_rel_change_max_abs_d_1064nm_optB88geom_ar1083", "5.19")
L(215, "SA_NO3", "powder_SHG_PM_x_KDP_a_1064nm_LF_static_mul_ar1083", "0.805")
L(188, "SA_NO3", "powder_SHG_x_KDP_measured", "2.5")
L(221, "KDP_c_midH", "Delta_n_static_DFPT_hse")
L(262, "KDP_c_midH", "d36_lowest_omega_expedge_RAR2", "0.4905")
L(149, "all", "note_optic_finite_frequency_SHG_normalisation")


def lot_of(n):
    """level_of_theory of row L<n> with the geometry label of results/ERRATA.md applied"""
    t = ROW[n][4]
    if "PBE+D3(BJ) vc-relaxed geometry" in t:
        t = t.replace("PBE+D3(BJ) vc-relaxed geometry", GEOM_FIX)
    if "vc-relax" in t:
        stop(f"'vc-relax' left in the level_of_theory of L{n}")
    return t


def fmt(x, nd):
    s = f"{x:.{nd}f}"
    return s[1:] if s.startswith("-") and float(s) == 0.0 else s


def sc_of(k):
    return S[k]["scissor_Ha"]


def nb_of(k):
    return S[k]["nband_sum"]


ROWS = []


def row(system, quantity, value, unit, lot, source, note, fields):
    if system == "SA_ClO4" and (not note.startswith("NOT BAND-CONVERGED (option A, Anantha 25 Nov 2026") or
                                note.count("NOT BAND-CONVERGED") != 1):
        stop(f"{quantity}: SA_ClO4 note must start with the option-A flag, once")
    if (system, quantity) in HAVE:
        stop(f"({system}, {quantity}) already in summary.csv L1-L{N_OF_RECORD}")
    if any((r["system"], r["quantity"]) == (system, quantity) for r in ROWS):
        stop(f"duplicate candidate {system} {quantity}")
    for bad in ("vc-relax", "[PENDING", "\n", "\r", "{", "}"):
        if bad in lot + source + note:
            stop(f"{quantity}: '{bad}' in a text field")
    ROWS.append(dict(system=system, quantity=quantity, value=value, unit=unit, lot=lot, source=source, note=note,
                     fields=fields))


def imax_d(d, comps):
    c = max(comps, key=lambda c: abs(d[c][1]))
    return f"largest |Im d| {abs(d[c][1]):.4f} pm/V ({c})"


def imax(k, pt, comps):
    return imax_d(S[k]["points"][pt]["d"], comps)


# ================================================================ A. go/no-go DERIVED cells
PROT2 = "ABINIT 10.8.3 optic (IPA), do_antiresonant .FALSE., SHG = (R+AR)/2"
POWDER_F = ("powder formula scripts/optics_tools.py powder(): <d_par^2> over 40,000 field directions (Fibonacci sphere) of "
            "the full Re d tensor (non-phase-matched powder d_eff^2), called as scripts/gonogo_table.py powder_par()")


def lot_pair(s, k, what):
    return (f"{NAME[s]} and {NAME[k]} on the same protocol: {PROT2}; NC HSE scissors {sc_of(s)} / {sc_of(k)} Ha; "
            f"nband_sum {nb_of(s)} / {nb_of(k)}; {what}")


def ratio_row(s, k, suffix, cell_printed, extra_note):
    e = R_[f"{s}/{k}"]
    kk = "a" if k == "KDP_a" else "b"
    q = f"max_abs_d_over_KDP_{kk}_d36_1064nm_{suffix}"
    n_s, n_k = OF_RECORD[s][0], OF_RECORD[k][0]
    rr = float(ROW[n_s][2]) / float(ROW[n_k][2])
    v = fmt(e["1064"]["max_abs_d_over_d36"], 3)
    if cell_printed is not None and v != cell_printed:
        stop(f"{q}: {v} differs from the printed go/no-go cell {cell_printed}")
    lot = lot_pair(s, k, f"max|d| (modulus of the complex d, {NAME[s]} {FRAME[s]}) / |Re d36| of {NAME[k]} ({KFR[k]}) "
                         "at 1064 nm")
    note = (f"{S21}. max|d|({NAME[s]}) / |Re d36_t|({NAME[k]}) at 1064 nm = {e['1064']['max_abs_d']:.6f} "
            f"({e['1064']['max_abs_d_component']}) / {e['1064']['d36']:.6f} = {e['1064']['max_abs_d_over_d36']:.5f} "
            f"(JSON fields results[0].chi2.at['1064'].max_abs_d_pm_V and .kdp.d36_t[0]); from the rounded rows "
            f"L{n_s} {ROW[n_s][2]} / L{n_k} {ROW[n_k][2]} = {rr:.5f} (same at 3 decimals); 1550 nm "
            f"{fmt(e['1550']['max_abs_d_over_d36'], 3)}, lowest omega {fmt(e['static']['max_abs_d_over_d36'], 3)} (same "
            f"files and point); {extra_note}; {KBAND[k]}; {GEN}")
    if s == "ClO4":
        note = NOTCONV + "; " + note
    row(NAME[s], q, v, "x KDP", lot, srcs(s, k), note,
        {"value": f"ratios['{s}/{k}']['1064']['max_abs_d_over_d36']",
         "note": [f"ratios['{s}/{k}'][pt]" for pt in ("1064", "1550", "static")]})


GCELL = f"{GON} md5 {cite(GON)}, section 2"
RULE = ("proceed rule '>= 0.3 x KDP' (HANDOVER.md go/no-go; D7: both ordered KDP models; judged on powder SHG, "
        "decision Q4, GONOGO_TABLE.md lines 87-89 and 130)")
Q4 = ("max|d| / d36 is printed for information (decision Q4: the '>= 0.3 x KDP' proceed rule is judged on powder SHG; "
      "GONOGO_TABLE.md line 130)")
ratio_row("NO3", "KDP_a", "production_ar1083", "2.390",
          f"replaces the go/no-go cell 'max|d| / d36 KDP (a)' of SA_NO3 (DERIVED, printed 2.390; {GCELL}) and the "
          f"ratio in the note of L180 (2.390); vs KDP_b_ice: row L204 (2.288); {Q4}; "
          f"{BAND['NO3']}; {KLEIN['NO3']}; {D7}")
ratio_row("H2PO4", "KDP_a", "production_ar1083", "2.126",
          f"replaces the go/no-go cell 'max|d| / d36 KDP (a)' of SA_H2PO4 (DERIVED, printed 2.126; {GCELL}) and the "
          f"ratio in the notes of L169 and L205 (2.126); vs KDP_b_ice: row L205 (2.036); {Q4}; {BAND['H2PO4']}; "
          f"{KLEIN['H2PO4']}")
for k, printed, other in (("KDP_a", "0.558", "vs KDP_b_ice 0.534 (max_abs_d_over_KDP_b_d36_1064nm_a8_ar1083)"),
                          ("KDP_b", "0.534", "vs KDP_a_Fdd2 0.558 (max_abs_d_over_KDP_a_d36_1064nm_a8_ar1083)")):
    kk = k[-1]
    t = R_[f"ClO4_1012/{k}"]["1064"]["max_abs_d_over_d36"], R_[f"ClO4_1518/{k}"]["1064"]["max_abs_d_over_d36"]
    ratio_row("ClO4", k, "a8_ar1083", printed,
              f"replaces the go/no-go cell 'max|d| / d36 KDP ({kk})' of SA_ClO4 (DERIVED, printed {printed} "
              f"(not band-converged); {GCELL}); {other}; band trend of this ratio at nband_sum 1012 / 1518 / 2024 "
              f"(same EVKs, {V['inputs']['ClO4_1012']['path']} md5 {cite(V['inputs']['ClO4_1012']['path'])}, "
              f"{V['inputs']['ClO4_1518']['path']} md5 {cite(V['inputs']['ClO4_1518']['path'])}): {t[0]:.3f} / "
              f"{t[1]:.3f} / {R_['ClO4/' + k]['1064']['max_abs_d_over_d36']:.3f}; {Q4}; "
              f"{KLEIN['ClO4']}")


def powder_row(s, k, suffix, printed, extra_note):
    e = R_[f"{s}/{k}"]["1064"]
    q = f"powder_SHG_x_KDP{'_b' if k == 'KDP_b' else ''}_1064nm_{suffix}"
    v = fmt(e["powder_ratio"], 3)
    if printed is not None and v != printed:
        stop(f"{q}: {v} differs from the printed go/no-go cell {printed}")
    lot = lot_pair(s, k, f"{POWDER_F}; ratio = <d_par^2>({NAME[s]}) / <d_par^2>({NAME[k]}) at 1064 nm; rotation-"
                         "invariant (each tensor in its own calculation frame)")
    note = (f"{S21}. <d_par^2> {NAME[s]} {e['powder_par_salt']:.6f} / {NAME[k]} {e['powder_par_kdp']:.6f} (pm/V)^2 = "
            f"{e['powder_ratio']:.5f} (non-phase-matched); with Im d {e['powder_ratio_with_Im']:.3f}; <d_perp^2> ratio "
            f"{e['perp_ratio']:.3f}; 1550 nm {R_[s + '/' + k]['1550']['powder_ratio']:.3f}, lowest omega "
            f"{R_[s + '/' + k]['static']['powder_ratio']:.3f}; exact pairing-sum average (2|D|^2 + 3|t|^2)/35 agrees "
            f"at 3 decimals (independent check); 3 decimals as the go/no-go cell (rows L187/L203 use 2); {extra_note}; "
            f"{KBAND[k]}; {GEN}")
    if s == "ClO4":
        note = NOTCONV + "; " + note
    row(NAME[s], q, v, "x KDP", lot, srcs(s, k), note,
        {"value": f"ratios['{s}/{k}']['1064']['powder_ratio']", "note": [f"ratios['{s}/{k}'][pt]" for pt in ("1064", "1550", "static")]})


powder_row("H2PO4", "KDP_a", "production_ar1083", "2.341",
           f"replaces the go/no-go cell 'powder SHG x KDP (a)' of SA_H2PO4 (DERIVED, printed 2.341; {GCELL}) and the "
           f"value 2.341 in the note of L205; equals validation/optic1083/p6/kdpb_benchmarks.json powder_ratio "
           f"(md5 {cite('validation/optic1083/p6/kdpb_benchmarks.json')}) to 1e-14; {RULE} vs KDP_a_Fdd2: met (2.341 >= 0.3); "
           f"{BAND['H2PO4']}; {KLEIN['H2PO4']}; IPA, no local fields")
powder_row("H2PO4", "KDP_b", "production_ar1083", "2.490",
           f"replaces the go/no-go cell 'powder SHG x KDP (b)' of SA_H2PO4 (DERIVED, printed 2.490; {GCELL}) and the "
           f"value 2.490 in the note of L205; equals kdpb_benchmarks.json powder_ratio to 1e-14; {RULE} vs KDP_b_ice: met "
           f"(2.490 >= 0.3); {BAND['H2PO4']}; IPA, no local fields")
for k, printed in (("KDP_a", "0.236"), ("KDP_b", "0.251")):
    kk = k[-1]
    powder_row("ClO4", k, "a8_ar1083", printed,
               f"replaces the go/no-go cell 'powder SHG x KDP ({kk})' of SA_ClO4 (DERIVED, printed {printed} "
               f"(not band-converged); {GCELL}); the powder ratio moves more than max|d| with the band count: "
               f"{R_['ClO4_1012/' + k]['1064']['powder_ratio']:.3f} / {R_['ClO4_1518/' + k]['1064']['powder_ratio']:.3f} / "
               f"{R_['ClO4/' + k]['1064']['powder_ratio']:.3f} at nband_sum 1012 / 1518 / 2024, "
               f"{ST['ClO4_powder_1012_2024'][k]['1064']['rel_pct']:.2f} % over 1012 -> 2024 relative to 2024 (row "
               f"powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_a8_ar1083); {RULE} vs {NAME[k]}: NOT met ({printed} < 0.3; "
               f"GONOGO_TABLE.md line 88) at each of the three band counts, while the ratio still rises with the band "
               f"count; {KLEIN['ClO4']}; IPA, no local fields")

for k, q_suffix, printed, ln in (("KDP_a", "production_ar1083", "0.2494", 32), ("KDP_b", "production_ar1083", "0.2419", 33),
                                 ("NO3", "production_ar1083", "0.6109", 35), ("H2PO4", "production_ar1083", "0.3816", 36),
                                 ("ClO4", "a8_ar1083", "0.1212", 37)):
    p = S[k]["points"]
    v = fmt(p["1064"]["d_eff_rms_par"], 4)
    if v != printed:
        stop(f"d_eff_rms {k}: {v} vs printed {printed}")
    n = OF_RECORD[k][0]
    frame = FRAME["KDP_a_O"] if k == "KDP_a" else FRAME[k]
    lot = (f"{lot_of(n)}; d_eff,rms = sqrt(<d_par^2>) at 1064 nm, {POWDER_F}; rotation-invariant (tensor in its own "
           f"frame: {frame})")
    extra = ""
    if k == "NO3":
        extra = "; the 'rms 0.611 / 0.249' of the L187 note (SA_NO3 / KDP_a)"
    if k == "KDP_a":
        extra = (f"; includes the proton-ordering polar components (d31_t, d15_t, d33_t: "
                 f"{100 * TET['1064']['polar_share_of_powder_par']:.1f} % of <d_par^2>, as the L187 note)")
    note = (f"{S21}. d_eff,rms = sqrt(<d_par^2>) = sqrt({p['1064']['powder_par']:.6f}) pm/V (Re d; with Im d "
            f"{p['1064']['powder_par_with_Im'] ** 0.5:.4f}); 1550 nm {p['1550']['d_eff_rms_par']:.4f}, lowest omega "
            f"{p['static']['d_eff_rms_par']:.4f}; its square <d_par^2> enters the powder SHG x KDP ratios; replaces the "
            f"'d_eff,rms (pm/V)' column of the go/no-go table (printed {printed} (D); {GON} line {ln}){extra}; "
            f"{BAND[k]}; tensor source = the row of record L{n} ({ROW[n][1]}); {GEN}")
    if k == "ClO4":
        note = NOTCONV + "; " + note
    row(OF_RECORD[k][1], f"d_eff_rms_par_powder_1064nm_{q_suffix}", v, "pm/V", lot, src(k), note,
        {"value": f"sources['{k}']['points']['1064']['d_eff_rms_par']", "note": [f"sources['{k}']['points'][pt]" for pt in ("1064", "1550", "static")]})

# ================================================================ B. full production d tensors
# ---- component-level caveats of the salt tensor rows (VERIFY.md section 6: fix 1, SA_H2PO4, and its two
# recommendations, SA_NO3 and SA_ClO4). The band checks of record (L191, L196, L322) are judged on max|d|, while these
# rows publish single components. Measure of those notes, reproduced here at 1064 nm against their printed text:
# |Re d_c(b) - Re d_c(a)| / max|d|(b), b = the larger nband_sum, same photon energy; sign change = Re d_c(a) Re d_c(b) < 0.
PTX = {"1064": "1064 nm", "1550": "1550 nm", "static": "the lowest omega"}
H2D = "results/stage3/SA_H2PO4/production_ar1083/"
H2X = {"nbs506": (H2D + "optic_hse_nbs506_analysis.json", 506, S["H2PO4"]["scissor_Ha"]),
       "m300": (H2D + "optic_hse_minus300meV_analysis.json", 1012, 0.0339012),
       "p300": (H2D + "optic_hse_plus300meV_analysis.json", 1012, 0.0559508)}
H2J = {}
for key, (rel, nb, sc) in H2X.items():
    cite(rel)
    with open(os.path.join(ROOT, rel)) as fh:
        H2J[key] = json.load(fh)["results"][0]
    op, c2 = H2J[key]["optic_parameters"], H2J[key]["chi2"]
    if (H2J[key]["system"]["name"] != "SA_H2PO4" or op["nband_sum"] != nb or op["scissor"] != sc
            or op["do_antiresonant"] is not False or c2["chi_scale"] != 0.5 or c2["route"] != "(R+AR)/2"
            or H2J[key]["shg_normalisation"]["optic_version"] != "10.8.3"):
        stop(f"{rel}: not the expected SA_H2PO4 10.8.3 (R+AR)/2 run (nband_sum {nb}, scissor {sc} Ha)")


def h2d(key, pt):
    c2 = H2J[key]["chi2"]
    blk = c2["static"] if pt == "static" else c2["at"][pt]
    if abs(blk["E_eV"] - S["H2PO4"]["points"][pt]["E_eV"]) > 1e-9:
        stop(f"SA_H2PO4 {key} {pt}: photon energy differs from the production file")
    return blk["d_pm_V"]


def moves(da, db, mb, comps):
    mv = {c: 100 * abs(db[c][0] - da[c][0]) / mb for c in comps}
    return max(comps, key=lambda c: mv[c]), mv, [c for c in comps if da[c][0] * db[c][0] < 0]


def flips_txt(fl, da, db):
    if not fl:
        return "no sign change"
    return "sign change " + ", ".join(f"Re {c} {da[c][0]:.4f} -> {db[c][0]:.4f} pm/V" for c in fl)


COMPCAV = {}
PTS3 = ("1064", "1550", "static")
# SA_NO3: 462 -> 924 and 693 -> 924 (scan files of shg_values.json); L191 note
f462, f693 = V["inputs"]["NO3_462"]["path"], V["inputs"]["NO3_693"]["path"]
NM = {}
for pt in PTS3:
    db, mb = S["NO3"]["points"][pt]["d"], S["NO3"]["points"][pt]["max_abs_d"]
    NM[pt] = (moves(S["NO3_462"]["points"][pt]["d"], db, mb, COMPS["m"]),
              moves(S["NO3_693"]["points"][pt]["d"], db, mb, COMPS["m"]))
(t4, m4, fl4), (t6, m6, fl6) = NM["1064"]
if (f"462 -> 924 components change by up to {m4[t4]:.1f} % of max|d| ({t4}, 1064 nm; d13 {m4['d13']:.1f} %, d11 "
        f"{m4['d11']:.1f} %), no sign change" not in ROW[191][8] or fl4
        or f"{t6} still moves {m6[t6]:.1f} % of max|d|" not in ROW[191][8]):
    stop("SA_NO3 component changes at 1064 nm differ from the L191 note")
for pt in PTS3:
    (a4, b4, c4), (a6, b6, c6) = NM[pt]
    db = S["NO3"]["points"][pt]["d"]
    COMPCAV[("NO3", pt)] = (
        f"component caveat (the band check is on max|d|; single components are less settled): |Re d(924) - Re d(n)| / "
        f"max|d|(924) at {PTX[pt]} reaches {b4[a4]:.1f} % for n = 462 ({a4}; "
        f"{flips_txt(c4, S['NO3_462']['points'][pt]['d'], db)}) and {b6[a6]:.1f} % for n = 693 ({a6}; "
        f"{flips_txt(c6, S['NO3_693']['points'][pt]['d'], db)}) ({f462} md5 {cite(f462)}, {f693} md5 {cite(f693)}; "
        f"L191 note at 1064 nm: {m4[t4]:.1f} % and {m6[t6]:.1f} %, both {t4})")
# SA_ClO4: 1012 -> 2024 (A8 scan file of shg_values.json); L322 note
f1012 = V["inputs"]["ClO4_1012"]["path"]
for pt in PTS3:
    da, db, mb = S["ClO4_1012"]["points"][pt]["d"], S["ClO4"]["points"][pt]["d"], S["ClO4"]["points"][pt]["max_abs_d"]
    t, mv, fl = moves(da, db, mb, COMPS["2"])
    own_pct = 100 * abs(db[t][0] - da[t][0]) / abs(db[t][0])
    if pt == "1064":
        lst = ", ".join(f"{c} {mv[c]:.1f}" for c in sorted(COMPS["2"], key=lambda c: -mv[c]))
        if fl or (f"1012 -> 2024 components (% of max|d| at 2024, 1064 nm): {lst}; no sign change" not in ROW[322][8]):
            stop("SA_ClO4 component changes at 1064 nm differ from the L322 note")
        if t != "d21" or f"{own_pct:.1f}" != "43.9":
            stop("SA_ClO4 d21 change (VERIFY.md: 24.2 % of max|d|, 43.9 % of d21)")
    COMPCAV[("ClO4", pt)] = (
        f"component caveat: single components move more than max|d| "
        f"({ST['ClO4_maxd_1012_2024'][pt]['rel_pct']:+.2f} % at {PTX[pt]}): 1012 -> 2024 {t} changes by {mv[t]:.1f} % of "
        f"max|d|(2024), i.e. {own_pct:.1f} % of |Re {t}| itself ({flips_txt(fl, da, db)}; |Re d(2024) - Re d(1012)| / "
        f"max|d|(2024), {f1012} md5 {cite(f1012)}); L322 note at 1064 nm: d21 24.2, d22 19.1, d23 14.1 % of max|d|")
# SA_H2PO4: 506 -> 1012 and the -/+0.3 eV scissor runs (repository JSONs, md5 cited); L196, L195, L242 notes
T196 = "Re d33 changes sign at the static point and 1550 nm"
T242 = "every component <= 4.8 % of max|d| (d31 +0.4106 -> +0.4514)"
if T196 not in ROW[196][8] or T242 not in ROW[242][8]:
    stop("L196 / L242 note text")
L(195, "SA_H2PO4", "max_abs_d_1064nm_scissor_sensitivity_production_ar1083", "+11.2/-9.5")
for pt in PTS3:
    db, mb = S["H2PO4"]["points"][pt]["d"], S["H2PO4"]["points"][pt]["max_abs_d"]
    da = h2d("nbs506", pt)
    t, mv, fl = moves(da, db, mb, COMPS["m"])
    sm, s0, sp = h2d("m300", pt)["d33"][0], db["d33"][0], h2d("p300", pt)["d33"][0]
    sflip = len({x > 0 for x in (sm, s0, sp)}) > 1
    if pt == "1064":
        if fl or (f"506 -> 1012 components change by up to {mv[t]:.1f} % of max|d| ({t}, 1064 nm; d33 {mv['d33']:.1f} %, "
                  f"d24 {mv['d24']:.1f} %, d13 {mv['d13']:.1f} %; Re d32(1064) -0.2736 / {da['d32'][0]:.4f} / "
                  f"{db['d32'][0]:.4f}, not monotonic)" not in ROW[196][8]):
            stop("SA_H2PO4 component changes at 1064 nm differ from the L196 note")
        if (not sflip or f"Re d33 (smallest component) changes sign between -0.3 and +0.3 eV ({sm:.4f} / {s0:.4f} / "
                         f"{sp:+.4f} at 1064 nm)" not in ROW[195][8]):
            stop("SA_H2PO4 Re d33 scissor values at 1064 nm differ from the L195 note")
    elif fl != ["d33"]:
        stop(f"SA_H2PO4 {pt}: sign changes {fl}, the L196 note says Re d33 at 1550 nm and static")
    COMPCAV[("H2PO4", pt)] = (
        f"component caveat (the band check is on max|d| only; single components are less settled): 506 -> 1012 at "
        f"{PTX[pt]} the components change by up to {mv[t]:.1f} % of max|d|(1012) ({t}; d33 {mv['d33']:.1f} %; "
        f"{flips_txt(fl, da, db)}; |Re d(1012) - Re d(506)| / max|d|(1012), {H2X['nbs506'][0]} md5 "
        f"{cite(H2X['nbs506'][0])}); L196 note: up to 30.3 % at 1064 nm (d32; d33 20.1 %; Re d32(1064) -0.2736 / -0.4437 "
        f"/ -0.1854 at 253 / 506 / 1012 bands, not monotonic) and {T196}; scissor: Re d33 at -0.3 / 0 / +0.3 eV "
        f"{sm:.4f} / {s0:.4f} / {sp:.4f} pm/V at {PTX[pt]} ({'sign change' if sflip else 'no sign change'}; "
        f"{H2X['m300'][0]} md5 {cite(H2X['m300'][0])}, {H2X['p300'][0]} md5 {cite(H2X['p300'][0])}; L195 note: Re d33, "
        f"the smallest component, changes sign between -0.3 and +0.3 eV at 1064 nm); beyond 1012 bands (1012 -> 1288 on "
        f"the nb14 EVK, 1064 nm): {T242} (L242 note); quote d32 and d33 (size, and the sign of d33) as unsettled")

PT_TXT ={"1064": "1064 nm (hbar omega 1.16527 eV)", "1550": "1550 nm (hbar omega 0.79990 eV)",
          "static": "the lowest optic energy 0.008163 eV (static)"}
for pt in ("1064", "1550"):
    if f"{S['NO3']['points'][pt]['E_eV']:.5f}" != PT_TXT[pt].split("omega ")[1].split(" eV")[0]:
        stop("photon energies")
FORB = {"m": "d14, d16, d21, d22, d23, d25, d34, d36 are zero by point group m (mirror perpendicular to y; not computed)",
        "2": "d11, d12, d13, d15, d24, d26, d31, d32, d33, d35 are zero by point group 2 (2-fold axis along y; not computed)",
        "mm2": "the other 13 components are zero by point group mm2 (not computed)",
        "222": "the other 15 components are zero by point group 222 (not computed)"}
REC = {"NO3": {"1064": 180, "1550": 181, "static": 182}, "H2PO4": {"1064": 169, "1550": 170, "static": 171},
       "ClO4": {"1064": 323, "1550": 324, "static": 325}, "KDP_a": {"1064": 164, "1550": 165, "static": 166},
       "KDP_b": {"1064": 197, "1550": 198, "static": 199}}
PREV = {("NO3", "1064"): "the note of L180 and of L559",
        ("NO3", "1550"): "the note of L561 (production tensor beside optB88)",
        ("NO3", "static"): "the note of L563 (production tensor beside optB88)",
        ("H2PO4", "1064"): "the note of L169", ("ClO4", "1064"): "the note of L323", ("ClO4", "1550"): "the note of L324",
        ("ClO4", "static"): "the note of L325"}
SUF = {"NO3": "production_ar1083", "H2PO4": "production_ar1083", "ClO4": "a8_ar1083", "KDP_a": "production_ar1083",
       "KDP_b": "production_ar1083"}


def tensor_rows(k, pt, tag, comps, frame_txt, dvals, frame_name, extra):
    """two rows: signed Re d and complex modulus |d| of every allowed component, '/'-joined, 4 decimals (L559 format)"""
    ptag = {"1064": "1064nm", "1550": "1550nm", "static": "lowest_omega"}[pt]
    ctag = "_".join(comps)
    n = REC[k][pt]
    sysname = OF_RECORD[k][1]
    re_v = "/".join(fmt(dvals[c][0], 4) for c in comps)
    ab_v = "/".join(fmt((dvals[c][0] ** 2 + dvals[c][1] ** 2) ** 0.5, 4) for c in comps)
    im_v = "/".join(fmt(dvals[c][1], 4) for c in comps)
    lot = lot_of(n) if lot_of(n).endswith(frame_txt) else f"{lot_of(n)}; this row: {frame_txt}"
    common = (f"{S21}. d_il = chi_ijk/2 in pm/V at {PT_TXT[pt]}, {frame_txt}, order {'/'.join(comps)}; {FORB[extra['pg']]}"
              f"{extra.get('txt', '')}; {BAND[k]}{'; ' + COMPCAV[(k, pt)] if (k, pt) in COMPCAV else ''}"
              f"{'; ' + KLEIN[k] if k in KLEIN else ''}; route note: (R+AR)/2 with "
              f"do_antiresonant .FALSE. (the L149 2/f issue concerns only the superseded 10.0.3 route-R rows); "
              f"row of record L{n} {ROW[n][1]} = {ROW[n][2]}")
    prev = PREV.get((k, pt))
    re_note = (f"{common}; Im d (pm/V, same order) {im_v}; complex modulus in row "
               f"abs_d_{ptag}_{ctag}{tag}_{SUF[k]}; "
               + (f"replaces the Re d list in {prev} (equal at 4 decimals); " if prev else "previously JSON-only; ")
               + GEN)
    ab_note = (f"{common}; |d| = sqrt(Re^2 + Im^2) (D-14: d(lambda) figures plot |d|; {DEF}); signed Re d in row "
               f"Re_d_{ptag}_{ctag}{tag}_{SUF[k]}; {GEN}")
    if k == "ClO4":
        re_note, ab_note = NOTCONV + "; " + re_note, NOTCONV + "; " + ab_note
    fld = f"sources['{k}']['points']['{pt}']['d']" if frame_name != "T" else f"KDP_a_tetragonal['points']['{pt}']['d_t']"
    row(sysname, f"Re_d_{ptag}_{ctag}{tag}_{SUF[k]}", re_v, "pm/V", lot, src(k), re_note, {"value": fld + "[c][0]"})
    row(sysname, f"abs_d_{ptag}_{ctag}{tag}_{SUF[k]}", ab_v, "pm/V", lot, src(k), ab_note, {"value": f"|{fld}[c]|"})


for k in ("NO3", "H2PO4", "ClO4"):
    pg = S[k]["pointgroup"]
    for pt in ("1064", "1550", "static"):
        p = S[k]["points"][pt]
        txt = f"; {imax(k, pt, COMPS[pg])}"
        if k == "NO3" and pt == "1064":
            txt += "; " + D7
        tensor_rows(k, pt, "", COMPS[pg], FRAME[k], p["d"], "O", {"pg": pg, "txt": txt})
for pt in ("1064", "1550", "static"):
    p = S["KDP_a"]["points"][pt]
    tensor_rows("KDP_a", pt, "_Fdd2_frame", COMPS["mm2"], FRAME["KDP_a_O"], p["d"], "O",
                {"pg": "mm2", "txt": f"; {imax('KDP_a', pt, COMPS['mm2'])}; tetragonal-frame form in rows "
                                     "Re_d/abs_d_*_tetragonal_frame_production_ar1083"})
    T = TET[pt]
    tensor_rows("KDP_a", pt, "_tetragonal_frame", TETC, FRAME["KDP_a_T"], T["d_t"], "T",
                {"pg": "mm2", "txt": (
                    f"; {imax_d(T['d_t'], TETC)}; d_t[i,j,k] = R[i,l] R[j,m] R[k,n] d_o[l,m,n] on the complex Fdd2-frame tensor; equal pairs "
                    f"d14 = d25, d15 = d24, d31 = d32 (exact for mm2 rotated by 45 deg; structures/ordered/README.md: "
                    f"d36_t = (d31 - d32)/2, d14_t = (d15 - d24)/2, d31_t = (d31 + d32)/2, d15_t = (d15 + d24)/2, d33_t "
                    f"= d33), equal to the kdp block of the source JSON to {T['max_dev_vs_json_kdp_block']:.1e} pm/V; "
                    f"sign check: the opposite sense (+45 deg axes, R transposed) gives d36_t = "
                    f"{T['d36_opposite_sense'][0]:.4f}, so the stored -45 deg setting is the one with d36_t > 0 (as "
                    f"L164); d14, d25, d36 are the -42m part, d15, d24, d31, d32, d33 the proton-ordering polar part "
                    f"({100 * T['polar_share_of_powder_par']:.1f} % of <d_par^2>)")})
for pt in ("1064", "1550", "static"):
    p = S["KDP_b"]["points"][pt]
    tensor_rows("KDP_b", pt, "", COMPS["222"], FRAME["KDP_b"], p["d"], "O",
                {"pg": "222", "txt": f"; {imax('KDP_b', pt, COMPS['222'])}; d14, d25, d36 independent in 222"})
# exclude the pg-generic forbidden text for the tetragonal KDP_a rows (they list all 8 non-zero components)
for r in ROWS:
    if "_tetragonal_frame_" in r["quantity"]:
        r["note"] = r["note"].replace(FORB["mm2"], "the other 10 components are zero in this frame")

# ================================================================ C. band and protocol trends
for nb, k in (("1012", "ClO4_1012"),):
    p = S[k]["points"]
    v = fmt(p["1064"]["max_abs_d"], 4)
    if v != "0.1807":
        stop("SA_ClO4 nbs1012 max|d|")
    lot = lot_of(323).replace("nband_sum 2024 (22 x nocc 92)", "nband_sum 1012 (11 x nocc 92)")
    if "nband_sum 1012 (11 x nocc 92)" not in lot:
        stop("nbs1012 lot")
    row("SA_ClO4", "max_abs_d_1064nm_nbs1012_a8_ar1083", v, "pm/V", lot, src(k),
        f"{NOTCONV}; band-trend point (with L331 at 1518 and L323 at 2024 bands): max|d| component "
        f"{p['1064']['max_abs_d_component']} (modulus of complex d); 1550 nm {p['1550']['max_abs_d']:.4f}, lowest omega "
        f"{p['static']['max_abs_d']:.4f}; trend 1012 / 1518 / 2024 at 1064 nm {p['1064']['max_abs_d']:.4f} / "
        f"{S['ClO4_1518']['points']['1064']['max_abs_d']:.4f} / {S['ClO4']['points']['1064']['max_abs_d']:.4f}; the "
        f"1012 -> 2024 step {ST['ClO4_maxd_1012_2024']['1064']['rel_pct']:.2f} % is row L322; previously in the notes "
        f"of L322 and L323 only (0.1807); {S21}; {GEN}",
        {"value": f"sources['{k}']['points']['1064']['max_abs_d']"})
for nb, k in (("1012", "ClO4_1012"), ("1518", "ClO4_1518")):
    for ref, printed in (("KDP_a", {"1012": "0.171", "1518": "0.211"}[nb]), ("KDP_b", {"1012": "0.182", "1518": "0.225"}[nb])):
        e = R_[f"{k}/{ref}"]["1064"]
        v = fmt(e["powder_ratio"], 3)
        if v != printed:
            stop(f"SA_ClO4 nbs{nb} powder vs {ref}: {v} vs GONOGO {printed}")
        lot = lot_pair("ClO4", ref, f"{POWDER_F}; ratio = <d_par^2>(SA_ClO4) / <d_par^2>({NAME[ref]}) at 1064 nm; "
                                    "rotation-invariant").replace(f"nband_sum {nb_of('ClO4')} /", f"nband_sum {nb} /")
        q = f"powder_SHG_x_KDP{'_b' if ref == 'KDP_b' else ''}_1064nm_nbs{nb}_a8_ar1083"
        row("SA_ClO4", q, v, "x KDP", lot, srcs(k, ref),
            f"{NOTCONV}; band-trend point of the powder ratio (DECISION_SHG_REPORTING.md: reported as the trend at 1012 / "
            f"1518 / 2024 bands on the same EVKs): <d_par^2> {e['powder_par_salt']:.6f} / {e['powder_par_kdp']:.6f} "
            f"(pm/V)^2 = {e['powder_ratio']:.5f}; trend x {NAME[ref]} {R_['ClO4_1012/' + ref]['1064']['powder_ratio']:.3f}"
            f" / {R_['ClO4_1518/' + ref]['1064']['powder_ratio']:.3f} / {R_['ClO4/' + ref]['1064']['powder_ratio']:.3f} "
            f"(1012 / 1518 / 2024); replaces the go/no-go section-2 trend table value {printed} ({GCELL}); 1550 nm "
            f"{R_[k + '/' + ref]['1550']['powder_ratio']:.3f}, lowest omega {R_[k + '/' + ref]['static']['powder_ratio']:.3f}; "
            f"{KBAND[ref]}; {S21}; {GEN}",
            {"value": f"ratios['{k}/{ref}']['1064']['powder_ratio']"})
st = ST["ClO4_powder_1012_2024"]
row("SA_ClO4", "powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_a8_ar1083", fmt(st["KDP_a"]["1064"]["rel_pct"], 2), "%",
    lot_pair("ClO4", "KDP_a", f"{POWDER_F}; ratio = <d_par^2>(SA_ClO4) / <d_par^2>(KDP_a_Fdd2) at 1064 nm; SA_ClO4 "
                              "nband_sum 1012 and 2024 on the same D2-A2 EVKs, KDP_a nband_sum 440 at both; change "
                              "relative to the 2024-band value").replace("nband_sum 2024 / 440", "nband_sum 1012 -> 2024 / 440"),
    srcs("ClO4_1012", "ClO4", "KDP_a"),
    f"{NOTCONV}; powder ratio 1012 -> 2024: ({st['KDP_a']['1064']['b']:.5f} - {st['KDP_a']['1064']['a']:.5f}) / "
    f"{st['KDP_a']['1064']['b']:.5f} = {st['KDP_a']['1064']['rel_pct']:+.2f} % (convention of L322: relative to the "
    f"larger nband_sum); identical against KDP_b_ice ({st['KDP_b']['1064']['rel_pct']:+.2f} %; the KDP reference is the "
    f"same at every band count); 1550 nm {st['KDP_a']['1550']['rel_pct']:+.2f} %, lowest omega "
    f"{st['KDP_a']['static']['rel_pct']:+.2f} %; steps 1012 -> 1518 {ST['ClO4_powder_1012_1518']['KDP_a']['1064']['rel_pct']:+.2f} "
    f"% and 1518 -> 2024 {ST['ClO4_powder_1518_2024']['KDP_a']['1064']['rel_pct']:+.2f} % (each relative to its larger "
    f"count); larger than the stated band uncertainty of max|d| (L322 19.15 %), so the powder ratio carries its own band "
    f"uncertainty (D-8, {DEF}); 1518 lies between 1012 and 2024 (monotonic); {S21}; {GEN}",
    {"value": "steps['ClO4_powder_1012_2024']['KDP_a']['1064']['rel_pct']"})

PS_F = "reports/item36_20261129/c/g8_evidence/o4_analysis/powder_steps_462_693_924.json"
SC_F = "reports/item36_20261129/c/g8_evidence/o4_analysis/scan_SA_NO3_optb88_462_693_924_steps.json"
cite(PS_F)
cite(SC_F)
st = ST["NO3_powder_693_924"]
row("SA_NO3", "powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_693_924_ar1083", fmt(st["KDP_a"]["1064"]["rel_pct"], 2), "%",
    lot_pair("NO3", "KDP_a", f"{POWDER_F}; ratio = <d_par^2>(SA_NO3) / <d_par^2>(KDP_a_Fdd2) at 1064 nm; SA_NO3 nband_sum "
                             "693 and 924 on the same V2 EVK (scan inputs differ only in nband_sum), KDP_a nband_sum 440 "
                             "at both; change relative to the 924-band value").replace("nband_sum 924 / 440",
                                                                                        "nband_sum 693 -> 924 / 440"),
    srcs("NO3_693", "NO3", "KDP_a"),
    f"band step 693 -> 924 of the production powder ratio: ({st['KDP_a']['1064']['b']:.5f} - "
    f"{st['KDP_a']['1064']['a']:.5f}) / {st['KDP_a']['1064']['b']:.5f} = {st['KDP_a']['1064']['rel_pct']:+.2f} % "
    f"(relative to the larger nband_sum, as L192); identical against KDP_b_ice; 1550 nm {st['KDP_a']['1550']['rel_pct']:+.2f} "
    f"%, lowest omega {st['KDP_a']['static']['rel_pct']:+.2f} %; 462 -> 924 is row L192 "
    f"({ST['NO3_powder_462_924']['KDP_a']['1064']['rel_pct']:+.2f} %); previously in the note of L192 only (-5.17 %); "
    f"equals {PS_F} (md5 {cite(PS_F)}) series production_xKDPa to 1e-10; error-budget caveat: max|d| moves "
    f"{ST['NO3_maxd_693_924']['1064']['rel_pct']:+.2f} % on the same step (L191 note) while the powder ratio moves "
    f"{st['KDP_a']['1064']['rel_pct']:+.2f} %, because the components still move (d12 8.4 % of max|d|, L191 note); "
    f"{S21}; {GEN}",
    {"value": "steps['NO3_powder_693_924']['KDP_a']['1064']['rel_pct']"})
OBNOTE = (f"[Accepted, Anantha ruling G8-A, 1 Dec 2026 ({G8R}, md5 {cite(G8R)}): the optB88 924-band values are "
          "reported; information and error budget only] ITEM 3.6 (optB88-vdW geometry; the KDP reference keeps its "
          "production PBE-D3(BJ) geometry, so ratios to KDP mix geometries)")
OBLOT = ("SA_NO3 optB88-vdW (input_dft 'vdw-df-obk8', no D3) fixed-cell geometry at the X-ray cell (COD 1577091), NC HSE "
         "scissor 0.0600998 Ha (L559)")
for name, q, a_nb in (("OB_powder_462_924", "powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_optB88geom_ar1083", "462"),
                      ("OB_powder_693_924", "powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_693_924_optB88geom_ar1083", "693")):
    st = ST[name]
    a_k = "OB_" + a_nb
    lot = (f"{OBLOT}; KDP_a_Fdd2 production (NC HSE scissor {sc_of('KDP_a')} Ha, nband_sum 440); {PROT2}; {POWDER_F}; "
           f"ratio = <d_par^2>(SA_NO3 optB88) / <d_par^2>(KDP_a_Fdd2) at 1064 nm; SA_NO3 nband_sum {a_nb} and 924 on the "
           "same optB88 EVK files (inputs differ only in nband_sum); change relative to the 924-band value")
    other = ST["OB_powder_693_924" if a_nb == "462" else "OB_powder_462_924"]["KDP_a"]["1064"]["rel_pct"]
    row("SA_NO3", q, fmt(st["KDP_a"]["1064"]["rel_pct"], 2), "%", lot, srcs(a_k, "OB", "KDP_a"),
        f"{OBNOTE}; band step {a_nb} -> 924 of the optB88 powder ratio: ({st['KDP_a']['1064']['b']:.5f} - "
        f"{st['KDP_a']['1064']['a']:.5f}) / {st['KDP_a']['1064']['b']:.5f} = {st['KDP_a']['1064']['rel_pct']:+.2f} % "
        f"(relative to the larger nband_sum, as L192); identical against KDP_b_ice "
        f"({st['KDP_b']['1064']['rel_pct']:+.2f} %); 1550 nm {st['KDP_a']['1550']['rel_pct']:+.2f} %, lowest omega "
        f"{st['KDP_a']['static']['rel_pct']:+.2f} %; {'693' if a_nb == '462' else '462'} -> 924: {other:+.2f} %; "
        f"production on the same steps: 462 -> 924 {ST['NO3_powder_462_924']['KDP_a']['1064']['rel_pct']:+.2f} % (L192), "
        f"693 -> 924 {ST['NO3_powder_693_924']['KDP_a']['1064']['rel_pct']:+.2f} %; equals {PS_F} (md5 {cite(PS_F)}) "
        f"series optB88_xKDPa and optB88_xKDPb to 1e-10; previously only in that file; {S21}; {GEN}",
        {"value": f"steps['{name}']['KDP_a']['1064']['rel_pct']"})
for pt, ptag in (("1064", "1064nm"), ("1550", "1550nm"), ("static", "lowest_omega")):
    st = ST["OB_maxd_693_924"][pt]
    lot = (f"{OBLOT}; {PROT2}; max|d| (modulus of complex d, {FRAME['OB']}) at nband_sum 693 (O4) and 924 (O1), same "
           "optB88 EVK files, inputs differ only in nband_sum; change = (max|d|_924 - max|d|_693)/max|d|_924 (the "
           "convention of validation/optic1083/reruns/scan_doubling.py, as L613)")
    printed = {"1064": "0.56", "1550": "0.66", "static": "0.75"}[pt]
    v = fmt(st["rel_pct"], 2)
    if v != printed:
        stop(f"G8 693->924 {pt}: {v} vs {printed}")
    hits = [n for n in range(1, N_OF_RECORD + 1) if f"+{printed} %" in ROW[n][8]]
    if not hits or 613 not in hits:
        stop(f"+{printed} % not found in the item-3.6 notes")
    prod = ST["NO3_maxd_693_924"][pt]["rel_pct"]
    if f"{prod:+.2f}" != {"1064": "-0.06", "1550": "+0.70", "static": "+1.05"}[pt]:
        stop(f"production 693->924 max|d| step {pt} differs from the L191 note")
    q462 = f"nband_sum_scan_rel_change_max_abs_d_{ptag}_optB88geom_ar1083"
    r462 = [ROW[n] for n in range(1, N_OF_RECORD + 1) if ROW[n][:2] == ["SA_NO3", q462]]
    if len(r462) != 1 or r462[0][2] != fmt(ST["OB_maxd_462_924"][pt]["rel_pct"], 2):
        stop(f"{q462}: not one row with the value {ST['OB_maxd_462_924'][pt]['rel_pct']:.2f}")
    row("SA_NO3", f"nband_sum_scan_rel_change_max_abs_d_{ptag}_693_924_optB88geom_ar1083", v, "%", lot,
        srcs("OB_693", "OB"),
        f"{OBNOTE}; the step on which ruling G8-A accepts the 924-band values: max|d| {st['a']:.4f} ({st['comp_a']}) at "
        f"693 -> {st['b']:.4f} ({st['comp_b']}) at 924 bands, {st['rel_pct']:+.2f} %; replaces the '+{printed} %' "
        f"quoted (ruling G8-A text) in the notes of {len(hits)} rows L{hits[0]}-L{hits[-1]}; equals {SC_F} (md5 {cite(SC_F)}) steps 693 -> 924 rel_change to 1e-12; "
        f"462 -> 924 is row nband_sum_scan_rel_change_max_abs_d_{ptag}_optB88geom_ar1083 "
        f"({ST['OB_maxd_462_924'][pt]['rel_pct']:+.2f} %); production 693 -> 924 on the same point "
        f"{ST['NO3_maxd_693_924'][pt]['rel_pct']:+.2f} % (L191 note); {S21}; {GEN}",
        {"value": f"steps['OB_maxd_693_924']['{pt}']['rel_pct']"})
O1F, PKF = "reports/item36_20261129/c/c1_powder/san_powder_benchmark_O1.json", "reports/item36_20261129/c/c1_powder/powder_kdpb.json"
for k, printed, f_ in (("KDP_a", "2.574", O1F), ("KDP_b", "2.464", PKF)):
    e = R_[f"OB/{k}"]
    v = fmt(e["1064"]["max_abs_d_over_d36"], 3)
    if v != printed:
        stop(f"optB88 ratio {k}")
    lot = (f"SA_NO3 optB88-vdW geometry (NC HSE scissor {sc_of('OB')} Ha, nband_sum 924) and {NAME[k]} production "
           f"PBE+D3(BJ) geometry (NC HSE scissor {sc_of(k)} Ha, nband_sum {nb_of(k)}) on the same optic protocol: {PROT2}; "
           f"max|d| (modulus of the complex d, SA_NO3 {FRAME['OB']}) / |Re d36| of {NAME[k]} ({KFR[k]}) at 1064 nm")
    rr = float(ROW[560][2]) / float(ROW[OF_RECORD[k][0]][2])
    row("SA_NO3", f"max_abs_d_over_KDP_{k[-1]}_d36_1064nm_optB88geom_ar1083", v, "x KDP", lot, srcs("OB", k),
        f"{OBNOTE}; max|d|(optB88, 1064 nm) / |Re d36_t|({NAME[k]}) = {e['1064']['max_abs_d']:.6f} "
        f"({e['1064']['max_abs_d_component']}) / {e['1064']['d36']:.6f} = {e['1064']['max_abs_d_over_d36']:.5f}; from the "
        f"rounded rows L560 1.0317 / L{OF_RECORD[k][0]} {ROW[OF_RECORD[k][0]][2]} = {rr:.5f}"
        + (" (rounds to 2.465: one unit in the 3rd decimal from the rounded inputs)" if fmt(rr, 3) != v else " (same at 3 decimals)")
        + f"; replaces the {printed} of the L560 note; equals {f_} (md5 {cite(f_)}) max_abs_d_over_d36 to 1e-14; 1550 nm "
        f"{e['1550']['max_abs_d_over_d36']:.3f}, lowest omega {e['static']['max_abs_d_over_d36']:.3f}; production "
        f"geometry: {R_['NO3/' + k]['1064']['max_abs_d_over_d36']:.3f} (max_abs_d_over_KDP_{k[-1]}_d36_1064nm_production_ar1083); "
        f"{KBAND[k]}; {S21}; {GEN}",
        {"value": f"ratios['OB/{k}']['1064']['max_abs_d_over_d36']"})
PMF = {"KDP_a": "validation/optic1083/s18/san_phase_matched.json", "KDP_b": "validation/optic1083/p6/kdpb_san_phase_matched.json"}
PMS = {"KDP_a": f"validation/optic1083/s18/san_phase_matched.py {cite('validation/optic1083/s18/san_phase_matched.py')} on msi",
       "KDP_b": (f"validation/optic1083/p6/kdpb_san_phase_matched.py {cite('validation/optic1083/p6/kdpb_san_phase_matched.py')} "
                 f"on msi, san_phase_matched.py {cite('validation/optic1083/s18/san_phase_matched.py')} functions imported unchanged")}
for k, printed in (("KDP_a", "0.700"), ("KDP_b", "0.398")):
    e = PM[k]
    v = fmt(e["total"], 3)
    if v != printed:
        stop(f"PM {k}")
    lot = ("phase-matched (PM) powder ratio, large-particle limit (S_PM = 3/8 J_I + 1/2 J_II; validation/optic1083/s18/"
           "san_phase_matched.py functions) from ABINIT 10.8.3 optic (IPA) Re eps(1064, 532 nm) and (R+AR)/2 d(1064 nm); "
           f"NC HSE scissors {sc_of('NO3')} / {sc_of(k)} Ha, nband_sum 924 / {nb_of(k)}; SA_NO3 {FRAME['NO3']}; "
           f"{FRAME['KDP_a_O'] if k == 'KDP_a' else NAME[k] + ' ' + FRAME['KDP_b']}; IPA, no local fields")
    row("SA_NO3", f"powder_SHG_PM_x_KDP_{k[-1]}_1064nm_IPA_ar1083", v, "x KDP", lot,
        f"{PMF[k]} (md5 {cite(PMF[k])}; {PMS[k]}; inputs {V['inputs']['NO3']['path']} md5 {cite(V['inputs']['NO3']['path'])} "
        f"and {V['inputs'][k]['path']} md5 {cite(V['inputs'][k]['path'])})",
        f"INFORMATION ONLY (the PLAN 6.6 criterion stays the non-PM <d_par^2> ratio, rows L187 / L203); value = the JSON "
        f"field ratios['SA_NO3/{NAME[k]}'].total = S_PM(SA_NO3) / S_PM({NAME[k]}) = {e['S_PM_SA_NO3']:.6f} / "
        f"{e['S_PM_KDP']:.6f} = {e['total']:.5f} (checked here); type I {e['type_I']:.3f}, type II {e['type_II']:.3f}; "
        f"meridian integration {e['total_meridian']:.3f}; D vectors {e['total_D_vectors']:.3f}; with Im d "
        f"{e['total_with_Im']:.3f}; x Fresnel {e['total_x_fresnel']:.3f}; total / 2.5 = {e['vs_measured']:.3f} "
        f"of the measured 2.5 x KDP (L188; Zhang et al., Chem. Sci. 2026, 17, 9930, Fig. 5c); replaces the "
        + ("production PM value quoted only in notes so far: 0.700 (L203), 0.699966 (IPA control, L215, L216, L607, L608), "
           "0.7000 ('no production row', L574)" if k == "KDP_a" else "0.398 of the note of L203")
        + f"; the LF-corrected forms are rows L215 / L216 (x KDP_a; no KDP_b LF form exists); optB88 geometry: L574; "
        f"{BAND['NO3']}; {KBAND[k]}; {S21}; {GEN}",
        {"value": f"phase_matched['{k}']['total']"})
for k, n in (("KDP_a", 166), ("KDP_b", 199)):
    kl = S[k]["kleinman_lowest_omega"]
    w = S[k]["kleinman_worst"]
    v = fmt(100 * w["spread"], 1)
    printed = {"KDP_a": "7.1", "KDP_b": "2.5"}[k]
    if v != printed:
        stop(f"Kleinman {k}")
    sets = "; ".join(f"{x['set']} ({x['voigt']}) Re chi {'/'.join(f'{c:.4f}' for c in x['re_chi_pm_V'])} pm/V, spread "
                     f"{100 * x['spread']:.1f} %" for x in kl)
    row(NAME[k], "Kleinman_spread_lowest_omega_production_ar1083", v, "%",
        lot_of(n) + (f"; this row: {FRAME['KDP_a_O']}" if k == "KDP_a" else ""), src(k),
        f"largest spread of the Kleinman sets at the lowest optic energy 0.008163 eV (an uncertainty under plan 7.2 (a), "
        f"not a criterion), spread = (max - min)/max|.| of Re chi over the set (scripts/optic_analysis.py; "
        f"results[0].chi2.kleinman_lowest_omega): {sets}; frame: "
        f"{FRAME['KDP_a_O'] if k == 'KDP_a' else FRAME['KDP_b']}; previously in the note of L{n} only ({printed} %); "
        f"{BAND[k]}; {S21}; {GEN}",
        {"value": f"sources['{k}']['kleinman_worst']['spread']"})

# ================================================================ D. KDP_c_midH (SI: pipeline check / saddle-point reference)
KC = S["KDP_c"]
KCF = "results/stage2/KDP_c_midH/scissor_nc.json"
cite(KCF)
with open(os.path.join(ROOT, KCF)) as fh:
    kcs = json.load(fh)
if kcs["scissor_Ha"] != KC["scissor_Ha"]:
    stop("KDP_c scissor")
KC_LOT = (f"ABINIT 10.8.3 optic (IPA, length gauge), do_antiresonant .FALSE., SHG = (R+AR)/2 (chi_scale 0.5); NC HSE "
          f"scissor {KC['scissor_Ha']} Ha ({kcs['scissor_eV']} eV; {KCF}); nband_sum {KC['nband_sum']}; k "
          f"{'x'.join(str(x) for x in KC['k_optics'])}; ecut 42 Ha; broadening 0.002 Ha; PBE+D3(BJ) geometry; DDK from "
          f"the archived production EVK files; -42m allowed components 123, 213, 312; {FRAME['KDP_c']}")
for pt, ptag, printed in (("1064", "1064nm", "0.4634"), ("static", "lowest_omega", "0.4315")):
    p = KC["points"][pt]
    v = fmt(p["d36_abs_Re"], 4)
    if v != printed:
        stop(f"KDP_c {pt}")
    row("KDP_c_midH", f"d36_{ptag}_production_ar1083", v, "pm/V", KC_LOT, src("KDP_c"),
        f"PIPELINE CHECK / REFERENCE SADDLE-POINT STRUCTURE (Anantha, 24 Nov 2026), NOT A RATIO REFERENCE (D-6, {DEF}: SI "
        f"only; ratios to KDP use KDP_a_Fdd2 and KDP_b_ice); Re d36_t at {PT_TXT[pt]} (results[0].chi2."
        + ("at['1064']" if pt == "1064" else "static") + f".kdp.d36_t; Im {p['d36_t'][1]:.4f}); d14 = d25 "
        f"{p['d14_t'][0]:.4f} pm/V; |d36|/0.39 = {p['d36_abs_Re'] / 0.39:.3f}; Kleinman spread d14/d25/d36 at the lowest "
        f"omega {100 * KC['kleinman_worst']['spread']:.1f} %; the pipeline-check row of record stays L262 (expedge RAR2 "
        f"static 0.4905 vs Jia 2020 0.486, GONOGO_TABLE.md PASS); the same JSON is cited in the note of L221 (IPA Delta n "
        f"0.04783); the route-R rows L69 / L70 (ABINIT 10.0.3, US scissor 0.0669227 Ha; superseded, L149) are not "
        f"inputs; band evidence on route R only (L57, L68); previously JSON-only (GONOGO_TABLE.md lines 34 and 123: "
        f"KDP (c) SHG cells MISSING, rows not appended; not a D7 reference); {S21}; {GEN}",
        {"value": f"sources['KDP_c']['points']['{pt}']['d36_abs_Re']"})

# ================================================================ E. frame-independent invariants of the SA_NO3 tensor
INV_DEF = ("D = Kleinman (full permutation) symmetrisation of Re d_ijk (d_ijk = d_il, Voigt l(jk), symmetric in jk): "
           "D_ijk = (d_ijk + d_jki + d_kij)/3, i.e. D_xxx = d11, D_xyy = (d12 + 2 d26)/3, D_xzz = (d13 + 2 d35)/3, "
           "D_xxz = (2 d15 + d31)/3, D_yyz = (2 d24 + d32)/3, D_zzz = d33; vector t_i = sum_j D_ijj (t_x = D_xxx + D_xyy + "
           "D_xzz, t_z = D_xxz + D_yyz + D_zzz, t_y = 0 by point group m); l = 1 (vector) part D1_ijk = (t_i delta_jk + "
           "t_j delta_ik + t_k delta_ij)/5 with |D1| = sqrt(3/5) |t|; l = 3 (septor) part D3 = D - D1 (traceless), "
           "|D3|^2 = |D|^2 - |D1|^2; |X| = sqrt(sum_ijk X_ijk^2) over all 27 entries; <d_par^2> = (2 |D|^2 + 3 |t|^2)/35 "
           "= |D1|^2/5 + 2 |D3|^2/35 exactly")
ZPURP = ("quantities of OUR production tensor for the later comparison with Zhang et al. 2026 (D-4, "
         f"{DEF}: compare only through frame-independent quantities; <d_par^2> and the two norms are frame-independent, "
         "the angle places the vector part in our frame); Zhang's computed components are not rows and are not used here")
for pt, ptag in (("1064", "1064nm"), ("static", "lowest_omega")):
    p = S["NO3"]["points"][pt]
    inv = p["invariants"]
    v1, v2 = inv["variant_first_members_d12_d13_d15_d24"], inv["variant_second_members_d26_d35_d31_d32"]
    ob = S["OB"]["points"][pt]["invariants"]
    base_lot = (f"{lot_of(180)}; this row: Re d at {PT_TXT[pt]}; {INV_DEF}")
    common = (f"{S21}; {ZPURP}; Re d used (as L187; Im d adds {100 * (p['powder_par_with_Im'] / p['powder_par'] - 1):.2f} "
              f"% to <d_par^2>); |D| {inv['norm_D']:.4f}, |d| {inv['norm_d']:.4f}, non-Kleinman remainder |d - D| "
              f"{inv['norm_nonKleinman_part']:.4f} pm/V; t = ({inv['t'][0]:.4f}, 0, {inv['t'][2]:.4f}) pm/V, |t| "
              f"{inv['t_norm']:.4f}; Kleinman-member variants (D built from d12, d13, d15, d24 only / from d26, d35, d31, "
              f"d32 only, with d11, d33): |D1| {v1['norm_vector_part']:.4f} / {v2['norm_vector_part']:.4f}, |D3| "
              f"{v1['norm_septor_part']:.4f} / {v2['norm_septor_part']:.4f}, angle {v1['angle_t_from_x_toward_z_deg']:.1f} / "
              f"{v2['angle_t_from_x_toward_z_deg']:.1f} deg, <d_par^2> {v1['powder_par_exact']:.5f} / "
              f"{v2['powder_par_exact']:.5f} (pm/V)^2; optB88 geometry (L559-L563 tensor, same definitions): |D1| "
              f"{ob['norm_vector_part']:.4f}, |D3| {ob['norm_septor_part']:.4f}, angle {ob['angle_t_from_x_toward_z_deg']:.1f} "
              f"deg; {BAND['NO3']}; {KLEIN['NO3']}")
    fpath = f"sources['NO3']['points']['{pt}']"
    row("SA_NO3", f"d_par_sq_powder_{ptag}_production_ar1083", fmt(p["powder_par"], 5), "(pm/V)^2", base_lot, src("NO3"),
        f"powder average <d_par^2> of the full Re d tensor, scripts/optics_tools.py powder() (40,000 Fibonacci directions, "
        f"as scripts/gonogo_table.py powder_par()) = {p['powder_par']:.6f}; exact pairing sum (2|D|^2 + 3|t|^2)/35 = "
        f"{inv['powder_par_exact']:.6f}; rotation- and sign-convention-invariant (any frame, axis senses, absolute "
        f"structure); "
        + ("the numerator of L187 / L203 (0.37325 in their notes); d_eff,rms = sqrt = row d_eff_rms_par_powder_1064nm_production_ar1083; "
           if pt == "1064" else f"d_eff,rms {p['d_eff_rms_par']:.4f} pm/V; ")
        + f"<d_perp^2> {p['powder_perp']:.5f}; {common}; {GEN}",
        {"value": fpath + "['powder_par']"})
    row("SA_NO3", f"d_Kleinman_sym_vector_part_norm_{ptag}_production_ar1083", fmt(inv["norm_vector_part"], 4), "pm/V",
        base_lot, src("NO3"),
        f"|D1| = sqrt(3/5) |t| = {inv['norm_vector_part']:.6f} pm/V, the norm of the l = 1 (vector) part of the Kleinman-"
        f"symmetrised tensor; invariant under rotations, axis-sense changes and the absolute structure; its share of "
        f"|D|^2 {100 * inv['norm_vector_part'] ** 2 / inv['norm_D'] ** 2:.1f} %; septor part in row "
        f"d_Kleinman_sym_septor_part_norm_{ptag}_production_ar1083; {common}; {GEN}",
        {"value": fpath + "['invariants']['norm_vector_part']"})
    row("SA_NO3", f"d_Kleinman_sym_septor_part_norm_{ptag}_production_ar1083", fmt(inv["norm_septor_part"], 4), "pm/V",
        base_lot, src("NO3"),
        f"|D3| = sqrt(|D|^2 - |D1|^2) = {inv['norm_septor_part']:.6f} pm/V, the norm of the l = 3 (septor, traceless) part "
        f"of the Kleinman-symmetrised tensor; invariant under rotations, axis-sense changes and the absolute structure; "
        f"its share of |D|^2 {100 * inv['norm_septor_part'] ** 2 / inv['norm_D'] ** 2:.1f} %; {common}; {GEN}",
        {"value": fpath + "['invariants']['norm_septor_part']"})
    row("SA_NO3", f"d_Kleinman_sym_vector_part_angle_from_a_{ptag}_production_ar1083",
        fmt(inv["angle_t_from_x_toward_z_deg"], 1), "deg", base_lot, src("NO3"),
        f"direction of the vector part t in the a-c (mirror) plane: angle = atan2(t_z, t_x) = "
        f"{inv['angle_t_from_x_toward_z_deg']:.3f} deg, measured from +a (x) toward +z (z = x cross y, the c* direction; "
        f"range -180 to 180); angle between t and +a {inv['angle_t_to_plus_a_deg']:.1f} deg, +c {inv['angle_t_to_plus_c_deg']:.1f} "
        f"deg (beta = {inv['beta_deg']:.2f} deg from the conventional cell of the source JSON), +z (c*) "
        f"{inv['angle_t_to_plus_z_deg']:.1f} deg; t is a polar vector: its sense flips with the absolute structure and "
        f"the angle depends on the choice of x within the a-c plane (frame-dependent by construction; the reference for "
        f"comparing frames, and the direction D-9 compares with the polar reference <u> (mean N -> S charge-transfer "
        f"vector in the a-c mirror plane), {DEF}); the vector part is small (|D1| "
        f"{inv['norm_vector_part']:.4f} vs |D3| {inv['norm_septor_part']:.4f} pm/V), so its direction is sensitive: "
        f"Kleinman-member variants {v1['angle_t_from_x_toward_z_deg']:.1f} / {v2['angle_t_from_x_toward_z_deg']:.1f} "
        f"deg, optB88 geometry {ob['angle_t_from_x_toward_z_deg']:.1f} deg; {common}; {GEN}",
        {"value": fpath + "['invariants']['angle_t_from_x_toward_z_deg']"})

# ---------------------------------------------------------------- write / check / commit
def build(commit):
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\r\n")
    w.writerow(HEADER)
    for r in ROWS:
        w.writerow([r["system"], r["quantity"], r["value"], r["unit"], r["lot"], r["source"], DATE, commit, r["note"]])
    return buf.getvalue()


MAP = {"generated": DATE, "n_rows": len(ROWS), "cited_files": dict(sorted(CITED.items())),
       "summary_csv_state_of_record": {"lines": N_OF_RECORD, "md5_of_those_lines": SUM_MD5},
       "rows": [{"system": r["system"], "quantity": r["quantity"], "value": r["value"], "unit": r["unit"],
                 "shg_values_fields": r["fields"]} for r in ROWS]}
MAPTXT = json.dumps(MAP, indent=1, sort_keys=True) + "\n"
CAND, MAPF = os.path.join(A.outdir, "candidate_rows.csv"), os.path.join(A.outdir, "candidate_rows_map.json")


def strip_commit(text):
    rows = list(csv.reader(io.StringIO(text)))
    for r in rows[1:]:
        r[7] = ""
    return rows


if A.check:
    old = open(CAND, newline="").read()
    old_rows = list(csv.reader(io.StringIO(old)))
    commits = {r[7] for r in old_rows[1:]}
    if len(commits) != 1:
        stop(f"git_commit not uniform: {commits}")
    if build(commits.pop()) != old:
        stop("--check: candidate_rows.csv differs from the regeneration")
    if open(MAPF).read() != MAPTXT:
        stop("--check: candidate_rows_map.json differs")
    for r in ROWS:
        if (r["system"], r["quantity"]) in LATER:
            later = LATER[(r["system"], r["quantity"])]
            if later[:7] + later[8:] != [r["system"], r["quantity"], r["value"], r["unit"], r["lot"], r["source"],
                                         DATE, r["note"]]:
                stop(f"summary.csv holds a different appended row {r['quantity']}")
    print(f"CHECK OK: {len(ROWS)} rows reproduced byte for byte (git_commit field aside); map reproduced")
elif A.commit:
    H = A.commit
    if subprocess.run(["git", "-C", ROOT, "cat-file", "-e", H + "^{commit}"]).returncode:
        stop(f"unknown commit {H}")
    for rel, m in sorted(CITED.items()):
        blob = subprocess.run(["git", "-C", ROOT, "show", f"{H}:{rel}"], capture_output=True)
        if blob.returncode:
            stop(f"{rel} is not in commit {H}")
        got = md5_bytes(summary_prefix(blob.stdout)) if rel == "results/summary.csv" else md5_bytes(blob.stdout)
        if got != m:
            stop(f"{rel} in commit {H} has md5 {got}, cited {m}")
    for rel in (D + "candidate_rows.csv", D + "candidate_rows_map.json"):
        blob = subprocess.run(["git", "-C", ROOT, "show", f"{H}:{rel}"], capture_output=True)
        if blob.returncode:
            stop(f"{rel} is not in commit {H}")
    if strip_commit(build(PENDING)) != strip_commit(open(CAND, newline="").read()):
        stop("candidate_rows.csv differs from the regeneration")
    head = subprocess.run(["git", "-C", ROOT, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    with open(CAND, "w", newline="") as fh:
        fh.write(build(H))
    print(f"STAMPED git_commit = {H} in {CAND}: {len(CITED)} cited files verified in {H} (HEAD {head}"
          f"{'' if head.startswith(H) or H.startswith(head) else ' -- NOTE: not HEAD'})")
else:
    with open(CAND, "w", newline="") as fh:
        fh.write(build(PENDING))
    with open(MAPF, "w") as fh:
        fh.write(MAPTXT)
    print(f"wrote {CAND} ({len(ROWS)} rows, md5 {md5_bytes(build(PENDING).encode())}) and {MAPF}")
