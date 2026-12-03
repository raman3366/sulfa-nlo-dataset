#!/usr/bin/env python3
"""make_candidate_rows.py -- item 3.6 (SA_NO3 optics on the optB88-vdW geometry), DESIGN.md section 10 step C.2.

Writes candidate rows in the results/summary.csv format (same header and column order, CRLF line ends,
git_commit = the HEAD passed in, system SA_NO3, quantity = production name + '_optB88geom_ar1083'), a JSON map and a
README that map every row to the file and the field its value is read from.

Reads only the step C.1 analysis outputs, the two scissor files and the md5 of the inputs named in the rows. It
computes no result: every value and every number in a note is a field of a named file, at most multiplied by 100
(fraction -> %) and rounded for display. Cross-file consistency is asserted (the O1/O2/production values that
delta_geom.json carries must equal the primary files exactly; recorded md5 must equal the files), so a stale or
mixed-up input stops the run.

Frame for every tensor: the calculation frame x || a, y || b, z = x cross y (Cc, point group m). SHG is quoted as
ratios to KDP with the same protocol; KDP keeps its production PBE-D3(BJ) geometry (mixed-geometry ratios).

Usage (on piserver, in a repo mirror; stdlib only):
  python3 -I make_candidate_rows.py --root DIR --commit HEAD --date YYYY-MM-DD --outdir DIR
"""
import argparse
import csv
import hashlib
import io
import json
import os
import re
import sys

ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True, help="repo mirror holding the inputs at their repo-relative paths")
ap.add_argument("--commit", required=True, help="git rev-parse --short HEAD of the repo on the Pi")
ap.add_argument("--date", required=True)
ap.add_argument("--outdir", required=True)
ap.add_argument("--g8-ruling", default=None, help="repo-relative path of the owner's G8 ruling record (1 Dec 2026: reports/decisions/2026-12-01_G8_ruling.md, ruling G8-A); the PENDING marker becomes the Accepted marker, with the 693 -> 924 step read from the O4 scan JSON")
A = ap.parse_args()

INPUTS = {}


def md5(rel):
    if rel not in INPUTS:
        with open(os.path.join(A.root, rel), "rb") as fh:
            INPUTS[rel] = hashlib.md5(fh.read()).hexdigest()
    return INPUTS[rel]


def m8(rel):
    return md5(rel)[:8]


def J(rel):
    md5(rel)
    with open(os.path.join(A.root, rel)) as fh:
        return json.load(fh)


def T(rel):
    md5(rel)
    with open(os.path.join(A.root, rel)) as fh:
        return fh.read()


def f(x, nd):
    return f"{x:.{nd}f}"


def pc(x, nd=2):          # signed percent of a fraction
    return f"{100.0 * x:+.{nd}f}"


def pu(x, nd=2):          # unsigned percent of a fraction
    return f"{100.0 * x:.{nd}f}"


def same(a, b, what):
    if a != b:
        sys.exit(f"STOP: inconsistent inputs for {what}: {a!r} != {b!r}")


# ---------------------------------------------------------------- inputs
R = "results/stage3/SA_NO3/optb88_ar1083/"
C = "reports/item36_20261129/c/"
F_O1, F_O2, F_O3 = R + "optic_hse_analysis.json", R + "optic_hse_prodsc_analysis.json", R + "optic_hse_nbs462_analysis.json"
F_NBS = R + "nband_scan_summary.json"
F_IN1, F_IN2, F_IN3 = R + "optic_hse.in", R + "optic_hse_prodsc.in", R + "optic_hse_nbs462.in"
F_SC, F_SCP = "conv/optb88/SA_NO3/scissor_nc.json", "results/stage2/SA_NO3/scissor_nc.json"
F_HSE = "conv/optb88/SA_NO3/scissor/nc_hse/hse_nc_e90.out"
F_DNC = "conv/optb88/SA_NO3/scissor/delta_nc/gamma_pbeo_GSR_eigenvalues.txt"
F_RELAX = "results/stage1/SA_NO3/relax_optb88.out"
F_PROD = "results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json"
F_LIN, F_Q2 = C + "c1_lin/lin1550.json", C + "c1_q2/q2_range.json"
F_PW1, F_KB = C + "c1_powder/san_powder_benchmark_O1.json", C + "c1_powder/powder_kdpb.json"
F_PM1, F_LF = C + "c1_pm/san_phase_matched_O1.json", C + "c1_pm/pm_lf_optb88.json"
F_DG = C + "c1_delta/delta_geom.json"
F_G8, F_G8T = C + "c1_g8/scan_SA_NO3_optb88_steps.json", C + "c1_g8/delta_geom_nbs462_vs_924.txt"
F_G7, F_EVK = C + "c1_g7/g7_summary.json", C + "c1_g7/evk_gsr_md5_check.txt"
F_SUM = "results/summary.csv"
F_GATES = C + "GATES_G0_G6.md"
SCRIPTS = dict(
    optic_analysis="scripts/optic_analysis.py", nband_scan_summary="scripts/nband_scan_summary.py",
    scan_doubling="validation/optic1083/reruns/scan_doubling.py", check_rerun="validation/optic1083/reruns/check_rerun.py",
    san_powder_benchmark="validation/optic1083/s18/san_powder_benchmark.py", optics_tools="scripts/optics_tools.py",
    san_phase_matched="validation/optic1083/s18/san_phase_matched.py", san_pm_lf="validation/optic1083/s18/san_pm_lf.py",
    gonogo_table="scripts/gonogo_table.py", make_ar1083_inputs="scripts/make_ar1083_inputs.py",
    lin1550=C + "lin1550.py", q2_range=C + "q2_range.py", powder_kdpb=C + "powder_kdpb.py",
    pm_lf_optb88=C + "pm_lf_optb88.py", delta_geom=C + "delta_geom.py", g7_extra=C + "g7_extra.py")
S8 = {k: m8(v) for k, v in SCRIPTS.items()}

o1 = J(F_O1)["results"][0]
o2 = J(F_O2)["results"][0]
o3 = J(F_O3)["results"][0]
nbs = J(F_NBS)
sc, scp = J(F_SC), J(F_SCP)
prod = J(F_PROD)["results"][0]
lin, q2 = J(F_LIN), J(F_Q2)
pw1, kb = J(F_PW1), J(F_KB)
pm1, lf = J(F_PM1), J(F_LF)
dg, g8, g7 = J(F_DG), J(F_G8), J(F_G7)
hse_out, g8t, evk_txt = T(F_HSE), T(F_G8T), T(F_EVK)
for rel in (F_IN1, F_IN2, F_IN3, F_DNC, F_RELAX, F_GATES):
    md5(rel)
with open(os.path.join(A.root, F_SUM), newline="") as fh:
    SUMROWS = list(csv.reader(fh))
md5(F_SUM)
HEADER = SUMROWS[0]
same(HEADER, ["system", "quantity", "value", "unit", "level_of_theory", "source_file", "date", "git_commit", "note"],
     "summary.csv header")
HAVE = {(r[0], r[1]) for r in SUMROWS if len(r) >= 2}
DG = {r["quantity"]: r for r in dg["rows"]}
same(len(DG), len(dg["rows"]), "unique delta_geom labels")

# delta_geom.json must point at exactly these files (md5 recorded there = md5 here), and every other file it names
# (production references, O2 powder/PM) must be staged with the md5 it recorded
for key, rel in dict(O1=F_O1, O2=F_O2, O3=F_O3, prod=F_PROD, lin=F_LIN, sc_prod=F_SCP, sc_opt=F_SC, pw_O1=F_PW1,
                     kb=F_KB, pm_O1=F_PM1, lf=F_LF, q2=F_Q2, g8=F_G8).items():
    same(dg["files"][key]["path"], rel, f"delta_geom files[{key}] path")
for key, v in dg["files"].items():
    same(v["md5"], md5(v["path"]), f"delta_geom files[{key}] md5 ({v['path']})")
DGF = {k: (v["path"], v["md5"][:8]) for k, v in dg["files"].items()}
same(o1["optic_parameters"]["scissor"], sc["scissor_Ha"], "O1 scissor = optB88 scissor_nc")
same(o2["optic_parameters"]["scissor"], scp["scissor_Ha"], "O2 scissor = production scissor_nc")
same(o3["optic_parameters"]["scissor"], sc["scissor_Ha"], "O3 scissor = optB88 scissor_nc")
same((o1["optic_parameters"]["nband_sum"], o2["optic_parameters"]["nband_sum"], o3["optic_parameters"]["nband_sum"]),
     (924, 924, 462), "nband_sum O1/O2/O3")
same(md5(F_IN2), "f8e13d8f82a2e7763af8d82fb0398a1d", "O2 input = production optic_hse.in f8e13d8f (DESIGN section 4)")
same(sc["sources"]["qe_hse_nc_md5"], md5(F_HSE), "scissor_nc.json source md5 (QE NC HSE out)")
same(sc["sources"]["delta_abinit_md5"], md5(F_DNC), "scissor_nc.json source md5 (ABINIT GSR eigenvalues)")
same(g7["G7_all"], "PASS", "G7")
for res, nm in ((o1, "O1"), (o2, "O2"), (o3, "O3")):
    same(res["nan_gate"]["status"], "PASS", f"{nm} nan gate")
    same((res["symmetry"]["pointgroup"], res["symmetry"]["spacegroup"]), ("m", "Cc"), f"{nm} symmetry")

# ---------------------------------------------------------------- shared strings
SC_HA, SC_EV = sc["scissor_Ha"], sc["scissor_eV"]
SCP_HA, SCP_EV = scp["scissor_Ha"], scp["scissor_eV"]
FRAME = "calculation frame x||a, y||b, z = x cross y (Cc, point group m)"
GEOM = (f"optB88-vdW (input_dft 'vdw-df-obk8', no D3) fixed-cell geometry at the X-ray cell (COD 1577091; "
        f"{F_RELAX} md5 {m8(F_RELAX)})")
EVKMD5 = {name: h for h, name in re.findall(r"^([0-9a-f]{32})  (\S+)$", evk_txt, re.M)}
EVK = "/".join(EVKMD5[k][:8] for k in ("ddk_xo_EVK.nc", "ddk_yo_EVK.nc", "ddk_zo_EVK.nc"))
GSR = EVKMD5["nscf_fullbzo_GSR.nc"][:8]
CHAIN = ("GS, IBZ NSCF (nstep-3 chunks), full-BZ NSCF and DFPT DDK x/y/z (route R) with ABINIT 10.0.3 (be6b0e90), "
         "PseudoDojo NC-SR 0.4.1 psp8, inputs conv/optb88/SA_NO3 from scripts/make_inputs.py (only the 48 coordinate rows "
         "differ from systems/SA_NO3, gate G0), on gcp-skdt-1 s8, 29-30 Nov 2026; EVK x/y/z md5 "
         f"{EVK}, GSR {GSR} (archive /root/sulfa-nlo-archive/skdt/s8/item36/evk_gsr)")
P = o1["optic_parameters"]
NUM = f"k 5x5x4; ecut 42.0 Ha; broadening {P['broadening']} Ha"
SCO1 = f"NC HSE scissor {SC_HA} Ha ({SC_EV} eV; NC recipe recomputed on the optB88 geometry, {F_SC} md5 {m8(F_SC)})"
NBS924 = "nband_sum 924 (11 x nocc 84; all converged bands of the 1020-band EVK, nbdbuf 96)"
COMPLIST = ",".join(str(c) for c in g7["allowed_nonlin"])
same(len(g7["allowed_nonlin"]), 10, "10 allowed SHG components")
COMPS_TXT = (f"point-group-m allowed components {COMPLIST} (scripts/make_ar1083_inputs.py s36; optic input "
             f"{F_IN1} md5 {m8(F_IN1)})")
LOT_SHG = (f"ABINIT 10.8.3 optic (IPA, length gauge), do_antiresonant .FALSE., SHG = (R+AR)/2 (chi_scale "
           f"{o1['chi2']['chi_scale']}); {SCO1}; {NBS924}; {NUM}; {GEOM}; {CHAIN}; {COMPS_TXT}; {FRAME}")
LOT_LIN = (f"ABINIT 10.8.3 optic (IPA, length gauge), do_antiresonant .FALSE.; {SCO1}; {NBS924}; {NUM}; {GEOM}; "
           f"{CHAIN}; optic input {F_IN1} md5 {m8(F_IN1)}; {FRAME}")
S8RUN = "snlo-s8:/data/runs/item36/SA_NO3/optb88_ar1083"
ARCH = "/root/sulfa-nlo-archive/skdt/s8/item36/final/item36/SA_NO3/optb88_ar1083"
SRC_O1 = (f"{F_O1} (md5 {m8(F_O1)}; scripts/optic_analysis.py {S8['optic_analysis']} with the NaN/Inf gate, on "
          f"piserver; run {S8RUN}/optic_hse, optic c038e3cd, 6 ranks, EVK/GSR from "
          f"snlo-s8:/data/runs/conv/optb88/SA_NO3/03_abinit_optics; archive {ARCH}/optic_hse)")
ITEM = ("ITEM 3.6 (reports/item36_20261129/DESIGN.md; geometry sensitivity for the caveats and the error budget, "
        "information only: go/no-go Q1 stays as decided)")
O1DEF = (f"O1 = the production optic protocol on the optB88 geometry (optB88 NC scissor {SC_HA} Ha); "
         f"O2 = the optB88 geometry at the production scissor {SCP_HA} Ha (production optic input f8e13d8f)")
MIXED = ("MIXED GEOMETRY: SA_NO3 on optB88-vdW, the KDP reference keeps its production PBE-D3(BJ) geometry and "
         "results (KDP not re-relaxed with optB88)")
G8B = dg["G8"]["points"]
same(dg["G8"]["verdict"], "FAIL", "G8 verdict")
STEP = next(s for s in g8["steps"] if (s["a"], s["b"]) == (462, 924))["points"]
for k in ("1064", "1550", "static"):
    same(STEP[k]["rel_change"], G8B[k]["rel_change"], f"G8 {k} rel_change (scan json vs delta_geom)")
    same(STEP[k]["meets_5pct"], G8B[k]["meets_5pct"], f"G8 {k} verdict")
G8CONV = ("change = (max|d|_924 - max|d|_462)/max|d|_924 and component change = |d_924 - d_462|/max|d|_924 with "
          f"complex d, the convention of validation/optic1083/reruns/scan_doubling.py {S8['scan_doubling']} as in "
          "production")
same("]" in G8CONV, False, "no ']' in the G8 convention clause (the PENDING marker is stripped with [^]]*)")
PEND = ("[PENDING: G8 ruling. DESIGN section 7 gate G8 (462 -> 924 change of max|d| < 5 %) FAILS at 1064 nm as "
        f"written ({pc(G8B['1064']['rel_change'])} %; 1550 nm {pc(G8B['1550']['rel_change'])} % and static "
        f"{pc(G8B['static']['rel_change'])} % pass; production {pc(G8B['1064']['production_rel_change'])} / "
        f"{pc(G8B['1550']['production_rel_change'])} / {pc(G8B['static']['production_rel_change'])} %; {G8CONV}): "
        "the lead or Anantha decides how this is reported; strip this marker only after that ruling] ")
F_O4 = "reports/item36_20261129/c/g8_evidence/o4_analysis/scan_SA_NO3_optb88_462_693_924_steps.json"
G8RULED = False
if A.g8_ruling:                       # 1 Dec 2026: Anantha's ruling G8-A (accept the 924-band values)
    rule_txt = T(A.g8_ruling)
    same("Ruling G8-A" in rule_txt, True, "ruling record names ruling G8-A")
    o4 = J(F_O4)
    same(o4["nband_sums"], [462, 693, 924], "O4 scan nband_sums")
    S69 = next(s for s in o4["steps"] if (s["a"], s["b"]) == (693, 924))["points"]
    S49 = next(s for s in o4["steps"] if (s["a"], s["b"]) == (462, 924))["points"]
    for k in ("1064", "1550", "static"):
        same(S49[k]["rel_change"], G8B[k]["rel_change"], f"O4 scan 462->924 {k} = step-C G8 value")
        same(S69[k]["meets_5pct"], True, f"693->924 {k} < 5 %")
    PEND = ("[Accepted, Anantha ruling G8-A, 1 Dec 2026 (" + A.g8_ruling + ", md5 " + m8(A.g8_ruling) + "): "
            "DESIGN section 7 gate G8 (462 -> 924 change of max|d| < 5 %) FAILS at 1064 nm as written "
            f"({pc(G8B['1064']['rel_change'])} %; 1550 nm {pc(G8B['1550']['rel_change'])} %, static "
            f"{pc(G8B['static']['rel_change'])} %; {G8CONV}); the 924-band values are reported because max|d| is "
            f"converged on the 693 -> 924 step: {pc(S69['1064']['rel_change'])} % at 1064 nm, "
            f"{pc(S69['1550']['rel_change'])} % at 1550 nm, {pc(S69['static']['rel_change'])} % static (O4, "
            "nband_sum 693, piserver ARM64 optic 10.8.3 f311c739; " + F_O4 + " md5 " + m8(F_O4) + ")] ")
    G8RULED = True
G7O1 = g7["runs"]["O1"]["plan3"]
G7TXT = (f"G7 PASS ({F_G7} md5 {m8(F_G7)}: rc 0; plan section 3 static |(R+AR)-2R| at omega = 0 "
         f"{pu(G7O1['omega0_worst'], 4)} % of max|2R| (limit {pu(G7O1['limit'], 1)} %); forbidden components 0; "
         "no NaN/Inf)")
NBS462 = {}
for m in re.finditer(r"^max\|d\| (\w+): nbs462 production ([\d.]+) O3 ([\d.]+) delta ([+-][\d.]+) %; "
                     r"nbs924 production ([\d.]+) O1 ([\d.]+) delta ([+-][\d.]+) %$", g8t, re.M):
    NBS462[m.group(1)] = m.groups()[1:]
same(sorted(NBS462), ["1064", "1550", "static"], "delta_geom_nbs462_vs_924.txt max|d| lines")
DN462 = {}
for m in re.finditer(r"^Delta n (\w+): nbs462 production ([\d.]+) O3 ([\d.]+) delta ([+-][\d.]+) %; "
                     r"nbs924 production ([\d.]+) O1 ([\d.]+) delta ([+-][\d.]+) %$", g8t, re.M):
    DN462[m.group(1)] = m.groups()[1:]
same(sorted(DN462), ["1064", "532", "546", "lowest_omega"], "delta_geom_nbs462_vs_924.txt Delta n lines")
for k, lab in (("1064", "max|d| 1064 nm"), ("1550", "max|d| 1550 nm"), ("static", "max|d| lowest omega 0.008163 eV")):
    same(NBS462[k][5], pc(DG[lab]["delta_O1"]), f"nbs924 delta in txt = delta_geom.json ({k})")

ROWS = []


def row(quantity, value, unit, lot, source, note, fields, pending=False):
    q = quantity + "_optB88geom_ar1083"
    if ("SA_NO3", q) in HAVE:
        sys.exit(f"STOP: {q} already in summary.csv")
    if any(r["quantity"] == q for r in ROWS):
        sys.exit(f"STOP: duplicate candidate {q}")
    ROWS.append(dict(quantity=q, value=value, unit=unit, lot=lot, source=source,
                     note=(PEND if pending else "") + note, fields=fields, pending=pending))


def dgv(label, col):
    return DG[label][col]


# ---------------------------------------------------------------- 1. Gamma gaps (DESIGN 6.1)
lev = re.findall(r"highest occupied, lowest unoccupied level \(ev\):\s+(-?[\d.]+)\s+(-?[\d.]+)", hse_out)
dexx = re.findall(r"est\. exchange err \(dexx\)\s+=\s+(\S+) Ry", hse_out)
same("EXX self-consistency reached" in hse_out and "JOB DONE." in hse_out, True, "NC HSE run complete")
same(f"{float(lev[0][1]) - float(lev[0][0]):.4f}", f(sc["gap_pbe_eV"], 4), "first SCF gap = gap_pbe_eV (check only)")
same(f"{float(lev[-1][1]) - float(lev[-1][0]):.4f}", f(sc["gap_hse_eV"], 4), "last gap = gap_hse_eV (check only)")
SRC_SC = (f"{F_SC} (md5 {m8(F_SC)}; scripts/scissor.py --nc; inputs {F_HSE} md5 {m8(F_HSE)} from "
          "piserver:/data/runs/item36_optb88/SA_NO3/nc_hse (sulfa-queue job I36-SA_NO3optb88-nc_hse90, QE 7.5 pw.x, "
          f"2 ranks) and {F_DNC} md5 {m8(F_DNC)} from msi:/data/runs/item36_optb88/delta_nc/SA_NO3 (job "
          "I36-SA_NO3optb88-delta_nc, ABINIT 10.0.3, 1 rank))")
NC90 = ("PseudoDojo NC-SR 0.4.1 PBE, 90 Ry (ecutrho 360 Ry); k 1x1x1 (Gamma); QE 7.5 pw.x on piserver, 2 ranks "
        "(as production)")
row("E_gap_Gamma_PBE_NC", f(sc["gap_pbe_eV"], 4), "eV", f"PBE (first SCF of the QE NC HSE06 run), {NC90}; {GEOM}",
    SRC_SC,
    f"{ITEM}; Gamma PBE gap of the first SCF of the NC HSE run (hse_nc_e90.out: HOMO {lev[0][0]}, LUMO {lev[0][1]} eV); "
    f"production (PBE-D3(BJ) geometry) {scp['gap_pbe_eV']} eV ({F_SCP} md5 {m8(F_SCP)}), delta_geom "
    f"{pc(dgv('E_g(PBE, QE NC, Gamma)', 'delta_O1'))} %; ABINIT psp8 Gamma PBE gap {sc['gap_abinit_kopt_eV']} eV "
    f"(production {scp['gap_abinit_kopt_eV']})",
    [(F_SC, "gap_pbe_eV; gap_abinit_kopt_eV (note)"), (F_HSE, "first 'highest occupied, lowest unoccupied level' line (note)"),
     (F_SCP, "gap_pbe_eV, gap_abinit_kopt_eV (production, note)"),
     (F_DG, "rows['E_g(PBE, QE NC, Gamma)'].delta_O1 (note)")])
row("E_gap_Gamma_HSE06_NC", f(sc["gap_hse_eV"], 4), "eV",
    f"HSE06 (nqx 1x1x1, exxdiv gygi-baldereschi), {NC90}; {GEOM}", SRC_SC,
    f"{ITEM}; EXX self-consistency reached (last est. exchange err dexx {dexx[-1]} Ry; JOB DONE; HOMO {lev[-1][0]}, "
    f"LUMO {lev[-1][1]} eV); production {scp['gap_hse_eV']} eV ({F_SCP}), delta_geom "
    f"{pc(dgv('E_g(HSE06, QE NC, Gamma)', 'delta_O1'))} %; gate G2 PASS ({F_GATES} md5 {m8(F_GATES)})",
    [(F_SC, "gap_hse_eV"), (F_HSE, "last 'highest occupied' and 'dexx' lines (note)"), (F_SCP, "gap_hse_eV (note)"),
     (F_DG, "rows['E_g(HSE06, QE NC, Gamma)'].delta_O1 (note)")])
row("Delta_HSE_NC", f(sc["delta_hse_eV"], 4), "eV",
    f"HSE06 - PBE at Gamma of one QE NC run, PseudoDojo NC-SR 0.4.1 PBE, 90 Ry; {GEOM}", SRC_SC,
    f"{ITEM}; NC scissor protocol (D1 option b; Q3 ruling 29 Nov) recomputed on the optB88 geometry (DESIGN section 5); "
    f"gaps HSE {sc['gap_hse_eV']} / PBE {sc['gap_pbe_eV']} eV; production {scp['delta_hse_eV']} eV (summary.csv "
    f"Delta_HSE_NC), delta_geom {pc(dgv('Delta_HSE^NC = HSE - PBE', 'delta_O1'))} %; the file's us_comparison is the "
    f"PBE-D3(BJ)-geometry US scissor (us_delta_hse {sc['us_comparison']['us_delta_hse_eV']} eV), i.e. across geometries",
    [(F_SC, "delta_hse_eV; us_comparison (note)"), (F_SCP, "delta_hse_eV (note)"),
     (F_DG, "rows['Delta_HSE^NC = HSE - PBE'].delta_O1 (note)")])
row("delta_NC", f"{sc['delta_nc_eV']:g}", "eV",
    f"E_g(PBE, QE NC 90 Ry, Gamma) - E_g(PBE, ABINIT 10.0.3 psp8 Gamma-only SCF, P4 recipe, msi 1 rank); {GEOM}", SRC_SC,
    f"{ITEM}; raw {sc['delta_nc_raw_eV']:g} eV (QE {sc['gap_qe_kopt_eV']} - ABINIT {sc['gap_abinit_kopt_eV']} eV) -> 0 by "
    f"the rule '{sc['delta_nc_rule']}'; plan 6.3 check {sc['plan_6_3_check']}; production raw "
    f"{scp['delta_nc_raw_eV']:g} eV -> 0",
    [(F_SC, "delta_nc_eV (raw delta_nc_raw_eV, rule delta_nc_rule, plan_6_3_check: note)"),
     (F_SCP, "delta_nc_raw_eV (note)")])
row("scissor_NC", f(sc["scissor_eV"], 4), "eV",
    "HSE06 - PBE at Gamma (QE NC, PseudoDojo NC-SR 0.4.1, 90 Ry) + delta_NC (ABINIT psp8 Gamma-only SCF vs QE NC Gamma "
    f"PBE); {GEOM}", SRC_SC,
    f"{ITEM}; scissor_NC = Delta_HSE^NC + delta_NC = {sc['scissor_eV']} eV = {SC_HA} Ha (+-0.3 eV: "
    f"{sc['scissor_plus300meV_Ha']} / {sc['scissor_minus300meV_Ha']} Ha), the scissor of optic runs O1 and O3; "
    f"production {scp['scissor_eV']} eV = {SCP_HA} Ha (used in O2 = the production optic input f8e13d8f); delta_geom "
    f"{pc(dgv('scissor_NC (eV)', 'delta_O1'))} %",
    [(F_SC, "scissor_eV; scissor_Ha, scissor_plus300meV_Ha, scissor_minus300meV_Ha (note)"),
     (F_SCP, "scissor_eV, scissor_Ha (note)"), (F_DG, "rows['scissor_NC (eV)'].delta_O1 (note)")])

# ---------------------------------------------------------------- 2. d tensor, max|d|, Kleinman (DESIGN 6.2)
COMPS = ["d11", "d12", "d13", "d15", "d24", "d26", "d31", "d32", "d33", "d35"]
FORB = ["d14", "d16", "d21", "d22", "d23", "d25", "d34", "d36"]
DTAG = "d11_d12_d13_d15_d24_d26_d31_d32_d33_d35"
PTS = [("1064nm", "1064", "1064 nm", "1064 nm"), ("1550nm", "1550", "1550 nm", "1550 nm"),
       ("lowest_omega", "static", "lowest omega 0.008163 eV", "the lowest optic energy 0.008163 eV")]


def chi_at(res, k):
    return res["chi2"]["static"] if k == "static" else res["chi2"]["at"][k]


def chi_path(k):
    return "results[0].chi2.static" if k == "static" else f"results[0].chi2.at['{k}']"


for tag, k, dgl, label in PTS:
    b1, b2, bp = chi_at(o1, k), chi_at(o2, k), chi_at(prod, k)
    for c in COMPS:
        same(b1["d_pm_V"][c][0], dgv(f"Re {c} {dgl}", "O1"), f"O1 Re {c} {k}")
        same(b2["d_pm_V"][c][0], dgv(f"Re {c} {dgl}", "O2"), f"O2 Re {c} {k}")
        same(bp["d_pm_V"][c][0], dgv(f"Re {c} {dgl}", "production"), f"prod Re {c} {k}")
    for c in FORB:
        same(b1["d_pm_V"][c], [0.0, 0.0], f"O1 forbidden {c} {k}")
    same(b1["max_abs_d_pm_V"], dgv(f"max|d| {dgl}", "O1"), f"O1 max|d| {k}")
    same(b2["max_abs_d_pm_V"], dgv(f"max|d| {dgl}", "O2"), f"O2 max|d| {k}")
    same(bp["max_abs_d_pm_V"], dgv(f"max|d| {dgl}", "production"), f"prod max|d| {k}")
    pend = (k == "1064")
    row(f"Re_d_{tag}_{DTAG}", "/".join(f(b1["d_pm_V"][c][0], 4) for c in COMPS), "pm/V", LOT_SHG, SRC_O1,
        f"{ITEM}; {O1DEF}; Re d at {label} (hbar omega {b1['E_eV']:.5f} eV), d_il = chi_ijk/2 in pm/V, {FRAME}, order "
        "d11/d12/d13/d15/d24/d26/d31/d32/d33/d35 (Im d in the source as d_pm_V [Re, Im]); d14, d16, d21, d22, d23, "
        "d25, d34, d36 are zero by point group m (mirror perpendicular to y; not computed, forbidden components 0 in "
        f"G7); production (PBE-D3(BJ) geometry, same protocol; {F_PROD} md5 {m8(F_PROD)}) "
        + "/".join(f(bp["d_pm_V"][c][0], 4) for c in COMPS) + "; O2 " + "/".join(f(b2["d_pm_V"][c][0], 4) for c in COMPS)
        + f"; per-component delta_geom in rows Re_d_{tag}_{DTAG}_delta_geom_O1/O2_optB88geom_ar1083",
        [(F_O1, f"{chi_path(k)}.d_pm_V[dij][0]"), (F_PROD, f"{chi_path(k)}.d_pm_V[dij][0] (production, note)"),
         (F_O2, f"{chi_path(k)}.d_pm_V[dij][0] (O2, note)")], pending=pend)
    pw_pt, kb_pt = pw1["points"][k], kb["samples"]["O1"]["vs_KDP_b_ice"][k]
    same(pw_pt["SA_NO3"]["max_abs_d"], b1["max_abs_d_pm_V"], f"powder O1 max|d| {k}")
    same(kb_pt["max_abs_d_sample"], b1["max_abs_d_pm_V"], f"kdpb O1 max|d| {k}")
    g, n462 = G8B[k], NBS462[k]
    row(f"max_abs_d_{tag}", f(b1["max_abs_d_pm_V"], 4), "pm/V", LOT_SHG, SRC_O1,
        f"{ITEM}; {O1DEF}; max |d| at {label}, component {b1['max_abs_d_component']} (modulus of complex d; Re d in row "
        f"Re_d_{tag}_{DTAG}_optB88geom_ar1083); production {f(bp['max_abs_d_pm_V'], 4)} ({bp['max_abs_d_component']}; "
        f"max_abs_d_{tag}_production_ar1083), O2 {f(b2['max_abs_d_pm_V'], 4)} ({b2['max_abs_d_component']}); delta_geom "
        f"{pc(dgv(f'max|d| {dgl}', 'delta_O1'))} % (O1) / {pc(dgv(f'max|d| {dgl}', 'delta_O2'))} % (O2); ratio to KDP "
        "(same protocol: 10.8.3 (R+AR)/2, NC scissor; KDP keeps its production PBE-D3(BJ) geometry, so these ratios mix "
        f"geometries) max|d| / d36(KDP_a_Fdd2) {f(pw_pt['KDP_a']['d36_t_Re'], 4)} = {f(pw_pt['max_abs_d_over_d36'], 3)} "
        f"({F_PW1} md5 {m8(F_PW1)}), / d36(KDP_b_ice) {f(kb_pt['d36_t_Re_kdp'], 4)} = {f(kb_pt['max_abs_d_over_d36'], 3)} "
        f"({F_KB} md5 {m8(F_KB)}); {G7TXT}; band check G8 462 -> 924 {pc(g['rel_change'])} % "
        f"({'meets' if g['meets_5pct'] else 'FAILS'} the < 5 % limit as written; production "
        f"{pc(g['production_rel_change'])} %; row nband_sum_scan_rel_change_max_abs_d_{tag}_optB88geom_ar1083); "
        f"delta_geom of max|d| depends on the band count: {n462[2]} % at nband_sum 462 (O3 vs production nbs462) vs "
        f"{n462[5]} % at 924 ({F_G8T} md5 {m8(F_G8T)})",
        [(F_O1, f"{chi_path(k)}.max_abs_d_pm_V, max_abs_d_component"),
         (F_DG, f"rows['max|d| {dgl}'] (production, O2, delta_O1, delta_O2: note)"),
         (F_PW1, f"points['{k}'].KDP_a.d36_t_Re, max_abs_d_over_d36 (note)"),
         (F_KB, f"samples.O1.vs_KDP_b_ice['{k}'].d36_t_Re_kdp, max_abs_d_over_d36 (note)"),
         (F_DG, f"G8.points['{k}'] (note)"), (F_G8T, f"line 'max|d| {k}:' (note)"),
         (F_G7, "runs.O1.plan3.omega0_worst, limit (note)")], pending=pend)

KL = [s for s in o1["chi2"]["kleinman_lowest_omega"] if s["status"] == "ok"]
same([s["voigt"] for s in KL], ["d15/d31", "d12/d26", "d24/d32", "d13/d35"], "Kleinman sets")
worst = max(KL, key=lambda s: s["spread"])
WV = worst["voigt"]
same((nbs["runs"][0]["nband_sum"], nbs["runs"][1]["nband_sum"]), (462, 924), "nband_scan_summary run order")
same(worst["spread"], nbs["runs"][1]["kleinman_worst"], "Kleinman worst (analysis vs nband_scan_summary)")
for s in KL:
    same(s["spread"], dgv(f"Kleinman spread {s['voigt']} (lowest omega)", "O1"), f"Kleinman {s['voigt']} O1")
kl_txt = "; ".join(f"{s['set']} ({s['voigt']}) Re chi {f(s['re_chi_pm_V'][0], 4)}, {f(s['re_chi_pm_V'][1], 4)} pm/V, "
                   f"spread {pu(s['spread'], 1)} %" for s in KL)
kp = " / ".join(pu(dgv(f"Kleinman spread {s['voigt']} (lowest omega)", "production"), 1) for s in KL)
k2 = " / ".join(pu(dgv(f"Kleinman spread {s['voigt']} (lowest omega)", "O2"), 1) for s in KL)
k3 = " / ".join(pu(nbs["runs"][0]["kleinman"][s["voigt"]], 1) for s in KL)
row("Kleinman_spread_lowest_omega", pu(worst["spread"], 1), "%", LOT_SHG, SRC_O1,
    f"{ITEM}; {O1DEF}; largest spread of the Kleinman sets at the lowest optic energy {o1['chi2']['lowest_omega_eV']} eV "
    f"(an uncertainty under plan 7.2 (a), not a criterion): {kl_txt}; production {kp} % "
    f"(Kleinman_spread_lowest_omega_production_ar1083); O2 {k2} %; at nband_sum 462 (O3; {F_NBS} md5 {m8(F_NBS)}) {k3} %; "
    f"delta_geom of the largest spread ({WV}) {pc(dgv(f'Kleinman spread {WV} (lowest omega)', 'delta_O1'))} % (O1) / "
    f"{pc(dgv(f'Kleinman spread {WV} (lowest omega)', 'delta_O2'))} % (O2)",
    [(F_O1, "results[0].chi2.kleinman_lowest_omega[].spread (largest), re_chi_pm_V"),
     (F_DG, "rows['Kleinman spread .. (lowest omega)'] (production, O2, delta: note)"),
     (F_NBS, "runs[0].kleinman (O3, note); runs[1].kleinman_worst (check)")])

# ---------------------------------------------------------------- 3. principal n and Delta n (DESIGN 6.3)
LINPTS = [("532nm", "532", "Delta n 532 nm", "n{} 532 nm", "Delta_n_532nm_production_ar1083"),
          ("546nm", "546", "Delta n 546 nm", "n{} 546 nm", None),
          ("1064nm", "1064", "Delta n 1064 nm", "n{} 1064 nm", "Delta_n_1064nm_production_ar1083"),
          ("1550nm", "1550", "Delta n 1550 nm", "n{} 1550 nm", None),
          ("static_IPA", "lowest_omega", "Delta n static (lowest omega)", "n{} static (lowest omega)",
           "Delta_n_static_IPA_production_ar1083")]
SRC_LIN = (f"{F_LIN} (md5 {m8(F_LIN)}; {C}lin1550.py {S8['lin1550']}: scripts/optic_analysis.py {S8['optic_analysis']} "
           f"loaded unchanged with 1550 nm added to its wavelength list, on piserver; input {F_IN1} md5 {m8(F_IN1)}; run "
           f"{S8RUN}/optic_hse; archive {ARCH}/optic_hse)")
for tag, k, dgl, nl, prow in LINPTS:
    if k == "1550":
        blk = lin["runs"]["O1"]["at_1550"]
        same(lin["runs"]["O1"]["control_max_abs_dev_vs_ref"], 0.0, "lin1550 control O1")
        same(lin["runs"]["O1"]["ref_json_md5"], md5(F_O1), "lin1550 ref = O1 analysis")
        src, fld = SRC_LIN, (F_LIN, "runs.O1.at_1550.delta_n; n_principal (note)")
    else:
        blk = o1["linear"]["at"][k]
        src, fld = SRC_O1, (F_O1, f"results[0].linear.at['{k}'].delta_n; n_principal (note)")
    same(blk["delta_n"], dgv(dgl, "O1"), f"Delta n {k} O1")
    for i in (1, 2, 3):
        same(blk["n_principal"][i - 1], dgv(nl.format(i), "O1"), f"n{i} {k} O1")
    nprod = " ".join(f(dgv(nl.format(i), "production"), 5) for i in (1, 2, 3))
    extra = ""
    if k == "546":
        extra = ("; the measured 0.112 at 546 nm (Chem. Sci. 2026 Fig. 5e) is an apparent value for a plate of unstated "
                 "orientation: compare with the orientation range (row Delta_n_546nm_apparent_principal_cuts_optB88geom_ar1083)")
    if k == "lowest_omega":
        extra = f"; at the lowest optic energy {blk['E_eV']:.5f} eV; IPA eps_inf without local fields"
    if k == "1550":
        extra = ("; 1550 nm is not in optic_analysis.py's wavelength list, so lin1550.py adds it; its 1064/532/546/static "
                 "blocks equal the run's analysis JSON exactly (control_max_abs_dev_vs_ref 0.0); the production 1550 nm "
                 "value comes from the archived production linopt through the same script (no production row)")
    pref = f" ({prow})" if prow else (" (in the note of Delta_n_532nm_production_ar1083)" if k == "546" else "")
    row(f"Delta_n_{tag}", f(blk["delta_n"], 5), "-", LOT_LIN, src,
        f"{ITEM}; {O1DEF}; principal n {' '.join(f(x, 5) for x in blk['n_principal'])} (IPA, no local fields; "
        f"principal axes from the full Re eps incl. xz; {FRAME}); Delta n = n_max - n_min; production "
        f"{f(dgv(dgl, 'production'), 5)} (n {nprod}){pref}, O2 {f(dgv(dgl, 'O2'), 5)}; delta_geom "
        f"{pc(dgv(dgl, 'delta_O1'))} % (O1) / {pc(dgv(dgl, 'delta_O2'))} % (O2){extra}",
        [fld, (F_DG, f"rows['{dgl}'], rows['{nl.format('1..3')}'] (production, O2, delta: note)")])

QO, QP, QO2 = q2["runs"]["O1"], q2["runs"]["prod"], q2["runs"]["O2"]
same(QO["md5"], md5(F_O1), "q2 O1 input")
same(QP["md5"], md5(F_PROD), "q2 production input")
CUTK = ["normal || n1 axis: n3 - n2", "normal || n3 axis: n2 - n1", "normal || n2 axis: n3 - n1"]
for kk in (QO, QP, QO2):
    same(sorted(kk["cuts"].values()), [kk["cuts"][c] for c in CUTK], "q2 cut order ascending")
same(QO["ok"], True, "Q2 O1 inside the window")
ax = [[x + 0.0 for x in col] for col in QO["axes_columns"]]   # + 0.0: print -0.0 as +0.0000
row("Delta_n_546nm_apparent_principal_cuts", "/".join(f(QO["cuts"][c], 5) for c in CUTK), "-", LOT_LIN,
    f"{F_Q2} (md5 {m8(F_Q2)}; {C}q2_range.py {S8['q2_range']} with scripts/gonogo_table.py {S8['gonogo_table']} "
    f"apparent_dn_range() imported unchanged, on piserver; input {F_O1} md5 {m8(F_O1)}, Re eps at 546 nm; run "
    f"{S8RUN}/optic_hse)",
    f"{ITEM}; {O1DEF}; apparent birefringence at 546 nm of plates cut normal to a principal axis, ascending: "
    f"{' / '.join(CUTK)}; principal n {' '.join(f(x, 5) for x in QO['n'])} (IPA, no local fields; n1 along "
    f"({ax[0][0]:+.4f}, {ax[0][1]:+.4f}, {ax[0][2]:+.4f}), n2 along +-b, n3 along ({ax[2][0]:+.4f}, {ax[2][1]:+.4f}, "
    f"{ax[2][2]:+.4f}), {FRAME}); over all plate normals the apparent Delta n runs from 0 (optic axes, V_z "
    f"{QO['Vz_deg']:.1f} deg from the n3 axis) to n3 - n1; go/no-go decision Q2 rule (+-{q2['tol_pct']:g} % of the span): "
    f"measured {q2['measured']} within [{f(QO['window'][0], 4)}, {f(QO['window'][1], 4)}]: inside (information only); "
    "production " + "/".join(f(QP["cuts"][c], 5) for c in CUTK)
    + " (Delta_n_546nm_apparent_principal_cuts_production_ar1083), O2 " + "/".join(f(QO2["cuts"][c], 5) for c in CUTK)
    + "; delta_geom of the span (lower / upper end) "
    + f"{pc(dgv('Q2 apparent Delta n span at 546 nm, lower end (smallest principal cut)', 'delta_O1'))} / "
    + f"{pc(dgv('Q2 apparent Delta n span at 546 nm, upper end (n_max - n_min)', 'delta_O1'))} % (O1)",
    [(F_Q2, "runs.O1.cuts; n, axes_columns, Vz_deg, window, ok (note)"), (F_Q2, "runs.prod.cuts, runs.O2.cuts (note)"),
     (F_DG, "rows['Q2 apparent Delta n span ..'] (note)")])

# ---------------------------------------------------------------- 4. powder SHG and PM ratios (DESIGN 6.4)
MEAS = pw1["measured"]
p1064, kb1064 = pw1["points"]["1064"], kb["samples"]["O1"]["vs_KDP_b_ice"]["1064"]
same(p1064["powder_ratio"], dgv("powder ratio x KDP_a 1064 nm", "O1"), "powder a O1")
same(kb1064["powder_ratio"], dgv("powder ratio x KDP_b 1064 nm", "O1"), "powder b O1")
same(kb["samples"]["O1"]["vs_KDP_a_Fdd2"]["1064"]["powder_ratio"], p1064["powder_ratio"], "kdpb KDP_a path = CLI")
same(kb["samples"]["O1"]["md5"], md5(F_O1), "kdpb O1 input")
same(pw1["inputs"]["SA_NO3"]["json"], F_O1, "powder O1 input")
KDPA, KDPB = pw1["inputs"]["KDP"], kb["kdp"]["KDP_b_ice"]
same(KDPA["json"], kb["kdp"]["KDP_a_Fdd2"]["json"], "KDP_a json")
for pt in list(pw1["points"].values()) + list(kb["samples"]["O1"]["vs_KDP_b_ice"].values()):
    same(pt["within_factor_2"], False, "powder ratios outside the x2 window")
same(dg["reading"]["powder_1064_KDP_a"]["above_5_O1"] and dg["reading"]["powder_1064_KDP_b"]["above_5_O1"], True,
     "reading: above 5")
POWDER = ("powder formula scripts/optics_tools.py powder(): <d_par^2> over 40,000 field directions (Fibonacci sphere) of "
          "the full Re d tensor (non-phase-matched powder d_eff^2); rotation-invariant (each tensor in its own "
          f"calculation frame; SA_NO3 {FRAME})")
WIN = f"{MEAS['window'][0]}-{MEAS['window'][1]}"
MEASTXT = (f"measured {MEAS['value']} x KDP (Zhang et al., Chem. Sci. 2026, 17, 9930, doi:10.1039/d5sc09306f, Fig. 5c; "
           "summary.csv powder_SHG_x_KDP_measured)")
READ = ("DESIGN section 7 reading: the ratio stays above 5.0 x KDP_a and x KDP_b, so the geometry is not the reason SAN "
        "lies outside x2 and the Q1 caveats stand as written")
for kdp, pt, prow_name, dlab in (
        ("KDP_a_Fdd2", p1064, "powder_SHG_x_KDP_1064nm_production_ar1083", "powder ratio x KDP_a 1064 nm"),
        ("KDP_b_ice", kb1064, "powder_SHG_x_KDP_b_1064nm_production_ar1083", "powder ratio x KDP_b 1064 nm")):
    if kdp == "KDP_a_Fdd2":
        qn, sh, nbk = "powder_SHG_x_KDP_1064nm", KDPA["scissor_Ha"], KDPA["nband_sum"]
        r1550, rst = pw1["points"]["1550"]["powder_ratio"], pw1["points"]["static"]["powder_ratio"]
        rim, rperp, rmeas = pt["powder_ratio_complex"], pt["powder_ratio_perp"], pt["ratio_to_measured"]
        d2s, d2k = pt["SA_NO3"]["d_par2"], pt["KDP_a"]["d_par2"]
        src = (f"{F_PW1} (md5 {m8(F_PW1)}; validation/optic1083/s18/san_powder_benchmark.py {S8['san_powder_benchmark']} "
               f"unchanged (optics_tools.py {S8['optics_tools']}), on piserver; inputs {F_O1} md5 {m8(F_O1)} and "
               f"{KDPA['json']} md5 {kb['kdp']['KDP_a_Fdd2']['md5'][:8]}; optic run {S8RUN}/optic_hse)")
        fld = [(F_PW1, "points['1064'].powder_ratio; points['1550'|'static'].powder_ratio, powder_ratio_complex, "
                       "powder_ratio_perp, ratio_to_measured, SA_NO3/KDP_a.d_par2 (note)")]
    else:
        qn, sh, nbk = "powder_SHG_x_KDP_b_1064nm", KDPB["scissor_Ha"], KDPB["nband_sum"]
        allb = kb["samples"]["O1"]["vs_KDP_b_ice"]
        r1550, rst = allb["1550"]["powder_ratio"], allb["static"]["powder_ratio"]
        rim, rperp, rmeas = pt["powder_ratio_with_Im"], pt["powder_ratio_perp"], pt["ratio_to_measured"]
        d2s, d2k = pt["d_par2_sample"], pt["d_par2_kdp"]
        src = (f"{F_KB} (md5 {m8(F_KB)}; {C}powder_kdpb.py {S8['powder_kdpb']} importing block()/dtensor() of "
               f"san_powder_benchmark.py {S8['san_powder_benchmark']} and powder() of optics_tools.py {S8['optics_tools']} "
               f"unchanged, on piserver; its regression reproduces validation/optic1083/p6/kdpb_benchmarks.json exactly; "
               f"inputs {F_O1} md5 {m8(F_O1)} and {KDPB['json']} md5 {KDPB['md5'][:8]}; optic run {S8RUN}/optic_hse)")
        fld = [(F_KB, "samples.O1.vs_KDP_b_ice['1064'].powder_ratio; ['1550'|'static'].powder_ratio, powder_ratio_with_Im, "
                      "powder_ratio_perp, ratio_to_measured, d_par2_sample/_kdp (note)")]
        same(kb["regression"]["values"]["1064"]["kdpb"][0], kb["regression"]["values"]["1064"]["kdpb"][1], "kdpb regression")
    lot = (f"SA_NO3 (optB88-vdW geometry) and {kdp} (production PBE-D3(BJ) geometry) on the same optic protocol: ABINIT "
           f"10.8.3 optic (IPA), do_antiresonant .FALSE., SHG = (R+AR)/2; NC HSE scissors {SC_HA} (optB88 recipe) / {sh} "
           f"Ha; nband_sum 924 / {nbk} (11 x nocc each); {POWDER}; ratio = <d_par^2>(SA_NO3) / <d_par^2>({kdp}) at 1064 nm")
    row(qn, f(pt["powder_ratio"], 2), "x KDP", lot, src,
        f"{ITEM}; {O1DEF}; SAN benchmark (PLAN 6.6) on the optB88 geometry (O1): unrounded {f(pt['powder_ratio'], 4)}; "
        f"{MEASTXT}; computed / measured = {f(rmeas, 3)}: OUTSIDE the window {WIN} (above); 1550 nm {f(r1550, 4)} and "
        f"lowest omega {f(rst, 4)} also outside; <d_par^2> SA_NO3 {f(d2s, 5)}, {kdp} {f(d2k, 5)} (pm/V)^2; with Im d "
        f"{f(rim, 4)}; <d_perp^2> ratio {f(rperp, 4)}; production {f(dgv(dlab, 'production'), 4)} ({prow_name}), O2 "
        f"{f(dgv(dlab, 'O2'), 4)}; delta_geom {pc(dgv(dlab, 'delta_O1'))} % (O1) / {pc(dgv(dlab, 'delta_O2'))} % (O2); "
        f"{READ}; {MIXED}; IPA, no local fields; the measurement is phase-matchable while <d_par^2> is the "
        "non-phase-matched average",
        fld + [(F_DG, f"rows['{dlab}'] (production, O2, delta: note)")], pending=True)

PMA = pm1["ratios"]["SA_NO3/KDP_a_Fdd2"]
same(PMA["total"], dgv("PM ratio IPA SA_NO3/KDP_a_Fdd2", "O1"), "PM IPA O1")
same(pm1["inputs"]["SA_NO3"]["md5"], md5(F_O1), "PM O1 input")
same(PMA["within_factor_2"], False, "PM IPA outside the window")
PMLOT = ("phase-matched (PM) powder ratio, large-particle limit (S_PM = 3/8 J_I + 1/2 J_II; "
         f"validation/optic1083/s18/san_phase_matched.py {S8['san_phase_matched']} functions unchanged) from ABINIT 10.8.3 "
         "optic (IPA) Re eps(1064, 532 nm) and (R+AR)/2 d(1064 nm); SA_NO3 optB88-vdW geometry (NC scissor "
         f"{SC_HA} Ha, nband_sum 924) vs KDP_a_Fdd2 production PBE-D3(BJ) geometry (NC scissor "
         f"{pm1['inputs']['KDP_a']['scissor_Ha']} Ha, nband_sum {pm1['inputs']['KDP_a']['nband_sum']}); each crystal in its "
         f"own calculation frame (SA_NO3 {FRAME}; KDP_a Fdd2 x||a_o, y||b_o, z||c)")
pm_other = "; ".join(f"vs {kk.split('/')[1]} {f(pm1['ratios'][kk]['total'], 3)}" for kk in
                     ("SA_NO3/KDP_a_42m", "SA_NO3/KDP_a_42m_nexp", "SA_NO3/KDP_exp"))
row("powder_SHG_PM_x_KDP_a_1064nm_IPA", f(PMA["total"], 3), "x KDP", PMLOT + "; IPA, no local fields",
    f"{F_PM1} (md5 {m8(F_PM1)}; validation/optic1083/s18/san_phase_matched.py {S8['san_phase_matched']} unchanged, on "
    f"piserver; inputs {F_O1} md5 {m8(F_O1)} and {pm1['inputs']['KDP_a']['json']} md5 "
    f"{pm1['inputs']['KDP_a']['md5'][:8]}; optic run {S8RUN}/optic_hse)",
    f"{ITEM}; INFORMATION ONLY (the PLAN 6.6 criterion stays the non-PM <d_par^2> ratio, row "
    f"powder_SHG_x_KDP_1064nm_optB88geom_ar1083); {O1DEF}; SA_NO3/KDP_a_Fdd2 total {f(PMA['total'], 4)} (type I "
    f"{f(PMA['type_I'], 3)}, type II {f(PMA['type_II'], 3)}; meridian {f(PMA['total_meridian'], 3)}; D vectors "
    f"{f(PMA['total_D_vectors'], 3)}; with Im {f(PMA['total_with_Im'], 3)}; x Fresnel {f(PMA['total_x_fresnel'], 3)}) = "
    f"x{f(PMA['vs_measured'], 3)} of the {MEASTXT}: outside the x2 window {WIN} (below); {pm_other}; production "
    f"{f(dgv('PM ratio IPA SA_NO3/KDP_a_Fdd2', 'production'), 4)} ({DGF['pm_prod'][0]} md5 {DGF['pm_prod'][1]}; no "
    "production row, quoted in the notes of powder_SHG_x_KDP_b_1064nm_production_ar1083 and "
    f"powder_SHG_PM_x_KDP_a_1064nm_LF_static_*_ar1083), O2 {f(dgv('PM ratio IPA SA_NO3/KDP_a_Fdd2', 'O2'), 4)}; "
    f"delta_geom {pc(dgv('PM ratio IPA SA_NO3/KDP_a_Fdd2', 'delta_O1'))} % (O1) / "
    f"{pc(dgv('PM ratio IPA SA_NO3/KDP_a_Fdd2', 'delta_O2'))} % (O2); {MIXED}",
    [(F_PM1, "ratios['SA_NO3/KDP_a_Fdd2'].total; type_I, type_II, total_*, vs_measured, "
             "ratios['SA_NO3/KDP_a_42m'|'.._42m_nexp'|'KDP_exp'].total (note)"),
     (F_DG, "rows['PM ratio IPA SA_NO3/KDP_a_Fdd2'] (production, O2, delta: note)")], pending=True)

LFR = lf["samples"]["O1"]["ratios"]
same(lf["samples"]["O1"]["md5"], md5(F_O1), "LF O1 input")
same(lf["control"]["ok"], True, "LF controls")
same(lf["label"], "production DFPT LF ratio reused, not recomputed on the optB88 geometry", "LF label")
PF = lf["production_factors"]["dfpt"]
ang = lf["lf_crystals"]["SA_NO3_O1_LFmul_dfpt"]["own_ipa_axes_vs_production_lf_axes_deg"][0]
angp = lf["lf_crystals"]["SA_NO3_prod_LFmul_dfpt"]["own_ipa_axes_vs_production_lf_axes_deg"][0]
LFI = lf["production_lf_inputs"]
cmax = max(lf["control"]["max_rel_dev"].values())
for form, key, keyipa, dlab, other, prow_name, eqn in (
        ("mul", "LFmul (dfpt axes)/KDP_a_Fdd2 LFmul", "LFmul (ipa axes)/KDP_a_Fdd2 LFmul",
         "PM ratio LFmul SA_NO3/KDP_a_Fdd2 (DFPT axes, main; production LF factors reused)",
         "LFadd (dfpt axes)/KDP_a_Fdd2 LFadd", "powder_SHG_PM_x_KDP_a_1064nm_LF_static_mul_ar1083",
         "multiplicative eps_LF(w) = eps_IPA(w) * eps_LF(0)/eps_IPA(0)"),
        ("add", "LFadd (dfpt axes)/KDP_a_Fdd2 LFadd", "LFadd (ipa axes)/KDP_a_Fdd2 LFadd",
         "PM ratio LFadd SA_NO3/KDP_a_Fdd2 (DFPT axes, main; production LF factors reused)",
         "LFmul (dfpt axes)/KDP_a_Fdd2 LFmul", "powder_SHG_PM_x_KDP_a_1064nm_LF_static_add_ar1083",
         "additive eps_LF(w) = eps_IPA(w) - [eps_IPA(0) - eps_LF(0)]")):
    R1 = LFR[key]
    same(R1["total"], dgv(dlab, "O1"), f"LF {form} O1")
    same(R1["within_factor_2"], False, f"LF {form} outside the window")
    fac = (f"per-axis r {' / '.join(f(x, 6) for x in PF['factor'])}" if form == "mul"
           else f"per-axis shift {' / '.join(f(x, 6) for x in PF['shift'])}")
    lot = (PMLOT + "; Re eps of SA_NO3 (optB88 geometry) corrected per principal axis with the PRODUCTION static "
           f"local-field factors of ABINIT 10.0.3 DFPT eps_inf (PBE, production NC scissor "
           f"{LFI['SA_NO3']['scissor_Ha']} Ha, production PBE-D3(BJ) geometry; {LFI['SA_NO3']['lf_json']} md5 "
           f"{LFI['SA_NO3']['lf_json_md5'][:8]}, case {LFI['SA_NO3']['lf_case']}; {fac}; DFPT principal axes): "
           f"'{lf['label']}'; KDP_a_Fdd2 LF as production ({LFI['KDP_a_Fdd2']['lf_json']} md5 "
           f"{LFI['KDP_a_Fdd2']['lf_json_md5'][:8]}); {eqn}; d not LF-corrected")
    row(f"powder_SHG_PM_x_KDP_a_1064nm_LF_static_{form}", f(R1["total"], 3), "x KDP", lot,
        f"{F_LF} (md5 {m8(F_LF)}; {C}pm_lf_optb88.py {S8['pm_lf_optb88']} with lf_tensor/run_crystal/lf_inputs of "
        f"validation/optic1083/s18/san_pm_lf.py {S8['san_pm_lf']} and san_phase_matched.py {S8['san_phase_matched']} "
        f"unchanged, on piserver; inputs {F_O1} md5 {m8(F_O1)}, {LFI['KDP_a_Fdd2']['json']} md5 "
        f"{LFI['KDP_a_Fdd2']['json_md5'][:8]} and the two production LF files; optic run {S8RUN}/optic_hse)",
        f"{ITEM}; INFORMATION ONLY, APPROXIMATE ('{lf['label']}'; static LF correction, no dispersion of the LF effect, "
        f"IPA d unchanged); {O1DEF}; like-for-like PM ratio, {form} form on both: {f(R1['total'], 4)} (type I "
        f"{f(R1['type_I'], 3)}, type II {f(R1['type_II'], 3)}; meridian {f(R1['total_meridian'], 4)}) = "
        f"x{f(R1['vs_measured'], 3)} of the {MEASTXT}: outside the x2 window {WIN} (below); the "
        f"{'add' if form == 'mul' else 'mul'} form gives {f(LFR[other]['total'], 4)}; own-IPA-axes variant "
        f"{f(LFR[keyipa]['total'], 4)} (the optB88 static IPA axes lie {ang:.2f} deg from the production LF axes; "
        f"production's own IPA axes {angp:.2f} deg); production {f(dgv(dlab, 'production'), 4)} ({prow_name}), O2 "
        f"{f(dgv(dlab, 'O2'), 4)}; delta_geom {pc(dgv(dlab, 'delta_O1'))} % (O1) / {pc(dgv(dlab, 'delta_O2'))} % (O2); "
        f"controls reproduce validation/optic1083/s18/san_pm_lf.json and san_phase_matched.json to {cmax:.1e} relative; "
        f"{MIXED}",
        [(F_LF, f"samples.O1.ratios['{key}'].total; type_I, type_II, total_meridian, vs_measured, "
                f"ratios['{keyipa}'|'{other}'].total (note)"),
         (F_LF, "label, production_factors.dfpt, lf_crystals[..].own_ipa_axes_vs_production_lf_axes_deg, control (note)"),
         (F_DG, f"rows['{dlab}'] (production, O2, delta: note)")], pending=True)

# ---------------------------------------------------------------- 5. delta_geom rows (DESIGN 6.5), O1 and O2
SCALE = dg["reading"]["scissor_pm_0p3eV_production"]


def scale_txt(key):
    s = SCALE[key]
    return (f"for scale, the production scissor -0.3 / +0.3 eV moved it {pc(s['minus300'], 1)} / {pc(s['plus300'], 1)} % "
            f"({DGF['prod_m300'][0]} md5 {DGF['prod_m300'][1]} / {DGF['prod_p300'][0]} md5 {DGF['prod_p300'][1]})")


CMP = {"O1": ("protocol-identical: both runs use the production optic protocol with each geometry's own NC HSE "
              f"scissor (optB88 {SC_HA} Ha, production {SCP_HA} Ha)"),
       "O2": (f"geometry only: the production optic input (f8e13d8f, NC HSE scissor {SCP_HA} Ha) on the optB88 EVK/GSR vs "
              "production")}
RUNDIR = {"O1": "optic_hse", "O2": "optic_hse_prodsc"}
DSPECS = []   # (base quantity, [delta_geom labels], what, production file key, O file key, extra, pending, kind)
for tag, k, dgl, label in PTS:
    DSPECS.append((f"Re_d_{tag}_{DTAG}", [f"Re {c} {dgl}" for c in COMPS],
                   f"Re d11/d12/d13/d15/d24/d26/d31/d32/d33/d35 at {label} (pm/V; O1 values in row "
                   f"Re_d_{tag}_{DTAG}_optB88geom_ar1083)", "prod", "{O}", None, k == "1064", "d"))
for tag, k, dgl, label in PTS:
    DSPECS.append((f"max_abs_d_{tag}", [f"max|d| {dgl}"], f"max|d| at {label} (pm/V)", "prod", "{O}",
                   (k, f"max|d| {dgl}"), k == "1064", "maxd"))
DSPECS.append(("Kleinman_spread_lowest_omega", [f"Kleinman spread {WV} (lowest omega)"],
               f"the largest Kleinman spread at the lowest optic energy, set {worst['set']} ({WV}) in production, O1 and O2 "
               "(fraction)", "prod", "{O}", None, False, "kl"))
for kk in ("production", "O2"):
    same(max(("d15/d31", "d12/d26", "d24/d32", "d13/d35"),
             key=lambda v: dgv(f"Kleinman spread {v} (lowest omega)", kk)), WV, f"largest Kleinman set ({kk})")
for tag, k, dgl, nl, prow in LINPTS:
    sk = {"532": "Delta n 532", "546": "Delta n 546", "1064": "Delta n 1064", "lowest_omega": "Delta n lowest_omega"}.get(k)
    DSPECS.append((f"Delta_n_{tag}", [dgl], f"{dgl} (IPA)", "lin" if k == "1550" else "prod",
                   "lin" if k == "1550" else "{O}", (k, sk, nl), False, "dn"))
DSPECS.append(("Delta_n_546nm_apparent_principal_cuts_lower_upper",
               ["Q2 apparent Delta n span at 546 nm, lower end (smallest principal cut)",
                "Q2 apparent Delta n span at 546 nm, upper end (n_max - n_min)"],
               "the Q2 orientation span of the apparent Delta n at 546 nm, lower end (smallest principal cut) / upper end "
               "(n_max - n_min)", "q2", "q2", None, False, "q2"))
DSPECS.append(("powder_SHG_x_KDP_1064nm", ["powder ratio x KDP_a 1064 nm"],
               "the non-PM powder ratio <d_par^2>(SA_NO3)/<d_par^2>(KDP_a_Fdd2) at 1064 nm", "pw_prod", "pw_{O}", None,
               True, "pw"))
DSPECS.append(("powder_SHG_x_KDP_b_1064nm", ["powder ratio x KDP_b 1064 nm"],
               "the non-PM powder ratio <d_par^2>(SA_NO3)/<d_par^2>(KDP_b_ice) at 1064 nm", "kb_prod", "kb", None, True,
               "pw"))
DSPECS.append(("powder_SHG_PM_x_KDP_a_1064nm_IPA", ["PM ratio IPA SA_NO3/KDP_a_Fdd2"],
               "the PM large-particle ratio S_PM(SA_NO3)/S_PM(KDP_a_Fdd2) at 1064 nm, IPA", "pm_prod", "pm_{O}", None,
               True, "pm"))
for form, nm in (("mul", "multiplicative"), ("add", "additive")):
    DSPECS.append((f"powder_SHG_PM_x_KDP_a_1064nm_LF_static_{form}",
                   [f"PM ratio LF{form} SA_NO3/KDP_a_Fdd2 (DFPT axes, main; production LF factors reused)"],
                   f"the PM ratio with the static LF correction, {nm} form, DFPT axes", "lf_prod", "lf", None, True, "lf"))

for base, labels, what, pkey, okey, extra, pend, kind in DSPECS:
    for O in ("O1", "O2"):
        sib = "O2" if O == "O1" else "O1"
        ok = okey.format(O=O)
        value = "/".join(pc(dgv(lb, f"delta_{O}")) for lb in labels)
        pvals = "/".join(f"{dgv(lb, 'production'):.6g}" for lb in labels)
        ovals = "/".join(f"{dgv(lb, O):.6g}" for lb in labels)
        lot = (f"delta_geom = X(optB88-vdW geometry)/X(production PBE-D3(BJ) geometry) - 1 (DESIGN section 6.5); "
               f"comparison {O} vs production, {CMP[O]}; ABINIT 10.8.3 optic (IPA), do_antiresonant .FALSE., SHG = "
               f"(R+AR)/2, nband_sum 924, {NUM}, DFPT DDK route R; {GEOM}; {FRAME}")
        if kind in ("pw", "pm", "lf"):
            lot += ("; SHG ratios to KDP with the same protocol; the KDP reference keeps its production PBE-D3(BJ) "
                    "geometry and result in both terms (mixed geometry), so the ratio's delta_geom is the SA_NO3 change alone")
        pp, op = DGF[pkey], DGF[ok]
        src = (f"{F_DG} (md5 {m8(F_DG)}; {C}delta_geom.py {S8['delta_geom']} on piserver; production {pp[0]} md5 {pp[1]}, "
               f"{O} {op[0]} md5 {op[1]}; optic runs snlo-s1:/data/runs/ar1083/SA_NO3/production_ar1083 (production) and "
               f"{S8RUN}/{RUNDIR[O]} ({O}))")
        note = (f"{ITEM}; delta_geom of {what}, {O} vs production: production {pvals} -> {O} {ovals}; delta_geom {value} %; "
                f"the {sib} comparison is row {base}_delta_geom_{sib}_optB88geom_ar1083")
        if kind == "maxd":
            kk, lab = extra
            n462 = NBS462[kk]
            note += (f"; geometry entry of the error budget (DESIGN section 7: |delta_geom| of max|d|, Delta n and the powder "
                     f"ratio); {scale_txt(lab)}; band dependence: delta_geom of max|d| (O1-type pairing) is {n462[2]} % at "
                     f"nband_sum 462 (O3 vs production nbs462) vs {n462[5]} % at 924 ({F_G8T} md5 {m8(F_G8T)}); G8 "
                     f"{pc(G8B[kk]['rel_change'])} % ({'meets' if G8B[kk]['meets_5pct'] else 'FAILS'} < 5 % as written)")
        if kind == "dn":
            kk, sk, nl = extra
            nd = "/".join(pc(dgv(nl.format(i), f"delta_{O}")) for i in (1, 2, 3))
            note += f"; principal n1/n2/n3 delta_geom {nd} %; geometry entry of the error budget"
            if sk:
                note += f"; {scale_txt(sk)}"
            if O == "O1" and kk in DN462:
                note += (f"; at nband_sum 462 (O3 vs production nbs462) delta_geom {DN462[kk][2]} % ({F_G8T} md5 "
                         f"{m8(F_G8T)})")
        if kind == "kl":
            allk = "/".join(pc(dgv(f"Kleinman spread {v} (lowest omega)", f"delta_{O}"))
                            for v in ("d15/d31", "d12/d26", "d24/d32", "d13/d35"))
            note += (f"; all four sets d15/d31, d12/d26, d24/d32, d13/d35: {allk} % (relative change of each spread; "
                     "the spreads are an uncertainty, not a criterion)")
        if kind == "pw":
            note += f"; geometry entry of the error budget; {READ}; {MIXED}"
        if kind in ("pm", "lf"):
            note += f"; INFORMATION ONLY (PM); {MIXED}"
            if kind == "lf":
                note += f"; '{lf['label']}'"
        if kind == "q2":
            note += (f"; information only (decision Q2: measured {q2['measured']} inside the +-{q2['tol_pct']:g} % window "
                     "for production, O1 and O2)")
            same((QP["ok"], QO["ok"], QO2["ok"]), (True, True, True), "Q2 inside for all three")
        row(f"{base}_delta_geom_{O}", value, "%", lot, src, note,
            [(F_DG, f"rows[{' | '.join(repr(lb) for lb in labels)}].delta_{O}; production, {O} (note)")], pending=pend)

# ---------------------------------------------------------------- 6. G8 band check O3 -> O1 (DESIGN 6.6)
G8LAB = {"1064": "1064 nm", "1550": "1550 nm", "static": "static"}
for tag, k, dgl, label in PTS:
    st, g = STEP[k], G8B[k]
    top = sorted(((v["change_of_max_b"], c) for c, v in st["components"].items()), reverse=True)[:3]
    g8_other = "; ".join(f"{G8LAB[kk2]} {pc(G8B[kk2]['rel_change'])} % ({'meets' if G8B[kk2]['meets_5pct'] else 'FAILS'})"
                         for kk2 in ("1064", "1550", "static") if kk2 != k)
    re_txt = "no Re sign change" if not st["re_sign_changes"] else f"Re sign changes {st['re_sign_changes']}"
    row(f"nband_sum_scan_rel_change_max_abs_d_{tag}", pu(st["rel_change"]), "%",
        f"ABINIT 10.8.3 optic (IPA, length gauge), do_antiresonant .FALSE., SHG = (R+AR)/2 (chi_scale 0.5); optB88 "
        f"optic_hse.in (O1, md5 {m8(F_IN1)}) and optic_hse_nbs462.in (O3, md5 {m8(F_IN3)}) with the optB88 NC HSE scissor "
        f"{SC_HA} Ha ({F_SC}); the two inputs differ only in nband_sum (462 / 924); same DDK EVK files (s8, EVK x/y/z md5 "
        f"{EVK}); nband 1020, converged bands 924 (nbdbuf 96); {NUM}; {GEOM}; {FRAME}; O3 4 ranks, O1 6 ranks on s8, "
        "same optic binary c038e3cd",
        f"{F_G8} (md5 {m8(F_G8)}; validation/optic1083/reruns/scan_doubling.py {S8['scan_doubling']} --pairs 462:924 "
        f"unchanged, on piserver; inputs {F_O3} md5 {m8(F_O3)} (O3: {S8RUN}/optic_hse_nbs462, 4 ranks) and {F_O1} md5 "
        f"{m8(F_O1)} (O1: {S8RUN}/optic_hse, 6 ranks); archive {ARCH})",
        f"{ITEM}; DESIGN section 7 gate G8 = plan 7.2 (a) band check over the last doubling 462 -> 924 (limit < 5 %, as "
        f"production; {G8CONV}): max|d| at {label} {f(st['max_abs_d_a'], 4)} ({st['comp_a']}) -> {f(st['max_abs_d_b'], 4)} "
        f"({st['comp_b']}) pm/V, {pc(st['rel_change'])} %: {'meets' if st['meets_5pct'] else 'FAILS'} the limit as "
        f"written; production {pc(g['production_rel_change'])} % (nband_sum_scan_rel_change_max_abs_d_1064nm_ar1083 and "
        f"its note); {g8_other}; components change by up to "
        + ", ".join(f"{c} {pu(v, 1)} %" for v, c in top)
        + f" of max|d| (largest {st['worst_component']}), {re_txt}; the largest component changes {st['comp_a']} -> "
          f"{st['comp_b']}; Delta n(1064) 462 -> 924 {pc(nbs['verdict']['rel_change_delta_n_1064'])} % "
          f"({F_NBS} md5 {m8(F_NBS)}); delta_geom of max|d| at 462 bands {NBS462[k][2]} % vs {NBS462[k][5]} % at 924 "
          f"({F_G8T} md5 {m8(F_G8T)})",
        [(F_G8, f"steps[462->924].points['{k}'].rel_change; max_abs_d_a/b, comp_a/b, components[].change_of_max_b, "
                "worst_component, re_sign_changes (note)"),
         (F_DG, f"G8.points['{k}'].production_rel_change, meets_5pct (note)"),
         (F_NBS, "verdict.rel_change_delta_n_1064 (note)"), (F_G8T, f"line 'max|d| {k}:' (note)")],
        pending=(k == "1064"))

# ---------------------------------------------------------------- write CSV, map, README
os.makedirs(A.outdir, exist_ok=True)
buf = io.StringIO()
w = csv.writer(buf, lineterminator="\r\n")
w.writerow(HEADER)
for r in ROWS:
    rec = ["SA_NO3", r["quantity"], r["value"], r["unit"], r["lot"], r["source"], A.date, A.commit, r["note"]]
    for v in rec:
        if not v or "\n" in v or "\r" in v:
            sys.exit(f"STOP: empty or multi-line field in {r['quantity']}")
        if any(ord(ch) > 126 for ch in v):
            sys.exit(f"STOP: non-ASCII character in {r['quantity']}: {v!r}")
    w.writerow(rec)
csv_path = os.path.join(A.outdir, "candidate_rows.csv")
with open(csv_path, "w", newline="") as fh:
    fh.write(buf.getvalue())
with open(csv_path, newline="") as fh:
    back = list(csv.reader(fh))
same(back[0], HEADER, "header round trip")
same(len(back) - 1, len(ROWS), "row count round trip")
with open(csv_path, "rb") as fh:
    raw = fh.read()
same(raw.count(b"\r\n"), raw.count(b"\n"), "CRLF line ends")
same(raw.count(b"\r\n"), len(ROWS) + 1, "one CRLF per record")
csv_md5 = hashlib.md5(raw).hexdigest()

mp = dict(csv="candidate_rows.csv", csv_md5=csv_md5, commit=A.commit, date=A.date, n_rows=len(ROWS),
          n_pending=sum(r["pending"] for r in ROWS), inputs=dict(sorted(INPUTS.items())), scripts=SCRIPTS,
          rows=[dict(n=i + 1, quantity=r["quantity"], value=r["value"], unit=r["unit"], pending=r["pending"],
                     fields=[list(x) for x in r["fields"]]) for i, r in enumerate(ROWS)])
with open(os.path.join(A.outdir, "candidate_rows_map.json"), "w") as fh:
    json.dump(mp, fh, indent=1)
    fh.write("\n")

L = []
L.append("# Item 3.6, step C.2: candidate rows for `results/summary.csv`")
L.append("")
L.append("SA_NO3 optics on the optB88-vdW geometry (DESIGN.md section 10 C.2). **Candidates only:** nothing was appended to "
         "`results/summary.csv`, nothing was committed or pushed.")
L.append("")
L.append("## Files")
L.append("")
L.append(f"- `candidate_rows.csv`: {len(ROWS)} rows + header, md5 `{csv_md5}`. Header and column order = "
         "`results/summary.csv`; CRLF line ends; ASCII only; `system` SA_NO3; `date` "
         f"{A.date}; `git_commit` {A.commit} (`git rev-parse --short HEAD` on the Pi when the rows were made).")
L.append("- `candidate_rows_map.json`: the same mapping as the table below, machine-readable, plus the md5 of every "
         "input read.")
L.append(f"- `make_candidate_rows.py` (this generator) ran on piserver in a staged repo mirror "
         "(`/data/runs/item36_c/c2_rows/repo`, stdlib python3 only); `stage_rows.sh` staged the inputs with md5 checked on "
         "piserver and pulled the outputs back with md5 on both ends.")
L.append("")
L.append("## How the rows were made")
L.append("")
L.append("- Every value is a field of a step C.1 output (or of the optB88 scissor file), read by the generator; the "
         "table below names the file and the field. Nothing is computed: fractions are multiplied by 100 for % and "
         "values are rounded for display only (d, max|d| 4 decimals; n, Delta n 5; powder x KDP 2 as the production "
         "rows; PM 3 as the production LF rows; delta_geom and the G8 change 2 decimals in %).")
L.append("- The generator asserts that the O1, O2 and production numbers carried by `c1_delta/delta_geom.json` equal "
         "the primary files exactly, that every md5 recorded in those files equals the staged file, that O1/O3 use the "
         "optB88 scissor and O2 the production one, that O2's input is the production `optic_hse.in` f8e13d8f, and "
         "that no candidate quantity already exists in `results/summary.csv`.")
L.append("- Quantity names = the production names with the suffix `_optB88geom_ar1083` (DESIGN section 6). Where no "
         "production row exists, the name follows the nearest existing pattern: `E_gap_Gamma_PBE_NC`, "
         "`E_gap_Gamma_HSE06_NC`, `scissor_NC` as for SA_Cl/SA_SO4; `delta_NC` for DESIGN 6.1's delta_NC; "
         "`Re_d_<point>_d11_..._d35` for the full Re d tensor (the production rows list it in the max|d| note; "
         "pattern as `d_OG_static_d11_..._pm_per_V`); `Delta_n_546nm`, `Delta_n_1550nm`; "
         "`powder_SHG_PM_x_KDP_a_1064nm_IPA`; `<base>_delta_geom_O1` / `_O2`; "
         "`Delta_n_546nm_apparent_principal_cuts_lower_upper_delta_geom_*` (the delta of the two span ends, the "
         "smallest and the largest principal cut).")
L.append("- `source_file` = the repo file the value is read from, with its md5 prefix, the script that made it, the "
         "original machine path (`snlo-s8:/data/runs/...` for the optic runs, `piserver:`/`msi:` for the scissor runs) "
         "and the Pi archive path, in the parenthesis, as in the production rows (summary.csv L180-L216).")
L.append("- `level_of_theory` follows the production rows (L180-L216, L153, L193) with the optB88 geometry, the "
         "optB88 NC scissor and the s8 chain stated. Every tensor row and every delta_geom row states the frame: "
         "calculation frame x||a, y||b, z = x cross y (Cc, point group m).")
L.append("- O1 = the production optic protocol on the optB88 geometry (optB88 NC scissor 0.0600998 Ha); O2 = the "
         "optB88 geometry at the production scissor 0.0597507 Ha (the production optic input f8e13d8f); O3 = O1 at "
         "nband_sum 462. The absolute rows are O1 (protocol-identical, DESIGN 6.2-6.4); O2 values are in the notes "
         "and in the `_delta_geom_O2` rows. delta_geom = X(optB88)/X(production) - 1.")
L.append("- SHG is quoted as ratios to KDP with the same protocol (max|d|/d36 in the max|d| notes; powder and PM "
         "rows). KDP keeps its production PBE-D3(BJ) geometry, so every x KDP row says MIXED GEOMETRY.")
L.append("- The PM rows with local fields carry the label 'production DFPT LF ratio reused, not recomputed on the "
         "optB88 geometry' (from `c1_pm/pm_lf_optb88.json`).")
L.append("")
if G8RULED:
    L.append(f"## The G8 ruling marker ({mp['n_pending']} rows): Anantha ruling G8-A, 1 Dec 2026")
    L.append("")
    L.append(f"Ruling record `{A.g8_ruling}`. The rows below marked P start their note with `[Accepted, Anantha ruling G8-A ...]` (the former `[PENDING: G8 ruling ...]` marker), which gives G8 as written and the 693 -> 924 step read from `{F_O4}`. History of the marker:")
else:
    L.append(f"## The `[PENDING: G8 ruling ...]` marker ({mp['n_pending']} rows)")
L.append("")
L.append("Gate G8 of DESIGN section 7 (462 -> 924 change of max|d| < 5 %) FAILS at 1064 nm as written "
         f"({pc(G8B['1064']['rel_change'])} %); 1550 nm ({pc(G8B['1550']['rel_change'])} %) and static "
         f"({pc(G8B['static']['rel_change'])} %) pass ({G8CONV}). RESULT.md section 10 item 1 leaves the reporting "
         "to the lead or "
         "Anantha. As in the B5 precedent (`validation/b5_own_hw_20261124/SA_NO3_RESULT.md`), the rows whose value "
         "rests on the 1064 nm SHG (Re d and max|d| at 1064 nm, both powder ratios, the three PM ratios, their "
         "delta_geom rows and the G8 1064 nm row) start their note with `[PENDING: G8 ruling ...]`. "
         "`tools/append_rows.py` refuses any file with that marker, so the file cannot be appended before the ruling. "
         "After the ruling, replace the marker with the ruling text (as in B5: `[Accepted, Anantha ruling ...]`) or "
         "drop the affected rows; the other rows carry no marker. The 1550 nm, static and linear rows and the gaps "
         "do not depend on the 1064 nm band check, but their notes give the band dependence of delta_geom where it "
         "applies.")
L.append("")
L.append("## Inputs read (md5)")
L.append("")
L.append("| File | md5 |")
L.append("|---|---|")
for k2, v in sorted(INPUTS.items()):
    L.append(f"| `{k2}` | `{v}` |")
L.append("")
L.append("## Row map")
L.append("")
L.append("P = carries the G8 marker (`[PENDING` before the ruling, `[Accepted, Anantha ruling G8-A` after it). Fields: JSON paths into the file; '(note)' = used only in the note.")
L.append("")
L.append("| # | quantity | value | unit | P | read from: file (md5) -> field |")
L.append("|---|---|---|---|---|---|")
for i, r in enumerate(ROWS):
    flds = "<br>".join(f"`{fl}` ({m8(fl)}) -> {fd}" for fl, fd in r["fields"])
    L.append(f"| {i + 1} | `{r['quantity']}` | {r['value']} | {r['unit']} | {'P' if r['pending'] else ''} | "
             f"{flds.replace('|', chr(92) + '|')} |")
L.append("")
with open(os.path.join(A.outdir, "candidate_rows_README.md"), "w") as fh:
    fh.write("\n".join(L))

print(f"{len(ROWS)} rows ({mp['n_pending']} with the G8 marker) -> {csv_path} md5 {csv_md5}")
for i, r in enumerate(ROWS):
    print(f"{i + 1:3d} {'P' if r['pending'] else ' '} {r['quantity']} = {r['value']} {r['unit']}")
