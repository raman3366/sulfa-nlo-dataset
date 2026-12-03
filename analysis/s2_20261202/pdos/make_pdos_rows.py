#!/usr/bin/env python3
"""make_pdos_rows.py -- S2 track pdos (2 Dec 2026): candidate results/summary.csv rows for the fragment PDOS and the PBE
band-edge character (HANDOVER Stage 2; decision S2-2; default D-12). Stdlib only; reads the md5-checked outputs of
pdos_fragments.py (out/pdos_fragments.json) and check_pdos_independent.py (out/independent_check.json), and
results/summary.csv (append-only; its first 624 lines are checked). It computes nothing new: every value is a field of
out/pdos_fragments.json, x 100 for percentages, rounded once. Notes also quote out/window_fine.json (pdos_window_fine.py,
added after VERIFY.md: grid-step window sensitivity W = 0.48 / 0.52 eV and the KDP K-orbital split of the K share).

Writes, in this folder: candidate_rows.csv (header = summary.csv line 1; csv.writer(lineterminator='\\r\\n');
git_commit = PENDING_COMMIT; date 2026-12-02), candidate_rows_map.json (row -> JSON fields and full-precision values,
md5 of every cited file) and README.md.

usage (from any directory; paths are resolved from this file):
  python3 -I make_pdos_rows.py              write the three files
  python3 -I make_pdos_rows.py --check      regenerate in memory and compare byte for byte with the three files
                                            (the git_commit field of candidate_rows.csv excepted); exit 1 on a difference
  python3 -I make_pdos_rows.py --commit H   --check, then verify that commit H holds every cited repo file with the
                                            cited md5 (summary.csv: its first 624 lines), then stamp git_commit = H
"""
import argparse
import csv
import hashlib
import io
import json
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
REL = "analysis/s2_20261202/pdos"
GEN = f"{REL}/make_pdos_rows.py"
F_CSV, F_MAP, F_README = "candidate_rows.csv", "candidate_rows_map.json", "README.md"
DATE = "2026-12-02"
PENDING = "PENDING_COMMIT"
SUMMARY, SUMMARY_LINES, SUMMARY_MD5 = "results/summary.csv", 624, "dd238c49e0b1cae8fec84ceb8dc2ffe8"
MAIN = f"{REL}/out/pdos_fragments.json"
CHECK = f"{REL}/out/independent_check.json"
SCRIPTS = [f"{REL}/pdos_fragments.py", f"{REL}/check_pdos_independent.py", f"{REL}/plot_quicklook.py"]
OUTS = [MAIN, CHECK, f"{REL}/out/curves/MD5SUMS", f"{REL}/out/pdos_quicklook.png"]
FINE_SCRIPT, FINE = f"{REL}/pdos_window_fine.py", f"{REL}/out/window_fine.json"
UPF_NAME, UPF_MD5 = "K.pbe-spn-kjpaw_psl.1.0.0.UPF", "7d58810084cac21f60fbe77ea2b688fd"
UPF_ARCHIVE = f"/root/sulfa-nlo-archive/pseudo/sssp/{UPF_NAME}"
# The independent verifier's own numbers (VERIFY.md section 4; msi ~/s2_20261202_verify/pdos): anion % of the route-B
# windows at W = 0.48 / 0.50 / 0.52 eV (wsens.py md5 2e8e638e -> wsens_out.txt md5 89459b02, 2 decimals) and the K
# share by pdos_atm wfc# 1-4 in the CB 0.5 eV window (k_orbitals.py md5 cf13c802 -> k_orbitals_out.txt md5 f2ffff6e,
# 1 decimal). window_fine.json must agree to the printed digits.
VERIFY_W = {"KDP_a_Fdd2": ((99.28, 99.26, 99.24), (41.50, 41.54, 41.57)),
            "KDP_b_ice": ((99.34, 99.34, 99.34), (40.17, 40.18, 40.19)),
            "KDP_c_midH": ((99.28, 99.25, 99.23), (38.84, 38.88, 38.90)),
            "SA_NO3": ((71.59, 65.89, 60.88), (46.41, 45.51, 44.65)),
            "SA_H2PO4": ((30.50, 32.92, 34.86), (0.65, 0.65, 0.65)),
            "SA_ClO4": ((62.15, 61.97, 61.76), (0.29, 0.29, 0.30)),
            "SA_Cl": ((60.64, 60.54, 60.47), (0.55, 0.53, 0.51)),
            "SA_SO4": ((56.68, 56.28, 55.59), (0.22, 0.22, 0.22))}
VERIFY_K = {"KDP_a_Fdd2": (0.9, 48.3, 0.1, 9.1), "KDP_b_ice": (0.9, 50.6, 0.1, 8.3), "KDP_c_midH": (0.9, 51.0, 0.1, 9.1)}
VERIFY_SRC = ("the verifier's own integrals on msi (VERIFY.md section 4; wsens.py md5 2e8e638e -> wsens_out.txt md5 "
              "89459b02)")
FW = ("0.48", "0.50", "0.52")
# md5 of the (system, quantity, value, unit) columns of the 74 rows that VERIFY.md checked (candidate file md5 7158245d):
# the fixes after VERIFY.md change notes, level_of_theory of the spilling rows and md5 prefixes only, never a value
REVIEWED = ("7158245deb23ec856d417d6fe68f7ce9", 74, "8a5c33ae6be259cb92c5ca30fe59b01b")
STEEP_PTS = 1.0                   # points per grid step above which a note warns that the share is W-sensitive
DECISION = ("reports/decisions/2026-12-02_S2_start.md", "bb411a5fb8c4a46a96aa45eeede8b722")
DEFAULTS = ("reports/s2_20261202/S2_DEFAULTS.md", "fbcb40a458d1d428dd2aec143f1a62ea")
A6 = ("reports/s2_20261202/inventory/A6_pdos_inputs.md", "6661917482b4d7a977cd6ae297529014")
CF = ("analysis/pyscf_prod_20261126/check_fragments.py", "b6ac0c055281f39d1a604c80ac408af2")
SYSTEMS = ["KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH", "SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4"]
SALTS = ["SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4"]
ANION_NAME = {"KDP_a_Fdd2": "H2PO4-", "KDP_b_ice": "H2PO4-", "KDP_c_midH": "H2PO4- (P, O, H network)",
              "SA_NO3": "NO3-", "SA_H2PO4": "H2PO4-", "SA_ClO4": "ClO4-", "SA_Cl": "Cl-", "SA_SO4": "SO4(2-)"}
CATION_NAME = {s: "K+" for s in SYSTEMS[:3]}
CATION_NAME.update({s: "4-sulfamoylanilinium C6H9N2O2S+" for s in SALTS})
SIDE = {"VB": "VB_top", "CB": "CB_bottom"}
LABEL = "PBE (SSSP US/PAW) band-edge character on the PBE+D3(BJ) fixed-cell geometry"
LABEL_S = "PBE (SSSP US/PAW) Loewdin projection quality on the PBE+D3(BJ) fixed-cell geometry"

INPUTS = {}


def md5b(b):
    return hashlib.md5(b).hexdigest()


def md5(rel):
    if rel not in INPUTS:
        with open(os.path.join(REPO, rel), "rb") as f:
            INPUTS[rel] = md5b(f.read())
    return INPUTS[rel]


def m8(rel):
    return md5(rel)[:8]


def stop(msg):
    sys.exit(f"STOP: {msg}")


def pct(x):
    return f"{100.0 * x:.1f}"


def spp(x):                       # signed percentage points
    s = f"{100.0 * x:+.1f}"
    return "+0.0" if s == "-0.0" else s


def summary_rows():
    raw = open(os.path.join(REPO, SUMMARY), "rb").read()
    head = b"".join(raw.splitlines(keepends=True)[:SUMMARY_LINES])
    if md5b(head) != SUMMARY_MD5:
        stop(f"{SUMMARY}: first {SUMMARY_LINES} lines differ from md5 {SUMMARY_MD5}")
    rows = list(csv.reader(io.StringIO(raw.decode(), newline="")))
    return rows


def build():
    INPUTS.clear()
    for rel, m in (DECISION, DEFAULTS, A6, CF):
        if md5(rel) != m:
            stop(f"{rel} md5 {md5(rel)} != {m}")
    S = summary_rows()
    hdr = S[0]
    have = {(r[0], r[1]) for r in S[1:] if len(r) >= 2}
    gap_line = {}
    for i, r in enumerate(S[:SUMMARY_LINES], 1):
        if i > 1 and r[1] == "E_gap_PBE_band_edges":
            if r[0] in gap_line:
                stop(f"duplicate E_gap_PBE_band_edges for {r[0]}")
            gap_line[r[0]] = (i, r[2], r[5])
    M = json.loads(open(os.path.join(REPO, MAIN), "rb").read())
    C = json.loads(open(os.path.join(REPO, CHECK), "rb").read())
    md5(MAIN), md5(CHECK)
    if not C.get("ALL_PASS") or C["main_json_md5"] != md5(MAIN):
        stop("independent check did not pass on this pdos_fragments.json")
    for rel in SCRIPTS:
        md5(rel)
    if M["script_md5"] != md5(SCRIPTS[0]) or C["script_md5"] != md5(SCRIPTS[1]):
        stop("the JSONs were not made by the scripts in this folder")
    if M["check_fragments"]["md5"] != CF[1]:
        stop("check_fragments md5")
    curve_sums = dict(l.split()[::-1] for l in open(os.path.join(REPO, OUTS[2])))
    F = json.loads(open(os.path.join(REPO, FINE), "rb").read())
    md5(FINE), md5(FINE_SCRIPT)
    if (F["script_md5"] != md5(FINE_SCRIPT) or F["main_json_md5"] != md5(MAIN) or
            F["pdos_fragments_py_md5"] != md5(SCRIPTS[0]) or not F["ALL_PASS"]):
        stop(f"{FINE} was not made by {FINE_SCRIPT} from this {MAIN}, or its self-check failed")
    if F["K_upf"]["file"] != UPF_NAME or F["K_upf"]["md5"] != UPF_MD5:
        stop("K UPF")
    for sid in SYSTEMS:
        fs = F["systems"][sid]
        if not fs["self_check"]["PASS"] or set(fs["fine"]) != set(FW):
            stop(f"{FINE}: {sid} self-check")
        for side_i, side in enumerate(("VB", "CB")):
            for c, v in M["systems"][sid]["routeB"]["windows"]["0.5"][side]["fraction"].items():
                if abs(fs["fine"]["0.50"][side]["fraction"][c] - v) > 1e-12:
                    stop(f"{FINE}: {sid} {side} {c} at W = 0.50 differs from {MAIN}")
            for w, ref in zip(FW, VERIFY_W[sid][side_i]):
                if abs(100.0 * fs["fine"][w][side]["fraction"]["anion"] - ref) > 0.006:
                    stop(f"{FINE}: {sid} {side} W {w} disagrees with the verifier's {ref}")
        if sid in VERIFY_K:
            ko = fs["fine"]["0.50"]["CB"]["K_orbital_fraction"]
            if [fs["K_orbitals"][f"wfc{i}"]["label"] for i in (1, 2, 3, 4)] != ["3S", "4S", "3P", "4P"]:
                stop(f"{sid}: K orbital labels")
            if any(abs(100.0 * ko[f"wfc{i + 1}"] - ref) > 0.051 for i, ref in enumerate(VERIFY_K[sid])):
                stop(f"{sid}: K orbital split disagrees with the verifier")
            scf_k = f"results/stage2/{sid}/scf.out"
            txt = open(os.path.join(REPO, scf_k), "rb").read().decode()
            md5(scf_k)
            if f"{UPF_NAME}\n     MD5 check sum: {UPF_MD5}" not in txt or fs["K_scf_out_md5_check"]["scf_out"] != scf_k:
                stop(f"{scf_k} does not print the K UPF md5 {UPF_MD5}")
    md5(OUTS[2]), md5(OUTS[3])
    gen_md5 = md5(GEN)
    rows, rmap = [], []

    def add(sid, q, val, unit, lot, src, note, fields):
        if (sid, q) in have or any(r[0] == sid and r[1] == q for r in rows):
            stop(f"duplicate {sid} {q}")
        if "vc-relax" in lot or "vc-relax" in note:
            stop("vc-relax label")
        rows.append([sid, q, val, unit, lot, src, DATE, PENDING, note])
        rmap.append({"candidate_line": len(rows) + 1, "system": sid, "quantity": q, "value": val, "unit": unit,
                     "json": MAIN, "fields": fields})

    for sid in SYSTEMS:
        r = M["systems"][sid]
        chk = C["systems"][sid]
        if not chk["PASS"]:
            stop(f"{sid}: independent check failed")
        # every input the analysis read is a repo file with the md5 it recorded
        for rel, m in r["inputs_md5"].items():
            if md5(rel) != m:
                stop(f"{rel}: md5 {md5(rel)} != {m} recorded in {MAIN}")
        cf_ = r["curve_file"]
        if md5(cf_["path"]) != cf_["md5"] or curve_sums[os.path.basename(cf_["path"])] != cf_["md5"]:
            stop(f"{cf_['path']} md5")
        e, p, fr, B, A = r["edges"], r["projwfc"], r["fragments"], r["routeB"], r["routeA"]
        geo = r["geometry"]
        L, gapv, gapsrc = gap_line[sid]
        if f"results/stage2/{sid}/band_edges.json" not in gapsrc:
            stop(f"L{L} source")
        tar = sid not in ("KDP_b_ice", "KDP_c_midH")
        be, nscf = e["band_edges_json"], p["nscf_dos_out"]
        relax = geo["relax_fixedcell_out"]
        scf_in, scf_out = f"systems/{sid}/02_qe_electronic/scf.in", f"results/stage2/{sid}/scf.out"
        nscf_in = f"systems/{sid}/02_qe_electronic/nscf_dos.in"
        vm, run_dir = r["origin"]["vm"], r["origin"]["archive_copy"]
        npdos = B["n_pdos_atm_files"]
        if tar:
            tarp = r["pdos_source"]["path"]
            srcB = (f"{tarp} (md5 {m8(tarp)}; its {npdos} pdos_atm members and {B['pdos_tot_member']}; "
                    f"{vm}:/data/runs/{sid}/02_qe_electronic, archived {run_dir})")
            srcA = (f"{tarp}::projwfc.out (md5 {r['projwfc_out_md5'][:8]}; tarball md5 {m8(tarp)}; "
                    f"{vm}:/data/runs/{sid}/02_qe_electronic/projwfc.out, archived copy {run_dir}/projwfc.out, same md5)")
            pw_cite = f"{tarp}::projwfc.out md5 {r['projwfc_out_md5'][:8]}"
        else:
            ms = r["pdos_source"]["md5sums"]
            srcB = (f"{REL}/inputs/{sid}/ ({npdos} pdos_atm files and {B['pdos_tot_member']}; {ms} md5 {m8(ms)}; "
                    f"copied 2 Dec 2026 from {run_dir} = {vm}:/data/runs/{sid}/02_qe_electronic, md5 equal at both ends)")
            srcA = (f"{REL}/inputs/{sid}/projwfc.out (md5 {r['projwfc_out_md5'][:8]}; copied 2 Dec 2026 from "
                    f"{run_dir}/projwfc.out = {vm}:/data/runs/{sid}/02_qe_electronic/projwfc.out, md5 equal at both ends)")
            pw_cite = f"{REL}/inputs/{sid}/projwfc.out md5 {r['projwfc_out_md5'][:8]}"
        km = p["k_mesh_nscf_dos_in"]
        lot_tail = (f"; QE 7.5 projwfc.x Loewdin projections onto the SSSP 1.3 pseudo-atomic orbitals (PBE, "
                    f"70/560 Ry), Gaussian degauss {p['degauss_Ry']} Ry ({p['degauss_eV']:.3f} eV), DeltaE "
                    f"{B['grid_step_eV']} eV; NSCF tetrahedron DOS run, k {km[0]}x{km[1]}x{km[2]} Gamma-centred "
                    f"({p['nkstot']} irr. k), nbnd {p['nbnd']}")
        lotB = LABEL + lot_tail + "; fragment PDOS route B (energy integrals of fragment-summed pdos_atm curves)"
        lotA = (LABEL + lot_tail + "; route A (k-weighted per-state Loewdin weights printed in projwfc.out) minus "
                "route B")
        lotS = LABEL_S + lot_tail + "; projwfc.x Loewdin spilling parameter"
        fs = F["systems"][sid]
        fine_cite = f"{FINE_SCRIPT} md5 {m8(FINE_SCRIPT)} -> {FINE} md5 {m8(FINE)}"

        def steps(side, groups):
            """largest change (fraction) of any of groups for one 0.02 eV grid step from W = 0.50"""
            fr0 = fs["fine"]["0.50"][side]["fraction"]
            return max(abs(fs["fine"][w][side]["fraction"][g] - fr0[g]) for w in ("0.48", "0.52") for g in groups)

        def k_orbitals(W, side):
            """the K share by K pseudo-atomic orbital (KDP), from window_fine.json"""
            ko = (fs["fine"]["0.50"][side]["K_orbital_fraction"] if W == "0.5" else
                  fs["K_orbital_fraction_W_0.2_1.0"][W][side])
            kc = B["windows"][W][side]["fraction"]["cation"]
            if abs(sum(ko.values()) - kc) > 1e-12:
                stop(f"{sid}: K orbitals do not sum to the K share")
            scf_k = fs["K_scf_out_md5_check"]["scf_out"]
            return (f"The K share is a Loewdin share on the K pseudo-atomic orbitals: {pct(ko['wfc2'])} points on 4S "
                    f"(pdos_atm wfc#2), {pct(ko['wfc4'])} on the unoccupied 4P (wfc#4) and {pct(ko['wfc1'])} / "
                    f"{pct(ko['wfc3'])} on the 3S / 3P semicore (wfc#1 / wfc#3) ({fine_cite}; labels = the PP_CHI "
                    f"blocks of {UPF_NAME}, md5 {UPF_MD5[:8]} = the 'MD5 check sum' pw.x printed in {scf_k} (md5 "
                    f"{m8(scf_k)}), archive copy {UPF_ARCHIVE}"
                    + ("; the verifier's own split on msi (k_orbitals.py md5 cf13c802) gives the same to 0.1 points"
                       if W == "0.5" else "") +
                    "). It rests on the diffuse K 4s / 4p projectors of the basis, so it does not by itself mean that "
                    "the conduction-band bottom is a K-cation band.")
        if sid == "KDP_c_midH":
            gf = lambda g: ", ".join(f"{n} x {c}" for c, n in g)
            cs = fr["cutoff_sensitivity"]
            frag = (f"{fr['n_cation']} K+ and the P, O, H network ({fr['n_anion']} H2PO4 units) by element (the mid-H "
                    f"sits at the O...O midpoint: the bond graph with ASE natural cutoffs x 1.15 isolates it, "
                    f"{gf(fr['graph_fragments_without_K'])} (x 1.10: {gf(cs['x1.10']['graph_fragments_without_K'])}), "
                    f"while at x 1.25 the P, O, H atoms form {gf(cs['x1.25']['graph_fragments_without_K'])}; the "
                    f"element classes do not depend on the cutoff)")
        elif sid.startswith("KDP"):
            frag = (f"{fr['n_cation']} K+ + {fr['n_anion']} H2PO4- by bonding graph (molecules() of {CF[0]} md5 "
                    f"{CF[1][:8]}, ASE natural cutoffs x 1.15, K excluded from the graph; same classes at x 1.10 and "
                    f"x 1.25)")
        else:
            frag = (f"{fr['n_cation']} C6H9N2O2S+ + {fr['n_anion']} {ANION_NAME[sid]} by bonding graph (molecules() "
                    f"of {CF[0]} md5 {CF[1][:8]}, ASE natural cutoffs x 1.15; same classes at x 1.10 and x 1.25)")
        geo_txt = (f"on the atom order of {relax} final frame (md5 {m8(relax)}; = {scf_in} (md5 {m8(scf_in)}) and "
                   f"{scf_out} (md5 {m8(scf_out)}) order; max |dr| {geo['max_pos_diff_A_vs_scf_in']:.0e} A against "
                   f"scf.in, {geo['max_pos_diff_A_vs_scf_out']:.0e} A against the printed scf.out positions)")
        edges_txt = (f"VBM {e['VBM_eV']:.4f} / CBM {e['CBM_eV']:.4f} eV = the DOS-set edges of {be} (md5 {m8(be)}, "
                     f"per_file {nscf}); the union edges {e['union_VBM_eV']:.4f} / {e['union_CBM_eV']:.4f} eV give "
                     f"the gap row L{L} {gapv} eV; the nscf 'Fermi energy' {e['nscf_fermi_printed_eV_not_used']} eV "
                     f"is not used; E_mid = (VBM + CBM)/2 = {e['E_mid_eV']:.4f} eV; the CB is complete below "
                     f"min_k e(nbnd) = CBM + {e['CB_ceiling_minus_CBM_eV']:.2f} eV")
        ind_txt = (f"independent check ({SCRIPTS[1]} md5 {m8(SCRIPTS[1])} -> {CHECK} md5 {m8(CHECK)}: own parsers, "
                   f"bond criterion r_i + r_j + 0.40 A, cumulative-trapezoid quadrature): fragments identical, route B "
                   f"within {chk['routeB_max_abs_diff']:.1e} (all W), route A within {chk['routeA_max_abs_diff']:.0e}")
        prov = (f"Analysis: {SCRIPTS[0]} (md5 {m8(SCRIPTS[0])}, piserver /data/work/s2_20261202/pdos, "
                f"{M['env']['machine']} python {M['env']['python']}, numpy {M['env']['numpy']}, ase {M['env']['ase']}) "
                f"-> {MAIN} (md5 {m8(MAIN)}); generator {GEN} (md5 {gen_md5[:8]})")
        head = (f"S2 DERIVED ROW (decision S2-2, Anantha 2 Dec 2026, {DECISION[0]} md5 {DECISION[1][:8]}; default D-12, "
                f"{DEFAULTS[0]} md5 {DEFAULTS[1][:8]}; method of {A6[0]} section 8): post-processing of archived "
                f"projwfc.x output, no new compute.")
        caveat = ("The character is PBE's: the Gamma HSE06 - PBE shifts of the near-edge states are not rigid (A6 "
                  "inventory section 7), so the HSE ordering of near-edge states of different fragments may differ; no "
                  "link to Delta_HSE is implied. Scalar fractions (no Cartesian frame).")
        if sid == "KDP_c_midH":
            caveat += (" SI only (D-6, D-12): KDP_c mid-H is the saddle-point reference structure, not a ratio "
                       "reference.")
        # ---- cation/anion rows at W = 0.2, 0.5, 1.0 for VB and CB
        for W in ("0.5", "0.2", "1.0"):
            for side in ("VB", "CB"):
                b = B["windows"][W][side]
                a = A[W][side]
                d = r["routeA_minus_routeB"][W][side]
                fb = b["fraction"]
                lo, hi = b["window_eV"]
                q = f"PDOS_cation_anion_pct_{SIDE[side]}_{W}eV_PBE_projwfc"
                val = f"{pct(fb['cation'])}/{pct(fb['anion'])}"
                win = (f"the top {W} eV of the valence band, [VBM - {W}, E_mid] = [{lo:.4f}, {hi:.4f}] eV" if side == "VB"
                       else f"the bottom {W} eV of the conduction band, [E_mid, CBM + {W}] = [{lo:.4f}, {hi:.4f}] eV")
                inb = abs(d["anion"]) <= a["trunc_bound_r_over_psi2_wmean"]
                route_a = (f"route A check ({pw_cite}; wk from {nscf} md5 {m8(nscf)}; {a['n_states']} states on "
                           f"{a['n_k']} k): cation/anion {pct(a['fraction']['cation'])}/{pct(a['fraction']['anion'])} %, "
                           f"A - B {spp(d['anion'])} points on the anion share; truncation residual |psi|^2 - sum of "
                           f"the printed c_i: wk-mean {a['trunc_residual_wmean']:.3f}, max {a['trunc_residual_max']:.3f}; "
                           f"bound on the state fractions r/|psi|^2 wk-mean {a['trunc_bound_r_over_psi2_wmean']:.3f}"
                           + ("" if inb else
                              f"; |A - B| exceeds that bound here" + (
                                  f": the {W} eV window is only ~{float(W) / p['degauss_eV']:.0f} x degauss wide, so "
                                  f"route B takes in Gaussian tails of states just outside it" if W == "0.2" else "")))
                if W == "0.5":
                    o = {w: B["windows"][w][side]["fraction"]["anion"] for w in ("0.2", "1.0")}
                    sens = (f"Window sensitivity (rows PDOS_cation_anion_pct_{SIDE[side]}_0.2eV_PBE_projwfc and "
                            f"_1.0eV_PBE_projwfc): anion {pct(o['0.2'])} % at 0.2 eV, {pct(o['1.0'])} % at 1.0 eV.")
                    dst = 100.0 * steps(side, ("anion",))
                    grid = (f"Grid-step sensitivity ({fine_cite}; the same route-B integrals, W = 0.50 eV reproduces "
                            f"this row's full precision exactly): anion "
                            f"{pct(fs['fine']['0.48'][side]['fraction']['anion'])} % at W = 0.48 eV and "
                            f"{pct(fs['fine']['0.52'][side]['fraction']['anion'])} % at W = 0.52 eV, one 0.02 eV grid "
                            f"step either side ({VERIFY_SRC} give the same to 0.01 points)"
                            + (f"; this share sits on a steep part of the fragment DOS, moving by up to {dst:.1f} "
                               f"points per grid step, so it is not robust to better than about "
                               f"+/-{math.ceil(dst)} points and must be quoted with its W" if dst >= STEEP_PTS else "")
                            + ".")
                    kx = (" " + k_orbitals(W, side)) if (side == "CB" and sid.startswith("KDP")) else ""
                    note = (f"{head} Value = 100 x F_cation / 100 x F_anion of {win} (route B, primary): F_X = I_X / "
                            f"(I_cation + I_anion), I_X = integral of P_X(E) over the window, P_X = sum of the ldos "
                            f"columns of the pdos_atm files of the atoms of X (Gaussian already applied by projwfc.x); "
                            f"exact integral of the piecewise-linear curves; full precision {fb['cation']:.6f} / "
                            f"{fb['anion']:.6f}; projected / total DOS in the window {b['projected_over_total']:.3f}. "
                            f"{edges_txt}. Fragments: {frag}, {geo_txt}. {sens} {grid}{kx} "
                            f"{route_a[0].upper() + route_a[1:]}. {ind_txt[0].upper() + ind_txt[1:]}. {prov}. {caveat}")
                else:
                    kx = (" " + k_orbitals(W, side)) if (side == "CB" and sid.startswith("KDP")) else ""
                    note = (f"{head} Window sensitivity of PDOS_cation_anion_pct_{SIDE[side]}_0.5eV_PBE_projwfc: the "
                            f"same route-B method for {win}; full precision {fb['cation']:.6f} / {fb['anion']:.6f}; "
                            f"projected / total DOS in the window {b['projected_over_total']:.3f}. Energy zero and "
                            f"window ends from {be} (md5 {m8(be)}, per_file {nscf}; gap row L{L}). Fragments as that "
                            f"row ({frag}).{kx} {route_a[0].upper() + route_a[1:]}. "
                            f"{ind_txt[0].upper() + ind_txt[1:]}. {prov}. {caveat}")
                add(sid, q, val, "%/%", lotB, srcB, note,
                    [f"systems.{sid}.routeB.windows.{W}.{side}.fraction.cation",
                     f"systems.{sid}.routeB.windows.{W}.{side}.fraction.anion"])
        # ---- cation sub-groups (salts), W = 0.5
        if sid in SALTS:
            for side in ("VB", "CB"):
                fb = B["windows"]["0.5"][side]["fraction"]
                q = f"PDOS_ring_C6H4_NH3_SO2NH2_pct_{SIDE[side]}_0.5eV_PBE_projwfc"
                sg = ("ring_C6H4", "NH3", "SO2NH2")
                val = "/".join(pct(fb[g]) for g in sg)
                ow = {w: "/".join(pct(B["windows"][w][side]["fraction"][g]) for g in sg) for w in ("0.2", "1.0")}
                fa = A["0.5"][side]["fraction"]
                fw_txt = lambda w: "/".join(pct(fs["fine"][w][side]["fraction"][g]) for g in sg)
                dsg = 100.0 * steps(side, sg)
                note = (f"{head} Cation sub-groups of the row PDOS_cation_anion_pct_{SIDE[side]}_0.5eV_PBE_projwfc "
                        f"(same route-B window and method): shares of the whole projected DOS in the window, so ring + "
                        f"NH3 + SO2NH2 = the cation share {pct(fb['cation'])} % (to rounding); full precision "
                        f"{' / '.join(f'{fb[g]:.6f}' for g in sg)}. Sub-groups from the bond graph of each cation "
                        f"(ASE natural cutoffs x 1.15, same at x 1.10 and x 1.25): ring C6H4 = the 6 ring C + the 4 H "
                        f"bonded to ring C; NH3+ = the N bonded to a ring C + its 3 H; SO2NH2 = S + its 2 O + the N "
                        f"bonded to S + its 2 H. At W = 0.2 eV: {ow['0.2']} %; at W = 1.0 eV: {ow['1.0']} %. "
                        f"Grid-step sensitivity ({fine_cite}): {fw_txt('0.48')} % at W = 0.48 eV, {fw_txt('0.52')} % "
                        f"at W = 0.52 eV" + (f"; a sub-group share moves by up to {dsg:.1f} points per 0.02 eV grid "
                                            f"step here, so quote these shares with their W" if dsg >= STEEP_PTS else "")
                        + f". Route A "
                        f"at W = 0.5 eV ({pw_cite}): {'/'.join(pct(fa[g]) for g in sg)} %. Energy zero and window "
                        f"ends from {be} (md5 {m8(be)}; gap row L{L}). {ind_txt[0].upper() + ind_txt[1:]}. {prov}. "
                        f"{caveat}")
                add(sid, q, val, "%/%/%", lotB, srcB, note,
                    [f"systems.{sid}.routeB.windows.0.5.{side}.fraction.{g}" for g in sg])
        # ---- route A - route B (anion share), W = 0.5
        d = r["routeA_minus_routeB"]["0.5"]
        aV, aC = A["0.5"]["VB"], A["0.5"]["CB"]
        q = "PDOS_anion_pct_VB_CB_0.5eV_routeA_minus_routeB_PBE_projwfc"
        val = f"{spp(d['VB']['anion'])}/{spp(d['CB']['anion'])}"
        others = "; ".join(f"W = {w} eV: {spp(r['routeA_minus_routeB'][w]['VB']['anion'])}/"
                           f"{spp(r['routeA_minus_routeB'][w]['CB']['anion'])}" for w in ("0.2", "1.0"))
        subd = ""
        if sid in SALTS:
            subd = (" Sub-groups ring/NH3/SO2NH2 at W = 0.5 eV, A - B: VB " +
                    "/".join(spp(d["VB"][g]) for g in ("ring_C6H4", "NH3", "SO2NH2")) + ", CB " +
                    "/".join(spp(d["CB"][g]) for g in ("ring_C6H4", "NH3", "SO2NH2")) + " points.")
        inb = [abs(d[s_]["anion"]) <= A["0.5"][s_]["trunc_bound_r_over_psi2_wmean"] for s_ in ("VB", "CB")]
        note = (f"{head} Percentage points, VB/CB: the anion share of route A minus that of route B (rows "
                f"PDOS_cation_anion_pct_VB_top_0.5eV_PBE_projwfc and PDOS_cation_anion_pct_CB_bottom_0.5eV_PBE_projwfc; "
                f"cation A - B = -(anion A - B)); full precision {d['VB']['anion']:+.6f} / {d['CB']['anion']:+.6f}. "
                f"Route A: per state (k, n) w_X = sum_(i in X) c_i / sum_i c_i over the Loewdin weights c_i printed in "
                f"projwfc.out ({pw_cite}); F_X = sum wk w_X / sum wk over the window states (VB bands n <= nocc = "
                f"{p['nocc']} with E >= VBM - 0.5 eV: {aV['n_states']} states on {aV['n_k']} k; CB bands n > nocc with "
                f"E <= CBM + 0.5 eV: {aC['n_states']} states on {aC['n_k']} k); wk = the first {p['nkstot']} 'wk =' "
                f"of {nscf} (md5 {m8(nscf)}; same k list, max |dk| {p['max_k_diff_vs_nscf']:.0e} 2pi/alat). Route B "
                f"is primary because projwfc.out prints each c_i to 3 decimals and drops components < 0.0005: the "
                f"residual |psi|^2 - sum c_i has wk-mean {aV['trunc_residual_wmean']:.3f} (VB) / "
                f"{aC['trunc_residual_wmean']:.3f} (CB), max {aV['trunc_residual_max']:.3f} / "
                f"{aC['trunc_residual_max']:.3f}; the bound r/|psi|^2 on the state fractions has wk-mean "
                f"{aV['trunc_bound_r_over_psi2_wmean']:.3f} / {aC['trunc_bound_r_over_psi2_wmean']:.3f}, and |A - B| "
                f"{'is within it on both sides' if all(inb) else 'exceeds it on ' + ' and '.join(s_ for s_, ok in zip(('VB', 'CB'), inb) if not ok)}. "
                f"Other windows, A - B VB/CB: {others} points (at 0.2 eV route B also takes in Gaussian tails of "
                f"states just outside the window).{subd} {ind_txt[0].upper() + ind_txt[1:]}. {prov}. {caveat}")
        add(sid, q, val, "%/%", lotA, srcA, note,
            [f"systems.{sid}.routeA_minus_routeB.0.5.VB.anion", f"systems.{sid}.routeA_minus_routeB.0.5.CB.anion"])
        # ---- spilling
        q = "Lowdin_spilling_PBE_projwfc"
        val = p["spilling_printed"]
        if abs(p["spilling_recomputed_occupied_from_printed_psi2"] - float(val)) > 2e-4:
            stop(f"{sid}: spilling recomputation")
        if not chk["spilling_equal"] or float(chk["spilling"]) != float(val):
            stop(f"{sid}: spilling differs in {CHECK}")
        note = (f"{head} The Loewdin spilling parameter as printed by projwfc.x ('Spilling Parameter: {val}', the "
                f"last block of projwfc.out, {pw_cite}; equal in the independent parse, {CHECK} md5 {m8(CHECK)} field "
                f"'spilling'): 1 - the k-weighted mean of "
                f"|psi|^2 (the weight of a state on the {p['natomwfc']} pseudo-atomic orbitals) over the {p['nocc']} "
                f"occupied bands and {p['nkstot']} k-points of the NSCF DOS run (recomputed from the printed |psi|^2: "
                f"{p['spilling_recomputed_occupied_from_printed_psi2']:.5f}; over all {p['nbnd']} bands it would be "
                f"{p['one_minus_mean_psi2_all_bands_from_printed']:.4f}, the high CB states being poorly projected). "
                f"Quality statement for the fragment PDOS rows: in the "
                f"0.5 eV edge windows the printed |psi|^2 is {A['0.5']['VB']['psi2_min']:.3f}-"
                f"{A['0.5']['VB']['psi2_max']:.3f} (VB) and {A['0.5']['CB']['psi2_min']:.3f}-"
                f"{A['0.5']['CB']['psi2_max']:.3f} (CB); the projected / total DOS ratio of the route-B windows is "
                f"{B['windows']['0.5']['VB']['projected_over_total']:.3f} (VB) and "
                f"{B['windows']['0.5']['CB']['projected_over_total']:.3f} (CB); the fragment shares are fractions of "
                f"the projected DOS. {prov}. " + ("SI only (D-6, D-12). " if sid == "KDP_c_midH" else "")
                + "Scalar (no Cartesian frame).")
        add(sid, q, val, "-", lotS, srcA, note,
            [f"systems.{sid}.projwfc.spilling_printed"])
    if [h for h in hdr] != ["system", "quantity", "value", "unit", "level_of_theory", "source_file", "date",
                            "git_commit", "note"]:
        stop("summary.csv header")
    if (len(rows), md5b("\n".join("|".join(r[:4]) for r in rows).encode())) != REVIEWED[1:]:
        stop("system / quantity / value / unit differ from the rows that VERIFY.md checked")
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\r\n")
    w.writerow(hdr)
    for row in rows:
        w.writerow(row)
    csv_text = buf.getvalue()
    readme = make_readme(M, C, F, rows, gap_line, gen_md5, curve_sums)
    cited = sorted(set(INPUTS) - {GEN})
    mp = {"generator": GEN, "generator_md5": gen_md5, "date": DATE, "n_rows": len(rows),
          "summary_csv": {"path": SUMMARY, "lines_checked": SUMMARY_LINES, "md5_of_those_lines": SUMMARY_MD5},
          "cited_files_md5": {k: INPUTS[k] for k in cited}, "rows": rmap}
    map_text = json.dumps(mp, indent=1) + "\n"
    return csv_text, map_text, readme


def make_readme(M, C, F, rows, gap_line, gen_md5, curve_sums):
    o = []
    a = o.append

    def ev(s):
        return M["systems"][s]["routeA"]["edge_state_VBM"]

    def rng(sd):
        v = [M["systems"][s]["routeB"]["windows"]["0.5"][sd]["projected_over_total"] for s in SYSTEMS]
        return f"{min(v):.3f}-{max(v):.3f}"
    a("# S2 track \"pdos\": fragment PDOS and PBE band-edge character (2 Dec 2026)\n")
    a("HANDOVER Stage 2 deliverable \"PDOS split into cation vs anion (identify molecules by connectivity), and the "
      "band-edge character\", made in session S2 by post-processing archived projwfc.x 7.5 output (decision S2-2, "
      f"`{DECISION[0]}`; default D-12, `{DEFAULTS[0]}`; method of `{A6[0]}` section 8). No DFT and no new projwfc run: "
      "only parsing, sums and energy integrals, run on piserver (`/data/work/s2_20261202/pdos/`, "
      f"{M['env']['machine']}, python {M['env']['python']}, numpy {M['env']['numpy']}, ase {M['env']['ase']}). "
      f"The output is `candidate_rows.csv`: **{len(rows)} candidate rows**, `git_commit` = `PENDING_COMMIT`, not "
      "appended to `results/summary.csv`.\n")
    a(f"Built on summary.csv lines L1-L{SUMMARY_LINES} (md5 `{SUMMARY_MD5}`); L<n> = physical line number, L1 = header. "
      "Every fragment-share row (cation / anion, sub-groups, route A - B) is labelled \"" + LABEL + "\"; the "
      "spilling rows are labelled \"" + LABEL_S + "\" (VERIFY.md minor note 4).\n")
    a("## Files\n")
    a("| file | md5 | what |\n|---|---|---|")
    desc = {SCRIPTS[0]: "analysis (piserver): fragments, route A, route B, curves; writes out/",
            SCRIPTS[1]: "independent check (piserver), separately written: own parsers, bond criterion, quadrature",
            SCRIPTS[2]: "quick-look PNG (piserver, matplotlib)",
            GEN: "row generator, stdlib only; `--check`, `--commit HASH`",
            MAIN: "every number at full precision, with the md5 of every input it read",
            CHECK: "independent check results (ALL_PASS " + str(C["ALL_PASS"]) + ")",
            OUTS[2]: "md5 list of the eight curve files",
            OUTS[3]: "QUICK LOOK for the lead (not a paper figure)",
            FINE_SCRIPT: "added after VERIFY.md (piserver): route B at W = 0.48 / 0.50 / 0.52 eV and the KDP K-orbital "
                         "split, with pdos_fragments.py's own functions; self-check against pdos_fragments.json",
            FINE: f"its output (ALL_PASS {F['ALL_PASS']}); quoted in the notes, no row value comes from it",
            f"{REL}/inputs/MD5SUMS": f"md5 of the {sum(1 for _ in open(os.path.join(REPO, REL, 'inputs', 'MD5SUMS')))} "
                                      "KDP_b_ice / KDP_c_midH files copied from the archive"}
    for rel in [SCRIPTS[0], SCRIPTS[1], SCRIPTS[2], FINE_SCRIPT, GEN, MAIN, CHECK, FINE, OUTS[2], OUTS[3],
                f"{REL}/inputs/MD5SUMS"]:
        a(f"| `{rel.replace(REL + '/', '')}` | {gen_md5 if rel == GEN else md5(rel)} | {desc[rel]} |")
    for sid in SYSTEMS:
        cf_ = M["systems"][sid]["curve_file"]
        a(f"| `{cf_['path'].replace(REL + '/', '')}` | {cf_['md5']} | figure-ready curves, {cf_['n_rows']} rows, "
          f"E - VBM {cf_['E_minus_VBM_range_eV'][0]:.3f} to {cf_['E_minus_VBM_range_eV'][1]:.3f} eV; columns "
          f"{', '.join(cf_['columns'])} |")
    a("| `candidate_rows.csv` | (changes when stamped) | the candidate rows; header = summary.csv line 1; CRLF |")
    a("| `candidate_rows_map.json` | (regenerated by `--check`) | each row -> its JSON fields; md5 of every cited file |")
    a("")
    a("Curve files: states/eV per cell, spin-summed, energy relative to the DOS-set VBM; columns `dos_total` (pdos_tot "
      "column 2), `pdos_projected_sum` (sum of the ldos of all atoms), `cation`, `anion`, and for the salts "
      "`ring_C6H4`, `NH3`, `SO2NH2` (cation = their sum). Rows above min_k e(nbnd) - 0.2 eV are omitted (CB incomplete "
      "above the top band). Each header names its source and md5. A paper figure must print only row values (S2-3).\n")
    a("## Sources (md5)\n")
    a("Read in memory (tarballs with `tarfile`; KDP_b / KDP_c from `inputs/`). projwfc.out md5 = the copy in the "
      "archived run directory (checked on the Pi, 2 Dec 2026).\n")
    a("| system | PDOS source (md5) | projwfc.out | nscf_dos.out | band_edges.json | relax_fixedcell.out | scf.in / scf.out "
      "| origin |\n|---|---|---|---|---|---|---|---|")
    for sid in SYSTEMS:
        r = M["systems"][sid]
        ps = r["pdos_source"]
        src = (f"`{ps['path']}` {md5(ps['path'])[:8]}" if ps["kind"] == "tarball" else
               f"`inputs/{sid}/` (MD5SUMS {ps['md5sums_md5'][:8]})")
        a(f"| {sid} | {src} | {r['projwfc_out_md5'][:8]} | {md5(r['projwfc']['nscf_dos_out'])[:8]} | "
          f"{md5(r['edges']['band_edges_json'])[:8]} | {md5(r['geometry']['relax_fixedcell_out'])[:8]} | "
          f"{md5(f'systems/{sid}/02_qe_electronic/scf.in')[:8]} / {md5(f'results/stage2/{sid}/scf.out')[:8]} | "
          f"{r['origin']['run_dir']} (archive `{r['origin']['archive_copy']}`) |")
    a("")
    ms = [l.rstrip("\n").split("  ", 1) for l in open(os.path.join(REPO, REL, "inputs", "MD5SUMS"))]
    nb_, nc_ = (sum(1 for _, q in ms if q.startswith(s + "/")) for s in ("KDP_b_ice", "KDP_c_midH"))
    for s in ("KDP_b_ice", "KDP_c_midH"):
        for f in ("nscf_dos.out", "bands.out"):
            if md5(f"{REL}/inputs/{s}/{f}") != md5(f"results/stage2/{s}/{f}"):
                stop(f"inputs/{s}/{f} differs from the repo copy")
    a("KDP_b_ice and KDP_c_midH had no repo copy and no md5 record (A6 issue 2): their projwfc.in/.out, pdos_tot, "
      "pdos_atm, nscf_dos.in/.out, bands.in/.out, bands_pp.in/.out and bands.dat(.gnu) were copied into `inputs/<ID>/` "
      f"({nb_} + {nc_} files) and `inputs/MD5SUMS` written; the copies equal the archive files by md5 (checked both "
      "ends). Their nscf_dos.out and bands.out equal the repo copies in `results/stage2/<ID>/` (checked here).\n")
    a("## Method and formulas\n")
    gi = [M["systems"][s]["geometry"] for s in SYSTEMS]
    a("- **Fragments** on the atom order of the `results/stage1/<ID>/relax_fixedcell.out` final frame, verified equal "
      f"(symbols; positions within {max(g['max_pos_diff_A_vs_scf_in'] for g in gi):.0e} A of "
      f"`systems/<ID>/02_qe_electronic/scf.in` and {max(g['max_pos_diff_A_vs_scf_out'] for g in gi):.0e} A of the "
      "printed `results/stage2/<ID>/scf.out` positions; cell) to those two files, "
      "and to the projwfc.out state -> atom -> element header and the pdos_atm file names. Bond graph = `molecules()` "
      f"of `{CF[0]}` (md5 {CF[1][:8]}, loaded from that file after an md5 check; ASE natural cutoffs x 1.15). KDP_a / "
      "KDP_b: K left out of the graph (otherwise K-O bonds merge everything), so 2 / 4 K+ + 2 / 4 H2PO4-. KDP_c_midH: "
      "classes by element (K = cation; P, O, H = the H2PO4 network), because its mid-H (O-H 1.207 A to both O) is "
      "isolated by the graph. Salt cation sub-groups from the same graph: ring C6H4 (6 C + 4 H on ring C), NH3+ (N on "
      "a ring C + 3 H), SO2NH2 (S, its 2 O, the N on S, its 2 H). All classes are the same at x 1.10 and x 1.25.")
    a("- **Energy zero** = the DOS-set VBM, `band_edges.json` per_file `nscf_dos.out` (= max_k e(nocc) of projwfc.out "
      "within 1e-4 eV); never the nscf 'Fermi energy'. E_mid = (VBM + CBM)/2.")
    a("- **Route B (primary)**: P_X(E) = sum over the atoms of X of the `ldos` column of every pdos_atm file (QE "
      "Gaussian degauss 0.005 Ry = 0.068 eV already applied; grid 0.02 eV). F_X(VB, W) = I_X / (I_cation + I_anion) "
      "with I_X = integral of P_X over [VBM - W, E_mid]; F_X(CB, W) over [E_mid, CBM + W]; exact integrals of the "
      "piecewise-linear curves. Fractions are of the projected DOS (projected / total in the 0.5 eV windows: VB "
      f"{rng('VB')}, CB {rng('CB')}).")
    a("- **Route A (check)**: per state, w_X = sum_(i in X) c_i / sum_i c_i over the printed Loewdin weights; F_X = "
      "sum wk w_X / sum wk over VB bands n <= nocc with E >= VBM - W, or CB bands n > nocc with E <= CBM + W; wk = the "
      "first nk `wk =` of nscf_dos.out (k lists equal to 1e-6). Truncation residual r = |psi|^2 - sum c_i and the bound "
      "r/|psi|^2 on w_X are reported.")
    a("- **W** = 0.5 eV primary; 0.2 and 1.0 eV as sensitivity. Every window ends at least "
      f"{min(M['systems'][s]['edges']['CB_ceiling_minus_CBM_eV'] - 1.0 for s in SYSTEMS):.2f} eV below the CB "
      "ceiling min_k e(nbnd).")
    fsc = [F["systems"][s]["self_check"] for s in SYSTEMS]
    selfmax = max(max(c["max_abs_diff_vs_pdos_fragments_json_W_0.2_0.5_1.0"], c["max_abs_diff_fine_0.50_vs_json_0.5"])
                  for c in fsc)
    summax = max(max(c.get("subgroups_sum_minus_cation_max", 0.0), c.get("K_orbitals_sum_minus_cation_max", 0.0))
                 for c in fsc)
    ch = F["K_upf"]["pp_chi"]
    a(f"- **Grid-step sensitivity** (added after VERIFY.md minor note 1; `{FINE_SCRIPT.replace(REL + '/', '')}`): route B "
      "again at W = 0.48 / 0.50 / 0.52 eV, one 0.02 eV grid step either side of 0.5 eV, with pdos_fragments.py's own "
      "functions (imported after an md5 check) on the same md5-checked pdos files, classes and edges; W = 0.2 / 0.5 / "
      f"1.0 eV reproduce pdos_fragments.json (max difference {selfmax:.1e}). Quoted in the notes of the 0.5 eV cation / "
      f"anion and sub-group rows; a note warns where one grid step moves a share by >= {STEEP_PTS:.1f} point.")
    a("- **KDP K orbitals** (added after VERIFY.md minor note 2; same script): the K share of each window split by the "
      "K pdos_atm wfc# (the four parts sum to the K share within "
      f"{max(F['systems'][s]['self_check']['K_orbitals_sum_minus_cation_max'] for s in SYSTEMS[:3]):.0e}). Orbital "
      f"labels from the PP_CHI blocks of `{UPF_NAME}` ("
      + ", ".join(f"wfc#{c['index']} {c['label']} occupation {c['occupation']:g}" for c in ch) +
      f"), md5 {UPF_MD5[:8]} = the 'MD5 check sum' pw.x printed for K in each KDP `scf.out`; staged from "
      f"`{UPF_ARCHIVE}`.\n")
    a("## Checks run\n")
    a("| system | atoms | classes (graph x1.10 / x1.25) | indep.: class mismatches | indep.: route B max diff | "
      "indep.: route A max diff | sum ldos vs pdos_tot (max rel) | VBM projwfc - json (eV) | A - B anion VB/CB at 0.5 eV "
      "(points) | truncation bound VB/CB (points) |\n|---|---|---|---|---|---|---|---|---|---|")
    for sid in SYSTEMS:
        r, c = M["systems"][sid], C["systems"][sid]
        sens = r["fragments"]["cutoff_sensitivity"]
        d = r["routeA_minus_routeB"]["0.5"]
        a(f"| {sid} | {r['geometry']['natoms']} | {'same' if all(v['same_classes'] for v in sens.values()) else 'DIFF'}"
          f" | {c['ion_class_mismatches']} + {c['subgroup_mismatches']} | {c['routeB_max_abs_diff']:.1e} | "
          f"{c['routeA_max_abs_diff']:.0e} | {r['routeB']['sum_atm_ldos_vs_pdos_tot_max_rel']:.4f} | "
          f"{r['edges']['VBM_projwfc_eV'] - r['edges']['VBM_eV']:+.5f} | {spp(d['VB']['anion'])}/{spp(d['CB']['anion'])}"
          f" | {100 * r['routeA']['0.5']['VB']['trunc_bound_r_over_psi2_wmean']:.1f}/"
          f"{100 * r['routeA']['0.5']['CB']['trunc_bound_r_over_psi2_wmean']:.1f} |")
    a("")
    out_b = [(s, sd) for s in SYSTEMS for sd in ("VB", "CB")
             if abs(M["systems"][s]["routeA_minus_routeB"]["0.5"][sd]["anion"]) >
             M["systems"][s]["routeA"]["0.5"][sd]["trunc_bound_r_over_psi2_wmean"]]
    out_02 = [f"{s} {sd}" for s in SYSTEMS for sd in ("VB", "CB")
              if abs(M["systems"][s]["routeA_minus_routeB"]["0.2"][sd]["anion"]) >
              M["systems"][s]["routeA"]["0.2"][sd]["trunc_bound_r_over_psi2_wmean"]]
    mxB = max(C["systems"][s]["routeB_max_abs_diff"] for s in SYSTEMS)
    a(("At W = 0.5 eV route A agrees with route B within the truncation bound for every system and both edges. "
       if not out_b else f"At W = 0.5 eV route A differs from route B by more than the truncation bound for {out_b}. ")
      + "At W = 0.2 eV route B differs more where a state of the other fragment lies just outside the window (the "
      "window is only ~3 x degauss wide): |A - B| exceeds the bound for " + (", ".join(out_02) or "none") +
      "; the 0.2 eV rows say so in their notes. The independent check's route B uses a different quadrature; its "
      f"largest difference over all windows is {mxB:.1e} as a fraction ({100 * mxB:.2f} percentage points), the "
      "uncertainty of the last displayed digit. The candidate file regenerates byte for byte with `--check`.\n")
    a(f"Fine-window check (`{FINE.replace(REL + '/', '')}`, ALL_PASS {F['ALL_PASS']}): W = 0.2 / 0.5 / 1.0 eV reproduce "
      f"pdos_fragments.json for every class, system and edge (max difference {selfmax:.1e}); sub-groups and K orbitals "
      f"sum to the cation share within {summax:.0e}. The anion shares at W = 0.48 / 0.50 / 0.52 eV (8 systems x 2 "
      "edges x 3 W = 48 numbers) equal the verifier's own msi values (VERIFY.md section 4; wsens.py md5 2e8e638e -> "
      "wsens_out.txt md5 89459b02, 2 decimals) to the printed digit, and the K-orbital split of the three KDP CB 0.5 eV "
      "windows (12 numbers) equals its k_orbitals.py (md5 cf13c802) -> k_orbitals_out.txt (md5 f2ffff6e, 1 decimal); "
      "the generator stops on any difference. The 74 (system, quantity, value, unit) are those VERIFY.md checked "
      f"(md5 of those columns {REVIEWED[2][:8]}, reviewed file md5 {REVIEWED[0][:8]}; checked by the generator).\n")
    a("## Rows\n")
    a("| system | quantity | value | unit |\n|---|---|---|---|")
    for row in rows:
        a(f"| {row[0]} | {row[1]} | {row[2]} | {row[3]} |")
    a("")
    a("## Deviations from S2_DEFAULTS and the brief, and why\n")
    a("- None from D-12's method (route B primary, route A check, W = 0.5 eV with 0.2 / 1.0 eV sensitivity, cation / "
      "anion plus ring / NH3 / SO2NH2, KDP K+ vs H2PO4-, KDP_c by element and SI only, DOS-set VBM, PBE label, no "
      "Delta_HSE link, KDP_b / KDP_c md5 record before use).")
    a("- Sensitivity at 0.2 / 1.0 eV is given as **rows** for the cation / anion shares (any sentence on robustness "
      "against the window quotes numbers, and D-1 wants every printed number to be a row); the sub-group shares and "
      "route A at 0.2 / 1.0 eV are in the notes only (secondary; ask for rows if the text needs them).")
    a("- The VB window runs from VBM - W up to E_mid (and the CB window from E_mid to CBM + W) rather than stopping at "
      "the edge, so that the Gaussian tail of the edge states above the VBM (below the CBM) is counted (A6 section 8 D).")
    a("- KDP_b / KDP_c inputs: copied as loose files with `inputs/MD5SUMS` (the brief), not packed into "
      "`results/stage2/<ID>/pdos_projwfc.tar.gz` (A6's alternative).")
    a("- The route A - B row gives the anion share difference only (the cation difference is its negative); the "
      "sub-group differences are in its note.")
    a("- Added after VERIFY.md: the grid-step sensitivity (W = 0.48 / 0.52 eV) and the KDP K-orbital split are quoted "
      "in the notes only, not as rows (diagnostics of the existing rows; make rows first if the text quotes them).\n")
    a("## Numbers computed but not made rows, and why\n")
    a("- Edge-state character and offsets (A6 section 8 F; JSON `routeA.edge_state_VBM` / `edge_state_CBM`): the "
      "route-A cation share of the states within 1 meV of the DOS-set VBM / CBM and the energy distance to the nearest "
      "state whose majority fragment differs. Not in the requested row set. They matter for the PBE-ordering caveat, "
      "e.g. SA_NO3 (anion-majority CBM state, nearest cation-majority CB state "
      f"{M['systems']['SA_NO3']['routeA']['edge_state_CBM']['offset_from_edge_eV']:.3f} eV higher). The route-A VBM "
      "state of the salts is anion-majority in "
      + ", ".join(s for s in SALTS if ev(s)["majority"] == "anion") + " and cation-majority in "
      + ", ".join(s for s in SALTS if ev(s)["majority"] == "cation") + "; the nearest VB state of the other majority "
      f"lies {min(ev(s)['offset_from_edge_eV'] for s in SALTS):.2f}-{max(ev(s)['offset_from_edge_eV'] for s in SALTS):.2f}"
      " eV below the VBM. If the text quotes them, make rows first.")
    a("- Route A values at every W, the unnormalised route-A variant, truncation statistics, projected / total ratios, "
      "window integrals in states per cell: JSON only (diagnostics; the A - B row and the notes carry what the text "
      "needs).")
    a("- Fragment JDOS (novelty item 1.4) and the Gamma HSE06 - PBE shift spreads (A6 section 7): not part of this "
      "track's brief; not computed.")
    a(f"- `{FINE.replace(REL + '/', '')}` (added after VERIFY.md): the route-B fractions at W = 0.48 / 0.52 eV of every "
      "class and the KDP K-orbital split at W = 0.2 / 0.5 / 1.0 eV. Quoted in the notes (0.5 eV rows; K split in "
      "the KDP CB rows), not rows.")
    a("- Every number the brief asked for is a row; none was blocked by missing data.\n")
    a("## What the rows say (PBE, for the lead; the paper text quotes rows)\n")
    a("| system | VB top 0.5 eV cation/anion % | CB bottom 0.5 eV cation/anion % | VB ring/NH3/SO2NH2 % | CB "
      "ring/NH3/SO2NH2 % |\n|---|---|---|---|---|")
    for sid in SYSTEMS:
        w = M["systems"][sid]["routeB"]["windows"]["0.5"]
        sg = ("ring_C6H4", "NH3", "SO2NH2")
        a(f"| {sid} | {pct(w['VB']['fraction']['cation'])}/{pct(w['VB']['fraction']['anion'])} | "
          f"{pct(w['CB']['fraction']['cation'])}/{pct(w['CB']['fraction']['anion'])} | "
          + ("/".join(pct(w["VB"]["fraction"][g]) for g in sg) if sid in SALTS else "-") + " | "
          + ("/".join(pct(w["CB"]["fraction"][g]) for g in sg) if sid in SALTS else "-") + " |")
    a("")
    f5 = lambda s, sd, c, W="0.5": M["systems"][s]["routeB"]["windows"][W][sd]["fraction"][c]
    oth = [s for s in SALTS if s != "SA_NO3"]
    kk = [100 * f5(s, "CB", "cation") for s in SYSTEMS[:3]]
    ko = lambda s, k: 100 * F["systems"][s]["fine"]["0.50"]["CB"]["K_orbital_fraction"][k]
    stp = {(s, sd): 100 * max(abs(F["systems"][s]["fine"][w][sd]["fraction"]["anion"] -
                                  F["systems"][s]["fine"]["0.50"][sd]["fraction"]["anion"]) for w in ("0.48", "0.52"))
           for s in SYSTEMS for sd in ("VB", "CB")}
    big = [(s, sd) for (s, sd), v in stp.items() if v >= STEEP_PTS]
    rest = math.ceil(100 * max(v for k, v in stp.items() if k not in big)) / 100
    sgs = ("ring_C6H4", "NH3", "SO2NH2")
    big_sg = [(s, sd) for s in SALTS for sd in ("VB", "CB")
              if 100 * max(abs(F["systems"][s]["fine"][w][sd]["fraction"][g] -
                               F["systems"][s]["fine"]["0.50"][sd]["fraction"][g])
                           for w in ("0.48", "0.52") for g in sgs) >= STEEP_PTS]
    a(f"Reading (PBE; shares of the projected DOS at W = 0.5 eV unless stated): in SA_H2PO4, SA_ClO4, SA_Cl and SA_SO4 "
      f"the CB bottom is the cation (>= {100 * min(f5(s, 'CB', 'cation') for s in oth):.1f} %, ring-dominated); SA_NO3 "
      f"is the exception, with {100 * f5('SA_NO3', 'CB', 'anion'):.1f} % nitrate in the bottom 0.5 eV "
      f"({100 * f5('SA_NO3', 'CB', 'anion', '0.2'):.1f} / {100 * f5('SA_NO3', 'CB', 'anion', '1.0'):.1f} % at W = 0.2 / "
      "1.0 eV; anion-majority CBM state, JSON). At W = 0.5 eV the VB top is mixed in every salt (anion share "
      f"{100 * min(f5(s, 'VB', 'anion') for s in SALTS):.1f}-{100 * max(f5(s, 'VB', 'anion') for s in SALTS):.1f} %), "
      "but the VB-top share depends on W: at W = 0.2 eV the anion share is "
      + ", ".join(f"{100 * f5(s, 'VB', 'anion', '0.2'):.1f} % ({s})" for s in SALTS) +
      ", and one 0.02 eV grid step at W = 0.5 eV moves it by up to "
      + " and ".join(f"{stp[k]:.1f} points ({k[0]} {k[1]})" for k in big) +
      f" (<= {rest:.2f} point for every other system and edge; `{FINE.replace(REL + '/', '')}`). No VB-top share may be "
      "quoted without its W; the route-A VBM states are listed above (JSON, not rows). KDP's VB top is H2PO4- (>= "
      f"{100 * min(f5(s, 'VB', 'anion') for s in SYSTEMS[:3]):.1f} %); its CB bottom has a K-majority Loewdin share "
      f"({min(kk):.1f}-{max(kk):.1f} %) that sits on the K 4S pseudo-atomic orbital "
      f"({min(ko(s, 'wfc2') for s in SYSTEMS[:3]):.1f}-{max(ko(s, 'wfc2') for s in SYSTEMS[:3]):.1f} points) and the "
      f"unoccupied 4P ({min(ko(s, 'wfc4') for s in SYSTEMS[:3]):.1f}-{max(ko(s, 'wfc4') for s in SYSTEMS[:3]):.1f}), the "
      f"3S / 3P semicore each <= {max(max(ko(s, 'wfc1'), ko(s, 'wfc3')) for s in SYSTEMS[:3]):.1f} point: a "
      "basis-dependent share on diffuse K projectors, so a sentence says \"Loewdin K share\" and does not imply a "
      "K-cation conduction band. All of this is PBE's ordering; the Gamma HSE06 - PBE shifts are not rigid near the "
      "edges (A6 section 7), so nothing here may be tied causally to Delta_HSE.\n")
    a("## Fixes after VERIFY.md\n")
    a("VERIFY.md (independent verifier, 2 Dec 2026): all 74 values correct; verdict READY-WITH-FIXES with one required "
      "fix and eight optional minor notes. Applied as follows.\n")
    a(f"- **F1 (required) - done.** `DECISION` and `DEFAULTS` re-pinned to the versions of commit ca85475: "
      f"`{DECISION[0]}` {DECISION[1]} (was 1a436c23..., commit 110b628) and `{DEFAULTS[0]}` {DEFAULTS[1]} (was "
      "cab92b6a..., commit 366ba96). The ca85475 changes are append-only (decisions S2-9 to S2-17; the \"Settled 2 "
      "Dec\" paragraph); decision S2-2 and default D-12, which the rows cite, are unchanged (git diff checked). F1 was "
      "applied alone first and the file regenerated: candidate_rows.csv then differed from the reviewed file (md5 "
      f"{REVIEWED[0][:8]}) only in the three md5 prefixes (1a436c23 -> bb411a5f, cab92b6a -> fbcb40a4, generator "
      "294e82e5 -> its new md5; checked by substitution, byte-identical), and `--check` passed. The minor-note changes "
      "below came after that. If either pinned file is edited again before the stamp, re-pin and regenerate again.")
    a("- **Minor 1 (SA_NO3 VB-top share on a steep step) - done.** New `pdos_window_fine.py` -> `out/window_fine.json` "
      "(route B at W = 0.48 / 0.50 / 0.52 eV; self-check above). Every 0.5 eV cation / anion row note now quotes the "
      "anion share at W = 0.48 and 0.52 eV, and every 0.5 eV sub-group row note the sub-group shares. Where one grid "
      f"step moves the anion share by >= {STEEP_PTS:.1f} point ("
      + ", ".join(f"{k[0]} {k[1]}" for k in big) + ") the note says that the share is not robust to better than "
      "about +/- that many points and must be quoted with its W; where it moves a sub-group share that much ("
      + ", ".join(f"{k[0]} {k[1]}" for k in big_sg) + ") the sub-group note says to quote the shares with their W. "
      "The README reading above is now stated at W = 0.5 eV, with the 0.2 eV shares and the route-A VBM-state "
      "majorities.")
    a("- **Minor 2 (KDP K-majority CB bottom is K 4s Loewdin weight) - done.** Same script: K share split by K "
      "pseudo-atomic orbital, labels from the K UPF (md5 checked against scf.out). Every KDP CB row note (W = 0.2, 0.5, "
      "1.0 eV) gives the split and says it is a basis-dependent Loewdin share, not by itself a K-cation conduction band; "
      "the README reading says \"Loewdin K share\".")
    a("- **Minor 3 (A - B row unit '%/%' for percentage points) - not changed.** The verifier accepts it as is (L74 "
      "uses '%' for a signed pair; the note says \"percentage points\").")
    a(f"- **Minor 4 (spilling rows labelled \"band-edge character\") - done.** Their level_of_theory now starts \"{LABEL_S}\".")
    a(f"- **Minor 5 (spilling notes do not cite the independent parse) - done.** They cite `{CHECK}` (field "
      "'spilling'), and the generator stops unless it equals the printed value.")
    a("- **Minor 6 (KDP_c \"the bond graph isolates it\") - done.** The KDP_c notes now name the criterion (ASE natural "
      "cutoffs x 1.15; x 1.10 the same; x 1.25 one H4O8P2 network, from pdos_fragments.json) and say that the element "
      "classes do not depend on it.")
    a("- **Minor 7 (`out/` owned by jupiter:gpio) - not changed.** Ownership only, harmless for git; the existing files "
      "are left as they are. The new `out/window_fine.json` was pulled with `rsync -t` (owner root).")
    a("- **Minor 8 (\"--check reproduces byte for byte\" was false after ca85475) - resolved by F1.** `--check` passes "
      "again on the Pi.")
    a("- **Values:** no row value, unit, system or quantity changed (the generator checks the md5 of those four columns "
      f"against the reviewed file: {REVIEWED[2][:8]}); the notes changed as listed, and the spilling rows' "
      "level_of_theory.\n")
    a("## How to rerun and stamp\n")
    a("```\n# piserver, /data/work/s2_20261202/pdos (repo/ = the staged repo files, extract/ = tar xzf of the six "
      "tarballs)\n~/.venvs/sulfa/bin/python -I repo/analysis/s2_20261202/pdos/pdos_fragments.py --root repo --out out\n"
      "~/.venvs/sulfa/bin/python -I repo/analysis/s2_20261202/pdos/check_pdos_independent.py --root repo --extract "
      "extract --main out/pdos_fragments.json --out out/independent_check.json\n"
      "MPLCONFIGDIR=$PWD/.mpl ~/.venvs/sulfa/bin/python -I repo/analysis/s2_20261202/pdos/plot_quicklook.py --out out\n"
      "# piserver, /data/work/s2_20261202/pdos/fixv (pdos_window_fine.py, out/pdos_fragments.json and the K UPF from "
      "/root/sulfa-nlo-archive/pseudo/sssp/ staged with md5)\n~/.venvs/sulfa/bin/python -I -B pdos_window_fine.py "
      "--root ../repo --main pdos_fragments.json --upf K.pbe-spn-kjpaw_psl.1.0.0.UPF --out out/window_fine.json\n"
      "# Pi, repository root (seconds)\npython3 -I analysis/s2_20261202/pdos/make_pdos_rows.py --check\n"
      "python3 -I analysis/s2_20261202/pdos/make_pdos_rows.py --commit <HASH>   # after the commit that holds this "
      "folder\npython3 tools/append_rows.py analysis/s2_20261202/pdos/candidate_rows.csv   # dry run, then --yes\n```")
    return "\n".join(o) + "\n"


def mask_commit(text):
    rows = list(csv.reader(io.StringIO(text, newline="")))
    return [r if i == 0 else r[:7] + [""] + r[8:] for i, r in enumerate(rows)]


def check(csv_text, map_text, readme):
    bad = []
    for fn, new in ((F_CSV, csv_text), (F_MAP, map_text), (F_README, readme)):
        p = os.path.join(HERE, fn)
        if not os.path.isfile(p):
            bad.append(f"{fn}: missing")
            continue
        old = open(p, "rb").read().decode()
        if fn == F_CSV:
            same = (mask_commit(old) == mask_commit(new) and old.count("\r\n") == new.count("\r\n") and
                    len(old) - len(new) == sum(len(r[7]) - len(PENDING)
                                               for r in list(csv.reader(io.StringIO(old, newline="")))[1:]))
        else:
            same = old == new
        if not same:
            bad.append(f"{fn}: differs from the regenerated text")
    return bad


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--check", action="store_true")
    g.add_argument("--commit", metavar="HASH")
    A = ap.parse_args()
    csv_text, map_text, readme = build()
    if A.check or A.commit:
        bad = check(csv_text, map_text, readme)
        if bad:
            stop("check FAILED:\n" + "\n".join(bad))
        print(f"check OK: {F_CSV}, {F_MAP}, {F_README} = regenerated text (git_commit excepted)")
        if not A.commit:
            return
        h = A.commit
        if subprocess.run(["git", "-C", REPO, "cat-file", "-e", f"{h}^{{commit}}"]).returncode:
            stop(f"unknown commit {h}")
        want = dict(INPUTS)
        want[f"{REL}/{F_MAP}"] = md5b(map_text.encode())
        want[f"{REL}/{F_README}"] = md5b(readme.encode())
        for l in open(os.path.join(HERE, "inputs", "MD5SUMS")):
            m5, p = l.rstrip("\n").split("  ", 1)
            want[f"{REL}/inputs/{p}"] = m5
        curve = os.path.join(HERE, "out", "curves", "MD5SUMS")
        for l in open(curve):
            m5, p = l.split()
            want[f"{REL}/out/curves/{p}"] = m5
        req = "".join(f"{h}:{rel}\n" for rel in sorted(want)).encode()
        p = subprocess.run(["git", "-C", REPO, "cat-file", "--batch"], input=req, capture_output=True, check=True)
        buf, errs, i = p.stdout, [], 0
        for rel in sorted(want):
            nl = buf.index(b"\n", i)
            hd = buf[i:nl].decode().split()
            if hd[-1] == "missing":
                errs.append(f"{rel}: not in {h}")
                i = nl + 1
                continue
            size = int(hd[2])
            body = buf[nl + 1:nl + 1 + size]
            i = nl + 1 + size + 1
            if md5b(body) != want[rel]:
                errs.append(f"{rel}: md5 in {h} {md5b(body)} != {want[rel]}")
        q = subprocess.run(["git", "-C", REPO, "show", f"{h}:{SUMMARY}"], capture_output=True)
        if q.returncode or md5b(b"".join(q.stdout.splitlines(keepends=True)[:SUMMARY_LINES])) != SUMMARY_MD5:
            errs.append(f"{SUMMARY}: first {SUMMARY_LINES} lines differ in {h}")
        q = subprocess.run(["git", "-C", REPO, "show", f"{h}:{REL}/{F_CSV}"], capture_output=True)
        if q.returncode or mask_commit(q.stdout.decode()) != mask_commit(csv_text):
            errs.append(f"{REL}/{F_CSV}: not in {h} or its rows differ")
        if errs:
            stop("commit check FAILED:\n" + "\n".join(errs))
        rows = list(csv.reader(io.StringIO(csv_text, newline="")))
        out = io.StringIO()
        w = csv.writer(out, lineterminator="\r\n")
        for k, r in enumerate(rows):
            w.writerow(r if k == 0 else r[:7] + [h] + r[8:])
        with open(os.path.join(HERE, F_CSV), "w", newline="") as f:
            f.write(out.getvalue())
        print(f"commit {h} holds all {len(want)} cited files with the cited md5; stamped git_commit = {h} in {F_CSV} "
              f"({len(rows) - 1} rows)")
        return
    for fn, t in ((F_CSV, csv_text), (F_MAP, map_text), (F_README, readme)):
        with open(os.path.join(HERE, fn), "w", newline="") as f:
            f.write(t)
    print(f"wrote {F_CSV} ({csv_text.count(chr(13) + chr(10)) - 1} rows), {F_MAP}, {F_README} in {HERE}")


if __name__ == "__main__":
    main()
