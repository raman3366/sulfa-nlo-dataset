#!/usr/bin/env python3
"""Candidate summary.csv rows for SA_SO4 V4 linear optics (msi 10.8.3 reruns), built only from
results/stage3/SA_SO4/msi_reruns_ar1083/band_check_linear.json (which holds the optic_analysis.py f0726aba values and
the md5 of every analysis JSON it read), the rerun (i) comparator record, results/stage2/SA_SO4/scissor_nc.json and the
s6 V4-C verdict. Written to a separate CSV with results/summary.csv's header and column order,
csv.writer(lineterminator='\\r\\n'). The lead appends (tools/append_rows.py); this script never touches summary.csv.

Copy of validation/v4/SA_Cl/msi_reruns_20261126/analysis/make_rows_candidate.py (md5 ee4bbc7c) with SA_SO4 paths and
values read from files instead of SA_Cl's typed ones; every difference is listed in DIFFS_vs_SA_Cl.txt. Same six
quantity names as SA_Cl (scripts/gonogo_table.py reads Delta_n_1064nm_v4_ar1083 / Delta_n_532nm_v4_ar1083 for SA_SO4);
the band-scan row is named for SA_SO4's last doubling 912 -> 1824.
Band status: the HANDOVER Stage-3 rule (ruling 2A's rule). PASS -> 'BAND-CONVERGED ...' with the last-step change as
the band uncertainty. FAIL -> every row's note starts '[PENDING owner ruling: ...]' (ruling 2A is not extended to a
failing SA_SO4; tools/append_rows.py refuses such rows).

usage: python3 make_rows_candidate.py BAND_CHECK_JSON OUT_CSV --commit SHA [--date YYYY-MM-DD]
"""
import argparse
import csv
import hashlib
import json
import os
import sys

HEADER = ["system", "quantity", "value", "unit", "level_of_theory", "source_file", "date", "git_commit", "note"]
RES = "results/stage3/SA_SO4/msi_reruns_ar1083"
ARCH = "/root/sulfa-nlo-archive/msi/v4_reruns/SA_SO4"
ARCH_MD5 = "fef9a8c7"                           # md5 of ARCH/MD5SUMS (pull_msi.sh COPY_OK SA_SO4 199 files)
CMP = ARCH + "/cmp/A3prod_1083_vs_vm.json"      # rerun (i) comparator record
SCISSOR = "results/stage2/SA_SO4/scissor_nc.json"
V4C = "/root/sulfa-nlo-archive/skdt3/s6/runs/v4/SA_SO4/cmp/V4C_VERDICT.json"
SG_NUMBER = 60                                  # Pbcn; spglib 2.8.0 on gs.abi (symprec 1e-3): 60 Pbcn mmm, 8 rotations
NB, NB_PREV, NB_HALF = 1824, 1368, 912
SCAN = ("optic_hse_nbs732", "optic_hse_nbs912", "optic_hse_nbs1368", "optic_hse")


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("band_check")
    ap.add_argument("out")
    ap.add_argument("--date", default="2026-11-29")
    ap.add_argument("--commit", required=True)
    a = ap.parse_args()
    B = json.load(open(a.band_check))
    B["_md5"] = md5(a.band_check)
    with open("results/summary.csv", newline="") as f:
        rd = csv.reader(f)
        hdr = next(rd)
        have = {(r[0], r[1]) for r in rd if len(r) >= 2}
    if hdr != HEADER:
        sys.exit(f"STOP: summary.csv header {hdr}")
    V = B["values"]
    runs = B["runs"]
    hse, plus, minus, pbe = (V[s] for s in ("optic_hse", "optic_hse_plus300meV", "optic_hse_minus300meV", "optic_pbe"))
    S = json.load(open(SCISSOR))
    rh = runs["optic_hse"]
    if rh["nband_sum"] != NB or abs(rh["scissor_Ha"] - S["scissor_Ha"]) > 1e-12 or rh["optic_version"] != "10.8.3":
        sys.exit("STOP: optic_hse is not the 1824-band NC-scissor 10.8.3 leg")
    for s, k in (("optic_hse_plus300meV", "scissor_plus300meV_Ha"), ("optic_hse_minus300meV", "scissor_minus300meV_Ha")):
        if abs(runs[s]["scissor_Ha"] - S[k]) > 1e-12:
            sys.exit(f"STOP: {s} scissor {runs[s]['scissor_Ha']} != {SCISSOR} {k}")
    if B["pointgroup"] != "mmm" or B["spacegroup"] != "Pbcn":
        sys.exit("STOP: point group / space group")
    for s, r in runs.items():
        if r["nan_gate"]["status"] != "PASS":
            sys.exit(f"STOP: NaN gate {s}")
    C = json.load(open(CMP))
    if C["nc_decisive"] != "PASS" or not C["optic_nc"]["ok"]:
        sys.exit("STOP: rerun (i) comparator is not NC_DECISIVE PASS")
    nc_rel = C["optic_nc"]["linopt_epsilon_rel"]
    nc_abs = C["information"]["optic_nc_numeric_datasets_that_differ"]["linopt_epsilon"]
    if json.load(open(V4C))["V4C_verdict"] != "PASS":
        sys.exit("STOP: SA_SO4 V4-C verdict is not PASS")
    sc = {s: runs[s]["scissor_Ha"] for s in ("optic_hse", "optic_hse_plus300meV", "optic_hse_minus300meV")}
    FR = json.load(open(runs["optic_hse"]["analysis_json"]))["results"][0]
    SY = FR["system"]
    LAT = FR["frame"]["conventional_lattice_A"]
    if any(abs(LAT[i][j]) > 0 for i in range(3) for j in range(3) if i != j):
        sys.exit("STOP: conventional lattice not diagonal")
    with open("structures/expected_cells.csv", newline="") as f:
        sg_cif = next(r["space_group"] for r in csv.DictReader(f) if r["id"] == "SA_SO4")
    abc = f"a {LAT[0][0]:g}, b {LAT[1][1]:g}, c {LAT[2][2]:g} A"
    kmesh = "x".join(str(x) for x in SY["k_optics"])
    # band status: HANDOVER Stage-3 rule (criterion of record, ruling 2A's rule)
    H = {c["point"]: c for c in B["criterion_handover_1368_1824"]}
    U = B["band_uncertainty_last_step"]
    hpass = B["band_verdict_handover"] == "PASS"
    # no ';' inside these parentheses: scripts/gonogo_table.py reads the flags with 'BAND-CONVERGED by[^;]*' and
    # 'band uncertainty [^;]*' (verifier fix, 29 Nov: a ';' there cut the flags in GONOGO_TABLE.csv mid-parenthesis)
    hrule = (f"HANDOVER Stage-3 rule (nband x {NB / NB_PREV:.3f}, {NB_PREV} -> {NB}: max |change of Re eps_ii| "
             f"{100 * H['1064']['value']:.3f} % at 1064 nm, {100 * H['532']['value']:.3f} % at 532 nm, limit 1 %, "
             f"the rule of Anantha ruling 2A, 29 Nov 2026, given for SA_Cl)")

    def flag(key):
        u = U[key]
        lab = {"lowest_omega": "static"}.get(key, f"{key} nm")
        also = "" if key == "1064" else f", 1064 nm {abs(U['1064']['d_delta_n']):.5f}"
        if hpass:
            return (f"BAND-CONVERGED by the {hrule}; band uncertainty |dDelta n| {abs(u['d_delta_n']):.5f} "
                    f"({NB_PREV} -> {NB}, {lab}{also}); the stricter V4 draft "
                    f"limits (never confirmed) are reported for information: ")
        return (f"[PENDING owner ruling: SA_SO4 FAILS the {hrule}; ruling 2A is not extended to SA_SO4; last-step "
                f"|dDelta n| {abs(u['d_delta_n']):.5f} ({lab})] ")
    lot = ("ABINIT 10.8.3 optic (IPA, length gauge), linear only (components 11 22 33 23 13 12); A3 route: wfk_ddk EVKs "
           "on the production IBZ WFK (snlo-s6, ABINIT 10.0.3; V4-C PASS with the 1e-10 Ha guard, Anantha 26 Nov) and the "
           "IBZ GSR; rerun (i) PASS (NC_DECISIVE: OPTIC.nc linopt_epsilon max abs diff "
           f"{nc_abs:.1e}, {nc_rel:.1e} of max, limit 1.3e-7; owner's full-precision rule, 26 Nov, accepted for SA_SO4 "
           f"29 Nov); NC HSE scissor {sc['optic_hse']:.7f} Ha ({S['scissor_eV']:.4f} eV, {SCISSOR}); nband_sum {NB} "
           f"(6 x nocc {SY['nocc']}; nband {SY['nband_optics']}, {SY['nband_converged']} converged to tolwfr); "
           f"k {kmesh}; ecut {SY['ecut_Ha']:.1f} Ha; broadening {rh['broadening_Ha']:g} Ha; PBE+D3(BJ) fixed-cell relaxed "
           "geometry at the X-ray cell (results/stage1/SA_SO4/relax_fixedcell.out); calculation frame "
           f"x||a, y||b, z||c ({abc}, the CIF's {sg_cif} setting of space group {SG_NUMBER}, spglib standard symbol "
           f"{B['spacegroup']}; point group mmm: eps diagonal, principal axes = a, b, c); msi 1 rank, optic binary "
           "c038e3cd")
    st = B["band_steps"]
    scan = [V[s]["1064"]["delta_n"] for s in SCAN]

    def band_status():
        c = B["v4_draft_last_doubling_912_1824_information"]
        bad = [x for x in c if x["verdict"] != "PASS"]
        return (f"band check (V4_PLAN_DRAFT §5, last doubling {NB_HALF} -> {NB} = 3 -> 6 x nocc): "
                f"{B['v4_draft_verdict_information']} ({len(bad)} of {len(c)} checks over the limits: |dDelta n| < 0.002, "
                f"|dn_i| < 0.003 at 1064/532 nm and static, eps_inf < 0.5 %; proposed, not adopted: Anantha ruling 2A, "
                f"29 Nov 2026, uses the HANDOVER Stage-3 rule)")

    def src(stems, extra=""):
        parts = []
        for s, kind in stems:
            r = runs[s]
            j, m = (r["analysis_json"], r["analysis_md5"]) if kind == "a" else (r["lin1550_json"], r["lin1550_md5"])
            parts.append(f"{RES}/{os.path.basename(j)} (md5 {m[:8]})")
        legs = sorted({s.replace('optic_', '') for s, _ in stems})
        return ("; ".join(parts) + f" (msi:/data/runs/v4_reruns/SA_SO4/run/{{{','.join('optic_' + x for x in legs)}}}; "
                f"archive {ARCH}/run, MD5SUMS {ARCH_MD5}; analysis msi:/data/runs/v4_reruns/SA_SO4_ana_20261129)" + extra)

    def nline(v, key):
        t = v[key]
        ax = {"x": "a", "y": "b", "z": "c"}
        return " ".join(f"{n:.5f} ({ax[x[0]]})" for n, x in zip(t["n_principal"], t["principal_axes"]))

    rows = []

    def dn_row(key, qname, label, kind):
        h, p, m, b = (x[key]["delta_n"] for x in (hse, plus, minus, pbe))
        trend = " / ".join(f"{V[s][key]['delta_n']:.5f}" for s in SCAN)
        s = st[f"{NB_HALF}->{NB}"][key]
        note = (f"{flag(key)}V4 production ({label}, {hse[key]['E_eV']:.5f} eV); principal n {nline(hse, key)} (IPA, no "
                f"local fields); {band_status()}; at this point {NB_HALF} -> {NB}: Delta n {s['d_delta_n']:+.5f}, n_i up "
                f"to {s['max_abs_dn_i']:.5f}; band trend 732 / 912 / 1368 / 1824: {trend}; scissor -/+0.3 eV: {m:.5f} / "
                f"{p:.5f}; PBE (scissor 1e-10 Ha guard, 0 of record): {b:.5f}")
        rows.append(["SA_SO4", qname, f"{h:.5f}", "-", lot, src([("optic_hse", kind)]), a.date, a.commit, note])

    dn_row("1064", "Delta_n_1064nm_v4_ar1083", "1064 nm", "a")
    dn_row("532", "Delta_n_532nm_v4_ar1083", "532 nm", "a")
    dn_row("1550", "Delta_n_1550nm_v4_ar1083", "1550 nm; scripts/optic_analysis.py code with LAMBDA_N + 1550 nm via "
           "validation/v4/SA_SO4/msi_reruns_20261129/analysis/lin_lambda.py", "l")
    dn_row("lowest_omega", "Delta_n_static_IPA_v4_ar1083", "lowest optic energy; IPA eps_inf without local "
           "fields (DFPT eps_inf with local fields is Q2, stage 5)", "a")
    # scissor sensitivity of Delta n(1064)
    h, p, m = (x["1064"]["delta_n"] for x in (hse, plus, minus))
    note = (f"{flag('1064')}Delta n(1064) {m:.5f} / {h:.5f} / {p:.5f} at -0.3 / 0 / +0.3 eV about the NC scissor "
            f"({sc['optic_hse_minus300meV']:.7f} / {sc['optic_hse']:.7f} / {sc['optic_hse_plus300meV']:.7f} Ha); 532 nm "
            f"{minus['532']['delta_n']:.5f} / {hse['532']['delta_n']:.5f} / {plus['532']['delta_n']:.5f} "
            f"({(minus['532']['delta_n'] - hse['532']['delta_n']) / hse['532']['delta_n'] * 100:+.1f}/"
            f"{(plus['532']['delta_n'] - hse['532']['delta_n']) / hse['532']['delta_n'] * 100:+.1f} %); static "
            f"{minus['lowest_omega']['delta_n']:.5f} / {hse['lowest_omega']['delta_n']:.5f} / "
            f"{plus['lowest_omega']['delta_n']:.5f}; nband_sum {NB}; {band_status()}")
    old = f"NC HSE scissor {sc['optic_hse']:.7f} Ha ({S['scissor_eV']:.4f} eV, {SCISSOR})"
    if old not in lot:
        sys.exit("STOP: scissor text not found in the level of theory")
    rows.append(["SA_SO4", "Delta_n_1064nm_scissor_sensitivity_v4_ar1083",
                 f"{(m - h) / h * 100:+.1f}/{(p - h) / h * 100:+.1f}", "%",
                 lot.replace(old, f"scissor NC HSE -/+0.3 eV ({sc['optic_hse_minus300meV']:.7f}/"
                                  f"{sc['optic_hse_plus300meV']:.7f} Ha; NC {sc['optic_hse']:.7f} Ha, {SCISSOR}); value = "
                                  "(-0.3 eV - 0)/0 / (+0.3 eV - 0)/0 of Delta n(1064)"),
                 src([("optic_hse_minus300meV", "a"), ("optic_hse", "a"), ("optic_hse_plus300meV", "a")]),
                 a.date, a.commit, note])
    # band scan
    s1, s2 = st[f"{NB_HALF}->{NB}"], st[f"{NB_PREV}->{NB}"]
    chk = "; ".join(f"{c['point']} {c['quantity']} {c['value']:.5f} (limit {c['limit']}) {c['verdict']}"
                    for c in B["v4_draft_last_doubling_912_1824_information"])
    hchk = "; ".join(f"{c['point']} nm max |dRe eps_ii| {100 * c['value']:.3f} % (limit 1 %) {c['verdict']}"
                     for c in B["criterion_handover_1368_1824"])
    note = (f"{flag('1064')}V4 band scan at the NC scissor, nband_sum 732 / 912 / 1368 / 1824 (2.4 / 3 / 4.5 / 6 x nocc "
            f"{SY['nocc']}), the same EVK/GSR, inputs differ only in nband_sum; criterion of record (HANDOVER Stage 3, "
            f"ruling 2A's rule) on {NB_PREV} -> {NB}: {hchk}; BAND VERDICT (HANDOVER rule) {B['band_verdict_handover']}; "
            f"value = Delta n(1064) change over the last doubling {NB_HALF} -> {NB}; V4 draft §5 limits on that doubling "
            f"(reports/V4_PLAN_DRAFT_2026-11-17.md §5, proposed there 'to be confirmed by Anantha', not adopted; "
            f"information): {chk}; V4 draft verdict {B['v4_draft_verdict_information']}. Delta n(1064) 732 / 912 / 1368 / "
            f"1824: {' / '.join(f'{x:.5f}' for x in scan)}; last step {NB_PREV} -> {NB}: Delta n "
            f"{s2['1064']['d_delta_n']:+.5f} (1064), {s2['532']['d_delta_n']:+.5f} (532), n_i up to "
            f"{s2['1064']['max_abs_dn_i']:.5f}, eps_inf {s2['lowest_omega']['max_abs_eps_rel'] * 100:.5f} %; PBE guard scan "
            f"(information) {NB_PREV} -> {NB}: max |dRe eps_ii| "
            f"{100 * B['handover_pbe_scan_information']['1064']['value']:.3f} % (1064), "
            f"{100 * B['handover_pbe_scan_information']['532']['value']:.3f} % (532); principal axes the same "
            f"(n_b < n_a < n_c) at every band count, scissor and wavelength")
    if not B["principal_axis_order_same_everywhere_msi"] or V["optic_hse"]["1064"]["principal_axes"] != ["y", "x", "z"]:
        sys.exit("STOP: principal-axis order is not y/x/z everywhere")
    rows.append(["SA_SO4", f"nband_sum_scan_abs_change_Delta_n_1064nm_{NB_HALF}_{NB}_v4_ar1083",
                 f"{s1['1064']['d_delta_n']:+.5f}", "-",
                 lot.replace(f"nband_sum {NB} (6 x nocc", f"nband_sum scan 732/912/1368/1824 (production {NB} = 6 x nocc"),
                 f"{RES}/band_check_linear.json (md5 {B['_md5'][:8]}); " + src([(s, "a") for s in SCAN]),
                 a.date, a.commit, note])
    keys = [(r[0], r[1]) for r in rows]
    if len(set(keys)) != len(keys):
        sys.exit("STOP: duplicate (system, quantity) among the candidate rows")
    dup = [k for k in keys if k in have]
    if dup:
        sys.exit(f"STOP: already in results/summary.csv: {dup}")
    with open(a.out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\r\n")
        w.writerow(HEADER)
        w.writerows(rows)
    print(f"wrote {len(rows)} rows to {a.out} (band verdict, HANDOVER rule: {B['band_verdict_handover']}; "
          f"{'no PENDING row' if hpass else 'all rows PENDING owner ruling'})")


if __name__ == "__main__":
    main()
