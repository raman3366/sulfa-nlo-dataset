#!/usr/bin/env python3
"""Candidate summary.csv rows for SA_Cl V4 linear optics (msi 10.8.3 reruns), built only from
results/stage3/SA_Cl/msi_reruns_ar1083/band_check_linear.json (which holds the optic_analysis.py f0726aba values and the
md5 of every analysis JSON it read). Written to a separate CSV with results/summary.csv's header and column order,
csv.writer(lineterminator='\\r\\n'). The lead appends after the verifier; this script never touches summary.csv.

usage: python3 make_rows_candidate.py BAND_CHECK_JSON OUT_CSV [--date YYYY-MM-DD] [--commit SHA]
"""
import argparse
import csv
import hashlib
import json
import os
import sys

HEADER = ["system", "quantity", "value", "unit", "level_of_theory", "source_file", "date", "git_commit", "note"]
RES = "results/stage3/SA_Cl/msi_reruns_ar1083"
ARCH = "/root/sulfa-nlo-archive/msi/v4_reruns/SA_Cl"
CMP = ARCH + "/cmp/A3prod_1083_vs_vm.json"      # rerun (i) comparator record (archive MD5SUMS ac09f39d)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("band_check")
    ap.add_argument("out")
    ap.add_argument("--date", default="2026-11-29")
    ap.add_argument("--commit", required=True)
    a = ap.parse_args()
    B = json.load(open(a.band_check))
    B["_md5"] = hashlib.md5(open(a.band_check, "rb").read()).hexdigest()
    with open("results/summary.csv", newline="") as f:
        hdr = next(csv.reader(f))
    if hdr != HEADER:
        sys.exit(f"STOP: summary.csv header {hdr}")
    V = B["values"]
    runs = B["runs"]
    hse, plus, minus, pbe = (V[s] for s in ("optic_hse", "optic_hse_plus300meV", "optic_hse_minus300meV", "optic_pbe"))
    rh = runs["optic_hse"]
    if rh["nband_sum"] != 1632 or abs(rh["scissor_Ha"] - 0.051269) > 1e-12 or rh["optic_version"] != "10.8.3":
        sys.exit("STOP: optic_hse is not the 1632-band NC-scissor 10.8.3 leg")
    if B["pointgroup"] != "mmm":
        sys.exit("STOP: point group")
    for s, r in runs.items():
        if r["nan_gate"]["status"] != "PASS":
            sys.exit(f"STOP: NaN gate {s}")
    C = json.load(open(CMP))
    if C["nc_decisive"] != "PASS" or not C["optic_nc"]["ok"]:
        sys.exit("STOP: rerun (i) comparator is not NC_DECISIVE PASS")
    nc_rel = C["optic_nc"]["linopt_epsilon_rel"]
    nc_abs = C["information"]["optic_nc_numeric_datasets_that_differ"]["linopt_epsilon"]
    sc = {s: runs[s]["scissor_Ha"] for s in ("optic_hse", "optic_hse_plus300meV", "optic_hse_minus300meV")}
    # verifier fix (27 Nov): state the cell lengths and the CIF setting with the frame, because spglib's standard
    # symbol Pccn labels the axes differently from the CIF's Pbnb setting that a, b, c refer to
    FR = json.load(open(runs["optic_hse"]["analysis_json"]))["results"][0]["frame"]
    LAT = FR["conventional_lattice_A"]
    if any(abs(LAT[i][j]) > 0 for i in range(3) for j in range(3) if i != j):
        sys.exit("STOP: conventional lattice not diagonal")
    with open("structures/expected_cells.csv", newline="") as f:
        sg_cif = next(r["space_group"] for r in csv.DictReader(f) if r["id"] == "SA_Cl")
    abc = f"a {LAT[0][0]:g}, b {LAT[1][1]:g}, c {LAT[2][2]:g} A"
    s14 = B["band_steps"]["1224->1632"]["1064"]
    flag = (f"BAND-CONVERGED by the HANDOVER Stage-3 rule (Anantha ruling 2A, 29 Nov 2026: 1224 -> 1632 Re eps change "
            f"{100 * s14['max_abs_eps_rel']:.2f} % < 1 %); band uncertainty |dDelta n| {abs(s14['d_delta_n']):.4f} (1224 -> 1632, 1064 nm); "
            f"the stricter V4 draft limits (never confirmed) are reported for information: ")
    lot = ("ABINIT 10.8.3 optic (IPA, length gauge), linear only (components 11 22 33 23 13 12); A3 route: wfk_ddk EVKs "
           "on the production IBZ WFK (snlo-s3, ABINIT 10.0.3; V4-C PASS with the 1e-10 Ha guard, Anantha 26 Nov) and the "
           "IBZ GSR; rerun (i) PASS (NC_DECISIVE: OPTIC.nc linopt_epsilon max abs diff "
           f"{nc_abs:.1e}, {nc_rel:.1e} of max, limit 1.3e-7; owner's full-precision rule, 26 Nov); "
           f"NC HSE scissor {sc['optic_hse']:.7f} Ha (1.3951 eV, results/stage2/SA_Cl/scissor_nc.json); nband_sum 1632 (6 x nocc "
           "272; nband 1796, 1632 converged to tolwfr); k 5x4x1; ecut 42.0 Ha; broadening 0.002 Ha; PBE+D3(BJ) "
           "fixed-cell relaxed geometry at the X-ray cell (results/stage1/SA_Cl/relax_fixedcell.out); calculation frame "
           f"x||a, y||b, z||c ({abc}, the CIF's {sg_cif} setting of space group 56, spglib standard symbol "
           f"{B['spacegroup']}; point group mmm: eps diagonal, principal axes = a, b, c); msi 1 rank, optic binary "
           "c038e3cd")
    ld = {c["point"] + "|" + c["quantity"]: c for c in B["criterion_last_doubling_816_1632"]}
    st = B["band_steps"]
    scan = [V[s]["1064"]["delta_n"] for s in ("optic_hse_nbs656", "optic_hse_nbs816", "optic_hse_nbs1224", "optic_hse")]

    def band_status():
        c = B["criterion_last_doubling_816_1632"]
        bad = [x for x in c if x["verdict"] != "PASS"]
        return (f"band check (V4_PLAN_DRAFT §5, last doubling 816 -> 1632 = 3 -> 6 x nocc): {B['band_verdict']} "
                f"({len(bad)} of {len(c)} checks over the limits: |dDelta n| < 0.002, |dn_i| < 0.003 at 1064/532 nm and "
                f"static, eps_inf < 0.5 %; proposed, not adopted: Anantha ruling 2A, 29 Nov 2026, uses the HANDOVER Stage-3 rule)")

    def src(stems, extra=""):
        parts = []
        for s, kind in stems:
            r = runs[s]
            j, m = (r["analysis_json"], r["analysis_md5"]) if kind == "a" else (r["lin1550_json"], r["lin1550_md5"])
            parts.append(f"{RES}/{os.path.basename(j)} (md5 {m[:8]})")
        legs = sorted({s.replace('optic_', '') for s, _ in stems})
        return ("; ".join(parts) + f" (msi:/data/runs/v4_reruns/SA_Cl/run/{{{','.join('optic_' + x for x in legs)}}}; "
                f"archive {ARCH}/run, MD5SUMS ac09f39d; analysis msi:/data/runs/v4_reruns/SA_Cl_ana_20261127)" + extra)

    def nline(v, key):
        t = v[key]
        ax = {"x": "a", "y": "b", "z": "c"}
        return " ".join(f"{n:.5f} ({ax[x[0]]})" for n, x in zip(t["n_principal"], t["principal_axes"]))

    rows = []

    def dn_row(key, qname, label, kind):
        h, p, m, b = (x[key]["delta_n"] for x in (hse, plus, minus, pbe))
        trend = " / ".join(f"{V[s][key]['delta_n']:.5f}" for s in ("optic_hse_nbs656", "optic_hse_nbs816",
                                                                     "optic_hse_nbs1224", "optic_hse"))
        s = st["816->1632"][key]
        note = (f"{flag}V4 production ({label}, {hse[key]['E_eV']:.5f} eV); principal n {nline(hse, key)} (IPA, no local "
                f"fields); {band_status()}; at this point 816 -> 1632: Delta n {s['d_delta_n']:+.5f}, n_i up to "
                f"{s['max_abs_dn_i']:.5f}; band trend 656 / 816 / 1224 / 1632: {trend}; scissor -/+0.3 eV: {m:.5f} / "
                f"{p:.5f}; PBE (scissor 1e-10 Ha guard, 0 of record): {b:.5f}")
        stems = [("optic_hse", kind)]
        rows.append(["SA_Cl", qname, f"{h:.5f}", "-", lot, src(stems), a.date, a.commit, note])

    dn_row("1064", "Delta_n_1064nm_v4_ar1083", "1064 nm", "a")
    dn_row("532", "Delta_n_532nm_v4_ar1083", "532 nm", "a")
    dn_row("1550", "Delta_n_1550nm_v4_ar1083", "1550 nm; scripts/optic_analysis.py code with LAMBDA_N + 1550 nm via "
           "validation/v4/SA_Cl/msi_reruns_20261126/analysis/lin_lambda.py", "l")
    dn_row("lowest_omega", "Delta_n_static_IPA_v4_ar1083", "lowest optic energy; IPA eps_inf without local "
           "fields (DFPT eps_inf with local fields is Q2, stage 5)", "a")
    # scissor sensitivity of Delta n(1064)
    h, p, m = (x["1064"]["delta_n"] for x in (hse, plus, minus))
    note = (f"{flag}Delta n(1064) {m:.5f} / {h:.5f} / {p:.5f} at -0.3 / 0 / +0.3 eV about the NC scissor ({sc['optic_hse_minus300meV']:.7f} / "
            f"{sc['optic_hse']:.7f} / {sc['optic_hse_plus300meV']:.7f} Ha); 532 nm {minus['532']['delta_n']:.5f} / {hse['532']['delta_n']:.5f} / "
            f"{plus['532']['delta_n']:.5f} ({(minus['532']['delta_n'] - hse['532']['delta_n']) / hse['532']['delta_n'] * 100:+.1f}/"
            f"{(plus['532']['delta_n'] - hse['532']['delta_n']) / hse['532']['delta_n'] * 100:+.1f} %); static "
            f"{minus['lowest_omega']['delta_n']:.5f} / {hse['lowest_omega']['delta_n']:.5f} / "
            f"{plus['lowest_omega']['delta_n']:.5f}; nband_sum 1632; {band_status()}")
    rows.append(["SA_Cl", "Delta_n_1064nm_scissor_sensitivity_v4_ar1083",
                 f"{(m - h) / h * 100:+.1f}/{(p - h) / h * 100:+.1f}", "%",
                 lot.replace(f"NC HSE scissor {sc['optic_hse']:.7f} Ha (1.3951 eV, results/stage2/SA_Cl/scissor_nc.json)",
                             f"scissor NC HSE -/+0.3 eV ({sc['optic_hse_minus300meV']:.7f}/{sc['optic_hse_plus300meV']:.7f} "
                             f"Ha; NC {sc['optic_hse']:.7f} Ha, results/stage2/SA_Cl/scissor_nc.json); value = (-0.3 eV - 0)/0 / (+0.3 eV - 0)/0 of "
                             "Delta n(1064)"),
                 src([("optic_hse_minus300meV", "a"), ("optic_hse", "a"), ("optic_hse_plus300meV", "a")]),
                 a.date, a.commit, note])
    # band scan
    s1, s2 = st["816->1632"], st["1224->1632"]
    chk = "; ".join(f"{c['point']} {c['quantity']} {c['value']:.5f} (limit {c['limit']}) {c['verdict']}"
                    for c in B["criterion_last_doubling_816_1632"])
    note = (f"V4 band scan at the NC scissor, nband_sum 656 / 816 / 1224 / 1632 (2.4 / 3 / 4.5 / 6 x nocc 272), the "
            f"same EVK/GSR, inputs differ only in nband_sum; criterion of record for SA_Cl linear optics "
            f"(reports/V4_PLAN_DRAFT_2026-11-17.md §5, proposed there 'to be confirmed by Anantha'; PLAN §6.2/§6.3): "
            f"{chk}; BAND VERDICT {B['band_verdict']}: SA_Cl linear optics are NOT band-converged at 1632 by this "
            f"criterion (V4 draft, not adopted; ruling 2A: HANDOVER Stage-3 rule). Delta n(1064) 656 / 816 / 1224 / "
            f"1632: {' / '.join(f'{x:.5f}' for x in scan)}; information 1224 -> 1632: Delta n {s2['1064']['d_delta_n']:+.5f} "
            f"(1064), n_i up to {s2['1064']['max_abs_dn_i']:.5f}, eps_inf {s2['lowest_omega']['max_abs_eps_rel'] * 100:.5f} %; "
            f"principal axes the same (n_b < n_c < n_a) at every band count")
    rows.append(["SA_Cl", "nband_sum_scan_abs_change_Delta_n_1064nm_816_1632_v4_ar1083",
                 f"{s1['1064']['d_delta_n']:+.5f}", "-", lot.replace("nband_sum 1632 (6 x nocc", "nband_sum scan "
                 "656/816/1224/1632 (production 1632 = 6 x nocc"),
                 f"{RES}/band_check_linear.json (md5 {B['_md5'][:8]}); " + src([("optic_hse_nbs656", "a"),
                 ("optic_hse_nbs816", "a"), ("optic_hse_nbs1224", "a"), ("optic_hse", "a")]),
                 a.date, a.commit, note])
    with open(a.out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\r\n")
        w.writerow(HEADER)
        w.writerows(rows)
    print(f"wrote {len(rows)} rows to {a.out}")


if __name__ == "__main__":
    main()
