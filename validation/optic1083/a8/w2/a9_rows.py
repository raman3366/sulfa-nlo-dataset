#!/usr/bin/env python3
"""CANDIDATE results/summary.csv rows for SA_ClO4 A8 (A9), built only from the analysis files, never typed by hand.

Rows (system SA_ClO4; suffix _a8_ar1083 as row 322 of 25 Nov), following the earlier production rows (SA_ClO4 rows
131-136, SA_H2PO4 169-175 and 195, SA_H2PO4 nb14 243):
  max_abs_d_{1064nm,1550nm,lowest_omega}_a8_ar1083     hse nbs2024 = option A's source; labelled NOT BAND-CONVERGED
                                                        with the band uncertainty = 1012 -> 2024 change of max|d| at
                                                        that point, relative to 2024 (DECISION_SHG_REPORTING.md)
  Delta_n_{1064nm,532nm,static_IPA}_a8_ar1083           hse nbs2024 (linear optics are converged: reported normally)
  Kleinman_spread_lowest_omega_a8_ar1083                hse nbs2024, largest spread (an uncertainty, not a criterion)
  max_abs_d_1064nm_scissor_sensitivity_a8_ar1083        "+a/-b" %: (-0.3 eV - 0)/0 and (+0.3 eV - 0)/0 at nbs2024
  max_abs_d_1064nm_nbs1518_a8_ar1083                    the 1518 band-trend point, with trend_1518.py's verdict
The PBE (no scissor) nbs2024 values go into the notes, as row 131 did for 10.0.3.

Inputs: --dir   the merged-root folder with optic_hse_nbs1518 / optic_pbe_nbs2024 / optic_hse_{plus,minus}300meV_nbs2024
                _analysis.json (wave 2)
        --w1-dir optic_hse_nbs1012_analysis.json and optic_hse_nbs2024_analysis.json (wave 1)
        --trend trend_1518.json, --static-root static_root.json (wave 2), --w1-static-root (wave 1, optional),
        --checks the check_rerun.py JSON folder (consistency must be OK in every wave-2 job)
Writes --out (CSV with the summary.csv header, CRLF, csv.writer lineterminator='\\r\\n'). With --append SUMMARY it
appends the same rows to SUMMARY instead, only if the header matches, the file ends with a newline, --git-commit is
given and none of the (system, quantity) pairs is already there. The A9 runbook says when the lead does that.
usage: python3 -I a9_rows.py --dir D --w1-dir R --trend T --static-root S --checks C --out OUT.csv
                             [--date YYYY-MM-DD] [--git-commit HASH] [--append results/summary.csv]
last line: A9_ROWS <n> rows -> <file>
"""
import argparse
import csv
import datetime
import glob
import hashlib
import json
import math
import os
import sys

HEADER = ["system", "quantity", "value", "unit", "level_of_theory", "source_file", "date", "git_commit", "note"]
ARCHIVE = "/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs"
S4 = "snlo-s4:/data/runs/conv/nb22/SA_ClO4/a8/runs"
REPO_D = "results/stage3/SA_ClO4/a8_ar1083"


def die(msg):
    print(f"STOP a9_rows: {msg}")
    sys.exit(2)


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def load(p):
    if not os.path.isfile(p):
        die(f"missing {p}")
    with open(p) as f:
        a = json.load(f)
    r = a["results"]
    r = r[0] if isinstance(r, list) else r
    return r


def pt(r, p):
    return r["chi2"]["static"] if p == "static" else r["chi2"]["at"][p]


def fin(x, what):
    if not isinstance(x, (int, float)) or not math.isfinite(x):
        die(f"{what}: {x!r} is not finite")
    return float(x)


def maxd(r, p):
    a = pt(r, p)
    return fin(a["max_abs_d_pm_V"], f"max|d| {p}"), a["max_abs_d_component"]


def dn(r, p):
    return fin(r["linear"]["at"][p]["delta_n"], f"Delta n {p}")


def red(r, p):
    return ", ".join(f"{c} {v[0]:.4f}" for c, v in sorted(pt(r, p)["d_pm_V"].items()) if abs(complex(*v)) > 0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--w1-dir", required=True)
    ap.add_argument("--trend", required=True)
    ap.add_argument("--static-root", required=True)
    ap.add_argument("--w1-static-root", default="")
    ap.add_argument("--checks", required=True)
    ap.add_argument("--out", default="")
    ap.add_argument("--date", default=datetime.date.today().isoformat())
    ap.add_argument("--git-commit", default="TBD")
    ap.add_argument("--append", default="")
    ap.add_argument("--work-copy", default="msi:/data/runs/validation/optic1083/reruns/analysis_SA_ClO4_a8w2")
    A = ap.parse_args()
    if bool(A.out) == bool(A.append):
        die("give exactly one of --out and --append")
    J = {"hse": os.path.join(A.w1_dir, "optic_hse_nbs2024_analysis.json"),
         "hse1012": os.path.join(A.w1_dir, "optic_hse_nbs1012_analysis.json"),
         "hse1518": os.path.join(A.dir, "optic_hse_nbs1518_analysis.json"),
         "pbe": os.path.join(A.dir, "optic_pbe_nbs2024_analysis.json"),
         "plus": os.path.join(A.dir, "optic_hse_plus300meV_nbs2024_analysis.json"),
         "minus": os.path.join(A.dir, "optic_hse_minus300meV_nbs2024_analysis.json")}
    R = {k: load(p) for k, p in J.items()}
    M = {k: md5(p) for k, p in J.items()}
    for k, nb in (("hse", 2024), ("hse1012", 1012), ("hse1518", 1518), ("pbe", 2024), ("plus", 2024), ("minus", 2024)):
        if R[k]["optic_parameters"]["nband_sum"] != nb:
            die(f"{J[k]}: nband_sum {R[k]['optic_parameters']['nband_sum']} != {nb}")
        if R[k]["system"]["name"] != "SA_ClO4" or R[k]["shg_normalisation"]["route"] != "(R+AR)/2":
            die(f"{J[k]}: not SA_ClO4 on the (R+AR)/2 route")
    sc = {k: R[k]["optic_parameters"]["scissor"] for k in R}
    if not (sc["hse"] == sc["hse1012"] == sc["hse1518"]) or sc["pbe"] != 0 or not sc["minus"] < sc["hse"] < sc["plus"]:
        die(f"scissors {sc}")
    with open(A.trend) as f:
        T = json.load(f)
    for nb, k in (("1012", "hse1012"), ("1518", "hse1518"), ("2024", "hse")):   # VERIFY 26 Nov: same files as the rows
        got = ((T.get("inputs") or {}).get(nb) or {}).get("md5")
        if got != M[k]:
            die(f"{A.trend}: its nbs{nb} input md5 {got} != {J[k]} md5 {M[k]} (trend made from other files)")
    with open(A.static_root) as f:
        SR = json.load(f)
    SR1 = {}
    if A.w1_static_root:
        with open(A.w1_static_root) as f:
            SR1 = json.load(f)
    chk = sorted(glob.glob(os.path.join(A.checks, "rerun_*.json")))
    bad = []
    for p in chk:
        with open(p) as f:
            if not json.load(f)["ok_consistency"]:
                bad.append(os.path.basename(p))
    if len(chk) != 32 or bad:
        die(f"check_rerun JSONs: {len(chk)} (need 32), consistency not OK in {bad}")
    if not all(v["ok"] for v in SR.values()) or len(SR) != 4:
        die(f"static_root: not PASS for all 4 wave-2 roots: {({k: v['ok'] for k, v in SR.items()})}")

    h = R["hse"]

    def lot(k, scissor_text=None):
        r = R[k]
        s0, op = r["system"], r["optic_parameters"]
        sct = scissor_text or f"NC HSE scissor {op['scissor']} Ha (results/stage2/SA_ClO4/scissor_nc.json)"
        return (f"ABINIT 10.8.3 optic (IPA, length gauge), do_antiresonant .FALSE., SHG = (R+AR)/2 (chi_scale "
                f"{r['shg_normalisation']['chi_scale']}); A8 on the D2-A2 EVKs (wfk_ddk on the A4 full-BZ WFK, nband "
                f"{s0['nband_optics']} in NSCF/DDK) and A4's nscf_fullbzo_GSR.nc; {sct}; nband_sum {op['nband_sum']} "
                f"({op['nband_sum'] / s0['nocc']:g} x nocc {s0['nocc']}); k {'x'.join(str(x) for x in s0['k_optics'])}; "
                f"ecut {s0['ecut_Ha']} Ha; broadening {op['broadening']} Ha; PBE+D3(BJ) vc-relaxed geometry; 8 "
                f"point-group-allowed components, one SHG (+ one linear) component per job, merged per root without "
                f"changing bytes (validation/optic1083/a8/scripts/merge_a8.py); calculation frame x||a, y||b, z = x "
                f"cross y ({r['symmetry']['spacegroup']}, point group {r['symmetry']['pointgroup']}); snlo-s4 "
                f"c2d-highmem-32, 1 rank per job, optic binary c038e3cd")

    def src(*keys):
        parts = "; ".join(f"{REPO_D}/{os.path.basename(J[k])} (md5 {M[k][:8]})" for k in keys)
        w = "MD5SUMS.w1" if all(k in ("hse", "hse1012") for k in keys) else "MD5SUMS.w1 + MD5SUMS.w2"
        return f"{parts} ({S4}; archive {ARCHIVE}, {w}; analysis {A.work_copy})"

    unc = {p: (maxd(h, p)[0] - maxd(R["hse1012"], p)[0]) / maxd(h, p)[0] for p in ("static", "1550", "1064")}
    trow = {x["quantity"]: x for x in T["rows"]}
    trig = "INSIDE" if T["trigger"]["inside"] else "OUTSIDE"
    rows = []

    def add(q, v, unit, keys, note, lot_text=None):
        rows.append(["SA_ClO4", q, v, unit, lot_text or lot(keys[0]), src(*keys), A.date, A.git_commit, note])

    sr = SR1.get("optic_hse_nbs2024")
    srt = (f"plan section 3 static whole root (hse nbs2024) {100 * sr['worst_omega0']:.4f} % at omega 0 PASS; "
           if sr else "plan section 3 static whole root (hse nbs2024): W1_RESULT.md; ")
    for p, lab in (("1064", "1064nm"), ("1550", "1550nm"), ("static", "lowest_omega")):
        v, c = maxd(h, p)
        vm, cm = maxd(R["minus"], p)
        vp, cp = maxd(R["plus"], p)
        vb, cb = maxd(R["pbe"], p)
        t = trow[f"max|d| {p}"]
        add(f"max_abs_d_{lab}_a8_ar1083", f"{v:.4f}", "pm/V", ("hse", "hse1012"),
            f"NOT BAND-CONVERGED (option A, Anantha 25 Nov 2026; validation/optic1083/a8/DECISION_SHG_REPORTING.md): "
            f"source = the 2,024-band run; band uncertainty {100 * unc[p]:.2f} % = 1012 -> 2024 change of max|d| at "
            f"{'the lowest omega 0.008163 eV' if p == 'static' else p + ' nm'} relative to 2024 (quoted as ~19 % in "
            f"text); max|d| component {c} (modulus of complex d); band trend (hse nbs1012 / 1518 / 2024) "
            f"{t['v1012']:.4f} / {t['v1518']:.4f} / {t['v2024']:.4f}: 1518 {'inside' if t['inside'] else 'OUTSIDE'} the "
            f"1012-2024 range (trend_1518.py trigger {trig}); scissor -/+0.3 eV (NC {sc['minus']}/{sc['plus']} Ha, "
            f"nbs2024): {vm:.4f} ({cm}) / {vp:.4f} ({cp}); PBE no scissor nbs2024 {vb:.4f} ({cb}); Re d (pm/V, "
            f"calculation frame): {red(h, p)}; {srt}forbidden components not computed (fixed to 0 by point group 2)")
    for p, lab in (("1064", "1064nm"), ("532", "532nm"), ("lowest_omega", "static_IPA")):
        v = dn(h, p)
        n = sorted(h["linear"]["at"][p]["n_principal"])
        t = trow[f"Delta n {p}"]
        add(f"Delta_n_{lab}_a8_ar1083", f"{v:.5f}", "-", ("hse", "hse1012"),
            f"A8 hse nbs2024 (linear optics converged over bands: reported normally, DECISION_SHG_REPORTING.md); "
            f"{'at the lowest optic energy 0.00816 eV; IPA eps_inf without local fields; ' if p == 'lowest_omega' else ''}"
            f"principal n {' '.join(f'{x:.5f}' for x in n)} (IPA, no local fields; principal axes from the full eps "
            f"incl. xz); band trend 1012 / 1518 / 2024 {t['v1012']:.5f} / {t['v1518']:.5f} / {t['v2024']:.5f}; scissor "
            f"-/+0.3 eV {dn(R['minus'], p):.5f} / {dn(R['plus'], p):.5f}; PBE no scissor {dn(R['pbe'], p):.5f}")
    kl = [k for k in h["chi2"]["kleinman_lowest_omega"] if k.get("status") == "ok"]
    w = max(kl, key=lambda k: k["spread"])
    add("Kleinman_spread_lowest_omega_a8_ar1083", f"{100 * w['spread']:.1f}", "%", ("hse",),
        f"largest spread of the Kleinman sets at the lowest optic energy 0.008163 eV (an uncertainty under plan 7.2 (a), "
        f"not a criterion), hse nbs2024 (NOT BAND-CONVERGED SHG, option A): "
        + "; ".join(f"{k['set']} ({k['voigt']}) Re chi {', '.join(f'{x:.4f}' for x in k['re_chi_pm_V'])} pm/V, spread "
                    f"{100 * k['spread']:.1f} %" for k in kl))
    v0, c0 = maxd(h, "1064")
    rel = {k: (maxd(R[k], "1064")[0] - v0) / v0 for k in ("minus", "plus")}
    pts = "; ".join(f"{lab} {maxd(R['minus'], p)[0]:.4f} / {maxd(h, p)[0]:.4f} / {maxd(R['plus'], p)[0]:.4f} "
                    f"({100 * (maxd(R['minus'], p)[0] / maxd(h, p)[0] - 1):+.1f}/{100 * (maxd(R['plus'], p)[0] / maxd(h, p)[0] - 1):+.1f} %)"
                    for p, lab in (("1550", "1550 nm"), ("static", "lowest omega 0.008163 eV")))
    add("max_abs_d_1064nm_scissor_sensitivity_a8_ar1083", f"{100 * rel['minus']:+.1f}/{100 * rel['plus']:+.1f}", "%",
        ("minus", "hse", "plus"),
        f"scissor NC HSE -/+0.3 eV ({sc['minus']}/{sc['plus']} Ha; NC {sc['hse']} Ha), nband_sum 2024 (NOT "
        f"BAND-CONVERGED SHG, option A); max|d| at 1064 nm {maxd(R['minus'], '1064')[0]:.4f} ({maxd(R['minus'], '1064')[1]})"
        f" / {v0:.4f} ({c0}) / {maxd(R['plus'], '1064')[0]:.4f} ({maxd(R['plus'], '1064')[1]}) pm/V at -0.3 / 0 / +0.3 "
        f"eV; {pts}; Delta n(1064) {dn(R['minus'], '1064'):.5f} / {dn(h, '1064'):.5f} / {dn(R['plus'], '1064'):.5f}; "
        f"Delta n(532) {dn(R['minus'], '532'):.5f} / {dn(h, '532'):.5f} / {dn(R['plus'], '532'):.5f}; plan section 3 "
        f"static whole root at omega 0: {100 * SR['optic_hse_minus300meV_nbs2024']['worst_omega0']:.4f} / "
        f"{100 * SR['optic_hse_plus300meV_nbs2024']['worst_omega0']:.4f} % PASS (R vs archive and linopt N/A: no "
        f"10.0.3 baseline at these scissors and nband_sum)",
        lot("hse", f"scissor NC HSE -/+0.3 eV ({sc['minus']}/{sc['plus']} Ha; NC {sc['hse']} Ha, "
                   f"results/stage2/SA_ClO4/scissor_nc.json); value = (-0.3 eV - 0)/0 / (+0.3 eV - 0)/0 of max|d|"))
    v, c = maxd(R["hse1518"], "1064")
    out = [x for x in T["trigger"]["outside"]]
    add("max_abs_d_1064nm_nbs1518_a8_ar1083", f"{v:.4f}", "pm/V", ("hse1518", "hse1012", "hse"),
        f"band-trend point (DECISION_SHG_REPORTING.md: reported as the trend at 1012 / 1518 / 2024; it does not change "
        f"the stated band uncertainty); max|d| component {c}; trend_1518.py: max|d| 1012 / 1518 / 2024 at 1064 nm "
        f"{trow['max|d| 1064']['v1012']:.4f} / {v:.4f} / {trow['max|d| 1064']['v2024']:.4f}, 1550 nm "
        f"{trow['max|d| 1550']['v1012']:.4f} / {trow['max|d| 1550']['v1518']:.4f} / {trow['max|d| 1550']['v2024']:.4f}"
        f", static {trow['max|d| static']['v1012']:.4f} / {trow['max|d| static']['v1518']:.4f} / "
        f"{trow['max|d| static']['v2024']:.4f}; trigger {trig}"
        + (f" (outside at: {', '.join(out)}; Anantha told before the go/no-go table)" if out else "")
        + f"; all {T['all_quantities']['n']} quantities: {T['all_quantities']['n_outside']} outside"
        + f"; Delta n(1064) {dn(R['hse1518'], '1064'):.5f}; plan section 3 static whole root at omega 0 "
          f"{100 * SR['optic_hse_nbs1518']['worst_omega0']:.4f} % PASS")
    if A.append:
        if A.git_commit == "TBD":
            die("--append needs --git-commit")
        with open(A.append, newline="") as f:
            old = list(csv.reader(f))
        if old[0] != HEADER:
            die(f"{A.append}: header {old[0]} != {HEADER}")
        have = {(r[0], r[1]) for r in old[1:] if len(r) > 1}
        dup = [r[1] for r in rows if (r[0], r[1]) in have]
        if dup:
            die(f"already in {A.append}: {dup}")
        with open(A.append, "rb") as f:
            f.seek(-1, os.SEEK_END)
            if f.read(1) != b"\n":
                die(f"{A.append} does not end with a newline")
        target, mode = A.append, "a"
    else:
        target, mode = A.out, "w"
    with open(target, mode, newline="") as f:
        wr = csv.writer(f, lineterminator="\r\n")
        if mode == "w":
            wr.writerow(HEADER)
        wr.writerows(rows)
    for r in rows:
        print(f"{r[1]} = {r[2]} {r[3]}")
    print(f"A9_ROWS {len(rows)} rows -> {target}{' (appended)' if mode == 'a' else ' (candidate; not appended)'}")


if __name__ == "__main__":
    main()
