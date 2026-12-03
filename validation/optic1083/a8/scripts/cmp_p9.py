#!/usr/bin/env python3
"""G1.5 (i-b) continuity check for SA_ClO4 A8 (reports/plan_a_2026-11-17/G1_DRAFT.md, "G1.5 Acceptance tests"):
new-EVK hse 1012 (A8 wave 1, D2-A2 EVKs, merged root optic_hse_nbs1012) against P9 (the same 10.8.3 `.FALSE.` optic
on the archived r1 DFPT EVKs, root optic_hse, nband_sum 1012, NC scissor 0.0440294 Ha). Only the EVKs differ.

Limits (T2's, fixed in G1_DRAFT before any result):
- linear files (linopt): 1e-6 of each file's maximum;
- SHG files (ChiTotRe/ChiTotIm, the files P9 kept): 1e-5 of each file's maximum;
- n (principal) and Δn: 1e-5 (absolute);
- d: 1e-4 relative (|Δd| complex, over the allowed components, divided by P9's max|d| at that point).
  Powder is not in the optic_analysis.py JSON; it follows from d.
Verdict: PASS within the limits; REPORT if the worst ratio to its limit is above 1 but every number is <= 1e-3
(report to Anantha before any 2024-band number is used); FAIL above 1e-3.

File comparison uses check_rerun.py's file_cmp() unchanged (max |diff| per value column / max |column| of P9's file).

usage: python3 -I cmp_p9.py --a8-dir D --a8-root optic_hse_nbs1012 --a8-json J --p9-dir P --p9-root optic_hse
                            --p9-json PJ --json OUT
"""
import argparse
import glob
import json
import os
import re
import sys

sys.path.insert(0, os.environ.get("CHECK_RERUN_DIR", os.path.dirname(os.path.abspath(__file__))))
from check_rerun import file_cmp  # noqa: E402  (validation/optic1083/reruns/check_rerun.py, md5 317c0a9b)


def res(p):
    a = json.load(open(p))["results"]
    return a[0] if isinstance(a, list) else a


def main():
    ap = argparse.ArgumentParser()
    for k in ("--a8-dir", "--a8-root", "--a8-json", "--p9-dir", "--p9-root", "--p9-json", "--json"):
        ap.add_argument(k, required=True)
    A = ap.parse_args()
    out = dict(check="G1.5 (i-b) A8 hse 1012 vs P9", a8=A.a8_dir + "/" + A.a8_root, p9=A.p9_dir + "/" + A.p9_root)

    # ---- files
    files = []
    # only the root's own files: P9's folder also holds the nbs253/506/759 roots (optic_hse_nbs<N>_...)
    own = re.compile(rf"{re.escape(A.p9_root)}_\d{{4}}_\d{{4}}(_\d{{4}})?-(ChiTot(Re|Im)|linopt)\.out")
    p9_files = sorted(f for f in glob.glob(os.path.join(A.p9_dir, A.p9_root + "_*.out"))
                      if own.fullmatch(os.path.basename(f)))
    if len(p9_files) != 22:   # 8 SHG components x Re/Im + 6 linear
        sys.exit(f"STOP: {len(p9_files)} P9 files for root {A.p9_root}, expected 22")
    for pf in p9_files:
        suffix = os.path.basename(pf)[len(A.p9_root):]
        af = os.path.join(A.a8_dir, A.a8_root + suffix)
        kind = "linear" if suffix.endswith("-linopt.out") else "shg"
        lim = 1e-6 if kind == "linear" else 1e-5
        if not os.path.exists(af):
            files.append(dict(file=suffix, kind=kind, limit=lim, ok=False, note="missing in A8"))
            continue
        c = file_cmp(af, pf)
        files.append(dict(file=suffix, kind=kind, limit=lim, rows=c.get("rows"),
                          identical_value_rows=c.get("identical_value_rows"),
                          max_rel_to_file_max=c.get("max_rel_to_file_max"), energy_max_abs_eV=c.get("energy_max_abs_eV"),
                          note=c.get("note")))
    out["files"] = files
    out["n_files"] = dict(linear=sum(f["kind"] == "linear" for f in files), shg=sum(f["kind"] == "shg" for f in files))

    # ---- analysis numbers
    a, p = res(A.a8_json), res(A.p9_json)
    if a["optic_parameters"] != p["optic_parameters"]:
        out["optic_parameters_note"] = dict(a8=a["optic_parameters"], p9=p["optic_parameters"])
    nums = []
    for pt, pa in p["chi2"]["at"].items():
        aa = a["chi2"]["at"][pt]
        mx = pa["max_abs_d_pm_V"]
        dd = max(abs(complex(*aa["d_pm_V"][k]) - complex(*v)) for k, v in pa["d_pm_V"].items())
        nums.append(dict(q=f"d at {pt}", value=dd / mx, limit=1e-4, kind="relative to max|d|",
                         a8_max_abs_d=aa["max_abs_d_pm_V"], p9_max_abs_d=mx))
    st_a, st_p = a["chi2"]["static"], p["chi2"]["static"]
    dd = max(abs(complex(*st_a["d_pm_V"][k]) - complex(*v)) for k, v in st_p["d_pm_V"].items())
    nums.append(dict(q="d at static (lowest omega)", value=dd / st_p["max_abs_d_pm_V"], limit=1e-4,
                     kind="relative to max|d|", a8_max_abs_d=st_a["max_abs_d_pm_V"], p9_max_abs_d=st_p["max_abs_d_pm_V"]))
    for pt, pl in p["linear"]["at"].items():
        al = a["linear"]["at"][pt]
        nums.append(dict(q=f"n_principal at {pt}", value=max(abs(x - y) for x, y in zip(al["n_principal"], pl["n_principal"])),
                         limit=1e-5, kind="absolute"))
        nums.append(dict(q=f"delta_n at {pt}", value=abs(al["delta_n"] - pl["delta_n"]), limit=1e-5, kind="absolute",
                         a8=al["delta_n"], p9=pl["delta_n"]))
    out["numbers"] = nums

    vals = [(f["max_rel_to_file_max"], f["limit"], "file " + f["file"]) for f in files if f.get("max_rel_to_file_max") is not None]
    vals += [(n["value"], n["limit"], n["q"]) for n in nums]
    worst_ratio = max(vals, key=lambda v: v[0] / v[1])
    worst_abs = max(v[0] for v in vals)
    missing = [f["file"] for f in files if f.get("max_rel_to_file_max") is None]
    if missing:
        verdict = "FAIL (files missing or unreadable: " + ", ".join(missing) + ")"
    elif all(v[0] <= v[1] for v in vals):
        verdict = "PASS"
    elif worst_abs <= 1e-3:
        verdict = "REPORT (above T2's limits, <= 1e-3): tell Anantha before any 2024-band number is used"
    else:
        verdict = "FAIL (above 1e-3)"
    out["worst_vs_limit"] = dict(value=worst_ratio[0], limit=worst_ratio[1], what=worst_ratio[2])
    out["worst_abs"] = worst_abs
    out["verdict"] = verdict
    json.dump(out, open(A.json, "w"), indent=1)
    print(f"G1.5 (i-b) A8 {A.a8_root} vs P9 {A.p9_root}: {len(files)} files "
          f"({out['n_files']['linear']} linear, {out['n_files']['shg']} SHG), {len(nums)} numbers")
    for f in files:
        print(f"  file {f['file']:<36} {f['kind']:<6} {f.get('max_rel_to_file_max', float('nan')):.2e} "
              f"(limit {f['limit']:.0e}) identical value rows {f.get('identical_value_rows')}/{f.get('rows')}")
    for n in nums:
        print(f"  {n['q']:<34} {n['value']:.2e} ({n['kind']}; limit {n['limit']:.0e})")
    print(f"  worst vs its limit: {worst_ratio[2]} {worst_ratio[0]:.2e} (limit {worst_ratio[1]:.0e})")
    print(f"VERDICT {verdict}")


if __name__ == "__main__":
    main()
