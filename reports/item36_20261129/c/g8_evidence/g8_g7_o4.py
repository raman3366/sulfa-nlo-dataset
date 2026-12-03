#!/usr/bin/env python3
"""g8_g7_o4.py -- item 3.6 G8 evidence: G7-type checks (DESIGN.md §7 G7) for O4 (optic_hse_nbs693, piserver ARM64
10.8.3 optic f311c739, 1 rank). Same items and limits as reports/item36_20261129/c/g7_extra.py (imported unchanged for
FORBIDDEN_D, LIN_ALLOWED, LIM_LIN, namelist_ints and optic_analysis.read_linopt); only the rc item differs: O4 is not
an s8 sulfa-queue job, so instead of status.json it reads the launcher's DONE file ("rc 0 ...") next to the run_meta.
  rc            <stem>.run_meta.txt (validated run_one.sh) 'end ... rc 0' + 'status: Calculation completed'; DONE 'rc 0'
  plan §3       check_rerun.py JSON: static |(R+AR) - 2R| at omega = 0 <= 0.4 % of max|2R|; consistency OK
  forbidden     nonlin_comp = the 10 allowed (no3_allowed.json); analysis JSON point group m, forbidden computed 0,
                missing none, the 8 forbidden d_il exactly 0 at 1064 nm, 1550 nm, lowest omega; eps_xy, eps_yz <= 1e-6
  no NaN        tools/optic_nan_check.py --require-nc PASS (0 unchecked, 0 bad) and the analysis nan_gate PASS
Frame: calculation frame x || a, y || b, z = x cross y (Cc, point group m, mirror normal to y).
usage (repo mirror root as cwd): python -I -B g8_g7_o4.py --dir D --stem S --run-meta F --done F --check-rerun J
       --nan J --allowed validation/optic1083/s18/no3_allowed.json --out-json J --out-txt T
"""
import argparse
import importlib.util
import json
import os
import re

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("g7_extra", os.path.join(os.path.dirname(HERE), "g7_extra.py"))
g7 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(g7)


def main():
    ap = argparse.ArgumentParser()
    for a in ("--dir", "--stem", "--run-meta", "--done", "--check-rerun", "--nan", "--allowed", "--out-json", "--out-txt"):
        ap.add_argument(a, required=True)
    A = ap.parse_args()
    allowed = [int(x) for x in json.load(open(A.allowed))["allowed"]]
    stem = A.stem
    r = dict(stem=stem, frame="calculation frame x || a, y || b, z = x cross y (Cc, point group m, mirror normal to y)")
    meta, done = open(A.run_meta).read(), open(A.done).read().strip()
    r["rc"] = dict(run_meta_end=re.search(r"^end .*$", meta, re.M).group(0),
                   run_meta_completed="status: Calculation completed" in meta, done=done)
    r["rc"]["ok"] = bool(re.search(r"^end \S+ rc 0$", meta, re.M) and r["rc"]["run_meta_completed"] and
                         done.startswith("rc 0 "))
    cr = json.load(open(A.check_rerun))
    s0 = cr["static_RAR_minus_2R"]
    r["plan3"] = dict(omega0_worst=s0["omega0_worst"], omega0_worst_component=s0["omega0_worst_component"],
                      E1_worst=s0["worst"], E1_worst_component=s0["worst_component"], limit=s0["limit"],
                      ok_plan_checks=cr["ok_plan_checks"], ok_consistency=cr["ok_consistency"],
                      chitot_text_vs_nc_full_worst=cr["chitot_text_vs_nc_full"]["worst"], input_log=cr["input_log"],
                      archive_checks="N/A (no 10.0.3 run at this geometry/bands)")
    r["plan3"]["ok"] = bool(cr["ok_plan_checks"] and cr["ok_consistency"] and s0["omega0_worst"] <= 0.004)
    inp = open(os.path.join(A.dir, f"{stem}.in")).read()
    nl, ll = g7.namelist_ints(inp, "nonlin_comp"), g7.namelist_ints(inp, "lin_comp")
    an = json.load(open(os.path.join(A.dir, f"{stem}_analysis.json")))["results"][0]
    c2 = an["chi2"]
    pts = {"1064": c2["at"]["1064"], "1550": c2["at"]["1550"], "static": c2["static"]}
    fz = {p: max(abs(complex(*b["d_pm_V"][k])) for k in g7.FORBIDDEN_D) for p, b in pts.items()}
    sym = {p: dict(forbidden_computed_max_rel=b["symmetry"]["forbidden_computed_max_rel"], missing=b["symmetry"]["missing"],
                   n_allowed=b["symmetry"]["n_allowed"]) for p, b in pts.items()}
    r["forbidden_shg"] = dict(nonlin_comp=nl, equals_allowed=nl == allowed, pointgroup=an["symmetry"]["pointgroup"],
                              spacegroup=an["symmetry"]["spacegroup"], structure=an["symmetry"]["structure"],
                              symmetry_per_point=sym, max_abs_forbidden_d=fz)
    r["forbidden_shg"]["ok"] = bool(nl == allowed and an["symmetry"]["pointgroup"] == "m" and
                                    all(v["forbidden_computed_max_rel"] == 0 and not v["missing"] and v["n_allowed"] == 10
                                        for v in sym.values()) and all(v == 0 for v in fz.values()))
    lin = {}
    for c in g7.LIN_ALLOWED:
        i, j = divmod(c, 10)
        lin[c] = g7.oa.read_linopt(os.path.join(A.dir, f"{stem}_{i:04d}_{j:04d}-linopt.out"))
    big = max(float(np.abs(lin[c]["re"]).max()) for c in (11, 22, 33))
    fl = {str(c): dict(max_abs_re=float(np.abs(lin[c]["re"]).max()), max_abs_im=float(np.abs(lin[c]["im"]).max()))
          for c in (12, 23)}
    worst = max(max(v["max_abs_re"], v["max_abs_im"]) for v in fl.values()) / big
    r["forbidden_linear"] = dict(lin_comp=ll, max_abs_re_eps_diag=big, components=fl, worst_rel=worst, limit=g7.LIM_LIN,
                                 ok=bool(ll == g7.LIN_ALLOWED and worst <= g7.LIM_LIN))
    nj = json.load(open(A.nan))
    r["nan"] = dict(tool_md5=nj["tool_md5"], status=nj["status"], n_checked=nj["n_checked"], n_text=nj.get("n_text"),
                    n_nc=nj.get("n_nc"), n_unchecked=nj["n_unchecked"], n_bad=nj["n_bad"],
                    analysis_nan_gate=an["nan_gate"]["status"], analysis_nan_gate_n=an["nan_gate"]["n_checked"])
    r["nan"]["ok"] = bool(nj["status"] == "PASS" and nj["n_unchecked"] == 0 and nj["n_bad"] == 0 and
                          an["nan_gate"]["status"] == "PASS")
    r["G7_type"] = "PASS" if all(r[k]["ok"] for k in ("rc", "plan3", "forbidden_shg", "forbidden_linear", "nan")) else "FAIL"
    L = [f"G7-type checks O4 {stem} ({A.dir}; frame {r['frame']}): {r['G7_type']}",
         f"  rc: {r['rc']['run_meta_end']}; Calculation completed {r['rc']['run_meta_completed']}; DONE '{done}': "
         f"{'ok' if r['rc']['ok'] else 'NOT OK'}",
         f"  plan §3 (check_rerun.py): static |(R+AR)-2R| at omega = 0 worst {100 * s0['omega0_worst']:.4f} % "
         f"({s0['omega0_worst_component']}) of max|2R| (limit 0.4 %); at E1 {100 * s0['worst']:.3f} %; ChiTot text vs "
         f"OPTIC.nc {cr['chitot_text_vs_nc_full']['worst']:.1e}; consistency {'OK' if cr['ok_consistency'] else 'NOT OK'}: "
         f"{'ok' if r['plan3']['ok'] else 'NOT OK'}",
         f"  forbidden SHG: nonlin_comp = allowed {nl == allowed}; point group {an['symmetry']['pointgroup']}; forbidden "
         f"computed max {max(v['forbidden_computed_max_rel'] for v in sym.values()):.1e}; |forbidden d| max " +
         ", ".join(f"{p} {v:.1e}" for p, v in fz.items()) + f": {'ok' if r['forbidden_shg']['ok'] else 'NOT OK'}",
         f"  forbidden linear (eps_xy, eps_yz / max|Re eps_ii| {big:.4f}): worst {worst:.1e} (limit {g7.LIM_LIN:g}): "
         f"{'ok' if r['forbidden_linear']['ok'] else 'NOT OK'}",
         f"  NaN: optic_nan_check {nj['status']} {nj['n_checked']} files (unchecked {nj['n_unchecked']}, bad "
         f"{nj['n_bad']}); analysis nan_gate {an['nan_gate']['status']}: {'ok' if r['nan']['ok'] else 'NOT OK'}"]
    json.dump(r, open(A.out_json, "w"), indent=1)
    open(A.out_txt, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
