#!/usr/bin/env python3
"""g7_extra.py -- item 3.6 gate G7 (reports/item36_20261129/DESIGN.md §7) per optic run O1-O3: collects the
check_rerun.py (317c0a9b) and tools/optic_nan_check.py results and adds the items those two do not print.

Per run (all must hold for G7 PASS):
  rc            run_meta_<stem>.txt 'end ... rc 0' and 'status: Calculation completed'; s8 sulfa-queue status.json
                state 'done', last_rc 0 (copied from the Pi archive, md5 checked).
  plan §3       check_rerun.py JSON: static |(R+AR) - 2R| at omega = 0 <= 0.4 % of max|2R| (ok_plan_checks; the
                10.0.3 'R vs archive' and 'linopt vs archive' items are N/A, as for production S1-8: no 10.0.3 run
                exists at these bands/geometry); consistency (input/log/OPTIC.nc, ChiTot text = OPTIC.nc shg_chi2full
                within 1e-6 of each file's maximum).
  forbidden     point group m (Cc, mirror normal to y, calculation frame x || a, y || b, z = x cross y):
                (a) the input's nonlin_comp equals the 10 allowed components of validation/optic1083/s18/no3_allowed.json
                    (= ABINIT symrel), so no forbidden SHG component was computed; the analysis JSON (optic_analysis.py,
                    symmetry from the optB88 gs.abi) reports point group m, 'forbidden components computed: max 0',
                    'missing: none', and the 8 forbidden d_il (d14 d16 d21 d22 d23 d25 d34 d36) are exactly 0 at
                    1064 nm, 1550 nm and the lowest omega;
                (b) linear: eps_xy and eps_yz (lin_comp 12 and 23, forbidden by the mirror) are computed; their
                    largest |Re| and |Im| over the whole omega grid, relative to the largest |Re eps_ii|, must be 0
                    (reported; limit 1e-6).
  no NaN        tools/optic_nan_check.py --require-nc on every optic output of the run (text + OPTIC.nc): PASS; and
                the analysis JSON's own nan_gate status PASS.
The EVK/GSR md5 item of G7 is checked on the Pi (md5sum -c of the pulled files against MD5SUMS.pull, which the pull
compared with the md5 list computed on s8); it is recorded in c1_g7/evk_gsr_md5_check.txt, not here.

usage (repo mirror root as cwd, venv with numpy + h5py):
  python -I reports/item36_20261129/c/g7_extra.py --dir results/stage3/SA_NO3/optb88_ar1083 \
     --runs O1:optic_hse:I36-SA_NO3optb88-optic_hse O2:... O3:... --check-dir DIR --queue-dir DIR \
     --allowed validation/optic1083/s18/no3_allowed.json --out-json J --out-txt T
"""
import argparse
import importlib.util
import json
import os
import re

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
_spec = importlib.util.spec_from_file_location("optic_analysis", os.path.join(REPO, "scripts", "optic_analysis.py"))
oa = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(oa)
FORBIDDEN_D = ["d14", "d16", "d21", "d22", "d23", "d25", "d34", "d36"]
LIN_ALLOWED = [11, 22, 33, 23, 13, 12]
LIM_LIN = 1e-6


def namelist_ints(txt, key):
    m = re.search(rf"^\s*{key}\s*=\s*([\d,\s]+)", txt, re.M)
    return [int(x) for x in m.group(1).replace(",", " ").split()] if m else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--runs", nargs="+", required=True, help="LABEL:STEM:QUEUE_JOB")
    ap.add_argument("--check-dir", required=True)
    ap.add_argument("--queue-dir", required=True)
    ap.add_argument("--allowed", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--out-txt", required=True)
    A = ap.parse_args()
    allowed = [int(x) for x in json.load(open(A.allowed))["allowed"]]
    out = dict(script="reports/item36_20261129/c/g7_extra.py", dir=A.dir, allowed_nonlin=allowed,
               frame="calculation frame x || a, y || b, z = x cross y (Cc, point group m, mirror normal to y)", runs={})
    L = [f"G7 per-run checks (item 3.6 O1-O3), {A.dir}; frame: {out['frame']}"]
    for spec in A.runs:
        lab, stem, job = spec.split(":")
        r = dict(stem=stem, job=job)
        # rc
        meta = open(os.path.join(A.dir, f"run_meta_{stem}.txt")).read()
        st = json.load(open(os.path.join(A.queue_dir, job, "status.json")))
        r["rc"] = dict(run_meta_end=re.search(r"^end .*$", meta, re.M).group(0),
                       run_meta_completed="status: Calculation completed" in meta,
                       queue_state=st["state"], queue_last_rc=st["last_rc"], queue_elapsed_s=st["elapsed_s"])
        r["rc"]["ok"] = bool(re.search(r"^end \S+ rc 0$", meta, re.M) and r["rc"]["run_meta_completed"] and
                             st["state"] == "done" and st["last_rc"] == 0)
        # check_rerun.py
        cr = json.load(open(os.path.join(A.check_dir, f"check_rerun_{lab}.json")))
        s0 = cr["static_RAR_minus_2R"]
        r["plan3"] = dict(omega0_worst=s0["omega0_worst"], omega0_worst_component=s0["omega0_worst_component"],
                          E1_worst=s0["worst"], E1_worst_component=s0["worst_component"], limit=s0["limit"],
                          ok_plan_checks=cr["ok_plan_checks"], ok_consistency=cr["ok_consistency"],
                          chitot_text_vs_nc_full_worst=cr["chitot_text_vs_nc_full"]["worst"],
                          input_log=cr["input_log"], archive_checks="N/A (no 10.0.3 run at this geometry/bands)")
        r["plan3"]["ok"] = bool(cr["ok_plan_checks"] and cr["ok_consistency"] and s0["omega0_worst"] <= 0.004)
        # forbidden (a) SHG
        inp = open(os.path.join(A.dir, f"{stem}.in")).read()
        nl, ll = namelist_ints(inp, "nonlin_comp"), namelist_ints(inp, "lin_comp")
        an = json.load(open(os.path.join(A.dir, f"{stem}_analysis.json")))["results"][0]   # optic_analysis.py output
        c2 = an["chi2"]
        pts = {"1064": c2["at"]["1064"], "1550": c2["at"]["1550"], "static": c2["static"]}
        fz = {p: max(abs(complex(*b["d_pm_V"][k])) for k in FORBIDDEN_D) for p, b in pts.items()}
        sym = {p: dict(forbidden_computed_max_rel=b["symmetry"]["forbidden_computed_max_rel"],
                       missing=b["symmetry"]["missing"], n_allowed=b["symmetry"]["n_allowed"]) for p, b in pts.items()}
        r["forbidden_shg"] = dict(nonlin_comp=nl, equals_allowed=nl == allowed, pointgroup=an["symmetry"]["pointgroup"],
                                  spacegroup=an["symmetry"]["spacegroup"], structure=an["symmetry"]["structure"],
                                  symmetry_per_point=sym, max_abs_forbidden_d=fz)
        r["forbidden_shg"]["ok"] = bool(nl == allowed and an["symmetry"]["pointgroup"] == "m" and
                                        all(v["forbidden_computed_max_rel"] == 0 and not v["missing"] and v["n_allowed"] == 10
                                            for v in sym.values()) and all(v == 0 for v in fz.values()))
        # forbidden (b) linear
        lin = {}
        for c in LIN_ALLOWED:
            i, j = divmod(c, 10)
            lin[c] = oa.read_linopt(os.path.join(A.dir, f"{stem}_{i:04d}_{j:04d}-linopt.out"))
        big = max(float(np.abs(lin[c]["re"]).max()) for c in (11, 22, 33))
        fl = {str(c): dict(max_abs_re=float(np.abs(lin[c]["re"]).max()), max_abs_im=float(np.abs(lin[c]["im"]).max()))
              for c in (12, 23)}
        worst = max(max(v["max_abs_re"], v["max_abs_im"]) for v in fl.values()) / big
        allowed13 = float(np.abs(lin[13]["re"]).max()) / big
        r["forbidden_linear"] = dict(lin_comp=ll, max_abs_re_eps_diag=big, components=fl, worst_rel=worst,
                                     allowed_eps_xz_rel_for_scale=allowed13, limit=LIM_LIN,
                                     ok=bool(ll == LIN_ALLOWED and worst <= LIM_LIN))
        # NaN
        nj = json.load(open(os.path.join(A.check_dir, f"nan_{lab}.json")))
        r["nan"] = dict(tool_md5=nj["tool_md5"], status=nj["status"], n_checked=nj["n_checked"], n_text=nj.get("n_text"),
                        n_nc=nj.get("n_nc"), n_unchecked=nj["n_unchecked"], n_bad=nj["n_bad"],
                        analysis_nan_gate=an["nan_gate"]["status"], analysis_nan_gate_n=an["nan_gate"]["n_checked"])
        r["nan"]["ok"] = bool(nj["status"] == "PASS" and nj["n_unchecked"] == 0 and nj["n_bad"] == 0 and
                              an["nan_gate"]["status"] == "PASS")
        r["G7"] = "PASS" if all(r[k]["ok"] for k in ("rc", "plan3", "forbidden_shg", "forbidden_linear", "nan")) else "FAIL"
        out["runs"][lab] = r
        L += [f"{lab} {stem}: G7 {r['G7']}",
              f"  rc: {r['rc']['run_meta_end']}; Calculation completed {r['rc']['run_meta_completed']}; queue "
              f"{st['state']} last_rc {st['last_rc']} ({st['elapsed_s']} s): {'ok' if r['rc']['ok'] else 'NOT OK'}",
              f"  plan §3 (check_rerun.py): static |(R+AR)-2R| at omega = 0 worst {100 * s0['omega0_worst']:.4f} % "
              f"({s0['omega0_worst_component']}) of max|2R| (limit 0.4 %); at E1 {100 * s0['worst']:.3f} % "
              f"({s0['worst_component']}); ChiTot text vs OPTIC.nc {cr['chitot_text_vs_nc_full']['worst']:.1e}; "
              f"consistency {'OK' if cr['ok_consistency'] else 'NOT OK'}: {'ok' if r['plan3']['ok'] else 'NOT OK'}",
              f"  forbidden SHG: nonlin_comp = allowed set {nl == allowed}; point group {an['symmetry']['pointgroup']} "
              f"({an['symmetry']['spacegroup']}) from {an['symmetry']['structure']}; forbidden computed max "
              f"{max(v['forbidden_computed_max_rel'] for v in sym.values()):.1e}; missing none "
              f"{all(not v['missing'] for v in sym.values())}; |forbidden d| max " +
              ", ".join(f"{p} {v:.1e}" for p, v in fz.items()) + f": {'ok' if r['forbidden_shg']['ok'] else 'NOT OK'}",
              f"  forbidden linear (eps_xy, eps_yz over the grid / max|Re eps_ii| {big:.4f}): " +
              ", ".join(f"{c} Re {v['max_abs_re']:.1e} Im {v['max_abs_im']:.1e}" for c, v in fl.items()) +
              f"; worst {worst:.1e} (limit {LIM_LIN:g}; allowed eps_xz {allowed13:.3f} for scale): "
              f"{'ok' if r['forbidden_linear']['ok'] else 'NOT OK'}",
              f"  NaN: optic_nan_check {nj['status']} {nj['n_checked']} files (text {nj.get('n_text')}, OPTIC.nc "
              f"{nj.get('n_nc')}, unchecked {nj['n_unchecked']}); analysis nan_gate {an['nan_gate']['status']}: "
              f"{'ok' if r['nan']['ok'] else 'NOT OK'}"]
    out["G7_all"] = "PASS" if all(v["G7"] == "PASS" for v in out["runs"].values()) else "FAIL"
    L.append(f"G7 (O1-O3): {out['G7_all']}")
    json.dump(out, open(A.out_json, "w"), indent=1)
    open(A.out_txt, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
