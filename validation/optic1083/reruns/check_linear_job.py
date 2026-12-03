#!/usr/bin/env python3
"""Checks of a one-component LINEAR 10.8.3 optic job (P6/P7 KDP_b split, ../p6/SPLIT.md: num_lin_comp = 1,
num_nonlin_comp = 0, do_antiresonant .FALSE.).

Plan reports/PLAN_2026-11-16_decisions.md §3, "Every later rerun": the static (R+AR) - 2R check needs an SHG component,
so it is made per SHG job (check_rerun.py). For a linear job at an unchanged scissor the comparable check is
"linopt vs archive" (limit 1e-6 of each file's maximum), made here with file_cmp() of check_rerun.py, imported
unchanged, the same method as check_rerun.py --linopt. The energy column is reported, not limited: 10.8.3 converts
Ha to eV with CODATA 2018, one unit of the last printed digit of es15.6 above ~10 eV, accepted as build-neutral on
16 Nov (../RESULT.md, "Lead's decision").

Consistency (reported, not plan criteria): the input has do_antiresonant .FALSE., one lin_comp and no nonlinear
component; the log shows ".Version 10.8.3 of OPTIC" and "Calculation completed"; OPTIC.nc has abinit_version 10.8.3
(and do_antiresonant 0 where the file holds it); the job wrote exactly one linopt file, for its component.

usage (msi py env, needs numpy + h5py):
  python -I check_linear_job.py --label L --run-dir D --stem S --archive-dir A --archive-stem AS --out J
"""
import argparse
import glob
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_rerun import file_cmp  # noqa: E402  (check_rerun.py md5 317c0a9b)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--label", required=True)
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--stem", required=True)
    ap.add_argument("--archive-dir", required=True)
    ap.add_argument("--archive-stem", required=True)
    ap.add_argument("--out", required=True)
    A = ap.parse_args()
    RUN = lambda *p: os.path.join(A.run_dir, *p)  # noqa: E731
    out = dict(label=A.label, run_dir=A.run_dir, stem=A.stem)

    inp = open(RUN(A.stem + ".in")).read()
    m_ar = re.search(r"do_antiresonant\s*=\s*\.(\w+)\.", inp, re.I)
    m_nl = re.search(r"^\s*num_nonlin_comp\s*=\s*(\d+)", inp, re.M)
    m_lc = re.search(r"^\s*lin_comp\s*=\s*([\d,\s]+)", inp, re.M)
    m_sc = re.search(r"^\s*scissor\s*=\s*([-\d.eE+]+)", inp, re.M)
    lin = [int(x) for x in m_lc.group(1).replace(",", " ").split()] if m_lc else []
    log = open(RUN(A.stem + ".log")).read()
    mv = re.search(r"\.Version\s+(\S+)\s+of OPTIC", log)
    il = dict(do_antiresonant=m_ar.group(1) if m_ar else None, lin_comp=lin,
              num_nonlin_comp=int(m_nl.group(1)) if m_nl else None,
              scissor_Ha=float(m_sc.group(1)) if m_sc else None, optic_version=mv.group(1) if mv else None,
              ar_line="Will not use the antiresonant approximation" in log,
              completed="Calculation completed" in log)
    import h5py
    with h5py.File(RUN(A.stem + "_OPTIC.nc"), "r") as f:
        il["nc_version"] = f.attrs["abinit_version"].decode()
        il["nc_do_antiresonant"] = int(f["do_antiresonant"][()]) if "do_antiresonant" in f else None
    files = sorted(glob.glob(RUN(f"{A.stem}_[0-9][0-9][0-9][0-9]_[0-9][0-9][0-9][0-9]-linopt.out")))
    tags = ["_".join(f"{int(x):04d}" for x in str(c)) for c in lin]
    il["linopt_files"] = [os.path.basename(x) for x in files]
    il["ok"] = bool(il["do_antiresonant"] and il["do_antiresonant"].upper() == "FALSE" and len(lin) == 1 and
                    il["num_nonlin_comp"] == 0 and il["optic_version"] == "10.8.3" and il["completed"] and
                    il["nc_version"] == "10.8.3" and il["nc_do_antiresonant"] in (0, None) and
                    il["linopt_files"] == [f"{A.stem}_{t}-linopt.out" for t in tags])
    out["input_log"] = il

    cmp_ = [file_cmp(f, os.path.join(A.archive_dir, f"{A.archive_stem}_" + os.path.basename(f)[len(A.stem) + 1:]))
            for f in files]
    out["linopt_vs_archive"] = dict(
        archive_dir=A.archive_dir, archive_stem=A.archive_stem, files=cmp_, n_files=len(cmp_), limit=1e-6,
        worst_value_rel=max((c.get("max_rel_to_file_max", 1.0) for c in cmp_), default=None),
        worst_energy_abs_eV=max((c.get("energy_max_abs_eV", 1.0) for c in cmp_), default=None),
        worst_energy_rel=max((c.get("energy_max_rel", 1.0) for c in cmp_), default=None),
        values_ok=bool(cmp_) and all(c.get("max_rel_to_file_max", 1.0) <= 1e-6 for c in cmp_),
        identical_value_rows=bool(cmp_) and all(c.get("identical_value_rows") == c["rows"] for c in cmp_))
    out["ok_plan_checks"] = out["linopt_vs_archive"]["values_ok"]
    out["ok_consistency"] = il["ok"]
    json.dump(out, open(A.out, "w"), indent=1)

    lo = out["linopt_vs_archive"]
    print(f"== {A.label}: plan check (linopt vs archive) {'PASS' if out['ok_plan_checks'] else 'FAIL'}, "
          f"consistency {'OK' if out['ok_consistency'] else 'NOT OK'}")
    print(f"   input/log: {il}")
    print(f"   linopt vs archive: {lo['n_files']} file(s), values worst {lo['worst_value_rel']:.1e} of file max, "
          f"energy worst {lo['worst_energy_abs_eV']:.1e} eV (rel {lo['worst_energy_rel']:.2e}), value rows identical "
          f"{lo['identical_value_rows']}")
    for c in cmp_:
        print(f"     {c['a']} vs {os.path.basename(c['b'])}: rows {c['rows']}, identical value rows "
              f"{c.get('identical_value_rows')}, max rel {c.get('max_rel_to_file_max', 0):.1e}, "
              f"dE {c.get('energy_max_abs_eV', 0):.1e}")


if __name__ == "__main__":
    main()
