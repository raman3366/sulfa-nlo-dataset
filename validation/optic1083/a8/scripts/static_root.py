#!/usr/bin/env python3
"""Plan §3 static check ((R+AR) - 2R, RERUN_CHECKS.md) over a whole split A8 root, from the per-job check_rerun.py JSONs.

check_rerun.py normalises by max|2R| over the components of ONE run. An A8 job holds one SHG component, so each job is
normalised by its own component, and a small component (SA_ClO4 323 = d34, ~4 % of the largest) is judged against
itself. The plan's run (and P9, M5, every earlier unsplit SA_ClO4 run) holds all 8 components, normalised by the
largest. This script applies that definition to the merged root, with nothing new computed: per job,
|(R+AR) - 2R| = diff_of_max_2R x max_abs_2R (E1) and omega0_diff_of_max_2R x max_abs_2R (omega = 0, the decisive value
since 16 Nov); root value = max over jobs of that / max over jobs of max_abs_2R (E1, as check_rerun.py). Limit 0.4 %.

usage: python3 -I static_root.py CHECKS_DIR ROOT [ROOT ...] --json OUT
"""
import argparse
import glob
import json
import os


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("checks")
    ap.add_argument("roots", nargs="+")
    ap.add_argument("--json", required=True)
    A = ap.parse_args()
    out = {}
    for root in A.roots:
        fs = sorted(glob.glob(os.path.join(A.checks, f"rerun_{root}_shg*.json")))
        jobs = {}
        for f in fs:
            s = json.load(open(f))["static_RAR_minus_2R"]
            (c, v), = s["components"].items()
            big = s["max_abs_2R"]
            jobs[c] = dict(two_R_E1=v["two_R"], abs_diff_E1=v["diff_of_max_2R"] * big,
                           abs_diff_omega0=s["omega0_diff_of_max_2R"][c] * big,
                           per_job_E1=s["worst"], per_job_omega0=s["omega0_worst"])
        big = max(abs(j["two_R_E1"]) for j in jobs.values())
        e1 = {c: j["abs_diff_E1"] / big for c, j in jobs.items()}
        z0 = {c: j["abs_diff_omega0"] / big for c, j in jobs.items()}
        we, wz = max(e1, key=e1.get), max(z0, key=z0.get)
        out[root] = dict(n_jobs=len(jobs), max_abs_2R_E1=big,
                         largest_component=max(jobs, key=lambda c: abs(jobs[c]["two_R_E1"])),
                         root_E1=e1, root_omega0=z0, worst_E1=e1[we], worst_E1_component=we,
                         worst_omega0=z0[wz], worst_omega0_component=wz, limit=0.004,
                         ok=bool(len(jobs) == 8 and z0[wz] <= 0.004), ok_at_E1=bool(e1[we] <= 0.004), jobs=jobs)
        print(f"{root}: {len(jobs)} jobs; whole root (max|2R| of {out[root]['largest_component']}): "
              f"omega=0 worst {100 * z0[wz]:.4f} % ({wz}), E1 worst {100 * e1[we]:.3f} % ({we}); limit 0.4 % -> "
              f"{'PASS' if out[root]['ok'] else 'FAIL'}; per job as written: "
              + ", ".join(f"{c} {100 * j['per_job_omega0']:.3f} %" for c, j in sorted(jobs.items())))
    json.dump(out, open(A.json, "w"), indent=1)


if __name__ == "__main__":
    main()
