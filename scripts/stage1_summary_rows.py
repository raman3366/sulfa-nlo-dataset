#!/usr/bin/env python3
"""Append the Stage 1 geometry checks (results/stage1/<ID>/check_fixedcell.json, check_optb88.json; written by
scripts/compare_to_xrd.py) to results/summary.csv: heavy-atom RMSD and largest deviation vs the X-ray structure,
H-bonds whose D...A distance is within +-0.05 A of X-ray, and the salt/cocrystal verdict.

usage: python3 scripts/stage1_summary_rows.py [--dry-run]
A row is skipped when results/summary.csv already has the same (system, quantity). Standard library only.
"""
import csv
import io
import json
import os
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SUMMARY = os.path.join(REPO, "results", "summary.csv")
CHECKS = {
    "check_fixedcell.json": ("PBE+D3(BJ)", "relax_fixedcell.out",
                             "QE PBE+D3(BJ) (two-body) fixed-cell relax at the X-ray cell; SSSP 1.3 70/560 Ry; forces "
                             "1e-4 Ry/bohr; compare_to_xrd.py vs the X-ray structure"),
    "check_optb88.json": ("optB88", "relax_optb88.out",
                          "QE optB88-vdW fixed-cell relax at the X-ray cell (sensitivity check); SSSP 1.3 70/560 Ry; "
                          "forces 1e-4 Ry/bohr; compare_to_xrd.py vs the X-ray structure"),
}


def rows_for(sid, fname, d, commit, today):
    tag, out, lot = CHECKS[fname]
    src = f"results/stage1/{sid}/{fname} (results/stage1/{sid}/{out})"
    hb = [h for h in d["hbonds"] if h.get("DA_ref") is not None and h.get("DA_model") is not None]
    within = sum(1 for h in hb if abs(h["DA_model"] - h["DA_ref"]) <= 0.05 + 1e-9)
    worst = max(hb, key=lambda h: abs(h["DA_model"] - h["DA_ref"])) if hb else None
    note_hb = (f"worst {worst['bond']} {worst['DA_model'] - worst['DA_ref']:+.3f} A" if worst else "no H-bond with an "
               "X-ray reference")
    return [
        [sid, f"heavy_RMSD_vs_xray_{tag}", f"{d['heavy_RMSD_A']:.3f}", "A", lot, src, today, commit,
         f"largest heavy-atom deviation {d['heavy_maxdev_A']:.3f} A; criterion < 0.10 A (PLAN 5)"],
        [sid, f"hbonds_DA_within_0.05A_{tag}", f"{within}/{len(hb)}", "-", lot, src, today, commit,
         f"D...A vs X-ray; {note_hb}"],
        [sid, f"salt_verdict_{tag}", d["verdict"].replace(",", ";"), "-", lot, src, today, commit,
         f"proton transfer events: {len(d['proton_transfer_events'])}"],
    ]


def main():
    dry = "--dry-run" in sys.argv[1:]
    have = {(r[0], r[1]) for r in csv.reader(open(SUMMARY)) if len(r) > 1}
    commit = subprocess.run(["git", "-C", REPO, "rev-parse", "--short", "HEAD"], capture_output=True,
                            text=True).stdout.strip()
    today = subprocess.run(["date", "+%Y-%m-%d"], capture_output=True, text=True).stdout.strip()
    new = []
    for sid in sorted(os.listdir(os.path.join(REPO, "results", "stage1"))):
        for fname in CHECKS:
            p = os.path.join(REPO, "results", "stage1", sid, fname)
            if os.path.isfile(p):
                new += [r for r in rows_for(sid, fname, json.load(open(p)), commit, today) if (r[0], r[1]) not in have]
    buf = io.StringIO()
    csv.writer(buf, lineterminator="\n").writerows(new)
    sys.stdout.write(buf.getvalue())
    if not dry and new:
        with open(SUMMARY, "a") as f:
            f.write(buf.getvalue())
    sys.stderr.write(f"[stage1_summary_rows] {len(new)} row(s) {'would be ' if dry else ''}added\n")


if __name__ == "__main__":
    main()
