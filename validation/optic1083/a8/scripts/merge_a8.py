#!/usr/bin/env python3
"""Merge the split SA_ClO4 A8 optic jobs of one root (stage_d2/a8/lanes.tsv) into the root's merged file names.

Each A8 job computes one SHG component, and 6 of the 8 jobs per root also one linear component
(e.g. optic_hse_nbs2024_shg112_lin22). As validation/optic1083/sano3_expedge/merge_sano3_expedge.py and
h2c/scripts/merge_h2c.py do for one-component jobs, this copies the linopt file and the 7 Chi*.out files of every
job with `_shg<ijk>` and `_lin<ij>` dropped from their names (SUBMIT_D2 §5 step 9), bytes unchanged (md5 checked).
Inputs and logs keep their own names.

Stops (no output trusted) if:
- the root's jobs do not cover the 8 point-group-2 SHG components and the 6 linear components exactly once;
- a job's .out files differ from the expected set (no missing, no extra);
- a log lacks "Calculation completed";
- the job inputs differ in anything but the four component lines (so any one of them can serve as
  optic_analysis.py --optic-input).

Writes MERGE_MAP_<root>.tsv (md5, merged name, source name) in OUT_DIR.

usage: python3 -I merge_a8.py LANES_TSV RAW_ROOT_DIR ROOT OUT_DIR
"""
import csv
import hashlib
import os
import re
import shutil
import sys

SHG8 = {"123", "112", "211", "222", "233", "213", "323", "312"}   # point group 2, y unique (as P9's optic_hse.in)
LIN6 = {"11", "22", "33", "23", "13", "12"}
CHI7 = ("Abs", "Im", "ImDec", "Re", "ReDec", "TotIm", "TotRe")
COMP_LINE = re.compile(r"^\s*(num_lin_comp|lin_comp|num_nonlin_comp|nonlin_comp)\s*=")


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def idx(c):
    return "_".join(f"{int(x):04d}" for x in c)


def main():
    lanes, raw, root, out = sys.argv[1:5]
    stems = []
    with open(lanes) as fh:
        for r in csv.reader(fh, delimiter="\t"):
            if not r or r[0].startswith("#"):
                continue
            stem = r[4][:-3]
            m = re.fullmatch(rf"{re.escape(root)}_shg(\d{{3}})(?:_lin(\d{{2}}))?", stem)
            if m:
                stems.append((stem, m.group(1), m.group(2)))
    shg = [s[1] for s in stems]
    lin = [s[2] for s in stems if s[2]]
    if sorted(shg) != sorted(SHG8) or sorted(lin) != sorted(LIN6):
        sys.exit(f"STOP {root}: components shg {sorted(shg)} lin {sorted(lin)} != PG2 set")
    os.makedirs(out, exist_ok=True)
    names = set(os.listdir(raw))
    rows = []
    ref_body = None
    for stem, s, l in sorted(stems):
        want = [f"{stem}_{idx(s)}-Chi{x}.out" for x in CHI7] + ([f"{stem}_{idx(l)}-linopt.out"] if l else [])
        have = sorted(f for f in names if f.startswith(stem + "_") and f.endswith(".out"))
        if have != sorted(want):
            sys.exit(f"STOP {stem}: outputs {have} != expected {sorted(want)}")
        log = open(os.path.join(raw, stem + ".log"), errors="replace").read()
        if "Calculation completed" not in log:
            sys.exit(f"STOP {stem}: log lacks 'Calculation completed'")
        body = [ln for ln in open(os.path.join(raw, stem + ".in")).read().splitlines() if not COMP_LINE.match(ln)]
        if ref_body is None:
            ref_body = body
        elif body != ref_body:
            sys.exit(f"STOP {stem}: input differs from the first job's beyond the component lines")
        for f in want:
            m = f.replace(stem + "_", root + "_", 1)
            if not re.fullmatch(rf"{re.escape(root)}_\d{{4}}_\d{{4}}(_\d{{4}})?-\w+\.out", m):
                sys.exit(f"STOP bad merged name {m}")
            dst = os.path.join(out, m)
            if os.path.exists(dst):
                sys.exit(f"STOP {dst} exists (component given twice)")
            shutil.copy2(os.path.join(raw, f), dst)
            h1, h2 = md5(os.path.join(raw, f)), md5(dst)
            if h1 != h2:
                sys.exit(f"STOP md5 changed in copy {f}")
            rows.append((h2, m, f))
        for ext in (".in", ".log"):
            f = stem + ext
            shutil.copy2(os.path.join(raw, f), os.path.join(out, f))
            rows.append((md5(os.path.join(out, f)), f, f))
    with open(os.path.join(out, f"MERGE_MAP_{root}.tsv"), "w") as fh:
        fh.write("".join(f"{a}\t{b}\t{c}\n" for a, b, c in rows))
    print(f"MERGE_OK {root}: {len(stems)} jobs, {sum(1 for r in rows if r[1] != r[2])} outputs merged, "
          f"{sum(1 for r in rows if r[1] == r[2])} inputs/logs kept")


if __name__ == "__main__":
    main()
