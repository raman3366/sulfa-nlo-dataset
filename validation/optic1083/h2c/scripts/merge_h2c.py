#!/usr/bin/env python3
"""Merge the one-component H2C optic jobs (SA_H2PO4 nb14 band extension on snlo-s2, 18-19 Nov 2026) into one optic root
per nband_sum, as validation/optic1083/p6/SPLIT.md does for KDP_b P6/P7: copy the 6 linopt and the 7 Chi*.out files of
the 10 SHG jobs with `_lin<ij>` / `_shg<ijk>` dropped from their names, bytes unchanged. Inputs and logs keep their own
names. Writes MERGE_MAP_optic_hse_nbs<N>.tsv (md5, merged name, source name), one line per copied/kept file.

usage: python3 merge_h2c.py RAW_DIR OUT_DIR
"""
import hashlib
import os
import re
import shutil
import sys

LIN6 = ["11", "22", "33", "23", "13", "12"]
PGM = ["111", "122", "133", "113", "223", "212", "311", "322", "333", "313"]
NBS = [644, 1012, 1288]


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    raw, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    names = sorted(os.listdir(raw))
    for n in NBS:
        rows = []
        for kind, comps in (("lin", LIN6), ("shg", PGM)):
            for c in comps:
                stem = f"optic_hse_nbs{n}_{kind}{c}"
                idx = "_".join(f"{int(x):04d}" for x in c)
                outs = [f for f in names if f.startswith(stem + "_") and f.endswith(".out")]
                want = ([f"{stem}_{idx}-linopt.out"] if kind == "lin" else
                        [f"{stem}_{idx}-Chi{s}.out" for s in ("Abs", "Im", "ImDec", "Re", "ReDec", "TotIm", "TotRe")])
                if sorted(outs) != sorted(want):
                    sys.exit(f"STOP {stem}: outputs {outs} != expected {want}")
                for f in want:
                    m = f.replace(f"_{kind}{c}_", "_", 1)
                    if not re.fullmatch(rf"optic_hse_nbs{n}_\d{{4}}_\d{{4}}(_\d{{4}})?-\w+\.out", m):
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
        with open(os.path.join(out, f"MERGE_MAP_optic_hse_nbs{n}.tsv"), "w") as fh:
            fh.write("".join(f"{a}\t{b}\t{c}\n" for a, b, c in rows))
        print(f"nbs{n}: {len(rows)} map lines (6 linopt + 70 Chi*.out merged; 16 inputs + 16 logs kept)")


if __name__ == "__main__":
    main()
