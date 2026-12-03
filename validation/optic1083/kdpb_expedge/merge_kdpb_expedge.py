#!/usr/bin/env python3
"""Merge the 9 one-component KDP_b_ice experimental-edge optic jobs (AR1083-S5X-KDP_b_ice-e712-optic_expedge_*, snlo-s5,
20-24 Nov 2026; plan 2026-11-17 item 1.9 (d), option A, E_exp 7.12 eV) into one optic root `optic_expedge`, as
validation/optic1083/sano3_expedge/merge_sano3_expedge.py does for SA_NO3 (only the component lists differ: point group
222 allows 123, 213 and 312, validation/optic1083/p6/SPLIT.md): copy the 6 linopt and the 7 Chi*.out files of the 3 SHG
jobs with `_lin<ij>` / `_shg<ijk>` dropped from their names, bytes unchanged (md5 checked). Inputs and logs keep their own
names. Writes MERGE_MAP_optic_expedge.tsv (md5, merged name, source name) in OUT_DIR.

usage: python3 merge_kdpb_expedge.py RAW_DIR OUT_DIR
"""
import hashlib
import os
import re
import shutil
import sys

LIN6 = ["11", "22", "33", "23", "13", "12"]
PGM = ["123", "213", "312"]
ROOT = "optic_expedge"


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
    rows = []
    for kind, comps in (("lin", LIN6), ("shg", PGM)):
        for c in comps:
            stem = f"{ROOT}_{kind}{c}"
            idx = "_".join(f"{int(x):04d}" for x in c)
            outs = [f for f in names if f.startswith(stem + "_") and f.endswith(".out")]
            want = ([f"{stem}_{idx}-linopt.out"] if kind == "lin" else
                    [f"{stem}_{idx}-Chi{s}.out" for s in ("Abs", "Im", "ImDec", "Re", "ReDec", "TotIm", "TotRe")])
            if sorted(outs) != sorted(want):
                sys.exit(f"STOP {stem}: outputs {outs} != expected {want}")
            for f in want:
                m = f.replace(f"_{kind}{c}_", "_", 1)
                if not re.fullmatch(rf"{ROOT}_\d{{4}}_\d{{4}}(_\d{{4}})?-\w+\.out", m):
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
    with open(os.path.join(out, f"MERGE_MAP_{ROOT}.tsv"), "w") as fh:
        fh.write("".join(f"{a}\t{b}\t{c}\n" for a, b, c in rows))
    print(f"{ROOT}: {len(rows)} map lines (6 linopt + 21 Chi*.out merged; 9 inputs + 9 logs kept)")


if __name__ == "__main__":
    main()
