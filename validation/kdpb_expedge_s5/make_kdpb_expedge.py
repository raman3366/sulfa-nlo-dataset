#!/usr/bin/env python3
"""KDP_b_ice experimental-edge (expedge) optic inputs for s5, ABINIT 10.8.3 (R+AR)/2 route, one job per component
(the P6/P7 form, validation/optic1083/p6/SPLIT.md; the s2 SA_NO3 "s2x" set is the template).

Edits are made by the helper functions of scripts/make_ar1083_inputs.py itself (die, rd, sub1, to_evk, ar_false,
set_scissor, set_lin, set_one_nonlin), loaded from its source with ast so that no byte of the edit logic is retyped.
That module runs its CLI at import, so it cannot be imported normally.

Self-test first: the same helpers regenerate the 9 P7 KDP_b optic_hse inputs actually run (6 linear + the point-group-222
allowed 123/213/312, NC scissor 0.0642709 Ha) and every md5 must equal results/stage3/KDP_b_ice/production_ar1083/
INPUTS_MD5.txt. Then, for each E_exp option (inputs/e712, inputs/e800, each holding scissor_expedge.json written by
scripts/scissor_expedge_nc.py), the source results/stage3/KDP_b_ice/production/optic_expedge.in (the make_inputs.py
template with __SCISSOR_EXP_EDGE_HA__; = systems/KDP_b_ice/03_abinit_optics/optic_expedge.in) gives
optic_expedge_lin{11,22,33,23,13,12}.in and optic_expedge_shg{123,213,312}.in, with INPUTS_MD5.txt / INPUTS_DIFF.txt
in the make_ar1083_inputs.py format (vm/optic1083_job.sh checks the md5 from INPUTS_MD5.txt). Each new input must differ
from the P7 optic_hse input of the same component in the scissor line only.

usage (repo root or anywhere): python3 -I validation/kdpb_expedge_s5/make_kdpb_expedge.py
"""
import ast
import difflib
import hashlib
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SRC_PY = os.path.join(ROOT, "scripts", "make_ar1083_inputs.py")
WANT = ("die", "rd", "sub1", "to_evk", "ar_false", "set_scissor", "set_lin", "set_one_nonlin")

with open(SRC_PY, "rb") as fh:
    src_bytes = fh.read()
MD5_HELPERS = hashlib.md5(src_bytes).hexdigest()
tree = ast.parse(src_bytes.decode())
funcs = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in WANT]
if sorted(f.name for f in funcs) != sorted(WANT):
    sys.exit(f"make_kdpb_expedge: helpers missing in {SRC_PY}")
NS = {"re": re, "os": os, "sys": sys, "json": json, "ROOT": ROOT}
exec(compile(ast.Module(body=funcs, type_ignores=[]), SRC_PY, "exec"), NS)
to_evk, ar_false, set_scissor, set_lin, set_one_nonlin = (NS[k] for k in
                                                          ("to_evk", "ar_false", "set_scissor", "set_lin", "set_one_nonlin"))

LIN6 = ["11", "22", "33", "23", "13", "12"]                 # P7 / s2x: all 6 linear components
KDPB_ALLOWED = ["123", "213", "312"]                        # 222 (P2_12_12_1): validation/optic1083/p6/kdpb_split.json
COMPS = [("lin", c) for c in LIN6] + [("shg", c) for c in KDPB_ALLOWED]


def md5s(s):
    return hashlib.md5(s.encode()).hexdigest()


def rd(rel):
    with open(os.path.join(ROOT, rel)) as fh:
        return fh.read()


def make(src_text, ha, kind, comp):
    t = ar_false(to_evk(src_text))
    t = set_scissor(t, ha)
    lin, shg = ([comp], []) if kind == "lin" else ([], [comp])
    t = set_lin(set_one_nonlin(t, shg), lin)
    if re.search(r"__\w+__", t):
        sys.exit("make_kdpb_expedge: template placeholder left")
    return t


# 1. self-test: reproduce the P7 optic_hse inputs that piserver ran (md5 = INPUTS_MD5.txt of production_ar1083)
p7_md5 = {}
for line in rd("results/stage3/KDP_b_ice/production_ar1083/INPUTS_MD5.txt").splitlines():
    p = line.split()
    if len(p) >= 2:
        p7_md5[p[1]] = p[0]
nc = json.loads(rd("results/stage2/KDP_b_ice/scissor_nc.json"))
hse_src = rd("results/stage3/KDP_b_ice/production/optic_hse.in")
p7 = {}
for kind, c in COMPS:
    name = f"optic_hse_{kind}{c}.in"
    t = make(hse_src, float(nc["scissor_Ha"]), kind, c)
    if md5s(t) != p7_md5.get(name):
        sys.exit(f"make_kdpb_expedge: self-test FAILED for {name}: {md5s(t)} != {p7_md5.get(name)}")
    if t != rd(f"results/stage3/KDP_b_ice/production_ar1083/{name}"):
        sys.exit(f"make_kdpb_expedge: self-test FAILED for {name}: bytes differ from the file")
    p7[(kind, c)] = t
print(f"self-test PASS: 9/9 P7 optic_hse inputs reproduced byte for byte (helpers from {SRC_PY} md5 {MD5_HELPERS})")

# 2. expedge inputs per E_exp option
SRC = "results/stage3/KDP_b_ice/production/optic_expedge.in"
src = rd(SRC)
if src != rd("systems/KDP_b_ice/03_abinit_optics/optic_expedge.in"):
    sys.exit("make_kdpb_expedge: results/stage3 and systems/ optic_expedge.in templates differ")
m_src = md5s(src)
for tag in ("e712", "e800"):
    d = os.path.join(HERE, "inputs", tag)
    scf = os.path.join(d, "scissor_expedge.json")
    sc = json.load(open(scf))
    if sc["system"] != "KDP_b_ice":
        sys.exit(f"{scf}: not KDP_b_ice")
    ha = float(sc["scissor_Ha"])
    md5_lines, diff_blocks = [], []
    for kind, c in COMPS:
        stem = f"optic_expedge_{kind}{c}"
        t = make(src, ha, kind, c)
        # must differ from the P7 optic_hse input of the same component in the scissor line only
        a, b = p7[(kind, c)].splitlines(), t.splitlines()
        dl = [i for i, (x, y) in enumerate(zip(a, b)) if x != y]
        if len(a) != len(b) or len(dl) != 1 or not b[dl[0]].startswith(" scissor    = "):
            sys.exit(f"make_kdpb_expedge: {stem}.in differs from optic_hse_{kind}{c}.in beyond the scissor line")
        with open(os.path.join(d, stem + ".in"), "w") as fh:
            fh.write(t)
        why = (f"scissor {os.path.relpath(scf, ROOT)}:scissor_Ha = {sc['scissor_Ha']} (E_exp {sc['E_exp_eV']} eV); "
               f"one job per component: lin_comp = [{c if kind == 'lin' else ''}], "
               f"nonlin_comp = [{c if kind == 'shg' else ''}]")
        md5_lines.append(f"{md5s(t)}  {stem}.in  [kdpb_expedge_{tag}] source {SRC} md5 {m_src}\n")
        diff = "".join(difflib.unified_diff(src.splitlines(True), t.splitlines(True), SRC,
                                            os.path.relpath(os.path.join(d, stem + ".in"), ROOT)))
        diff_blocks.append(f"### [kdpb_expedge_{tag}] {stem}.in md5 {md5s(t)} (source {SRC} md5 {m_src}; {why})\n{diff}\n")
        print(f"{md5s(t)}  {os.path.relpath(os.path.join(d, stem + '.in'), ROOT)}")
    with open(os.path.join(d, "INPUTS_MD5.txt"), "w") as fh:
        fh.write("".join(md5_lines))
    with open(os.path.join(d, "INPUTS_DIFF.txt"), "w") as fh:
        fh.write("".join(diff_blocks))
    print(f"{tag}: E_exp {sc['E_exp_eV']} eV, scissor {sc['scissor_eV']} eV = {sc['scissor_Ha']} Ha, 9 inputs")
