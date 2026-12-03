#!/usr/bin/env python3
"""PLAN.md 6.5 step 0: compare the static d and eps_inf of KDP mp-696752 with Trinquet et al.'s nlodb.json values.

usage: python3 -I analyse_step0.py RUNDIR [RUNDIR ...]     (RUNDIR = .../<label> with dfpt/ and ddb/ inside)
Writes nothing; prints one JSON object per run (the lead copies the numbers into RESULT.md / summary.csv).

Read from each run (formats checked on the AlP pipeline outputs, ../optic_antiresonant/normalisation/runs/e30k6):
- dfpt/<prefix>.abo: every "Non-linear optical susceptibility tensor d (pm/V)" block (27 Cartesian d_ijk; file order =
  dataset order: full chain DS7 = full DFPT, DS8 = PEAD; PEAD chain DS5 = PEAD) and the "Dielectric tensor, in
  cartesian coordinates" block of the E-field dataset (the first such block).
- ddb/anaddb_<prefix>_<route>.abo: the anaddb Voigt matrix "Non-linear optical coefficients d (pm/V)" (d14 = row 1
  col 4, d36 = row 3 col 6).
Acceptance (fixed before any run; DESIGN.md section 5): |d36| (PEAD) within 3 % of 0.5579264 pm/V; eps_inf xx and zz
within 1 % of 2.466252 / 2.335742; d14 = d36 and d_ijk fully permutation-symmetric to 1e-4 relative (static DFPT, -42m).
Frame: x || a_conv, y || b_conv, z || c_conv; the sign of d14/d36 depends on the choice of x among the two a axes.
"""
import glob
import json
import os
import re
import sys

REF = {"d36_pm_per_V": 0.5579263994634123, "eps_xx": 2.466252004067571, "eps_zz": 2.335742329446576}


def cart_d_blocks(abo):
    lines = open(abo).read().splitlines()
    blocks = []
    for i, l in enumerate(lines):
        if "Non-linear optical susceptibility tensor d (pm/V)" in l:
            d = {}
            for m in lines[i + 3:i + 3 + 27]:
                s = m.split()
                d[(int(s[0]), int(s[1]), int(s[2]))] = float(s[3])
            blocks.append(d)
    return blocks


def eps_block(abo):
    lines = open(abo).read().splitlines()
    for i, l in enumerate(lines):
        if "Dielectric tensor, in cartesian coordinates" in l:
            e = {}
            for m in lines[i + 3:i + 20]:
                s = m.split()
                if len(s) == 6 and s[1] == s[3]:
                    e[(int(s[0]), int(s[2]))] = float(s[4])
            return [[e[(r, c)] for c in (1, 2, 3)] for r in (1, 2, 3)]
    return None


def voigt(abo):
    lines = open(abo).read().splitlines()
    for i, l in enumerate(lines):
        if "Non-linear optical coefficients d (pm/V)" in l:
            return [[float(x) for x in lines[i + 1 + r].split()] for r in range(3)]
    return None


def summarise(d):
    vals = list(d.values())
    big = max(abs(v) for v in vals)
    xyz = [d[p] for p in [(1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1)]]
    allowed = {(1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1)}
    off = max(abs(v) for k, v in d.items() if k not in allowed)
    return {"d14_xyz": d[(1, 2, 3)], "d36_zxy": d[(3, 1, 2)],
            "perm_spread_rel": (max(xyz) - min(xyz)) / big, "max_forbidden_rel": off / big,
            "d36_vs_ref_rel": abs(d[(3, 1, 2)]) / REF["d36_pm_per_V"] - 1.0}


def run(rundir):
    out = {"run": rundir}
    abos = sorted(glob.glob(os.path.join(rundir, "dfpt", "*.abo")))
    if not abos:
        return {**out, "error": "no dfpt/*.abo"}
    abo = abos[0]
    blocks = cart_d_blocks(abo)
    full_chain = len(blocks) == 2          # full chain: DS7 full DFPT + DS8 PEAD; PEAD chain: DS5 only
    names = ["full_DFPT_DS7", "PEAD_DS8"] if full_chain else ["PEAD_DS5"]
    out["abinit_d"] = {n: summarise(b) for n, b in zip(names, blocks)}
    eps = eps_block(abo)
    if eps:
        out["eps_inf"] = {"xx": eps[0][0], "yy": eps[1][1], "zz": eps[2][2],
                          "xx_vs_ref_rel": eps[0][0] / REF["eps_xx"] - 1.0, "zz_vs_ref_rel": eps[2][2] / REF["eps_zz"] - 1.0}
    out["anaddb"] = {}
    for f in sorted(glob.glob(os.path.join(rundir, "ddb", "anaddb_*.abo"))):
        v = voigt(f)
        if v:
            route = re.search(r"_(full|pead)\.abo$", f).group(1)
            out["anaddb"][route] = {"d14": v[0][3], "d36": v[2][5]}
    pead = out["abinit_d"].get("PEAD_DS8") or out["abinit_d"].get("PEAD_DS5")
    acc = {}
    if pead:
        acc["d36_PEAD_within_3pct"] = abs(pead["d36_vs_ref_rel"]) <= 0.03
        acc["d14_eq_d36_and_symmetric_1e-4"] = pead["perm_spread_rel"] <= 1e-4 and pead["max_forbidden_rel"] <= 1e-4
    if eps:
        acc["eps_xx_zz_within_1pct"] = abs(out["eps_inf"]["xx_vs_ref_rel"]) <= 0.01 and abs(out["eps_inf"]["zz_vs_ref_rel"]) <= 0.01
    if full_chain and len(blocks) == 2:
        out["full_minus_pead_rel"] = out["abinit_d"]["full_DFPT_DS7"]["d36_zxy"] / out["abinit_d"]["PEAD_DS8"]["d36_zxy"] - 1.0
    out["acceptance"] = acc
    return out


if __name__ == "__main__":
    for r in sys.argv[1:]:
        print(json.dumps(run(r), indent=1))
