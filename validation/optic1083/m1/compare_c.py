#!/usr/bin/env python3
"""(c) comparison of run_c.sh outputs with ABINIT's test references, using each input's TEST_INFO tolerances.
A numeric line fails when any value differs by more than tolabs AND by more than tolrel (relative to the larger
magnitude), as in ABINIT's fldiff; a file passes when it has the reference's number of numeric lines and at most
tolnlines failing lines. Comment lines are skipped.
usage: python -I compare_c.py W S   (W = run_c.sh work folder, S = 10.8.3 source tests/ folder)"""
import json
import os
import re
import sys

W, S = sys.argv[1:3]


def tests(abi):
    out = []
    for l in open(abi):
        m = re.match(r"#%%\s+(\S+\.out)\s*,\s*tolnlines\s*=\s*(\d+)\s*,\s*tolabs\s*=\s*([\d.eE+-]+)\s*,\s*tolrel\s*=\s*([\d.eE+-]+)", l)
        if m:
            out.append((m.group(1), int(m.group(2)), float(m.group(3)), float(m.group(4)), "-easy" in l))
    return out


def nums(path):
    rows = []
    for l in open(path):
        s = l.strip()
        if not s or s.startswith("#"):
            continue
        try:
            rows.append([float(x) for x in s.split()])
        except ValueError:
            continue
    return rows


def cmp(out, ref, tn, ta, tr, easy=False):
    """easy: fld_options = -easy, as ABINIT's testsuite.py (fldiff tolerance 1.01e-5): two floats are equal when
    |a - b| <= 1.01e-5 or |a - b| / (|a| + |b|) <= 1.01e-5 (fldiff.py docstring: the difference divided by the sum of
    absolute values must exceed the tolerance)"""
    if not os.path.isfile(out):
        return dict(status="no output")
    if not os.path.isfile(ref):
        return dict(status="no reference")
    a, b = nums(out), nums(ref)
    if len(a) != len(b):
        return dict(status="FAIL", note=f"{len(a)} vs {len(b)} numeric lines")
    bad, mabs, mrel = 0, 0.0, 0.0
    for x, y in zip(a, b):
        if len(x) != len(y):
            bad += 1
            continue
        fail = False
        for u, v in zip(x, y):
            d = abs(u - v)
            r = d / max(abs(u), abs(v)) if max(abs(u), abs(v)) > 0 else 0.0
            mabs, mrel = max(mabs, d), max(mrel, r)
            if easy and (d <= 1.01e-5 or d / (abs(u) + abs(v)) <= 1.01e-5):
                continue
            fail |= d > ta and r > tr
        bad += fail
    return dict(status="PASS" if bad <= tn else "FAIL", lines=len(a), failing_lines=bad, tolnlines=tn, tolabs=ta,
                tolrel=tr, easy=easy, max_abs=mabs, max_rel=mrel)


res = {}
for tag, run, inputs, refdir in (
        ("10.8.3", "r1083", [f"{S}/v7/Input/t48.abi", f"{S}/v7/Input/t49.abi", f"{S}/tutorespfn/Input/toptic_2.abi"],
         {"t48": f"{S}/v7/Refs", "t49": f"{S}/v7/Refs", "toptic_2": f"{S}/tutorespfn/Refs"}),
        ("10.0.3 control", "c1003", [f"{W}/ref1003/t48.abi", f"{W}/ref1003/t49.abi", f"{W}/ref1003/toptic_2.abi"],
         {"t48": f"{W}/ref1003", "t49": f"{W}/ref1003", "toptic_2": f"{W}/ref1003"})):
    for abi in inputs:
        t = os.path.basename(abi)[:-4]
        if not os.path.isfile(abi):
            res[f"{tag} {t}"] = {"input": "missing"}
            continue
        res[f"{tag} {t}"] = {f: cmp(os.path.join(W, run, f), os.path.join(refdir[t], f), tn, ta, tr, ez)
                             for f, tn, ta, tr, ez in tests(abi)}
        res[f"{tag} {t} (no -easy)"] = {f: cmp(os.path.join(W, run, f), os.path.join(refdir[t], f), tn, ta, tr)
                                        for f, tn, ta, tr, ez in tests(abi) if ez}
json.dump(res, open(os.path.join(W, "compare_c.json"), "w"), indent=1)
for k, v in res.items():
    st = [x.get("status") for x in v.values()] if isinstance(v, dict) else []
    print(f"== {k}: " + ", ".join(f"{s} {st.count(s)}" for s in sorted(set(st))))
    for f, x in v.items():
        if isinstance(x, dict) and x.get("status") != "PASS":
            print(f"   {f}: {x}")
