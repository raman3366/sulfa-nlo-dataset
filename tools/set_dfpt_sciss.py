#!/usr/bin/env python3
"""Change the dfpt_sciss of the 'hse' DFPT E-field inputs of one system in place (NC scissor protocol, PLAN
2026-11-16 §1, S2-1/S2-2), touching nothing else. Python standard library only (runs on the VMs with python3 -I).

    python3 set_dfpt_sciss.py DIR --old 0.0439566 --new 0.0440294 [--system-info SYSTEM_INFO.json] [--dry-run]
                              [--expect-md5 FILE=MD5 ...] [--json RECORD.json]

DIR is a 05_abinit_dfpt_eps folder (repository copy or VM work copy). Files changed (the only ones that carry the
'hse' scissor; make_inputs.py writes them with f"{x:.10f}"):
  efield_{x,y,z}_hse.abi, efield_{x,y,z}_hse_restart.abi: the title line "# <ID>: E-field response along <c>,
      dfpt_sciss = OLD Ha[ - RESTART ...]" and the line "dfpt_sciss OLD   # Ha" (exactly 2 occurrences of OLD);
  mrgddb_hse.in: line 2 "<ID> DFPT eps_inf, dfpt_sciss OLD Ha" (the merged DDB's title; exactly 1 occurrence).
anaddb_eps_hse.abi, the sciss0 inputs, the DDK/NSCF inputs and link_ddk.sh hold no 'hse' scissor and stay as they are.
The result equals a make_inputs.py regeneration with --dfpt-sciss-ha NEW except for the generator's date line (checked
for SA_ClO4 on 16 Nov 2026), so the DDK and sciss0 inputs keep their md5 and mtime.

Each file is rewritten atomically (same mode; new mtime, so abinit_restart.py treats any older output of the step as
written for the old input). Every file is checked first and nothing is written unless all pass. With --system-info,
the record's "files" md5 of the changed inputs, dfpt_eps.dfpt_sciss_Ha.hse and a "history" entry are updated too
(json indent 1, as make_inputs.py writes it), so vm/submit_system.py still finds the repository copy consistent.

First fill of a template (19 Nov 2026, SA_Cl): --old __DFPT_SCISS_HSE_HA__ replaces make_inputs.py's placeholder in the
same lines (a system generated without a scissor). With --system-info the record must then have
dfpt_eps.dfpt_sciss_Ha.hse = null, and dfpt_eps.status.hse and the three efield_*_hse steps' "status" become "ready",
as a make_inputs.py --dfpt-sciss-ha NEW regeneration writes them; the history entry has old_Ha null.
"""
import argparse
import datetime
import difflib
import hashlib
import json
import os
import sys

DIRS = ("x", "y", "z")
PLACEHOLDER = "__DFPT_SCISS_HSE_HA__"        # make_inputs.py's template value of the 'hse' dfpt_sciss


def md5_bytes(b):
    return hashlib.md5(b).hexdigest()


def fmt(x):
    return PLACEHOLDER if x == PLACEHOLDER else f"{float(x):.10f}"


def plan_file(path, old, new, kind):
    """(old_text, new_text) after checking the exact lines that carry the scissor."""
    txt = open(path, encoding="utf-8").read()
    n = txt.count(old)
    lines = txt.splitlines(keepends=True)
    if kind == "abi":
        want = [i for i, l in enumerate(lines) if l.startswith("dfpt_sciss ")]
        title = [i for i, l in enumerate(lines) if l.startswith("# ") and f"dfpt_sciss = {old} Ha" in l]
        if n != 2 or len(want) != 1 or len(title) != 1 or not lines[want[0]].startswith(f"dfpt_sciss {old} "):
            sys.exit(f"{path}: expected one 'dfpt_sciss {old}' line and one title line with it "
                     f"({n} occurrences of {old}, {len(want)} dfpt_sciss lines, {len(title)} title lines); nothing written")
        idx = [title[0], want[0]]
    else:
        if n != 1 or len(lines) < 2 or f"dfpt_sciss {old} Ha" not in lines[1]:
            sys.exit(f"{path}: expected line 2 to hold 'dfpt_sciss {old} Ha' ({n} occurrences); nothing written")
        idx = [1]
    out = list(lines)
    for i in idx:
        out[i] = lines[i].replace(old, new)
    return txt, "".join(out)


def write_atomic(path, text):
    st = os.stat(path)
    tmp = f"{path}.tmp.{os.getpid()}"
    with open(tmp, "w", encoding="utf-8") as f:
        f.write(text)
        f.flush()
        os.fsync(f.fileno())
    os.chmod(tmp, st.st_mode & 0o777)
    os.replace(tmp, path)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("dir")
    ap.add_argument("--old", required=True, help="current dfpt_sciss of the hse inputs, Ha")
    ap.add_argument("--new", required=True, help="new dfpt_sciss, Ha")
    ap.add_argument("--system-info", help="also update this system_info.json (files md5, dfpt_eps, history)")
    ap.add_argument("--expect-md5", action="append", default=[], metavar="FILE=MD5",
                    help="refuse unless FILE (name in DIR) has this md5 before the change (repeatable)")
    ap.add_argument("--reason", default="NC scissor protocol (reports/PLAN_2026-11-16_decisions.md §1)")
    ap.add_argument("--json", help="write the change record (md5 before/after, diffs) here")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    old, new = fmt(a.old), fmt(a.new)
    if old == new:
        sys.exit(f"old and new are the same ({old})")
    if new == PLACEHOLDER:
        sys.exit(f"--new must be a number, not {PLACEHOLDER}")
    fill = old == PLACEHOLDER
    names = [f"efield_{c}_hse{s}.abi" for c in DIRS for s in ("", "_restart")] + ["mrgddb_hse.in"]
    expect = dict(e.split("=", 1) for e in a.expect_md5)
    plans = []
    for nm in names:
        p = os.path.join(a.dir, nm)
        if not os.path.isfile(p):
            sys.exit(f"{p}: missing; nothing written")
        before, after = plan_file(p, old, new, "in" if nm.endswith(".in") else "abi")
        m0 = md5_bytes(before.encode())
        if nm in expect and expect[nm] != m0:
            sys.exit(f"{p}: md5 {m0}, expected {expect[nm]}; nothing written")
        diff = "".join(difflib.unified_diff(before.splitlines(True), after.splitlines(True), f"a/{nm}", f"b/{nm}", n=0))
        plans.append(dict(file=nm, path=p, md5_before=m0, md5_after=md5_bytes(after.encode()), diff=diff,
                          _after=after))
    info = info_txt = None
    if a.system_info:
        info_txt = open(a.system_info, encoding="utf-8").read()
        info = json.loads(info_txt)
        if json.dumps(info, indent=1) != info_txt:
            sys.exit(f"{a.system_info}: not in make_inputs.py's json layout (indent 1); nothing written")
        sub = os.path.basename(os.path.normpath(a.dir))
        for pl in plans:
            rel = f"{sub}/{pl['file']}"
            if info["files"].get(rel) != pl["md5_before"]:
                sys.exit(f"{a.system_info}: files[{rel}] = {info['files'].get(rel)}, but the file has md5 "
                         f"{pl['md5_before']}; nothing written")
        cur = info["dfpt_eps"]["dfpt_sciss_Ha"].get("hse")
        if (cur is not None) if fill else (cur is None or fmt(cur) != old):
            sys.exit(f"{a.system_info}: dfpt_eps.dfpt_sciss_Ha.hse = {cur}, not {None if fill else old}; "
                     "nothing written")
    for pl in plans:
        print(pl["diff"], end="")
        print(f"md5 {pl['file']}: {pl['md5_before']} -> {pl['md5_after']}")
    if a.dry_run:
        print("dry run: nothing written")
        return
    for pl in plans:
        write_atomic(pl["path"], pl["_after"])
    rec = dict(date=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
               tool="tools/set_dfpt_sciss.py", command=" ".join(sys.argv), dir=os.path.abspath(a.dir),
               old_Ha=old, new_Ha=new, reason=a.reason,
               files=[{k: v for k, v in pl.items() if not k.startswith("_") and k != "path"} for pl in plans])
    if info is not None:
        sub = os.path.basename(os.path.normpath(a.dir))
        for pl in plans:
            info["files"][f"{sub}/{pl['file']}"] = pl["md5_after"]
        info["dfpt_eps"]["dfpt_sciss_Ha"]["hse"] = float(a.new)
        if fill:          # as a make_inputs.py --dfpt-sciss-ha regeneration writes them
            info["dfpt_eps"]["status"]["hse"] = "ready"
            hse_inputs = {f"{sub}/efield_{c}_hse.abi" for c in DIRS}
            for st in info["steps"]:
                if st["input"] in hse_inputs and "status" in st:
                    st["status"] = "ready"
        info["history"].append(dict(date=rec["date"][:10], mode="dfpt_sciss_only", command=rec["command"],
                                    reason=a.reason, old_Ha=None if fill else float(a.old), new_Ha=float(a.new),
                                    changed={f"{sub}/{pl['file']}": [pl["md5_before"], pl["md5_after"]]
                                             for pl in plans},
                                    note=("the hse scissor placeholder filled (title and dfpt_sciss lines, mrgddb "
                                          "title; dfpt_eps.status.hse and the efield_*_hse steps' status -> ready)"
                                          if fill else "only the hse scissor value changed (title and dfpt_sciss "
                                          "lines, mrgddb title)") +
                                         "; every other input and the generator record are unchanged"))
        write_atomic(a.system_info, json.dumps(info, indent=1))
        rec["system_info"] = dict(path=a.system_info, md5_before=md5_bytes(info_txt.encode()),
                                  md5_after=md5_bytes(json.dumps(info, indent=1).encode()))
        print(f"md5 {a.system_info}: {rec['system_info']['md5_before']} -> {rec['system_info']['md5_after']}")
    if a.json:
        with open(a.json, "w", encoding="utf-8") as f:
            json.dump(rec, f, indent=1)
    print(f"done: {len(plans)} files, dfpt_sciss {old} -> {new} Ha")


if __name__ == "__main__":
    main()
