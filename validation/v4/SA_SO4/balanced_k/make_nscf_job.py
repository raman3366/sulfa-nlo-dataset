#!/usr/bin/env python3
"""Balanced-k job for SA_SO4@nb6-ab_nscf_ibz (V4, 19 Nov 2026): ABINIT reads the kpt_distrb map in every NSCF chunk,
and no other ABINIT run ever sees the file. Standard library only; vm/submit_system.py is not changed.

  python3 make_nscf_job.py patch DRYRUN_TXT OUT_JSON [--map FILE] [--plan-b-no-gs-job]   # Pi or s6
  python3 make_nscf_job.py guard IN_JSON OUT_JSON [--path P ...]    # optional, any later job (see README)
  python3 make_nscf_job.py check JOB_JSON [--plan-b-no-gs-job]      # s6, read-only; last line CHECK_OK / CHECK_FAIL

patch: DRYRUN_TXT = the stdout of `vm/submit_system.py SA_SO4 --tag nb6 ... --steps ab_nscf_ibz --ranks 14 --dry-run`
  (one "### <path>" line, then the job JSON). The job must be the expected one (id, workdir, input md5, 14 ranks, 'commands'
  = 'restart_command', depends_on = the GS job, the ABINIT line exactly once). The same three edits go into 'commands'
  and 'restart_command' (every chunk runs restart_command or commands):
    1. first line: trap 'rm -f kpt_distrb kpt_distrb.tmp' EXIT   (runs on every exit of the command shell, also exit 0
       of a DONE answer and SIGTERM from the runner; tested 19 Nov on the Pi with the runner's wrapper structure)
    2. before the ABINIT line: NP must equal the map's rank count (exit 93), then the map is written to kpt_distrb.tmp and
       renamed to kpt_distrb (exit 94 on failure)
    3. right after the ABINIT line: rm -f kpt_distrb
  So the file exists only while an NSCF segment's command runs, or after a SIGKILL / power loss of one; then the job is
  not done and its next segment rewrites the file before ABINIT and removes it after. "NSCF job done" implies "no
  kpt_distrb": a job reaches done only through a command exit, which runs the trap. The rest of the job is unchanged;
  the note gets one sentence. The result is checked with the runner's own normalize_job (as submit_system.py --dry-run).
guard: prepend to 'commands' and 'restart_command' of another job a test that refuses to run (exit 95) while any of the
  given paths (relative to the job's workdir; default kpt_distrb) exists.
check: on s6 before the submit (reads only): the job file, no kpt_distrb in the NSCF directory, the work copy's NSCF inputs
  = the record, GS DONE and NSCF not DONE (abinit_restart.py without --apply), queue, cores, memory, swap, /data, and
  `sulfa-queue validate`.
"""
import argparse
import hashlib
import json
import os
import re
import shlex
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", "..", "..", ".."))
JOB_ID = "SA_SO4@nb6-ab_nscf_ibz"
WORK = "/data/runs/conv/nb6/SA_SO4"
WORKDIR = f"{WORK}/03_abinit_optics"
GS_RE = re.compile(r"^SA_SO4@nb6-ab_gs(-r\d+)?$")
NSCF_MD5 = "a18b555b8f17321ecc57f070f9370493"     # stage_v4/nb6/SA_SO4/03_abinit_optics/nscf_ibz.abi
ABI_LINE = '$MPIRUN abinit "$2" > "$log" 2>&1; rc=$?'
TRAP = "trap 'rm -f kpt_distrb kpt_distrb.tmp' EXIT"


def md5_bytes(b):
    return hashlib.md5(b).hexdigest()


def md5(path):
    with open(path, "rb") as f:
        return md5_bytes(f.read())


def die(msg):
    sys.exit(f"[make_nscf_job] STOP: {msg}")


def read_map(path):
    vals = open(path).read().split()
    if not vals or not all(v.isdigit() for v in vals):
        die(f"{path}: not a list of rank numbers")
    m = [int(v) for v in vals]
    if sorted(set(m)) != list(range(max(m) + 1)):
        die(f"{path}: ranks {sorted(set(m))} are not 0..{max(m)} (ABINIT requires max rank = nproc - 1)")
    return m


def load_dryrun(path):
    text = open(path).read()
    heads = [ln for ln in text.splitlines() if ln.startswith("### ")]
    if len(heads) != 1:
        die(f"{path}: expected exactly one '### <path>' job, found {len(heads)}")
    return heads[0][4:].strip(), json.loads(text.split(heads[0], 1)[1])


def runner_validate(job):
    sys.path.insert(0, os.path.join(REPO, "vm", "runner"))
    try:
        import sulfa_runner as sr
    except ImportError:
        return "runner module not found: validate with sulfa-queue validate"
    cfgp = os.environ.get("SULFA_RUNNER_CONFIG", "/etc/sulfa-runner.json")
    cfg = sr.load_config(cfgp if os.path.exists(cfgp) else None)
    cap = max(sr.Queue(cfg).capacity, job["cores"])         # as submit_system.py --dry-run
    try:
        sr.normalize_job(json.loads(json.dumps(job)), job["job_id"], os.path.join(cfg["queue_dir"], job["job_id"]),
                         cfg, cap)
    except sr.JobError as e:
        die(f"rejected by the runner's normalize_job: {e}")
    return f"normalize_job ok (capacity used {cap})"


def patched_command(cmd, mapping):
    lines = cmd.split("\n")
    if lines.count(ABI_LINE) != 1:
        die(f"the ABINIT line {ABI_LINE!r} occurs {lines.count(ABI_LINE)} times in the command (expected 1)")
    if "kpt_distrb" in cmd or "exit 93" in cmd or "exit 94" in cmd:
        die("the command already mentions kpt_distrb or exit 93/94: patch the plain dry-run output")
    i = lines.index(ABI_LINE)
    n = max(mapping) + 1
    m = " ".join(map(str, mapping))
    write = [f"[ \"$NP\" = {n} ] || {{ echo \"ab_nscf_ibz: the kpt_distrb map is for {n} ranks, NP=$NP\" >&2; exit 93; }}",
             f"printf '%s\\n' {shlex.quote(m)} > kpt_distrb.tmp && mv -f kpt_distrb.tmp kpt_distrb || "
             "{ echo 'ab_nscf_ibz: cannot write kpt_distrb' >&2; exit 94; }"]
    return "\n".join([TRAP] + lines[:i] + write + [ABI_LINE, "rm -f kpt_distrb"] + lines[i + 1:])


def cmd_patch(A):
    path, job = load_dryrun(A.dryrun)
    mapping = read_map(A.map)
    n = max(mapping) + 1
    checks = [(job.get("job_id") == JOB_ID, f"job_id {job.get('job_id')!r} = {JOB_ID}"),
              (path.endswith(f"/_jobs/{JOB_ID}.json"), f"dry-run path {path}"),
              (job.get("workdir") == WORKDIR, f"workdir {job.get('workdir')}"),
              (job.get("env") == "abinit", "env abinit"),
              (f"md5 {NSCF_MD5}" in job.get("note", ""), f"note records nscf_ibz.abi md5 {NSCF_MD5[:8]}"),
              (job.get("ranks") == n, f"ranks {job.get('ranks')} = map ranks {n}"),
              (job.get("cores", 0) >= n, f"cores {job.get('cores')} >= {n}"),
              (job.get("threads") == 1, "threads 1"),
              ((job.get("depends_on") == [] and A.plan_b_no_gs_job) or
               (len(job.get("depends_on", [])) == 1 and bool(GS_RE.match(job["depends_on"][0]))),
               f"depends_on {job.get('depends_on')} = the GS job (pair --assume-done ab_gs with --after <GS job>)"
               + (" or [] (--plan-b-no-gs-job: GS outputs copied in, md5-checked)" if A.plan_b_no_gs_job else "")),
              (len(job.get("commands", [])) == 1 and job["commands"][0] == job.get("restart_command"),
               "one command, = restart_command"),
              (len(mapping) == 18, f"map has {len(mapping)} entries = nkpt 18")]
    for ok, what in checks:
        print(("ok   " if ok else "FAIL ") + what)
    if not all(ok for ok, _ in checks):
        die("the dry-run job is not the expected one; nothing written")
    new = dict(job)
    new["commands"] = [patched_command(job["commands"][0], mapping)]
    new["restart_command"] = patched_command(job["restart_command"], mapping)
    new["note"] = (job["note"] + f"; balanced k layout: kpt_distrb ({n} ranks, map {' '.join(map(str, mapping))}) is "
                   "written before abinit and removed right after and by an EXIT trap, so no other ABINIT run reads it "
                   "(validation/v4/SA_SO4/balanced_k, test V4-0a)")
    print(runner_validate(new))
    data = (json.dumps(new, indent=1) + "\n").encode()
    with open(A.out, "wb") as f:
        f.write(data)
    print(f"wrote {A.out} md5 {md5_bytes(data)} (map file {A.map} md5 {md5(A.map)})")
    print("command lines added (commands and restart_command):")
    for ln in new["commands"][0].split("\n"):
        if ln not in job["commands"][0].split("\n"):
            print("  + " + ln)


def cmd_guard(A):
    job = json.load(open(A.inp))
    paths = A.path or ["kpt_distrb"]
    g = (f"for f in {' '.join(shlex.quote(p) for p in paths)}; do [ ! -e \"$f\" ] || {{ echo \"$PWD/$f exists: a "
         "balanced-k map would be read by this ABINIT run; refusing\" >&2; exit 95; }; done")
    def add(c):
        if c is None:
            return None
        if "exit 95" in c:
            die("job already guarded")
        return g + "\n" + c
    job["commands"] = [add(c) for c in job["commands"]]
    if isinstance(job.get("restart_command"), list):
        job["restart_command"] = [add(c) for c in job["restart_command"]]
    elif job.get("restart_command"):
        job["restart_command"] = add(job["restart_command"])
    job["note"] = job.get("note", "") + f"; guard: refuses to run while {', '.join(paths)} exists (balanced_k/make_nscf_job.py)"
    data = (json.dumps(job, indent=1) + "\n").encode()
    with open(A.out, "wb") as f:
        f.write(data)
    print(f"wrote {A.out} md5 {md5_bytes(data)}")


def sh(cmd):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    return r.returncode, (r.stdout + r.stderr).strip()


def cmd_check(A):
    bad = []

    def check(ok, what):
        print(("ok   " if ok else "FAIL ") + what)
        if not ok:
            bad.append(what)
    job = json.load(open(A.job))
    mapping = read_map(os.path.join(HERE, "kpt_distrb"))
    m = " ".join(map(str, mapping))
    check(job.get("job_id") == JOB_ID and job.get("workdir") == WORKDIR, f"job {job.get('job_id')} in {job.get('workdir')}")
    check(job.get("ranks") == max(mapping) + 1, f"ranks {job.get('ranks')} = {max(mapping) + 1}")
    for name, c in (("commands", job["commands"][0]), ("restart_command", job.get("restart_command") or "")):
        check(c.startswith(TRAP + "\n") and f"printf '%s\\n' '{m}' > kpt_distrb.tmp" in c and
              f"{ABI_LINE}\nrm -f kpt_distrb\n" in c, f"{name}: trap, map = balanced_k/kpt_distrb, removal after abinit")
    deps = job.get("depends_on", [])
    planb = A.plan_b_no_gs_job and deps == []
    check(planb or (len(deps) == 1 and bool(GS_RE.match(deps[0]))), f"depends_on {deps}" + (" (Plan B)" if planb else ""))
    check(not os.path.lexists(f"{WORKDIR}/kpt_distrb"), f"no {WORKDIR}/kpt_distrb now")
    try:
        rec = json.load(open(f"{WORK}/system_info.json"))["files"]
    except (OSError, ValueError, KeyError) as e:
        rec = {}
        check(False, f"{WORK}/system_info.json readable ({e.__class__.__name__})")
    for rel in ("03_abinit_optics/nscf_ibz.abi", "03_abinit_optics/nscf_ibz_restart.abi"):
        p = f"{WORK}/{rel}"
        check(os.path.exists(p) and md5(p) == rec.get(rel), f"{rel} md5 = system_info.json record")
    check(rec.get("03_abinit_optics/nscf_ibz.abi") == NSCF_MD5, f"record nscf_ibz.abi = {NSCF_MD5[:8]}")
    for step, want in (("ab_gs", ("DONE",)), ("ab_nscf_ibz", ("START", "RESTART", "RERUN"))):
        rc, out = sh(f"/usr/bin/python3 -I {WORK}/abinit_restart.py {step}")     # no --apply: changes nothing
        first = out.splitlines()[0].split()[0] if out else "?"
        check(rc == 0 and first in want, f"abinit_restart.py {step}: {out.splitlines()[0] if out else out}")
    rc, out = sh("sulfa-queue status --json")
    try:
        st = json.loads(out)
    except json.JSONDecodeError:
        st = {}
    check(rc == 0, "sulfa-queue status --json")
    check(JOB_ID not in st, f"{JOB_ID} not in the queue yet")
    if not planb:
        check(len(deps) == 1 and deps[0] in st,
              f"dependency {deps[:1]} is a queue job (state {st.get(deps[0], {}).get('state') if deps else '-'})")
    rc, out = sh("lscpu -p=CORE | grep -v '^#' | sort -u | wc -l")
    check(out.strip().isdigit() and int(out) >= job.get("cores", 99), f"physical cores {out.strip()} >= cores {job.get('cores')}")
    mem = int(open("/proc/meminfo").read().split("MemTotal:")[1].split()[0]) / 2**20
    check(mem > 120, f"MemTotal {mem:.1f} GiB (c2d-standard-32 ~126)")
    rc, out = sh("swapon --show=SIZE --noheadings --bytes")
    sw = sum(int(x) for x in out.split()) / 2**30 if rc == 0 and out else 0.0
    check(sw >= 60, f"swap {sw:.0f} GiB (RUNBOOK §4 item 3: 64 GiB swapfile)")
    s = os.statvfs("/data")
    free = s.f_bavail * s.f_frsize / 1e9
    check(free >= 150, f"/data free {free:.0f} GB >= 150 (IBZ WFK ~69 GB + its _prev copy + margin)")
    rc, out = sh(f"sulfa-queue validate {shlex.quote(A.job)}")
    check(rc == 0, f"sulfa-queue validate ({out.splitlines()[-1] if out else ''})")
    print("CHECK_OK" if not bad else f"CHECK_FAIL ({len(bad)})")
    sys.exit(0 if not bad else 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("patch")
    p.add_argument("dryrun")
    p.add_argument("out")
    p.add_argument("--map", default=os.path.join(HERE, "kpt_distrb"))
    p.add_argument("--plan-b-no-gs-job", action="store_true",
                   help="Plan B only (README): another VM with no GS job in its queue; accept depends_on [] after the "
                        "copied gso_WFK/gso_DEN were md5-checked against s6")
    g = sub.add_parser("guard")
    g.add_argument("inp")
    g.add_argument("out")
    g.add_argument("--path", action="append")
    c = sub.add_parser("check")
    c.add_argument("job")
    c.add_argument("--plan-b-no-gs-job", action="store_true", help="accept depends_on [] (Plan B, README)")
    A = ap.parse_args()
    {"patch": cmd_patch, "guard": cmd_guard, "check": cmd_check}[A.cmd](A)


if __name__ == "__main__":
    main()
