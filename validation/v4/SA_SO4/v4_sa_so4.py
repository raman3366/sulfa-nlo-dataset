#!/usr/bin/env python3
"""V4 SA_SO4 on snlo-s6 (gcp-skdt-3; GS on t2d-standard-8, then resized in place to c2d-standard-32 = 16 C2D cores,
128 GiB, for the IBZ NSCF and everything here): the production A3 step and the V4-C acceptance legs
(reports/V4_PLAN_DRAFT_2026-11-17.md §3, §5; RUNBOOK.md here). The SA_SO4 twin of validation/v4/SA_Cl/v4_sa_cl.py
(18 Nov 2026): the same functions (generated from it by a checked text substitution), SA_SO4 constants and steps.
One queue job per step, so a stop costs only the step it hits. The GS and the IBZ NSCF are NOT made here: they are
vm/submit_system.py jobs SA_SO4@nb6-ab_gs and SA_SO4@nb6-ab_nscf_ibz (work copy /data/runs/conv/nb6/SA_SO4, inputs
stage_v4/nb6/SA_SO4); every job below waits for SA_SO4@nb6-ab_nscf_ibz.

  python3 v4_sa_so4.py jobs OUTDIR       # on the Pi: OUTDIR/<job_id>.json (14 files) + ORDER.txt
  python3 v4_sa_so4.py preflight         # on s6: inputs/scripts/binaries/pseudos md5, job JSONs validate, links,
                                         # memory, swap, disk. Last line PREFLIGHT_OK or PREFLIGHT_FAIL
  python3 v4_sa_so4.py submit [--yes]    # on s6: sulfa-queue submit in ORDER (dry run without --yes); --yes runs
                                         # preflight first and submits nothing unless it ends PREFLIGHT_OK. Refused
                                         # unless SA_SO4@nb6-ab_nscf_ibz is a queue job (depends_on must exist)
  python3 v4_sa_so4.py progress          # on s6: states, wall and peak RSS per finished step, disk, memory, swap
  python3 v4_sa_so4.py converged STEP    # c1 | r_nscf: exit 0 only if the newest run/<stem>.abo* (not older than
                                         # run/<input>) has "Calculation completed." and its last YAML residm <= tolwfr

Layout on s6: /data/runs/v4/{step.sh, v4_sa_so4.py, v4c_compare.py, run_cmp_v4c.sh, cmp_routes.py, starspread.py,
optic_nan_check.py, SCRIPTS_MD5_SA_SO4.txt} and /data/runs/v4/SA_SO4/{inputs/, run/, cmp/, jobs/}. run/ holds symlinks to the production
files the legs read (nscf_ibzo_WFK, nscf_ibzo_GSR.nc, nscf_ibzo_EIG.nc, gso_DEN in the work copy); every step writes its
outputs into run/ with its own prefix (a3o, c1o, a3refo, a1refo, rnscfo, r_ddk_?o) and never writes a production file.
Every job takes the whole machine (cores = CORES = 16), so they run one at a time in submission order (the runner does
not backfill; two 74-100 GB DDKs side by side would not fit 128 GiB). MPI ranks per step: 3 for A3 and its optic on the
18 IBZ k (k blocks of 6; the draft's A3 memory 96.7 GB on 3 ranks, 119 GB on 4), 9 for C1 (2 k per rank, as the
production NSCF), 10 for the 20 half-BZ k (R NSCF and DDKs: 2 k per rank), 4 for A1_ref (32 full-BZ k) and the other
optic runs. Every step is rerun_on_interrupt (a stopped step reruns from scratch; its inputs are outputs of finished
steps, never overwritten). A step whose success_if fails is 'failed' and its dependents stay 'blocked' (sulfa_runner.py).

Optic NaN guard and gate (26 Nov 2026; Anantha, ~06:55 IST: "Use 1e-10 guard. Yes."; record GUARD_20261126.md here,
validation/v4/SA_Cl/diag_sc1e-10/NAN_GUARD.md and NAN_GATE.md). ABINIT optic linopt gives NaN at every frequency when two
bands are bitwise equal and scissor = 0 (SA_Cl V4-C, 25 Nov: its cmp job then died in cmp_routes.cmp_optic with a
broadcast ValueError). (1) The five optic inputs carry scissor = 1.0E-10 Ha (make_v4_legs.py SCISSOR_GUARD); preflight
checks it. (2) V4-SA_SO4-cmp has two steps: step 0 is the NaN/Inf gate tools/optic_nan_check.py (staged as
/data/runs/v4/optic_nan_check.py, md5 pinned in SCRIPTS_MD5_SA_SO4.txt) on every expected output of the five optic legs
(6 linopt files + OPTIC.nc each, named explicitly, so a missing file fails too) and the rest of run/; --require-nc, so
an OPTIC.nc it cannot read stops it as well. On anything but PASS the job fails at step 0 with the gate's exit code
(3 FAIL, 2 NOFILES, 4 UNCHECKED), the BAD lines naming each file in the job log and cmp/NAN_GATE.txt (JSON
cmp/nan_gate.json), and no verdict is written. Step 1 is run_cmp_v4c.sh as before. This is where the SA_SO4 job set
departs from SA_Cl's (v4_sa_cl.py ran before the guard).
"""
import glob
import json
import os
import re
import subprocess
import sys

B = "/data/runs/v4"
WD = f"{B}/SA_SO4"
PROD = "/data/runs/conv/nb6/SA_SO4/03_abinit_optics"
NSCF_JOB = "SA_SO4@nb6-ab_nscf_ibz"
PREFIX = "V4-SA_SO4-"
CORES = 16                                         # c2d-standard-32 (16 C2D cores, 128 GiB); preflight checks it
ABINIT_MD5 = "be6b0e900d8b60270cb2c0eaffdc0d72"   # ABINIT 10.0.3 conda build (validation/t2d-standard-8_s6_20261118)
OPTIC_MD5 = "10911fdf43db8a49768fc15476d34eae"    # optic of the same build (t2_s3.py; s6 18 Nov: equal)
PSPDIR = "/data/pseudo/dojo_nc_pbe_standard"
PSEUDO_MD5 = {"H.psp8": "20698c48a21fe3532638b4d685fd1c8b", "C.psp8": "8af239e6261c16367070328997070877",
              "N.psp8": "01bdf84d59ae6bc236a02b05a98ec0f5", "O.psp8": "abbcf0645b4a6d69360cd16bcad3e730",
              "S.psp8": "bfa270bf1631b0df1a1d98e9ab044d60"}
LINKS = ["nscf_ibzo_WFK", "nscf_ibzo_GSR.nc", "nscf_ibzo_EIG.nc", "gso_DEN"]
# disk: V4-C legs ~156 GB (draft §3 / v4_numbers.json disk_gb ref: c1o_WFK ~17, rnscfo_WFK ~25, 3 x 1WF ~75,
# a1refo_WFK ~40) + EVK; the production IBZ WFK (69.1 GB) and its _prev copy are written by the NSCF before this;
# min_free_gb 10 of the runner on top
MIN_FREE_GB = 180.0
NBS_REF = 456
CONV_RULE = {"c1": "nscf", "r_nscf": "nscf"}
PY = "/data/miniforge3/envs/py/bin/python"        # conda env py (numpy, h5py): the cmp job's env, as run_cmp_v4c.sh
SCISSOR_GUARD = "1.0E-10"                         # optic scissor (Ha) of every leg: NaN guard (make_v4_legs.py), 26 Nov
GATE = "optic_nan_check.py"                       # tools/optic_nan_check.py, staged in B (stage_on_s6.sh)
LIN_COMP = ("11", "22", "33", "23", "13", "12")   # lin_comp of the optic inputs -> <stem>_000i_000j-linopt.out

# (step, program, input, dependencies (steps here, or NSCF_JOB), ranks, timeout_h (cumulative over reruns),
#  estimate on c2d-standard-32, peak memory in total). Estimates (est.): draft §3-§5 and v4_numbers.json SA_SO4
# (A3 5-10 h on 3 C2D ranks, 96.7 GB by the T2-fitted model; the reference DDK 48 B x 504 x 153,614 x 20 k = 74.3 GB,
# x 1.0-1.35 = 74-100 GB; A1 at 504 bands: 240 B x 504^2 x 32 k + 8 B x 504 x mpw x 8 k per rank ~ 7 GB/rank);
# the 504-band legs scale from the production NSCF by (504/2008)^2 and start from converged states.
# All V4-C legs plus A3: 13.4 h (10.0-18.8) on c2d-standard-32 (draft §5).
STEPS = [
    ("a3", "abinit", "a3.abi", [NSCF_JOB], 3, 16, "5-10 h", "~97 GB"),
    ("c1", "abinit", "c1.abi", [NSCF_JOB], 9, 8, "0.5-2 h", "~25-35 GB"),
    ("a3ref", "abinit", "a3ref.abi", ["c1"], 3, 3, "0.2-0.6 h", "<= 15 GB"),
    ("a1ref", "abinit", "a1ref.abi", ["c1"], 4, 6, "0.5-2 h", "<= 45 GB"),
    ("r_nscf", "abinit", "r_nscf.abi", ["c1"], 10, 10, "1-4 h", "~30-40 GB"),
    ("r_ddk_x", "abinit", "r_ddk_x.abi", ["r_nscf"], 10, 5, "0.5-1.5 h", "74-100 GB"),
    ("r_ddk_y", "abinit", "r_ddk_y.abi", ["r_nscf"], 10, 5, "0.5-1.5 h", "74-100 GB"),
    ("r_ddk_z", "abinit", "r_ddk_z.abi", ["r_nscf"], 10, 5, "0.5-1.5 h", "74-100 GB"),
    ("optic_R", "optic", "optic_R.in", ["r_nscf", "r_ddk_x", "r_ddk_y", "r_ddk_z"], 4, 3, "0.1-0.5 h", "<= 15 GB"),
    ("optic_A3ref", "optic", "optic_A3ref.in", ["c1", "a3ref"], 3, 3, "0.1-0.5 h", "<= 15 GB"),
    ("optic_A1ref", "optic", "optic_A1ref.in", ["a1ref"], 4, 3, "0.1-0.5 h", "<= 15 GB"),
    ("optic_A3prod_gsr", "optic", "optic_A3prod_gsr.in", ["a3"], 3, 3, "0.2-1 h", "<= 15 GB"),
    ("optic_A3prod_wfk", "optic", "optic_A3prod_wfk.in", ["a3"], 3, 3, "0.2-1 h", "<= 15 GB"),
]
CMP = ("cmp", "run_cmp_v4c.sh", [s[0] for s in STEPS], 4, "0.3-1.5 h", "<= 10 GB")
SCRIPTS = ["step.sh", "v4_sa_so4.py", "v4c_compare.py", "run_cmp_v4c.sh", "cmp_routes.py", "starspread.py", GATE]
SCRIPTS_MD5 = f"{B}/SCRIPTS_MD5_SA_SO4.txt"


def jid(step):
    return step if "@" in step else PREFIX + step


def ids():
    return [jid(s[0]) for s in STEPS] + [jid(CMP[0])]


def optic_outputs():
    """every output file the five optic legs must write (stem = input name without .in): 6 linopt files + OPTIC.nc"""
    out = []
    for step, prog, inp, *_ in STEPS:
        if prog == "optic":
            stem = inp.rsplit(".", 1)[0]
            out += [f"run/{stem}_OPTIC.nc"] + [f"run/{stem}_{int(c[0]):04d}_{int(c[1]):04d}-linopt.out"
                                                 for c in LIN_COMP]
    return out


def gate_command():
    """cmp step 0: the NaN/Inf gate on the optic outputs (explicit files first, then the rest of run/); exit code of
    the gate on anything but PASS, after printing its report and one STOP line"""
    legs = ",".join(inp.rsplit(".", 1)[0] for _, prog, inp, *_ in STEPS if prog == "optic")
    files = ",".join(["OPTIC.nc"] + [f"{int(c[0]):04d}_{int(c[1]):04d}-linopt.out" for c in LIN_COMP])
    return (f"mkdir -p cmp && {PY} -I ../{GATE} --require-nc --json cmp/nan_gate.json run/{{{legs}}}_{{{files}}} run "
            "> cmp/NAN_GATE.txt 2>&1; rc=$?; cat cmp/NAN_GATE.txt; if [ $rc -ne 0 ]; then echo \"STOP V4-C: optic "
            "NaN/Inf gate exit $rc (3 = NaN/Inf/overflow or a missing file: the BAD lines above name each one; "
            "2 = no optic output; 4 = an OPTIC.nc could not be read); no V4-C comparison was run, cmp/V4C_VERDICT "
            "not written (validation/v4/SA_SO4/GUARD_20261126.md)\"; exit $rc; fi")


def nscf_converged(text):
    """Non-SCF runs (iscf < 0, DDK) print no '=>converged.'; they end with the YAML line
    'convergence: {..., residm: X, ...}'. Converged when the last residm <= tolwfr echoed in the .abo."""
    r = re.findall(r"^convergence: \{[^}]*residm:\s*([-+0-9.Ee]+)", text, re.M)
    t = re.findall(r"^\s+tolwfr\s+([-+0-9.Ee]+)\s*$", text, re.M)
    if not r or not t or float(t[-1]) <= 0:
        return False
    return float(r[-1]) <= float(t[-1]) * (1 + 1e-9)


def check_nscf_copy():
    """On the Pi: nscf_converged above must be the text scripts/make_inputs.py writes into every abinit_restart.py
    (the project's NSCF rule). Skipped where make_inputs.py is absent (s3)."""
    import inspect
    src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "scripts", "make_inputs.py")
    if os.path.exists(src) and inspect.getsource(nscf_converged) not in open(src).read():
        sys.exit("nscf_converged differs from the copy in scripts/make_inputs.py (ABINIT_RESTART_PY); fix v4_sa_so4.py")


def converged(step, run=None):
    inp = {s[0]: s[2] for s in STEPS}[step]
    run = run or f"{WD}/run"
    stem = inp.rsplit(".", 1)[0]
    abos = glob.glob(os.path.join(run, stem + ".abo*"))
    if not abos:
        return False, f"no {stem}.abo* in {run}"
    abo = max(abos, key=os.path.getmtime)
    name = os.path.basename(abo)
    pin = os.path.join(run, inp)
    if os.path.exists(pin) and os.path.getmtime(abo) < os.path.getmtime(pin):
        return False, f"{name} is older than {inp}: no output of the current run"
    text = open(abo, errors="ignore").read()
    if "Calculation completed." not in text:
        return False, f"{name}: no 'Calculation completed.'"
    r = re.findall(r"^convergence: \{[^}]*residm:\s*([-+0-9.Ee]+)", text, re.M)
    t = re.findall(r"^\s+tolwfr\s+([-+0-9.Ee]+)\s*$", text, re.M)
    ok = nscf_converged(text)
    return ok, f"{name}: last residm {r[-1] if r else '-'} {'<=' if ok else 'NOT <='} tolwfr {t[-1] if t else '-'}"


def jobs(out):
    check_nscf_copy()
    os.makedirs(out, exist_ok=True)
    order = []
    for step, prog, inp, deps, ranks, tmo, est, mem in STEPS:
        cpu_log = (f"mkdir -p run && echo \"$(date -u +%FT%TZ) {inp} $(grep -m1 'model name' /proc/cpuinfo | "
                   f"cut -d: -f2) host=$(hostname)\" >> run/cpu_model.log")
        succ = f"grep -q 'Calculation completed' run/{inp}.log"
        if step in CONV_RULE:
            succ += f" && /usr/bin/python3 -I ../v4_sa_so4.py converged {step}"
        job = {"job_id": jid(step), "env": "abinit", "cores": CORES, "ranks": ranks, "threads": 1, "workdir": WD,
               "commands": [f"{cpu_log} && bash ../step.sh {prog} {inp} run"],
               "depends_on": [jid(d) for d in deps], "restartable": False, "rerun_on_interrupt": True,
               "timeout_h": float(tmo), "success_if": succ,
               "note": (f"V4 SA_SO4 step {step} ({prog} {inp}, {ranks} ranks): route A3 at 6 x nocc (nband 2008 = 1824 "
                        "+ 184) and the V4-C legs at nb_ref 504 = 456 + 48 (reports/V4_PLAN_DRAFT_2026-11-17.md §3, §5). "
                        "Inputs validation/v4/SA_SO4/inputs (make_v4_legs.py). "
                        f"est. {est} on c2d-standard-32, peak {mem} in total. "
                        + ("success_if also needs the last YAML residm <= tolwfr in the newest .abo "
                           "(nscf_converged, as abinit_restart.py). " if step in CONV_RULE else "")
                        + "validation/v4/SA_SO4/v4_sa_so4.py")}
        with open(os.path.join(out, jid(step) + ".json"), "w") as f:
            json.dump(job, f, indent=1)
        order.append(jid(step))
    step, script, deps, tmo, est, mem = CMP
    job = {"job_id": jid(step), "env": "py", "cores": 1, "ranks": 0, "threads": 1, "workdir": WD,
           "commands": [gate_command(), f"bash ../{script} {NBS_REF} {PROD}"], "depends_on": [jid(d) for d in deps],
           "restartable": False, "rerun_on_interrupt": True, "timeout_h": float(tmo),
           "success_if": ["grep -q '^OPTIC_NAN_CHECK PASS' cmp/NAN_GATE.txt", "test -s cmp/V4C_VERDICT.json"],
           "note": (f"step 0: optic NaN/Inf gate ({GATE}, --require-nc) on the {len(optic_outputs())} outputs of the five "
                    "optic legs and run/; anything but PASS fails the job here, naming each bad file, with no verdict "
                    "(26 Nov 2026 guard, GUARD_20261126.md). step 1: V4-C comparisons (run_cmp_v4c.sh: eig_check.py, "
                    "v4c_compare.py, cmp_routes.py optic; limits fixed before any result: draft §5, the approved 14 Nov "
                    f"limits); est. {est}, {mem}. validation/v4/SA_SO4/v4_sa_so4.py")}
    with open(os.path.join(out, jid(step) + ".json"), "w") as f:
        json.dump(job, f, indent=1)
    order.append(jid(step))
    with open(os.path.join(out, "ORDER.txt"), "w") as f:
        f.write("\n".join(order) + "\n")
    print("\n".join(order))


def sh(cmd):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    return r.returncode, (r.stdout + r.stderr).strip()


def md5(path):
    rc, out = sh(f"md5sum {path}")
    return out.split()[0] if rc == 0 else None


def queue_states():
    rc, out = sh("sulfa-queue status --json")
    try:
        return {k: v.get("state") for k, v in json.loads(out).items()}
    except (json.JSONDecodeError, AttributeError):
        return {}


def preflight():
    bad = []

    def check(ok, what):
        print(("ok   " if ok else "FAIL ") + what)
        if not ok:
            bad.append(what)
    # inputs and scripts: md5 against the records made on the Pi
    rec = {}
    for line in open(f"{WD}/INPUTS_MD5.txt"):          # the inputs block, up to "# sources" (make_v4_legs.py)
        if line.startswith("# sources"):
            break
        if line.strip() and not line.startswith("#"):
            m, n = line.split()
            rec[n] = m
    for step, prog, inp, *_ in STEPS:
        check(md5(f"{WD}/inputs/{inp}") == rec.get(inp), f"input {inp} md5 = INPUTS_MD5.txt")
        if prog == "optic":                                # NaN guard (26 Nov 2026)
            n = open(f"{WD}/inputs/{inp}").read().count(f" scissor    = {SCISSOR_GUARD},\n")
            check(n == 1, f"input {inp} scissor = {SCISSOR_GUARD} Ha (NaN guard)")
    srec = dict(reversed(line.split()) for line in open(SCRIPTS_MD5) if line.strip())
    for s in SCRIPTS:
        check(md5(f"{B}/{s}") == srec.get(s), f"script {s} md5 = SCRIPTS_MD5_SA_SO4.txt")
    jrec = dict(reversed(line.split()) for line in open(f"{WD}/JOBS_MD5.txt") if line.strip())
    for j in ids():
        p = f"{WD}/jobs/{j}.json"
        check(md5(p) == jrec.get(f"{j}.json"), f"job {j}.json md5 = JOBS_MD5.txt")
        rc, out = sh(f"sulfa-queue validate {p}")
        check(rc == 0, f"sulfa-queue validate {j}.json ({out.splitlines()[-1] if out else ''})")
    # the NaN gate of the cmp job (step 0): env py must read OPTIC.nc (h5py), and the staged gate must catch a NaN
    rc, out = sh(f"{PY} -I -c 'import numpy, h5py; print(numpy.__version__, h5py.__version__)'")
    check(rc == 0, f"env py numpy + h5py for the NaN gate ({out.splitlines()[-1] if out else ''})")
    import tempfile
    with tempfile.TemporaryDirectory() as t:
        for name, row in (("ok", "0.01 1.5 0.0"), ("bad", "0.01 NaN 0.0")):
            with open(f"{t}/{name}_0001_0001-linopt.out", "w") as f:
                f.write(f"# synthetic\n{row}\n")
        rc_ok, _ = sh(f"{PY} -I {B}/{GATE} {t}/ok_0001_0001-linopt.out")
        rc_bad, _ = sh(f"{PY} -I {B}/{GATE} {t}/bad_0001_0001-linopt.out")
    check((rc_ok, rc_bad) == (0, 3), f"NaN gate self-check: clean file exit {rc_ok} (0), NaN file exit {rc_bad} (3)")
    # binaries and pseudopotentials
    check(md5("/data/miniforge3/envs/abinit/bin/abinit") == ABINIT_MD5, "abinit binary md5 be6b0e90")
    check(md5("/data/miniforge3/envs/abinit/bin/optic") == OPTIC_MD5, "optic binary md5 10911fdf")
    for n, m in PSEUDO_MD5.items():
        check(md5(f"{PSPDIR}/{n}") == m, f"pseudo {n} md5")
    # links in run/ to the production files (dangling until the NSCF has written them)
    for n in LINKS:
        p = f"{WD}/run/{n}"
        check(os.path.islink(p) and os.readlink(p) == f"{PROD}/{n}", f"run/{n} -> {PROD}/{n}")
    # the production chain: the NSCF job must be in the queue (the legs depend on it)
    st = queue_states()
    check(NSCF_JOB in st, f"{NSCF_JOB} is a queue job (state {st.get(NSCF_JOB)})")
    clash = [j for j in ids() if j in st]
    check(not clash, f"no V4 job id in the queue yet ({clash or 'none'})")
    # machine: memory, swap, disk, cores
    mem = int(open("/proc/meminfo").read().split("MemTotal:")[1].split()[0]) / 2**20
    check(mem > 120, f"MemTotal {mem:.1f} GiB (c2d-standard-32: ~126; t2d-standard-8: 31.3 is too small)")
    rc, out = sh("swapon --show=SIZE --noheadings --bytes")
    sw = sum(int(x) for x in out.split()) / 2**30 if rc == 0 and out else 0.0
    check(sw >= 60, f"swap {sw:.0f} GiB (64 GiB swapfile: backstop for the A3 and DDK peaks)")
    s = os.statvfs("/data")
    free = s.f_bavail * s.f_frsize / 1e9
    check(free >= MIN_FREE_GB, f"/data free {free:.0f} GB >= {MIN_FREE_GB:.0f}")
    rc, out = sh("lscpu -p=CORE | grep -v '^#' | sort -u | wc -l")
    check(out.strip() == str(CORES), f"physical cores {out.strip()} (= CORES {CORES}; c2d-standard-32: 16)")
    print("PREFLIGHT_OK" if not bad else f"PREFLIGHT_FAIL ({len(bad)})")
    return not bad


def submit(yes):
    order = [x.strip() for x in open(f"{WD}/jobs/ORDER.txt") if x.strip()]
    assert order == ids(), "ORDER.txt differs from this script's job list"
    if yes and not preflight():
        sys.exit("submit: preflight failed; nothing submitted")
    for j in order:
        cmd = f"sulfa-queue submit {WD}/jobs/{j}.json"
        if not yes:
            print("dry run:", cmd)
            continue
        rc, out = sh(cmd)
        print(out)
        if rc != 0:
            sys.exit(f"submit stopped at {j} (rc {rc}); the jobs before it are queued")


def progress():
    st = queue_states()
    for j in [NSCF_JOB] + ids():
        line = f"{j:34s} {st.get(j, '-')}"
        step = j[len(PREFIX):] if j.startswith(PREFIX) else None
        inp = {s[0]: s[2] for s in STEPS}.get(step)
        t = f"{WD}/run/{inp}.time" if inp else None
        if t and os.path.exists(t):
            txt = open(t).read()
            w = re.search(r"Elapsed \(wall clock\) time.*: (\S+)", txt)
            r = re.search(r"Maximum resident set size \(kbytes\): (\d+)", txt)
            line += f"  wall {w.group(1) if w else '-'}  maxRSS/rank {int(r.group(1)) / 2**20 if r else 0:.1f} GiB"
        print(line)
    for c in ("df -h /data | tail -1", "free -g | sed -n 2,3p"):
        print(sh(c)[1])


def main():
    a = sys.argv[1:]
    if a[:1] == ["jobs"] and len(a) == 2:
        jobs(a[1])
    elif a == ["preflight"]:
        sys.exit(0 if preflight() else 1)
    elif a[:1] == ["submit"] and a[1:] in ([], ["--yes"]):
        submit(a[1:] == ["--yes"])
    elif a == ["progress"]:
        progress()
    elif a[:1] == ["converged"] and len(a) == 2 and a[1] in CONV_RULE:
        ok, why = converged(a[1])
        print(why)
        sys.exit(0 if ok else 1)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
