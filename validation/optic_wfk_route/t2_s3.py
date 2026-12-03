#!/usr/bin/env python3
"""D2 test T2 on snlo-s3 (gcp-skdt-2), plan reports/PLAN_2026-11-16_decisions.md §2 S1-6 / §6 / §7.5: production-size
KDP_a, the reference DFPT chain R and the routes A1-A4, every ABINIT input on ngfft 96 96 96 (Anantha's 15 Nov
choice, option (b)), split into ONE QUEUE JOB PER STEP so that a Spot stop costs only the step it hits (the 15 Nov
r1 layout was one 15-step job). Inputs: T2_KDP_a_g96/inputs (make_t2_inputs.py on systems/KDP_a_Fdd2/03_abinit_optics
+ add_ngfft.py 96; md5 in T2_KDP_a_g96/INPUTS_MD5.txt). Runbook: T2_RUNBOOK_s3.md.

  python3 t2_s3.py jobs OUTDIR            # on the Pi: OUTDIR/<job_id>.json (21 files) + ORDER.txt
  python3 t2_s3.py preflight [--cpu-validated]
                                          # on s3: inputs/scripts/binaries/pseudos md5, job JSONs validate, queue idle,
                                          # memory, swap, /data grown to 700 GB with >= 300 GB free (disk option (a),
                                          # the lead's decision 16 Nov), fresh run/ dir, CPU model.
                                          # Last line PREFLIGHT_OK or PREFLIGHT_FAIL
  python3 t2_s3.py submit [--yes [--cpu-validated]]
                                          # on s3: sulfa-queue submit of the 21 jobs in ORDER (dry run without --yes).
                                          # --yes runs preflight first and submits nothing unless it ends PREFLIGHT_OK
  python3 t2_s3.py progress               # on s3: queue state, wall and peak RSS per finished step, disk, memory, swap
  python3 t2_s3.py converged STEP [--dir RUNDIR]
                                          # gs | nscf_ibz | nscf_fullbz: exit 0 only if the newest RUNDIR/<step>.abo*
                                          # (not older than RUNDIR/<step>.abi) has "Calculation completed." and is
                                          # converged: gs "=>converged." (tolvrs), nscf last YAML residm <= tolwfr
                                          # (nscf_converged, as abinit_restart.py). Part of those steps' success_if.
  PY t2_s3.py spread FILE [NBS]           # on s3 with the py env (h5py): largest eigenvalue spread within a star, as
                                          # starspread.py, also for *_EIG.nc / *_GSR.nc ('Eigenvalues'); early check
                                          # after nscf_fullbz (PY=/data/miniforge3/envs/py/bin/python)

Layout: 6 MPI ranks (one per physical core of the 12-vCPU N2; as V2), env abinit (ABINIT/optic 10.0.3), whole-machine
jobs, so they run one at a time in submission order; the comparison job runs in env py on 1 core. Every step is
rerun_on_interrupt (a stopped step reruns from scratch; its inputs are outputs of finished steps, never overwritten).
A step whose success_if fails is 'failed' and its dependents stay 'blocked' (sulfa_runner.py).
"""
import glob
import json
import os
import re
import subprocess
import sys

B = "/data/runs/validation/optic_wfk_route"
WD = f"{B}/T2_KDP_a_g96"
JOBS = f"{WD}/jobs_s3"
PREFIX = "D2-T2g96-KDP_a-"
RANKS = 6
ABINIT_MD5 = "be6b0e900d8b60270cb2c0eaffdc0d72"   # ABINIT 10.0.3 conda build (RESULT.md, validation/n2_20261116)
OPTIC_MD5 = "10911fdf43db8a49768fc15476d34eae"
PSEUDO_MD5 = {"H.psp8": "20698c48a21fe3532638b4d685fd1c8b", "O.psp8": "abbcf0645b4a6d69360cd16bcad3e730",
              "P.psp8": "35592df3bc13b6b759c1537803003316", "K-sp.psp8": "9b4846a554d2721f6419834272679039"}
PSPDIR = "/data/pseudo/dojo_nc_pbe_standard"     # ABI_PSPDIR of the runner (job_env)
CPU_OK = "Intel(R) Xeon(R) CPU @ 2.80GHz"        # Cascade Lake, the platform validated on s3 (validation/n2_20261116)
# Disk option (a), the lead's decision 16 Nov: /data grown 600 -> 700 GB (tools/gcp_vm.py SLOTS s3 data_gb 700). T2 writes
# ~272 GB (T2_RUNBOOK_s3.md §3); 300 = 272 + the runner's min_free 10 + margin. ext4 on 600 GiB shows 589.5 GiB, on
# 700 GiB ~688 GiB, so a size >= 680 GiB means the grow (Google + resize2fs) is done.
MIN_FREE_GB, DATA_MIN_GIB = 300.0, 680
# success_if convergence rule per step (converged()): the GS SCF (tolvrs 1e-18) and the two NSCF (tolwfr 1e-20)
CONV_RULE = {"gs": "scf", "nscf_ibz": "nscf", "nscf_fullbz": "nscf"}

# (step, program, input, dependencies, timeout_h (cumulative over reruns), estimate on 6 n2 cores, peak memory total)
# Estimates: T2_RUNBOOK_s3.md "Steps" (archived v1 production times on 16 c2d ranks x k per rank x 1.62 n2/c2d;
# T1 msi times and peaks scaled by the data size; ABINIT's own estimates; a1/a2 keep the dipoles/vmat on every rank,
# ~50-60 GB on 6 ranks, verifiers 16 Nov). Order: R chain and the IBZ routes first, then the R optics (after optic_R
# the R 1WF files are read by nothing else), then A4 (the double-precision control).
STEPS = [
    ("gs", "abinit", "gs.abi", [], 2, "0.3-0.4 h", "<= 5 GB"),
    ("nscf_ibz", "abinit", "nscf_ibz.abi", ["gs"], 12, "4.3-5.3 h", "7-18 GB"),
    ("a1", "abinit", "a1.abi", ["nscf_ibz"], 4, "0.8-1.4 h", "~50-60 GB"),
    ("a3", "abinit", "a3.abi", ["nscf_ibz"], 2, "0.2-0.35 h", "<= 11 GB"),
    ("a4_fullbz", "abinit", "a4_fullbz.abi", ["nscf_ibz"], 2, "0.1-0.3 h", "<= 6 GB"),
    ("nscf_fullbz", "abinit", "nscf_fullbz.abi", ["gs", "nscf_ibz"], 9, "1.0-3.7 h", "29-46 GB"),
    ("a2", "abinit", "a2.abi", ["nscf_fullbz"], 4, "0.8-1.3 h", "~50-60 GB"),
    ("ddk_x", "abinit", "ddk_x.abi", ["nscf_fullbz"], 4, "0.85-1.2 h", "88-113 GB"),
    ("ddk_y", "abinit", "ddk_y.abi", ["nscf_fullbz"], 4, "0.85-1.2 h", "88-113 GB"),
    ("ddk_z", "abinit", "ddk_z.abi", ["nscf_fullbz"], 4, "0.85-1.2 h", "88-113 GB"),
    ("optic_R", "optic", "optic_R.in", ["nscf_fullbz", "ddk_x", "ddk_y", "ddk_z"], 4, "0.8-1.2 h", "25-29 GB"),
    ("optic_R_evk", "optic", "optic_R_evk.in", ["nscf_fullbz", "ddk_x", "ddk_y", "ddk_z"], 4, "0.8-1.0 h", "25-29 GB"),
    ("optic_A1", "optic", "optic_A1.in", ["a1"], 4, "0.8-1.0 h", "25-29 GB"),
    ("optic_A2", "optic", "optic_A2.in", ["nscf_fullbz", "a2"], 4, "0.8-1.0 h", "25-29 GB"),
    ("optic_R_lin", "optic", "optic_R_lin.in", ["nscf_fullbz", "ddk_x", "ddk_y", "ddk_z"], 2, "0.15-0.3 h", "25-29 GB"),
    ("optic_A3_lin", "optic", "optic_A3_lin.in", ["nscf_ibz", "a3"], 2, "0.05-0.1 h", "<= 7 GB"),
    ("a4_ddk_x", "abinit", "a4_ddk_x.abi", ["a4_fullbz"], 4, "0.85-1.2 h", "88-113 GB"),
    ("a4_ddk_y", "abinit", "a4_ddk_y.abi", ["a4_fullbz"], 4, "0.85-1.2 h", "88-113 GB"),
    ("a4_ddk_z", "abinit", "a4_ddk_z.abi", ["a4_fullbz"], 4, "0.85-1.2 h", "88-113 GB"),
    ("optic_A4", "optic", "optic_A4.in", ["a4_fullbz", "a4_ddk_x", "a4_ddk_y", "a4_ddk_z"], 4, "0.8-1.2 h", "25-29 GB"),
]
# cmp: cmp_routes.py evk --match (A1 vs R, A4 vs R) loops over ~440^2 x 216 degenerate-group pairs per pair of files
# in Python, so the comparison job takes ~1.3-2 h (verifiers, 16 Nov); timeout 6 h.
CMP = ("cmp", "run_cmp_t2.sh", [s[0] for s in STEPS], 6, "1.3-2 h", "<= 12 GB")
SCRIPTS = ["step.sh", "run_cmp_t2.sh", "cmp_routes.py", "starspread.py", "t2_verdict.py", "t2_s3.py"]


def jid(step):
    return PREFIX + step


def ids():
    return [jid(s[0]) for s in STEPS] + [jid(CMP[0])]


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
    src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "scripts", "make_inputs.py")
    if os.path.exists(src) and inspect.getsource(nscf_converged) not in open(src).read():
        sys.exit("nscf_converged differs from the copy in scripts/make_inputs.py (ABINIT_RESTART_PY); fix t2_s3.py")


def converged(step, run=None):
    """(ok, reason): the newest run/<stem>.abo* of STEP (not older than run/<input>, which step.sh copies in fresh on
    every run, so a stale .abo of an interrupted run never counts) is complete and converged by CONV_RULE[step]."""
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
    if CONV_RULE[step] == "scf":
        lines = [x.strip() for x in text.splitlines() if "=>converged." in x]
        return (True, f"{name}: {lines[-1]}") if lines else (False, f"{name}: completed, no '=>converged.' (nstep hit)")
    r = re.findall(r"^convergence: \{[^}]*residm:\s*([-+0-9.Ee]+)", text, re.M)
    t = re.findall(r"^\s+tolwfr\s+([-+0-9.Ee]+)\s*$", text, re.M)
    ok = nscf_converged(text)
    return ok, f"{name}: last residm {r[-1] if r else '-'} {'<=' if ok else 'NOT <='} tolwfr {t[-1] if t else '-'}"


def jobs(out):
    check_nscf_copy()
    os.makedirs(out, exist_ok=True)
    order = []
    for step, prog, inp, deps, tmo, est, mem in STEPS:
        cpu_log = (f"mkdir -p run && echo \"$(date -u +%FT%TZ) {inp} $(grep -m1 'model name' /proc/cpuinfo | "
                   f"cut -d: -f2) host=$(hostname)\" >> run/cpu_model.log")
        succ = f"grep -q 'Calculation completed' run/{inp}.log"
        if step in CONV_RULE:
            # the runner runs success_if in the workdir (WD) with PATH /usr/bin etc.; t2_s3.py sits in WD/..
            succ += f" && /usr/bin/python3 -I ../t2_s3.py converged {step}"
        job = {"job_id": jid(step), "env": "abinit", "cores": RANKS, "ranks": RANKS, "threads": 1, "workdir": WD,
               "commands": [f"{cpu_log} && bash ../step.sh {prog} {inp} run"],
               "depends_on": [jid(d) for d in deps], "restartable": False, "rerun_on_interrupt": True,
               "timeout_h": float(tmo), "success_if": succ,
               "note": (f"D2 test T2 step {step} ({prog} {inp}), production-size KDP_a (k 6x6x6, nband 484 = 440 + 44, "
                        "ecut 42, tolwfr 1e-20, scissor 0.0680757 Ha), ngfft 96 96 96 in every ABINIT input (Anantha 15 Nov, "
                        "option (b); eigenvalue limit 1e-10 Ha kept). Inputs validation/optic_wfk_route/T2_KDP_a_g96/inputs "
                        "(make_t2_inputs.py + add_ngfft.py 96). One job per step (plan 16 Nov §6); "
                        f"est. {est} on 6 n2 cores, peak {mem} (T2_RUNBOOK_s3.md). "
                        + ({"scf": "success_if also needs '=>converged.' (tolvrs) in the newest .abo. ",
                            "nscf": "success_if also needs the last YAML residm <= tolwfr in the newest .abo "
                                    "(nscf_converged, as abinit_restart.py). "}.get(CONV_RULE.get(step), ""))
                        + "validation/optic_wfk_route/t2_s3.py")}
        with open(os.path.join(out, jid(step) + ".json"), "w") as f:
            json.dump(job, f, indent=1)
        order.append(jid(step))
    step, script, deps, tmo, est, mem = CMP
    job = {"job_id": jid(step), "env": "py", "cores": 1, "ranks": 0, "threads": 1, "workdir": WD,
           "commands": [f"bash ../{script}"], "depends_on": [jid(d) for d in deps], "restartable": False,
           "rerun_on_interrupt": True, "timeout_h": float(tmo), "success_if": "test -s cmp/T2_VERDICT.json",
           "note": ("D2 test T2 comparisons (run_cmp_t2.sh: cmp_routes.py with nband_sum 440, starspread.py, "
                    "t2_verdict.py against the limits approved 14 Nov with Anantha's 15 Nov option (b)); "
                    f"est. {est}, {mem}. validation/optic_wfk_route/t2_s3.py")}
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
    rc, out = sh(f"md5sum < '{path}'")
    return out.split()[0] if rc == 0 and out else None


def queue_states():
    rc, out = sh("sulfa-queue status --json")
    try:
        return {j: s.get("state") for j, s in json.loads(out).items()}
    except (ValueError, AttributeError):
        return None


def preflight(cpu_validated=False):
    bad = []

    def check(ok, what):
        print(("OK   " if ok else "FAIL ") + what)
        if not ok:
            bad.append(what)
    rc, out = sh(f"cd {WD}/inputs && md5sum -c --quiet ../INPUTS_MD5.txt && wc -l < ../INPUTS_MD5.txt && ls | wc -l")
    check(rc == 0 and out.split()[-2:] == ["21", "21"], f"inputs md5 = INPUTS_MD5.txt (21 files, none extra): {' '.join(out.split())[-200:]}")
    rc, out = sh(f"cd {B} && md5sum -c --quiet T2_KDP_a_g96/SCRIPTS_MD5.txt")
    check(rc == 0, "scripts md5 = SCRIPTS_MD5.txt (" + ", ".join(SCRIPTS) + ")" + ("" if rc == 0 else ": " + out[-300:]))
    a, o = md5("/data/miniforge3/envs/abinit/bin/abinit"), md5("/data/miniforge3/envs/abinit/bin/optic")
    check((a, o) == (ABINIT_MD5, OPTIC_MD5), f"abinit/optic 10.0.3 md5 {a and a[:8]}/{o and o[:8]} "
                                               f"(want {ABINIT_MD5[:8]}/{OPTIC_MD5[:8]})")
    got = {p: md5(f"{PSPDIR}/{p}") for p in PSEUDO_MD5}
    check(got == PSEUDO_MD5, f"pseudopotentials H/O/P/K-sp md5 = envs/get_pseudos.sh ({PSPDIR})")
    for j in ids():
        rc, out = sh(f"sulfa-queue validate {JOBS}/{j}.json")
        check(rc == 0, f"sulfa-queue validate {j}.json" + ("" if rc == 0 else ": " + out[-300:]))
    st = queue_states()
    check(st is not None, "sulfa-queue status --json readable")
    st = st or {}
    there = [j for j in st if j.startswith(PREFIX)]
    check(not there, "no D2-T2 job in the queue yet" + (f" (found {there})" if there else ""))
    busy = [j for j, s in st.items() if s in ("running", "queued", "blocked")]
    check(not busy, "queue idle: no running/queued job" + (f" (found {busy})" if busy else "")
          + f"; SA_NO3-ab_ddk_z {st.get('SA_NO3-ab_ddk_z', 'absent')}")
    rc, out = sh("pgrep -c -x 'abinit|optic' || true")
    check(out.strip() in ("", "0"), f"no abinit/optic process ({out.strip() or 0})")
    rc, out = sh("awk '/MemTotal/{print $2}' /proc/meminfo")
    check(int(out) * 1024 >= 120e9, f"MemTotal {int(out) * 1024 / 1e9:.1f} GB >= 120 (DDK planning peak 106-113 GB + OS; "
                                    "a1/a2 ~50-60 GB)")
    rc, out = sh("swapon --show=NAME --noheadings")
    check("/data/swapfile" in out, f"swap active: {out or 'none'} (backstop above the DDK estimate)")
    rc, out = sh("df -B1 --output=size,avail /data | tail -n 1")
    size, avail = (int(x) for x in out.split())
    check(size >= DATA_MIN_GIB * 2**30 and avail >= MIN_FREE_GB * 1e9,
          f"/data grown to 700 GB (disk option (a)): size {size / 2**30:.1f} GiB >= {DATA_MIN_GIB} and free "
          f"{avail / 1e9:.1f} GB >= {MIN_FREE_GB:.0f} (T2 writes ~272 GB; runner min_free 10; ABINIT hangs on a full disk)")
    rc, out = sh(f"ls -A {WD}/run 2>/dev/null | head -3")
    check(not out, f"fresh start: {WD}/run absent or empty" + (f" (found {out.split()})" if out else ""))
    rc, out = sh("grep -m1 'model name' /proc/cpuinfo | cut -d: -f2")
    cpu = out.strip()
    check(cpu == CPU_OK or cpu_validated, f"CPU '{cpu}'" + ("" if cpu == CPU_OK else
          f" is not the validated '{CPU_OK}': run vm/validate/run_all.sh first, then --cpu-validated"))
    print("PREFLIGHT_OK" if not bad else f"PREFLIGHT_FAIL ({len(bad)})")
    return not bad


def submit(yes, cpu_validated=False):
    """--yes: preflight first; nothing is submitted unless it ends PREFLIGHT_OK. Stops at the first failed submit."""
    if yes and not preflight(cpu_validated):
        sys.exit("submit refused: preflight did not end PREFLIGHT_OK; nothing submitted")
    done = []
    for j in ids():
        print(("" if yes else "dry run: ") + f"sulfa-queue submit {JOBS}/{j}.json")
        if yes:
            r = subprocess.run(["sulfa-queue", "submit", f"{JOBS}/{j}.json"])
            if r.returncode != 0:
                sys.exit(f"sulfa-queue submit {j}.json failed (rc {r.returncode}); submitted before it: "
                         f"{len(done)} of {len(ids())} ({', '.join(done) or 'none'}); stop and report")
            done.append(j)
    if not yes:
        print("dry run: add --yes to submit (it runs preflight first and submits only after PREFLIGHT_OK)")


def progress():
    st = queue_states() or {}
    run = f"{WD}/run"
    for step, prog, inp, *_ in STEPS + [(CMP[0], "", "")]:
        t = f"{run}/{inp}.time"
        wall = rss = ""
        if inp and os.path.exists(t):
            for line in open(t):
                if "Elapsed (wall" in line:
                    wall = line.split()[-1]
                if "Maximum resident" in line:
                    rss = f"{int(line.split()[-1]) / 1e6:.2f} GB/rank"
        print(f"{jid(step):34s} {st.get(jid(step), '-'):10s} {wall:>10s} {rss}")
    print(sh("df -h /data | tail -n 1; free -g | sed -n 1,3p; tail -n 3 " + f"{run}/cpu_model.log 2>/dev/null")[1])


def spread(path, nbs=440):
    import h5py
    import numpy as np
    f = h5py.File(path, "r")
    e = f["eigenvalues" if "eigenvalues" in f else "Eigenvalues"][0][:, :nbs]
    used, stars = set(), []
    for i in range(len(e)):
        if i in used:
            continue
        s = [j for j in range(len(e)) if j not in used and np.abs(e[j] - e[i]).max() < 1e-6]
        used |= set(s)
        stars.append(s)
    print(f"{path}: nk {len(e)}, stars {len(stars)}, max eigenvalue spread within a star (bands <= {nbs}) "
          f"{max(np.ptp(e[s], axis=0).max() for s in stars):.2e} Ha")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["jobs"] and len(a) == 2:
        jobs(a[1])
    elif a[:1] == ["preflight"] and a[1:] in ([], ["--cpu-validated"]):
        sys.exit(0 if preflight("--cpu-validated" in a) else 1)
    elif a[:1] == ["submit"] and a[1:] in ([], ["--yes"], ["--yes", "--cpu-validated"]):
        submit("--yes" in a, "--cpu-validated" in a)
    elif a == ["progress"]:
        progress()
    elif a[:1] == ["converged"] and len(a) in (2, 4) and a[1] in CONV_RULE and (len(a) == 2 or a[2] == "--dir"):
        ok, why = converged(a[1], a[3] if len(a) == 4 else None)
        print(("CONVERGED " if ok else "NOT_CONVERGED ") + why)
        sys.exit(0 if ok else 1)
    elif a[:1] == ["spread"] and len(a) in (2, 3):
        spread(a[1], int(a[2]) if len(a) == 3 else 440)
    else:
        sys.exit(__doc__)
