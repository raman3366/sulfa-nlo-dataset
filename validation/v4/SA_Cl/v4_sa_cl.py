#!/usr/bin/env python3
"""V4 SA_Cl on snlo-s3 (gcp-skdt-2, c2d-standard-32 = 16 C2D cores, 128 GiB since 18 Nov; designed on c2d-highmem-8 =
4 C2D cores, 64 GiB): the production A3 step and the V4-C
acceptance legs (reports/V4_PLAN_DRAFT_2026-11-17.md §3, §5; RUNBOOK.md here). One queue job per step, as T2
(validation/optic_wfk_route/t2_s3.py), so a Spot stop costs only the step it hits. The GS and the IBZ NSCF are NOT made
here: they are vm/submit_system.py jobs SA_Cl@nb6-ab_gs and SA_Cl@nb6-ab_nscf_ibz (work copy
/data/runs/conv/nb6/SA_Cl, inputs stage_v4/nb6/SA_Cl); every job below waits for SA_Cl@nb6-ab_nscf_ibz.

  python3 v4_sa_cl.py jobs OUTDIR        # on the Pi: OUTDIR/<job_id>.json (14 files) + ORDER.txt
  python3 v4_sa_cl.py preflight          # on s3: inputs/scripts/binaries/pseudos md5, job JSONs validate, links,
                                         # memory, swap, disk. Last line PREFLIGHT_OK or PREFLIGHT_FAIL
  python3 v4_sa_cl.py submit [--yes]     # on s3: sulfa-queue submit in ORDER (dry run without --yes); --yes runs
                                         # preflight first and submits nothing unless it ends PREFLIGHT_OK. Refused
                                         # unless SA_Cl@nb6-ab_nscf_ibz is a queue job (depends_on must exist)
  python3 v4_sa_cl.py progress           # on s3: states, wall and peak RSS per finished step, disk, memory, swap
  python3 v4_sa_cl.py converged STEP     # c1 | r_nscf: exit 0 only if the newest run/<stem>.abo* (not older than
                                         # run/<input>) has "Calculation completed." and its last YAML residm <= tolwfr

Layout on s3: /data/runs/v4/{step.sh, v4_sa_cl.py, v4c_compare.py, run_cmp_v4c.sh, cmp_routes.py, starspread.py}
and /data/runs/v4/SA_Cl/{inputs/, run/, cmp/, jobs/}. run/ holds symlinks to the production files the legs read
(nscf_ibzo_WFK, nscf_ibzo_GSR.nc, nscf_ibzo_EIG.nc, gso_DEN in the work copy); every step writes its outputs into run/
with its own prefix (a3o, c1o, a3refo, a1refo, rnscfo, r_ddk_?o) and never writes a production file.
Every job takes the whole machine (cores = CORES), so they run one at a time in submission order (the runner does not
backfill); MPI ranks per step below (3 for the 9 IBZ k-points: k blocks 3+3+3, the same wall as 4 ranks with less
memory; 4 for the 11 half-BZ / 20 full-BZ k-points). Every step is rerun_on_interrupt (a stopped step reruns from
scratch; its inputs are outputs of finished steps, never overwritten). A step whose success_if fails is 'failed' and its
dependents stay 'blocked' (sulfa_runner.py).
"""
import glob
import json
import os
import re
import subprocess
import sys

B = "/data/runs/v4"
WD = f"{B}/SA_Cl"
PROD = "/data/runs/conv/nb6/SA_Cl/03_abinit_optics"
NSCF_JOB = "SA_Cl@nb6-ab_nscf_ibz"
PREFIX = "V4-SA_Cl-"
# 18 Nov 2026 (RUNBOOK §4 option Q, lead's decision under COMPUTE_POLICY): s3 resized c2d-highmem-8 -> c2d-standard-32
# (16 C2D cores, 128 GiB). Whole-machine jobs keep running one at a time (three 38-52 GB DDKs side by side would
# exceed 128 GiB); the ranks per step and every estimate below are unchanged (made for 4 cores). Was CORES = 4.
CORES = 16
ABINIT_MD5 = "be6b0e900d8b60270cb2c0eaffdc0d72"   # ABINIT 10.0.3 conda build (validation/c2d_s3_20261117/RESULT.md)
OPTIC_MD5 = "10911fdf43db8a49768fc15476d34eae"    # optic of the same build (t2_s3.py)
PSPDIR = "/data/pseudo/dojo_nc_pbe_standard"
PSEUDO_MD5 = {"H.psp8": "20698c48a21fe3532638b4d685fd1c8b", "C.psp8": "8af239e6261c16367070328997070877",
              "N.psp8": "01bdf84d59ae6bc236a02b05a98ec0f5", "O.psp8": "abbcf0645b4a6d69360cd16bcad3e730",
              "S.psp8": "bfa270bf1631b0df1a1d98e9ab044d60", "Cl.psp8": "a99ff832005f996c014846e25d8c3f0d"}
LINKS = ["nscf_ibzo_WFK", "nscf_ibzo_GSR.nc", "nscf_ibzo_EIG.nc", "gso_DEN"]
# disk: V4-C legs ~84 GB (c1o_WFK 10.4, rnscfo_WFK 12.8, 3 x 1WF 38.4, a1refo_WFK 23.1) + EVK; the production IBZ
# WFK (36.9 GB) and its _prev copy are written by the NSCF before this; min_free_gb 10 of the runner on top
MIN_FREE_GB = 100.0
CONV_RULE = {"c1": "nscf", "r_nscf": "nscf"}

# (step, program, input, dependencies (steps here, or NSCF_JOB), ranks, timeout_h (cumulative over reruns),
#  estimate on 4 C2D cores, peak memory in total). Estimates (est.): draft §3-§5 and v4_numbers.json (A3 ~3 h, 41.6 GB
# on 3 ranks by the T2-fitted model; the reference DDK 48 B x 452 x 160,373 x 11 k = 38.3 GB, x 1.0-1.35);
# the 452-band legs scale from the production NSCF by (452/1796)^2 and start from converged states.
STEPS = [
    ("a3", "abinit", "a3.abi", [NSCF_JOB], 3, 8, "2-4 h", "~42 GB"),
    ("c1", "abinit", "c1.abi", [NSCF_JOB], 3, 6, "0.5-2 h", "~11 GB"),
    ("a3ref", "abinit", "a3ref.abi", ["c1"], 3, 2, "0.1-0.4 h", "<= 8 GB"),
    ("a1ref", "abinit", "a1ref.abi", ["c1"], 4, 4, "0.3-1.2 h", "<= 25 GB"),
    ("r_nscf", "abinit", "r_nscf.abi", ["c1"], 4, 8, "1-3 h", "~15 GB"),
    ("r_ddk_x", "abinit", "r_ddk_x.abi", ["r_nscf"], 4, 4, "0.5-1.2 h", "38-52 GB"),
    ("r_ddk_y", "abinit", "r_ddk_y.abi", ["r_nscf"], 4, 4, "0.5-1.2 h", "38-52 GB"),
    ("r_ddk_z", "abinit", "r_ddk_z.abi", ["r_nscf"], 4, 4, "0.5-1.2 h", "38-52 GB"),
    ("optic_R", "optic", "optic_R.in", ["r_nscf", "r_ddk_x", "r_ddk_y", "r_ddk_z"], 4, 2, "0.05-0.3 h", "<= 8 GB"),
    ("optic_A3ref", "optic", "optic_A3ref.in", ["c1", "a3ref"], 3, 2, "0.05-0.3 h", "<= 8 GB"),
    ("optic_A1ref", "optic", "optic_A1ref.in", ["a1ref"], 4, 2, "0.05-0.3 h", "<= 8 GB"),
    ("optic_A3prod_gsr", "optic", "optic_A3prod_gsr.in", ["a3"], 3, 2, "0.1-0.5 h", "<= 10 GB"),
    ("optic_A3prod_wfk", "optic", "optic_A3prod_wfk.in", ["a3"], 3, 2, "0.1-0.5 h", "<= 10 GB"),
]
CMP = ("cmp", "run_cmp_v4c.sh", [s[0] for s in STEPS], 4, "0.2-1 h", "<= 8 GB")
SCRIPTS = ["step.sh", "v4_sa_cl.py", "v4c_compare.py", "run_cmp_v4c.sh", "cmp_routes.py", "starspread.py"]


def jid(step):
    return step if "@" in step else PREFIX + step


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
    src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "scripts", "make_inputs.py")
    if os.path.exists(src) and inspect.getsource(nscf_converged) not in open(src).read():
        sys.exit("nscf_converged differs from the copy in scripts/make_inputs.py (ABINIT_RESTART_PY); fix v4_sa_cl.py")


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
            succ += f" && /usr/bin/python3 -I ../v4_sa_cl.py converged {step}"
        job = {"job_id": jid(step), "env": "abinit", "cores": CORES, "ranks": ranks, "threads": 1, "workdir": WD,
               "commands": [f"{cpu_log} && bash ../step.sh {prog} {inp} run"],
               "depends_on": [jid(d) for d in deps], "restartable": False, "rerun_on_interrupt": True,
               "timeout_h": float(tmo), "success_if": succ,
               "note": (f"V4 SA_Cl step {step} ({prog} {inp}, {ranks} ranks): route A3 at 6 x nocc (nband 1796 = 1632 + "
                        "164) and the V4-C legs at nb_ref 452 = 408 + 44 (reports/V4_PLAN_DRAFT_2026-11-17.md §3, §5). "
                        "Inputs validation/v4/SA_Cl/inputs (make_v4_legs.py). "
                        f"est. {est} on 4 C2D cores, peak {mem} in total. "
                        + ("success_if also needs the last YAML residm <= tolwfr in the newest .abo "
                           "(nscf_converged, as abinit_restart.py). " if step in CONV_RULE else "")
                        + "validation/v4/SA_Cl/v4_sa_cl.py")}
        with open(os.path.join(out, jid(step) + ".json"), "w") as f:
            json.dump(job, f, indent=1)
        order.append(jid(step))
    step, script, deps, tmo, est, mem = CMP
    job = {"job_id": jid(step), "env": "py", "cores": 1, "ranks": 0, "threads": 1, "workdir": WD,
           "commands": [f"bash ../{script} 408 {PROD}"], "depends_on": [jid(d) for d in deps], "restartable": False,
           "rerun_on_interrupt": True, "timeout_h": float(tmo), "success_if": "test -s cmp/V4C_VERDICT.json",
           "note": ("V4-C comparisons (run_cmp_v4c.sh: eig_check.py, v4c_compare.py, cmp_routes.py optic; limits fixed "
                    "before any result: draft §5, the approved 14 Nov limits); "
                    f"est. {est}, {mem}. validation/v4/SA_Cl/v4_sa_cl.py")}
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
    srec = dict(reversed(line.split()) for line in open(f"{B}/SCRIPTS_MD5.txt") if line.strip())
    for s in SCRIPTS:
        check(md5(f"{B}/{s}") == srec.get(s), f"script {s} md5 = SCRIPTS_MD5.txt")
    jrec = dict(reversed(line.split()) for line in open(f"{WD}/JOBS_MD5.txt") if line.strip())
    for j in ids():
        p = f"{WD}/jobs/{j}.json"
        check(md5(p) == jrec.get(f"{j}.json"), f"job {j}.json md5 = JOBS_MD5.txt")
        rc, out = sh(f"sulfa-queue validate {p}")
        check(rc == 0, f"sulfa-queue validate {j}.json ({out.splitlines()[-1] if out else ''})")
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
    check(mem > 60, f"MemTotal {mem:.1f} GiB (c2d-highmem-8: 62.8; c2d-standard-32: ~126)")
    rc, out = sh("swapon --show=SIZE --noheadings --bytes")
    sw = sum(int(x) for x in out.split()) / 2**30 if rc == 0 and out else 0.0
    check(sw >= 40, f"swap {sw:.0f} GiB (backstop for the DDK peak)")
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
