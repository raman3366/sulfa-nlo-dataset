#!/usr/bin/env python3
"""SA_Cl Q2 on rit-hpc (26 Nov 2026): the stage-5 DFPT eps_inf chain with local fields (static; dfpt_sciss 0 and the NC
scissor 0.051269 Ha), ABINIT 10.0.3, as sulfa-runner jobs for rit-hpc. Python standard library only; runs on the Pi.

  python3 validation/q2_SA_Cl_rithpc_20261126/make_q2_rithpc.py [--efield-lanes 2] [--no-eig-gate]
      writes jobs/<job>.json (16), ORDER.txt (submission order), LINKS.txt (symlinks the stage script makes),
      JOBS_MD5.txt and STAGING_MD5SUMS next to this file

Same inputs, steps and DONE tests as the s6 package (validation/q2_SA_Cl_s6, reviewed 19 Nov 2026): the same
systems/SA_Cl files (FILLED md5s = NC scissor, no placeholder), the same ground state (gso md5 gate, exit 93), the same
vm/submit_system.py job commands (abinit_restart.py --apply / --clean-stop, 24-h abinit.exit timer in commands and
restart_command, success_if = abinit_restart.py DONE), the same timeouts and the same memlog.sh sampler. What changes
is machine-specific only:
  1. Paths. Work root /data/runs/q2_SA_Cl. nscf_half, link, mrgddb and anaddb run in the main copy
     /data/runs/q2_SA_Cl/SA_Cl/05_abinit_dfpt_eps. Each DDK and E-field step runs in its own lane, a full copy of
     systems/SA_Cl at /data/runs/q2_SA_Cl/lanes/<step>/SA_Cl, so that steps can run at the same time: abinit.exit is
     per directory and would stop every ABINIT run there (system_info abinit.restart contract), and the runner creates
     a job's stop file on cancel/timeout. Each lane job is vm/submit_system.py's own job for that --workroot (checked:
     equal to the main-tree job with the lane path). Big inputs and outputs are shared through absolute symlinks
     (LINKS.txt, made by stage_q2_rithpc.sh): nscf_halfo_WFK in every lane; ddk_{x,y,z}o_1WF50{5,6,7} in every E-field
     lane; efield_*o_DDB in the main copy for mrgddb. ABINIT inputs are unchanged (relative file names).
  2. Ranks/cores. nscf_half 6 ranks on 8 cores (as on s6: same k layout, its eigenvalues are compared with s6's);
     every DDK and E-field 11 ranks on 12 cores: DFPT deals the 11 k-points round robin, so each rank holds one
     k-point (s6: two) and a step runs about twice as fast as on s6 per core speed. More than 11 ranks would switch on
     ABINIT's band distribution in DFPT, which this project has never tested: not used.
  3. Dependencies. The three DDKs run in parallel after nscf_half (and the eigenvalue check, 4.); the link job checks
     the three DDK lanes and links the E-field lanes; the six E-fields run in --efield-lanes serial lanes (default 2:
     x_sciss0 -> z_sciss0 -> y_hse and y_sciss0 -> x_hse -> z_hse), which caps the E-field memory (est. ~57 GiB per
     11-rank E-field at its end phase; rit-hpc has 187 GiB and no swap). mrgddb/anaddb keep the s6 dependencies.
  4. Checks added before ABINIT (in commands and restart_command): binary md5 of abinit / mrgddb / anaddb = the build
     validated on rit-hpc (validation/rit-hpc_20261125, = msi; exit 94); lane links resolve to non-empty files (exit 96);
     MemAvailable >= the job's need (nscf 16, DDK 44, E-field 80 GiB; waits up to 1 h, then exit 95), after a
     stagger of 120 s (DDK) / 180 s (E-field) per lane index so that a job sees the memory of the one started just
     before it. New job SA_Cl-dfpt_eigcheck (env py, 1 core): stage_v2/eig_check.py compares nscf_halfo_EIG.nc with
     s6's (same input and ground state, 19 Nov 2026) over the 272 bands, tol 1e-6 Ha (the 16 Nov cross-machine
     tolerance); the DDKs wait for it (--no-eig-gate: they wait for nscf_half only).
  5. ORDER.txt: nscf_half, eigcheck, ddk_x/y/z, link, then the E-fields lane-interleaved with mrgddb/anaddb_sciss0
     right after the last sciss0 E-field (the runner is strict FIFO by submission order).
"""
import argparse
import hashlib
import importlib.util
import json
import os
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
SID = "SA_Cl"
ROOT = "/data/runs/q2_SA_Cl"                       # rit-hpc (/data -> ~/sulfa-data)
MAIN = f"{ROOT}/{SID}"
Q = f"{ROOT}/_q2"
RUNNER_CFG = REPO / "validation/b5_own_hw_20261124/rit-hpc_sulfa-runner.json"   # rit-hpc runner config copy
NSCF_LAYOUT = (8, 6)                               # cores, ranks (s6's layout)
DFPT_LAYOUT = (12, 11)
SEG_H, TIMEOUT_H = 24, 36                          # as s6
STEP_TIMEOUT_H = {"dfpt_nscf_half": 8, "dfpt_link_ddk": 1, "dfpt_mrgddb_sciss0": 1, "dfpt_anaddb_sciss0": 1,
                  "dfpt_mrgddb_hse": 1, "dfpt_anaddb_hse": 1,
                  **{f"dfpt_efield_{c}_{t}": 40 for c in "xyz" for t in ("sciss0", "hse")}}
SCISSOR_HA = 0.051269
FILLED = {
    "efield_x_hse.abi": "2d9b803131b0efc5dff34fba859df6fe",
    "efield_x_hse_restart.abi": "56eb084e7ea36921cf58f50651040b10",
    "efield_y_hse.abi": "54aee5af58af9642ef8429e9f001cf00",
    "efield_y_hse_restart.abi": "bd1925c51bd5768619b8b123a6764a37",
    "efield_z_hse.abi": "8a98464b96e47d5edf8e214250631742",
    "efield_z_hse_restart.abi": "7ebcd636d1ea290333360de5aa00bfbf",
    "mrgddb_hse.in": "24ae7fea98181b55447180daa663da40",
}
GSO_MD5 = {"gso_DEN": "999ba8931136c2523841657df56327be",     # s3 files (18 Nov 23:10 UTC); Pi archive copy
           "gso_WFK": "6af15525fe6fa602a9ba8bd37abbe9de"}     # /root/sulfa-nlo-archive/skdt2/s3/.../03_abinit_optics
BIN_MD5 = {"abinit": "be6b0e900d8b60270cb2c0eaffdc0d72",      # rit-hpc envs/abinit/bin, read 26 Nov 2026 07:32 UTC;
           "mrgddb": "9f1212fbf573120742a84e9e421ecf58",      # = msi; abinit = validation/rit-hpc_20261125 be6b0e90
           "anaddb": "c5e8dae47ba293a2949f3a71a61cf875"}
EIG_REF = "ref_s6/nscf_halfo_EIG.nc"               # s6 hold snapshot 20 Nov (md5 a4549855), staged as _q2/ref_s6/
NCONV = 272                                        # nscf_half nband 272, nbdbuf 0
EIG_TOL = 1e-6
DDK = ["dfpt_ddk_x", "dfpt_ddk_y", "dfpt_ddk_z"]
EF = [f"dfpt_efield_{c}_{t}" for t in ("sciss0", "hse") for c in "xyz"]
LANES = DDK + EF
MAIN_STEPS = ["dfpt_nscf_half", "dfpt_link_ddk", "dfpt_mrgddb_sciss0", "dfpt_anaddb_sciss0",
              "dfpt_mrgddb_hse", "dfpt_anaddb_hse"]
MEM_NEED_GIB = {"nscf": 16, "ddk": 44, "efield": 80}   # q2_rithpc_estimates.json: peak est. 11.6 / 35 / 57 GiB
STAGGER_S = {"ddk": 120, "efield": 180}
MEM_WAIT_S = 3600                                   # wait for memory up to 1 h, then exit 95 (job failed)
DDK_FILE = {"x": "ddk_xo_1WF505", "y": "ddk_yo_1WF506", "z": "ddk_zo_1WF507"}
PLACEHOLDER = re.compile(r"__[A-Z0-9_.+-]+__")


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def die(msg):
    sys.exit(f"[make_q2_rithpc] STOP: {msg}")


def s6_constants():
    """the reviewed s6 generator's constants must equal ours (same inputs, ground state, timeouts, order of steps)"""
    spec = importlib.util.spec_from_file_location("s6gen", REPO / "validation/q2_SA_Cl_s6/make_q2_jobs.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    for name in ("FILLED", "GSO_MD5", "STEP_TIMEOUT_H", "SCISSOR_HA", "SEG_H", "TIMEOUT_H"):
        if getattr(m, name) != globals()[name]:
            die(f"{name} differs from validation/q2_SA_Cl_s6/make_q2_jobs.py")
    if sorted(m.ORDER) != sorted(MAIN_STEPS + LANES):
        die("step set differs from the s6 package")


def lane_root(step):
    return f"{ROOT}/lanes/{step}/{SID}"


def dry_run(workroot, cores, ranks, steps=None):
    cmd = [sys.executable, str(REPO / "vm/submit_system.py"), SID, "--stage", "5", "--repo", str(REPO),
           "--workroot", workroot, "--runner-config", str(RUNNER_CFG), "--cores", str(cores), "--ranks", str(ranks),
           "--threads", "1", "--abinit-segment-h", str(SEG_H), "--timeout-h", str(TIMEOUT_H)]
    for k, v in STEP_TIMEOUT_H.items():
        if steps is None or k in steps:
            cmd += ["--step-timeout-h", f"{k}={v}"]
    if steps:
        cmd += ["--steps", ",".join(steps)]
    cmd += ["--assume-done", "ab_gs", "--dry-run"]
    r = subprocess.run(cmd, capture_output=True, text=True, env=dict(os.environ, SULFA_QUEUE_CMD="/bin/false"))
    if r.returncode != 0:
        die(f"submit_system.py --dry-run ({workroot}) failed: {r.stderr.strip()}")
    blocks = re.split(r"^### (\S+)\n", r.stdout, flags=re.M)[1:]
    jobs = {}
    for path, body in zip(blocks[::2], blocks[1::2]):
        j = json.loads(body)
        assert path == f"{workroot}/{SID}/_jobs/{j['job_id']}.json", path
        jobs[j["job_id"].split("-", 1)[1]] = j
    return jobs


def q(s):
    return "'" + s.replace("'", "'\\''") + "'"


def bin_gate(step, prog):
    m = BIN_MD5[prog]
    return (f"[ \"$(md5sum < \"$(command -v {prog})\" | cut -c1-32)\" = {m} ] || {{ echo '{step}: {prog} is not the "
            f"build validated on rit-hpc (md5 {m[:8]}); not started' >&2; exit 94; }}\n")


def gso_gate(step):
    lines = "".join(f"{m}  {n}\\n" for n, m in GSO_MD5.items())
    return (f"( cd ../03_abinit_optics && printf '{lines}' | md5sum -c --quiet - ) || {{ echo '{step}: "
            f"../03_abinit_optics/gso_DEN or gso_WFK missing or not the s3 files (md5 "
            f"{GSO_MD5['gso_DEN'][:8]}/{GSO_MD5['gso_WFK'][:8]}); not started' >&2; exit 93; }}\n")


def link_gate(step, names):
    t = " && ".join(f"test -s {n}" for n in names)
    return (f"{{ {t}; }} || {{ echo '{step}: lane link(s) {' '.join(names)} missing or empty (LINKS.txt; link job); "
            "not started' >&2; exit 96; }\n")


def mem_gate(step, helper, need_gib, delay_s):
    need = need_gib * 1048576
    wait = (f"sleep {delay_s}; " if delay_s else "")
    return (f"if ! /usr/bin/python3 -I {helper} {step} 2>/dev/null | grep -q '^DONE '; then {wait}t0=$(date +%s); "
            f"while a=$(awk '/^MemAvailable:/ {{print $2}}' /proc/meminfo); [ \"$a\" -lt {need} ]; do "
            f"if [ $(( $(date +%s) - t0 )) -ge {MEM_WAIT_S} ]; then echo \"{step}: MemAvailable $a kB < {need} kB "
            f"({need_gib} GiB) for {MEM_WAIT_S // 60} min; not started\" >&2; exit 95; fi; sleep 60; done; fi\n")


def sampler(step):
    return (f"bash {Q}/memlog.sh mem_{step}.seg$SULFA_SEGMENT.txt & memlog=$!; "
            "trap 'kill $memlog 2>/dev/null' EXIT\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--efield-lanes", type=int, default=2, choices=[1, 2, 3, 6],
                    help="E-field steps running at the same time (memory: ~57 GiB each at the end phase)")
    ap.add_argument("--no-eig-gate", action="store_true", help="DDKs wait for nscf_half only (no eigcheck job)")
    a = ap.parse_args()
    s6_constants()
    sysdir = REPO / "systems" / SID
    info = json.loads((sysdir / "system_info.json").read_text())
    sc = json.loads((REPO / "results/stage2/SA_Cl/scissor_nc.json").read_text())["scissor_Ha"]
    if sc != SCISSOR_HA or info["dfpt_eps"]["dfpt_sciss_Ha"].get("hse") != SCISSOR_HA:
        die(f"scissor: scissor_nc.json {sc}, system_info {info['dfpt_eps']['dfpt_sciss_Ha'].get('hse')}")
    d5 = sysdir / "05_abinit_dfpt_eps"
    for n, m in FILLED.items():
        if md5(d5 / n) != m or info["files"].get(f"05_abinit_dfpt_eps/{n}") != m:
            die(f"05_abinit_dfpt_eps/{n}: md5 {md5(d5 / n)}, expected {m}")
    for p in sorted(d5.iterdir()):
        if PLACEHOLDER.search(p.read_text()):
            die(f"{p} still holds a placeholder")
    if md5(HERE / "memlog.sh") != md5(REPO / "validation/q2_SA_Cl_s6/memlog.sh"):
        die("memlog.sh differs from the s6 package's")
    if md5(HERE / "eig_check.py") != md5(REPO / "stage_v2/eig_check.py"):
        die("eig_check.py differs from stage_v2/eig_check.py")

    # ---- the jobs: vm/submit_system.py's own, per tree
    main_n = dry_run(ROOT, *NSCF_LAYOUT)                   # nscf_half (8/6) and the serial jobs, main copy
    main_d = dry_run(ROOT, *DFPT_LAYOUT)                   # reference for the lane jobs (12/11), main copy
    jobs = {s: main_n[s] for s in MAIN_STEPS}
    for s in LANES:
        lj = dry_run(f"{ROOT}/lanes/{s}", *DFPT_LAYOUT, steps=[s])[s]
        ref = json.loads(json.dumps(main_d[s]).replace(f"{MAIN}/", f"{lane_root(s)}/"))
        for k in set(ref) | set(lj):
            if k != "depends_on" and ref.get(k) != lj.get(k):
                die(f"{s}: lane job field {k} differs from the main-tree job with the lane path")
        jobs[s] = lj
    timer = f"( sleep {SEG_H * 3600}; : > abinit.exit ) & timer=$!"
    for s, j in jobs.items():
        if s.startswith(("dfpt_nscf", "dfpt_ddk", "dfpt_efield")):
            c = j["commands"][0]
            assert j["restart_command"] == c and timer in c and j["env"] == "abinit", s
            want = NSCF_LAYOUT if s == "dfpt_nscf_half" else DFPT_LAYOUT
            assert (j["cores"], j["ranks"], j["threads"]) == (*want, 1), s
            root = MAIN if s == "dfpt_nscf_half" else lane_root(s)
            assert j["workdir"] == f"{root}/05_abinit_dfpt_eps", s
            helper = f"{root}/abinit_restart.py"
            assert f"/usr/bin/python3 -I {helper} {s} --apply" in c, s
            pre = bin_gate(s, "abinit")
            if s == "dfpt_nscf_half":
                pre += gso_gate(s) + mem_gate(s, helper, MEM_NEED_GIB["nscf"], 0)
            elif s in DDK:
                pre += link_gate(s, ["nscf_halfo_WFK"]) + mem_gate(s, helper, MEM_NEED_GIB["ddk"],
                                                                     STAGGER_S["ddk"] * DDK.index(s))
            else:
                lane = EF.index(s) % a.efield_lanes
                pre += link_gate(s, ["nscf_halfo_WFK", "ddki_1WF505", "ddki_1WF506", "ddki_1WF507"]) + \
                    mem_gate(s, helper, MEM_NEED_GIB["efield"], STAGGER_S["efield"] * lane)
            pre += sampler(s)
            j["commands"] = [pre + c]
            j["restart_command"] = pre + c
            j["note"] += ("; validation/q2_SA_Cl_rithpc_20261126/make_q2_rithpc.py: rit-hpc " +
                          ("main copy" if s == "dfpt_nscf_half" else f"lane {ROOT}/lanes/{s}") +
                          f", {j['ranks']} ranks on {j['cores']} cores, abinit md5 gate (94), " +
                          ("gso md5 gate (93), " if s == "dfpt_nscf_half" else "lane-link gate (96), ") +
                          "MemAvailable gate (95), memlog.sh sampler")
        elif s == "dfpt_link_ddk":
            assert j["workdir"] == f"{MAIN}/05_abinit_dfpt_eps" and (j["cores"], j["ranks"]) == (1, 0)
            j["commands"] = [f"bash {Q}/link_lanes.sh > link_lanes.seg$SULFA_SEGMENT.log 2>&1; rc=$?; "
                             "cp -f link_lanes.seg$SULFA_SEGMENT.log link_lanes.log; exit $rc"]
            j["success_if"] = "tail -n 1 link_lanes.log | grep -q '^LINK_LANES_OK'"
            j["note"] = ("SA_Cl dfpt_link_ddk on rit-hpc: _q2/link_lanes.sh runs each E-field lane's own link_ddk.sh "
                         "(md5 ef938844) and checks the three DDK lanes are DONE and every lane link resolves; "
                         "validation/q2_SA_Cl_rithpc_20261126/make_q2_rithpc.py")
        else:                                           # mrgddb / anaddb (main copy, 1 core)
            prog = "mrgddb" if "mrgddb" in s else "anaddb"
            assert j["workdir"] == f"{MAIN}/05_abinit_dfpt_eps" and j["commands"][0].startswith(prog + " "), s
            j["commands"] = [bin_gate(s, prog) + j["commands"][0]]
            j["note"] += f"; validation/q2_SA_Cl_rithpc_20261126/make_q2_rithpc.py: {prog} md5 gate (94)"
    # ---- dependencies
    first = "dfpt_nscf_half"
    if not a.no_eig_gate:
        jobs["dfpt_eigcheck"] = {
            "job_id": f"{SID}-dfpt_eigcheck", "env": "py", "timeout_h": 1.0,
            "workdir": f"{MAIN}/05_abinit_dfpt_eps", "depends_on": [f"{SID}-dfpt_nscf_half"],
            "cores": 1, "ranks": 0, "threads": 1,
            "commands": [f"python -I {Q}/eig_check.py {Q}/{EIG_REF} nscf_halfo_EIG.nc --nconv {NCONV} --tol {EIG_TOL:g} "
                         "--json eig_check_vs_s6.json > eig_check_vs_s6.seg$SULFA_SEGMENT.log 2>&1; rc=$?; "
                         "cp -f eig_check_vs_s6.seg$SULFA_SEGMENT.log eig_check_vs_s6.log; exit $rc"],
            "rerun_on_interrupt": True,
            "success_if": "grep -q '\"verdict\": \"PASS\"' eig_check_vs_s6.json",
            "note": ("SA_Cl dfpt_eigcheck on rit-hpc: stage_v2/eig_check.py, rit-hpc nscf_halfo_EIG.nc vs s6's "
                     f"(19 Nov 2026, same input and ground state), bands 1-{NCONV}, tol {EIG_TOL:g} Ha; the DDKs wait for "
                     "it; validation/q2_SA_Cl_rithpc_20261126/make_q2_rithpc.py")}
        first = "dfpt_eigcheck"
    for s in DDK:
        jobs[s]["depends_on"] = [f"{SID}-{first}"]
    jobs["dfpt_link_ddk"]["depends_on"] = [f"{SID}-{s}" for s in DDK]
    n = a.efield_lanes
    for i, s in enumerate(EF):
        jobs[s]["depends_on"] = [f"{SID}-" + ("dfpt_link_ddk" if i < n else EF[i - n])]
    for t in ("sciss0", "hse"):
        assert jobs[f"dfpt_mrgddb_{t}"]["depends_on"] == [f"{SID}-dfpt_efield_{c}_{t}" for c in "xyz"]
        assert jobs[f"dfpt_anaddb_{t}"]["depends_on"] == [f"{SID}-dfpt_mrgddb_{t}"]
    order = ["dfpt_nscf_half"] + ([] if a.no_eig_gate else ["dfpt_eigcheck"]) + DDK + ["dfpt_link_ddk"]
    for s in EF:
        order.append(s)
        if s == "dfpt_efield_z_sciss0":
            order += ["dfpt_mrgddb_sciss0", "dfpt_anaddb_sciss0"]
    order += ["dfpt_mrgddb_hse", "dfpt_anaddb_hse"]
    assert sorted(order) == sorted(jobs), (order, sorted(jobs))
    pos = {s: i for i, s in enumerate(order)}
    for s in order:
        for d in jobs[s]["depends_on"]:
            assert pos[d.split("-", 1)[1]] < pos[s], (s, d)
    # ---- validate with the runner's own rules (repo runner; on rit-hpc: sulfa-queue validate, SUBMIT.md)
    sys.path.insert(0, str(REPO / "vm/runner"))
    import sulfa_runner as sr
    cfg = sr.load_config(str(RUNNER_CFG))
    for s in order:
        try:
            sr.normalize_job(jobs[s], jobs[s]["job_id"], os.path.join(cfg["queue_dir"], jobs[s]["job_id"]), cfg, 48)
        except sr.JobError as e:
            die(f"{s}: rejected by the runner's validation: {e}")
    # ---- write
    out = HERE / "jobs"
    out.mkdir(exist_ok=True)
    for old in out.glob("*.json"):
        if old.stem.split("-", 1)[1] not in jobs:
            die(f"{old} is not part of this job set; move it away first")
    names = []
    for s in order:
        f = out / f"{SID}-{s}.json"
        f.write_text(json.dumps(jobs[s], indent=1) + "\n")
        names.append(f.name)
    (HERE / "ORDER.txt").write_text("".join(f"jobs/{x}\n" for x in names))
    links = []                                              # path  target (absolute), made by stage_q2_rithpc.sh
    for s in LANES:
        links.append((f"{lane_root(s)}/05_abinit_dfpt_eps/nscf_halfo_WFK", f"{MAIN}/05_abinit_dfpt_eps/nscf_halfo_WFK"))
    for s in EF:
        for c, fn in DDK_FILE.items():
            links.append((f"{lane_root(s)}/05_abinit_dfpt_eps/{fn}", f"{lane_root('dfpt_ddk_' + c)}/05_abinit_dfpt_eps/{fn}"))
        links.append((f"{MAIN}/05_abinit_dfpt_eps/{s[5:]}o_DDB", f"{lane_root(s)}/05_abinit_dfpt_eps/{s[5:]}o_DDB"))
    (HERE / "LINKS.txt").write_text("".join(f"{p}  {t}\n" for p, t in links))
    (HERE / "JOBS_MD5.txt").write_text("".join(f"{md5(out / x)}  jobs/{x}\n" for x in names) +
                                       "".join(f"{md5(HERE / x)}  {x}\n" for x in ("ORDER.txt", "LINKS.txt")))
    # one check file for rit-hpc: cd /data/runs/q2_SA_Cl && md5sum -c _q2/STAGING_MD5SUMS
    sysfiles = [(md5(p), str(p.relative_to(sysdir))) for p in sorted(sysdir.rglob("*")) if p.is_file()]
    rows = [(m, f"./{SID}/{r}") for m, r in sysfiles]
    rows += [(m, f"./{SID}/03_abinit_optics/{nm}") for nm, m in GSO_MD5.items()]
    for s in LANES:
        rows += [(m, f"./lanes/{s}/{SID}/{r}") for m, r in sysfiles]
    for x in ("memlog.sh", "link_lanes.sh", "eig_check.py", EIG_REF, "ORDER.txt", "LINKS.txt"):
        rows.append((md5(HERE / x), f"./_q2/{x}"))
    rows += [(md5(out / x), f"./_q2/jobs/{x}") for x in names]
    (HERE / "STAGING_MD5SUMS").write_text("".join(f"{m}  {p}\n" for m, p in rows))
    bound = sum(j["cores"] * j["timeout_h"] for j in jobs.values())
    print(f"wrote {len(names)} jobs, ORDER.txt, LINKS.txt ({len(links)} links), JOBS_MD5.txt, STAGING_MD5SUMS "
          f"({len(rows)} files); E-field lanes {n}; eig gate {'off' if a.no_eig_gate else 'on'}; runner bound "
          f"{bound:g} core-h (cores x timeout_h)")


if __name__ == "__main__":
    main()
