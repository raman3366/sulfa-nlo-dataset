#!/usr/bin/env python3
"""SA_SO4 Q2 on rit-hpc (29 Nov 2026): the stage-5 DFPT eps_inf chain with local fields (static; dfpt_sciss 0 and the
NC scissor of record), ABINIT 10.0.3, as sulfa-runner jobs for rit-hpc. Python standard library only; runs on the Pi.

  python3 validation/q2_SA_SO4_rithpc_20261129/make_q2_rithpc.py [--no-eig-gate] [--no-sa-cl-deps]
      writes jobs/<job>.json (16), ORDER.txt, LINKS.txt, JOBS_MD5.txt and STAGING_MD5SUMS next to this file

The same physics, input logic, steps, DONE tests and timeouts as SA_Cl Q2 on rit-hpc
(validation/q2_SA_Cl_rithpc_20261126/make_q2_rithpc.py, itself the reviewed s6 chain): systems/SA_SO4/05_abinit_dfpt_eps
as written by scripts/make_inputs.py (16 Nov) with the NC scissor filled by tools/set_dfpt_sciss.py (placeholder mode,
record set_dfpt_sciss_SA_SO4.json; equal to a make_inputs.py --dfpt-sciss-ha replay except the date line, checked 29 Nov),
the jobs vm/submit_system.py writes (abinit_restart.py --apply / --clean-stop, 24-h abinit.exit timer in commands and
restart_command, success_if = abinit_restart.py DONE), the same lanes, links, gates (abinit/mrgddb/anaddb md5 94, gso
md5 93, lane links 96, MemAvailable 95) and memlog.sh sampler. The shared constants are imported from the SA_Cl
generator and must be equal. What is SA_SO4's own:
  1. Records, not typed values: scissor = results/stage2/SA_SO4/scissor_nc.json (= system_info dfpt_sciss_Ha.hse);
     the 7 filled md5s = set_dfpt_sciss_SA_SO4.json; ground state = s6's V4 GS (/data/runs/conv/nb6/SA_SO4/
     03_abinit_optics, gs.abi = systems/SA_SO4's except the date line; gs.abo converged, step 30 vres2 9.99e-20),
     md5s from ref_s6/s6_03_abinit_optics_md5_20261129.txt (computed on s6 by tools/vm_pull_md5.sh, 29 Nov);
     DDK file numbers 3*natom+1..3 = 541..543 (= link_ddk.sh).
  2. Ranks. 20 k-points (4x4x2, kptopt 2; DFPT uses only the identity: 'symkpt : not enough symmetry', SA_Cl abo).
     DDK and E-field: 20 ranks on 22 cores, one k-point per rank (as SA_Cl's 11 on 12); more ranks than k-points would
     switch on the untested DFPT band distribution: not used. nscf_half: 10 ranks on 12 cores (2 k per rank, ~0.1-0.3 h,
     20.8 GiB est.), small enough to run beside SA_Cl's two E-field lanes now.
  3. Memory decides the dependencies (q2_rithpc_estimates.py: ABINIT dry runs of these inputs + the excess measured on
     rit-hpc for SA_Cl). Every SA_SO4 DFPT step holds 20 k x 3 wavefunction sets = 41.8 GiB whatever the rank count,
     so no DDK fits beside SA_Cl's E-field lanes (2 x 55.8 GiB measured at their end phase, and each SA_Cl E-field
     start needs MemAvailable >= 80 GiB): the three DDKs wait for SA_Cl's last two E-field jobs (default; drop with
     --no-sa-cl-deps when SA_Cl is not in the queue). DDK x and y then run together (2 x 65.2 GiB), z takes the cores
     of the first to end (48 cores: never three 22-core jobs). The six E-fields run in one serial lane at 20 ranks
     (107.4 GiB each at the end phase, 136 GiB gate): two would need 215 GiB of 187.
  4. eigcheck: stage_v2/eig_check.py, s6's V4 IBZ NSCF of the same gso_DEN (ref_s6/nscf_ibzo_EIG.nc: 18 k, 2008 bands,
     1824 converged, residm 9.998e-21) vs rit-hpc nscf_halfo_EIG.nc, bands 1-304, tol 1e-6 Ha (as SA_Cl); the 18 IBZ
     k-points are in the 20-point half-BZ list as they are (dry run). The DDKs wait for it (--no-eig-gate: they don't).
  5. MemAvailable gates = ceil(1.4 x ABINIT's estimate incl. the E-field end phase): nscf 28, DDK 77, E-field 136 GiB;
     stagger 120 s per DDK index (SA_Cl's).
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
SID = "SA_SO4"
ROOT = "/data/runs/q2_SA_SO4"                      # rit-hpc (/data -> ~/sulfa-data)
MAIN = f"{ROOT}/{SID}"
Q = f"{ROOT}/_q2"
SACL_GEN = REPO / "validation/q2_SA_Cl_rithpc_20261126/make_q2_rithpc.py"
SACL_PKG = SACL_GEN.parent
NSCF_LAYOUT = (12, 10)                             # cores, ranks
DFPT_LAYOUT = (22, 20)
EIG_REF = "ref_s6/nscf_ibzo_EIG.nc"
S6_MD5_LIST = HERE / "ref_s6/s6_03_abinit_optics_md5_20261129.txt"
FILL_RECORD = HERE / "set_dfpt_sciss_SA_SO4.json"
DDK = ["dfpt_ddk_x", "dfpt_ddk_y", "dfpt_ddk_z"]
EF = [f"dfpt_efield_{c}_{t}" for t in ("sciss0", "hse") for c in "xyz"]
LANES = DDK + EF
MAIN_STEPS = ["dfpt_nscf_half", "dfpt_link_ddk", "dfpt_mrgddb_sciss0", "dfpt_anaddb_sciss0",
              "dfpt_mrgddb_hse", "dfpt_anaddb_hse"]
PLACEHOLDER = re.compile(r"__[A-Z0-9_.+-]+__")


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def die(msg):
    sys.exit(f"[make_q2_rithpc SA_SO4] STOP: {msg}")


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


SACL = load_module("sacl_gen", SACL_GEN)
EST = load_module("so4_est", HERE / "q2_rithpc_estimates.py")
SEG_H, TIMEOUT_H, STEP_TIMEOUT_H = SACL.SEG_H, SACL.TIMEOUT_H, SACL.STEP_TIMEOUT_H
BIN_MD5, MEM_WAIT_S, STAGGER_S, EIG_TOL = SACL.BIN_MD5, SACL.MEM_WAIT_S, SACL.STAGGER_S, SACL.EIG_TOL
RUNNER_CFG = SACL.RUNNER_CFG
MEM_NEED_GIB = {"nscf": EST.job_mem("nscf", NSCF_LAYOUT[1])["gate_GiB"],
                "ddk": EST.job_mem("ddk", DFPT_LAYOUT[1])["gate_GiB"],
                "efield": EST.job_mem("efield", DFPT_LAYOUT[1])["gate_GiB"]}


def s6_md5():
    rows = dict(reversed(l.split(None, 1)) for l in S6_MD5_LIST.read_text().splitlines() if l.strip())
    return {k.strip(): v for k, v in rows.items()}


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


def bin_gate(step, prog):
    m = BIN_MD5[prog]
    return (f"[ \"$(md5sum < \"$(command -v {prog})\" | cut -c1-32)\" = {m} ] || {{ echo '{step}: {prog} is not the "
            f"build validated on rit-hpc (md5 {m[:8]}); not started' >&2; exit 94; }}\n")


def gso_gate(step, gso):
    lines = "".join(f"{m}  {n}\\n" for n, m in gso.items())
    return (f"( cd ../03_abinit_optics && printf '{lines}' | md5sum -c --quiet - ) || {{ echo '{step}: "
            f"../03_abinit_optics/gso_DEN or gso_WFK missing or not the s6 V4 files (md5 "
            f"{gso['gso_DEN'][:8]}/{gso['gso_WFK'][:8]}); not started' >&2; exit 93; }}\n")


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


def sacl_last_efields():
    """SA_Cl E-field jobs no other SA_Cl E-field waits for (the end of each SA_Cl lane)"""
    ef = {}
    for p in sorted((SACL_PKG / "jobs").glob("SA_Cl-dfpt_efield_*.json")):
        j = json.loads(p.read_text())
        ef[j["job_id"]] = j["depends_on"]
    used = {d for deps in ef.values() for d in deps}
    last = sorted(j for j in ef if j not in used)
    if len(last) != 2:
        die(f"expected the ends of SA_Cl's two E-field lanes, found {last}")
    return last


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--no-eig-gate", action="store_true", help="DDKs wait for nscf_half only (no eigcheck job)")
    ap.add_argument("--no-sa-cl-deps", action="store_true",
                    help="DDKs do not wait for SA_Cl's last two E-field jobs (only when SA_Cl Q2 is not in the queue)")
    a = ap.parse_args()
    # ---- records
    sysdir = REPO / "systems" / SID
    info = json.loads((sysdir / "system_info.json").read_text())
    sc = json.loads((REPO / "results/stage2/SA_SO4/scissor_nc.json").read_text())["scissor_Ha"]
    if info["dfpt_eps"]["dfpt_sciss_Ha"].get("hse") != sc:
        die(f"scissor: scissor_nc.json {sc}, system_info {info['dfpt_eps']['dfpt_sciss_Ha'].get('hse')} "
            "(fill first: tools/set_dfpt_sciss.py, SUBMIT.md 2)")
    rec = json.loads(FILL_RECORD.read_text())
    if float(rec["new_Ha"]) != sc or rec["old_Ha"] != "__DFPT_SCISS_HSE_HA__":
        die(f"{FILL_RECORD.name}: new_Ha {rec['new_Ha']} / old_Ha {rec['old_Ha']} is not the fill of {sc}")
    filled = {f["file"]: f["md5_after"] for f in rec["files"]}
    d5 = sysdir / "05_abinit_dfpt_eps"
    for n, m in filled.items():
        if md5(d5 / n) != m or info["files"].get(f"05_abinit_dfpt_eps/{n}") != m:
            die(f"05_abinit_dfpt_eps/{n}: md5 {md5(d5 / n)}, record {info['files'].get('05_abinit_dfpt_eps/' + n)}, "
                f"fill {m}")
    for p in sorted(d5.iterdir()):
        if PLACEHOLDER.search(p.read_text()):
            die(f"{p} still holds a placeholder")
    for rel, m in info["files"].items():
        if md5(sysdir / rel) != m:
            die(f"systems/{SID}/{rel}: md5 differs from system_info.json")
    s6 = s6_md5()
    gso = {n: s6[n] for n in ("gso_DEN", "gso_WFK")}
    if md5(HERE / EIG_REF) != s6["nscf_ibzo_EIG.nc"]:
        die(f"{EIG_REF}: md5 {md5(HERE / EIG_REF)} is not s6's {s6['nscf_ibzo_EIG.nc']}")
    if s6["gs.abo"] != md5(HERE / "ref_s6/gs.abo"):
        die("ref_s6/gs.abo is not s6's gs.abo")
    gs_prod = (sysdir / "03_abinit_optics/gs.abi").read_text().splitlines()
    gs_v4 = (REPO / f"stage_v4/nb6/{SID}/03_abinit_optics/gs.abi").read_text().splitlines()
    if md5(REPO / f"stage_v4/nb6/{SID}/03_abinit_optics/gs.abi") != s6["gs.abi"] or \
            [l for i, l in enumerate(gs_prod) if i != 1] != [l for i, l in enumerate(gs_v4) if i != 1]:
        die("s6's gs.abi is not systems/SA_SO4's gs.abi apart from the date line")
    nconv = info["dfpt_eps"]["nband"] - info["dfpt_eps"]["nbdbuf"]
    natom = info["natoms"]
    ddk_file = {c: f"ddk_{c}o_1WF{3 * natom + i + 1}" for i, c in enumerate("xyz")}
    lk = (d5 / "link_ddk.sh").read_text()
    for c, fn in ddk_file.items():
        if f"ln -sfn {fn} ddki_1WF{fn[-3:]}" not in lk:
            die(f"link_ddk.sh does not link {fn}")
    if md5(HERE / "memlog.sh") != md5(SACL_PKG / "memlog.sh"):
        die("memlog.sh differs from the SA_Cl package's")
    if md5(HERE / "eig_check.py") != md5(REPO / "stage_v2/eig_check.py"):
        die("eig_check.py differs from stage_v2/eig_check.py")
    nk = EST.mm()["fit"]["ddk_x"]["nkpt"]
    if DFPT_LAYOUT[1] > nk:
        die(f"{DFPT_LAYOUT[1]} DFPT ranks > {nk} k-points (untested band distribution)")

    # ---- the jobs: vm/submit_system.py's own, per tree
    main_n = dry_run(ROOT, *NSCF_LAYOUT)
    main_d = dry_run(ROOT, *DFPT_LAYOUT)
    jobs = {s: main_n[s] for s in MAIN_STEPS}
    for s in LANES:
        lj = dry_run(f"{ROOT}/lanes/{s}", *DFPT_LAYOUT, steps=[s])[s]
        ref = json.loads(json.dumps(main_d[s]).replace(f"{MAIN}/", f"{lane_root(s)}/"))
        for k in set(ref) | set(lj):
            if k != "depends_on" and ref.get(k) != lj.get(k):
                die(f"{s}: lane job field {k} differs from the main-tree job with the lane path")
        jobs[s] = lj
    timer = f"( sleep {SEG_H * 3600}; : > abinit.exit ) & timer=$!"
    pkg = "validation/q2_SA_SO4_rithpc_20261129/make_q2_rithpc.py"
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
                pre += gso_gate(s, gso) + mem_gate(s, helper, MEM_NEED_GIB["nscf"], 0)
            elif s in DDK:
                pre += link_gate(s, ["nscf_halfo_WFK"]) + mem_gate(s, helper, MEM_NEED_GIB["ddk"],
                                                                     STAGGER_S["ddk"] * DDK.index(s))
            else:
                pre += link_gate(s, ["nscf_halfo_WFK"] + [f"ddki_1WF{fn[-3:]}" for fn in ddk_file.values()]) + \
                    mem_gate(s, helper, MEM_NEED_GIB["efield"], 0)
            pre += sampler(s)
            j["commands"] = [pre + c]
            j["restart_command"] = pre + c
            j["note"] += (f"; {pkg}: rit-hpc " +
                          ("main copy" if s == "dfpt_nscf_half" else f"lane {ROOT}/lanes/{s}") +
                          f", {j['ranks']} ranks on {j['cores']} cores, abinit md5 gate (94), " +
                          ("gso md5 gate (93), " if s == "dfpt_nscf_half" else "lane-link gate (96), ") +
                          "MemAvailable gate (95), memlog.sh sampler")
        elif s == "dfpt_link_ddk":
            assert j["workdir"] == f"{MAIN}/05_abinit_dfpt_eps" and (j["cores"], j["ranks"]) == (1, 0)
            j["commands"] = [f"bash {Q}/link_lanes.sh > link_lanes.seg$SULFA_SEGMENT.log 2>&1; rc=$?; "
                             "cp -f link_lanes.seg$SULFA_SEGMENT.log link_lanes.log; exit $rc"]
            j["success_if"] = "tail -n 1 link_lanes.log | grep -q '^LINK_LANES_OK'"
            j["note"] = (f"SA_SO4 dfpt_link_ddk on rit-hpc: _q2/link_lanes.sh runs each E-field lane's own link_ddk.sh "
                         f"(md5 {md5(d5 / 'link_ddk.sh')[:8]}) and checks the three DDK lanes are DONE and every lane "
                         f"link resolves; {pkg}")
        else:
            prog = "mrgddb" if "mrgddb" in s else "anaddb"
            assert j["workdir"] == f"{MAIN}/05_abinit_dfpt_eps" and j["commands"][0].startswith(prog + " "), s
            j["commands"] = [bin_gate(s, prog) + j["commands"][0]]
            j["note"] += f"; {pkg}: {prog} md5 gate (94)"
    # ---- dependencies
    first = "dfpt_nscf_half"
    if not a.no_eig_gate:
        jobs["dfpt_eigcheck"] = {
            "job_id": f"{SID}-dfpt_eigcheck", "env": "py", "timeout_h": 1.0,
            "workdir": f"{MAIN}/05_abinit_dfpt_eps", "depends_on": [f"{SID}-dfpt_nscf_half"],
            "cores": 1, "ranks": 0, "threads": 1,
            "commands": [f"python -I {Q}/eig_check.py {Q}/{EIG_REF} nscf_halfo_EIG.nc --nconv {nconv} "
                         f"--tol {EIG_TOL:g} --json eig_check_vs_s6.json > eig_check_vs_s6.seg$SULFA_SEGMENT.log 2>&1; "
                         "rc=$?; cp -f eig_check_vs_s6.seg$SULFA_SEGMENT.log eig_check_vs_s6.log; exit $rc"],
            "rerun_on_interrupt": True,
            "success_if": "grep -q '\"verdict\": \"PASS\"' eig_check_vs_s6.json",
            "note": ("SA_SO4 dfpt_eigcheck on rit-hpc: stage_v2/eig_check.py, s6's V4 IBZ NSCF (ref_s6/nscf_ibzo_EIG.nc, "
                     "same gso_DEN, 18 k, 1824 converged bands) vs rit-hpc nscf_halfo_EIG.nc (20 k half BZ; the 18 IBZ "
                     f"k-points are in it as they are), bands 1-{nconv}, tol {EIG_TOL:g} Ha; the DDKs wait for it; {pkg}")}
        first = "dfpt_eigcheck"
    extra = [] if a.no_sa_cl_deps else sacl_last_efields()
    for s in DDK:
        jobs[s]["depends_on"] = [f"{SID}-{first}"] + extra
    jobs["dfpt_link_ddk"]["depends_on"] = [f"{SID}-{s}" for s in DDK]
    for i, s in enumerate(EF):
        jobs[s]["depends_on"] = [f"{SID}-" + ("dfpt_link_ddk" if i == 0 else EF[i - 1])]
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
            if d.startswith(f"{SID}-"):
                assert pos[d.split("-", 1)[1]] < pos[s], (s, d)
    # ---- validate with the runner's own rules (repo runner; on rit-hpc: sulfa-queue validate, SUBMIT.md)
    sys.path.insert(0, str(REPO / "vm/runner"))
    import sulfa_runner as sr
    cfg = sr.load_config(str(RUNNER_CFG))
    for s in order:
        try:
            sr.normalize_job(jobs[s], jobs[s]["job_id"], os.path.join(cfg["queue_dir"], jobs[s]["job_id"]), cfg,
                             cfg["capacity_cores"])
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
    links = []
    for s in LANES:
        links.append((f"{lane_root(s)}/05_abinit_dfpt_eps/nscf_halfo_WFK", f"{MAIN}/05_abinit_dfpt_eps/nscf_halfo_WFK"))
    for s in EF:
        for c, fn in ddk_file.items():
            links.append((f"{lane_root(s)}/05_abinit_dfpt_eps/{fn}", f"{lane_root('dfpt_ddk_' + c)}/05_abinit_dfpt_eps/{fn}"))
        links.append((f"{MAIN}/05_abinit_dfpt_eps/{s[5:]}o_DDB", f"{lane_root(s)}/05_abinit_dfpt_eps/{s[5:]}o_DDB"))
    (HERE / "LINKS.txt").write_text("".join(f"{p}  {t}\n" for p, t in links))
    (HERE / "JOBS_MD5.txt").write_text("".join(f"{md5(out / x)}  jobs/{x}\n" for x in names) +
                                       "".join(f"{md5(HERE / x)}  {x}\n" for x in ("ORDER.txt", "LINKS.txt")))
    sysfiles = [(md5(p), str(p.relative_to(sysdir))) for p in sorted(sysdir.rglob("*")) if p.is_file()]
    rows = [(m, f"./{SID}/{r}") for m, r in sysfiles]
    rows += [(m, f"./{SID}/03_abinit_optics/{nm}") for nm, m in gso.items()]
    for s in LANES:
        rows += [(m, f"./lanes/{s}/{SID}/{r}") for m, r in sysfiles]
    for x in ("memlog.sh", "link_lanes.sh", "eig_check.py", EIG_REF, "ORDER.txt", "LINKS.txt"):
        rows.append((md5(HERE / x), f"./_q2/{x}"))
    rows += [(md5(out / x), f"./_q2/jobs/{x}") for x in names]
    (HERE / "STAGING_MD5SUMS").write_text("".join(f"{m}  {p}\n" for m, p in rows))
    bound = sum(j["cores"] * j["timeout_h"] for j in jobs.values())
    print(f"wrote {len(names)} jobs, ORDER.txt, LINKS.txt ({len(links)} links), JOBS_MD5.txt, STAGING_MD5SUMS "
          f"({len(rows)} files); eig gate {'off' if a.no_eig_gate else 'on'}; DDKs after "
          f"{', '.join(extra) if extra else 'no SA_Cl job'}; gates {MEM_NEED_GIB} GiB; runner bound {bound:g} core-h")


if __name__ == "__main__":
    main()
