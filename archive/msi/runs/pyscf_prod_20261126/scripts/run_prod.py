#!/usr/bin/env python3
"""Driver for the PySCF production on msi (DESIGN.md sections 9-11). One runner job = one call:

  run_prod.py run   --base /data/runs/pyscf_prod_20261126 --job PYSCF-SA_NO3-main
  run_prod.py check --base ... --job PYSCF-SA_NO3-main        (the job's success_if; reads JSON only)
  run_prod.py status --base ...

The runs of each job are listed in runs_table.json (written on the Pi by make_jobs.py, md5-pinned through
MANIFEST.md5). For every run, in table order:
  - skipped if DONE.json exists with the same input md5s (script, cluster, basis file, args): restart-safe;
  - 'cpks' runs (gate script cpks_ff_validate.py md5 0693a55d, or cpks_prod.py): P0d (smallest overlap eigenvalue
    >= 1e-7) is checked BEFORE the run (below: stop and ask); the E2 field is read from the cluster JSON
    ('ewald_correction_field_au') and passed as --uniform-field=<F0>; the memory limit is --max-memory (TD-5:
    4500 DZ/(D+d), 3000 d-aug/TZ; PYSCF_MAX_MEMORY is overridden by the script);
  - every run is wrapped in /usr/bin/time -v; VmRSS/VmSwap of the process are sampled every 60 s; if RSS + swap
    exceeds 6.0 GiB the run is stopped (P0g, stop rule);
  - after a cpks run, P0a-P0g are evaluated (NaN-safe: a bare Cl- has beta = 0 and 0/0 ratio fields, which are
    reported, never judged) and written to p0.json; a failing run is invalid and rerun once; the same failure twice
    -> exit 3 (stop and report the exact error); 'cmd' runs pass when their verdict JSON says pass (V checks, T8, T10)
    or, for T verdicts that have no stop rule, when the command exits 0;
  - PYSCF_TMPDIR = <base>/tmp/<run id>, emptied (its own files only) after the run.
Environment required (runner job: threads 4 + extra_env): OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
OMP_NUM_THREADS=4 (BLAS A/B of 24 Nov); anything else -> exit 2.
"""
import argparse, glob, hashlib, json, math, os, shlex, signal, subprocess, sys, threading, time

PY = "/data/venvs/pyscfprop_20261120/bin/python"
GIB6_KB = 6 * 1024 * 1024          # P0g: max RSS + peak swap <= 6.0 GiB
SAMPLE_S = 60


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def now():
    return time.strftime("%Y-%m-%dT%H:%M:%S%z")


class Ctx:
    def __init__(self, base, py=PY):
        self.base = base
        self.py = py
        self.table = json.load(open(os.path.join(base, "runs_table.json")))
        self.log_path = os.path.join(base, "logs", "driver.log")
        os.makedirs(os.path.dirname(self.log_path), exist_ok=True)

    def p(self, rel):
        return rel if os.path.isabs(rel) else os.path.join(self.base, rel)

    def log(self, msg):
        line = f"{now()} {msg}"
        print(line, flush=True)
        with open(self.log_path, "a") as f:
            f.write(line + "\n")

    def runs(self, job):
        rs = [r for r in self.table["runs"] if r["job"] == job]
        if not rs:
            raise SystemExit(f"no runs for job {job}")
        return rs


# ------------------------------------------------------------------------------------------------ commands
def cpks_command(ctx, r):
    script = ctx.p("scripts/cpks_ff_validate.py" if r["script"] == "gate" else "scripts/cpks_prod.py")
    cl = ctx.p(r["cluster"])
    basis = ctx.p(r["basis"]) if r["basis"].endswith(".nw") else r["basis"]
    args = [ctx.py, "-I", script, "--cluster", cl, "--outdir", ctx.p(r["outdir"]), "--label", r["label"],
            "--basis", basis, "--xc", r["xc"], "--grid-level", str(r["grid_level"]), "--embed", r["embed"],
            "--max-memory", str(r["max_memory"])]
    if r.get("e2"):
        F0 = json.load(open(cl))["ewald_correction_field_au"]
        args.append("--uniform-field=" + ",".join(repr(float(x)) for x in F0))
    if r.get("ff"):
        args += ["--ff", "--cpks-fd"]
    if r.get("mm_radius"):
        args += ["--mm-radius", repr(float(r["mm_radius"]))]
    if r.get("no_df"):
        args.append("--no-df")
    if r.get("auxbasis"):
        args += ["--auxbasis", r["auxbasis"]]
    return args


def t8_policy(ctx, r):
    """Owner-approved T8 cycle cap (policy file, not in MANIFEST): {"max_cycles": N (9-20), "approved_by": ...}."""
    pf = r.get("t8_policy_file")
    if not pf or not os.path.exists(ctx.p(pf)):
        return None
    d = json.load(open(ctx.p(pf)))
    n = d.get("max_cycles")
    if not (isinstance(n, int) and 8 < n <= 20 and d.get("approved_by")):
        raise SystemExit(f"{pf}: needs an integer max_cycles in 9..20 and approved_by")
    return d


def cmd_command(ctx, r):
    out = []
    for x in r["argv"]:
        if x == "{PY}":
            out.append(ctx.py)
        elif x.startswith("{BASE}"):
            out.append(ctx.base + x[len("{BASE}"):])
        else:
            out.append(x)
    pol = t8_policy(ctx, r)
    if pol:
        out += ["--max-cycles", str(pol["max_cycles"])]
        ctx.log(f"{r['id']}: T8 cycle cap {pol['max_cycles']} from {r['t8_policy_file']} (approved by {pol['approved_by']})")
    return out


def input_md5s(ctx, r):
    files = {}
    if r["type"] == "cpks":
        files["script"] = ctx.p("scripts/cpks_ff_validate.py" if r["script"] == "gate" else "scripts/cpks_prod.py")
        files["cluster"] = ctx.p(r["cluster"])
        if r["basis"].endswith(".nw"):
            files["basis"] = ctx.p(r["basis"])
    for k in r.get("inputs", []):
        files[k] = ctx.p(k)
    out = {}
    for k, f in files.items():
        out[k] = md5(f) if os.path.exists(f) else None
    out["args"] = hashlib.md5(json.dumps({k: v for k, v in r.items() if k not in ("note",)}, sort_keys=True)
                              .encode()).hexdigest()
    return out


# ------------------------------------------------------------------------------------------------ execution
def sample_memory(pid_time, stop, rec, kill_kb):
    """Every SAMPLE_S s: VmRSS and VmSwap (kB) of the child of /usr/bin/time; stop the run above kill_kb."""
    child = None
    while not stop.is_set():
        try:
            if child is None:
                ch = open(f"/proc/{pid_time}/task/{pid_time}/children").read().split()
                child = int(ch[0]) if ch else None
            if child is not None:
                st = {}
                for line in open(f"/proc/{child}/status"):
                    if line.startswith(("VmRSS:", "VmSwap:", "VmHWM:")):
                        st[line.split(":")[0]] = int(line.split()[1])
                rss, swp = st.get("VmRSS", 0), st.get("VmSwap", 0)
                rec["samples"] += 1
                rec["peak_rss_kB"] = max(rec["peak_rss_kB"], rss)
                rec["peak_swap_kB"] = max(rec["peak_swap_kB"], swp)
                rec["peak_rss_plus_swap_kB"] = max(rec["peak_rss_plus_swap_kB"], rss + swp)
                if rss + swp > kill_kb:
                    rec["killed"] = f"RSS {rss} kB + swap {swp} kB > {kill_kb} kB (P0g)"
                    os.kill(child, signal.SIGTERM)
                    stop.wait(30)
                    try:
                        os.kill(child, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    return
        except (FileNotFoundError, ProcessLookupError, IndexError, ValueError):
            pass
        stop.wait(SAMPLE_S if child is not None else 2)


def execute(ctx, r, argv, outdir):
    os.makedirs(outdir, exist_ok=True)
    tmp = ctx.p(os.path.join("tmp", r["id"]))
    os.makedirs(tmp, exist_ok=True)
    env = dict(os.environ, PYSCF_TMPDIR=tmp)
    timef = os.path.join(outdir, "time.txt")
    logf = os.path.join(outdir, "run.log")
    cmd = ["/usr/bin/time", "-v", "-o", timef] + argv
    with open(os.path.join(outdir, "command.txt"), "w") as f:
        f.write(" ".join(shlex.quote(x) for x in cmd) + "\n")
    ctx.log(f"start {r['id']} ({r['job']}): {' '.join(shlex.quote(x) for x in argv[:6])} ...")
    t0 = time.time()
    mem = {"samples": 0, "peak_rss_kB": 0, "peak_swap_kB": 0, "peak_rss_plus_swap_kB": 0, "killed": None,
           "interval_s": SAMPLE_S}
    with open(logf, "a") as lf:
        proc = subprocess.Popen(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env, cwd=outdir)
        stop = threading.Event()
        th = threading.Thread(target=sample_memory, args=(proc.pid, stop, mem, GIB6_KB), daemon=True)
        th.start()
        rc = proc.wait()
        stop.set()
        th.join(timeout=40)
    wall = time.time() - t0
    maxrss = None
    if os.path.exists(timef):
        for line in open(timef):
            if "Maximum resident set size" in line:
                maxrss = int(line.split(":")[1])
    # empty the run's own PySCF scratch (regular files PySCF created; the directory is then removed if empty)
    left = []
    for f in glob.glob(os.path.join(tmp, "*")):
        if os.path.isfile(f):
            os.remove(f)
        else:
            left.append(f)
    if not left:
        os.rmdir(tmp)
    rec = {"rc": rc, "wall_s": round(wall, 1), "max_rss_kB": maxrss, "memory": mem, "tmp_left": left}
    rec["P0g_rss_plus_peak_swap_kB"] = None if maxrss is None else maxrss + mem["peak_swap_kB"]
    rec["P0g_pass"] = mem["killed"] is None and (maxrss is None or maxrss + mem["peak_swap_kB"] <= GIB6_KB)
    ctx.log(f"end {r['id']} rc={rc} wall={wall:.0f}s maxRSS={maxrss} kB peak swap={mem['peak_swap_kB']} kB")
    return rec


def finite(x):
    return x is not None and isinstance(x, (int, float)) and math.isfinite(x)


def p0_cpks(ctx, r, exe):
    """P0a-P0g for one gate-script / cpks_prod.py run (DESIGN.md 9). NaN-safe."""
    out = {"run": r["id"], "checks": {}, "info": {}}
    c = out["checks"]
    rp = os.path.join(ctx.p(r["outdir"]), "results.json")
    if not os.path.exists(rp):
        out["error"] = "results.json missing"
        out["pass"] = False
        return out
    res = json.load(open(rp))
    c["finished"] = "end" in res.get("meta", {})
    s0 = res.get("scf0", {})
    args = res.get("meta", {}).get("args", {})
    c["P0a"] = bool(s0.get("converged") and (s0.get("cycles") or 0) <= 200 and args.get("conv_tol") == 1e-12
                    and args.get("conv_tol_grad") == 1e-8)
    cp = res.get("cpks", {})
    resid, own = cp.get("cpks_residual_max_abs"), cp.get("alpha_own_solve_max_abs_diff_vs_pkg")
    c["P0b"] = bool(finite(resid) and resid <= 1e-6 and finite(own) and own <= 1e-6)
    import numpy as np
    al = np.array(cp.get("alpha_pkg", {}).get("tensor_au", np.full((3, 3), np.nan)), float)
    w = np.linalg.eigvalsh(0.5 * (al + al.T)) if np.isfinite(al).all() else [float("nan")]
    c["P0c"] = bool(np.isfinite(w).all() and min(w) > 0)
    out["info"]["alpha_min_eig_au"] = float(min(w))
    c["P0d"] = exe.get("P0d_min_overlap_eig") is not None and (exe["P0d_min_overlap_eig"] >= 1e-7 or
                                                               "P0d_approved_exception" in exe)
    out["info"]["P0d_min_overlap_eig"] = exe.get("P0d_min_overlap_eig")
    out["info"]["n_overlap_eig_le_1e-6_removed_by_pyscf"] = exe.get("n_overlap_eig_le_1e-6_removed_by_pyscf")
    if "P0d_approved_exception" in exe:
        out["info"]["P0d_approved_exception"] = exe["P0d_approved_exception"]
    cl = json.load(open(ctx.p(r["cluster"])))
    p0e = {}
    if r["embed"] == "pc":
        q_mm = math.fsum(cl["mm"]["charges"])
        p0e["mm_plus_qm_charge"] = q_mm + cl["qm"]["charge"]
        p0e["min_qm_mm_distance_A"] = cl["mm"]["min_qm_mm_distance_A"]
        p0e["cell_charge_sum"] = cl.get("cell_charge_sum")
        ok = abs(p0e["mm_plus_qm_charge"]) <= 1e-10 and p0e["min_qm_mm_distance_A"] >= 1.3
        if p0e["cell_charge_sum"] is not None:
            ok = ok and abs(p0e["cell_charge_sum"]) <= 1e-10
        else:
            p0e["cell_charge_sum_note"] = "not recorded (gate cluster: not an E2 cluster)"
        if r.get("qm") in ("anion", "anionpair"):
            p0e["homo_eV"] = s0.get("homo_eV")
            ok = ok and finite(s0.get("homo_eV")) and s0["homo_eV"] < 0
        if r.get("e2"):
            F0 = cl["ewald_correction_field_au"]
            p0e["uniform_field_matches_cluster"] = bool(np.allclose(res.get("uniform_field_au", []), F0, rtol=0,
                                                                    atol=1e-15))
            ok = ok and p0e["uniform_field_matches_cluster"]
        else:
            p0e["uniform_field_zero"] = bool(np.allclose(res.get("uniform_field_au", [1]), 0))
            ok = ok and p0e["uniform_field_zero"]
        c["P0e"] = bool(ok)
    else:
        p0e["note"] = "bare ion: no MM checks"
        if r.get("qm") in ("anion", "anionpair"):
            p0e["homo_eV_info_only"] = s0.get("homo_eV")
        c["P0e"] = True
    out["info"]["P0e"] = p0e
    e3 = cp.get("E3_xc_frob_over_beta_A_frob")
    out["info"]["P0f_E3xc_over_betaA"] = e3 if finite(e3) else None
    out["info"]["beta_A_frob_au"] = cp.get("beta_A", {}).get("frobenius_au")
    if not finite(e3):
        out["info"]["P0f_note"] = "E3_xc/|beta_A| not finite (beta_A ~ 0, e.g. bare Cl-): reported, no criterion"
    c["P0g"] = bool(exe.get("P0g_pass"))
    out["info"]["P0g_rss_plus_peak_swap_kB"] = exe.get("P0g_rss_plus_peak_swap_kB")
    out["pass"] = bool(c["finished"] and all(c.values()) and exe.get("rc") == 0)
    return out


def p0_cmd(ctx, r, exe):
    out = {"run": r["id"], "rc": exe.get("rc")}
    ok = exe.get("rc") == 0 and exe.get("P0g_pass")
    pj = r.get("pass_json")
    if pj:
        p = ctx.p(pj)
        if os.path.exists(p):
            d = json.load(open(p))
            key = r.get("pass_key", "pass")
            val = d
            for k in key.split("."):
                val = val.get(k) if isinstance(val, dict) else None
            out["pass_json"] = {"path": p, "key": key, "value": val}
            ok = ok and val is True
        else:
            out["pass_json"] = {"path": p, "missing": True}
            ok = False
    for f in r.get("outputs", []):
        if not os.path.exists(ctx.p(f)):
            out.setdefault("missing_outputs", []).append(f)
            ok = False
    if r.get("cluster_checks"):
        out["clusters"] = {}
        for f in r["cluster_checks"]:
            p = ctx.p(f)
            if not os.path.exists(p):
                out["clusters"][f] = "missing"
                ok = False
                continue
            cl = json.load(open(p))
            e = {"mm_plus_qm": math.fsum(cl["mm"]["charges"]) + cl["qm"]["charge"],
                 "min_qm_mm_distance_A": cl["mm"]["min_qm_mm_distance_A"], "cell_charge_sum": cl["cell_charge_sum"],
                 "ewald_selftest": cl["embedding_diagnostic"]["ewald_selftest_rocksalt_madelung"],
                 "ewald_param_check": cl["embedding_diagnostic"]["ewald_param_check_max_abs_diff_au"]}
            e["pass"] = bool(abs(e["mm_plus_qm"]) <= 1e-10 and e["min_qm_mm_distance_A"] >= 1.3 and
                             abs(e["cell_charge_sum"]) <= 1e-10 and abs(e["ewald_selftest"] - 1.747565) < 5e-7 and
                             e["ewald_param_check"] <= 1e-10)
            out["clusters"][f] = e
            ok = ok and e["pass"]
    out["pass"] = bool(ok)
    return out


P0D_APPROVED_POLICY = "pyscf_default_canonical_orthogonalisation_1e-6"


def min_overlap_eig(ctx, r):
    """Smallest eigenvalue of the AO overlap and the number of eigenvalues <= 1e-6 (removed by PySCF 2.14's SCF
    kernel by default: scf.hf.remove_overlap_zero_eigenvalue = True, overlap_zero_eigenvalue_threshold = 1e-6)."""
    from pyscf import gto
    import numpy as np
    cl = json.load(open(ctx.p(r["cluster"])))
    basis = ctx.p(r["basis"]) if r["basis"].endswith(".nw") else r["basis"]
    mol = gto.M(atom=[(s, tuple(p)) for s, p in zip(cl["qm"]["symbols"], cl["qm"]["positions_A"])], unit="Angstrom",
                charge=int(cl["qm"]["charge"]), spin=0, basis=basis, verbose=0)
    e = np.linalg.eigvalsh(mol.intor_symmetric("int1e_ovlp"))
    return float(e.min()), int((e <= 1e-6).sum())


def condition_met(ctx, r):
    cond = r.get("condition")
    if not cond:
        return True
    kind, path, key = cond.split(":")
    p = ctx.p(path)
    if not os.path.exists(p):
        return False
    val = json.load(open(p)).get(key)
    return {"false": val is False, "true": val is True, "route_A": isinstance(val, str) and val.startswith("A")}[kind]


def do_run(ctx, r):
    outdir = ctx.p(r["outdir"])
    os.makedirs(outdir, exist_ok=True)
    donep = os.path.join(outdir, "DONE.json")
    cur = input_md5s(ctx, r)
    if os.path.exists(donep) and json.load(open(donep)).get("inputs_md5") == cur:
        ctx.log(f"skip {r['id']} (DONE, inputs unchanged)")
        return 0
    if not condition_met(ctx, r):
        json.dump({"run": r["id"], "skipped": True, "condition": r["condition"], "time": now()},
                  open(os.path.join(outdir, "SKIPPED.json"), "w"), indent=1)
        ctx.log(f"not needed {r['id']} (condition {r['condition']} not met)")
        return 0
    attp = os.path.join(outdir, "attempts.json")
    attempts = json.load(open(attp)) if os.path.exists(attp) else []
    while True:
        pre = {}
        if r["type"] == "cpks":
            pre["P0d_min_overlap_eig"], pre["n_overlap_eig_le_1e-6_removed_by_pyscf"] = min_overlap_eig(ctx, r)
            if pre["P0d_min_overlap_eig"] < 1e-7:
                ap = r.get("p0d_approval_file")
                appr = json.load(open(ctx.p(ap))) if ap and os.path.exists(ctx.p(ap)) else None
                if appr and appr.get("policy") == P0D_APPROVED_POLICY and r["id"] in appr.get("runs", []):
                    pre["P0d_approved_exception"] = appr
                    ctx.log(f"P0d {r['id']}: smallest overlap eigenvalue {pre['P0d_min_overlap_eig']:.3e} < 1e-7; "
                            f"approved exception ({ap}): PySCF's default canonical orthogonalisation removes "
                            f"{pre['n_overlap_eig_le_1e-6_removed_by_pyscf']} eigenvectors <= 1e-6")
                else:
                    ctx.log(f"STOP {r['id']}: P0d smallest overlap eigenvalue {pre['P0d_min_overlap_eig']:.3e} < 1e-7 "
                            f"(DESIGN.md 9 P0d: stop and ask). PySCF 2.14 would remove "
                            f"{pre['n_overlap_eig_le_1e-6_removed_by_pyscf']} eigenvectors <= 1e-6 by default "
                            f"(scf.hf.remove_overlap_zero_eigenvalue). To run under that after the owner's approval, "
                            f"write {ap or '(no approval file defined for this run)'} (SUBMIT.md)")
                    return 3
            argv = cpks_command(ctx, r)
        else:
            argv = cmd_command(ctx, r)
        att = {"start": now(), "argv": argv}
        attempts.append(att)
        json.dump(attempts, open(attp, "w"), indent=1)
        # a finished previous attempt's results.json is moved aside, so the run starts clean (FF checkpoint kept)
        for f in ("results.json", "verdict.json", "p0.json"):
            fp = os.path.join(outdir, f)
            if os.path.exists(fp):
                os.replace(fp, os.path.join(outdir, f"{f}.attempt{len(attempts) - 1}"))
        exe = run_exe = execute(ctx, r, argv, outdir)
        exe.update(pre)
        p0 = p0_cpks(ctx, r, exe) if r["type"] == "cpks" else p0_cmd(ctx, r, exe)
        p0["execution"] = run_exe
        json.dump(p0, open(os.path.join(outdir, "p0.json"), "w"), indent=1)
        att.update(end=now(), rc=exe["rc"], pass_=p0["pass"],
                   failure=None if p0["pass"] else json.dumps({k: v for k, v in p0.get("checks", {}).items()
                                                               if v is False} or {"rc": exe["rc"]}))
        json.dump(attempts, open(attp, "w"), indent=1)
        if p0["pass"]:
            json.dump({"run": r["id"], "inputs_md5": cur, "time": now(), "p0": p0}, open(donep, "w"), indent=1)
            ctx.log(f"PASS {r['id']}")
            return 0
        failed = [x for x in attempts if "end" in x and not x.get("pass_")]
        ctx.log(f"FAIL {r['id']}: {att['failure']} (failed attempts: {len(failed)})")
        if exe["memory"]["killed"]:
            ctx.log(f"STOP {r['id']}: {exe['memory']['killed']}")
            return 3
        if r.get("no_rerun"):
            ctx.log(f"STOP {r['id']}: deterministic check failed; no rerun (see {outdir}/run.log and p0.json)")
            return 3
        if len(failed) >= 2 and failed[-1]["failure"] == failed[-2]["failure"]:
            ctx.log(f"STOP {r['id']}: the same failure twice: {failed[-1]['failure']} (see {outdir}/run.log)")
            return 3
        if len(failed) >= 2:
            ctx.log(f"STOP {r['id']}: two failed attempts ({failed[-2]['failure']} / {failed[-1]['failure']})")
            return 3


def check_env():
    want = {"OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OMP_NUM_THREADS": "4"}
    bad = {k: os.environ.get(k) for k, v in want.items() if os.environ.get(k) != v}
    if bad:
        print(f"environment is not the BLAS A/B setting {want}: {bad}", file=sys.stderr)
        sys.exit(2)


def cmd_run(a):
    ctx = Ctx(a.base, a.python)
    if not a.no_env_check:
        check_env()
    for d in ("v", "verdicts", "og", "clusters", "charges", "runs", "steps", "tmp", "logs"):
        os.makedirs(ctx.p(d), exist_ok=True)
    ctx.log(f"job {a.job}: {len(ctx.runs(a.job))} runs; host {os.uname().nodename}")
    for r in ctx.runs(a.job):
        rc = do_run(ctx, r)
        if rc:
            ctx.log(f"job {a.job} STOPPED at {r['id']} (exit {rc})")
            return rc
    ctx.log(f"job {a.job} complete")
    return cmd_check(a, quiet=True)


def cmd_check(a, quiet=False):
    ctx = Ctx(a.base, getattr(a, "python", PY))
    n, ok, bad = 0, 0, []
    for r in ctx.runs(a.job):
        od = ctx.p(r["outdir"])
        n += 1
        if os.path.exists(os.path.join(od, "SKIPPED.json")) and r.get("condition"):
            ok += 1
            continue
        dp = os.path.join(od, "DONE.json")
        if os.path.exists(dp) and json.load(open(dp))["p0"]["pass"]:
            ok += 1
        else:
            bad.append(r["id"])
    line = f"JOB_CHECK {'PASS' if ok == n else 'FAIL'} {a.job} {ok}/{n}" + (f" missing/failed: {bad}" if bad else "")
    print(line)
    return 0 if ok == n else 1


def cmd_status(a):
    ctx = Ctx(a.base)
    for r in ctx.table["runs"]:
        od = ctx.p(r["outdir"])
        st = "done" if os.path.exists(os.path.join(od, "DONE.json")) else \
            "skipped" if os.path.exists(os.path.join(od, "SKIPPED.json")) else \
            "attempted" if os.path.exists(os.path.join(od, "attempts.json")) else "-"
        print(f"{r['job']:28s} {r['id']:24s} {st}")
    return 0


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    for name in ("run", "check"):
        p = sp.add_parser(name)
        p.add_argument("--base", required=True)
        p.add_argument("--job", required=True)
        p.add_argument("--python", default=PY)
        p.add_argument("--no-env-check", action="store_true", help="tests only")
    p = sp.add_parser("status")
    p.add_argument("--base", required=True)
    a = ap.parse_args()
    sys.exit({"run": cmd_run, "check": cmd_check, "status": cmd_status}[a.cmd](a))


if __name__ == "__main__":
    main()
