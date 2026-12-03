#!/usr/bin/env python3
"""SA_SO4 V4: the msi ABINIT 10.8.3 optic reruns (validation/v4/SA_SO4/RUNBOOK.md §5 item 6), 29 Nov 2026. The SA_SO4
twin of validation/v4/SA_Cl/msi_reruns_20261126/make_reruns.py (same route, legs, checks and job shape; SA_SO4
constants). Writes the inputs, the msi sulfa-runner jobs, ORDER.txt and the manifests of this folder from the records.
PREPARE ONLY: it stages nothing and submits nothing (stage_msi.sh stages, SUBMIT.md has the lead's commands).

  python3 validation/v4/SA_SO4/msi_reruns_20261129/make_reruns.py [--after none] [--no-pbe-scan] [--evk-pending]
          [--no-verify-md5]

Decisions this follows (none is made here):
  * Anantha, 26 Nov 2026 ~06:55 IST, "Use 1e-10 guard. Yes." (validation/v4/SA_Cl/diag_sc1e-10/NAN_GUARD.md,
    validation/v4/SA_SO4/GUARD_20261126.md): every new optic input whose scissor would be 0 gets scissor = 1.0E-10 Ha
    (the literal is copied from the guarded VM input, not typed); NC-scissor inputs unchanged; every optic run is
    followed by the NaN gate and stops on it.
  * (i) A3_prod rerun: the guarded VM input optic_A3prod_gsr.in byte for byte (s6 ran it with ABINIT 10.0.3 on 28 Nov);
    the reference is the guarded VM leg optic_A3prod_wfk (its 7 output files are md5-identical to the gsr leg's). The
    IBZ WFK is not on the Pi (p2 excluded it), so msi reads the GSR, as for SA_Cl (V4_PLAN_DRAFT §3 item 4; V4-C
    check 6 on s6: GSR = WFK identical).
  * (ii) the production variants on the A3 route: the make_inputs templates of record (stage_v4/nb6/SA_SO4, = the s6
    work copy, md5 from the p2 pull's MD5SUMS.pull) with (a) the &FILES block of the A3_prod input (A3 EVK x3 + IBZ
    GSR) in place of the DFPT/full-BZ names, (b) the NC scissor of results/stage2/SA_SO4/scissor_nc.json (%.10f, as
    SA_Cl), (c) optic_pbe: scissor 0 -> the guard. Nothing else changes (asserted; diffs in inputs/DIFFS.txt).
  * (iii) the band scan of the plan (V4_PLAN_DRAFT §3 table: 2.4 / 3 / 4.5 / 6 x nocc 304 = 732 / 912 / 1368 / 1824):
    at the NC scissor (hse_nbs*, as SA_Cl's scan; 1824 = optic_hse) and, unless --no-pbe-scan, the PBE scan
    (pbe_nbs*, scissor 0 of record -> the guard; RUNBOOK §5 item 6 names these templates; SA_Cl did not run them).
  * Not generated: optic_expedge (SA_SO4 has no experimental-edge scissor of record: results/stage2/SA_SO4 has only
    scissor_nc.json; V4_PLAN_DRAFT §5 "There is no expedge variant") and the +-300 meV scan legs (as SA_Cl).

Sources (Pi archive, md5 of record = s6):
  * the guarded VM legs and the V4 records: /root/sulfa-nlo-archive/skdt3/s6/runs/v4/SA_SO4 (p1 pull, MD5SUMS.pull
    78d3211c; the A3 EVK md5 of record are in its outputs_small.md5, written on s6 after the V4 legs);
  * the production IBZ GSR and the optic templates: .../conv/nb6/SA_SO4/03_abinit_optics_final (p2 pull, d0c5c630);
  * the three A3 EVKs (1.17 GB each): EVK_DIR (pull_a3evk_s6.sh). p1's `-size -2G` left them on s6 (find rounds sizes
    up to whole GiB, so a 1.09-GiB file counts as 2G). With --evk-pending the package is written with their md5 of
    record and the size 'pending'; stage_msi.sh refuses such a package (re-run without --evk-pending after the pull:
    inputs and jobs do not change).
"""
import argparse
import difflib
import hashlib
import importlib.util
import json
import math
import os
import re
import sys

sys.dont_write_bytecode = True

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", "..", "..", ".."))
SACL_PKG = os.path.join(REPO, "validation", "v4", "SA_Cl", "msi_reruns_20261126")     # the model package
ARCH = "/root/sulfa-nlo-archive/skdt3/s6/runs"
V4 = f"{ARCH}/v4/SA_SO4"                                     # p1: guarded V4 legs, s6 28 Nov 00:27-06:00 UTC
PROD = f"{ARCH}/conv/nb6/SA_SO4/03_abinit_optics_final"      # p2: production work copy (IBZ GSR, optic templates)
EVK_DIR = f"{ARCH}/v4/SA_SO4_a3evk"                          # pull_a3evk_s6.sh: run/a3o_{1,2,3}_EVK.nc + MD5SUMS.pull
PULL_LOGS = "/root/sulfa-nlo-archive/logs/pulls_20261129"
P1_LOG, P2_LOG = f"{PULL_LOGS}/p1_s6_v4.log", f"{PULL_LOGS}/p2_s6_gs.log"
TEMPL = os.path.join(REPO, "stage_v4", "nb6", "SA_SO4", "03_abinit_optics")
REPO_V4_INPUTS = os.path.join(REPO, "validation", "v4", "SA_SO4", "inputs")
GUARD_MD = os.path.join(REPO, "validation", "v4", "SA_SO4", "GUARD_20261126.md")
SCISSOR_JSON = os.path.join(REPO, "results", "stage2", "SA_SO4", "scissor_nc.json")
SCISSOR_JSON_MD5 = "d768d38b395616427d1b14c0365dffc0"      # summary.csv SA_SO4 scissor_NC row (M8, 18 Nov, a08a11e)
SUMMARY = os.path.join(REPO, "results", "summary.csv")
RUNNER = os.path.join(REPO, "vm", "runner", "sulfa_runner.py")
RUNNER_CFG = os.path.join(REPO, "validation", "b5_own_hw_20261124", "msi_sulfa-runner.json")
RUNNER_CFG_MD5 = "193dbb6693d454fe1574d6af5fa03d19"          # = msi /etc/sulfa-runner.json (read 29 Nov 01:5x UTC)
MSI_CAPACITY = 2                                             # msi runner: "capacity 2 cores"
GATE = os.path.join(REPO, "tools", "optic_nan_check.py")
GATE_MD5 = "e0d17c332e464418cdc17dec2a05d9d4"                # track A, 26 Nov (NAN_GATE.md)
CHECK_RERUN = os.path.join(REPO, "validation", "optic1083", "reruns", "check_rerun.py")
CHECK_RERUN_MD5 = "317c0a9b87f58f354d33318e2b0fe204"         # pinned by reruns/MD5SUMS; copied, never edited
SACL_MSI = "/root/sulfa-nlo-archive/msi/v4_reruns/SA_Cl"     # msi 10.8.3 timing record (the SA_Cl reruns, 26 Nov)
BASE = "/data/runs/v4_reruns/SA_SO4"                         # on msi
PREFIX = "V4R-SA_SO4-"
NBS_REF, NBS_PROD, NOCC = 456, 1824, 304                     # RUNBOOK §2 (nbs_ref), plan table (6 x nocc)
TAGS = ["0001_0001", "0002_0002", "0003_0003", "0002_0003", "0001_0003", "0001_0002"]   # lin_comp 11,22,33,23,13,12
EVK_NAMES = ["a3o_1_EVK.nc", "a3o_2_EVK.nc", "a3o_3_EVK.nc"]
REF_LEGS = ["optic_A3prod_wfk", "optic_A3prod_gsr"]          # guarded VM legs; the first is the reference of (i)
PLACEHOLDER = {"scissor_Ha": "__SCISSOR_HSE_HA__", "scissor_plus300meV_Ha": "__SCISSOR_HSE_PLUS_0.3EV_HA__",
               "scissor_minus300meV_Ha": "__SCISSOR_HSE_MINUS_0.3EV_HA__"}
SCAN = {732, 912, 1368, 1824}                                # V4_PLAN_DRAFT §3 table: 2.4 / 3 / 4.5 / 6 x nocc 304
# (stem, source: "guard" = the guarded VM A3_prod input / a template file name, scissor: None = as the source,
#  "guard" = the guarded input's scissor literal, or a scissor_nc.json key; part of the plan)
LEGS = [
    ("optic_A3prod_gsr", "guard", None, "(i) A3_prod rerun, = the guarded VM input byte for byte"),
    ("optic_hse", "optic_hse.in", "scissor_Ha", "(ii) production, NC scissor"),
    ("optic_pbe", "optic_pbe.in", "guard", "(ii) production, PBE (scissor 0 of record -> 1.0E-10 guard)"),
    ("optic_hse_plus300meV", "optic_hse_plus300meV.in", "scissor_plus300meV_Ha", "(ii) production, NC scissor + 0.3 eV"),
    ("optic_hse_minus300meV", "optic_hse_minus300meV.in", "scissor_minus300meV_Ha", "(ii) production, NC scissor - 0.3 eV"),
    ("optic_hse_nbs1368", "optic_hse_nbs1368.in", "scissor_Ha", "(iii) band scan, NC scissor"),
    ("optic_hse_nbs912", "optic_hse_nbs912.in", "scissor_Ha", "(iii) band scan, NC scissor"),
    ("optic_hse_nbs732", "optic_hse_nbs732.in", "scissor_Ha", "(iii) band scan, NC scissor"),
]
PBE_SCAN = [
    ("optic_pbe_nbs1368", "optic_pbe_nbs1368.in", "guard", "(iii) band scan, PBE (scissor 0 of record -> 1.0E-10 guard)"),
    ("optic_pbe_nbs912", "optic_pbe_nbs912.in", "guard", "(iii) band scan, PBE (scissor 0 of record -> 1.0E-10 guard)"),
    ("optic_pbe_nbs732", "optic_pbe_nbs732.in", "guard", "(iii) band scan, PBE (scissor 0 of record -> 1.0E-10 guard)"),
]
FILES_RE = re.compile(r"^&FILES\n(?: (?:ddkfile_[123]|wfkfile) *= '[^']+',?\n){4}/\n", re.M)
SC_RE = re.compile(r"^ scissor    = ([^,\n]+),\n", re.M)
NBS_RE = re.compile(r"^ nband_sum  = (\d+)\n", re.M)
MEM_MARGIN_KB = 1048576                                      # 1 GiB above the measured peak (memory pre-check, est.)


def die(msg):
    sys.exit(f"[make_reruns] STOP: {msg}")


def md5f(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def md5s(text):
    return hashlib.md5(text.encode()).hexdigest()


def record(md5sums, rel):
    """md5 of `rel` in an archive md5 list (md5sum format)"""
    for line in open(md5sums):
        h, _, name = line.rstrip("\n").partition("  ")
        if name == rel:
            return h
    die(f"{rel} is not in {md5sums}")


def one(rx, s, what):
    m = rx.findall(s)
    if len(m) != 1:
        die(f"{what}: expected one match of {rx.pattern!r}, found {len(m)}")
    return m[0]


def pull_ok(log, src, dest):
    """the pull log's last line is PULL_OK for src -> dest, and its MD5SUMS.pull md5 is the archive file's"""
    if not os.path.isfile(log):
        die(f"{log} does not exist")
    last = (open(log).read().strip().splitlines() or [""])[-1]
    m = re.match(rf"^PULL_OK s6:{re.escape(src)} -> {re.escape(dest)} (\d+) files \S+ MD5SUMS\.pull ([0-9a-f]{{8}})$", last)
    if not m:
        die(f"{log}: last line is not PULL_OK for {src} -> {dest}: {last!r}")
    ms = os.path.join(dest, "MD5SUMS.pull")
    if md5f(ms)[:8] != m.group(2) or sum(1 for _ in open(ms)) != int(m.group(1)):
        die(f"{ms} does not match its pull log ({m.group(2)}, {m.group(1)} files)")
    return md5f(ms)


def load_runner():
    spec = importlib.util.spec_from_file_location("sulfa_runner_repo", RUNNER)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def wall_s(timefile):
    el = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", open(timefile).read()).group(1)
    p = [float(x) for x in el.split(":")]
    return p[-1] + 60 * p[-2] + (3600 * p[-3] if len(p) > 2 else 0)


def estimates(nk_so4, nmesh_so4):
    """msi 1-rank linopt cost from the 8 SA_Cl V4 msi reruns (same binary c038e3cd, same machine, same A3 route,
    26 Nov; archive MD5SUMS checked here): seconds between consecutive linopt files (one component each) /
    (nkpt x nband_sum^2 x nmesh); the SA_SO4 legs scale with it. Peak RSS: the guarded VM A3_prod legs (s6)."""
    ms = os.path.join(SACL_MSI, "MD5SUMS")
    per_leg = {}
    for leg in sorted(os.listdir(os.path.join(SACL_MSI, "run"))):
        d = os.path.join(SACL_MSI, "run", leg)
        files = [os.path.join(d, f"{leg}_{t}-linopt.out") for t in TAGS] + [os.path.join(d, f"{leg}.in"),
                                                                             os.path.join(d, f"{leg}.time"),
                                                                             os.path.join(d, f"{leg}.log")]
        for f in files:
            if md5f(f) != record(ms, os.path.relpath(f, SACL_MSI)):
                die(f"{f}: md5 is not its archive record")
        mt = sorted(os.stat(f).st_mtime for f in files[:6])
        gaps = [b - a for a, b in zip(mt, mt[1:])]
        log = open(files[-1]).read()
        nk = int(re.search(r"nkpt,mband\s*=\s*(\d+)\s+(\d+)", log).group(1))
        inp = open(files[6]).read()
        nbs = int(one(NBS_RE, inp, f"{leg}.in"))
        dom = float(re.search(r"domega\s*=\s*([\d.]+)", inp).group(1))
        mxo = float(re.search(r"maxomega\s*=\s*([\d.]+)", inp).group(1))
        nmesh = int(round(mxo / dom))
        mg = sum(gaps) / len(gaps)
        w = wall_s(files[7])
        per_leg[leg] = dict(nkpt=nk, nband_sum=nbs, nmesh=nmesh, seconds_per_component=gaps, wall_s=w,
                            setup_s=w - 6 * mg, s_per_k_pair_freq=mg / (nk * nbs ** 2 * nmesh))
    rates = [v["s_per_k_pair_freq"] for v in per_leg.values()]
    rss = [int(re.search(r"Maximum resident set size \(kbytes\): (\d+)",
                         open(os.path.join(V4, "run", f"{s}.in.time")).read()).group(1)) for s in REF_LEGS]
    sacl_rss = [int(re.search(r"Maximum resident set size \(kbytes\): (\d+)",
                              open(os.path.join(SACL_MSI, "run", leg, f"{leg}.time")).read()).group(1)) for leg in per_leg]
    return dict(source=dict(run=f"{SACL_MSI}/run/* (msi, 10.8.3 c038e3cd, 1 rank, 26 Nov; SA_Cl nkpt 9, mband 1796)",
                            per_leg=per_leg, rate_min=min(rates), rate_max=max(rates)),
                so4=dict(nkpt=nk_so4, nmesh=nmesh_so4, components=6),
                peak_rss=dict(source=f"{V4}/run/optic_A3prod_{{wfk,gsr}}.in.time (s6, 10.0.3, 3 ranks: GNU time max RSS "
                                     "of one rank; optic holds the three EVK arrays and pmat in full on every rank, "
                                     "validation/optic1083/RESULT.md (e), so 1 rank on msi needs the same: SA_Cl VM "
                                     "2771500/2776420 kB vs msi 1 rank 10.8.3 2772048-2772664 kB)",
                              kB=rss, sacl_msi_kB=sacl_rss),
                rate=sum(rates) / len(rates))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--after", default="none",
                    help="a job the first leg waits for; 'none' (default) = no dependency: msi is idle, the legs only "
                         "depend on each other")
    ap.add_argument("--no-pbe-scan", action="store_true", help="leave out the three PBE band-scan legs (SA_Cl's set)")
    ap.add_argument("--evk-pending", action="store_true",
                    help="the A3 EVKs are not on the Pi yet: use their md5 of record (s6 outputs_small.md5), size "
                         "'pending' (stage_msi.sh refuses such a package)")
    ap.add_argument("--no-verify-md5", action="store_true", help="skip re-reading the 3.5 GB of sources on the Pi")
    A = ap.parse_args()
    legs_plan = LEGS + ([] if A.no_pbe_scan else PBE_SCAN)

    # ---- pulls and records
    p1 = pull_ok(P1_LOG, "/data/runs/v4/SA_SO4", V4)
    p2 = pull_ok(P2_LOG, "/data/runs/conv/nb6/SA_SO4/03_abinit_optics", PROD)
    v4_ms, prod_ms = os.path.join(V4, "MD5SUMS.pull"), os.path.join(PROD, "MD5SUMS.pull")
    outs_small = os.path.join(V4, "outputs_small.md5")
    if md5f(outs_small) != record(v4_ms, "outputs_small.md5"):
        die(f"{outs_small} does not match the p1 MD5SUMS.pull")
    if md5f(SCISSOR_JSON) != SCISSOR_JSON_MD5:
        die(f"{SCISSOR_JSON} md5 is not {SCISSOR_JSON_MD5}")
    sc = json.load(open(SCISSOR_JSON))
    if sc["system"] != "SA_SO4" or sc["nocc"] != NOCC:
        die("scissor_nc.json is not SA_SO4's (or nocc is not 304)")
    row = [l for l in open(SUMMARY, newline="") if l.startswith("SA_SO4,scissor_NC,")]
    if len(row) != 1 or float(row[0].split(",")[2]) != sc["scissor_eV"] or "%.7f" % sc["scissor_Ha"] not in row[0]:
        die("results/summary.csv SA_SO4 scissor_NC row does not match scissor_nc.json")
    ha_ev = sc["scissor_eV"] / sc["scissor_Ha"]                   # the record's own eV/Ha ratio
    for k in ("scissor_plus300meV_Ha", "scissor_minus300meV_Ha"):  # +-0.3 eV consistency of the record
        d = abs(abs(sc[k] - sc["scissor_Ha"]) * ha_ev - 0.3)
        if d > 1e-4:
            die(f"{k} is not scissor_Ha +- 0.3 eV (off by {d:.1e} eV)")
    if md5f(RUNNER_CFG) != RUNNER_CFG_MD5:
        die(f"{RUNNER_CFG} md5 changed: re-read msi /etc/sulfa-runner.json")
    for p, h in ((GATE, GATE_MD5), (CHECK_RERUN, CHECK_RERUN_MD5)):
        if md5f(p) != h:
            die(f"{p} md5 is not {h} (pinned)")
    guard_in = os.path.join(V4, "inputs", "optic_A3prod_gsr.in")
    g_md5 = md5f(guard_in)
    if not (g_md5 == record(v4_ms, "inputs/optic_A3prod_gsr.in") == record(v4_ms, "run/optic_A3prod_gsr.in")
            == md5f(os.path.join(REPO_V4_INPUTS, "optic_A3prod_gsr.in"))
            == record(os.path.join(REPO, "validation", "v4", "SA_SO4", "INPUTS_MD5.txt"), "optic_A3prod_gsr.in")):
        die("guarded optic_A3prod_gsr.in: archive inputs/ and run/, the repo copy and INPUTS_MD5.txt disagree")
    guard = open(guard_in).read()
    # the guarded and the 18 Nov (scissor 0) A3_prod input differ only in the scissor line (GUARD_20261126.md §1 table)
    gm = re.search(r"^\| `inputs/optic_A3prod_gsr\.in` \| ([0-9a-f]{32}) \| ([0-9a-f]{32}) \|$", open(GUARD_MD).read(), re.M)
    if not gm or gm.group(2) != g_md5:
        die("GUARD_20261126.md has no old/new md5 row for optic_A3prod_gsr.in matching the archive")
    guard_sc = one(SC_RE, guard, "guarded input")
    tmpl_pbe_sc = one(SC_RE, open(os.path.join(TEMPL, "optic_pbe.in")).read(), "optic_pbe.in")
    unguard = SC_RE.sub(lambda m: f" scissor    = {tmpl_pbe_sc},\n", guard, count=1)
    if md5s(unguard) != gm.group(1):
        die("the guarded A3_prod input with the template's scissor-0 line is not the 18 Nov input (GUARD_20261126.md)")
    if float(guard_sc) != 1.0e-10:
        die(f"guarded scissor literal {guard_sc!r} is not 1e-10")
    if int(one(NBS_RE, guard, "guarded input")) != NBS_REF:
        die(f"guarded A3_prod input: nband_sum is not nbs_ref {NBS_REF} (RUNBOOK §2)")
    guard_files = FILES_RE.search(guard).group(0)
    names = re.findall(r"= '([^']+)'", guard_files)
    if names != EVK_NAMES + ["nscf_ibzo_GSR.nc"]:
        die(f"&FILES names {names} are not the A3 EVKs + the IBZ GSR")
    # the VM reference legs: 7 outputs each, md5-identical between wfk and gsr
    out_names = lambda s: [f"{s}_{t}-linopt.out" for t in TAGS] + [f"{s}_OPTIC.nc"]   # noqa: E731
    if not all(record(v4_ms, "run/" + a) == record(v4_ms, "run/" + b)
               for a, b in zip(out_names(REF_LEGS[0]), out_names(REF_LEGS[1]))):
        die("the guarded VM wfk and gsr legs differ: choose the reference explicitly")

    # ---- inputs
    os.makedirs(os.path.join(HERE, "inputs"), exist_ok=True)
    gen, diffs, legs = {}, [], []
    for stem, src, scs, what in legs_plan:
        if src == "guard":
            text, tmpl_path = guard, guard_in
        else:
            tmpl_path = os.path.join(TEMPL, src)
            if md5f(tmpl_path) != record(prod_ms, src):
                die(f"template {tmpl_path} differs from the s6 work copy (archive {prod_ms})")
            tmpl = open(tmpl_path).read()
            one(FILES_RE, tmpl, src)
            text = FILES_RE.sub(lambda m: guard_files, tmpl, count=1)
            old = one(SC_RE, text, src)
            if scs == "guard":
                if float(old) != 0.0:
                    die(f"{src}: scissor {old} is not 0, the guard does not apply")
                new = guard_sc
            else:
                if old != PLACEHOLDER[scs]:
                    die(f"{src}: scissor field {old!r} is not the placeholder {PLACEHOLDER[scs]!r} of {scs}")
                new = "%.10f" % sc[scs]
            text = SC_RE.sub(lambda m: f" scissor    = {new},\n", text, count=1)
        if "__" in text:
            die(f"{stem}: a placeholder is left")
        nbs = int(one(NBS_RE, text, stem))
        want_nbs = int(re.search(r"_nbs(\d+)$", stem).group(1)) if "_nbs" in stem else (NBS_REF if src == "guard" else NBS_PROD)
        if nbs != want_nbs or (src != "guard" and nbs not in SCAN):
            die(f"{stem}: nband_sum {nbs}, expected {want_nbs} (plan set {sorted(SCAN)})")
        if src != "guard" and nbs > NBS_PROD:
            die(f"{stem}: nband_sum {nbs} > the production {NBS_PROD}")
        # everything except scissor and nband_sum equals the guarded A3_prod input
        strip = lambda s: [l for l in s.splitlines() if not (l.startswith(" scissor ") or l.startswith(" nband_sum "))]  # noqa: E731
        if strip(text) != strip(guard):
            die(f"{stem}: differs from the guarded A3_prod input beyond scissor/nband_sum")
        scv = float(one(SC_RE, text, stem))
        if scv <= 0.0:
            die(f"{stem}: scissor {scv} is not > 0 (NaN guard rule)")
        p = os.path.join(HERE, "inputs", stem + ".in")
        with open(p, "w") as f:
            f.write(text)
        gen[stem] = md5f(p)
        legs.append(dict(stem=stem, what=what, source=tmpl_path, source_md5=md5f(tmpl_path), nband_sum=nbs,
                         scissor_literal=one(SC_RE, text, stem), scissor_Ha=scv,
                         scissor_source=("as the guarded VM input" if scs is None else
                                         "guard literal of the guarded VM input" if scs == "guard" else
                                         f"scissor_nc.json {scs}")))
        for label, a, aname in (("its source", open(tmpl_path).read(), tmpl_path), ("guarded A3_prod input", guard, guard_in)):
            d = list(difflib.unified_diff(a.splitlines(), text.splitlines(), aname, f"inputs/{stem}.in", lineterm="", n=0))
            diffs.append(f"### inputs/{stem}.in vs {label}" + (" (identical)" if not d else "") + "\n" + "\n".join(d) + "\n")
    if md5s(open(os.path.join(HERE, "inputs", "optic_A3prod_gsr.in")).read()) != g_md5:
        die("inputs/optic_A3prod_gsr.in is not the guarded VM input byte for byte")
    stale = sorted(f for f in os.listdir(os.path.join(HERE, "inputs")) if f.endswith(".in") and f[:-3] not in gen)
    if stale:
        die(f"inputs/ holds inputs this run does not generate: {stale} (move them aside)")
    with open(os.path.join(HERE, "inputs", "INPUTS_MD5.txt"), "w") as f:
        f.writelines(f"{h}  {s}.in\n" for s, h in gen.items())
    with open(os.path.join(HERE, "inputs", "DIFFS.txt"), "w") as f:
        f.write("# make_reruns.py: each generated input against its source (template or guarded VM input) and against "
                "the guarded VM A3_prod input\n" + "\n".join(diffs))

    # ---- sources and reference legs (md5 from the archive records; sizes from the files)
    rows = []
    evk_present = all(os.path.isfile(os.path.join(EVK_DIR, "run", n)) for n in EVK_NAMES)
    if not evk_present and not A.evk_pending:
        die(f"the A3 EVKs are not in {EVK_DIR}/run (pull_a3evk_s6.sh), and --evk-pending was not given")
    if evk_present and A.evk_pending:
        die("--evk-pending given but the A3 EVKs are on the Pi: re-run without it")
    for n in EVK_NAMES:
        h = record(outs_small, n)                                 # written on s6 after the V4 legs (p1 archive)
        if evk_present and record(os.path.join(EVK_DIR, "MD5SUMS.pull"), "run/" + n) != h:
            die(f"{EVK_DIR}/MD5SUMS.pull: {n} is not the s6 record {h}")
        rows.append((f"src/{n}", os.path.join(EVK_DIR, "run", n), h))
    rows.append(("src/nscf_ibzo_GSR.nc", os.path.join(PROD, "nscf_ibzo_GSR.nc"), record(prod_ms, "nscf_ibzo_GSR.nc")))
    for leg in REF_LEGS:
        for n in out_names(leg) + [f"{leg}.in", f"{leg}.in.log", f"{leg}.in.time"]:
            rows.append((f"ref/{leg}/{n}", os.path.join(V4, "run", n), record(v4_ms, "run/" + n)))
    src_rows = []
    for dest, pi, h in rows:
        if not os.path.isfile(pi):
            src_rows.append((dest, pi, "pending", h))
            continue
        if not A.no_verify_md5 and md5f(pi) != h:
            die(f"{pi}: md5 on the Pi is not the record {h}")
        src_rows.append((dest, pi, os.stat(pi).st_size, h))
    with open(os.path.join(HERE, "SOURCES.tsv"), "w") as f:
        f.write("# dest (under BASE on msi)\tPi path\tbytes\tmd5 (= archive MD5SUMS.pull / s6 outputs_small.md5 = s6)\n")
        f.writelines(f"{d}\t{p}\t{s}\t{h}\n" for d, p, s, h in src_rows)
    with open(os.path.join(HERE, "src_MD5SUMS.txt"), "w") as f:       # staged as BASE/src/MD5SUMS (run_leg.sh)
        f.writelines(f"{h}  {d[4:]}\n" for d, p, s, h in src_rows if d.startswith("src/"))

    # ---- estimates (est.)
    vmlog = open(os.path.join(V4, "run", "optic_A3prod_gsr.in.log")).read()
    nk_so4, mband = (int(x) for x in re.search(r"nkpt,mband\s*=\s*(\d+)\s+(\d+)", vmlog).groups())
    dom = float(re.search(r"domega\s*=\s*([\d.]+)", guard).group(1))
    mxo = float(re.search(r"maxomega\s*=\s*([\d.]+)", guard).group(1))
    E = estimates(nk_so4, int(round(mxo / dom)))
    E["so4"]["mband"] = mband
    setup_s = (5, 30, 180)            # EVK read 3.5 GB + md5 of the 4 sources (3.5 GB) + swap at the read peak (est.)
    for L in legs:
        c = E["rate"] * nk_so4 * L["nband_sum"] ** 2 * E["so4"]["nmesh"] * 6
        L["est_wall_s"] = dict(low=round(c + setup_s[0]), central=round(c + setup_s[1]), high=round(1.5 * c + setup_s[2]))
        L["timeout_h"] = round(max(0.25, math.ceil(3 * L["est_wall_s"]["high"] / 3600 / 0.05) * 0.05), 2)
    E["legs"] = {L["stem"]: L["est_wall_s"] for L in legs}
    peak_kB = max(E["peak_rss"]["kB"])
    E["peak_rss_est_GB"] = round(peak_kB * 1024 / 1e9, 2)
    E["mem_precheck_kB"] = peak_kB + MEM_MARGIN_KB
    E["note"] = ("est.: linopt time scales as nkpt x nband_sum^2 x nmesh x components (SA_Cl msi rate spread "
                 f"{E['source']['rate_min']:.4e}-{E['source']['rate_max']:.4e}); high = 1.5 x (laptop under sustained "
                 "load) + 180 s (EVK read + swap); peak RSS does not depend on nband_sum (arrays sized by mband "
                 f"{mband}); msi MemTotal 7,298,856 kB, so the read peak swaps (est. 0.3-0.6 GB; M1/M4 precedent)")

    # ---- jobs
    R = load_runner()
    cfg = json.load(open(RUNNER_CFG))
    run_md5 = md5f(os.path.join(HERE, "run_leg.sh"))
    cmp_md5 = md5f(os.path.join(HERE, "cmp_a3prod_1083.py"))
    pin = lambda path, h: (f"[ \"$(md5sum < {path} | cut -d' ' -f1)\" = {h} ] || "     # noqa: E731
                           f"{{ echo '{path}: md5 is not {h}'; exit 4; }}")
    memchk = (f"awk '/^MemAvailable:/{{a=$2}} /^SwapFree:/{{s=$2}} END{{if (a+s < {E['mem_precheck_kB']}) {{print "
              f"\"memory pre-check: MemAvailable+SwapFree \" a+s \" kB < {E['mem_precheck_kB']} kB (peak {peak_kB} kB + "
              f"1 GiB): stop other work on msi, then retry\"; exit 1}}}}' /proc/meminfo || exit 6")
    jobs, order, dep = {}, [], A.after
    for i, L in enumerate(legs):
        s = L["stem"]
        jid = PREFIX + s
        files = [f"{s}_{t}-linopt.out" for t in TAGS] + [f"{s}_OPTIC.nc"]
        jobs[jid] = {
            "commands": [
                f"{memchk}; {pin(BASE + '/tools/run_leg.sh', run_md5)}; bash {BASE}/tools/run_leg.sh {BASE} {s}",
                f"{pin(BASE + '/tools/optic_nan_check.py', GATE_MD5)}; /usr/bin/python3 -I {BASE}/tools/optic_nan_check.py "
                f"{' '.join(files)} > nan_gate_{s}.txt 2>&1; rc=$?; cat nan_gate_{s}.txt; exit $rc"],
            "cores": MSI_CAPACITY, "depends_on": [dep] if dep != "none" else [], "env": "abinit", "job_id": jid,
            "note": (f"SA_SO4 V4 msi 10.8.3 optic rerun {L['what']} (validation/v4/SA_SO4/msi_reruns_20261129, RUNBOOK "
                     f"§5 item 6): {s}.in md5 {gen[s]}, nband_sum {L['nband_sum']}, scissor {L['scissor_literal']} Ha "
                     f"({L['scissor_source']}), linear only (6 components), A3 EVK x3 + IBZ GSR from {BASE}/src; optic "
                     f"10.8.3 c038e3cd, 1 rank on the whole machine (cores 2: nothing runs beside it); memory "
                     f"pre-check MemAvailable+SwapFree >= {E['mem_precheck_kB']} kB (exit 6); then the NaN gate "
                     f"(tools/optic_nan_check.py e0d17c33; Anantha 26 Nov rule 3), which must print OPTIC_NAN_CHECK "
                     f"PASS 6 (OPTIC.nc is gated by {PREFIX}gate_all in env py); est. "
                     f"{L['est_wall_s']['central'] / 60:.1f} min ({L['est_wall_s']['low'] / 60:.1f}-"
                     f"{L['est_wall_s']['high'] / 60:.1f}), peak RSS ~{E['peak_rss_est_GB']} GB (msi swaps at the "
                     f"EVK read, est.)"),
            "ranks": 1, "rerun_on_interrupt": True, "restartable": False,
            "success_if": [f"grep -q 'Calculation completed' {s}.log",
                           f"tail -n 1 nan_gate_{s}.txt | grep -qx 'OPTIC_NAN_CHECK PASS 6'"],
            "threads": 1, "timeout_h": L["timeout_h"], "workdir": f"{BASE}/run/{s}"}
        order.append(jid)
        dep = jid
        if s == "optic_A3prod_gsr":
            cj = PREFIX + "cmp_A3prod"
            t = f"{BASE}/tools"
            jobs[cj] = {
                "commands": [
                    f"{pin(t + '/cmp_a3prod_1083.py', cmp_md5)}; {pin(t + '/check_rerun.py', CHECK_RERUN_MD5)}; "
                    f"{pin(t + '/optic_nan_check.py', GATE_MD5)}; python3 -I {t}/cmp_a3prod_1083.py "
                    f"--ref-dir {BASE}/ref/optic_A3prod_wfk --ref-stem optic_A3prod_wfk --ref-log optic_A3prod_wfk.in.log "
                    f"--test-dir {BASE}/run/optic_A3prod_gsr --test-stem optic_A3prod_gsr --test-log optic_A3prod_gsr.log "
                    f"--vm-gsr-input {BASE}/ref/optic_A3prod_gsr/optic_A3prod_gsr.in --limit 1.3e-7 "
                    f"--json {BASE}/cmp/A3prod_1083_vs_vm.json > {BASE}/cmp/A3prod_1083_vs_vm.txt 2>&1; rc=$?; "
                    f"cat {BASE}/cmp/A3prod_1083_vs_vm.txt; exit $rc"],
                "cores": 1, "depends_on": [dep], "env": "py", "job_id": cj,
                "note": ("SA_SO4 V4 rerun check (i): msi 10.8.3 optic_A3prod_gsr vs the guarded VM leg optic_A3prod_wfk "
                         "(s6, 10.0.3; md5-identical to the VM gsr leg), limit 1.3e-7 of max (RUNBOOK §5 item 6): linopt "
                         "text via check_rerun.file_cmp (unchanged) and OPTIC.nc linopt_epsilon, NaN gate on both "
                         "(h5py), consistency. Exit 0 whenever the VERDICT / NC_DECISIVE lines were written (PASS or "
                         "FAIL: read cmp/A3prod_1083_vs_vm.txt), 2 = could not run. A FAIL verdict does not stop the "
                         "chain, except NaN/Inf: success_if also needs the comparator's NaN gate line 'nan_gate ref "
                         "OPTIC_NAN_CHECK PASS 7 | test OPTIC_NAN_CHECK PASS 7' (Anantha 26 Nov rule 3: stop on NaN); "
                         "no number of the later legs is used before the lead accepts this verdict (SUBMIT.md)."),
                "ranks": 0, "rerun_on_interrupt": True, "restartable": False,
                "success_if": (f"test -s {BASE}/cmp/A3prod_1083_vs_vm.json && grep -q '^VERDICT ' {BASE}/cmp/A3prod_1083_vs_vm.txt"
                               f" && grep -qxF 'nan_gate ref OPTIC_NAN_CHECK PASS 7 | test OPTIC_NAN_CHECK PASS 7' "
                               f"{BASE}/cmp/A3prod_1083_vs_vm.txt"),
                "threads": 1, "timeout_h": 0.25, "workdir": f"{BASE}/cmp"}
            order.append(cj)
            dep = cj
    n_all = 7 * (len(legs) + len(REF_LEGS))
    gj = PREFIX + "gate_all"
    jobs[gj] = {
        "commands": [f"{pin(BASE + '/tools/optic_nan_check.py', GATE_MD5)}; python3 -I {BASE}/tools/optic_nan_check.py "
                     f"--require-nc {BASE}/run {BASE}/ref --json {BASE}/cmp/nan_gate_all.json > {BASE}/cmp/nan_gate_all.txt "
                     f"2>&1; rc=$?; cat {BASE}/cmp/nan_gate_all.txt; exit $rc"],
        "cores": 1, "depends_on": [dep], "env": "py", "job_id": gj,
        "note": (f"SA_SO4 V4 msi reruns: NaN gate over every leg and the two VM reference legs with OPTIC.nc read (h5py, "
                 f"--require-nc): must print OPTIC_NAN_CHECK PASS {n_all} ({len(legs)} + {len(REF_LEGS)} legs x 6 linopt "
                 f"+ OPTIC.nc). Last job of the chain."),
        "ranks": 0, "rerun_on_interrupt": True, "restartable": False,
        "success_if": f"tail -n 1 {BASE}/cmp/nan_gate_all.txt | grep -qx 'OPTIC_NAN_CHECK PASS {n_all}'",
        "threads": 1, "timeout_h": 0.25, "workdir": f"{BASE}/cmp"}
    order.append(gj)
    os.makedirs(os.path.join(HERE, "jobs"), exist_ok=True)
    stale = sorted(f for f in os.listdir(os.path.join(HERE, "jobs")) if f.endswith(".json") and f[:-5] not in jobs)
    if stale:
        die(f"jobs/ holds jobs this run does not generate: {stale} (move them aside)")
    for jid in order:
        try:
            R.normalize_job(jobs[jid], jid, f"/data/queue/{jid}", cfg, MSI_CAPACITY)
        except R.JobError as e:
            die(f"{jid}: the msi runner would reject it: {e}")
        with open(os.path.join(HERE, "jobs", jid + ".json"), "w") as f:
            json.dump(jobs[jid], f, indent=1)
            f.write("\n")
    with open(os.path.join(HERE, "jobs", "ORDER.txt"), "w") as f:
        f.writelines(j + "\n" for j in order)
    with open(os.path.join(HERE, "jobs", "JOBS_MD5.txt"), "w") as f:
        f.writelines(f"{md5f(os.path.join(HERE, 'jobs', j + '.json'))}  {j}.json\n" for j in order)

    # ---- estimates and plan record
    tot = {k: sum(L["est_wall_s"][k] for L in legs) + 2 * 60 for k in ("low", "central", "high")}
    E["chain_total_s"] = tot
    E["legs_detail"] = legs
    E["after"], E["order"], E["pbe_scan"] = A.after, order, not A.no_pbe_scan
    E["records"] = dict(p1_MD5SUMS_pull=p1, p2_MD5SUMS_pull=p2, outputs_small_md5=md5f(outs_small),
                        scissor_nc_json=SCISSOR_JSON_MD5, evk_on_pi=evk_present)
    E["staged_bytes"] = (None if any(s == "pending" for d, p, s, h in src_rows)
                         else sum(s for d, p, s, h in src_rows))
    with open(os.path.join(HERE, "ESTIMATES.json"), "w") as f:
        json.dump(E, f, indent=1)
        f.write("\n")
    # ---- script diffs against the SA_Cl package (the model)
    with open(os.path.join(HERE, "SCRIPT_DIFFS_vs_SA_Cl.txt"), "w") as f:
        f.write(f"# make_reruns.py: this package's scripts against the SA_Cl package ({os.path.relpath(SACL_PKG, REPO)})\n")
        for n in ("run_leg.sh", "cmp_a3prod_1083.py", "stage_msi.sh", "pull_msi.sh", "test_cmp_a3prod_1083.py",
                  "make_reruns.py"):
            a, b = os.path.join(SACL_PKG, n), os.path.join(HERE, n)
            d = list(difflib.unified_diff(open(a).read().splitlines(), open(b).read().splitlines(),
                                          f"SA_Cl/{n} ({md5f(a)[:8]})", f"SA_SO4/{n} ({md5f(b)[:8]})", lineterm=""))
            f.write(f"### {n}: {len([l for l in d if l[:1] in '+-' and l[:3] not in ('+++', '---')])} changed lines\n")
            if n in ("run_leg.sh", "cmp_a3prod_1083.py"):
                f.write("\n".join(d) + "\n")
    # ---- staging manifest (paths under BASE) and the package MD5SUMS
    man = [(h, d) for d, p, s, h in src_rows]
    man += [(gen[s], f"inputs/{s}.in") for s in gen]
    man += [(md5f(os.path.join(HERE, "inputs", "INPUTS_MD5.txt")), "inputs/INPUTS_MD5.txt")]
    man += [(md5f(os.path.join(HERE, "src_MD5SUMS.txt")), "src/MD5SUMS")]
    man += [(md5f(os.path.join(HERE, "jobs", j + ".json")), f"jobs/{j}.json") for j in order]
    man += [(md5f(os.path.join(HERE, "jobs", "ORDER.txt")), "jobs/ORDER.txt")]
    man += [(run_md5, "tools/run_leg.sh"), (cmp_md5, "tools/cmp_a3prod_1083.py"), (GATE_MD5, "tools/optic_nan_check.py"),
            (CHECK_RERUN_MD5, "tools/check_rerun.py"),
            (md5f(os.path.join(HERE, "check_gsr_ref.py")), "tools/check_gsr_ref.py")]
    with open(os.path.join(HERE, "MANIFEST.md5"), "w") as f:
        f.writelines(f"{h}  {d}\n" for h, d in man)
    pkg = ["make_reruns.py", "run_leg.sh", "cmp_a3prod_1083.py", "check_gsr_ref.py", "stage_msi.sh", "pull_msi.sh",
           "pull_a3evk_s6.sh", "test_cmp_a3prod_1083.py", "SOURCES.tsv", "src_MD5SUMS.txt", "MANIFEST.md5",
           "ESTIMATES.json", "SCRIPT_DIFFS_vs_SA_Cl.txt", "inputs/INPUTS_MD5.txt", "inputs/DIFFS.txt",
           "jobs/ORDER.txt", "jobs/JOBS_MD5.txt"] + [f"inputs/{s}.in" for s in gen] + [f"jobs/{j}.json" for j in order]
    with open(os.path.join(HERE, "MD5SUMS"), "w") as f:
        f.writelines(f"{md5f(os.path.join(HERE, p))}  {p}\n" for p in pkg if os.path.exists(os.path.join(HERE, p)))
    print(f"inputs: {len(gen)}  jobs: {len(order)} ({order[0]} ... {order[-1]})  staged bytes: "
          f"{E['staged_bytes'] if E['staged_bytes'] is not None else 'PENDING (A3 EVKs not on the Pi)'}")
    for L in legs:
        print(f"  {L['stem']:24s} nband_sum {L['nband_sum']:5d} scissor {L['scissor_literal']:>14s} Ha  est "
              f"{L['est_wall_s']['central'] / 60:5.1f} min ({L['est_wall_s']['low'] / 60:.1f}-{L['est_wall_s']['high'] / 60:.1f})"
              f"  timeout {L['timeout_h']:.2f} h  md5 {gen[L['stem']][:8]}")
    print(f"chain est. {tot['central'] / 3600:.2f} h ({tot['low'] / 3600:.2f}-{tot['high'] / 3600:.2f}); peak RSS est. "
          f"{E['peak_rss_est_GB']} GB; msi rate {E['rate']:.3e} s per k x band pair x frequency; NaN gate_all PASS {n_all}")
    print("MAKE_RERUNS_OK" + (" (EVK PENDING: stage_msi.sh will refuse until pull_a3evk_s6.sh + a re-run without "
                              "--evk-pending)" if not evk_present else ""))


if __name__ == "__main__":
    main()
