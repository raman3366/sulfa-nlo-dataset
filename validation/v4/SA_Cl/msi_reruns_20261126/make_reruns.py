#!/usr/bin/env python3
"""SA_Cl V4: the msi ABINIT 10.8.3 optic reruns (RUNBOOK §5 item 6; reports/resume_2026-11-24/PLAN.md §3, msi item 3),
26 Nov 2026. Writes the inputs, the msi sulfa-runner jobs, ORDER.txt and the manifests of this folder from the records.
PREPARE ONLY: it stages nothing and submits nothing (stage_msi.sh stages, SUBMIT.md has the lead's commands).

  python3 validation/v4/SA_Cl/msi_reruns_20261126/make_reruns.py [--after SA_NO3-b5_c03]
          [--hold SA_NO3-b5_c04,SA_NO3-b5_c05,SA_NO3-b5_c06,SA_NO3-b5_c07] [--no-verify-md5]

Decisions this follows (none is made here):
  * Anantha, 26 Nov 2026 ~06:55 IST, "Use 1e-10 guard. Yes." (validation/v4/SA_Cl/diag_sc1e-10/NAN_GUARD.md): every
    new optic input whose scissor would be 0 gets scissor = 1.0E-10 Ha (the literal is copied from the guarded VM
    input, not typed); NC-scissor inputs unchanged; every optic run is followed by the NaN gate and stops on it.
  * (i) A3_prod rerun: the guarded VM input optic_A3prod_gsr.in byte for byte (s3 ran it with ABINIT 10.0.3); the
    reference is the guarded VM leg optic_A3prod_wfk (its 7 output files are md5-identical to the gsr leg's). The
    IBZ WFK is not on the Pi, so msi reads the GSR, as the plan says (V4_PLAN_DRAFT §3 item 4).
  * (ii) the production variants on the A3 route: the make_inputs templates of record (stage_v4/nb6/SA_Cl, = the s3
    work copy archived on the Pi) with (a) the &FILES block of the A3_prod input (A3 EVK x3 + IBZ GSR) in place of the
    DFPT/full-BZ names, (b) the NC scissor of results/stage2/SA_Cl/scissor_nc.json (%.10f, as make_ar1083_inputs.py),
    (c) optic_pbe: scissor 0 -> the guard. Nothing else changes (asserted; diffs in inputs/DIFFS.txt).
  * (iii) the band scan at the NC scissor, nband_sum 656 / 816 / 1224 (+ 1632 = optic_hse), as the earlier 10.8.3
    scans (SA_ClO4, SA_NO3, SA_H2PO4 hse_nbs*). No scan leg has scissor 0, so none needs the guard.
  * Not generated: optic_expedge (SA_Cl has no experimental-edge scissor of record), the pbe and +-300 meV scan legs.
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
ARCH = "/root/sulfa-nlo-archive/skdt2/s3/runs"               # pulled from s3 with md5 on both ends (pull_v4_sacl.sh)
GUARD = f"{ARCH}/v4/SA_Cl_sc1e-10"                           # guarded V4-C legs, s3 25 Nov 19:05-19:08 UTC
V4 = f"{ARCH}/v4/SA_Cl"                                      # V4 run: the production A3 EVKs (a3, 25 Nov 16:20-19:34 UTC)
PROD = f"{ARCH}/conv/nb6/SA_Cl/03_abinit_optics"             # production work copy: IBZ NSCF GSR, optic templates
TEMPL = os.path.join(REPO, "stage_v4", "nb6", "SA_Cl", "03_abinit_optics")
SCISSOR_JSON = os.path.join(REPO, "results", "stage2", "SA_Cl", "scissor_nc.json")
SCISSOR_JSON_MD5 = "904da1899081cf62ec8bbc34b6fb1a71"      # summary.csv scissor_NC row (M8, 18 Nov)
RUNNER = os.path.join(REPO, "vm", "runner", "sulfa_runner.py")
RUNNER_CFG = os.path.join(REPO, "validation", "b5_own_hw_20261124", "msi_sulfa-runner.json")
RUNNER_CFG_MD5 = "193dbb6693d454fe1574d6af5fa03d19"          # = msi /etc/sulfa-runner.json (read 26 Nov 01:55 UTC)
MSI_CAPACITY = 2                                             # msi runner: "capacity 2 cores" (runner.log 26 Nov)
GATE = os.path.join(REPO, "tools", "optic_nan_check.py")
GATE_MD5 = "e0d17c332e464418cdc17dec2a05d9d4"                # track A, 26 Nov (NAN_GATE.md)
CHECK_RERUN = os.path.join(REPO, "validation", "optic1083", "reruns", "check_rerun.py")
CHECK_RERUN_MD5 = "317c0a9b87f58f354d33318e2b0fe204"         # pinned by reruns/MD5SUMS; copied, never edited
H2PO4_MSI = "/root/sulfa-nlo-archive/msi/ar1083/SA_H2PO4/production_ar1083"   # msi 10.8.3 timing record (M4)
BASE = "/data/runs/v4_reruns/SA_Cl"                          # on msi
PREFIX = "V4R-SA_Cl-"
TAGS = ["0001_0001", "0002_0002", "0003_0003", "0002_0003", "0001_0003", "0001_0002"]   # lin_comp 11,22,33,23,13,12
SRC = [("a3o_1_EVK.nc", V4, "run/a3o_1_EVK.nc"), ("a3o_2_EVK.nc", V4, "run/a3o_2_EVK.nc"),
       ("a3o_3_EVK.nc", V4, "run/a3o_3_EVK.nc"), ("nscf_ibzo_GSR.nc", PROD, "nscf_ibzo_GSR.nc")]
REF_LEGS = ["optic_A3prod_wfk", "optic_A3prod_gsr"]          # guarded VM legs; the first is the reference of (i)
PLACEHOLDER = {"scissor_Ha": "__SCISSOR_HSE_HA__", "scissor_plus300meV_Ha": "__SCISSOR_HSE_PLUS_0.3EV_HA__",
               "scissor_minus300meV_Ha": "__SCISSOR_HSE_MINUS_0.3EV_HA__"}
# (stem, source: "guard" = the guarded VM A3_prod input / a template file name, scissor: None = as the source,
#  "guard" = the guarded input's scissor literal, or a scissor_nc.json key; part of the plan)
LEGS = [
    ("optic_A3prod_gsr", "guard", None, "(i) A3_prod rerun, = the guarded VM input byte for byte"),
    ("optic_hse", "optic_hse.in", "scissor_Ha", "(ii) production, NC scissor"),
    ("optic_pbe", "optic_pbe.in", "guard", "(ii) production, PBE (scissor 0 of record -> 1.0E-10 guard)"),
    ("optic_hse_plus300meV", "optic_hse_plus300meV.in", "scissor_plus300meV_Ha", "(ii) production, NC scissor + 0.3 eV"),
    ("optic_hse_minus300meV", "optic_hse_minus300meV.in", "scissor_minus300meV_Ha", "(ii) production, NC scissor - 0.3 eV"),
    ("optic_hse_nbs1224", "optic_hse_nbs1224.in", "scissor_Ha", "(iii) band scan, NC scissor"),
    ("optic_hse_nbs816", "optic_hse_nbs816.in", "scissor_Ha", "(iii) band scan, NC scissor"),
    ("optic_hse_nbs656", "optic_hse_nbs656.in", "scissor_Ha", "(iii) band scan, NC scissor"),
]
SCAN = {656, 816, 1224, 1632}                                # V4_PLAN_DRAFT §3 table: 2.4 / 3 / 4.5 / 6 x nocc 272
FILES_RE = re.compile(r"^&FILES\n(?: (?:ddkfile_[123]|wfkfile) *= '[^']+',?\n){4}/\n", re.M)
SC_RE = re.compile(r"^ scissor    = ([^,\n]+),\n", re.M)
NBS_RE = re.compile(r"^ nband_sum  = (\d+)\n", re.M)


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
    """md5 of `rel` in an archive MD5SUMS file (md5sum format)"""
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


def load_runner():
    spec = importlib.util.spec_from_file_location("sulfa_runner_repo", RUNNER)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def estimates(nk_sacl, nmesh_sacl):
    """msi 1-rank linopt cost from the M4 SA_H2PO4 optic_pbe run (10.8.3, msi, 1 rank, 17 Nov): seconds between
    consecutive linopt files (one component each) / (nkpt x nband_sum^2 x nmesh); the SA_Cl legs scale with it."""
    files = sorted(os.path.join(H2PO4_MSI, f"optic_pbe_{t}-linopt.out") for t in TAGS)
    mt = sorted(os.stat(f).st_mtime for f in files)
    gaps = [b - a for a, b in zip(mt, mt[1:])]
    log = open(os.path.join(H2PO4_MSI, "optic_pbe.log")).read()
    nk = int(re.search(r"nkpt,mband\s*=\s*(\d+)\s+(\d+)", log).group(1))
    inp = open(os.path.join(H2PO4_MSI, "optic_pbe.in")).read()
    nbs = int(one(NBS_RE, inp, "H2PO4 optic_pbe.in"))
    dom = float(re.search(r"domega\s*=\s*([\d.]+)", inp).group(1))
    mxo = float(re.search(r"maxomega\s*=\s*([\d.]+)", inp).group(1))
    nmesh = int(round(mxo / dom))
    per = sum(gaps) / len(gaps)
    rate = per / (nk * nbs ** 2 * nmesh)
    rss = [int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", open(os.path.join(GUARD, "run", f"{s}.in.time")).read()).group(1))
           for s in REF_LEGS]
    return dict(source=dict(run=f"{H2PO4_MSI}/optic_pbe (msi, 10.8.3 c038e3cd, 1 rank, 17 Nov)",
                            seconds_per_component=gaps, mean_s=per, nkpt=nk, nband_sum=nbs, nmesh=nmesh,
                            s_per_k_pair_freq=rate),
                sacl=dict(nkpt=nk_sacl, nmesh=nmesh_sacl, components=6),
                peak_rss=dict(source=f"{GUARD}/run/optic_A3prod_{{wfk,gsr}}.in.time (s3, 10.0.3, 3 ranks: GNU time max RSS "
                                     "of one rank; optic holds the three EVK arrays and pmat in full on every rank, "
                                     "validation/optic1083/RESULT.md (e), so 1 rank on msi needs the same)",
                              kB=rss), rate=rate)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--after", default="SA_NO3-b5_c03",
                    help="the B5 chunk running now (the first leg waits for it); 'none' = no dependency (the first leg "
                         "then waits only for msi's two cores, so it also runs if that chunk fails)")
    ap.add_argument("--hold", default="SA_NO3-b5_c04,SA_NO3-b5_c05,SA_NO3-b5_c06,SA_NO3-b5_c07",
                    help="queued+ready B5 jobs ahead in FIFO, to be repointed behind the reruns (SUBMIT.md)")
    ap.add_argument("--hold-deps", default="SA_NO3-b5h_epscheck", help="their present depends_on (restored on revert)")
    ap.add_argument("--no-verify-md5", action="store_true", help="skip re-reading the 1.4 GB of sources on the Pi")
    A = ap.parse_args()

    # ---- records
    if md5f(SCISSOR_JSON) != SCISSOR_JSON_MD5:
        die(f"{SCISSOR_JSON} md5 is not {SCISSOR_JSON_MD5}")
    sc = json.load(open(SCISSOR_JSON))
    if sc["system"] != "SA_Cl":
        die("scissor_nc.json is not SA_Cl's")
    ha_ev = (sc["scissor_eV"]) / sc["scissor_Ha"]                 # the record's own eV/Ha ratio
    for k in ("scissor_plus300meV_Ha", "scissor_minus300meV_Ha"):  # +-0.3 eV consistency of the record
        d = abs(abs(sc[k] - sc["scissor_Ha"]) * ha_ev - 0.3)
        if d > 1e-4:
            die(f"{k} is not scissor_Ha +- 0.3 eV (off by {d:.1e} eV)")
    if md5f(RUNNER_CFG) != RUNNER_CFG_MD5:
        die(f"{RUNNER_CFG} md5 changed: re-read msi /etc/sulfa-runner.json")
    for p, h in ((GATE, GATE_MD5), (CHECK_RERUN, CHECK_RERUN_MD5)):
        if md5f(p) != h:
            die(f"{p} md5 is not {h} (pinned)")
    guard_in = os.path.join(GUARD, "inputs", "optic_A3prod_gsr.in")
    g_md5 = md5f(guard_in)
    if g_md5 != record(os.path.join(GUARD, "MD5SUMS"), "inputs/optic_A3prod_gsr.in") or \
            g_md5 != record(os.path.join(GUARD, "MD5SUMS"), "run/optic_A3prod_gsr.in"):
        die("guarded optic_A3prod_gsr.in does not match its MD5SUMS (inputs/ and run/)")
    guard = open(guard_in).read()
    unguard = open(os.path.join(V4, "inputs", "optic_A3prod_gsr.in")).read()
    dd = [l for l in difflib.ndiff(unguard.splitlines(), guard.splitlines()) if l[:1] in "+-"]
    if len(dd) != 2 or not all(SC_RE.match(l[2:] + "\n") for l in dd):
        die(f"guarded vs unguarded A3_prod input: expected only the scissor line to differ, got {dd}")
    guard_files = FILES_RE.search(guard).group(0)
    guard_sc = one(SC_RE, guard, "guarded input")
    if float(guard_sc) != 1.0e-10:
        die(f"guarded scissor literal {guard_sc!r} is not 1e-10")
    if one(NBS_RE, guard, "guarded input") != "408":
        die("guarded A3_prod input: nband_sum is not nbs_ref 408 (RUNBOOK §2)")
    # the four &FILES names = the source files to stage
    names = re.findall(r"= '([^']+)'", guard_files)
    if names != [s[0] for s in SRC]:
        die(f"&FILES names {names} != the staged sources {[s[0] for s in SRC]}")
    # the VM reference legs: 7 outputs each, md5-identical between wfk and gsr
    out_names = lambda s: [f"{s}_{t}-linopt.out" for t in TAGS] + [f"{s}_OPTIC.nc"]   # noqa: E731
    ident = [record(os.path.join(GUARD, "MD5SUMS"), "run/" + a) == record(os.path.join(GUARD, "MD5SUMS"), "run/" + b)
             for a, b in zip(out_names(REF_LEGS[0]), out_names(REF_LEGS[1]))]
    if not all(ident):
        die("the guarded VM wfk and gsr legs differ: choose the reference explicitly")

    # ---- inputs
    os.makedirs(os.path.join(HERE, "inputs"), exist_ok=True)
    gen, diffs, legs = {}, [], []
    for stem, src, scs, what in LEGS:
        if src == "guard":
            text, tmpl_path = guard, guard_in
        else:
            tmpl_path = os.path.join(TEMPL, src)
            t_md5 = md5f(tmpl_path)
            if t_md5 != record(os.path.join(PROD, "MD5SUMS"), src):
                die(f"template {tmpl_path} differs from the s3 work copy (archive {PROD}/MD5SUMS)")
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
        want_nbs = int(re.search(r"_nbs(\d+)$", stem).group(1)) if "_nbs" in stem else (408 if src == "guard" else 1632)
        if nbs != want_nbs or (src != "guard" and nbs not in SCAN):
            die(f"{stem}: nband_sum {nbs}, expected {want_nbs} (plan set {sorted(SCAN)})")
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
    with open(os.path.join(HERE, "inputs", "INPUTS_MD5.txt"), "w") as f:
        f.writelines(f"{h}  {s}.in\n" for s, h in gen.items())
    with open(os.path.join(HERE, "inputs", "DIFFS.txt"), "w") as f:
        f.write("# make_reruns.py: each generated input against its source (template or guarded VM input) and against "
                "the guarded VM A3_prod input\n" + "\n".join(diffs))

    # ---- sources and reference legs (md5 from the archive records; sizes from the files)
    rows = []
    for name, root, rel in SRC:
        rows.append((f"src/{name}", os.path.join(root, rel), record(os.path.join(root, "MD5SUMS"), rel)))
    for leg in REF_LEGS:
        for n in out_names(leg) + [f"{leg}.in", f"{leg}.in.log", f"{leg}.in.time"]:
            rows.append((f"ref/{leg}/{n}", os.path.join(GUARD, "run", n), record(os.path.join(GUARD, "MD5SUMS"), "run/" + n)))
    src_rows = []
    for dest, pi, h in rows:
        size = os.stat(pi).st_size
        if not A.no_verify_md5 and md5f(pi) != h:
            die(f"{pi}: md5 on the Pi is not the record {h}")
        src_rows.append((dest, pi, size, h))
    with open(os.path.join(HERE, "SOURCES.tsv"), "w") as f:
        f.write("# dest (under BASE on msi)\tPi path\tbytes\tmd5 (= archive MD5SUMS = s3, pull_v4_sacl.sh)\n")
        f.writelines(f"{d}\t{p}\t{s}\t{h}\n" for d, p, s, h in src_rows)
    with open(os.path.join(HERE, "src_MD5SUMS.txt"), "w") as f:       # staged as BASE/src/MD5SUMS (run_leg.sh)
        f.writelines(f"{h}  {d[4:]}\n" for d, p, s, h in src_rows if d.startswith("src/"))

    # ---- estimates (est.)
    vmlog = open(os.path.join(GUARD, "run", "optic_A3prod_gsr.in.log")).read()
    nk_sacl = int(re.search(r"nkpt,mband\s*=\s*(\d+)\s+(\d+)", vmlog).group(1))
    dom = float(re.search(r"domega\s*=\s*([\d.]+)", guard).group(1))
    mxo = float(re.search(r"maxomega\s*=\s*([\d.]+)", guard).group(1))
    E = estimates(nk_sacl, int(round(mxo / dom)))
    setup_s = (5, 20, 60)                       # EVK read 1.4 GB + md5 of the 4 sources + pmat2cart (est.)
    for L in legs:
        c = E["rate"] * nk_sacl * L["nband_sum"] ** 2 * E["sacl"]["nmesh"] * 6
        L["est_wall_s"] = dict(low=round(c + setup_s[0]), central=round(c + setup_s[1]), high=round(1.5 * c + setup_s[2]))
        L["timeout_h"] = round(max(0.25, math.ceil(3 * L["est_wall_s"]["high"] / 3600 / 0.05) * 0.05), 2)
    E["legs"] = {L["stem"]: L["est_wall_s"] for L in legs}
    E["peak_rss_est_GB"] = round(max(E["peak_rss"]["kB"]) * 1024 / 1e9, 2)
    E["note"] = ("est.: linopt time scales as nkpt x nband_sum^2 x nmesh x components; high = 1.5 x (laptop under "
                 "sustained load) + 60 s; peak RSS does not depend on nband_sum (arrays sized by mband 1796)")

    # ---- jobs
    R = load_runner()
    cfg = json.load(open(RUNNER_CFG))
    run_md5 = md5f(os.path.join(HERE, "run_leg.sh"))
    cmp_md5 = md5f(os.path.join(HERE, "cmp_a3prod_1083.py"))
    pin = lambda path, h: (f"[ \"$(md5sum < {path} | cut -d' ' -f1)\" = {h} ] || "     # noqa: E731
                           f"{{ echo '{path}: md5 is not {h}'; exit 4; }}")
    jobs, order, dep = {}, [], A.after
    for i, L in enumerate(legs):
        s = L["stem"]
        jid = PREFIX + s
        files = [f"{s}_{t}-linopt.out" for t in TAGS] + [f"{s}_OPTIC.nc"]
        jobs[jid] = {
            "commands": [
                f"{pin(BASE + '/tools/run_leg.sh', run_md5)}; bash {BASE}/tools/run_leg.sh {BASE} {s}",
                f"{pin(BASE + '/tools/optic_nan_check.py', GATE_MD5)}; /usr/bin/python3 -I {BASE}/tools/optic_nan_check.py "
                f"{' '.join(files)} > nan_gate_{s}.txt 2>&1; rc=$?; cat nan_gate_{s}.txt; exit $rc"],
            "cores": MSI_CAPACITY, "depends_on": [dep] if dep != "none" else [], "env": "abinit", "job_id": jid,
            "note": (f"SA_Cl V4 msi 10.8.3 optic rerun {L['what']} (validation/v4/SA_Cl/msi_reruns_20261126, RUNBOOK §5 "
                     f"item 6): {s}.in md5 {gen[s]}, nband_sum {L['nband_sum']}, scissor {L['scissor_literal']} Ha "
                     f"({L['scissor_source']}), linear only (6 components), A3 EVK x3 + IBZ GSR from {BASE}/src; optic "
                     f"10.8.3 c038e3cd, 1 rank on the whole machine (cores 2: nothing runs beside it; B5 waits by "
                     f"repoint); then the NaN gate (tools/optic_nan_check.py e0d17c33; Anantha 26 Nov rule 3), which "
                     f"must print OPTIC_NAN_CHECK PASS 6 (OPTIC.nc is gated by {PREFIX}gate_all in env py); est. "
                     f"{L['est_wall_s']['central'] / 60:.1f} min ({L['est_wall_s']['low'] / 60:.1f}-"
                     f"{L['est_wall_s']['high'] / 60:.1f}), peak RSS ~{E['peak_rss_est_GB']} GB"),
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
                "note": ("SA_Cl V4 rerun check (i): msi 10.8.3 optic_A3prod_gsr vs the guarded VM leg optic_A3prod_wfk "
                         "(s3, 10.0.3; md5-identical to the VM gsr leg), limit 1.3e-7 of max (RUNBOOK §5 item 6): linopt "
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
        "note": (f"SA_Cl V4 msi reruns: NaN gate over every leg and the two VM reference legs with OPTIC.nc read (h5py, "
                 f"--require-nc): must print OPTIC_NAN_CHECK PASS {n_all} ({len(legs)} + {len(REF_LEGS)} legs x 6 linopt "
                 f"+ OPTIC.nc). Last job of the chain: the repointed B5 chunks wait for it (SUBMIT.md)."),
        "ranks": 0, "rerun_on_interrupt": True, "restartable": False,
        "success_if": f"tail -n 1 {BASE}/cmp/nan_gate_all.txt | grep -qx 'OPTIC_NAN_CHECK PASS {n_all}'",
        "threads": 1, "timeout_h": 0.25, "workdir": f"{BASE}/cmp"}
    order.append(gj)
    os.makedirs(os.path.join(HERE, "jobs"), exist_ok=True)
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
    hold = [x for x in A.hold.split(",") if x]
    with open(os.path.join(HERE, "jobs", "REPOINT.txt"), "w") as f:
        f.write(f"# B5 jobs queued and ready ahead of the reruns in FIFO: depends_on [{A.hold_deps}] -> "
                f"[{A.hold_deps},{gj}] after the submit; revert = back to [{A.hold_deps}]\n")
        for h in hold:
            f.write(f"repoint {h} {A.hold_deps},{gj}\nrevert  {h} {A.hold_deps}\n")

    # ---- estimates and plan record
    tot = {k: sum(L["est_wall_s"][k] for L in legs) + 2 * 60 for k in ("low", "central", "high")}
    E["chain_total_s"] = tot
    E["legs_detail"] = legs
    E["after"], E["hold"], E["order"] = A.after, hold, order
    E["staged_bytes"] = sum(s for d, p, s, h in src_rows)
    with open(os.path.join(HERE, "ESTIMATES.json"), "w") as f:
        json.dump(E, f, indent=1)
        f.write("\n")
    # ---- staging manifest (paths under BASE) and the package MD5SUMS
    man = [(h, d) for d, p, s, h in src_rows]
    man += [(gen[s], f"inputs/{s}.in") for s in gen]
    man += [(md5f(os.path.join(HERE, "inputs", "INPUTS_MD5.txt")), "inputs/INPUTS_MD5.txt")]
    man += [(md5f(os.path.join(HERE, "src_MD5SUMS.txt")), "src/MD5SUMS")]
    man += [(md5f(os.path.join(HERE, "jobs", j + ".json")), f"jobs/{j}.json") for j in order]
    man += [(md5f(os.path.join(HERE, "jobs", "ORDER.txt")), "jobs/ORDER.txt")]
    man += [(run_md5, "tools/run_leg.sh"), (cmp_md5, "tools/cmp_a3prod_1083.py"), (GATE_MD5, "tools/optic_nan_check.py"),
            (CHECK_RERUN_MD5, "tools/check_rerun.py")]
    with open(os.path.join(HERE, "MANIFEST.md5"), "w") as f:
        f.writelines(f"{h}  {d}\n" for h, d in man)
    pkg = ["make_reruns.py", "run_leg.sh", "cmp_a3prod_1083.py", "stage_msi.sh", "pull_msi.sh", "test_cmp_a3prod_1083.py",
           "SOURCES.tsv", "src_MD5SUMS.txt", "MANIFEST.md5", "ESTIMATES.json", "inputs/INPUTS_MD5.txt", "inputs/DIFFS.txt",
           "jobs/ORDER.txt", "jobs/JOBS_MD5.txt", "jobs/REPOINT.txt"] + \
          [f"inputs/{s}.in" for s in gen] + [f"jobs/{j}.json" for j in order]
    with open(os.path.join(HERE, "MD5SUMS"), "w") as f:
        f.writelines(f"{md5f(os.path.join(HERE, p))}  {p}\n" for p in pkg if os.path.exists(os.path.join(HERE, p)))
    print(f"inputs: {len(gen)}  jobs: {len(order)} ({order[0]} ... {order[-1]})  staged bytes: {E['staged_bytes']}")
    for L in legs:
        print(f"  {L['stem']:24s} nband_sum {L['nband_sum']:5d} scissor {L['scissor_literal']:>14s} Ha  est "
              f"{L['est_wall_s']['central'] / 60:5.1f} min ({L['est_wall_s']['low'] / 60:.1f}-{L['est_wall_s']['high'] / 60:.1f})"
              f"  timeout {L['timeout_h']:.2f} h  md5 {gen[L['stem']][:8]}")
    print(f"chain est. {tot['central'] / 3600:.2f} h ({tot['low'] / 3600:.2f}-{tot['high'] / 3600:.2f}); peak RSS est. "
          f"{E['peak_rss_est_GB']} GB; msi rate {E['rate']:.3e} s per k x band pair x frequency")
    print("MAKE_RERUNS_OK")


if __name__ == "__main__":
    main()
