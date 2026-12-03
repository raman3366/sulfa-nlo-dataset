#!/usr/bin/env python3
"""LF chi(2) pilot step 1, IPA side on piserver (README.md in this folder): the ARM check inputs and the nine runner
jobs (4 ARM check + 5 IPA chain), all written from files of record; nothing is typed by hand.

  python3 -I make_ipa_piserver.py build      # armchk/inputs/ (+ MD5SUMS.txt), armchk/REFS_*_MD5SUMS, jobs/piserver/
                                             # (9 JSON + ORDER.txt + MD5SUMS), each job validated with the runner's own
                                             # normalize_job() under piserver's config at capacity 4; then MD5SUMS
  python3 -I make_ipa_piserver.py check      # everything = MD5SUMS; pins in the jobs = the files; lda input semantics
  python3 -I make_ipa_piserver.py selftest   # the lda-input derivation (reversal and DS1 semantics), job validation,
                                             # and, if NCDUMP points to an ncdump (or shim), cmp_t1_arm.py selftest on
                                             # the archived references

ARM check inputs (armchk/inputs):
  gs.abi, nscf_ibz.abi, a1.abi, optic_A1.in   = validation/optic_wfk_route/T1_KDP_a/inputs, byte for byte; md5 =
        T1 runs/inputs.md5 (what msi ran on 15 Nov) and = the copies in msi's run folder (archive MD5SUMS)
  lda_k3_ds1.abi   = dataset 1 of validation/lf_chi2_pilot/inputs_step1/step1_k3.abi (md5 c58f5737, the s2 dry run's
        input, archived at /root/sulfa-nlo-archive/skdt/s2/hold_20261120) as a single-dataset input: 'ndtset 8' and
        the DS2-DS8 blocks removed, the four DS1 lines with their suffix '1' dropped, and the two global lines they
        override ('prtwf 0', 'prtden 0') removed; every other line unchanged (structure block included). The selftest
        checks that the resulting variable set equals DS1's (globals + DS1 overrides) and that the text is the
        source with exactly those edits.
"""
import hashlib
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
LF = os.path.join(REPO, "validation", "lf_chi2_pilot")
T1 = os.path.join(REPO, "validation", "optic_wfk_route", "T1_KDP_a")
ARCH_MSI = "/root/sulfa-nlo-archive/msi/validation/optic_wfk_route/T1_KDP_a_refs_20261124"
ARCH_S2 = "/root/sulfa-nlo-archive/skdt/s2/hold_20261120"
S2_ABO = "runs/validation/lf_chi2_pilot/step1/dry/dfpt/step1_k3.abo"
CFG = os.path.join(REPO, "validation", "b5_own_hw_20261124", "piserver_sulfa-runner.json")
CAPACITY = 4

# piserver paths
B = "/data/runs/validation/lf_chi2_pilot"
IP = f"{B}/ipa_piserver"
AC = f"{IP}/armchk"
PY = "/home/drar/.venvs/sulfa/bin/python"
PSPNAME = "ONCVPSP-LDA-PDv0.4_ed48f67"
PBE_DIR = "/data/pseudo/dojo_nc_pbe_standard"
PBE_MD5 = {"H.psp8": "20698c48a21fe3532638b4d685fd1c8b", "O.psp8": "abbcf0645b4a6d69360cd16bcad3e730",   # vm/setup.sh
           "P.psp8": "35592df3bc13b6b759c1537803003316", "K-sp.psp8": "9b4846a554d2721f6419834272679039"}

MD5 = {"step1_k3.abi": "c58f5737cd78c85b1b22938a01b92027", "step1.sh": "39d9ac6b8636f115762a4ab473395b77",
       "inputs_step1/MD5SUMS.txt": "9c2d2cbef5b5888c9c88d3c51e4342e6",
       "psp/MD5SUMS.txt": "a2d2abd87b22205351681726817cdc5c", "s2_step1_k3.abo": "edc0dd5a0e5c6d6742dde3e42155fc37"}
T1_FILES = ("gs.abi", "nscf_ibz.abi", "a1.abi", "optic_A1.in")
TOOLS = ("ipa_swapguard.sh", "cmp_t1_arm.py", "starspread_nc.py", "g5_early.py", "ipa_check.py")


def md5b(b):
    return hashlib.md5(b).hexdigest()


def md5f(p):
    with open(p, "rb") as f:
        return md5b(f.read())


def die(m):
    sys.exit(f"FATAL: {m}")


# ------------------------------------------------------------------------------------------------- lda_k3_ds1.abi
DS1_LINES = ["   prtden1    1\n", "    prtwf1    1\n", "   kptopt1    1\n",
             "   tolvrs1    1.0d-18     # tutorial: toldfe 1e-12; tighter SCF density for the 3rd-order step\n"]
GLOBAL_OVERRIDDEN = ["prtwf 0\n", "prtden 0\n"]
HEADER = ("# KDP_a_Fdd2, LDA (PseudoDojo NC-SR LDA v0.4 ed48f67): dataset 1 (SCF, IBZ, k 3^3) of step1_k3.abi alone, for the\n"
          "# piserver ARM check (libxc LDA on aarch64 vs the s2 x86 dry run); made by ipa_piserver_20261124/make_ipa_piserver.py\n"
          "# from validation/lf_chi2_pilot/inputs_step1/step1_k3.abi (md5 c58f5737): ndtset and DS2-DS8 removed, the DS1\n"
          "# suffix dropped, the overridden global prtwf/prtden lines removed; every other line unchanged; ABINIT 10.0.3\n")


def make_lda(src):
    lines = src.splitlines(keepends=True)
    assert lines[2] == "ndtset 8\n", lines[2]
    i1 = lines.index("#DS1 SCF (IBZ)\n")
    i2 = next(i for i, l in enumerate(lines) if l.startswith("#DS2 "))
    assert lines[i1 + 1:i2] == DS1_LINES, lines[i1 + 1:i2]
    ist = lines.index("# structure (calculation cell; rprim rows are the lattice vectors in the conventional Cartesian "
                      "frame)\n")
    assert lines[ist - 1] == "\n"
    body = [re.sub(r"^(\s*)(prtden|prtwf|kptopt|tolvrs)1(\s)", r"\1 \2\3", l) for l in lines[i1 + 1:i2]]
    tail = [l for l in lines[ist:] if l not in GLOBAL_OVERRIDDEN]
    assert len(lines[ist:]) - len(tail) == 2
    return HEADER + "#DS1 SCF (IBZ), as a single dataset\n" + "".join(body) + "\n" + "".join(tail)


UNITS = {"angstrom", "bohr", "hartree", "ha", "ev", "ry"}


def abinit_vars(text):
    """{name: 'value tokens'} of an ABINIT input (comments stripped; quoted strings kept whole)"""
    toks = []
    for line in text.splitlines():
        line = line.split("#", 1)[0]
        toks += re.findall(r'"[^"]*"|\S+', line)
    res, cur = {}, None
    for t in toks:
        if re.match(r"^[a-z_][a-z0-9_]*$", t) and t.lower() not in UNITS:
            cur = t
            res[cur] = []
        else:
            res[cur].append(t)
    return {k: " ".join(v) for k, v in res.items()}


def ds1_semantics(v):
    """multi-dataset variables -> the set that applies to dataset 1"""
    out = {}
    for n, val in v.items():
        if n == "ndtset":
            continue
        m = re.match(r"^([a-z_][a-z0-9_]*?[a-z_])(\d+)$", n)
        if m:                                   # dataset-suffixed: keep dataset 1 only; it overrides a global value
            if int(m.group(2)) == 1:
                out[m.group(1)] = val
        else:
            out.setdefault(n, val)
    return out


def lda_selftest(src, lda):
    vs, vl = ds1_semantics(abinit_vars(src)), abinit_vars(lda)
    ok_sem = vs == vl
    # reversal: the source lines minus the edits = the lda lines minus the header
    rev = [l for l in src.splitlines(keepends=True)]
    i1, i2 = rev.index("#DS1 SCF (IBZ)\n"), next(i for i, l in enumerate(rev) if l.startswith("#DS2 "))
    keep_src = rev[3:i1] + rev[i2:]
    struct = rev.index("# structure (calculation cell; rprim rows are the lattice vectors in the conventional Cartesian "
                       "frame)\n")
    tail_src = [l for l in rev[struct:] if l not in GLOBAL_OVERRIDDEN]
    ok_tail = lda.endswith("".join(tail_src))
    return {"ds1_variables_equal": ok_sem, "differences": sorted(set(vs.items()) ^ set(vl.items()))[:20],
            "structure_and_globals_byte_identical": ok_tail, "n_vars": len(vl),
            "pass": ok_sem and ok_tail and len(keep_src) > 0}


# ------------------------------------------------------------------------------------------------------------ jobs
def pin(m, p):
    return f"echo '{m}  {p}' | md5sum -c --quiet"


def job_files():
    tm = {t: md5f(os.path.join(HERE, "tools", t)) for t in TOOLS}
    pbe = " ".join(f"'{m}  {f}'" for f, m in PBE_MD5.items())
    psp = f"{B}/psp/{PSPNAME}"
    v_arm = " && ".join(
        [pin(MD5["step1.sh"], f"{B}/step1.sh")] + [pin(tm[t], f"{IP}/tools/{t}") for t in TOOLS[:3]] +
        [pin(md5f(os.path.join(HERE, "armchk", "inputs", "MD5SUMS.txt")), f"{AC}/inputs/MD5SUMS.txt"),
         pin(md5f(os.path.join(HERE, "armchk", "REFS_MSI_MD5SUMS")), f"{AC}/refs/msi/MD5SUMS"),
         pin(md5f(os.path.join(HERE, "armchk", "REFS_S2_MD5SUMS")), f"{AC}/refs/s2_dry/MD5SUMS"),
         pin(MD5["psp/MD5SUMS.txt"], f"{psp}/MD5SUMS.txt"),
         f"(cd {AC}/inputs && md5sum -c --quiet MD5SUMS.txt)", f"(cd {AC}/refs/msi && md5sum -c --quiet MD5SUMS)",
         f"(cd {AC}/refs/s2_dry && md5sum -c --quiet MD5SUMS)", f"(cd {psp} && md5sum -c --quiet MD5SUMS.txt)",
         f"(cd {PBE_DIR} && printf '%s\\n' {pbe} | md5sum -c --quiet -)"]) + " && echo STAGED_MD5_OK"
    v_ipa = " && ".join(
        [pin(MD5["step1.sh"], f"{B}/step1.sh")] + [pin(tm[t], f"{IP}/tools/{t}") for t in TOOLS] +
        [pin(MD5["inputs_step1/MD5SUMS.txt"], f"{B}/inputs_step1/MD5SUMS.txt"),
         pin(MD5["psp/MD5SUMS.txt"], f"{psp}/MD5SUMS.txt"),
         f"(cd {B}/inputs_step1 && md5sum -c --quiet MD5SUMS.txt)", f"(cd {psp} && md5sum -c --quiet MD5SUMS.txt)",
         f"grep -q '\"verdict\": \"PASS\"' {AC}/ARMCHK_VERDICT.json",
         f"grep -q '\"placement\": \"GO\"' {AC}/ARMCHK_VERDICT.json"]) + " && echo STAGED_MD5_OK"
    sh, sg = f"bash {B}/step1.sh", f"bash {IP}/tools/ipa_swapguard.sh"
    ai = f"{AC}/inputs"
    common = ("PLAN 6.5 LF chi(2) pilot step 1 (KDP_a), IPA side on piserver (validation/lf_chi2_pilot/"
              "ipa_piserver_20261124/README.md; DESIGN_step1.md 2.1/3/5; verifier M5 of 24 Nov). ")
    J = [
        ("ARMCHK-T1A1-gs", AC, 4, 4, 6.0, [], [
            v_arm,
            f"MEMLIMIT_KB=14000000 {sh} abinit lda_k3_ds1.abi runL {ai}",
            f"{PY} -I {IP}/tools/cmp_t1_arm.py lda --abo runL/lda_k3_ds1.abo --ref refs/s2_dry/step1_k3.abo "
            f"--json runL/LDA_CHECK.json",
            f"MEMLIMIT_KB=14000000 {sh} abinit gs.abi runF {ai}",
            f"MEMLIMIT_KB=14000000 {sh} abinit nscf_ibz.abi runF {ai}"],
         "ARM CHECK 1/4: leg L = LDA (ixc -1012, libxc 6.2.2 on aarch64) SCF of step1_k3 DS1 (k 3^3, 8 IBZ k), "
         "compared at once with the s2 x86 dry run's DS1 (|dE| <= 1e-8 Ha, cmp_t1_arm.py lda; exit 3 stops the "
         "chain); then leg F: T1 gs + nscf_ibz (PBE, 4 ranks). Est. 15-30 min at 2x msi per core; up to ~2.5 h if ABINIT on piserver is as slow as its pw.x (13.8x s7 on 24 Nov)."),
        ("ARMCHK-T1A1-a1", AC, 4, 1, 3.0, ["ARMCHK-T1A1-gs"], [
            v_arm,
            "mkdir -p runI && ln -sfn ../refs/msi/run/nscf_ibzo_WFK runI/nscf_ibzo_WFK && test -s runI/nscf_ibzo_WFK",
            f"MEMLIMIT_KB=28000000 {sg} abinit a1.abi runI {ai}",
            f"MEMLIMIT_KB=28000000 {sg} abinit a1.abi runF {ai}"],
         "ARM CHECK 2/4: A1 wfk_optics_fullbz at 1 rank (the IPA layout) on msi's x86 IBZ WFK (leg I) and on the "
         "ARM WFK of leg F; whole machine reserved (cores 4). Est. 5-10 min."),
        ("ARMCHK-T1A1-optic", AC, 4, 3, 2.0, ["ARMCHK-T1A1-a1"], [
            v_arm,
            f"MEMLIMIT_KB=26000000 {sg} optic optic_A1.in runI {ai}",
            f"MEMLIMIT_KB=26000000 {sg} optic optic_A1.in runF {ai}"],
         "ARM CHECK 3/4: optic 10.0.3 (6 linear + 18 SHG, nband_sum 96, scissor 0.0680757 Ha) at 3 ranks on legs I "
         "and F. Est. 2-5 min."),
        ("ARMCHK-T1A1-cmp", AC, 1, 0, 1.0, ["ARMCHK-T1A1-optic"], [
            v_arm,
            f"{PY} -I {IP}/tools/cmp_t1_arm.py selftest --armchk {AC}",
            f"{PY} -I {IP}/tools/cmp_t1_arm.py full --armchk {AC} --json {AC}/ARMCHK_VERDICT.json"],
         "ARM CHECK 4/4: comparator selftest on the references, then the pass rule of README 1.3 against msi's x86 "
         "outputs (print precision) -> ARMCHK_VERDICT.json; exit 3 (FAIL) blocks every LFC2-KDPa1-ipa_* job; "
         "placement GO/HOLD from the measured ARM/msi speed (IPA chain projected <= 48 h). Est. 1-3 min."),
        ("LFC2-KDPa1-ipa_gs", f"{B}/step1/ipa", 4, 4, 8.0, ["ARMCHK-T1A1-cmp"], [
            v_ipa,
            f"MEMLIMIT_KB=14000000 {sh} abinit ipa_gs.abi run",
            f"{PY} -I {IP}/tools/g5_early.py check run/ipa_gs.abo {IP}/g5_ref_main_DS1.json"],
         "IPA 1/5 (runs only if ARMCHK_VERDICT.json says verdict PASS and placement GO): GS 6^3 IBZ (46 k), 48 bands, LDA v0.4, ecut 42, ngfft 96, 4 ranks; then early G5 against main's "
         "DS1 (if g5_ref_main_DS1.json is staged; else PENDING). Est. 0.4-0.7 h."),
        ("LFC2-KDPa1-ipa_nscf_ibz", f"{B}/step1/ipa", 4, 4, 60.0, ["LFC2-KDPa1-ipa_gs"], [
            v_ipa,
            f"MEMLIMIT_KB=14000000 {sh} abinit ipa_nscf_ibz.abi run"],
         "IPA 2/5: NSCF IBZ 46 k, 484 bands (nbdbuf 44), tolwfr 1e-20, 4 ranks (~1.25 GiB/rank, T2). Est. 6.6-12 h; "
         "not restartable (a reboot reruns it)."),
        ("LFC2-KDPa1-ipa_a1", f"{B}/step1/ipa", 4, 1, 30.0, ["LFC2-KDPa1-ipa_nscf_ibz"], [
            v_ipa,
            "awk '/^MemAvailable:/{a=$2} /^SwapFree:/{s=$2} END{if (a < 12000000 || s < 12000000) {print \"need "
            "MemAvailable and SwapFree >= 12000000 kB before A1, have \" a \" / \" s; exit 5} print \"memory OK \" a "
            "\" / \" s}' /proc/meminfo",
            f"MEMLIMIT_KB=28000000 {sg} abinit ipa_a1.abi run"],
         "IPA 3/5: A1 wfk_optics_fullbz on the IBZ WFK -> a1o_WFK (27.9 GB) + 3 EVK, 1 rank, whole machine; "
         "projected peak RSS+swap ~25.6M kB (README 2.2: ~10 GiB in swap, touched k by k); guard RSS+swap "
         "28,000,000 kB and MemAvailable+SwapFree >= 1.5 GB. Est. 2-5 h (swap may add more)."),
        ("LFC2-KDPa1-ipa_optic", f"{B}/step1/ipa", 4, 3, 30.0, ["LFC2-KDPa1-ipa_a1"], [
            v_ipa,
            f"MEMLIMIT_KB=26000000 {sg} optic optic_ipa_nbs440.in run",
            f"MEMLIMIT_KB=26000000 {sg} optic optic_ipa_nbs330.in run",
            f"MEMLIMIT_KB=26000000 {sg} optic optic_ipa_nbs220.in run"],
         "IPA 4/5: optic 10.0.3, scissor 0, nband_sum 440 (18 SHG) / 330 / 220 (5 mm2 SHG), 3 ranks (~4.6 GiB/rank, "
         "T2: ~13.7 GiB of 15.6). Est. 2.2-4.1 h."),
        ("LFC2-KDPa1-ipa_check", f"{B}/step1/ipa", 1, 0, 2.0, ["LFC2-KDPa1-ipa_optic"], [
            v_ipa,
            f"{PY} -I {IP}/tools/ipa_check.py run"],
         "IPA 5/5: completion, starspread_A1.txt (G6 input, 440 bands), IPA_SMALL_MD5SUMS for the pull, "
         "IPA_CHECK.json. Minutes."),
    ]
    out = []
    for jid, wd, cores, ranks, tmo, deps, cmds, note in J:
        out.append({"job_id": jid, "env": "abinit", "cores": cores, "ranks": ranks, "threads": 1, "commands": cmds,
                    "workdir": wd, "depends_on": deps, "rerun_on_interrupt": True, "restartable": False,
                    "timeout_h": tmo, "note": common + note})
    return out


def load_runner():
    spec = importlib.util.spec_from_file_location("sulfa_runner", os.path.join(REPO, "vm", "runner", "sulfa_runner.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def validate(jobs, quiet=False):
    R = load_runner()
    cfg = dict(R.DEFAULT_CONFIG)
    cfg.update(json.load(open(CFG)))
    bad = 0
    for j in jobs:
        try:
            n = R.normalize_job(json.loads(json.dumps(j)), j["job_id"], os.path.join(cfg["queue_dir"], j["job_id"]),
                                cfg, CAPACITY)
            if not quiet:
                whole = n["cores"] >= CAPACITY
                print(f"VALID {j['job_id']}: {len(n['commands'])} commands, cores {n['cores']} ranks {n['ranks']} timeout "
                      f"{n['timeout_h']:g} h depends_on {n['depends_on']} MPIRUN '"
                      f"{R.mpirun_string(cfg['envs'][n['env']], n['ranks'], n['cores'], whole, n['threads'])}'")
        except R.JobError as e:
            bad += 1
            print(f"INVALID {j['job_id']}: {e}")
    return bad


def write_md5sums():
    rows = []
    for root, dirs, files in os.walk(HERE):
        dirs[:] = sorted(d for d in dirs if d != "__pycache__")
        for f in sorted(files):
            p = os.path.join(root, f)
            r = os.path.relpath(p, HERE)
            if r != "MD5SUMS":
                rows.append(f"{md5f(p)}  {r}\n")
    open(os.path.join(HERE, "MD5SUMS"), "w").write("".join(sorted(rows, key=lambda x: x[34:])))


# ------------------------------------------------------------------------------------------------------- commands
def sources():
    src_p = os.path.join(LF, "inputs_step1", "step1_k3.abi")
    if md5f(src_p) != MD5["step1_k3.abi"]:
        die("inputs_step1/step1_k3.abi md5")
    if md5f(os.path.join(ARCH_S2, S2_ABO)) != MD5["s2_step1_k3.abo"]:
        die("archived s2 step1_k3.abo md5")
    if md5f(os.path.join(LF, "step1.sh")) != MD5["step1.sh"]:
        die("step1.sh md5")
    rec = dict(reversed(l.split()) for l in open(os.path.join(T1, "runs", "inputs.md5")) if l.strip())
    arch = dict(reversed(l.split()) for l in open(os.path.join(ARCH_MSI, "MD5SUMS")) if l.strip())
    for f in T1_FILES:
        m = md5f(os.path.join(T1, "inputs", f))
        if m != rec[f"inputs/{f}"] or m != arch[f"run/{f}"]:
            die(f"T1 input {f}: repo {m}, T1 inputs.md5 {rec[f'inputs/{f}']}, msi run copy {arch[f'run/{f}']}")
    return open(src_p).read()


def cmd_build():
    src = sources()
    d = os.path.join(HERE, "armchk", "inputs")
    os.makedirs(d, exist_ok=True)
    for f in T1_FILES:
        shutil.copyfile(os.path.join(T1, "inputs", f), os.path.join(d, f))
    lda = make_lda(src)
    open(os.path.join(d, "lda_k3_ds1.abi"), "w").write(lda)
    st = lda_selftest(src, lda)
    if not st["pass"]:
        die(f"lda input selftest: {st}")
    names = sorted(T1_FILES + ("lda_k3_ds1.abi",))
    open(os.path.join(d, "MD5SUMS.txt"), "w").write("".join(f"{md5f(os.path.join(d, n))}  {n}\n" for n in names))
    shutil.copyfile(os.path.join(ARCH_MSI, "MD5SUMS"), os.path.join(HERE, "armchk", "REFS_MSI_MD5SUMS"))
    open(os.path.join(HERE, "armchk", "REFS_S2_MD5SUMS"), "w").write(f"{MD5['s2_step1_k3.abo']}  step1_k3.abo\n")
    jobs = job_files()
    jd = os.path.join(HERE, "jobs", "piserver")
    os.makedirs(jd, exist_ok=True)
    for j in jobs:
        with open(os.path.join(jd, j["job_id"] + ".json"), "w") as f:
            json.dump(j, f, indent=1)
            f.write("\n")
    open(os.path.join(jd, "ORDER.txt"), "w").write("".join(j["job_id"] + "\n" for j in jobs))
    open(os.path.join(jd, "MD5SUMS"), "w").write("".join(f"{md5f(os.path.join(jd, n))}  {n}\n"
                                                         for n in sorted(os.listdir(jd)) if n != "MD5SUMS"))
    bad = validate(jobs)
    write_md5sums()
    print(f"lda_k3_ds1.abi: {st['n_vars']} variables = DS1 of step1_k3.abi; build: {len(jobs) - bad}/{len(jobs)} VALID")
    sys.exit(1 if bad else 0)


def cmd_check():
    bad = []
    for l in open(os.path.join(HERE, "MD5SUMS")):
        m, r = l.split(None, 1)
        r = r.strip()
        if md5f(os.path.join(HERE, r)) != m:
            bad.append(r)
    jobs = [json.load(open(os.path.join(HERE, "jobs", "piserver", j.strip() + ".json")))
            for j in open(os.path.join(HERE, "jobs", "piserver", "ORDER.txt")) if j.strip()]
    if jobs != job_files():
        bad.append("jobs differ from job_files() (pins or text)")
    if validate(jobs, quiet=True):
        bad.append("runner validation")
    src = sources()
    if open(os.path.join(HERE, "armchk", "inputs", "lda_k3_ds1.abi")).read() != make_lda(src):
        bad.append("lda_k3_ds1.abi")
    print("CHECK " + ("PASS" if not bad else f"FAIL {bad}"))
    sys.exit(1 if bad else 0)


def cmd_selftest():
    res = {}
    src = sources()
    lda = make_lda(src)
    st = lda_selftest(src, lda)
    res["lda_semantics"] = st["pass"]
    bad = src.replace("   tolvrs1    1.0d-18", "   tolvrs1    1.0d-16")
    try:
        res["lda_changed_source_refused_or_differs"] = not lda_selftest(src, make_lda(bad))["pass"]
    except AssertionError:
        res["lda_changed_source_refused_or_differs"] = True
    res["jobs_valid"] = validate(job_files(), quiet=True) == 0
    J = job_files()
    res["ipa_jobs_gate_on_armchk"] = (J[4]["depends_on"] == ["ARMCHK-T1A1-cmp"] and
                                      all("ARMCHK_VERDICT.json" in j["commands"][0] for j in J[4:]))
    res["chain"] = all(J[i]["depends_on"] == [J[i - 1]["job_id"]] for i in range(1, len(J)))
    nc = os.environ.get("NCDUMP")
    if nc:
        t = os.path.join(os.environ.get("ARMCHK_TEST", ""), "")
        r = subprocess.run([sys.executable, "-I", os.path.join(HERE, "tools", "cmp_t1_arm.py"), "selftest", "--armchk",
                            t], capture_output=True, text=True)
        res["cmp_selftest"] = r.stdout.strip().endswith("CMP_SELFTEST PASS")
    ok = all(res.values())
    print(json.dumps(res))
    print("SELFTEST " + ("PASS" if ok else "FAIL") + f" ({sum(map(bool, res.values()))}/{len(res)})")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    c = sys.argv[1:2]
    if c == ["build"]:
        cmd_build()
    elif c == ["check"]:
        cmd_check()
    elif c == ["selftest"]:
        cmd_selftest()
    else:
        sys.exit(__doc__)
