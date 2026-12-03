#!/usr/bin/env python3
"""M8 (reports/PLAN_2026-11-16_decisions.md §1 table rows SA_Cl/SA_SO4 "ABINIT psp8 Gamma-only SCF vs QE NC Gamma PBE",
§2 M8): ABINIT inputs and sulfa-queue jobs for the direct delta_NC of SA_Cl and SA_SO4, built the way P4 built
SA_ClO4/SA_NO3 (run_p4.sh, <ID>/gamma_pbe.abi).

P4 recipe (checked here: it reproduces P4's two inputs byte for byte): the production ground-state input
systems/<ID>/03_abinit_optics/gs.abi (scripts/make_inputs.py; psp8 PseudoDojo NC-SR 0.4.1 standard = the optics' set,
ecut 42 Ha, nband = the production gs nband, tolvrs 1e-18, ixc 11) with exactly three changes:
    outdata_prefix "gso" -> "gamma_pbeo";  ngkpt <production> -> 1 1 1 (Gamma-only density);  prtden 1 -> 0.
The geometry must equal the QE NC-HSE input whose first SCF gives the QE side (cell and every position, in order).

Jobs: 1 rank each (P4: 1 rank, paral_kgb 0; with one k-point more ranks would only switch ABINIT to band/FFT
parallelism, i.e. another eigensolver than P4's), 1 core each, so both run together on 2 of s1's 4 cores. Both
depend on --after (default AR1083-P9-SA_ClO4-optic_hse_minus300meV-r2). Not restartable (ABINIT's SCF writes no
checkpoint the P4 recipe uses); rerun_on_interrupt reruns it from scratch after a preemption or the window stop.

usage: python3 validation/hse_nc_crosscheck/delta_nc/make_m8.py [--after JOB_ID ...]
writes delta_nc/{SA_Cl,SA_SO4}/gamma_pbe.abi, delta_nc/INPUTS_MD5.txt, delta_nc/PSP8_MD5.txt, delta_nc/m8_jobs/*.json
"""
import argparse
import hashlib
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO, "vm", "runner"))
import sulfa_runner as sr  # noqa: E402

SYSTEMS = ["SA_Cl", "SA_SO4"]
P4 = {"SA_ClO4": "118636c91b4b5341e87222e6dbd676c0", "SA_NO3": "cdffd7c0af06d5019a6b243773afc042"}  # P4 MD5SUMS
QE_IN_MD5 = {"SA_Cl": "05c6193e15f9df970f3f56bd7ad9b71e", "SA_SO4": "81db6c17c0a0d9081c6002b8d9d0fcbd"}  # stage2_nc/MD5SUMS
PSP8_MD5 = {"H": "20698c48a21fe3532638b4d685fd1c8b", "C": "8af239e6261c16367070328997070877",   # envs/get_pseudos.sh
            "N": "01bdf84d59ae6bc236a02b05a98ec0f5", "O": "abbcf0645b4a6d69360cd16bcad3e730",
            "S": "bfa270bf1631b0df1a1d98e9ab044d60", "Cl": "a99ff832005f996c014846e25d8c3f0d"}
WORK = "/data/runs/stage2_nc/delta_nc"
CAPACITY = 4                       # s1 c2d-highmem-8: 4 physical cores
# est. wall on one c2d core (scaled from P4 SA_ClO4: 7.2 min on one msi core, npw 44357, nband 100, 28 SCF steps):
# SA_Cl 2-5 h, SA_SO4 2.5-6 h. timeout_h (cumulative over reruns) = the upper estimate + one full rerun + margin.
TIMEOUT_H = 16.0
Z = {1: "H", 6: "C", 7: "N", 8: "O", 16: "S", 17: "Cl"}


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def p4_transform(text, where):
    out = text
    for pat, new in ((r'^outdata_prefix "gso"$', 'outdata_prefix "gamma_pbeo"'),
                     (r"^ngkpt \d+ \d+ \d+$", "ngkpt 1 1 1"),
                     (r"^prtden 1$", "prtden 0")):
        out, n = re.subn(pat, new, out, flags=re.M)
        if n != 1:
            sys.exit(f"{where}: pattern {pat!r} found {n} times, expected 1")
    return out


def qe_geometry(path):
    L = open(path).read().splitlines()
    i = next(k for k, l in enumerate(L) if l.startswith("CELL_PARAMETERS"))
    if "angstrom" not in L[i]:
        sys.exit(f"{path}: CELL_PARAMETERS not in angstrom")
    cell = [[float(x) for x in L[i + 1 + j].split()] for j in range(3)]
    i = next(k for k, l in enumerate(L) if l.startswith("ATOMIC_POSITIONS"))
    if "crystal" not in L[i]:
        sys.exit(f"{path}: ATOMIC_POSITIONS not crystal")
    at = []
    for l in L[i + 1:]:
        p = l.split()
        if len(p) < 4 or not re.match(r"^[A-Z][a-z]?$", p[0]):
            break
        at.append((p[0], [float(x) for x in p[1:4]]))
    return cell, at


def abi_geometry(text):
    tok = re.sub(r"#.*", "", text).split()

    def after(key, n, f=float):
        k = tok.index(key)
        return [f(x) for x in tok[k + 1:k + 1 + n]]
    if tok[tok.index("acell") + 1:tok.index("acell") + 3] != ["3*1.0", "angstrom"]:
        sys.exit("acell is not 3*1.0 angstrom")
    r = after("rprim", 9)
    nat, nt = int(after("natom", 1)[0]), int(after("ntypat", 1)[0])
    zn = after("znucl", nt, lambda x: int(float(x)))
    ty = after("typat", nat, int)
    xr = after("xred", 3 * nat)
    return [r[0:3], r[3:6], r[6:9]], [(Z[zn[ty[a] - 1]], xr[3 * a:3 * a + 3]) for a in range(nat)]


def check_geometry(sysid, abi_text):
    qin = os.path.join(HERE, "..", sysid, "hse_nc_e90.in")
    if md5(qin) != QE_IN_MD5[sysid]:
        sys.exit(f"{qin}: md5 {md5(qin)} is not the input run on s1 ({QE_IN_MD5[sysid]})")
    cq, aq = qe_geometry(qin)
    ca, aa = abi_geometry(abi_text)
    dcell = max(abs(cq[i][j] - ca[i][j]) for i in range(3) for j in range(3))
    if len(aq) != len(aa) or any(s1 != s2 for (s1, _), (s2, _) in zip(aq, aa)):
        sys.exit(f"{sysid}: species/order differ between QE and ABINIT")
    dx = max(abs(x - y) for (_, p), (_, q) in zip(aq, aa) for x, y in zip(p, q))
    if dcell > 1e-9 or dx > 1e-9:
        sys.exit(f"{sysid}: geometry differs (cell {dcell}, xred {dx})")
    return len(aa), dcell, dx


def job(sysid, after):
    jid = f"M8-{sysid}-abinit_gamma_pbe"
    return {"job_id": jid, "env": "abinit", "cores": 1, "ranks": 1, "threads": 1,
            "commands": [f"bash {WORK}/run_m8.sh {sysid}"], "depends_on": list(after),
            "workdir": f"{WORK}/{sysid}", "timeout_h": TIMEOUT_H, "restartable": False, "rerun_on_interrupt": True,
            "success_if": ("grep -q '=>converged' gamma_pbe.abo && grep -q 'Calculation completed' gamma_pbe.abo && "
                           "grep -q 'eigenvalues =' gamma_pbeo_GSR_eigenvalues.txt"),
            "note": (f"M8 {sysid}: direct delta_NC (plan 2026-11-16 §1/§2 M8), ABINIT 10.0.3 psp8 Gamma-only PBE SCF "
                     f"{WORK}/{sysid}/gamma_pbe.abi = systems/{sysid}/03_abinit_optics/gs.abi with the P4 changes "
                     "(outdata_prefix gamma_pbeo, ngkpt 1 1 1, prtden 0); geometry = validation/hse_nc_crosscheck/"
                     f"{sysid}/hse_nc_e90.in (QE NC side = first SCF of hse_nc_e90.seg0.out); 1 rank (P4 recipe, "
                     "paral_kgb 0); est. " + ("2-5 h" if sysid == "SA_Cl" else "2.5-6 h") + " on 1 c2d core, "
                     "~1-1.5 GB; validation/hse_nc_crosscheck/delta_nc/make_m8.py")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--after", nargs="*", default=["AR1083-P9-SA_ClO4-optic_hse_minus300meV-r2"])
    a = ap.parse_args()
    # 1. the recipe reproduces P4's inputs byte for byte
    for sid, want in P4.items():
        got = p4_transform(open(os.path.join(REPO, "systems", sid, "03_abinit_optics", "gs.abi")).read(), sid)
        h = hashlib.md5(got.encode()).hexdigest()
        if h != want or got != open(os.path.join(HERE, sid, "gamma_pbe.abi")).read():
            sys.exit(f"P4 recipe check failed for {sid}: {h} vs {want}")
        print(f"P4 recipe reproduces {sid}/gamma_pbe.abi (md5 {h})")
    # 2. inputs for SA_Cl, SA_SO4
    rows = []
    for sid in SYSTEMS:
        src = os.path.join(REPO, "systems", sid, "03_abinit_optics", "gs.abi")
        text = p4_transform(open(src).read(), sid)
        nat, dc, dx = check_geometry(sid, text)
        info = json.load(open(os.path.join(REPO, "systems", sid, "system_info.json")))
        nocc = info["electrons"]["abinit"]["nocc"]
        nband = int(re.search(r"^nband (\d+)$", text, re.M).group(1))
        ecut = re.search(r"^ecut (\S+)$", text, re.M).group(1)
        if nband <= nocc:
            sys.exit(f"{sid}: nband {nband} <= nocc {nocc}")
        os.makedirs(os.path.join(HERE, sid), exist_ok=True)
        out = os.path.join(HERE, sid, "gamma_pbe.abi")
        with open(out, "w") as f:
            f.write(text)
        rows.append(f"{md5(out)}  {sid}/gamma_pbe.abi")
        print(f"{sid}: {out} md5 {md5(out)} (from gs.abi md5 {md5(src)}); natom {nat}, nocc {nocc}, nband {nband}, "
              f"ecut {ecut} Ha; geometry = QE hse_nc_e90.in (max |dcell| {dc} A, max |dxred| {dx})")
    rows.append(f"{md5(os.path.join(HERE, 'run_m8.sh'))}  run_m8.sh")
    with open(os.path.join(HERE, "INPUTS_MD5.txt"), "w") as f:
        f.write("\n".join(rows) + "\n")
    with open(os.path.join(HERE, "PSP8_MD5.txt"), "w") as f:
        f.write("".join(f"{h}  {el}.psp8\n" for el, h in PSP8_MD5.items()))
    # 3. jobs, validated with the runner's own normalize_job
    cfg = sr.load_config(None)
    jd = os.path.join(HERE, "m8_jobs")
    os.makedirs(jd, exist_ok=True)
    for sid in SYSTEMS:
        j = job(sid, a.after)
        sr.normalize_job(json.loads(json.dumps(j)), j["job_id"], os.path.join(cfg["queue_dir"], j["job_id"]), cfg,
                         CAPACITY)
        p = os.path.join(jd, j["job_id"] + ".json")
        with open(p, "w") as f:
            json.dump(j, f, indent=1)
            f.write("\n")
        print(f"{p}  {md5(p)}  depends_on {j['depends_on']}  timeout_h {TIMEOUT_H:g}  bound {TIMEOUT_H:g} core-h")


if __name__ == "__main__":
    main()
