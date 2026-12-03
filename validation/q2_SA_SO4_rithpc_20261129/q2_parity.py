#!/usr/bin/env python3
"""SA_SO4 Q2 on rit-hpc: information checks of a pulled result tree (pull_q2_rithpc.sh DEST) against the package's own
estimates. Standard library only; runs on the Pi; reads files only (writes --json only).

  python3 validation/q2_SA_SO4_rithpc_20261129/q2_parity.py DEST [--json OUT]

1. nscf_half (main copy): completion, final residm; the eigcheck result (eig_check_vs_s6.json: rit-hpc vs s6's V4 IBZ
   NSCF of the same gso_DEN, stage_v2/eig_check.py, tol 1e-6 Ha).
2. Every pulled DDK / E-field lane: completion, iterations, last residm and vres2, the non-variational 2DEtotal, ek2 and the
   f-sum ratio (DDK), mpi_nproc; wall time of the finished segment(s) from the job's status.json next to the estimate.
   SA_SO4 has no earlier DFPT run, so there is no step-by-step reference (SA_Cl's package compared ddk_x with s6's).
3. Peak memory of every pulled step (mem_<step>.seg*.txt: largest summed RSS of its abinit ranks, lowest MemAvailable)
   next to the estimate in q2_rithpc_estimates.json.
Information only: the acceptance of each step stays abinit_restart.py DONE (as SA_Cl).
"""
import argparse
import glob
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SID = "SA_SO4"
NUM = r"([-+]?\d+\.\d*(?:[EeDd][-+]?\d+)?)"


def read(p):
    with open(p, errors="replace") as f:
        return f.read()


def fnum(s):
    return float(s.replace("D", "E").replace("d", "e"))


def abo_facts(p):
    t = read(p)
    out = {"file": p, "completed": "Calculation completed." in t}
    r = re.findall(r"^convergence: \{[^}]*residm:\s*" + NUM, t, re.M)
    out["residm_last"] = fnum(r[-1]) if r else None
    et = re.findall(r"^\s*-?ETOT\s+(\d+)\s+" + NUM + r"\s+" + NUM + r"\s+" + NUM + r"\s+" + NUM, t, re.M)
    if et:
        out["iterations"] = int(et[-1][0])
        out["etot_last_Ha"] = fnum(et[-1][1])
        out["residm_etot_last"] = fnum(et[-1][3])
        out["vres2_last"] = fnum(et[-1][4])
    m = re.search(r"non-var\. 2DEtotal :\s*" + NUM, t)
    out["nonvar_2DEtotal_Ha"] = fnum(m.group(1)) if m else None
    m = re.search(r"ek2=\s*" + NUM, t)
    out["ek2"] = fnum(m.group(1)) if m else None
    m = re.search(r"f-sum rule ratio=\s*" + NUM, t)
    out["fsum_ratio"] = fnum(m.group(1)) if m else None
    m = re.search(r"mpi_nproc:\s*(\d+)", t)
    out["mpi_nproc"] = int(m.group(1)) if m else None
    return out


def mem_peak(files):
    peak, low = 0, None
    for f in files:
        for line in read(f).splitlines():
            if line.startswith("#"):
                continue
            w = line.split()
            if len(w) >= 5:
                peak = max(peak, int(w[2]))
                low = int(w[4]) if low is None else min(low, int(w[4]))
    return peak, low


def wall(dest, step):
    p = os.path.join(dest, f"queue/{SID}-{step}/status.json")
    if not os.path.isfile(p):
        return None
    st = json.loads(read(p))
    ends = [h for h in st.get("history", []) if h.get("event") == "ended"]
    return {"segments": len(ends), "seconds_all": round(sum(h.get("seconds") or 0 for h in ends), 1),
            "seconds_last_ok": next((h["seconds"] for h in reversed(ends) if h.get("rc") == 0), None),
            "lost_or_stopped": [h.get("stop_reason") for h in ends if h.get("rc") != 0]}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("dest")
    ap.add_argument("--json")
    a = ap.parse_args()
    D = a.dest
    est = {}
    ep = os.path.join(HERE, "q2_rithpc_estimates.json")
    if os.path.isfile(ep):
        est = json.loads(read(ep)).get("jobs", {})
    res = {"dest": D, "steps": {}}
    main5 = os.path.join(D, f"{SID}/05_abinit_dfpt_eps")
    if os.path.isfile(os.path.join(main5, "nscf_half.abo")):
        res["nscf_half"] = abo_facts(os.path.join(main5, "nscf_half.abo"))
        res["nscf_half"]["wall"] = wall(D, "dfpt_nscf_half")
        ej = os.path.join(main5, "eig_check_vs_s6.json")
        if os.path.isfile(ej):
            e = json.loads(read(ej))
            res["eigcheck"] = {k: e.get(k) for k in ("verdict", "max_abs_delta_Ha", "matched", "nconv", "tol_Ha", "at")}
    for abo in sorted(glob.glob(os.path.join(D, f"lanes/dfpt_*/{SID}/05_abinit_dfpt_eps/*.abo"))):
        step = abo.split("/lanes/")[1].split("/")[0]
        if os.path.basename(abo) != step[5:] + ".abo":
            continue
        r = abo_facts(abo)
        r["wall"] = wall(D, step)
        r["estimate_wall_h"] = est.get(step, {}).get("wall_h")
        res["steps"][step] = r
    mem = {}
    for f in sorted(glob.glob(os.path.join(D, "**/mem_dfpt_*.seg*.txt"), recursive=True)):
        step = re.match(r"mem_(dfpt_\w+?)\.seg\d+\.txt", os.path.basename(f)).group(1)
        mem.setdefault(step, []).append(f)
    res["memory"] = {}
    for step, fs in sorted(mem.items()):
        peak, low = mem_peak(fs)
        e = est.get(step, {})
        res["memory"][step] = {"peak_rss_sum_GiB": round(peak / 2 ** 20, 2),
                               "min_MemAvailable_GiB": round(low / 2 ** 20, 2) if low is not None else None,
                               "estimate_peak_GiB": e.get("peak_GiB"), "gate_GiB": e.get("gate_GiB")}
    if "eigcheck" in res:
        print(f"eigcheck: {res['eigcheck']['verdict']} max |d eps| {res['eigcheck']['max_abs_delta_Ha']:.3e} Ha")
    if "nscf_half" in res:
        n = res["nscf_half"]
        print(f"nscf_half: completed {n['completed']}, residm {n['residm_last']}, wall {n['wall']}")
    for step, r in res["steps"].items():
        w = r["wall"] or {}
        print(f"{step}: completed {r['completed']}, iterations {r.get('iterations')}, residm "
              f"{r.get('residm_etot_last')}, vres2 {r.get('vres2_last')}, 2DEtotal(nonvar) {r['nonvar_2DEtotal_Ha']}, ek2 {r['ek2']}, f-sum "
              f"{r['fsum_ratio']}, ranks {r['mpi_nproc']}; wall {w.get('seconds_last_ok')} s (est. "
              f"{r['estimate_wall_h']} h), segments {w.get('segments')}")
    for step, m in res["memory"].items():
        print(f"memory {step}: peak {m['peak_rss_sum_GiB']} GiB (est. {m['estimate_peak_GiB']}, gate "
              f"{m['gate_GiB']}), lowest MemAvailable {m['min_MemAvailable_GiB']} GiB")
    if a.json:
        with open(a.json, "w") as f:
            json.dump(res, f, indent=1)
            f.write("\n")


if __name__ == "__main__":
    sys.exit(main())
