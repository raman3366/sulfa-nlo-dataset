#!/usr/bin/env python3
"""SA_Cl Q2 on rit-hpc: information checks of a pulled result tree (pull_q2_rithpc.sh DEST) against s6 and against
the package's own memory estimates. Standard library only; runs on the Pi; reads files only (writes --json only).

  python3 validation/q2_SA_Cl_rithpc_20261126/q2_parity.py DEST [--json OUT]

1. nscf_half (main copy) vs s6's run of the same input on the same ground state (ref_s6/nscf_half.abo, 19 Nov 2026):
   completion, final residm; and the eigcheck result (eig_check_vs_s6.json, stage_v2/eig_check.py, tol 1e-6 Ha).
2. ddk_x (lane) vs s6's ddk_x.abo (6 ranks, 20 Nov 2026): iterations, the converged 2DEtotal of the last ETOT line,
   the non-variational 2DEtotal, ek2, the f-sum rule ratio and the eight 2nd-order energy components; absolute
   differences. s6 ran no other DFPT step to the end, so ddk_y/z and the E-fields have no s6 reference.
3. Peak memory of every pulled step (mem_<step>.seg*.txt: largest summed RSS of its abinit ranks and lowest
   MemAvailable) next to the estimate in q2_rithpc_estimates.json.
Information only: the acceptance of each step stays abinit_restart.py DONE (as on s6).
"""
import argparse
import glob
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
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
    et = re.findall(r"^\s*-?ETOT\s+(\d+)\s+" + NUM, t, re.M)
    if et:
        out["iterations"] = int(et[-1][0])
        out["etot_last_Ha"] = fnum(et[-1][1])
    m = re.search(r"non-var\. 2DEtotal :\s*" + NUM, t)
    out["nonvar_2DEtotal_Ha"] = fnum(m.group(1)) if m else None
    m = re.search(r"ek2=\s*" + NUM, t)
    out["ek2"] = fnum(m.group(1)) if m else None
    m = re.search(r"f-sum rule ratio=\s*" + NUM, t)
    out["fsum_ratio"] = fnum(m.group(1)) if m else None
    comps = {}
    for k, v in re.findall(r"\b(kin0|eigvalue|local|loc psp|Hartree|xc|edocc|enl0|enl1|erelax|fr\.kin|fr\.loc|"
                           r"fr\.nonl|fr\.xc|Ewald|eovl1|elpsp1)=\s*" + NUM, t):
        comps.setdefault(k, fnum(v))
    out["components"] = comps
    m = re.search(r"wall=\s*" + NUM, t[t.find("Proc.   0 individual time"):] if "Proc.   0 individual time" in t else "")
    out["rank0_wall_s"] = fnum(m.group(1)) if m else None
    m = re.search(r"mpi_nproc:\s*(\d+)", t)
    out["mpi_nproc"] = int(m.group(1)) if m else None
    return out


def diff(a, b):
    d = {}
    for k in ("iterations", "etot_last_Ha", "nonvar_2DEtotal_Ha", "ek2", "fsum_ratio", "residm_last"):
        if a.get(k) is not None and b.get(k) is not None:
            d[k] = abs(a[k] - b[k])
    for k in sorted(set(a.get("components", {})) & set(b.get("components", {}))):
        d["component " + k] = abs(a["components"][k] - b["components"][k])
    return d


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


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("dest")
    ap.add_argument("--json")
    a = ap.parse_args()
    D = a.dest
    res = {"dest": D}
    main5 = os.path.join(D, "SA_Cl/05_abinit_dfpt_eps")
    if os.path.isfile(os.path.join(main5, "nscf_half.abo")):
        r, s = abo_facts(os.path.join(main5, "nscf_half.abo")), abo_facts(os.path.join(HERE, "ref_s6/nscf_half.abo"))
        res["nscf_half"] = {"rit-hpc": r, "s6": s, "abs_diff": diff(r, s)}
        ej = os.path.join(main5, "eig_check_vs_s6.json")
        if os.path.isfile(ej):
            e = json.loads(read(ej))
            res["eigcheck"] = {k: e.get(k) for k in ("verdict", "max_abs_delta_Ha", "matched", "nconv", "tol_Ha", "at")}
    dx = os.path.join(D, "lanes/dfpt_ddk_x/SA_Cl/05_abinit_dfpt_eps/ddk_x.abo")
    if os.path.isfile(dx):
        r, s = abo_facts(dx), abo_facts(os.path.join(HERE, "ref_s6/ddk_x.abo"))
        res["ddk_x"] = {"rit-hpc": r, "s6": s, "abs_diff": diff(r, s)}
    est = {}
    ep = os.path.join(HERE, "q2_rithpc_estimates.json")
    if os.path.isfile(ep):
        est = json.loads(read(ep)).get("jobs", {})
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
                               "estimate_peak_GiB": e.get("peak_GiB")}
    for k in ("nscf_half", "ddk_x"):
        if k in res:
            print(f"{k}: rit-hpc vs s6 abs diff " + ", ".join(f"{n} {v:.3g}" for n, v in res[k]["abs_diff"].items()))
    if "eigcheck" in res:
        print(f"eigcheck: {res['eigcheck']['verdict']} max |d eps| {res['eigcheck']['max_abs_delta_Ha']:.3e} Ha")
    for step, m in res["memory"].items():
        print(f"memory {step}: peak {m['peak_rss_sum_GiB']} GiB (est. {m['estimate_peak_GiB']}), "
              f"lowest MemAvailable {m['min_MemAvailable_GiB']} GiB")
    if a.json:
        with open(a.json, "w") as f:
            json.dump(res, f, indent=1)
            f.write("\n")


if __name__ == "__main__":
    sys.exit(main())
