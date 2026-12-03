#!/usr/bin/env python3
"""Compare the piserver step-0 validation with the x86 reference VM (snlo-r1) and msi.

usage: python3 -I compare_piserver.py REPO_VALIDATION_DIR PI_RAW_DIR MSI_RAW_DIR OUT_JSON
  REPO_VALIDATION_DIR: R012_sulfa-nlo/validation (holds vm_snlo-r1_20261028, msi_20261114, piserver_20261114)
  PI_RAW_DIR / MSI_RAW_DIR: copies of /data/validate from each machine (text outputs only)
Prints a plain-text report; writes every number to OUT_JSON.
"""
import glob
import json
import math
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(sys.argv[1])), "vm", "validate", "lib"))
import qe_out  # noqa: E402

VAL, PI_RAW, MSI_RAW, OUT = sys.argv[1:5]
MACH = {"vm": "vm_snlo-r1_20261028", "msi": "msi_20261114", "pi": "piserver_20261114"}
report = {}


def load(m, rel):
    p = os.path.join(VAL, MACH[m], rel)
    return json.load(open(p)) if os.path.exists(p) else None


def maxdiff(a, b):
    return max((abs(x - y) for x, y in zip(a, b)), default=0.0)


# ---------------------------------------------------------------- 1. testcode values (JSON) vs VM and msi
print("== QE test-suite / ph_base values as extracted by testcode (printed precision)")
tc = {}
for rel in ["qe_testsuite/cmp_vdw-d3.json", "qe_testsuite/cmp_hse-si111.json", "qe_testsuite/cmp_hse-si222.json",
            "qe_ph_d3hess/baseline_c.scf.out.json", "qe_ph_d3hess/baseline_c.phG.out.json"]:
    d = {m: load(m, rel) for m in MACH}
    name = os.path.basename(rel)[:-5]
    entry = {"passed": {m: (d[m] or {}).get("passed") for m in MACH}, "n_values": (d["pi"] or {}).get("n_values")}
    for ref in ("vm", "msi"):
        per_key = {}
        nonzero = 0
        for vp, vr in zip(d["pi"]["values"], d[ref]["values"]):
            assert (vp["key"], vp["index"]) == (vr["key"], vr["index"]), (rel, vp, vr)
            diff = abs(vp["test"] - vr["test"])
            per_key[vp["key"]] = max(per_key.get(vp["key"], 0.0), diff)
            nonzero += diff > 0
        entry[f"max_abs_diff_vs_{ref}"] = per_key
        entry[f"n_values_differing_vs_{ref}"] = nonzero
    # margin against the benchmark: largest |test - benchmark| per key
    entry["max_abs_dev_from_benchmark"] = {m: {} for m in MACH}
    for m in MACH:
        for v in d[m]["values"]:
            k = v["key"]
            entry["max_abs_dev_from_benchmark"][m][k] = max(entry["max_abs_dev_from_benchmark"][m].get(k, 0.0),
                                                            abs(v["test"] - v["benchmark"]))
    entry["problems_pi"] = d["pi"]["problems"]
    tc[name] = entry
    print(f"  {name}: passed vm/msi/pi = {entry['passed']['vm']}/{entry['passed']['msi']}/{entry['passed']['pi']};"
          f" {entry['n_values']} values; differing vs vm {entry['n_values_differing_vs_vm']}, vs msi {entry['n_values_differing_vs_msi']}")
    for k in entry["max_abs_diff_vs_vm"]:
        print(f"     {k:8s} max|pi-vm| {entry['max_abs_diff_vs_vm'][k]:.3g}  max|pi-msi| {entry['max_abs_diff_vs_msi'][k]:.3g}"
              f"  max|test-bench| vm {entry['max_abs_dev_from_benchmark']['vm'][k]:.3g} msi {entry['max_abs_dev_from_benchmark']['msi'][k]:.3g}"
              f" pi {entry['max_abs_dev_from_benchmark']['pi'][k]:.3g}")
report["testcode_values"] = tc

# ---------------------------------------------------------------- 2. D3 consistency energies
print("== D3 energies (Ry, from qe_testsuite/summary.json and d3_consistency.json)")
d3 = {m: load(m, "qe_testsuite/d3_consistency.json") for m in MACH}
d3r = {"passed": {m: d3[m]["passed"] for m in MACH}}
rows = [("vdw-d3.out (zero damping)", lambda j: j["original_energies_ry"])]
for i, lab in enumerate(["vdw-d3-bj.out (BJ, 3-body)", "vdw-d3-bj2b.out (BJ, 2-body)"]):
    rows.append((lab, lambda j, i=i: j["variants"][i]["energies_ry"]))
for lab, get in rows:
    e = {m: get(d3[m]) for m in MACH}
    d3r[lab] = {"energies": e, "max_abs_diff_vs_vm": maxdiff([e["pi"][k] for k in e["vm"]], [e["vm"][k] for k in e["vm"]]),
                "max_abs_diff_vs_msi": maxdiff([e["pi"][k] for k in e["msi"]], [e["msi"][k] for k in e["msi"]])}
    print(f"  {lab}: E_D3 vm {e['vm']['d3']} msi {e['msi']['d3']} pi {e['pi']['d3']}; total vm {e['vm']['total']}"
          f" pi {e['pi']['total']}; max |pi-vm| over all terms {d3r[lab]['max_abs_diff_vs_vm']:.3g}, vs msi {d3r[lab]['max_abs_diff_vs_msi']:.3g}")
report["d3_consistency"] = d3r

# ---------------------------------------------------------------- 3. d3hess report
print("== ph.x + D3(BJ) via d3hess.x (graphite)")
h = {m: load(m, "qe_ph_d3hess/d3hess_report.json") for m in MACH}
hr = {"verdict": {m: h[m]["verdict"] for m in MACH}}
for c in ("nod3", "d3"):
    fr = {m: h[m]["cases"][c]["ph_frequencies_cm1"] for m in MACH}
    hr[f"{c}_frequencies_cm1"] = fr
    hr[f"{c}_freq_max_abs_diff_vs_vm"] = maxdiff(fr["pi"], fr["vm"])
    hr[f"{c}_freq_max_abs_diff_vs_msi"] = maxdiff(fr["pi"], fr["msi"])
    for col in ("x", "z"):
        for kind in ("dfpt", "fd"):
            v = {m: h[m]["cases"][c]["columns"][col][kind] for m in MACH}
            hr[f"{c}_{col}_{kind}_max_abs_diff_vs_vm"] = maxdiff(v["pi"], v["vm"])
            hr[f"{c}_{col}_{kind}_max_abs_diff_vs_msi"] = maxdiff(v["pi"], v["msi"])
        hr[f"{c}_{col}_dfpt_minus_fd_max_abs"] = {m: h[m]["cases"][c]["columns"][col]["max_abs_diff"] for m in MACH}
    print(f"  {c}: freq pi {[round(x, 2) for x in fr['pi']]}")
    print(f"      max |pi-vm| {hr[c + '_freq_max_abs_diff_vs_vm']:.3g} cm-1, max |pi-msi| {hr[c + '_freq_max_abs_diff_vs_msi']:.3g} cm-1")
    for col in ("x", "z"):
        dd = hr[f"{c}_{col}_dfpt_minus_fd_max_abs"]
        print(f"      col {col}: DFPT-FD max abs vm {dd['vm']:.3g} msi {dd['msi']:.3g} pi {dd['pi']:.3g} Ry/bohr2;"
              f" DFPT |pi-vm| {hr[f'{c}_{col}_dfpt_max_abs_diff_vs_vm']:.3g}, FD |pi-vm| {hr[f'{c}_{col}_fd_max_abs_diff_vs_vm']:.3g}")
for col in ("x", "z"):
    hr[f"d3_part_{col}"] = {m: {k: h[m]["d3_part"][col][k] for k in ("max_abs_fd", "max_abs_diff", "rel_diff")} for m in MACH}
    dp = hr[f"d3_part_{col}"]
    print(f"  D3 part {col}: max|FD| vm {dp['vm']['max_abs_fd']:.4g} pi {dp['pi']['max_abs_fd']:.4g}; |DFPT-FD| vm {dp['vm']['max_abs_diff']:.3g}"
          f" msi {dp['msi']['max_abs_diff']:.3g} pi {dp['pi']['max_abs_diff']:.3g}; rel vm {dp['vm']['rel_diff']:.3g} pi {dp['pi']['rel_diff']:.3g}")
for k in ("selfcheck_max_dev_cm1", "baseline_rel_diff_nod3", "worst_rel_diff_d3_part"):
    hr[k] = {m: h[m][k] for m in MACH}
    print(f"  {k}: vm {h['vm'][k]:.3g} msi {h['msi'][k]:.3g} pi {h['pi'][k]:.3g}")
report["d3hess"] = hr

# ---------------------------------------------------------------- 4. ABINIT toptic comparisons
print("== ABINIT toptic")
a = {m: load(m, "abinit_toptic/summary.json") for m in MACH}
ar = {"passed": {m: a[m]["passed"] for m in MACH}, "files": {}}
for k in sorted(a["pi"]["comparisons"]):
    ar["files"][k] = {m: {x: a[m]["comparisons"].get(k, {}).get(x) for x in ("passed", "byte_identical", "summary")} for m in MACH}
    p = ar["files"][k]
    print(f"  {k}: pass vm/msi/pi {p['vm']['passed']}/{p['msi']['passed']}/{p['pi']['passed']};"
          f" byte-identical vm/msi/pi {p['vm']['byte_identical']}/{p['msi']['byte_identical']}/{p['pi']['byte_identical']}")
report["abinit_toptic"] = ar

# ---------------------------------------------------------------- 5. raw outputs piserver vs msi (full printed precision)
NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?")


def numbers(path, skip=None):
    out = []
    for line in open(path, errors="replace"):
        if line.lstrip().startswith("#"):
            continue
        if skip and skip(line):
            continue
        out.extend(float(x.replace("D", "E").replace("d", "e")) for x in NUM.findall(line))
    return out


def one(pattern):
    hits = sorted(glob.glob(pattern))
    return hits[-1] if hits else None


print("== raw outputs, piserver vs msi")
raw = {"optic": {}, "pw": {}, "ph": {}}
for sub in ("ref", "fullddk"):
    for fp in sorted(glob.glob(os.path.join(PI_RAW, "abinit_toptic", "*", sub, "toptic_2_*.out"))):
        fm = one(os.path.join(MSI_RAW, "abinit_toptic", "*", sub, os.path.basename(fp)))
        if not fm:
            continue
        a_, b_ = numbers(fp), numbers(fm)
        if len(a_) != len(b_):
            raw["optic"][f"{sub}/{os.path.basename(fp)}"] = {"error": f"{len(a_)} vs {len(b_)} numbers"}
            continue
        dabs = maxdiff(a_, b_)
        scale = max((abs(y) for y in b_), default=0.0)
        drel = max((abs(x - y) / abs(y) for x, y in zip(a_, b_) if abs(y) > 1e-3 * scale), default=0.0)
        raw["optic"][f"{sub}/{os.path.basename(fp)}"] = {"n": len(a_), "max_abs_diff": dabs, "max_value": scale,
                                                          "max_rel_diff_where_|v|>1e-3max": drel,
                                                          "identical": open(fp, "rb").read() == open(fm, "rb").read()}
for k, v in raw["optic"].items():
    print(f"  optic {k}: " + (v.get("error") or f"n={v['n']} max|d|={v['max_abs_diff']:.3g} (max|v| {v['max_value']:.3g}),"
                                               f" max rel {v['max_rel_diff_where_|v|>1e-3max']:.3g}, identical {v['identical']}"))
# toptic_1.abo: etotal of each dataset
ETOT = re.compile(r"^\s*etotal(\d*)\s+([-0-9.Ee+]+)", re.M)
for sub in ("ref", "fullddk"):
    fp = one(os.path.join(PI_RAW, "abinit_toptic", "*", sub, "toptic_1.abo"))
    fm = one(os.path.join(MSI_RAW, "abinit_toptic", "*", sub, "toptic_1.abo"))
    if fp and fm:
        ep, em = ETOT.findall(open(fp).read()), ETOT.findall(open(fm).read())
        raw["optic"][f"{sub}/toptic_1.abo etotal"] = {"pi": ep, "msi": em,
                                                       "max_abs_diff_Ha": maxdiff([float(x[1]) for x in ep], [float(x[1]) for x in em])}
        print(f"  {sub}/toptic_1.abo etotal pi {ep} msi {em}")

for fp in sorted(glob.glob(os.path.join(PI_RAW, "qe_*", "*", "**", "*.out"), recursive=True)):
    rel = fp.split(os.sep + "q-e" + os.sep)[-1] if os.sep + "q-e" + os.sep in fp else fp.split(os.sep + "graphite" + os.sep)[-1]
    if "graphite" in fp:
        rel = "graphite/" + rel
    t = qe_out.read(fp)
    if "Program PWSCF" not in t and "Program PHONON" not in t:
        continue
    tops = os.path.relpath(fp, PI_RAW).split(os.sep)[0]
    fm = one(os.path.join(MSI_RAW, tops, "*", *os.path.relpath(fp, os.path.join(PI_RAW, tops)).split(os.sep)[1:]))
    if not fm:
        continue
    tm = qe_out.read(fm)
    if "Program PWSCF" in t:
        ep, em = qe_out.pw_energies(t), qe_out.pw_energies(tm)
        d = {k: ep[k] - em[k] for k in ep if k in em}
        fpw = qe_out.pw_forces(t) if "Forces acting" in t else []
        fmw = qe_out.pw_forces(tm) if "Forces acting" in tm else []
        flat = lambda f: [x for row in f for x in (row if isinstance(row, (list, tuple)) else [row])]
        it = lambda s: re.findall(r"convergence has been achieved in\s+(\d+) iterations", s)
        raw["pw"][rel] = {"energy_diff_Ry": d, "max_abs_energy_diff_Ry": max((abs(x) for x in d.values()), default=0.0),
                          "max_abs_force_diff_Ry_bohr": maxdiff(flat(fpw), flat(fmw)) if fpw and fmw else None,
                          "scf_iterations": {"pi": it(t), "msi": it(tm)}, "total_Ry": {"pi": ep.get("total"), "msi": em.get("total")}}
    else:
        fp_, fm_ = qe_out.ph_frequencies(t) or [], qe_out.ph_frequencies(tm) or []
        raw["ph"][rel] = {"freq_pi": fp_, "freq_msi": fm_, "max_abs_freq_diff_cm1": maxdiff(fp_, fm_) if len(fp_) == len(fm_) else None}
for k, v in raw["pw"].items():
    print(f"  pw {k}: max|dE| {v['max_abs_energy_diff_Ry']:.3g} Ry, max|dF| {v['max_abs_force_diff_Ry_bohr']}, "
          f"total pi {v['total_Ry']['pi']} msi {v['total_Ry']['msi']}, scf it pi {v['scf_iterations']['pi']} msi {v['scf_iterations']['msi']}")
for k, v in raw["ph"].items():
    print(f"  ph {k}: max|dfreq| {v['max_abs_freq_diff_cm1']} cm-1")
report["raw_pi_vs_msi"] = raw
json.dump(report, open(OUT, "w"), indent=1)
print(f"written {OUT}")
