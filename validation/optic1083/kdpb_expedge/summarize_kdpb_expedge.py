#!/usr/bin/env python3
"""KDP_b_ice expedge (e712) records, small JSON/text parsing only (runs on the Pi):
1. jobs_s5.tsv: the 10 s5 jobs (OPT1083CHK-s5 + 9 AR1083-S5X-KDP_b_ice-e712-optic_expedge_*) from the s5 final snapshot's
   queue/<job>/status.json and, for the optic jobs, run_meta_<stem>.txt (optic md5, input md5, wall, max RSS, status line).
2. compare_kdp_expedge.{json,txt}: d36/d14/d25 (KDP tetragonal frame) at 1064 nm, 1550 nm and the lowest omega and
   Delta n at 1064/532 nm of KDP_b expedge_ar1083 next to KDP_b production_ar1083 (NC HSE scissor), its -0.3 eV run
   (scissor 4.3 meV above expedge's, a cross-check of the three jobs that ran on two dates) and KDP_a/KDP_c expedge_ar1083,
   every number read from the analysis JSONs.
usage: python3 -I summarize_kdpb_expedge.py SNAPSHOT_DIR OUT_DIR   (from the repo root)
"""
import json
import os
import re
import sys

SNAP, OUT = sys.argv[1], sys.argv[2]
JOBS = ["OPT1083CHK-s5"] + [f"AR1083-S5X-KDP_b_ice-e712-optic_expedge_{c}" for c in
                            ("lin11", "lin22", "lin33", "lin23", "lin13", "lin12", "shg123", "shg213", "shg312")]
RUN = os.path.join(SNAP, "runs/ar1083/KDP_b_ice/expedge_ar1083_e712")

rows = [["job_id", "host", "state", "last_rc", "attempts", "restarts", "started_at", "ended_at", "elapsed_s", "ranks",
         "optic_md5", "input_md5", "wall", "maxrss_kB", "status_line"]]
for j in JOBS:
    s = json.load(open(os.path.join(SNAP, "queue", j, "status.json")))
    meta = dict(optic_md5="", input_md5="", wall="", maxrss_kB="", status_line="")
    if j != "OPT1083CHK-s5":
        stem = j.split("e712-")[1]
        t = open(os.path.join(RUN, f"run_meta_{stem}.txt")).read()
        meta["optic_md5"] = re.search(r"optic \S+ \(md5 (\w+)\)", t).group(1)
        meta["input_md5"] = re.search(r"input md5 (\w+)", t).group(1)
        m = re.search(r"wall (\S+) maxrss_kB (\d+)", t)
        meta["wall"], meta["maxrss_kB"] = m.group(1), m.group(2)
        meta["status_line"] = re.search(r"status: (.*)", t).group(1).strip()
    rows.append([j, s["host"].split(".")[0], s["state"], str(s["last_rc"]), str(s["attempts"]), str(s["restarts"]),
                 s["started_at"], s["ended_at"], str(s["elapsed_s"]), str(s["layout"]["ranks"])] + list(meta.values()))
with open(os.path.join(OUT, "jobs_s5.tsv"), "w") as f:
    f.write("".join("\t".join(r) + "\n" for r in rows))


def res(p):
    r = json.load(open(p))["results"]
    return r[0] if isinstance(r, list) else r


def pick(p):
    a = res(p)
    c = a["chi2"]
    d = {}
    for key, blk in (("1064", c["at"]["1064"]), ("1550", c["at"]["1550"]), ("static", c["static"])):
        k = blk["kdp"]
        d[key] = {n: k[f"{n}_t"][0] for n in ("d36", "d14", "d25") if f"{n}_t" in k}
    d["E_static_eV"] = c["static"]["E_eV"]
    d["delta_n"] = {wl: a["linear"]["at"][wl]["delta_n"] for wl in ("1064", "532")}
    d["scissor_Ha"] = a["optic_parameters"]["scissor"]
    d["nband_sum"] = a["optic_parameters"]["nband_sum"]
    d["route"] = a["shg_normalisation"]["route"]
    return d


SRC = {
    "KDP_b_expedge_e712": "results/stage3/KDP_b_ice/expedge_ar1083/optic_expedge_analysis.json",
    "KDP_b_production_ar1083": "results/stage3/KDP_b_ice/production_ar1083/optic_hse_analysis.json",
    "KDP_b_production_ar1083_minus300meV": "results/stage3/KDP_b_ice/production_ar1083/optic_hse_minus300meV_analysis.json",
    "KDP_a_expedge_ar1083": "results/stage3/KDP_a_Fdd2/expedge_ar1083/optic_expedge_analysis.json",
    "KDP_c_expedge_ar1083": "results/stage3/KDP_c_midH/expedge_ar1083/optic_expedge_analysis.json",
}
V = {k: pick(p) for k, p in SRC.items()}
E = V["KDP_b_expedge_e712"]
cmp_ = {}
for ref in SRC:
    if ref == "KDP_b_expedge_e712":
        continue
    R = V[ref]
    cmp_[ref] = {key: {n: E[key][n] / R[key][n] for n in ("d36", "d14", "d25") if n in R[key]}
                 for key in ("1064", "1550", "static")}
    cmp_[ref]["delta_n"] = {wl: E["delta_n"][wl] / R["delta_n"][wl] for wl in ("1064", "532")}
json.dump(dict(sources=SRC, values=V, ratio_KDP_b_expedge_over=cmp_), open(os.path.join(OUT, "compare_kdp_expedge.json"), "w"),
          indent=1)
with open(os.path.join(OUT, "compare_kdp_expedge.txt"), "w") as f:
    f.write("KDP tetragonal-frame d (pm/V, Re, (R+AR)/2 route) and IPA Delta n; ratio = KDP_b expedge / reference\n")
    for k, d in V.items():
        f.write(f"{k:38s} scissor {d['scissor_Ha']} Ha nband_sum {d['nband_sum']} route {d['route']}: "
                + "; ".join(f"{key} " + " ".join(f"{n} {d[key][n]:.4f}" for n in d[key]) for key in ("1064", "1550", "static"))
                + f"; Delta n 1064 {d['delta_n']['1064']:.5f}, 532 {d['delta_n']['532']:.5f}\n")
    for ref, c in cmp_.items():
        f.write(f"KDP_b expedge / {ref}: "
                + "; ".join(f"{key} " + " ".join(f"{n} {c[key][n]:.4f}" for n in c[key]) for key in ("1064", "1550", "static"))
                + f"; Delta n 1064 {c['delta_n']['1064']:.4f}, 532 {c['delta_n']['532']:.4f}\n")
print(open(os.path.join(OUT, "jobs_s5.tsv")).read() + open(os.path.join(OUT, "compare_kdp_expedge.txt")).read())
