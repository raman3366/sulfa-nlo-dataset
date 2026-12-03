#!/usr/bin/env python3
"""Summary of the msi ABINIT 10.0.3 --dry-run logs of 29 Nov 2026 (runs/*/dry.log) -> SUMMARY.json: per run the
per-dataset memory estimate ("P This job should need less than ... Mbytes"), mpw/nfft/nkpt, mkmem, ngfft and the
WARNING count. Standard library; run with python3 -I from this folder."""
import json, os, re
out = {}
for d in sorted(os.listdir("runs")):
    t = open(os.path.join("runs", d, "dry.log"), errors="ignore").read()
    out[d] = {"est_MB": [float(x) for x in re.findall(r"P This job should need less than\s+([0-9.]+) Mbytes", t)],
              "mpw_nfft_nkpt": [list(map(int, m)) for m in re.findall(r"mpw =\s+(\d+)\s+nfft =\s+(\d+)\s+nkpt =\s+(\d+)", t)],
              "mkmem": [int(x) for x in re.findall(r"mkmem =\s+(\d+)", t)][:8],
              "ngfft": sorted(set(re.findall(r"ngfft\s+(\d+\s+\d+\s+\d+)", t))),
              "mpi_nproc": sorted(set(int(x) for x in re.findall(r"mpi_nproc: (\d+)", t))),
              "warnings": t.count("--- !WARNING"),
              "warning_kinds": sorted(set(l.strip() for l in re.findall(r"message: \|\n(.*)\n", t)))}
json.dump(out, open("SUMMARY.json", "w"), indent=1)
print(len(out), "runs")
