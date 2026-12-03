#!/usr/bin/env python3
"""On s1: move the S18SCAN jobs ahead of the queued P9 -r1 jobs (scan first, right after S1-8 -300).
Each queued scan job is cancelled and resubmitted as <id>-r1 with depends_on: 462 -> S1-8 -300, 693 -> 462-r1, 231 -> 693-r1.
usage: python3 reorder_scan.py [--yes]"""
import json, os, subprocess, sys
qd = "/data/queue"; yes = "--yes" in sys.argv
order = ["AR1083-S18SCAN-SA_NO3-optic_hse_nbs462", "AR1083-S18SCAN-SA_NO3-optic_hse_nbs693", "AR1083-S18SCAN-SA_NO3-optic_hse_nbs231"]
prev = "AR1083-S18-SA_NO3-optic_hse_minus300meV"
for j in order:
    st = json.load(open(f"{qd}/{j}/status.json"))["state"]
    if st != "queued":
        sys.exit(f"{j} is {st}, not queued: stop")
for j in order:
    new = f"{j}-r1"
    if os.path.exists(f"{qd}/{new}"):
        sys.exit(f"{new} exists: stop")
    job = json.load(open(f"{qd}/{j}/job.json")); job["job_id"] = new; job["depends_on"] = [prev]
    path = f"/data/tmp/{new}.json"
    print(f"cancel {j}; resubmit as {new} depends_on {[prev]}")
    if yes:
        subprocess.run(["sulfa-queue", "cancel", j], check=True)
        json.dump(job, open(path, "w"), indent=1)
        subprocess.run(["sulfa-queue", "validate", path], check=True, stdout=subprocess.DEVNULL)
        subprocess.run(["sulfa-queue", "submit", path, "--id", new], check=True)
    prev = new
print("last scan id:", prev); print("" if yes else "dry run: add --yes")
