#!/usr/bin/env python3
"""s5_queue.py -- on snlo-s5: submit / repoint for the KDP_b expedge track (validation/kdpb_expedge_s5). The submit and
repoint logic of vm/s2_lane2.py (s2 lane 2), unchanged except for the paths; staged to /data/runs/ar1083/tools/.

  python3 s5_queue.py submit /data/runs/ar1083/jobs_s5/GROUP [--yes]  # sulfa-queue validate every file of ORDER.txt,
                                                                      # then submit in that order (dry run without --yes)
  python3 s5_queue.py repoint JOB_ID DEP[,DEP] [--yes]                # set depends_on of a still-QUEUED job (atomic
        job.json rewrite, then sulfa-queue validate); e.g. release the group if the phonon rescue ends without
        KDP_b_ice-phr_dynmat 'done':  repoint OPT1083CHK-s5 KDP_b_ice-phr_collect --yes   (or any job that is done)
"""
import json
import os
import subprocess
import sys


def submit(d, yes):
    order = [l.strip() for l in open(os.path.join(d, "ORDER.txt")) if l.strip()]
    bad = 0
    for jid in order:
        r = subprocess.run(["sulfa-queue", "validate", os.path.join(d, jid + ".json")], capture_output=True, text=True)
        if r.returncode != 0:
            bad += 1
            print(f"INVALID {jid}: {(r.stdout + r.stderr).strip()}")
    print(f"validate: {len(order) - bad}/{len(order)} OK")
    if bad:
        sys.exit(1)
    if not yes:
        print("dry run: add --yes to submit " + " -> ".join(order[:3]) + (" ..." if len(order) > 3 else ""))
        return
    for jid in order:
        subprocess.run(["sulfa-queue", "submit", os.path.join(d, jid + ".json"), "--id", jid], check=True)
    print(f"submitted {len(order)} jobs: {order[0]} ... {order[-1]}")


def repoint(jid, deps, yes):
    d = os.path.join("/data/queue", jid)
    st = json.load(open(os.path.join(d, "status.json")))
    if st["state"] != "queued":
        sys.exit(f"{jid} is {st['state']}, not queued: nothing changed")
    for x in deps:
        if not os.path.isdir(os.path.join("/data/queue", x)):
            sys.exit(f"dependency {x} is not a queue job: nothing changed")
    p = os.path.join(d, "job.json")
    j = json.load(open(p))
    print(f"{jid}: depends_on {j['depends_on']} -> {deps}")
    if not yes:
        print("dry run: add --yes")
        return
    j["depends_on"] = deps
    with open(p + ".tmp", "w") as f:
        json.dump(j, f, indent=1)
    os.replace(p + ".tmp", p)
    r = subprocess.run(["sulfa-queue", "validate", p], capture_output=True, text=True)
    print("validate rc", r.returncode)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["submit"] and len(a) in (2, 3):
        submit(a[1], "--yes" in a[2:])
    elif a[:1] == ["repoint"] and len(a) in (3, 4):
        repoint(a[1], [x for x in a[2].split(",") if x], "--yes" in a[3:])
    else:
        sys.exit(__doc__)
