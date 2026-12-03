#!/usr/bin/env python3
"""V4-0a verdict with h5py (msi's py env has no netCDF4; ABINIT's *_EIG.nc are netCDF-4 = HDF5 files). The checks and
keys of validation/v4/V4_0a_kpt_distrb/cmp_v4_0a.py unchanged (eigenvalues vs T1 <= 1e-12 Ha, k list identical, run
completed, no ERROR/BUG; WFK bytes informational), plus the evidence that the map was used: rank 0's k-points from the
ABINIT log lines "initwf: disk file gives npw= ... for kpt number= K" / "wfconv: ... for ikpt= K" and mkmem (k on rank 0)
from the .abo header, against the k that the kpt_distrb file gives rank 0 and the default block layout.
usage (msi py env): python -I cmp_v4_0a_h5py.py T1_RUN_DIR V4_0A_DIR"""
import filecmp
import json
import re
import sys

import h5py
import numpy as np

t1, w = sys.argv[1], sys.argv[2]


def eig(p):
    with h5py.File(p, "r") as d:
        return np.array(d["Eigenvalues"][()]), np.array(d["Kptns"][()])


e1, k1 = eig(f"{t1}/nscf_ibzo_EIG.nc")
e2, k2 = eig(f"{w}/nscf_ibzo_EIG.nc")
de = float(np.max(np.abs(e1 - e2)))
dk = float(np.max(np.abs(k1 - k2)))
log = open(f"{w}/nscf_ibz.abi.log", errors="replace").read()
abo = open(f"{w}/nscf_ibz.abo", errors="replace").read()
used_file = "kpt_distrb" in log or "kpt_distrb" in abo
ks = sorted({int(m) for m in re.findall(r"k pt\s*#\s*(\d+)", log)})
wfk_same = filecmp.cmp(f"{t1}/nscf_ibzo_WFK", f"{w}/nscf_ibzo_WFK", shallow=False)
errors = re.findall(r"ERROR|BUG", log + abo)
res = {"max_abs_deig_Ha": de, "max_abs_dkpt": dk, "eig_shape": list(e1.shape), "rank0_log_kpts": ks,
       "log_mentions_kpt_distrb": used_file, "wfk_byte_identical": wfk_same, "n_error_lines": len(errors),
       "abo_completed": "Calculation completed" in abo}
res["eig_pass"] = de <= 1e-12 and dk == 0.0 and res["abo_completed"] and not errors


# --- map evidence (added): which k did rank 0 handle, and how many
def rank0_k(logtext):
    a = {int(k) for k in re.findall(r"initwf: disk file gives npw=\s*\d+.*kpt number=\s*(\d+)", logtext)}
    b = {int(k) for k in re.findall(r"wfconv:.*for ikpt=\s*(\d+)", logtext)}
    return sorted(a), sorted(b)


def mkmem(abotext):
    m = re.search(r"\bmkmem =\s*(\d+)", abotext)
    return int(m.group(1)) if m else None


mapping = [int(x) for x in open(f"{w}/kpt_distrb").read().split()]
nk = len(mapping)
want0 = [k + 1 for k, r in enumerate(mapping) if r == 0]
nproc = max(mapping) + 1
nb = -(-nk // nproc)
default0 = [k + 1 for k in range(nk) if k // nb == 0]
t1log = open(f"{t1}/nscf_ibz.abi.log", errors="replace").read()
t1abo = open(f"{t1}/nscf_ibz.abo", errors="replace").read()
i2, w2 = rank0_k(log)
i1, w1 = rank0_k(t1log)
res["map"] = mapping
res["rank0_k_from_map"] = want0
res["rank0_k_default_blocks"] = default0
res["v4_0a_rank0_initwf_k"], res["v4_0a_rank0_wfconv_k"], res["v4_0a_mkmem"] = i2, w2, mkmem(abo)
res["t1_rank0_initwf_k"], res["t1_rank0_wfconv_k"], res["t1_mkmem"] = i1, w1, mkmem(t1abo)
res["map_used"] = (i2 == want0 and w2 == want0 and res["v4_0a_mkmem"] == len(want0)
                   and i1 == default0 and res["t1_mkmem"] == len(default0))
res["verdict"] = "PASS" if (res["eig_pass"] and res["map_used"]) else "FAIL"
print(json.dumps(res, indent=1))
