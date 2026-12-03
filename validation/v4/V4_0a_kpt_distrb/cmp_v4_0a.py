#!/usr/bin/env python3
"""V4-0a verdict: eigenvalues of the kpt_distrb NSCF vs T1's archived NSCF (<= 1e-12 Ha), k-point list identical,
mapped distribution used (log), WFK bytes (informational). usage (msi py env): python -I cmp_v4_0a.py T1_RUN_DIR V4_0A_DIR"""
import filecmp, json, re, sys
import numpy as np
from netCDF4 import Dataset
t1, w = sys.argv[1], sys.argv[2]
def eig(p):
    with Dataset(p) as d:
        return np.array(d["Eigenvalues"][:]), np.array(d["Kptns"][:])
e1, k1 = eig(f"{t1}/nscf_ibzo_EIG.nc"); e2, k2 = eig(f"{w}/nscf_ibzo_EIG.nc")
de = float(np.max(np.abs(e1 - e2))); dk = float(np.max(np.abs(k1 - k2)))
log = open(f"{w}/nscf_ibz.abi.log", errors="replace").read()
abo = open(f"{w}/nscf_ibz.abo", errors="replace").read()
used_file = "kpt_distrb" in log or "kpt_distrb" in abo
# the default block map would give rank 0 k 1-4; the mapped run gives rank 0 k 2,5,8. Report the k indices rank 0's log shows.
ks = sorted({int(m) for m in re.findall(r"k pt\s*#\s*(\d+)", log)})
wfk_same = filecmp.cmp(f"{t1}/nscf_ibzo_WFK", f"{w}/nscf_ibzo_WFK", shallow=False)
errors = re.findall(r"ERROR|BUG", log + abo)
res = {"max_abs_deig_Ha": de, "max_abs_dkpt": dk, "eig_shape": list(e1.shape), "rank0_log_kpts": ks,
       "log_mentions_kpt_distrb": used_file, "wfk_byte_identical": wfk_same, "n_error_lines": len(errors),
       "abo_completed": "Calculation completed" in abo}
res["eig_pass"] = de <= 1e-12 and dk == 0.0 and res["abo_completed"] and not errors
print(json.dumps(res, indent=1))
