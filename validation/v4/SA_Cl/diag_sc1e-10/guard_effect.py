"""Effect of the scissor 1.0E-10 Ha NaN guard on optic legs that were NaN-free without it (A3ref, A1ref) and
NaN count of every leg. usage: python -I guard_effect.py ORIG_RUN DIAG_RUN  (prints JSON)"""
import sys, json, h5py, numpy as np
orig, diag = sys.argv[1:3]
res = {}
for t in ("R", "A3ref", "A1ref", "A3prod_gsr", "A3prod_wfk"):
    r = {}
    with h5py.File(f"{diag}/optic_{t}_OPTIC.nc", "r") as B:
        y = B["linopt_epsilon"][...]
        r["nan_guarded"] = int(np.isnan(y).sum()); r["size"] = int(y.size)
        with h5py.File(f"{orig}/optic_{t}_OPTIC.nc", "r") as A:
            x = A["linopt_epsilon"][...]
            r["nan_unguarded"] = int(np.isnan(x).sum())
            if not np.isnan(x).any() and not np.isnan(y).any():
                m = np.abs(x).max()
                r["max_abs_diff"] = float(np.abs(x - y).max()); r["rel_to_max"] = r["max_abs_diff"] / m
                pc = []
                for c in range(x.shape[1]):
                    mc = np.abs(x[:, c]).max()
                    if mc > 1e-3 * m:
                        pc.append(float(np.abs(x[:, c] - y[:, c]).max() / mc))
                r["rel_per_component_max"] = max(pc)
    res[t] = r
print(json.dumps(res, indent=1))
