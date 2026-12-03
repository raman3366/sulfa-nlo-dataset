import sys, h5py, numpy as np
for p in sys.argv[1:]:
    with h5py.File(p, "r") as f:
        lc = f["linopt_components"][...] if "linopt_components" in f else None
        e = f["linopt_epsilon"] if "linopt_epsilon" in f else None
        w = f["wmesh"][...]
        print(p.split("/")[-1], "lc=", None if lc is None else (lc.shape, lc.dtype, lc.tolist()),
              "eps=", None if e is None else (e.shape, e.size), "w=", w.shape, float(w[1]), float(w[-1]),
              "nan_eps=", None if e is None or not e.size else int(np.isnan(e[...]).sum()))
