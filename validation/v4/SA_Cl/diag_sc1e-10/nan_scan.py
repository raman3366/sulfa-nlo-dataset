import sys, h5py, numpy as np
def walk(g, path=""):
    for k, v in g.items():
        if isinstance(v, h5py.Dataset):
            if v.dtype.kind in "fc" and v.size:
                a = v[...]
                n = int(np.isnan(a).sum()) if a.dtype.kind == "f" else int(np.isnan(a.real).sum() + np.isnan(a.imag).sum())
                if n: yield f"{path}{k}{v.shape} nan={n}/{a.size}"
        else:
            yield from walk(v, f"{path}{k}/")
for p in sys.argv[1:]:
    try:
        with h5py.File(p, "r") as f:
            hits = list(walk(f))
            print(p, "NaN-datasets:", hits if hits else "none")
    except Exception as e:
        print(p, "ERR", e)
