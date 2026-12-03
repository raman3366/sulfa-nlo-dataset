import sys, h5py, numpy as np
NB = 408
for p in sys.argv[1:]:
    with h5py.File(p, "r") as f:
        e = f["eigenvalues"][0, :, :NB]
    out = []
    for ik in range(e.shape[0]):
        x = e[ik]
        d = np.diff(np.sort(x))
        exact = int((d == 0).sum()); tiny = int((np.abs(d) < 1e-10).sum()); small = int((np.abs(d) < 1e-6).sum())
        out.append(f"k{ik+1}:{exact}/{tiny}/{small}")
    print(p, "exact/|<1e-10|/|<1e-6| equal neighbours in bands 1-%d:" % NB, " ".join(out))
