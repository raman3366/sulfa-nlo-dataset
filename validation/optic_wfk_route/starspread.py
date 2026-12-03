import sys, h5py, numpy as np
path, nbs = sys.argv[1], int(sys.argv[2])
e = h5py.File(path, "r")["eigenvalues"][0][:, :nbs]
nk = len(e); used = set(); stars = []
for i in range(nk):
    if i in used: continue
    s = [j for j in range(nk) if j not in used and np.abs(e[j] - e[i]).max() < 1e-6]; used |= set(s); stars.append(s)
print(f"{path}: nk {nk}, stars {len(stars)}, max eigenvalue spread within a star (bands <= {nbs}) {max(np.ptp(e[s], axis=0).max() for s in stars):.2e} Ha")
