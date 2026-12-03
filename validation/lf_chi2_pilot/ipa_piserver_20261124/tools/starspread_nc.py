"""starspread.py (validation/optic_wfk_route/starspread.py, md5 b4127919) with the eigenvalues read through ncdump
instead of h5py (piserver's venv has no h5py; ncdump comes with the runner's env 'abinit'). The algorithm and the
printed line are unchanged, so analyse_step1.py (G6) parses this output as it parses starspread.py's.
Validated in the ARM check job ARMCHK-T1A1-cmp: on msi's T1 ddk_xo_EVK.nc (96 bands) it must print the same numbers
as the archived starspread.py result 'nk 27, stars 8, ... (bands <= 96) 5.41e-09 Ha'.
usage: python -I starspread_nc.py EVK.nc NBS"""
import os, re, subprocess, sys
import numpy as np
path, nbs = sys.argv[1], int(sys.argv[2])
out = subprocess.run([os.environ.get("NCDUMP", "ncdump"), "-p", "9,17", "-v", "eigenvalues", path], capture_output=True,
                     text=True, check=True).stdout
head, data = out.split("\ndata:\n", 1)
dims = {m.group(1): int(m.group(2)) for m in re.finditer(r"^\s*(\w+) = (\d+) ;", head.split("variables:")[0], re.M)}
shape = [dims[d.strip()] for d in re.search(r"double eigenvalues\(([^)]*)\)", head).group(1).split(",")]
vals = re.search(r"^\s*eigenvalues =\s*(.*?)\s*;\s*$", data, re.M | re.S).group(1)
e = np.array([float(t) for t in vals.replace("\n", " ").split(",") if t.strip()]).reshape(shape)[0][:, :nbs]
nk = len(e); used = set(); stars = []
for i in range(nk):
    if i in used: continue
    s = [j for j in range(nk) if j not in used and np.abs(e[j] - e[i]).max() < 1e-6]; used |= set(s); stars.append(s)
print(f"{path}: nk {nk}, stars {len(stars)}, max eigenvalue spread within a star (bands <= {nbs}) {max(np.ptp(e[s], axis=0).max() for s in stars):.2e} Ha")
