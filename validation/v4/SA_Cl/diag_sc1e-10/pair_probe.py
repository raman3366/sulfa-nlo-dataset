import sys, h5py, numpy as np
NB = 408
for p in sys.argv[1:]:
    with h5py.File(p, "r") as f:
        e = f["eigenvalues"][0, :, :NB]; o = f["occupations"][0, :, :NB]; k = f["reduced_coordinates_of_kpoints"][...]
    for ik in range(e.shape[0]):
        x = e[ik]
        for i in range(NB):
            for j in range(i + 1, NB):
                if x[i] == x[j]:
                    print(p, f"k{ik+1} {k[ik].round(4).tolist()} bands {i+1},{j+1} e={x[i]!r} Ha occ={o[ik,i]},{o[ik,j]}")
