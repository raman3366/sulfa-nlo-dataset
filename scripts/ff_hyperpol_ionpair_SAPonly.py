"""Preliminary test 2: B3LYP/6-31+G(d) on the H-bonded ion pair cut from the crystal
(N1-H1A...O5 contact), X-H normalised to neutron lengths.
  - HOMO/LUMO gap, dipole
  - TDA-TDDFT lowest excitations -> rough UV cutoff
  - finite-field alpha and beta (static) in the CRYSTAL Cartesian frame
  - oriented-gas projection onto point group m (Pc, Z=2) -> SHG packing efficiency
    and Lorentz-Lorenz birefringence estimate.
Screening-level only; production numbers come from periodic DFT (see README).
On a compute VM:  XC=camb3lyp BASIS=aug-cc-pvdz NTHREADS=32 python3 ff_hyperpol_ionpair.py ../00_structure/SAP_CCDC1016950_xray.cif"""
import json, time, sys, numpy as np
from ase.io import read
from pyscf import gto, dft, tdscf, lib

import os
lib.num_threads(int(os.environ.get("NTHREADS", "2")))
XC, BASIS = os.environ.get("XC", "b3lyp"), os.environ.get("BASIS", "6-31+g*")
t0 = time.time()
cell = read(sys.argv[1])
# NB: ASE expands the cell site-by-site (C1, C1', C2, C2' ...) and wraps into [0,1),
# so the asymmetric unit is taken straight from the CIF atom_site loop (unwrapped, contiguous).
rows = [l.split() for l in open(sys.argv[1]).read().split("_atom_site_U_iso_or_equiv")[1].strip().splitlines() if l.strip()]
labels = [r[0] for r in rows]; el = [r[1] for r in rows]
frac = np.array([[float(r[2]), float(r[3]), float(r[4])] for r in rows])
nasym = len(rows)
# move anion (P + O3..O6 + H3A + H4A) by -c so O5 is H-bonded to N1-H1A (symmetry code i)
anion = [i for i, l in enumerate(labels) if l in ("P1", "O3", "O4", "O5", "O6", "H3A", "H4A")]
frac[anion] += [0, 0, -1]
xyz = frac @ cell.cell[:]
# neutron-normalised X-H (CrystalExplorer convention)
L = {"C": 1.083, "N": 1.009, "O": 0.983}
for i, e in enumerate(el):
    if e == "H":
        d = np.linalg.norm(xyz - xyz[i], axis=1); d[i] = 9; d[[k for k in range(nasym) if el[k] == "H"]] = 9
        p = int(np.argmin(d)); v = xyz[i] - xyz[p]
        xyz[i] = xyz[p] + v / np.linalg.norm(v) * L[el[p]]
dNO = np.linalg.norm(xyz[labels.index("N1")] - xyz[labels.index("O5")])
FRAG = os.environ.get("FRAGMENT", "ionpair")          # ionpair | cation | anion
CHG = {"ionpair": 0, "cation": 1, "anion": -1}[FRAG]
if FRAG != "ionpair":
    keep = [k for k in range(nasym) if (k in anion) == (FRAG == "anion")]
    el, xyz = [el[k] for k in keep], xyz[keep]
    nasym = len(keep)
mol = gto.M(atom=[(e, tuple(r)) for e, r in zip(el, xyz)], basis=BASIS, charge=CHG, spin=0,
            unit="Angstrom", verbose=0)
with open(f"{FRAG}_crystal_frame_used.xyz", "w") as f:
    f.write(f"{nasym}\nion pair, crystal Cartesian frame (x||a, y||b, z in ac), X-H normalised\n")
    for e, r in zip(el, xyz): f.write(f"{e} {r[0]:.5f} {r[1]:.5f} {r[2]:.5f}\n")

def scf(F=np.zeros(3), dm0=None):
    mf = dft.RKS(mol).density_fit(); mf.xc = XC; mf.grids.level = 3
    mf.conv_tol = 1e-11; mf.conv_tol_grad = 1e-7; mf.max_cycle = 150
    h0 = mf.get_hcore()
    with mol.with_common_orig((0, 0, 0)):
        r = mol.intor_symmetric("int1e_r", comp=3)
    mf.get_hcore = lambda *a: h0 + np.einsum("x,xij->ij", F, r)
    mf.kernel(dm0=dm0)
    with mol.with_common_orig((0, 0, 0)):
        mu = mf.dip_moment(unit="AU", verbose=0)
    return mf, np.asarray(mu)

out = {"basis_functions": int(mol.nao), "N1...O5_A": round(float(dNO), 3)}
mf0, mu0 = scf()
mo_e = mf0.mo_energy * 27.211386; nocc = mol.nelectron // 2
out.update(HOMO_eV=round(float(mo_e[nocc-1]), 3), LUMO_eV=round(float(mo_e[nocc]), 3),
           gap_eV=round(float(mo_e[nocc]-mo_e[nocc-1]), 3), dipole_D=round(float(np.linalg.norm(mu0))*2.541746, 2),
           E_Ha=float(mf0.e_tot), sec_scf0=round(time.time()-t0, 1))
print("SCF0 done", out, flush=True)

import os
if os.environ.get("SKIP_TDA", "0") != "1":      # slow on few cores; cluster CT states mislead the UV edge anyway
    td = tdscf.TDA(mf0); td.nstates = 8; td.kernel()
    ex = td.e * 27.211386; fosc = td.oscillator_strength()
    out["TDA_states"] = [(round(float(e), 2), round(1239.84/float(e), 1), round(float(f), 4)) for e, f in zip(ex, fosc)]
    bright = [(e, f) for e, f in zip(ex, fosc) if f > 0.01]
    out["first_bright_nm"] = round(1239.84/float(bright[0][0]), 1) if bright else None
    print("TDA done", out["TDA_states"], flush=True)

h = 0.0025
mus = {}
for i in range(3):
    for s in (+1, -1):
        F = np.zeros(3); F[i] = s*h
        _, mus[(i, s)] = scf(F, dm0=mf0.make_rdm1())
        print("field", i, s, "done", round(time.time()-t0), "s", flush=True)
alpha = np.zeros((3, 3)); beta_ijj = np.zeros((3, 3))
for j in range(3):
    alpha[:, j] = -(mus[(j, 1)] - mus[(j, -1)]) / (2*h)       # sign fixed below
    beta_ijj[:, j] = -(mus[(j, 1)] + mus[(j, -1)] - 2*mu0) / h**2
if np.trace(alpha) < 0: alpha, beta_ijj = -alpha, -beta_ijj
alpha = 0.5*(alpha + alpha.T)
au2A3 = 0.148184711; beta_au2esu = 8.6393e-33
# Kleinman: beta_i(vec) = sum_j beta_ijj
bvec = beta_ijj.sum(1)
out["alpha_iso_A3"] = round(float(np.trace(alpha))/3*au2A3, 2)
w = np.linalg.eigvalsh(alpha)*au2A3
out["alpha_principal_A3"] = [round(float(x), 2) for x in w]
out["alpha_aniso_A3"] = round(float(np.sqrt(((w[0]-w[1])**2+(w[1]-w[2])**2+(w[2]-w[0])**2)/2)), 2)
out["beta_tot_au"] = round(float(np.linalg.norm(bvec)), 1)
out["beta_tot_esu"] = float(np.linalg.norm(bvec))*beta_au2esu
urea_au = 43.0   # B3LYP/6-31+G(d)-level static beta of urea, a common screening reference (~ order of magnitude)
out["beta_tot_over_urea_approx"] = round(out["beta_tot_au"]/urea_au, 1)

# --- oriented gas, Pc (glide: x,-y,z): crystal tensor = sum over the two images ---
R = np.diag([1, -1, 1])
alpha_cr = alpha + R @ alpha @ R.T
# beta components surviving in point group m (even number of y indices); build Kleinman-symmetric tensor
B = np.zeros((3, 3, 3))
for i in range(3):
    for j in range(3):
        B[i, j, j] = beta_ijj[i, j]
# Kleinman permutations for i!=j entries (B_jij=B_jji=B_ijj)
for i in range(3):
    for j in range(3):
        if i != j:
            B[j, i, j] = B[j, j, i] = B[i, j, j]
Bc = B + np.einsum("ia,jb,kc,abc->ijk", R, R, R, B)
eff = np.linalg.norm(np.einsum("ijj->i", Bc)) / (2*np.linalg.norm(bvec) + 1e-12)
out["SHG_packing_efficiency_vector_part"] = round(float(eff), 3)
out["crystal_beta_components_au"] = {k: round(float(Bc[idx]), 1) for k, idx in
                                     {"xxx": (0, 0, 0), "xyy": (0, 1, 1), "xzz": (0, 2, 2), "zxx": (2, 0, 0),
                                      "zyy": (2, 1, 1), "zzz": (2, 2, 2), "yxy(cancels? )": (1, 0, 1)}.items()}
# Lorentz-Lorenz principal refractive indices (static, isotropic local field — crude)
V = cell.get_volume()
wa = np.linalg.eigvalsh(alpha_cr)*au2A3 / 1.0          # A^3 per unit cell (2 ion pairs)
x = 4*np.pi*wa/(3*V)
n = np.sqrt((1+2*x)/(1-x))
out["n_principal_LL"] = [round(float(v), 3) for v in n]
out["birefringence_LL_estimate"] = round(float(n.max()-n.min()), 3)
out["total_sec"] = round(time.time()-t0, 1)
out["fragment"] = FRAG
json.dump(out, open(f"prelim_dft_results_{FRAG}.json", "w"), indent=1)
print(json.dumps(out, indent=1))
