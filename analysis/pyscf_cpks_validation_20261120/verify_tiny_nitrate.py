#!/usr/bin/env python3
"""Independent verifier's tiny check (20 Nov 2026). Not part of the gate and not a paper number.

System: the SA_NO3 nitrate anion nearest to the QM cation (positions from cluster_rc15.json, species from
inputs/scf.in, no typed coordinates), embedded in the QM cation's 20 Loewdin point charges (total charge 0).
CAM-B3LYP/aug-cc-pVDZ, DF, grid level 3, charge -1. Independent of cpks_ff_validate.py except where it is tested:
  alpha_pkg, beta_A0 : pyscf-properties 0.1.0 (origin = centre of nuclear charge, as in the gate)
  own CPKS           : own response operator from mf.gen_response and own Krylov solve, dipole operator about an
                       origin SHIFTED by (3,-2,4) bohr (origin-independence test for a charged ion)
  E3_xc (FD)         : third derivatives of E_xc[rho0 + a rho^x + b rho^y + c rho^z] by finite differences,
                       energies only (eval_xc_eff deriv=0), Richardson t = 0.002/0.004
  E3_xc (script)     : cpks_ff_validate.kxc_term() on the same first-order densities (the code under test)
  FF (energies)      : alpha = -d2E/dF2, beta = -d3E/dF3 from total energies only (no dipoles), field operator
                       about the shifted origin, Richardson h = 0.002/0.004
Run on msi:  nice -n 19 env OMP_NUM_THREADS=1 /data/venvs/pyscfprop_20261120/bin/python -I verify_tiny_nitrate.py \
                 /data/runs/pyscf_cpks_validation_20261120 verify_tiny/verify_tiny_nitrate.json
"""
import itertools, json, os, sys, time
import numpy as np
from ase.io import read
from pyscf import gto, dft, lib, qmmm
from pyscf.prop.polarizability import rhf as polrhf

R, OUT = sys.argv[1], sys.argv[2]
sys.path.insert(0, os.path.join(R, "scripts"))
import cpks_ff_validate as V                                    # only kxc_term() is used (the code under test)

t0 = time.time()
cl = json.load(open(os.path.join(R, "cluster/cluster_rc15.json")))
sym = read(os.path.join(R, "inputs/scf.in"), format="espresso-in").get_chemical_symbols()
an = [f["atoms_0based"] for f in cl["fragments"] if f["kind"] == "anion"]
asym = [[sym[i] for i in g] for g in an]
assert all(s == asym[0] for s in asym) and sorted(asym[0]) == ["N", "O", "O", "O"], asym
Q, M = np.array(cl["mm"]["charges"]), np.array(cl["mm"]["positions_A"])
blocks, i = [], 0
while i < len(Q):                                               # MM list = whole ions in file order (20 or 4 atoms)
    if i + 20 <= len(Q) and abs(Q[i:i + 20].sum() - 1) < 1e-6:
        blocks.append((i, 20)); i += 20
    else:
        assert abs(Q[i:i + 4].sum() + 1) < 1e-6, i
        blocks.append((i, 4)); i += 4
qmP, qmQ = np.array(cl["qm"]["positions_A"]), np.array(cl["qm"]["loewdin_charges_renorm"])
dmin = lambda b: float(np.linalg.norm(M[b[0]:b[0] + 4][:, None] - qmP[None], axis=2).min())
b = min([x for x in blocks if x[1] == 4], key=dmin)
P = M[b[0]:b[0] + 4]
dd = np.linalg.norm(P[:, None] - P[None], axis=2)
assert asym[0][int(np.argmin(dd.sum(1)))] == "N", "species/position mismatch"
NO = sorted(dd[asym[0].index("N")][[k for k, s in enumerate(asym[0]) if s == "O"]])

mol = gto.M(atom=[(s, tuple(p)) for s, p in zip(asym[0], P)], unit="Angstrom", charge=-1, spin=0,
            basis="aug-cc-pvdz", verbose=0, max_memory=1500)
mf = dft.RKS(mol); mf.xc = "camb3lyp"; mf.grids.level = 3
mf = qmmm.mm_charge(mf.density_fit(), qmP, qmQ, unit="Angstrom")
mf.conv_tol, mf.conv_tol_grad, mf.max_cycle, mf.verbose = 1e-12, 1e-8, 200, 0
Z = mol.atom_charges(); Oc = Z @ mol.atom_coords() / Z.sum(); Os = Oc + np.array([3.0, -2.0, 4.0])
with mol.with_common_orig(Os):
    r_s = mol.intor_symmetric("int1e_r", comp=3)
h0 = mf.get_hcore()
mf.get_hcore = lambda *a, **k: h0
mf.kernel(); assert mf.converged
dm0 = mf.make_rdm1(); E0 = float(mf.e_tot)

# --- package (as in the gate)
pol = polrhf.Polarizability(mf); pol.conv_tol, pol.max_cycle_cphf, pol.verbose = 1e-10, 100, 0
a_pkg = pol.polarizability(); b_A0 = pol.hyper_polarizability()

# --- own CPKS about the shifted origin
C, e, occ = mf.mo_coeff, mf.mo_energy, mf.mo_occ; o = occ > 0
Co, Cv = C[:, o], C[:, ~o]; nv, no = Cv.shape[1], Co.shape[1]
vresp = mf.gen_response(hermi=1)
h1 = np.einsum("xpq,pa,qi->xai", r_s, Cv, Co)
eai = e[~o][:, None] - e[o][None, :]
def dmU(U):
    d = np.einsum("xai,pa,qi->xpq", U, Cv, Co) * 2
    return d + d.transpose(0, 2, 1)
def vo(U):
    return np.einsum("xpq,pa,qi->xai", vresp(dmU(U)), Cv, Co)
def aop(x):
    x = np.asarray(x); U = x.reshape(-1, nv, no)
    return (vo(U) / eai).reshape(x.shape)
U = lib.krylov(aop, (-h1 / eai).ravel(), tol=1e-11, max_cycle=200).reshape(3, nv, no)
resid = float(np.abs(eai * U + vo(U) + h1).max())
dm1 = dmU(U)
a_own = -np.einsum("ipq,jqp->ij", r_s, dm1)

# --- E3_xc: finite differences of E_xc (energies only) vs the script's kxc_term
ni, g = mf._numint, mf.grids
ao = ni.eval_ao(mol, g.coords, deriv=1)
rho0 = ni.eval_rho(mol, ao, dm0, xctype="GGA", hermi=1)
r1 = [ni.eval_rho(mol, ao, d, xctype="GGA", hermi=1) for d in dm1]
def Exc(v):
    rho = rho0 + sum(v[k] * r1[k] for k in range(3))
    exc = ni.eval_xc_eff(mf.xc, rho, deriv=0, xctype="GGA")[0]
    return float(np.dot(exc * rho[0], g.weights))

def stencils(f, t):
    cache = {}
    def F(*ks):
        n = np.zeros(3, int)
        for ax, m in ks:
            n[ax] += m
        key = tuple(int(x) for x in n)
        if key not in cache:
            cache[key] = f(n * t)
        return cache[key]
    H = np.zeros((3, 3)); T = np.zeros((3, 3, 3))
    for i in range(3):
        H[i, i] = (F((i, 1)) - 2 * F() + F((i, -1))) / t ** 2
        T[i, i, i] = (F((i, 2)) - 2 * F((i, 1)) + 2 * F((i, -1)) - F((i, -2))) / (2 * t ** 3)
    for i, j in itertools.permutations(range(3), 2):
        if i < j:
            H[i, j] = H[j, i] = (F((i, 1), (j, 1)) - F((i, 1), (j, -1)) - F((i, -1), (j, 1))
                                 + F((i, -1), (j, -1))) / (4 * t ** 2)
        v = ((F((i, 1), (j, 1)) - 2 * F((j, 1)) + F((i, -1), (j, 1)))
             - (F((i, 1), (j, -1)) - 2 * F((j, -1)) + F((i, -1), (j, -1)))) / (2 * t ** 3)
        for p in set(itertools.permutations((i, i, j))):
            T[p] = v
    v = sum(sx * sy * sz * F((0, sx), (1, sy), (2, sz)) for sx in (1, -1) for sy in (1, -1) for sz in (1, -1))
    for p in itertools.permutations(range(3)):
        T[p] = v / (8 * t ** 3)
    return H, T, len(cache)
rich = lambda x1, x2: (4 * x1 - x2) / 3
_, T1, _ = stencils(Exc, 0.002); _, T2, _ = stencils(Exc, 0.004)
E3_fd = rich(T1, T2)
E3_script = V.kxc_term(mf, dm1)

# --- FF from total energies only, field operator about the shifted origin
ecache = {}
def Etot(F):
    key = tuple(np.round(F, 9))
    if key not in ecache:
        mf.get_hcore = lambda *a, **k: h0 + np.einsum("x,xij->ij", F, r_s)
        mf.kernel(dm0=dm0)
        ecache[key] = (float(mf.e_tot), bool(mf.converged))
    return ecache[key][0]
H1, Tt1, _ = stencils(Etot, 0.002); H2, Tt2, _ = stencils(Etot, 0.004)
a_ff, b_ff = -rich(H1, H2), -rich(Tt1, Tt2)
b_A_fd = b_A0 - E3_fd

rel = lambda x, y: float(np.linalg.norm(x - y) / np.linalg.norm(y))
bvec = lambda b: (np.einsum("ijj->i", b) + np.einsum("jij->i", b) + np.einsum("jji->i", b)) / 3
res = {
    "system": "SA_NO3 nitrate nearest the QM cation, in the QM cation's 20 Loewdin charges; CAM-B3LYP/aug-cc-pVDZ DF grid 3",
    "cluster_md5": V.md5(os.path.join(R, "cluster/cluster_rc15.json")), "script_under_test_md5": V.md5(V.__file__),
    "mm_block_index": int(b[0]), "min_dist_to_point_charge_A": round(dmin(b), 4), "N_O_bonds_A": [round(x, 4) for x in NO],
    "nao": int(mol.nao), "grid_points": int(g.weights.size), "e_tot0": E0,
    "n_field_scf": len(ecache), "all_field_scf_converged": all(c for _, c in ecache.values()),
    "own_cpks_residual": resid,
    "alpha_pkg_au": a_pkg.tolist(), "alpha_iso_pkg_au": float(np.trace(a_pkg) / 3),
    "alpha_own_shifted_origin_vs_pkg_maxabs": float(np.abs(a_own - a_pkg).max()),
    "alpha_FF_energy_vs_pkg_maxabs_over_max": float(np.abs(a_ff - a_pkg).max() / np.abs(a_pkg).max()),
    "beta_A0_au": b_A0.tolist(), "beta_FF_energy_au": b_ff.tolist(),
    "E3_xc_fd_au": E3_fd.tolist(), "E3_xc_script_au": E3_script.tolist(),
    "E3_xc_script_vs_fd_frob_rel": rel(E3_script, E3_fd),
    "E3_xc_fd_step_check_t001_002_vs_002_004_frob_rel": None,
    "beta_A_script_vs_FF_frob_rel": rel(b_A0 - E3_script, b_ff),
    "beta_A_fd_vs_FF_frob_rel": rel(b_A_fd, b_ff),
    "beta_A0_vs_FF_frob_rel": rel(b_A0, b_ff),
    "beta_vec_norm_au": {"A_script": float(np.linalg.norm(bvec(b_A0 - E3_script))), "A0": float(np.linalg.norm(bvec(b_A0))),
                         "FF_energy": float(np.linalg.norm(bvec(b_ff)))},
    "max_abs_beta_FF_au": float(np.abs(b_ff).max()),
    "wall_s": None,
}
_, T0a, _ = stencils(Exc, 0.001)
res["E3_xc_fd_step_check_t001_002_vs_002_004_frob_rel"] = rel(rich(T0a, T1), E3_fd)
res["wall_s"] = round(time.time() - t0, 1)
os.makedirs(os.path.dirname(os.path.abspath(OUT)), exist_ok=True)
json.dump(res, open(OUT, "w"), indent=1)
print(json.dumps({k: v for k, v in res.items() if not k.endswith("_au") or k.startswith("beta_vec") or k.startswith("alpha_iso")
                  or k == "max_abs_beta_FF_au"}, indent=1))
