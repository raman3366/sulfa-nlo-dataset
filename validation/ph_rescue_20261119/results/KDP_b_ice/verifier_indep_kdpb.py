"""Independent re-derivation (verifier) of the KDP_b_ice Gamma-phonon numbers from the archived collect folder.
Own parsers for the dynG, dynmat.out, ph_collect.out; own symmetry search, ASR, eigenproblem, lattice term.
usage: python -I indep_kdpb.py COLLECT_DIR OPTIC_JSON_PROD OPTIC_JSON_AR1083 OUT_JSON"""
import json
import re
import sys

import numpy as np

RY_CM = 109737.31570111268          # 1 Ry in cm-1
HA_CM = 219474.6313705
AMU_RY = 911.444243                 # amu in Ry mass units (QE)
AMU_ME = 1822.888486                # amu in electron masses
BOHR_A = 0.529177210903
FL = re.compile(r'-?\d+\.\d+(?:[EeDd][-+]?\d+)?')

D, OPT1, OPT2, OUT = sys.argv[1:5]
L = open(D + '/KDP_b_ice_ph.dynG').read().splitlines()
t = L[2].split()
ntyp, nat, ibrav, alat = int(t[0]), int(t[1]), int(t[2]), float(t[3])
assert ibrav == 0
at = np.array([[float(x) for x in L[4 + k].split()] for k in range(3)])  # rows = lattice vectors (alat)
spname, mry = {}, {}
for k in range(ntyp):
    p = L[7 + k].split("'")
    i = int(p[0])
    spname[i] = p[1].strip()
    mry[i] = float(p[2])
ity, tau = [], []
for k in range(nat):
    p = L[7 + ntyp + k].split()
    ity.append(int(p[1]))
    tau.append([float(x) for x in p[2:5]])
tau = np.array(tau)
spec = [spname[i] for i in ity]
m_amu = np.array([mry[i] / AMU_RY for i in ity])
vol = abs(np.linalg.det(at)) * alat ** 3
# dynamical matrix blocks
i0 = next(k for k, s in enumerate(L) if 'Dynamical  Matrix in cartesian axes' in s)
C = np.zeros((3 * nat, 3 * nat), dtype=complex)
k = i0 + 1
nblk = 0
while nblk < nat * nat:
    p = L[k].split()
    if len(p) == 2 and all(x.isdigit() for x in p):
        a, b = int(p[0]) - 1, int(p[1]) - 1
        for r in range(3):
            v = [float(x) for x in L[k + 1 + r].split()]
            C[3 * a + r, 3 * b:3 * b + 3] = np.array(v[0::2]) + 1j * np.array(v[1::2])
        nblk += 1
        k += 4
    else:
        k += 1
# dielectric tensor and Z*
j = next(k for k, s in enumerate(L) if 'Dielectric Tensor' in s)
eps = np.array([[float(x) for x in L[j + 2 + r].split()] for r in range(3)])
j = next(k for k, s in enumerate(L) if 'Effective Charges E-U' in s)
Z = np.zeros((nat, 3, 3))
k = j + 1
for a in range(nat):
    while 'atom #' not in L[k]:
        k += 1
    assert int(L[k].split('#')[1]) == a + 1
    Z[a] = [[float(x) for x in L[k + 1 + r].split()] for r in range(3)]
    k += 4
out = dict(nat=nat, alat=alat, volume_bohr3=vol, volume_A3=vol * BOHR_A ** 3, eps_inf_diag=np.diag(eps).tolist(),
           eps_inf_offdiag_max=float(np.abs(eps - np.diag(np.diag(eps))).max()), dynG_imag_max=float(np.abs(C.imag).max()),
           dynG_herm_max=float(np.abs(C - C.conj().T).max()))
# Z* from ph_collect.out (print) vs dynG
P = open(D + '/ph_collect.out').read().splitlines()
jz = [k for k, s in enumerate(P) if 'Effective charges (d P / du) in cartesian axis' in s]
jz2 = [k for k, s in enumerate(P) if 'Effective charges (d Force / dE) in cartesian axis without acoustic' in s]
out['phx_zstar_blocks'] = dict(dPdu=len(jz), dFdE=len(jz2))
def read_z_print(k0):
    Zp = np.zeros((nat, 3, 3))
    k = k0 + 1
    for a in range(nat):
        while not P[k].strip().startswith('atom'):
            k += 1
        assert int(P[k].split()[1]) == a + 1
        for r in range(3):
            assert P[k + 1 + r].strip().startswith('E' + 'xyz'[r])
            Zp[a, r] = [float(x) for x in FL.findall(P[k + 1 + r].split('(')[-1])][:3]
        k += 4
    return Zp
if jz2:
    Zp = read_z_print(jz2[-1])
    out['zstar_print_dFdE_vs_dynG_max'] = float(np.abs(Zp - Z).max())
jeps = [k for k, s in enumerate(P) if 'Dielectric constant in cartesian axis' in s]
if jeps:
    ep = np.array([[float(x) for x in FL.findall(P[jeps[-1] + 2 + r])[:3]] for r in range(3)])
    out['eps_print_vs_dynG_max'] = float(np.abs(ep - eps).max())
# sum rule
S = Z.sum(axis=0)
out['zstar_sum'] = S.round(6).tolist()
out['zstar_sum_rel_to_maxZ'] = float(np.abs(S).max() / np.abs(Z).max())
out['maxZ'] = float(np.abs(Z).max())
# --- symmetry operations of the structure (diagonal proper rotations + translation)
cart = tau * alat
latt = at * alat
inv = np.linalg.inv(latt.T)
frac = (inv @ cart.T).T
ops = []
for sg in ([1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]):
    R = np.diag(sg).astype(float)
    Rf = inv @ R @ latt.T     # action on fractional coordinates
    found = None
    for b in range(nat):
        if ity[b] != ity[0]:
            continue
        tr = frac[b] - Rf @ frac[0]
        img, ok, mis = [], True, 0.0
        for a in range(nat):
            x = Rf @ frac[a] + tr
            d = frac - x
            d -= np.round(d)
            dist = np.linalg.norm(d @ latt, axis=1)
            dist[[c for c in range(nat) if ity[c] != ity[a]]] = 1e9
            c = int(dist.argmin())
            if dist[c] > 1e-4:
                ok = False
                break
            img.append(c)
            mis = max(mis, dist[c])
        if ok:
            found = (R, img, mis)
            break
    if found:
        ops.append(found)
out['n_ops'] = len(ops)
out['ops_max_mismatch_bohr'] = max(o[2] for o in ops)
G = []
for R, img, _ in ops:
    M = np.zeros((3 * nat, 3 * nat))
    for a, c in enumerate(img):
        M[3 * c:3 * c + 3, 3 * a:3 * a + 3] = R
    G.append(M)
# Z* equivariance
dev = 0.0
for R, img, _ in ops:
    for a, c in enumerate(img):
        dev = max(dev, np.abs(Z[c] - R @ Z[a] @ R.T).max())
out['zstar_equivariance_maxdev'] = float(dev)
# --- simple ASR on the force constants and on Z*
Cr = 0.5 * (C + C.conj().T).real
Cs = Cr.copy()
for a in range(nat):
    acc = np.zeros((3, 3))
    for b in range(nat):
        acc += Cr[3 * a:3 * a + 3, 3 * b:3 * b + 3]
    Cs[3 * a:3 * a + 3, 3 * a:3 * a + 3] -= acc
Cs = 0.5 * (Cs + Cs.T)
mr = np.repeat(m_amu * AMU_RY, 3)
Dm = Cs / np.sqrt(np.outer(mr, mr))
w2, E = np.linalg.eigh(Dm)
f = np.sign(w2) * np.sqrt(np.abs(w2)) * RY_CM
# raw (no ASR)
Dr = Cr / np.sqrt(np.outer(mr, mr))
w2r = np.linalg.eigvalsh(Dr)
fr = np.sign(w2r) * np.sqrt(np.abs(w2r)) * RY_CM
out['raw_lowest3_cm1'] = fr[:3].round(3).tolist()
# dynmat.out table
T = []
for s in open(D + '/dynmat.out'):
    p = s.split()
    if len(p) == 4 and p[0].isdigit():
        T.append([float(x) for x in p[1:]])
T = np.array(T)
fd, ird = T[:, 0], T[:, 2]
out['n_modes_dynmat'] = len(fd)
out['freq_simpleASR_vs_dynmat_maxdiff'] = float(np.abs(f - fd).max())
out['dynmat_acoustic'] = fd[:3].tolist()
out['dynmat_n_below_minus10'] = int((fd < -10).sum())
out['dynmat_n_below_0_optical'] = int((fd[3:] < 0).sum())
out['dynmat_lowest_optical'] = float(fd[3])
out['dynmat_max'] = float(fd.max())
out['raw_phx_min'] = float(fr.min())
# irreps (mine, from my eigenvectors; acoustic = first 3)
tab = {'A': (1, 1, 1, 1), 'B1': (1, -1, -1, 1), 'B2': (1, -1, 1, -1), 'B3': (1, 1, -1, -1)}  # E, C2x, C2y, C2z
order = []
for R, _, _ in ops:
    sg = tuple(int(x) for x in np.diag(R))
    order.append({(1, 1, 1): 'E', (1, -1, -1): 'C2x', (-1, 1, -1): 'C2y', (-1, -1, 1): 'C2z'}[sg])
idx = [order.index(c) for c in ('E', 'C2x', 'C2y', 'C2z')]
labs, chdev = [], 0.0
for m in range(3 * nat):
    ch = [float(E[:, m] @ G[i] @ E[:, m]) for i in idx]
    lab = '?'
    for n, t in tab.items():
        if max(abs(a - b) for a, b in zip(ch, t)) < 0.15:
            lab = n
            if m >= 3:
                chdev = max(chdev, max(abs(a - b) for a, b in zip(ch, t)))
    labs.append(lab)
out['optical_irrep_counts'] = {n: labs[3:].count(n) for n in tab}
out['optical_unlabelled'] = labs[3:].count('?')
out['char_maxdev_optical'] = chdev
out['acoustic_labels_individual'] = labs[:3]
# acoustic subspace as a whole: characters of the 3-dim projector
Pm = E[:, :3]
out['acoustic_subspace_chars_E_C2x_C2y_C2z'] = [round(float(np.trace(Pm.T @ G[i] @ Pm)), 6) for i in idx]
out['lowest_optical_irrep'] = labs[3]
# mode effective charges (simple ASR on Z*)
Zs = Z - Z.mean(axis=0)
Zf = Zs.transpose(1, 0, 2).reshape(3, 3 * nat)          # [E, (atom, u)]
me = np.repeat(m_amu * AMU_ME, 3)
Zm = Zf @ (E / np.sqrt(me)[:, None])                    # e / sqrt(m_e)
# IR in (D/A)^2/amu: |Z_m|^2 in e^2/amu times 4.8032^2
Zm_amu = Zf @ (E / np.sqrt(np.repeat(m_amu, 3))[:, None])
ir_mine = (Zm_amu ** 2).sum(axis=0) * 4.80320 ** 2
act = ird > 1e-3
out['IR_dynmat_over_mine_median'] = float(np.median(ird[act] / ir_mine[act]))
out['IR_dynmat_over_mine_range'] = [float((ird[act] / ir_mine[act]).min()), float((ird[act] / ir_mine[act]).max())]
optical = np.arange(3, 3 * nat)
out['IR_gt_0.01_optical'] = int((ird[3:] > 0.01).sum())
out['IR_max_A_modes'] = float(max(ird[m] for m in optical if labs[m] == 'A'))
out['IR_active_B_count'] = int(sum(1 for m in optical if labs[m].startswith('B')))
hm = np.repeat(np.array([s == 'H' for s in spec]), 3)
hw = (E[hm, :] ** 2).sum(axis=0)
out['top10_IR'] = [(round(float(fd[m]), 1), labs[m], round(float(ird[m]), 1)) for m in np.argsort(-ird)[:10]]
out['OH_stretch_modes'] = [(round(float(fd[m]), 1), labs[m], round(float(hw[m]), 2)) for m in optical if fd[m] > 2000]
out['bend_1290_1320'] = [(round(float(fd[m]), 1), labs[m], round(float(hw[m]), 2)) for m in optical if 1290 < fd[m] < 1320]
out['lowest_IR_active'] = [(round(float(fd[m]), 1), labs[m], float(ird[m])) for m in optical if labs[m].startswith('B')][0]
# polarisation of B modes along their own axis
bad = 0
ax = {'B1': 2, 'B2': 1, 'B3': 0}
for m in optical:
    if labs[m] in ax and np.abs(Zm_amu[:, m]).max() > 1e-3:
        if int(np.abs(Zm_amu[:, m]).argmax()) != ax[labs[m]] or sorted(np.abs(Zm_amu[:, m]))[1] > 1e-6 * np.abs(Zm_amu[:, m]).max() + 1e-8:
            bad += 1
out['B_modes_not_polarised_on_own_axis'] = bad
# lattice term
omega_vol = vol
wm = f[3:] / HA_CM
Zo = Zm[:, 3:]
def eps_ion(lam_nm):
    w = (1e7 / lam_nm) / HA_CM
    e = (4 * np.pi / omega_vol) * (Zo / (wm ** 2 - w ** 2)) @ Zo.T
    return e
res = {}
fsum = np.zeros((3, 3))
for a in range(nat):
    fsum += Zs[a] @ Zs[a].T / (m_amu[a] * AMU_ME)
for lam in (1064.0, 532.0, 1550.0):
    e = eps_ion(lam)
    w = (1e7 / lam) / HA_CM
    fl = -(4 * np.pi / (omega_vol * w ** 2)) * fsum
    res[str(int(lam))] = dict(diag=np.diag(e).round(6).tolist(), offdiag=float(np.abs(e - np.diag(np.diag(e))).max()),
                              fsum_diag=np.diag(fl).round(6).tolist(),
                              ratio_to_fsum=(np.diag(e) / np.diag(fl)).round(4).tolist())
e0 = (4 * np.pi / omega_vol) * (Zo / wm ** 2) @ Zo.T
res['eps0_ion_diag'] = np.diag(e0).round(4).tolist()
res['eps0_total_diag'] = (np.diag(e0) + np.diag(eps)).round(4).tolist()
hfs = np.zeros((3, 3))
for a in range(nat):
    if spec[a] == 'H':
        hfs += Zs[a] @ Zs[a].T / (m_amu[a] * AMU_ME)
res['H_share_fsum'] = (np.diag(hfs) / np.diag(fsum)).round(4).tolist()
out['lattice'] = res
# n shifts
def nshift(js, lam):
    d = json.load(open(js))
    r = d['results'][0]['linear']['at'][str(int(lam))]['re_eps']
    n = np.sqrt([r['xx'], r['yy'], r['zz']])
    ei = np.diag(eps_ion(lam))
    n2 = np.sqrt(n ** 2 + ei)
    return dict(n_el=n.round(6).tolist(), dn=(n2 - n).round(6).tolist(), n_lat=n2.round(6).tolist(),
                Dn_el=round(float(n.max() - n.min()), 6), Dn_el_axes=('xyz'[int(n.argmax())], 'xyz'[int(n.argmin())]),
                Dn_lat=round(float(n2.max() - n2.min()), 6), Dn_lat_axes=('xyz'[int(n2.argmax())], 'xyz'[int(n2.argmin())]),
                dDn=round(float((n2.max() - n2.min()) - (n.max() - n.min())), 6))
out['nshift'] = {k: {str(int(l)): nshift(js, l) for l in (1064.0, 532.0)} for k, js in (('prod', OPT1), ('ar1083', OPT2))}
# Z* per atom (rows E, columns u) diagonal, mean, principal values, H along O...O
zt = {}
for a in range(nat):
    zt[a + 1] = dict(sp=spec[a], diag=np.diag(Z[a]).round(5).tolist(), mean=round(float(np.trace(Z[a]) / 3), 5),
                     princ=np.sort(np.linalg.eigvalsh(0.5 * (Z[a] + Z[a].T))).round(5).tolist(),
                     off=Z[a].round(5).tolist())
out['zstar_atoms'] = zt
# H-bond geometry and H component along O...O
Hs = [a for a in range(nat) if spec[a] == 'H']
Os = [a for a in range(nat) if spec[a] == 'O']
hb = []
for h in Hs:
    ds = []
    for o in Os:
        d = frac[o] - frac[h]
        d -= np.round(d)
        v = d @ latt
        ds.append((np.linalg.norm(v), o, v))
    ds.sort(key=lambda x: x[0])
    (d1, o1, v1), (d2, o2, v2) = ds[0], ds[1]
    b = (v2 - v1) / np.linalg.norm(v2 - v1)
    hb.append(dict(H=h + 1, donor=o1 + 1, acceptor=o2 + 1, dOH=round(d1 * BOHR_A, 4), dHO=round(d2 * BOHR_A, 4),
                   dOO=round(np.linalg.norm(v2 - v1) * BOHR_A, 4), Z_along=round(float(b @ Z[h] @ b), 5),
                   bond_axis='xyz'[int(np.abs(b).argmax())]))
out['hbonds'] = hb
json.dump(out, open(OUT, 'w'), indent=1)
print(json.dumps({k: v for k, v in out.items() if k not in ('zstar_atoms',)}, indent=1))
