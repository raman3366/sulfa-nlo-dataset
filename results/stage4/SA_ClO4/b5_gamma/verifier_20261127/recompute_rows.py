#!/usr/bin/env python3
"""Independent verifier recomputation (27 Nov 2026) of every SA_ClO4 B5 candidate row value from the archive files
(own readers; numpy + stdlib), compared string-by-string with the candidate CSV.

  recompute_rows.py COLLECT_DIR CANDIDATE_CSV OPTIC_JSON_DIR [--json F]

Frequencies: dynG force constants (real), crystal ASR P F P (P = 1 - t t^T), masses from the dynG; mode labels from the
C2 || y operation found in the structure; Z* from tensors.xml (EFFECTIVE_CHARGES_EU, [atom, E, u], no ASR), groups by
nearest-neighbour bonding; eps_ion(w) = (8 pi / Omega) sum_m p_m p_m^T / (w_m^2 - w^2) in Ry units (e^2 = 2), p_m =
sum_s Z*_s(ASR, simple) e_m,s / sqrt(M_s); Delta n = max - min principal index of Re eps_el + eps_ion (full tensors)
on the production optic JSON. Frame x || a, y || b, z = x cross y.
"""
import argparse, csv, hashlib, itertools, json, os, re, xml.etree.ElementTree as ET
import numpy as np
RY_CM1, RY_EV, BOHR = 109737.31570111268, 13.605693122994, 0.529177210903
ap = argparse.ArgumentParser(); ap.add_argument('dir'); ap.add_argument('csv'); ap.add_argument('optic'); ap.add_argument('--json')
a = ap.parse_args(); C = os.path.abspath(a.dir)
L = open(os.path.join(C, 'SA_ClO4_ph.dynG')).read().splitlines()
ntyp, nat, _ = map(int, L[2].split()[:3]); alat = float(L[2].split()[3])
at = np.array([[float(x) for x in L[4 + k].split()] for k in range(3)])
mt, sy = {}, {}
for k in range(ntyp):
    p = L[7 + k].split("'"); mt[int(p[0])] = float(p[2]); sy[int(p[0])] = p[1].strip()
ity = [int(L[7 + ntyp + i].split()[1]) for i in range(nat)]
tau = np.array([[float(x) for x in L[7 + ntyp + i].split()[2:5]] for i in range(nat)])
sp = [sy[t] for t in ity]; m = np.array([mt[t] for t in ity]); n = 3 * nat
i = 7 + ntyp + nat
while 'q = (' not in L[i]: i += 1
i += 1; Phi = np.zeros((n, n))
for _ in range(nat * nat):
    while not L[i].strip(): i += 1
    p_, q_ = map(int, L[i].split()); i += 1
    for r in range(3):
        v = [float(x) for x in L[i].split()]; i += 1
        for c in range(3): Phi[3 * (p_ - 1) + r, 3 * (q_ - 1) + c] = v[2 * c]
t = np.zeros((n, 3))
for s in range(nat):
    for al in range(3): t[3 * s + al, al] = 1 / np.sqrt(nat)
P = np.eye(n) - t @ t.T; mm = np.repeat(m, 3)
W = (P @ Phi @ P) / np.sqrt(np.outer(mm, mm)); w2, e = np.linalg.eigh(0.5 * (W + W.T))
f = np.sign(w2) * np.sqrt(np.abs(w2)) * RY_CM1
R = np.diag([-1., 1., -1.]); A = at.T; Ai = np.linalg.inv(A); t0 = tau[1] - R @ tau[0]; irt = []
for s in range(nat):
    dd = Ai @ (tau - (R @ tau[s] + t0)).T; dd -= np.round(dd); d = np.linalg.norm(A @ dd, axis=0); assert d.min() < 1e-6; irt.append(int(d.argmin()))
G = np.zeros((n, n))
for s in range(nat): G[3 * irt[s]:3 * irt[s] + 3, 3 * s:3 * s + 3] = R
chi = np.einsum('im,ij,jm->m', e, G, e)
dm = [l for l in open(os.path.join(C, 'dynmat.out')).read().split('# mode')[1].splitlines()[1:] if re.match(r'\s+\d+\s', l)]
dm = np.array([[float(x) for x in l.split()] for l in dm])
rt = ET.parse(os.path.join(C, 'tmp/_ph0/SA_ClO4_ph.phsave/tensors.xml')).getroot()
el = {x.tag: x for x in rt.iter()}
eps = np.array(el['DIELECTRIC_CONSTANT'].text.split(), float).reshape(3, 3, order='F')
Z = np.transpose(np.array(el['EFFECTIVE_CHARGES_EU'].text.split(), float).reshape(3, 3, nat, order='F'), (2, 0, 1))
cart = tau * alat * BOHR; lat = at * alat * BOHR
def dist(p_, q_): return min(np.linalg.norm(cart[q_] + np.array(s) @ lat - cart[p_]) for s in itertools.product((-1, 0, 1), repeat=3))
Dm = np.array([[dist(p_, q_) if p_ != q_ else 9e9 for q_ in range(nat)] for p_ in range(nat)])
def nbrs(p_, cut): return [sp[q_] for q_ in range(nat) if Dm[p_, q_] < cut]
role = {}
for s in range(nat):
    if sp[s] in ('Cl', 'S'): role[s] = sp[s]
    elif sp[s] == 'C': role[s] = 'C_ring_mean'
    elif sp[s] == 'O': role[s] = 'O_perchlorate' if 'Cl' in nbrs(s, 1.75) else 'O_sulfonyl'
    elif sp[s] == 'N': role[s] = 'N_sulfonamide' if 'S' in nbrs(s, 1.9) else 'N_ammonium'
for s in range(nat):
    if sp[s] == 'H':
        d = int(Dm[s].argmin()); role[s] = 'H_aromatic' if sp[d] == 'C' else ('H_sulfonamide' if role[d] == 'N_sulfonamide' else 'H_ammonium')
Om = abs(np.linalg.det(at)) * alat ** 3; Za = Z - Z.mean(axis=0)
def eps_ion(E):
    w = E / RY_EV; o = np.zeros((3, 3))
    for k in range(3, n):
        p = np.einsum('sab,sb->a', Za, (e[:, k] / np.sqrt(mm)).reshape(nat, 3)); o += np.outer(p, p) / ((f[k] / RY_CM1) ** 2 - w ** 2)
    return 8 * np.pi / Om * o
def dn(M): v = np.sqrt(np.linalg.eigvalsh(M)); return v.max() - v.min()
opt = json.load(open(os.path.join(a.optic, 'production/optic_hse_analysis.json')))['results'][0]['linear']['at']
mine = {}
mine['Gamma_imaginary_modes_QE_ph'] = 'none' if (dm[:, 1] < -10).sum() == 0 and (f[3:] > 0).all() else 'SOME'
mine['Gamma_freq_lowest_real_optical_max_QE_ph'] = '%.1f/%.1f' % (f[3], f.max())
mine['Gamma_IR_active_modes_QE_ph'] = '%d A + %d B (%d modes)' % ((chi[3:] > 0.5).sum(), (chi[3:] < -0.5).sum(), n - 3)
for g in ('Cl', 'S', 'O_perchlorate', 'O_sulfonyl', 'N_ammonium', 'N_sulfonamide', 'H_ammonium', 'H_sulfonamide', 'H_aromatic', 'C_ring_mean'):
    d = np.array([np.diag(Z[s]) for s in range(nat) if role[s] == g]).mean(axis=0)
    mine['Zstar_QE_ph_%s_xx_yy_zz' % g] = '/'.join('%.5f' % x for x in d)
Ssum = np.diag(Z.sum(axis=0)); mine['Zstar_sum_rule_QE_ph_xx_yy_zz'] = '/'.join('%.6f' % x for x in Ssum)
ei = eps_ion(1239.841984 / 1064); mine['eps_ion_1064nm_QE_ph_xx_yy_zz_xz'] = '/'.join('%.6f' % x for x in (ei[0, 0], ei[1, 1], ei[2, 2], ei[0, 2]))
for lam in ('1064', '532'):
    r = opt[lam]['re_eps']; E = np.array([[r['xx'], r['xy'], r['xz']], [r['xy'], r['yy'], r['yz']], [r['xz'], r['yz'], r['zz']]])
    mine['Delta_n_lattice_term_%snm_QE_ph' % lam] = '%.6f' % (dn(E + eps_ion(1239.841984 / int(lam))) - dn(E))
rows = list(csv.reader(open(a.csv, newline='')))[1:]
cmp = {r[1]: dict(candidate=r[2], verifier=mine.get(r[1]), equal=(r[2] == mine.get(r[1]))) for r in rows}
out = dict(collect=C, candidate_csv=os.path.abspath(a.csv), candidate_md5=hashlib.md5(open(a.csv, 'rb').read()).hexdigest(),
           max_abs_freq_diff_vs_dynmat_out_cm1=float(np.abs(f - dm[:, 1]).max()), Omega_bohr3=Om,
           rows=cmp, all_equal=all(v['equal'] for v in cmp.values()),
           script_md5=hashlib.md5(open(os.path.abspath(__file__), 'rb').read()).hexdigest())
s = json.dumps(out, indent=1); print(s)
if a.json: open(a.json, 'w').write(s + '\n')
