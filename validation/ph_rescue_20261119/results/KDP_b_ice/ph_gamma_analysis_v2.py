#!/usr/bin/env python3
"""Gamma-phonon analysis of a QE 7.5 ph.x + dynmat.x collection folder (numpy; msi: /data/miniforge3/envs/py/bin/python -I).

  ph_gamma_analysis_v2.py DIR PREFIX [--json F] [--modes-csv F] [--n-el NO NE ...] [--optic-json F ...]
                          [--acoustic-tol 10] [--degen-tol 0.06]

v2 (20 Nov 2026, KDP_b_ice rescue) = ph_gamma_analysis.py f02c24e1 (KDP_c_midH) plus, without changing any output
key of v1 (control: v2 on the KDP_c collection reproduces every v1 key of KDP_c_midH_ph_gamma_analysis.json):
  * point group D2 (222) besides D2d: chosen from the structure's own operations (all rotations diagonal with det +1
    -> D2, classes E/C2x/C2y/C2z, irreps A/B1(z)/B2(y)/B3(x)); the mode key is 'irrep_<pg>' (v1: 'irrep_D2d');
  * ph.x's own mode labels ('Mode symmetry, D_2 (222) point group' block of ph_collect.out) read and compared;
  * Born charges per symmetry orbit ('zstar_orbits'): representative tensor, Cartesian diagonal, mean, principal
    values, and the equivariance check Z*(S a) = R Z*(a) R^T over all operations; O role donor/acceptor from the H
    positions; H component along its O...O bond;
  * '--optic-json': electronic indices n_x, n_y, n_z from an optic_analysis.json (results[0].linear.at[lambda].re_eps
    diagonal) at 1064 and 532 nm, shifted by eps_ion at the same wavelength (n_i -> sqrt(n_i^2 + eps_ion_ii));
    Delta n = n_max - n_min (orthorhombic: three indices, no n_o/n_e);
  * static eps0 = eps_inf + eps_ion(0) when no mode is imaginary beyond the acoustic tolerance.

DIR holds PREFIX.dynG (ph.x, with eps_inf and Z*), dynmat.out (dynmat.x, asr='crystal', IR table) and the dynmat.x
filout (eigenvectors; name taken from dynmat.in, else *_ir.out) and ph_collect.out (raw ph.x frequencies).

Reports
  * frequencies (dynmat.x, asr crystal) and raw ph.x frequencies; frequencies recomputed from the dynG with a simple
    ASR as an independent check; imaginary modes beyond acoustic noise;
  * per mode: H weight sum_H |e|^2, mode effective charge Z_m (e/sqrt(amu)), IR intensity (check against dynmat.x),
    irrep from the characters under the structure's own space-group operations (found from the geometry);
  * Born effective charges: per atom tensors (rows E, columns displacement, as ph.x prints them), sum rule, Cartesian
    diagonals, mean, principal values of the symmetric part, H component along its O...O bond;
  * eps_inf (dynG) and the lattice (ionic) term eps_ion(omega) = (4 pi / Omega) sum_m Z_m Z_m^T / (w_m^2 - w^2)
    (Hartree atomic units, optical modes, Z* with the simple ASR of ph.x), at 1064, 532 and 1550 nm, with the
    high-frequency (f-sum) limit -(4 pi / Omega w^2) sum_k Z*_k Z*_k^T / M_k, and the change of n and Delta n for
    given electronic indices (n_i -> sqrt(n_i^2 + eps_ion_ii)).
"""
import argparse
import hashlib
import itertools
import json
import os
import re

import numpy as np

HA_CM1 = 219474.6313705          # 1 Hartree in cm-1
AMU_RY = 911.444243              # QE amu_ry (dynG masses are in Ry mass units = 2 m_e)
BOHR_A = 0.529177210903
NUM = re.compile(r"-?\d+\.\d+(?:[EeDd][-+]?\d+)?")


def read_dyng(fn):
    L = open(fn).read().splitlines()
    t = L[2].split()
    ntyp, nat, ibrav = int(t[0]), int(t[1]), int(t[2])
    alat = float(t[3])
    i = 3
    at = None
    if ibrav == 0:
        at = np.array([[float(x) for x in L[i + 1 + k].split()] for k in range(3)])
        i += 4
    spec, mass = {}, {}
    for _ in range(ntyp):
        m = re.match(r"\s*(\d+)\s+'(\S+)\s*'\s+(\S+)", L[i])
        spec[int(m.group(1))] = m.group(2)
        mass[int(m.group(1))] = float(m.group(3))
        i += 1
    ityp, tau = [], []
    for _ in range(nat):
        p = L[i].split()
        ityp.append(int(p[1]))
        tau.append([float(x) for x in p[2:5]])
        i += 1
    while 'Dynamical  Matrix in cartesian axes' not in L[i]:
        i += 1
    while 'q = (' not in L[i]:
        i += 1
    i += 1
    phi = np.zeros((3 * nat, 3 * nat), complex)
    for _ in range(nat * nat):
        while not L[i].strip():
            i += 1
        na, nb = map(int, L[i].split())
        i += 1
        for r in range(3):
            tok = NUM.findall(L[i])
            i += 1
            for c in range(3):
                phi[3 * (na - 1) + r, 3 * (nb - 1) + c] = float(tok[2 * c]) + 1j * float(tok[2 * c + 1])
    txt = '\n'.join(L)
    m = re.search(r'Dielectric Tensor:\s*\n((?:\s*\S+\s+\S+\s+\S+\s*\n){3})', txt)
    eps = np.array([[float(x) for x in l.split()] for l in m.group(1).strip().splitlines()])
    blocks = re.findall(r'atom #\s*\d+\s*\n((?:\s*-?\d+\.\d+\s+-?\d+\.\d+\s+-?\d+\.\d+\s*\n){3})', txt)
    zeu = np.array([[[float(x) for x in l.split()] for l in b.strip().splitlines()] for b in blocks[:nat]])
    return dict(nat=nat, alat=alat, at=at, spec=spec, mass=mass, ityp=ityp, tau=np.array(tau), phi=phi, eps=eps,
                zeu=zeu)


def read_eigvecs(fn, nat):
    """dynmat.x filout: per mode 'freq ( n) = ... [cm-1]' then nat lines '( re im re im re im )'."""
    L = open(fn).read().splitlines()
    freqs, vecs = [], []
    i = 0
    while i < len(L):
        m = re.search(r'freq \(\s*(\d+)\)\s*=\s*(\S+)\s*\[THz\]\s*=\s*(\S+)\s*\[cm-1\]', L[i])
        if m:
            freqs.append(float(m.group(3)))
            v = []
            for k in range(nat):
                tok = [float(x) for x in NUM.findall(L[i + 1 + k])]
                v += [tok[0] + 1j * tok[1], tok[2] + 1j * tok[3], tok[4] + 1j * tok[5]]
            vecs.append(v)
            i += nat + 1
        else:
            i += 1
    return np.array(freqs), np.array(vecs).T          # columns = modes


def read_ir_table(fn):
    rows, on = [], False
    for l in open(fn):
        if l.startswith('# mode'):
            on = True
            continue
        if on:
            p = l.split()
            if len(p) >= 4 and p[0].isdigit():
                rows.append([float(x) for x in p[1:4]])
            elif rows:
                break
    return np.array(rows)


def raw_phx_freqs(fn):
    txt = open(fn).read()
    return [float(x) for x in re.findall(r'freq \(\s*\d+\) =\s*\S+ \[THz\] =\s*(\S+) \[cm-1\]', txt)]


def phx_mode_labels(fn):
    """ph.x 'Mode symmetry, <pg> point group:' block after the diagonalisation: [(first, last, freq, label)]."""
    txt = open(fn).read()
    parts = txt.split('Mode symmetry,')
    if len(parts) < 2:
        return None, []
    last = parts[-1]
    pg = last.split('point group')[0].strip()
    rows = re.findall(r'freq \(\s*(\d+)-\s*(\d+)\)\s*=\s*(-?\d+\.\d+)\s*\[cm-1\]\s*-->\s*(\S+)', last)
    return pg, [(int(a), int(b), float(f), lab) for a, b, f, lab in rows]


def find_symops(at, tau, ityp, tol=2e-4):
    """Space-group operations whose rotation is a signed permutation of the Cartesian axes (tetragonal cell)."""
    A = at.T
    Ainv = np.linalg.inv(A)
    frac = (Ainv @ tau.T).T
    ops = []
    for perm in itertools.permutations(range(3)):
        for sg in itertools.product((1, -1), repeat=3):
            R = np.zeros((3, 3))
            for k in range(3):
                R[k, perm[k]] = sg[k]
            N = Ainv @ R @ A
            if np.abs(N - np.round(N)).max() > 1e-5:
                continue
            for b in range(len(tau)):
                if ityp[b] != ityp[0]:
                    continue
                t = frac[b] - N @ frac[0]
                irt, ok, dmax = [], True, 0.0
                for a in range(len(tau)):
                    d = frac - (N @ frac[a] + t)
                    d -= np.round(d)
                    dist = np.linalg.norm(d @ A.T, axis=1)
                    j = int(np.argmin(dist))
                    if dist[j] > tol or ityp[j] != ityp[a]:
                        ok = False
                        break
                    irt.append(j)
                    dmax = max(dmax, dist[j])
                if ok:
                    ops.append((R, np.array(irt), dmax))
                    break
    return ops


def op_matrix(R, irt, nat):
    G = np.zeros((3 * nat, 3 * nat))
    for a in range(nat):
        G[3 * irt[a]:3 * irt[a] + 3, 3 * a:3 * a + 3] = R
    return G


def d2d_class(R):
    det, tr = round(np.linalg.det(R)), round(np.trace(R))
    if det == 1 and tr == 3:
        return 'E'
    if det == 1 and tr == -1:
        return 'C2z' if R[2, 2] > 0 else "C2'"
    if det == -1 and tr == -1:
        return 'S4'
    if det == -1 and tr == 1:
        return 'sd'
    return '?'


def d2_class(R):
    if round(np.trace(R)) == 3:
        return 'E'
    return {0: 'C2x', 1: 'C2y', 2: 'C2z'}[int(np.argmax(np.diag(R)))]


D2D = {'A1': dict(E=1, S4=1, C2z=1, **{"C2'": 1}, sd=1), 'A2': dict(E=1, S4=1, C2z=1, **{"C2'": -1}, sd=-1),
       'B1': dict(E=1, S4=-1, C2z=1, **{"C2'": 1}, sd=-1), 'B2': dict(E=1, S4=-1, C2z=1, **{"C2'": -1}, sd=1),
       'E': dict(E=2, S4=0, C2z=-2, **{"C2'": 0}, sd=0)}
# D2 (222): B1 ~ z, B2 ~ y, B3 ~ x (Mulliken; ph.x labels B_1, B_2, B_3 with the same convention)
D2 = {'A': dict(E=1, C2z=1, C2y=1, C2x=1), 'B1': dict(E=1, C2z=1, C2y=-1, C2x=-1),
      'B2': dict(E=1, C2z=-1, C2y=1, C2x=-1), 'B3': dict(E=1, C2z=-1, C2y=-1, C2x=1)}


def md5(fn):
    return hashlib.md5(open(fn, 'rb').read()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('dir')
    ap.add_argument('prefix')
    ap.add_argument('--json')
    ap.add_argument('--modes-csv')
    ap.add_argument('--n-el', nargs=2, action='append', type=float, metavar=('N_O', 'N_E'),
                    help='electronic n_o n_e at 1064 nm (tetragonal), repeatable')
    ap.add_argument('--optic-json', action='append',
                    help='optic_analysis.json with results[0].linear.at[1064|532].re_eps (n_x n_y n_z), repeatable')
    ap.add_argument('--acoustic-tol', type=float, default=10.0)
    ap.add_argument('--degen-tol', type=float, default=0.06, help='cm-1; modes closer than this form one set')
    a = ap.parse_args()
    D = os.path.abspath(a.dir)
    dy = read_dyng(os.path.join(D, a.prefix + '.dynG'))
    nat = dy['nat']
    n3 = 3 * nat
    spec = [dy['spec'][t] for t in dy['ityp']]
    m_ry = np.array([dy['mass'][t] for t in dy['ityp']])
    m_amu = m_ry / AMU_RY
    m_au = 2.0 * m_ry                              # electron masses
    at_b = dy['at'] * dy['alat']                   # bohr, rows = lattice vectors
    omega = abs(np.linalg.det(at_b))
    out = dict(dir=D, nat=nat, species=spec, alat_bohr=dy['alat'], volume_bohr3=omega,
               volume_A3=omega * BOHR_A ** 3, masses_amu={s: float(m_amu[spec.index(s)]) for s in set(spec)})
    # geometry: O...H...O
    tau_b = dy['tau'] * dy['alat']
    shifts = np.array(list(itertools.product((-1, 0, 1), repeat=3))) @ at_b
    hb = []
    for h in [i for i, s in enumerate(spec) if s == 'H']:
        ds = []
        for o in [i for i, s in enumerate(spec) if s == 'O']:
            v = tau_b[o] + shifts - tau_b[h]
            k = int(np.argmin(np.linalg.norm(v, axis=1)))
            ds.append((np.linalg.norm(v[k]), o, v[k]))
        ds.sort(key=lambda x: x[0])
        b = ds[1][2] - ds[0][2]
        hb.append(dict(H=h + 1, O1=ds[0][1] + 1, O2=ds[1][1] + 1, d_OH1_A=ds[0][0] * BOHR_A,
                       d_OH2_A=ds[1][0] * BOHR_A, d_OO_A=float(np.linalg.norm(b)) * BOHR_A,
                       bond_unit=(b / np.linalg.norm(b)).tolist()))
    out['hbonds'] = hb
    # Born effective charges (rows E, columns u)
    Z = dy['zeu']
    zsum = Z.sum(axis=0)
    Za = Z - zsum / nat                             # simple ASR (as ph.x 'with asr applied')
    zinfo = {}
    for s in ['K', 'P', 'O', 'H']:
        idx = [i for i, x in enumerate(spec) if x == s]
        z0 = Z[idx[0]]
        w = np.linalg.eigvalsh(0.5 * (z0 + z0.T))
        d = dict(atom=idx[0] + 1, n_atoms=len(idx), tensor=np.round(z0, 5).tolist(),
                 diag_xx_yy_zz=np.round(np.diag(z0), 5).tolist(), mean=round(float(np.trace(z0) / 3), 5),
                 principal_sym=np.round(w, 5).tolist(),
                 spread_over_atoms_of_mean=float(np.ptp([np.trace(Z[i]) / 3 for i in idx])))
        if s == 'H':
            d['Z_along_OO_bond'] = [round(float(np.array(h['bond_unit']) @ Z[h['H'] - 1] @ np.array(h['bond_unit'])), 5)
                                    for h in hb]
        zinfo[s] = d
    out['zstar'] = zinfo
    out['zstar_sum_rule'] = dict(sum_tensor=np.round(zsum, 6).tolist(), max_abs=float(np.abs(zsum).max()),
                                 rel_to_max_Z=float(np.abs(zsum).max() / np.abs(Z).max()))
    out['eps_inf'] = np.round(dy['eps'], 9).tolist()
    # frequencies and modes (dynmat.x, asr crystal)
    filout = None
    din = os.path.join(D, 'dynmat.in')
    if os.path.isfile(din):
        m = re.search(r"filout\s*=\s*'([^']+)'", open(din).read())
        filout = m.group(1) if m else None
    f_ev, U = read_eigvecs(os.path.join(D, filout), nat)
    ir = read_ir_table(os.path.join(D, 'dynmat.out'))
    f = ir[:, 0]
    # dynmat.x filout holds displacement patterns normalised to 1 (u = e / sqrt(M), renormalised);
    # mass-weighted eigenvectors: e = u sqrt(M), normalised
    out['filout_as_eigvec_orthonormality_maxdev'] = float(np.abs(U.conj().T @ U - np.eye(n3)).max())
    E = U * np.repeat(np.sqrt(m_ry), 3)[:, None]
    E = E / np.linalg.norm(E, axis=0)[None, :]
    ortho = float(np.abs(E.conj().T @ E - np.eye(n3)).max())
    out['eigvec_orthonormality_maxdev'] = ortho
    out['freq_filout_vs_irtable_maxdiff'] = float(np.abs(f_ev - f).max())
    # independent check: simple ASR on the dynG force constants, mass-scaled diagonalisation
    phi = 0.5 * (dy['phi'] + dy['phi'].conj().T)
    P = phi.reshape(nat, 3, nat, 3).copy()
    for k in range(nat):
        P[k, :, k, :] -= P[k, :, :, :].sum(axis=1)
    phs = P.reshape(n3, n3)
    phs = 0.5 * (phs + phs.conj().T)
    mm = np.repeat(m_ry, 3)
    w2, E_simple = np.linalg.eigh(phs / np.sqrt(np.outer(mm, mm)))   # Ry^2 units (Ry mass, Ry/bohr^2)
    RY_CM1 = HA_CM1 / 2.0
    f_simple = np.sign(w2) * np.sqrt(np.abs(w2)) * RY_CM1
    out['freq_simpleASR_vs_dynmat_maxdiff_cm1'] = float(np.abs(np.sort(f_simple) - np.sort(f)).max())
    praw = os.path.join(D, 'ph_collect.out')
    out['freq_phx_raw_cm1'] = raw_phx_freqs(praw)[:n3] if os.path.isfile(praw) else None
    # symmetry
    ops = find_symops(dy['at'], dy['tau'], dy['ityp'])
    out['symops_found'] = len(ops)
    out['symops_max_mismatch_bohr'] = float(max(o[2] for o in ops)) * dy['alat'] if ops else None
    is_d2 = bool(ops) and len(ops) == 4 and all(
        round(np.linalg.det(R)) == 1 and np.allclose(R, np.diag(np.diag(R))) for R, _, _ in ops)
    pg = 'D2' if is_d2 else 'D2d'
    table = D2 if is_d2 else D2D
    classify = d2_class if is_d2 else d2d_class
    cls = [classify(R) for R, _, _ in ops]
    out['symop_classes'] = {c: cls.count(c) for c in set(cls)}
    if is_d2:
        out['point_group'] = 'D2 (222)'
    G = [op_matrix(R, irt, nat) for R, irt, _ in ops]
    # group degenerate modes (|df| < degen_tol cm-1)
    groups, g = [], [0]
    for i in range(1, n3):
        if abs(f[i] - f[g[-1]]) < a.degen_tol:
            g.append(i)
        else:
            groups.append(g)
            g = [i]
    groups.append(g)
    # mode effective charges, IR, H weight
    sq = np.repeat(np.sqrt(m_amu), 3)
    Zf = Za.transpose(1, 0, 2).reshape(3, n3)      # [E, (atom,u)]
    Zm = Zf @ (E / sq[:, None])                    # e / sqrt(amu), columns = modes
    ir_mine = (np.abs(Zm) ** 2).sum(axis=0)
    act = ir[:, 2] > 1e-3
    ratio = ir[act, 2] / ir_mine[act]
    out['IR_check_dynmat_over_mine'] = dict(median=float(np.median(ratio)), min=float(ratio.min()),
                                            max=float(ratio.max()), expected=4.80320 ** 2)
    hmask = np.repeat(np.array([s == 'H' for s in spec]), 3)
    hw = (np.abs(E[hmask, :]) ** 2).sum(axis=0)
    key = 'irrep_' + pg
    modes = []
    maxdev_char = 0.0
    for g in groups:
        chars = {}
        if G:
            for c, Gm in zip(cls, G):
                chars.setdefault(c, []).append(float(np.real(np.trace(E[:, g].conj().T @ Gm @ E[:, g]))))
            chars = {c: float(np.mean(v)) for c, v in chars.items()}
        lab = '?'
        if G and set(chars) == set(next(iter(table.values()))):
            for name, ch in table.items():
                if all(abs(chars[c] - ch[c]) < 0.15 for c in ch):
                    lab = name
                    if is_d2:
                        maxdev_char = max(maxdev_char, max(abs(chars[c] - ch[c]) for c in ch))
        for i in g:
            pol = np.abs(Zm[:, i])
            modes.append(dict(mode=i + 1, freq_cm1=round(float(f[i]), 2), **{key: lab}, degeneracy=len(g),
                              IR_dynmat=float(ir[i, 2]), H_weight=round(float(hw[i]), 4),
                              Zm_abs_xyz=np.round(pol, 4).tolist()))
    if is_d2:
        out['character_maxdev_from_table'] = maxdev_char
        if os.path.isfile(praw):
            ppg, rows = phx_mode_labels(praw)
            lab_phx = {}
            for i0, i1, fr, lb in rows:
                for k in range(i0, i1 + 1):
                    lab_phx[k] = lb.replace('_', '')
            for mo in modes:
                mo['irrep_phx'] = lab_phx.get(mo['mode'])
            out['phx_point_group'] = ppg
            out['phx_labels_agree'] = sum(1 for mo in modes if mo['irrep_phx'] == mo[key])
            out['phx_labels_disagree_modes'] = [mo['mode'] for mo in modes if mo['irrep_phx'] != mo[key]]
    out['modes'] = modes
    ac = [m for m in modes if abs(m['freq_cm1']) < a.acoustic_tol]
    imag = [m for m in modes if m['freq_cm1'] < -a.acoustic_tol]
    opt = [m for m in modes if abs(m['freq_cm1']) >= a.acoustic_tol]
    out['n_acoustic_abs_below_tol'] = len(ac)
    out['imaginary_beyond_acoustic'] = [dict(mode=m['mode'], freq_cm1=m['freq_cm1'], irrep=m[key],
                                             H_weight=m['H_weight'], IR=m['IR_dynmat']) for m in imag]
    if is_d2:
        out['acoustic_irreps'] = [m[key] for m in ac]
    real_opt = [m for m in opt if m['freq_cm1'] > 0]
    out['lowest_real_optical_cm1'] = min(m['freq_cm1'] for m in real_opt)
    out['max_freq_cm1'] = float(f.max())
    irs = sorted(opt, key=lambda m: -m['IR_dynmat'])
    out['IR_active_count_gt_0.01'] = sum(1 for m in opt if m['IR_dynmat'] > 0.01)
    out['IR_strongest'] = [dict(mode=m['mode'], freq_cm1=m['freq_cm1'], irrep=m[key], IR=m['IR_dynmat'])
                           for m in irs[:12]]
    out['irrep_counts_optical'] = {}
    for m in opt:
        out['irrep_counts_optical'][m[key]] = out['irrep_counts_optical'].get(m[key], 0) + 1
    if is_d2:
        out['IR_max_in_A_modes'] = max([m['IR_dynmat'] for m in opt if m[key] == 'A'] or [0.0])
    # Born charges per symmetry orbit (v2)
    if ops:
        seen, orbits = set(), []
        for i in range(nat):
            if i in seen:
                continue
            orb = sorted(set(int(irt[i]) for _, irt, _ in ops))
            seen.update(orb)
            orbits.append(orb)
        eqv = 0.0
        for R, irt, _ in ops:
            for i in range(nat):
                eqv = max(eqv, float(np.abs(Z[irt[i]] - R @ Z[i] @ R.T).max()))
        donors = {h['O1'] for h in hb if h['d_OH1_A'] < 1.25 and h['d_OH2_A'] > 1.25}
        acceptors = {h['O2'] for h in hb if h['d_OH1_A'] < 1.25 and h['d_OH2_A'] > 1.25}
        zo = []
        for orb in orbits:
            i = orb[0]
            z0 = Z[i]
            w = np.linalg.eigvalsh(0.5 * (z0 + z0.T))
            d = dict(species=spec[i], atoms=[k + 1 for k in orb], tensor=np.round(z0, 5).tolist(),
                     diag_xx_yy_zz=np.round(np.diag(z0), 5).tolist(), mean=round(float(np.trace(z0) / 3), 5),
                     principal_sym=np.round(w, 5).tolist(),
                     diag_spread_over_orbit=float(max(np.abs(np.diag(Z[k]) - np.diag(z0)).max() for k in orb)))
            if spec[i] == 'O':
                d['role'] = 'donor (O-H)' if (i + 1) in donors else ('acceptor (O...H)' if (i + 1) in acceptors else 'none')
            if spec[i] == 'H':
                hh = [h for h in hb if h['H'] == i + 1][0]
                u_ = np.array(hh['bond_unit'])
                d['Z_along_OO_bond'] = round(float(u_ @ z0 @ u_), 5)
                d['d_OH_A'] = round(hh['d_OH1_A'], 4)
                d['d_H_O_A'] = round(hh['d_OH2_A'], 4)
                d['d_OO_A'] = round(hh['d_OO_A'], 4)
                d['donor_O'], d['acceptor_O'] = hh['O1'], hh['O2']
            zo.append(d)
        out['zstar_orbits'] = zo
        out['zstar_equivariance_maxdev'] = eqv
    # lattice term (Hartree atomic units)
    Zm_au = Zf @ (E / np.repeat(np.sqrt(m_au), 3)[:, None])
    w_au = f / HA_CM1
    w2m = np.sign(f) * w_au ** 2
    optidx = np.array([abs(x) >= a.acoustic_tol for x in f])
    fsum = np.zeros((3, 3))
    for k in range(nat):
        fsum += Za[k] @ Za[k].T / m_au[k]
    # same lattice term from the simple-ASR eigenvectors of the dynG (independent of the dynmat.x files)
    f_s = np.sign(w2) * np.sqrt(np.abs(w2)) * RY_CM1
    Zs_au = Zf @ (E_simple / np.repeat(np.sqrt(m_au), 3)[:, None])
    lat = {}
    for lam in (1064.0, 532.0, 1550.0):
        wl = 1e7 / lam / HA_CM1
        S2 = np.zeros((3, 3))
        for i in range(n3):
            if abs(f_s[i]) >= a.acoustic_tol:
                S2 += np.real(np.outer(Zs_au[:, i], Zs_au[:, i].conj())) / (np.sign(f_s[i]) * (f_s[i] / HA_CM1) ** 2 - wl ** 2)
        lat['simpleASR_eigvecs_eps_ion_diag_%g' % lam] = np.round(np.diag(4 * np.pi / omega * S2), 6).tolist()
    e_ion_full = {}
    for lam in (1064.0, 532.0, 1550.0):
        wl = 1e7 / lam / HA_CM1
        S = np.zeros((3, 3))
        S_imag = np.zeros((3, 3))
        for i in np.where(optidx)[0]:
            term = np.real(np.outer(Zm_au[:, i], Zm_au[:, i].conj())) / (w2m[i] - wl ** 2)
            S += term
            if f[i] < 0:
                S_imag += term
        e_ion = 4 * np.pi / omega * S
        e_ion_full[lam] = e_ion
        e_fsum = -4 * np.pi / (omega * wl ** 2) * fsum
        e_imag = 4 * np.pi / omega * S_imag
        d = dict(omega_cm1=1e7 / lam, eps_ion_diag=np.round(np.diag(e_ion), 6).tolist(),
                 eps_ion_offdiag_max=float(np.abs(e_ion - np.diag(np.diag(e_ion))).max()),
                 eps_ion_fsum_limit_diag=np.round(np.diag(e_fsum), 6).tolist(),
                 eps_ion_from_imaginary_modes_diag=np.round(np.diag(e_imag), 6).tolist())
        if lam == 1064.0 and a.n_el:
            d['n_shift'] = []
            for no, ne in a.n_el:
                dno = np.sqrt(no ** 2 + e_ion[0, 0]) - no
                dno_y = np.sqrt(no ** 2 + e_ion[1, 1]) - no
                dne = np.sqrt(ne ** 2 + e_ion[2, 2]) - ne
                d['n_shift'].append(dict(n_o=no, n_e=ne, dn_o=round(float(dno), 6), dn_o_y=round(float(dno_y), 6),
                                         dn_e=round(float(dne), 6), dDelta_n=round(float(dno - dne), 6),
                                         Delta_n_el=round(no - ne, 6), Delta_n_with_lattice=round(float(no + dno - ne - dne), 6)))
        lat['%g' % lam] = d
    # v2: three electronic indices from optic_analysis.json files (orthorhombic), at 1064 and 532 nm
    if a.optic_json:
        lat['n_shift_xyz'] = []
        for fn in a.optic_json:
            res = json.load(open(fn))['results'][0]
            for lam in (1064.0, 532.0):
                L_ = res['linear']['at']['%g' % lam]
                re_eps = L_['re_eps']
                off = max(abs(re_eps[k]) for k in ('yz', 'xz', 'xy'))
                n_el = np.sqrt(np.array([re_eps['xx'], re_eps['yy'], re_eps['zz']]))
                e_ion = np.diag(e_ion_full[lam])
                n_new = np.sqrt(n_el ** 2 + e_ion)
                ax = 'xyz'
                lat['n_shift_xyz'].append(dict(
                    optic_json=fn, optic_json_md5=md5(fn), wavelength_nm=lam, E_eV=L_['E_eV'],
                    re_eps_offdiag_max=off, n_el_xyz=np.round(n_el, 6).tolist(),
                    eps_ion_xyz=np.round(e_ion, 6).tolist(), dn_xyz=np.round(n_new - n_el, 6).tolist(),
                    n_with_lattice_xyz=np.round(n_new, 6).tolist(),
                    Delta_n_el=round(float(n_el.max() - n_el.min()), 6),
                    Delta_n_el_axes='n_%s - n_%s' % (ax[int(np.argmax(n_el))], ax[int(np.argmin(n_el))]),
                    Delta_n_el_json=L_.get('delta_n'),
                    Delta_n_with_lattice=round(float(n_new.max() - n_new.min()), 6),
                    Delta_n_with_lattice_axes='n_%s - n_%s' % (ax[int(np.argmax(n_new))], ax[int(np.argmin(n_new))]),
                    dDelta_n=round(float((n_new.max() - n_new.min()) - (n_el.max() - n_el.min())), 6)))
    # share of H in the f-sum
    fsH = np.zeros((3, 3))
    for k in range(nat):
        if spec[k] == 'H':
            fsH += Za[k] @ Za[k].T / m_au[k]
    lat['fsum_H_share_diag'] = np.round(np.diag(fsH) / np.diag(fsum), 4).tolist()
    # static term from the real optical modes only (informative: undefined with unstable modes)
    S0 = np.zeros((3, 3))
    for i in np.where(optidx)[0]:
        if f[i] > 0:
            S0 += np.real(np.outer(Zm_au[:, i], Zm_au[:, i].conj())) / w2m[i]
    lat['eps0_ion_real_modes_only_diag_INFORMATIVE'] = np.round(np.diag(4 * np.pi / omega * S0), 5).tolist()
    if not imag:
        e0 = 4 * np.pi / omega * S0
        lat['eps0_ion_diag'] = np.round(np.diag(e0), 5).tolist()
        lat['eps0_ion_offdiag_max'] = float(np.abs(e0 - np.diag(np.diag(e0))).max())
        lat['eps0_total_diag'] = np.round(np.diag(dy['eps']) + np.diag(e0), 5).tolist()
        # largest contributors to the static term (per mode, diagonal)
        contrib = []
        for i in np.where(optidx)[0]:
            c = 4 * np.pi / omega * np.abs(Zm_au[:, i]) ** 2 / w2m[i]
            contrib.append((float(c.sum()), int(i)))
        contrib.sort(reverse=True)
        lat['eps0_ion_top_modes'] = [dict(mode=i + 1, freq_cm1=round(float(f[i]), 2), irrep=modes[i][key],
                                          eps0_ion_diag=np.round(4 * np.pi / omega * np.abs(Zm_au[:, i]) ** 2 / w2m[i], 4).tolist())
                                     for _, i in contrib[:6]]
    out['lattice_term'] = lat
    s = json.dumps(out, indent=1)
    print(s)
    if a.json:
        open(a.json, 'w').write(s + '\n')
    if a.modes_csv:
        with open(a.modes_csv, 'w') as fh:
            extra = ',irrep_phx' if is_d2 else ''
            fh.write('mode,freq_cm1,%s,degeneracy,IR_D2_A2_per_amu,H_weight,|Zm_x|,|Zm_y|,|Zm_z|%s\n' % (key, extra))
            for m in modes:
                fh.write('%d,%.2f,%s,%d,%.4f,%.4f,%.4f,%.4f,%.4f' % (
                    m['mode'], m['freq_cm1'], m[key], m['degeneracy'], m['IR_dynmat'], m['H_weight'],
                    *m['Zm_abs_xyz']))
                fh.write((',%s\n' % m.get('irrep_phx')) if is_d2 else '\n')


if __name__ == '__main__':
    main()
