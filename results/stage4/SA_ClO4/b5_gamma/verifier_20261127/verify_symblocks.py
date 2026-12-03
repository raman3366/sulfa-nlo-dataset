#!/usr/bin/env python3
"""Independent verifier check (27 Nov 2026) of a QE 7.5 Gamma-phonon collection: raw-rebuild integrity split by the
symmetry of the displacement patterns (numpy + stdlib; own readers, not verify_collect.py).

  verify_symblocks.py COLLECT_DIR PREFIX [--json F]

Reads tmp/_ph0/PREFIX.phsave/{patterns.1.xml, dynmat.1.k.xml (k = 0..nirr)} and PREFIX.dynG (cell, positions, masses,
force constants). T = sum_k D_k is the raw matrix in the pattern basis (Fortran column-major partials), phi = U T U^H.
- Point operations: the diagonal sign matrices R (x||a, y||b frame) that map the structure onto itself with some
  translation. Each pattern's character under each R labels its irrep; when every |character| = 1 the patterns are
  symmetry-adapted (ph.x with symmetry), otherwise (nosym runs) the block split is not applicable.
- 'allowed' = pattern pairs with the same label (the only couplings a symmetric matrix can have); 'forbidden' = the rest,
  which ph.x's symmetrisation with the small group of q sets to zero.
- Hermiticity max |phi - phi^H| (Cartesian) and the row-ASR residual |T U^H t| (t = rigid translations / sqrt(nat)), as in
  verify_collect.py 9f0b757a, for the full raw matrix and for its allowed blocks only; split into irrep 0 (dynmat0) and
  the linear-response partials (k >= 1).
- Frequency effect of the real asymmetry: Re phi from its upper triangle only / lower triangle only / Hermitian average,
  each symmetrised with the operations found (only when the patterns are symmetry-adapted, i.e. ph.x used symmetry), with the simple ASR and with the crystal ASR projection P F P
  (P = 1 - t t^T, which is dynmat.x asr='crystal' for the force constants).
Units: Ry/bohr^2, cm-1.
"""
import argparse
import hashlib
import itertools
import json
import os
import xml.etree.ElementTree as ET

import numpy as np

RY_CM1 = 109737.31570111268


def md5(fn):
    return hashlib.md5(open(fn, 'rb').read()).hexdigest()


def nums(el):
    return np.array(el.text.split(), dtype=float)


def read_dyng(fn):
    L = open(fn).read().splitlines()
    ntyp, nat, ibrav = map(int, L[2].split()[:3])
    assert ibrav == 0
    alat = float(L[2].split()[3])
    at = np.array([[float(x) for x in L[4 + k].split()] for k in range(3)])
    i = 7
    mass = {}
    for k in range(ntyp):
        p = L[i + k].split("'")
        mass[int(p[0])] = float(p[2])
    i += ntyp
    ity, tau = [], []
    for a in range(nat):
        p = L[i + a].split()
        ity.append(int(p[1]))
        tau.append([float(x) for x in p[2:5]])
    i += nat
    while 'q = (' not in L[i]:
        i += 1
    i += 1
    n = 3 * nat
    phi = np.zeros((n, n), complex)
    for _ in range(nat * nat):
        while not L[i].strip():
            i += 1
        a, b = map(int, L[i].split())
        i += 1
        for r in range(3):
            v = [float(x) for x in L[i].split()]
            i += 1
            for c in range(3):
                phi[3 * (a - 1) + r, 3 * (b - 1) + c] = v[2 * c] + 1j * v[2 * c + 1]
    return dict(nat=nat, alat=alat, at=at, tau=np.array(tau), ity=ity, m=np.array([mass[t] for t in ity]), phi=phi)


def point_ops(at, tau, ity, tol=1e-4):
    A = at.T
    Ai = np.linalg.inv(A)
    nat = len(tau)
    ops = []
    for sg in itertools.product((1, -1), repeat=3):
        R = np.diag(np.array(sg, float))
        if np.allclose(R, np.eye(3)):
            continue
        N = Ai @ R @ A
        if np.abs(N - np.round(N)).max() > 1e-6:
            continue
        for b in range(nat):
            if ity[b] != ity[0]:
                continue
            t = tau[b] - R @ tau[0]
            irt, ok = [], True
            for a in range(nat):
                dd = Ai @ (tau - (R @ tau[a] + t)).T
                dd -= np.round(dd)
                dist = np.linalg.norm(A @ dd, axis=0)
                j = int(dist.argmin())
                if dist[j] > tol or ity[j] != ity[a]:
                    ok = False
                    break
                irt.append(j)
            if ok:
                G = np.zeros((3 * nat, 3 * nat))
                for a in range(nat):
                    G[3 * irt[a]:3 * irt[a] + 3, 3 * a:3 * a + 3] = R
                ops.append((list(sg), G))
                break
    return ops


def mx(M):
    return float(np.abs(M).max()) if M.size else 0.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('dir')
    ap.add_argument('prefix')
    ap.add_argument('--json')
    a = ap.parse_args()
    D = os.path.abspath(a.dir)
    ph = os.path.join(D, 'tmp', '_ph0', a.prefix + '.phsave')
    fdyn = os.path.join(D, a.prefix + '.dynG')
    dy = read_dyng(fdyn)
    nat = dy['nat']
    n = 3 * nat
    info = ET.parse(os.path.join(ph, 'patterns.1.xml')).getroot().find('IRREPS_INFO')
    nirr = int(info.find('NUMBER_IRR_REP').text)
    U, mode_irr = [], []
    for k in range(1, nirr + 1):
        rep = info.find('REPRESENTION.%d' % k)
        for p in range(1, int(rep.find('NUMBER_OF_PERTURBATIONS').text) + 1):
            v = nums(rep.find('PERTURBATION.%d' % p).find('DISPLACEMENT_PATTERN'))
            U.append(v[0::2] + 1j * v[1::2])
            mode_irr.append(k)
    U = np.array(U).T
    idx = np.arange(n * n)

    def partial(k):
        v = nums(ET.parse(os.path.join(ph, 'dynmat.1.%d.xml' % k)).getroot().find('PARTIAL_MATRIX').find('PARTIAL_DYN'))
        M = np.zeros((n, n), complex)
        M[idx % n, idx // n] = v[0::2] + 1j * v[1::2]
        return M
    D0 = partial(0)
    T1 = sum(partial(k) for k in range(1, nirr + 1))
    T = D0 + T1
    t = np.zeros((n, 3))
    for at_ in range(nat):
        for al in range(3):
            t[3 * at_ + al, al] = 1 / np.sqrt(nat)
    ops = point_ops(dy['at'], dy['tau'], dy['ity'])
    chis = np.array([np.real(np.einsum('im,ij,jm->m', U.conj(), G, U)) for _, G in ops]) if ops else np.zeros((0, n))
    adapted = bool(ops) and float(np.abs(np.abs(chis) - 1).max()) < 1e-8
    labels = [tuple(int(round(c)) for c in chis[:, m]) for m in range(n)]
    same = np.array([[labels[i] == labels[j] for j in range(n)] for i in range(n)]) if adapted else np.ones((n, n), bool)

    def integrity(M, asr=True):
        phi = U @ M @ U.conj().T
        o = dict(cart_herm=mx(phi - phi.conj().T), cart_herm_real=mx(phi.real - phi.real.T),
                 cart_herm_imag=mx(phi.imag + phi.imag.T), cart_max_abs_imag=mx(phi.imag))
        if asr:   # the row-ASR residual is meaningful only for the full sum D_0 + sum_k D_k
            r = np.abs(M @ (U.conj().T @ t)).max(axis=1)
            o.update(rowASR_max=float(r.max()), rowASR_max_irrep=int(mode_irr[int(r.argmax())]),
                     rowASR_median=float(np.median(r)),
                     rowASR_real_max=float(np.abs((M @ (U.conj().T @ t)).real).max()))
        return o
    out = dict(dir=D, prefix=a.prefix, nat=nat, nirr=nirr, files={'patterns.1.xml': md5(os.path.join(ph, 'patterns.1.xml')),
               'dynG': md5(fdyn), 'verify_symblocks.py': md5(os.path.abspath(__file__))},
               patterns_max_abs_imag=mx(U.imag), point_ops_diag_signs=[s for s, _ in ops],
               patterns_symmetry_adapted=adapted,
               irrep_label_counts={str(k): labels.count(k) for k in sorted(set(labels))} if adapted else None)
    out['full'] = dict(total=integrity(T), linear_response=integrity(T1, False), irrep0=integrity(D0, False))
    if adapted:
        Tf = np.where(same, 0, T)
        out['forbidden_blocks'] = dict(max_abs=mx(Tf), max_abs_real=mx(Tf.real), max_abs_imag=mx(Tf.imag),
                                       pattern_herm=mx((Tf - Tf.conj().T)))
        out['allowed_blocks'] = dict(max_abs_imag=mx(np.where(same, T, 0).imag),
                                     total=integrity(np.where(same, T, 0)),
                                     linear_response=integrity(np.where(same, T1, 0), False),
                                     irrep0=integrity(np.where(same, D0, 0), False))
    # frequency effect of the real asymmetry
    R = (U @ T @ U.conj().T).real
    mm = np.repeat(dy['m'], 3)
    P = np.eye(n) - t @ t.T

    sops = ops if adapted else []    # symmetrise as ph.x does: only when ph.x used symmetry (adapted patterns)

    def symm(F):
        return sum([F] + [G @ F @ G.T for _, G in sops]) / (1 + len(sops)) if sops else F

    def f_simple(F):
        Q = F.reshape(nat, 3, nat, 3).copy()
        for k in range(nat):
            Q[k, :, k, :] -= Q[k, :, :, :].sum(axis=1)
        Q = Q.reshape(n, n)
        Q = 0.5 * (Q + Q.T)
        w2 = np.linalg.eigvalsh(Q / np.sqrt(np.outer(mm, mm)))
        return np.sign(w2) * np.sqrt(np.abs(w2)) * RY_CM1

    def f_crystal(F):
        Q = P @ F @ P
        Q = 0.5 * (Q + Q.T)
        w2 = np.linalg.eigvalsh(Q / np.sqrt(np.outer(mm, mm)))
        return np.sign(w2) * np.sqrt(np.abs(w2)) * RY_CM1
    up = np.triu(R) + np.triu(R, 1).T
    lo = np.tril(R) + np.tril(R, -1).T
    av = 0.5 * (R + R.T)
    fe = {}
    for name, f in (('simple_asr', f_simple), ('crystal_asr', f_crystal)):
        fa, fu, fl = f(symm(av)), f(symm(up)), f(symm(lo))
        opt = np.abs(fa) >= 10
        dd = np.maximum(np.abs(fu - fa), np.abs(fl - fa))
        k = int(np.where(opt)[0][np.argmax(dd[opt])])
        fe[name] = dict(max_dev_vs_average_cm1=float(dd[k]), at_cm1=float(fa[k]), upper_cm1=float(fu[k]),
                        lower_cm1=float(fl[k]), max_upper_minus_lower_cm1=float(np.abs(fu - fl)[opt].max()),
                        median_dev_cm1=float(np.median(dd[opt])), lowest_optical_average_cm1=float(fa[opt & (fa > 0)].min()))
    out['frequency_effect_of_real_asymmetry'] = fe
    s = json.dumps(out, indent=1)
    print(s)
    if a.json:
        open(a.json, 'w').write(s + '\n')


if __name__ == '__main__':
    main()
