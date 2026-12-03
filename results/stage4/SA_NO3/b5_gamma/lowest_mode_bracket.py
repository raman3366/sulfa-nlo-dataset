#!/usr/bin/env python3
"""Frequency bracket of the lowest optical modes from the real asymmetry of the raw rebuild (numpy; Pi, light).

  lowest_mode_bracket.py COLLECT_DIR PREFIX [--n 5] [--json F]

The test is the one of the independent verifier of 27 Nov 2026 (results/stage4/SA_ClO4/b5_gamma/verifier_20261127/
verify_symblocks.py 7f18d8e6, 'frequency_effect_of_real_asymmetry'), which set the SA_ClO4 lowest-mode bracket of
ruling 1A (39.30 +/- 1.71 cm-1: upper 37.59 / average 39.30 / lower 40.65, crystal ASR): Re phi of the raw rebuild
phi = U T U^H built from its upper triangle only, its lower triangle only and the Hermitian average, each symmetrised
with the structure's operations, then the simple ASR and the crystal ASR projection P F P (dynmat.x asr='crystal').
verify_symblocks.py reports only the largest deviation over all optical modes; this script imports its functions
unchanged (md5 checked) and reports, per ASR variant, the upper/average/lower frequencies and the deviation
max(|upper - average|, |lower - average|) of the n lowest optical modes (modes sorted by frequency, |f| >= 10 cm-1),
and the overall maximum, which reproduces verify_symblocks.py's value.
Units: cm-1.
"""
import argparse
import hashlib
import importlib.util
import json
import os
import xml.etree.ElementTree as ET

import numpy as np

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..', '..'))
VS = os.path.join(REPO, 'results', 'stage4', 'SA_ClO4', 'b5_gamma', 'verifier_20261127', 'verify_symblocks.py')
VS_MD5 = '7f18d8e62ed976c22cefe602ac664166'


def md5(fn):
    return hashlib.md5(open(fn, 'rb').read()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('dir')
    ap.add_argument('prefix')
    ap.add_argument('--n', type=int, default=5)
    ap.add_argument('--json')
    a = ap.parse_args()
    assert md5(VS) == VS_MD5, 'verify_symblocks.py md5 changed'
    spec = importlib.util.spec_from_file_location('vs', VS)
    vs = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(vs)
    D = os.path.abspath(a.dir)
    ph = os.path.join(D, 'tmp', '_ph0', a.prefix + '.phsave')
    dy = vs.read_dyng(os.path.join(D, a.prefix + '.dynG'))
    nat = dy['nat']
    n = 3 * nat
    # patterns and partials exactly as verify_symblocks.py main()
    info = ET.parse(os.path.join(ph, 'patterns.1.xml')).getroot().find('IRREPS_INFO')
    nirr = int(info.find('NUMBER_IRR_REP').text)
    U = []
    for k in range(1, nirr + 1):
        rep = info.find('REPRESENTION.%d' % k)
        for p in range(1, int(rep.find('NUMBER_OF_PERTURBATIONS').text) + 1):
            v = vs.nums(rep.find('PERTURBATION.%d' % p).find('DISPLACEMENT_PATTERN'))
            U.append(v[0::2] + 1j * v[1::2])
    U = np.array(U).T
    idx = np.arange(n * n)

    def partial(k):
        v = vs.nums(ET.parse(os.path.join(ph, 'dynmat.1.%d.xml' % k)).getroot().find('PARTIAL_MATRIX').find('PARTIAL_DYN'))
        M = np.zeros((n, n), complex)
        M[idx % n, idx // n] = v[0::2] + 1j * v[1::2]
        return M
    T = sum(partial(k) for k in range(0, nirr + 1))
    t = np.zeros((n, 3))
    for at_ in range(nat):
        for al in range(3):
            t[3 * at_ + al, al] = 1 / np.sqrt(nat)
    ops = vs.point_ops(dy['at'], dy['tau'], dy['ity'])
    chis = np.array([np.real(np.einsum('im,ij,jm->m', U.conj(), G, U)) for _, G in ops]) if ops else np.zeros((0, n))
    adapted = bool(ops) and float(np.abs(np.abs(chis) - 1).max()) < 1e-8
    sops = ops if adapted else []
    R = (U @ T @ U.conj().T).real
    mm = np.repeat(dy['m'], 3)
    P = np.eye(n) - t @ t.T

    def symm(F):
        return sum([F] + [G @ F @ G.T for _, G in sops]) / (1 + len(sops)) if sops else F

    def f_simple(F):
        Q = F.reshape(nat, 3, nat, 3).copy()
        for k in range(nat):
            Q[k, :, k, :] -= Q[k, :, :, :].sum(axis=1)
        Q = Q.reshape(n, n)
        Q = 0.5 * (Q + Q.T)
        w2 = np.linalg.eigvalsh(Q / np.sqrt(np.outer(mm, mm)))
        return np.sign(w2) * np.sqrt(np.abs(w2)) * vs.RY_CM1

    def f_crystal(F):
        Q = P @ F @ P
        Q = 0.5 * (Q + Q.T)
        w2 = np.linalg.eigvalsh(Q / np.sqrt(np.outer(mm, mm)))
        return np.sign(w2) * np.sqrt(np.abs(w2)) * vs.RY_CM1
    up = np.triu(R) + np.triu(R, 1).T
    lo = np.tril(R) + np.tril(R, -1).T
    av = 0.5 * (R + R.T)
    out = dict(dir=D, prefix=a.prefix, nat=nat, nirr=nirr, patterns_symmetry_adapted=adapted, n_symops=len(sops) + 1,
               files={'verify_symblocks.py': VS_MD5, 'lowest_mode_bracket.py': md5(os.path.abspath(__file__)),
                      'dynG': md5(os.path.join(D, a.prefix + '.dynG')),
                      'patterns.1.xml': md5(os.path.join(ph, 'patterns.1.xml'))})
    for name, f in (('simple_asr', f_simple), ('crystal_asr', f_crystal)):
        fa, fu, fl = f(symm(av)), f(symm(up)), f(symm(lo))
        opt = np.where(np.abs(fa) >= 10)[0]
        dd = np.maximum(np.abs(fu - fa), np.abs(fl - fa))
        k = int(opt[np.argmax(dd[opt])])
        low = [dict(index=int(i), average_cm1=float(fa[i]), upper_cm1=float(fu[i]), lower_cm1=float(fl[i]),
                    dev_cm1=float(dd[i])) for i in opt[:a.n]]
        out[name] = dict(n_below_minus10_average=int((fa < -10).sum()), lowest_optical=low,
                         max_dev_over_optical=dict(dev_cm1=float(dd[k]), at_average_cm1=float(fa[k]),
                                                   upper_cm1=float(fu[k]), lower_cm1=float(fl[k])),
                         max_dev_below_100_cm1=float(dd[opt][np.abs(fa[opt]) < 100].max()))
    s = json.dumps(out, indent=1)
    print(s)
    if a.json:
        open(a.json, 'w').write(s + '\n')


if __name__ == '__main__':
    main()
