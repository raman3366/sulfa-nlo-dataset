#!/usr/bin/env python3
"""Integrity diagnostics of a collected QE 7.5 Gamma phsave (numpy; Pi, light: one 3nat x 3nat rebuild).

  integrity_diag.py COLLECT_DIR PREFIX --chunks NAME:A-B [NAME:A-B ...] [--json F]

Uses the readers of validation/ph_rescue_20261119/verify_collect.py (md5 9f0b757a, checked at start) so that every number
is defined exactly as in verify_collect.py check:
  T = sum_k D_k (pattern basis, k = 0..nirr), phi = u T u^H (Cartesian), Hermiticity max |phi - phi^H|,
  row ASR |T u^H t| (t = rigid translations / sqrt(nat)).
Adds, for the acceptance comparison with the KDP fresh-fresh levels (rescue README section 3 step 5):
  * the same numbers split into the irrep-0 partial D_0 (dynmat0: Ewald, US/PAW, NLCC and D3 terms) and the
    linear-response partials sum_{k>=1} D_k;
  * pattern-basis Hermiticity per chunk block and cross block, real and imaginary parts separately (the patterns are
    real here, so the exact matrix is real and ph.x drops the imaginary part by time reversal at Gamma);
  * per-chunk row-ASR maxima and medians;
  * Cartesian Hermiticity by atom pair species, and relative to max |phi|;
  * the frequency effect of the non-Hermiticity: frequencies (simple ASR, symmetrised with the structure's
    operations as verify_collect does) of Re phi built from its upper triangle only and from its lower triangle only,
    against the Hermitian average.
"""
import argparse
import hashlib
import importlib.util
import json
import os

import numpy as np

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..', '..'))
VC = os.path.join(REPO, 'validation', 'ph_rescue_20261119', 'verify_collect.py')
VC_MD5 = '9f0b757a5c01e0bd8783f46f667ba613'
RY_CM1 = 219474.6313705 / 2.0


def md5(fn):
    return hashlib.md5(open(fn, 'rb').read()).hexdigest()


def load_vc():
    assert md5(VC) == VC_MD5, 'verify_collect.py md5 changed'
    spec = importlib.util.spec_from_file_location('vc', VC)
    vc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(vc)
    return vc


def freqs(phi, m_ry, nat):
    P = 0.5 * (phi + phi.conj().T)
    P = P.reshape(nat, 3, nat, 3).copy()
    for k in range(nat):
        P[k, :, k, :] -= P[k, :, :, :].sum(axis=1)
    P = P.reshape(3 * nat, 3 * nat)
    P = 0.5 * (P + P.conj().T)
    mm = np.repeat(m_ry, 3)
    w2 = np.linalg.eigvalsh(P / np.sqrt(np.outer(mm, mm)))
    return np.sign(w2) * np.sqrt(np.abs(w2)) * RY_CM1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('dir')
    ap.add_argument('prefix')
    ap.add_argument('--chunks', nargs='+', required=True, help='NAME:A-B irrep ranges (pattern basis blocks)')
    ap.add_argument('--json')
    a = ap.parse_args()
    vc = load_vc()
    D = os.path.abspath(a.dir)
    ph = os.path.join(D, 'tmp', '_ph0', a.prefix + '.phsave')
    dyfn = os.path.join(D, a.prefix + '.dynG')
    dy = vc.read_dyng(dyfn)
    nat = dy['nat']
    n3 = 3 * nat
    # species and masses from the dynG header (same layout as ph_gamma_analysis.py read_dyng)
    L = open(dyfn).read().splitlines()
    ntyp = int(L[2].split()[0])
    i0 = 3 + (4 if int(L[2].split()[2]) == 0 else 0)
    spec_t, mass_t = {}, {}
    for k in range(ntyp):
        p = L[i0 + k].replace("'", ' ').split()
        spec_t[int(p[0])], mass_t[int(p[0])] = p[1], float(p[-1])
    spec = [spec_t[t] for t in dy['ityp']]
    m_ry = np.array([mass_t[t] for t in dy['ityp']])
    nirr, npert, u = vc.read_patterns(os.path.join(ph, 'patterns.1.xml'))
    parts = [vc.read_partial(os.path.join(ph, f'dynmat.1.{k}.xml'), n3) for k in range(0, nirr + 1)]
    T = sum(parts)
    T0 = parts[0]
    Te = T - T0
    out = dict(dir=D, prefix=a.prefix, nat=nat, nirr=nirr, npert=dict(max=int(max(npert)),
               multi=[k + 1 for k, n in enumerate(npert) if n > 1]),
               files={'patterns.1.xml': md5(os.path.join(ph, 'patterns.1.xml')), 'dynG': md5(dyfn),
                      'verify_collect.py': VC_MD5},
               patterns_unitary_maxdev=float(np.abs(u.conj().T @ u - np.eye(n3)).max()),
               patterns_max_abs_imag=float(np.abs(u.imag).max()))
    mode_irr = np.repeat(np.arange(1, nirr + 1), npert)
    # verify_collect numbers (reproduced)
    phi = u @ T @ u.conj().T
    t = np.zeros((n3, 3))
    for at in range(nat):
        for al in range(3):
            t[3 * at + al, al] = 1.0 / np.sqrt(nat)
    rowasr = np.abs(T @ (u.conj().T @ t)).max(axis=1)
    out['verify_collect_reproduced'] = dict(hermiticity_maxabs=float(np.abs(phi - phi.conj().T).max()),
                                            rowASR_max=float(rowasr.max()), rowASR_median=float(np.median(rowasr)),
                                            max_abs_phi=float(np.abs(phi).max()), max_abs_T=float(np.abs(T).max()))
    # the same row ASR from the real and the imaginary part of T separately (u real: u^H t real)
    ut = u.conj().T @ t
    ra_re = np.abs(T.real @ ut.real - T.imag @ ut.imag).max(axis=1)
    ra_im = np.abs(T.real @ ut.imag + T.imag @ ut.real).max(axis=1)
    out['rowASR_split'] = dict(real_max=float(ra_re.max()), real_max_irrep=int(np.repeat(
        np.arange(1, nirr + 1), npert)[np.argmax(ra_re)]), real_median=float(np.median(ra_re)),
        imag_max=float(ra_im.max()), imag_median=float(np.median(ra_im)))
    # the dynG as written by ph.x
    out['dynG_max_abs_imag'] = float(np.abs(dy['phi'].imag).max())
    # split D_0 / linear response
    split = {}
    for name, M in (('total', T), ('irrep0_D0', T0), ('linear_response_k_ge_1', Te)):
        Mc = u @ M @ u.conj().T
        split[name] = dict(
            cart_herm_maxabs=float(np.abs(Mc - Mc.conj().T).max()),
            cart_herm_real_maxabs=float(np.abs(Mc.real - Mc.real.T).max()),
            cart_herm_imag_maxabs=float(np.abs(Mc.imag + Mc.imag.T).max()),
            cart_max_abs=float(np.abs(Mc).max()),
            pattern_herm_maxabs=float(np.abs(M - M.conj().T).max()),
            pattern_rowASR_max=float(np.abs(M @ (u.conj().T @ t)).max()))
    out['split'] = split
    # blocks
    blocks = {}
    for c in a.chunks:
        name, rng = c.split(':')
        lo, hi = map(int, rng.split('-'))
        blocks[name] = np.where((mode_irr >= lo) & (mode_irr <= hi))[0]
    allidx = np.concatenate(list(blocks.values()))
    assert sorted(allidx.tolist()) == list(range(n3)), 'chunks do not cover all modes once'
    Hr = np.abs(T.real - T.real.T)
    Hi = np.abs(T.imag + T.imag.T)
    H = np.abs(T - T.conj().T)
    names = list(blocks)
    within = {}
    for n in names:
        ix = np.ix_(blocks[n], blocks[n])
        ra = rowasr[blocks[n]]
        within[n] = dict(irreps=c_range(a.chunks, n), modes=len(blocks[n]), herm=float(H[ix].max()),
                         herm_real=float(Hr[ix].max()), herm_imag=float(Hi[ix].max()),
                         rowASR_max=float(ra.max()), rowASR_max_irrep=int(mode_irr[blocks[n][np.argmax(ra)]]),
                         rowASR_median=float(np.median(ra)), rowASR_real_max=float(ra_re[blocks[n]].max()),
                         rowASR_real_median=float(np.median(ra_re[blocks[n]])),
                         max_abs_imag_T_rows=float(np.abs(T.imag[blocks[n], :]).max()))
    out['within_chunk'] = within
    cross = np.zeros((len(names), len(names)))
    cross_r = np.zeros_like(cross)
    for p, n in enumerate(names):
        for q, m in enumerate(names):
            ix = np.ix_(blocks[n], blocks[m])
            cross[p, q] = H[ix].max()
            cross_r[p, q] = Hr[ix].max()
    off = ~np.eye(len(names), dtype=bool)
    out['cross_chunk'] = dict(herm_max=float(cross[off].max()), herm_real_max=float(cross_r[off].max()),
                              within_herm_max=float(np.diag(cross).max()),
                              within_herm_real_max=float(np.diag(cross_r).max()))
    i, j = np.unravel_index(H.argmax(), H.shape)
    out['pattern_global_max'] = dict(value=float(H.max()), mode_i=int(i + 1), mode_j=int(j + 1),
                                     irrep_i=int(mode_irr[i]), irrep_j=int(mode_irr[j]),
                                     T_ij=[float(T[i, j].real), float(T[i, j].imag)],
                                     T_ji=[float(T[j, i].real), float(T[j, i].imag)])
    # Cartesian, by species pair
    Hc = np.abs(phi - phi.conj().T)
    Hcr = np.abs(phi.real - phi.real.T)
    sp3 = np.repeat(np.array(spec), 3)
    bysp = {}
    for s1 in sorted(set(spec)):
        for s2 in sorted(set(spec)):
            if s2 < s1:
                continue
            m1, m2 = sp3 == s1, sp3 == s2
            v = max(Hc[np.ix_(m1, m2)].max(), Hc[np.ix_(m2, m1)].max())
            vr = max(Hcr[np.ix_(m1, m2)].max(), Hcr[np.ix_(m2, m1)].max())
            bysp['%s-%s' % (s1, s2)] = dict(herm=round(float(v), 6), herm_real=round(float(vr), 6))
    out['cartesian_herm_by_species_pair'] = bysp
    i, j = np.unravel_index(Hc.argmax(), Hc.shape)
    out['cartesian_global_max'] = dict(value=float(Hc.max()), atom_i=int(i // 3 + 1), dir_i='xyz'[i % 3],
                                       species_i=spec[i // 3], atom_j=int(j // 3 + 1), dir_j='xyz'[j % 3],
                                       species_j=spec[j // 3], phi_ij=[float(phi[i, j].real), float(phi[i, j].imag)],
                                       phi_ji=[float(phi[j, i].real), float(phi[j, i].imag)],
                                       rel_to_max_abs_phi=float(Hc.max() / np.abs(phi).max()))
    i, j = np.unravel_index(Hcr.argmax(), Hcr.shape)
    out['cartesian_real_global_max'] = dict(value=float(Hcr.max()), atom_i=int(i // 3 + 1), dir_i='xyz'[i % 3],
                                            species_i=spec[i // 3], atom_j=int(j // 3 + 1), dir_j='xyz'[j % 3],
                                            species_j=spec[j // 3],
                                            rel_to_max_abs_phi=float(Hcr.max() / np.abs(phi).max()))
    # frequency effect: upper-triangle-only vs lower-triangle-only real matrices vs the Hermitian average
    nsym = None
    pc = os.path.join(D, 'ph_collect.out')
    if os.path.isfile(pc):
        import re
        m = re.search(r'(\d+) Sym\.Ops\.', open(pc).read())
        nsym = int(m.group(1)) if m else None
    ops = vc.find_symops(dy['at'], dy['tau'], dy['ityp']) if (nsym or 0) > 2 else []
    R = phi.real
    up = np.triu(R) + np.triu(R, 1).T
    lo = np.tril(R) + np.tril(R, -1).T
    av = 0.5 * (R + R.T)
    fr = {}
    for name, M in (('average', av), ('upper', up), ('lower', lo)):
        Ms = vc.symmetrize(M.astype(complex), ops, nat).real if ops else M
        fr[name] = freqs(Ms, m_ry, nat)
    dd = np.maximum(np.abs(fr['upper'] - fr['average']), np.abs(fr['lower'] - fr['average']))
    opt = np.abs(fr['average']) >= 10
    rel = dd[opt] / np.abs(fr['average'][opt])
    k = int(np.argmax(dd))
    ko = int(np.where(opt)[0][np.argmax(dd[opt])])
    kr = int(np.where(opt)[0][np.argmax(rel)])
    out['frequency_effect_of_nonhermiticity'] = dict(
        optical_max_abs_shift_cm1=float(dd[ko]), optical_max_abs_shift_at_cm1=float(fr['average'][ko]),
        optical_max_rel_shift_at_cm1=float(fr['average'][kr]),
        n_symops=len(ops), max_abs_shift_cm1=float(dd.max()), at_freq_cm1=float(fr['average'][k]),
        max_rel_shift_optical=float(rel.max()), median_abs_shift_cm1=float(np.median(dd[opt])),
        max_abs_shift_below_500_cm1=float(dd[opt & (np.abs(fr['average']) < 500)].max()),
        lowest_optical_average=float(fr['average'][opt & (fr['average'] > 0)].min()),
        lowest_optical_upper=float(np.sort(fr['upper'])[3]), lowest_optical_lower=float(np.sort(fr['lower'])[3]),
        min_freq_upper=float(fr['upper'].min()), min_freq_lower=float(fr['lower'].min()),
        max_freq_average=float(fr['average'].max()))
    s = json.dumps(out, indent=1)
    print(s)
    if a.json:
        open(a.json, 'w').write(s + '\n')


def c_range(chunks, name):
    for c in chunks:
        n, r = c.split(':')
        if n == name:
            return r
    return None


if __name__ == '__main__':
    main()
