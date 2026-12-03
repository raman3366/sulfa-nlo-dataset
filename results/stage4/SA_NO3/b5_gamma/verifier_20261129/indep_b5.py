#!/usr/bin/env python3
"""Independent verifier recompute (29 Nov 2026) of a QE 7.5 Gamma-phonon B5 collection. Own readers (regex), own
symmetry search, own ASR and mode analysis. Read-only on the archive.

  indep_b5.py COLLECT_DIR PREFIX C01_OUT OPTIC_JSON[,OPTIC_JSON...] OUT_JSON

Units: force constants Ry/bohr^2; frequencies cm-1; Z* e; eps dimensionless.
"""
import hashlib
import json
import os
import re
import sys

import numpy as np

RY_CM1 = 109737.31570111268
HA_CM1 = 219474.6313705
AMU_RY = 911.44424310865645  # m_e/2 units per amu (QE AMU_RY)
BOHR_A = 0.529177210903

FLT = re.compile(r'[-+]?\d+\.\d*(?:[EeDd][-+]?\d+)?')


def md5(fn):
    h = hashlib.md5()
    with open(fn, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def tagtext(txt, tag):
    i = txt.index('<' + tag)
    i = txt.index('>', i) + 1
    j = txt.index('</' + tag + '>', i)
    return txt[i:j]


def parse_dyng(fn):
    lines = open(fn).read().split('\n')
    h = lines[2].split()
    ntyp, nat, ibrav = int(h[0]), int(h[1]), int(h[2])
    alat = float(h[3])
    assert ibrav == 0
    cell = np.array([[float(x) for x in lines[4 + k].split()] for k in range(3)])  # rows a1 a2 a3, alat units
    masses = {}
    for k in range(ntyp):
        s = lines[7 + k]
        q = s.split("'")
        masses[int(q[0])] = (q[1].strip(), float(q[2]))
    ity, pos = [], []
    for a in range(nat):
        p = lines[7 + ntyp + a].split()
        ity.append(int(p[1]))
        pos.append([float(x) for x in p[2:5]])
    k = 7 + ntyp + nat
    while 'Dynamical  Matrix in cartesian axes' not in lines[k]:
        k += 1
    k += 1
    while 'q = (' not in lines[k]:
        k += 1
    k += 1
    n = 3 * nat
    phi = np.full((n, n), np.nan + 0j)
    cnt = 0
    while cnt < nat * nat:
        s = lines[k].split()
        k += 1
        if len(s) != 2:
            continue
        a, b = int(s[0]) - 1, int(s[1]) - 1
        for r in range(3):
            v = [float(x) for x in lines[k].split()]
            k += 1
            phi[3 * a + r, 3 * b:3 * b + 3] = np.array(v[0::2]) + 1j * np.array(v[1::2])
        cnt += 1
    # dielectric tensor and Z* (E-U)
    while 'Dielectric Tensor' not in lines[k]:
        k += 1
    k += 1
    rows = []
    while len(rows) < 3:
        v = lines[k].split()
        k += 1
        if len(v) == 3:
            rows.append([float(x) for x in v])
    eps = np.array(rows)
    while 'Effective Charges E-U' not in lines[k]:
        k += 1
    z = np.zeros((nat, 3, 3))
    for a in range(nat):
        while 'atom #' not in lines[k]:
            k += 1
        assert int(lines[k].split('#')[1]) == a + 1
        k += 1
        for r in range(3):
            z[a, r] = [float(x) for x in lines[k].split()]
            k += 1
    spec = [masses[t][0] for t in ity]
    m_ry = np.array([masses[t][1] for t in ity])
    A = cell.T * alat  # columns = lattice vectors, bohr
    return dict(nat=nat, alat=alat, A=A, tau=np.array(pos) * alat, spec=spec, m_ry=m_ry, phi=phi, eps=eps, z=z)


def parse_patterns(fn):
    txt = open(fn).read()
    nirr = int(tagtext(txt, 'NUMBER_IRR_REP'))
    cols, owner = [], []
    for r in range(1, nirr + 1):
        rep = tagtext(txt, 'REPRESENTION.%d' % r)
        npe = int(tagtext(rep, 'NUMBER_OF_PERTURBATIONS'))
        for p in range(1, npe + 1):
            v = np.array(tagtext(tagtext(rep, 'PERTURBATION.%d' % p), 'DISPLACEMENT_PATTERN').split(), float)
            cols.append(v[0::2] + 1j * v[1::2])
            owner.append(r)
    return nirr, np.array(cols).T, np.array(owner)


def parse_partial(fn, n):
    txt = open(fn).read()
    v = np.array(tagtext(txt, 'PARTIAL_DYN').split(), float)
    assert v.size == 2 * n * n
    c = v[0::2] + 1j * v[1::2]
    return c.reshape((n, n), order='F')  # Fortran column-major write of dyn(3nat,3nat)


def parse_tensors(fn, nat):
    txt = open(fn).read()
    e = np.array(tagtext(txt, 'DIELECTRIC_CONSTANT').split(), float).reshape((3, 3), order='F')
    z = np.array(tagtext(txt, 'EFFECTIVE_CHARGES_EU').split(), float).reshape((3, 3, nat), order='F')
    return e, np.moveaxis(z, 2, 0)  # z[na, E, u]


def parse_printed(fn, nat):
    txt = open(fn).read()
    i = txt.index('Dielectric constant in cartesian axis')
    seg = txt[i:i + 800].split('\n')[2:5]
    e = np.array([[float(x) for x in FLT.findall(s)] for s in seg])
    i = txt.index('Effective charges (d Force / dE) in cartesian axis without acoustic sum rule applied')
    j = txt.index('Effective charges Sum', i)
    rows = re.findall(r'E[xyz]\s+\(\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s*\)', txt[i:j])
    z = np.array(rows, float).reshape(nat, 3, 3)
    return e, z


def find_mirror(A, tau, spec, tol=1e-4):
    """All point operations R in {diag(+-1)} (non-identity) that map the structure onto itself with a translation;
    returns list of (R, perm) with tau[perm[a]] = R tau[a] + t (mod lattice)."""
    Ai = np.linalg.inv(A)
    nat = len(tau)
    found = []
    for sg in [(1, -1, 1), (-1, 1, 1), (1, 1, -1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1), (-1, -1, -1)]:
        R = np.diag(sg).astype(float)
        N = Ai @ R @ A
        if np.abs(N - np.round(N)).max() > 1e-6:
            continue
        for b in range(nat):
            if spec[b] != spec[0]:
                continue
            t = tau[b] - R @ tau[0]
            perm, worst = [], 0.0
            for a in range(nat):
                d = tau - (R @ tau[a] + t)
                f = Ai @ d.T
                f -= np.round(f)
                dist = np.linalg.norm(A @ f, axis=0)
                j = int(np.argmin(dist))
                if dist[j] > tol or spec[j] != spec[a]:
                    perm = None
                    break
                worst = max(worst, dist[j])
                perm.append(j)
            if perm is not None and len(set(perm)) == nat:
                found.append((sg, R, np.array(perm), worst))
                break
    return found


def opmat(R, perm, nat):
    G = np.zeros((3 * nat, 3 * nat))
    for a in range(nat):
        G[3 * perm[a]:3 * perm[a] + 3, 3 * a:3 * a + 3] = R
    return G


def mx(x):
    return float(np.nanmax(np.abs(x))) if np.size(x) else 0.0


def main():
    cdir, prefix, c01out, optics, outjson = sys.argv[1:6]
    ph = os.path.join(cdir, 'tmp', '_ph0', prefix + '.phsave')
    dy = parse_dyng(os.path.join(cdir, prefix + '.dynG'))
    nat = dy['nat']
    n = 3 * nat
    out = dict(collect=cdir, files={x: md5(os.path.join(cdir, x)) for x in
                                    (prefix + '.dynG', 'dynmat.out', 'ph_collect.out', prefix.replace('_ph', '') + '_ir.out')})
    out['files']['patterns.1.xml'] = md5(os.path.join(ph, 'patterns.1.xml'))
    out['files']['tensors.xml'] = md5(os.path.join(ph, 'tensors.xml'))
    nirr, U, owner = parse_patterns(os.path.join(ph, 'patterns.1.xml'))
    out['nirr'] = nirr
    out['U_unitarity'] = mx(U.conj().T @ U - np.eye(n))
    out['U_max_abs_imag'] = mx(U.imag)
    parts = [parse_partial(os.path.join(ph, 'dynmat.1.%d.xml' % k), n) for k in range(nirr + 1)]
    # storage-order check: partial k (k>=1) must be non-zero only in the rows of irrep k
    leak = 0.0
    for k in range(1, nirr + 1):
        rows_k = owner == k
        leak = max(leak, mx(parts[k][~rows_k, :]))
    out['partials_nonzero_outside_own_rows_max'] = leak
    D0 = parts[0]
    T1 = sum(parts[1:])
    T = D0 + T1
    t = np.zeros((n, 3))
    t[np.arange(n), np.tile(np.arange(3), nat)] = 1 / np.sqrt(nat)
    tp = U.conj().T @ t

    def integ(M, rowasr=True):
        p = U @ M @ U.conj().T
        o = dict(herm_complex=mx(p - p.conj().T), herm_real=mx(p.real - p.real.T), herm_imag=mx(p.imag + p.imag.T))
        if rowasr:
            r = M @ tp
            ra = np.abs(r).max(axis=1)
            o.update(rowASR_complex=float(ra.max()), rowASR_complex_irrep=int(owner[int(ra.argmax())]),
                     rowASR_median=float(np.median(ra)), rowASR_real=mx(r.real),
                     rowASR_real_irrep=int(owner[int(np.abs(r.real).max(axis=1).argmax())]))
        return o
    out['full'] = dict(total=integ(T), irrep0=integ(D0, False), linear_response=integ(T1, False))
    # mirror
    ops = find_mirror(dy['A'], dy['tau'], dy['spec'])
    out['ops_found'] = [dict(signs=list(s), max_mismatch_bohr=w) for s, _, _, w in ops]
    assert len(ops) == 1 and tuple(ops[0][0]) == (1, -1, 1), ops
    G = opmat(ops[0][1], ops[0][2], nat)
    chi = np.real(np.einsum('im,ij,jm->m', U.conj(), G, U))
    out['pattern_character_dev'] = mx(np.abs(chi) - 1)
    lab = np.sign(chi)
    out['patterns_Ap_App'] = [int((lab > 0).sum()), int((lab < 0).sum())]
    same = np.equal.outer(lab, lab)
    Ta, D0a, T1a = np.where(same, T, 0), np.where(same, D0, 0), np.where(same, T1, 0)
    out['allowed'] = dict(total=integ(Ta), irrep0=integ(D0a, False), linear_response=integ(T1a, False),
                          max_abs_imag_T=mx(Ta.imag))
    Tf = np.where(same, 0, T)
    out['forbidden'] = dict(max_abs_imag_T=mx(Tf.imag), max_abs_real_T=mx(Tf.real))
    # symmetrised rebuild vs dynG (Hermitian average, then the mirror; then time reversal = real part)
    phi = U @ T @ U.conj().T
    ph_h = 0.5 * (phi + phi.conj().T)
    ph_s = 0.5 * (ph_h + G @ ph_h @ G.T)
    dg = dy['phi']
    out['dynG_nan'] = int(np.isnan(dg).sum())
    out['dynG_max_abs_imag'] = mx(dg.imag)
    out['sym_rebuild_vs_dynG_complex'] = dict(abs=mx(ph_s - dg), rel=mx(ph_s - dg) / mx(dg))
    out['sym_rebuild_vs_dynG_real'] = dict(abs=mx(ph_s.real - dg.real), rel=mx(ph_s.real - dg.real) / mx(dg))
    # dynG frequencies with crystal ASR (P F P), and the dynmat.x table
    F = dg.real
    P = np.eye(n) - t @ t.T
    mm = np.repeat(dy['m_ry'], 3)
    Fc = P @ (0.5 * (F + F.T)) @ P
    w2, V = np.linalg.eigh(Fc / np.sqrt(np.outer(mm, mm)))
    f = np.sign(w2) * np.sqrt(np.abs(w2)) * RY_CM1
    txt = open(os.path.join(cdir, 'dynmat.out')).read()
    tab = re.findall(r'^\s+(\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$', txt.split('# mode')[1], re.M)
    fd = np.array([float(x[1]) for x in tab])
    ird = np.array([float(x[3]) for x in tab])
    assert len(fd) == n
    out['freq_mine_vs_dynmat_max_abs'] = mx(f - fd)
    out['dynmat_acoustic'] = fd[:3].tolist()
    out['dynmat_n_below_minus10'] = int((fd < -10).sum())
    out['dynmat_max'] = float(fd.max())
    out['dynmat_lowest_optical'] = float(fd[3])
    raw = [float(x) for x in re.findall(r'freq \(\s*\d+\) =\s*\S+ \[THz\] =\s*(\S+) \[cm-1\]', open(os.path.join(cdir, prefix + '.dynG')).read())]
    out['raw_phx_first3'] = raw[:3]
    # mode labels from mirror character of displacement eigenvectors
    E = V / np.sqrt(mm)[:, None]  # displacement patterns (unnormalised)
    chm = np.einsum('im,ij,jm->m', V, G, V)  # mass-weighted eigvecs; G commutes with the mass matrix
    opt = np.arange(n) >= 3
    out['optical_char_dev'] = mx(np.abs(chm[opt]) - 1)
    out['optical_Ap_App'] = [int((chm[opt] > 0).sum()), int((chm[opt] < 0).sum())]
    out['lowest_optical_label'] = 'Ap' if chm[3] > 0 else 'App'
    # Z* checks
    eT, zT = parse_tensors(os.path.join(ph, 'tensors.xml'), nat)
    eP, zP = parse_printed(c01out, nat)
    out['eps_dynG_vs_tensors_rel'] = mx(dy['eps'] - eT) / mx(eT)
    out['z_dynG_vs_tensors_rel'] = mx(dy['z'] - zT) / mx(zT)
    out['eps_tensors_vs_c01_printed_abs'] = mx(eT - eP)
    out['z_tensors_vs_c01_printed_abs'] = mx(zT - zP)
    out['eps_inf'] = dy['eps'].tolist()
    Z = dy['z']
    zs = Z.sum(axis=0)
    out['zsum_diag'] = np.diag(zs).tolist()
    out['zsum_xz_zx'] = [zs[0, 2], zs[2, 0]]
    out['zsum_offdiag_y'] = [zs[0, 1], zs[1, 0], zs[1, 2], zs[2, 1]]
    out['zsum_pct_of_max'] = 100 * np.abs(np.diag(zs)).max() / mx(Z)
    # IR intensities and lattice term with my crystal-ASR eigenvectors and simple-ASR Z*
    Za = Z - zs / nat
    m_au = dy['m_ry'] * 2.0  # m_e
    m_amu = dy['m_ry'] / AMU_RY
    Em = V / np.sqrt(np.repeat(m_au, 3))[:, None]
    Zf = np.zeros((3, n))
    for a in range(nat):
        Zf[:, 3 * a:3 * a + 3] = Za[a]
    Zm = Zf @ Em  # e / sqrt(m_e) per mode
    # dynmat.x IR (D/A)^2/amu: |Z_m|^2 with masses in amu x (e*A -> D)^2/A^2 ... = sum_E |sum Z e/sqrt(M_amu)|^2 * 4.80320^2
    Em_amu = V / np.sqrt(np.repeat(m_amu, 3))[:, None]
    ir_mine = (np.abs(Zf @ Em_amu) ** 2).sum(axis=0) * 4.80320425 ** 2
    out['IR_mine_vs_dynmat_max_abs'] = mx(ir_mine[3:] - ird[3:])
    out['IR_n_above_0.01'] = int((ird[3:] > 0.01).sum())
    k = int(np.argmax(ird))
    out['IR_strongest'] = [float(fd[k]), float(ird[k]), 'Ap' if chm[k] > 0 else 'App']
    omega = abs(np.linalg.det(dy['A']))
    out['omega_bohr3'] = omega
    out['omega_A3'] = omega * BOHR_A ** 3
    eps_ion = {}
    for lam in (1064.0, 532.0, 1550.0):
        wl = 1e7 / lam / HA_CM1
        S = np.zeros((3, 3))
        for i in range(3, n):
            S += np.outer(Zm[:, i], Zm[:, i]) / ((f[i] / HA_CM1) ** 2 - wl ** 2)
        eps_ion[lam] = 4 * np.pi / omega * S
    out['eps_ion'] = {str(int(l)): dict(xx=v[0, 0], yy=v[1, 1], zz=v[2, 2], xz=v[0, 2], zx=v[2, 0], xy=v[0, 1], yz=v[1, 2])
                      for l, v in eps_ion.items()}
    # static
    S0 = sum(np.outer(Zm[:, i], Zm[:, i]) / (f[i] / HA_CM1) ** 2 for i in range(3, n))
    e0 = dy['eps'] + 4 * np.pi / omega * S0
    out['eps0_principal'] = np.linalg.eigvalsh(0.5 * (e0 + e0.T)).tolist()
    # Delta n with each optic JSON
    out['delta_n'] = []
    for fn in optics.split(','):
        res = json.load(open(fn))['results'][0]['linear']['at']
        for lam in (1064.0, 532.0):
            r = res['%g' % lam]['re_eps']
            ee = np.array([[r['xx'], r['xy'], r['xz']], [r['xy'], r['yy'], r['yz']], [r['xz'], r['yz'], r['zz']]])
            ei = 0.5 * (eps_ion[lam] + eps_ion[lam].T)
            n0 = np.sqrt(np.linalg.eigvalsh(ee))
            n1 = np.sqrt(np.linalg.eigvalsh(ee + ei))
            out['delta_n'].append(dict(json=fn, json_md5=md5(fn), lam=lam, dn_json=res['%g' % lam].get('delta_n'),
                                       dn_el=float(n0.max() - n0.min()), dn_with=float(n1.max() - n1.min()),
                                       change=float((n1.max() - n1.min()) - (n0.max() - n0.min()))))
    # frequency bracket: Re(raw rebuild) upper / average / lower triangle, mirror-symmetrised, crystal ASR
    Rr = phi.real

    def fr(Fm):
        Fm = 0.5 * (Fm + G @ Fm @ G.T)
        Q = P @ Fm @ P
        Q = 0.5 * (Q + Q.T)
        w = np.linalg.eigvalsh(Q / np.sqrt(np.outer(mm, mm)))
        return np.sign(w) * np.sqrt(np.abs(w)) * RY_CM1
    up = np.triu(Rr) + np.triu(Rr, 1).T
    lo = np.tril(Rr) + np.tril(Rr, -1).T
    av = 0.5 * (Rr + Rr.T)
    fu, fa, fl = fr(up), fr(av), fr(lo)
    out['bracket_lowest_optical_upper_avg_lower'] = [float(fu[3]), float(fa[3]), float(fl[3])]
    dd = np.maximum(np.abs(fu - fa), np.abs(fl - fa))[3:]
    out['bracket_max_dev_optical'] = [float(dd.max()), float(fa[3 + int(dd.argmax())])]
    # simple-ASR on dynG vs dynmat.x
    Q = F.reshape(nat, 3, nat, 3).copy()
    for a in range(nat):
        Q[a, :, a, :] -= Q[a].sum(axis=1)
    Q = Q.reshape(n, n)
    Q = 0.5 * (Q + Q.T)
    w = np.linalg.eigvalsh(Q / np.sqrt(np.outer(mm, mm)))
    fs = np.sign(w) * np.sqrt(np.abs(w)) * RY_CM1
    out['simpleASR_vs_dynmat_max_abs_optical'] = mx(fs[3:] - fd[3:])
    # keep for group analysis
    np.savez(outjson.replace('.json', '.npz'), Z=Z, tau=dy['tau'], A=dy['A'], spec=np.array(dy['spec']), f=f, fd=fd)
    json.dump(out, open(outjson, 'w'), indent=1, default=float)
    print(json.dumps(out, indent=1, default=float))


if __name__ == '__main__':
    main()
