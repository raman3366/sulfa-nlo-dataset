#!/usr/bin/env python3
"""Numerical checks of a QE 7.5 Gamma phonon rescue (numpy; run on msi with /data/miniforge3/envs/py/bin/python -I).

  verify_collect.py compare DYNG_A DYNG_B [--ir IR_A IR_B] [--json F]
      element-wise comparison of two dynG files (force constants, eps_inf, Z*) and, with --ir (two dynmat.x
      standard outputs, i.e. dynmat.out with the '# mode [cm-1] [THz] IR' table), of the frequencies and IR
      intensities (used by the proof test: rescued vs single fresh run).
  verify_collect.py partial PART_A PART_B [--json F]
      compare two phsave partials dynmat.1.k.xml (relative max |difference| / max |entry|).
  verify_collect.py check DIR PREFIX [--fresh-tensors XML] [--fresh-out OUT] [--json F]
      DIR is a collection work folder after ph.x (collect) and dynmat.x. Rebuilds the force constants from the
      assembled phsave (dyn_cart = u (sum_k D_k) u^H, QE dyn_pattern_to_cart; with symmetry the rebuild is also
      symmetrised with the structure's operations, as ph.x does, before rebuild_sym_vs_dynG and rowASR_cart_sym),
      and reports: Hermiticity and the per-row acoustic-sum-rule residual of the raw rebuild in the pattern basis
      (meaningful for one-mode irreps, as in KDP_a/b/c), defined as in the 19 Nov forensics
      (analysis2.py; every row must be at the level of the fresh rows of the original runs: max 1.8e-3 (KDP_a),
      1.4e-3 (KDP_b) Ry/bohr^2; recovered rows had medians 1.05 and 1457), the difference between the rebuild and the
      matrix written to the dynG, eps_inf and Z* in the dynG against tensors.xml (and against a preserved fresh
      tensors.xml and/or the values printed by the original fresh segment), and the dynmat.x frequency range.
Units: force constants Ry/bohr^2, frequencies cm-1.
"""
import argparse
import glob
import json
import os
import re
import sys

import numpy as np

NUM = re.compile(r"\*{6,}|-?\d+\.\d+(?:[EeDd][-+]?\d+)?")


def read_dyng(fn):
    L = open(fn).read().splitlines()
    t = L[2].split()
    ntyp, nat, ibrav = int(t[0]), int(t[1]), int(t[2])
    i = 3
    at = None
    if ibrav == 0:
        at = np.array([[float(x) for x in L[i + 1 + k].split()] for k in range(3)])
        i += 4
    i += ntyp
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
    phi = np.full((3 * nat, 3 * nat), np.nan, complex)
    for _ in range(nat * nat):
        while not L[i].strip():
            i += 1
        na, nb = map(int, L[i].split())
        i += 1
        for r in range(3):
            tok = NUM.findall(L[i])
            i += 1
            for c in range(3):
                a, b = tok[2 * c], tok[2 * c + 1]
                if not a.startswith('*') and not b.startswith('*'):
                    phi[3 * (na - 1) + r, 3 * (nb - 1) + c] = float(a) + 1j * float(b)
    eps, zeu = None, None
    txt = '\n'.join(L)
    m = re.search(r'Dielectric Tensor:\s*\n((?:\s*\S+\s+\S+\s+\S+\s*\n){3})', txt)
    if m:
        eps = np.array([[float(x) for x in l.split()] for l in m.group(1).strip().splitlines()])
    blocks = re.findall(r'atom #\s*\d+\s*\n((?:\s*-?\d+\.\d+\s+-?\d+\.\d+\s+-?\d+\.\d+\s*\n){3})', txt)
    if blocks:
        zeu = np.array([[[float(x) for x in l.split()] for l in b.strip().splitlines()] for b in blocks[:nat]])
    return dict(nat=nat, phi=phi, eps=eps, zeu=zeu, at=at, tau=np.array(tau), ityp=ityp)


def find_symops(at, tau, ityp, tol=2e-4):
    """Space-group operations of the structure whose rotation is a signed permutation of the Cartesian axes
    (enough for the cubic and orthorhombic cells here), as (R, irt) with tau[irt[a]] = R tau[a] + t mod lattice.
    Same algorithm as the 19 Nov forensics (phforensics.py)."""
    import itertools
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
                irt, ok = [], True
                for a in range(len(tau)):
                    d = frac - (N @ frac[a] + t)
                    d -= np.round(d)
                    dist = np.linalg.norm(d @ A.T, axis=1)
                    j = int(np.argmin(dist))
                    if dist[j] > tol or ityp[j] != ityp[a]:
                        ok = False
                        break
                    irt.append(j)
                if ok:
                    ops.append((R, np.array(irt)))
                    break
    return ops


def symmetrize(phi, ops, nat):
    P = phi.reshape(nat, 3, nat, 3)
    out = np.zeros_like(P)
    for R, irt in ops:
        Q = P[np.ix_(irt, range(3), irt, range(3))]
        out += np.einsum('ki,akbl,lj->aibj', R, Q, R)
    return (out / len(ops)).reshape(3 * nat, 3 * nat)


def read_ir(fn):
    rows = []
    on = False
    for l in open(fn):
        if l.startswith('# mode'):
            on = True
            continue
        if on:
            p = l.split()
            if len(p) >= 3 and p[0].isdigit():
                rows.append([float(x) for x in p[1:]])
            elif rows:
                break
    return np.array(rows)


def xml_block(txt, tag):
    m = re.search(r'<%s[^>]*>(.*?)</%s>' % (re.escape(tag), re.escape(tag)), txt, re.S)
    return None if m is None else m.group(1)


def read_partial(fn, n3):
    v = np.array(xml_block(open(fn).read(), 'PARTIAL_DYN').split(), float)
    return (v[0::2] + 1j * v[1::2]).reshape((n3, n3), order='F')


def read_patterns(fn):
    txt = open(fn).read()
    nirr = int(xml_block(txt, 'NUMBER_IRR_REP'))
    cols, npert = [], []
    for irr in range(1, nirr + 1):
        rep = xml_block(txt, 'REPRESENTION.%d' % irr)
        npe = int(xml_block(rep, 'NUMBER_OF_PERTURBATIONS'))
        npert.append(npe)
        for ip in range(1, npe + 1):
            v = np.array(xml_block(xml_block(rep, 'PERTURBATION.%d' % ip), 'DISPLACEMENT_PATTERN').split(), float)
            cols.append(v[0::2] + 1j * v[1::2])
    return nirr, npert, np.array(cols).T


def read_tensors(fn, nat):
    txt = open(fn).read()
    eps = np.array(xml_block(txt, 'DIELECTRIC_CONSTANT').split(), float).reshape(3, 3, order='F')
    z = np.array(xml_block(txt, 'EFFECTIVE_CHARGES_EU').split(), float).reshape(3, 3, nat, order='F')
    return eps, np.transpose(z, (2, 0, 1))   # zstareu(jpol=E, icart=u, na) -> [na, E, u]


def printed_eps_zeu(fn):
    """eps_inf and Z* (without ASR) printed by a fresh ph.x segment."""
    txt = open(fn).read()
    m = re.search(r'Dielectric constant in cartesian axis\s*\n\s*\n((?:\s*\(.*\)\s*\n){3})', txt)
    eps = np.array([[float(x) for x in l.strip().strip('()').split()] for l in m.group(1).strip().splitlines()])
    part = txt.split('Effective charges (d Force / dE) in cartesian axis without acoustic sum rule applied')[1]
    part = part.split('Effective charges Sum')[0]
    rows = re.findall(r'E[xyz]\s+\(\s*(\S+)\s+(\S+)\s+(\S+)\s*\)', part)
    z = np.array(rows, float).reshape(-1, 3, 3)
    return eps, z


def stats(a, b):
    d = np.abs(a - b)
    return dict(max_abs=float(np.nanmax(d)), max_ref=float(np.nanmax(np.abs(b))),
                rel=float(np.nanmax(d) / max(np.nanmax(np.abs(b)), 1e-30)))


def cmd_compare(a):
    A, B = read_dyng(a.a), read_dyng(a.b)
    out = dict(phi=stats(A['phi'], B['phi']))
    if A['eps'] is not None and B['eps'] is not None:
        out['eps'] = stats(A['eps'], B['eps'])
    if A['zeu'] is not None and B['zeu'] is not None:
        out['zeu'] = stats(A['zeu'], B['zeu'])
    if a.ir:
        ia, ib = read_ir(a.ir[0]), read_ir(a.ir[1])
        out['freq_cm1'] = stats(ia[:, 0], ib[:, 0])
        out['ir'] = stats(ia[:, 2], ib[:, 2])
        out['freqs_a'] = [round(x, 2) for x in ia[:, 0]]
    return out


def cmd_partial(a):
    va = np.array(xml_block(open(a.a).read(), 'PARTIAL_DYN').split(), float)
    vb = np.array(xml_block(open(a.b).read(), 'PARTIAL_DYN').split(), float)
    return dict(n=int(va.size), max_abs=float(np.abs(va - vb).max()), max_ref=float(np.abs(vb).max()),
                rel=float(np.abs(va - vb).max() / np.abs(vb).max()))


def cmd_check(a):
    D = os.path.abspath(a.dir)
    ph = os.path.join(D, 'tmp', '_ph0', a.prefix + '.phsave')
    dyng = read_dyng(glob.glob(os.path.join(D, a.prefix + '.dynG'))[0])
    nat = dyng['nat']
    n3 = 3 * nat
    nirr, npert, u = read_patterns(os.path.join(ph, 'patterns.1.xml'))
    Dp = sum(read_partial(os.path.join(ph, f'dynmat.1.{k}.xml'), n3) for k in range(0, nirr + 1))
    phi = u @ Dp @ u.conj().T
    herm = float(np.abs(phi - phi.conj().T).max())
    # acoustic-sum residual per pattern row, as in the 19 Nov forensics (analysis2.py): |D_pat u^H t|, t = rigid
    # translations normalised by 1/sqrt(nat), max over the 3 directions
    t = np.zeros((n3, 3))
    for at in range(nat):
        for al in range(3):
            t[3 * at + al, al] = 1.0 / np.sqrt(nat)
    rowasr = np.abs(Dp @ (u.conj().T @ t)).max(axis=1)
    row_irr = np.repeat(np.arange(1, nirr + 1), npert)
    ph_h = 0.5 * (phi + phi.conj().T)
    # ph.x symmetrises the raw k-sum with the small group of q (symdyn_munu); with symmetry (more than identity and
    # time reversal) the raw rebuild must be symmetrised the same way before it is compared with the dynG
    nsym = None
    for fn in (os.path.join(D, 'ph_collect.out'),):
        if os.path.isfile(fn):
            m = re.search(r'(\d+) Sym\.Ops\.', open(fn).read())
            nsym = int(m.group(1)) if m else None
    ops = find_symops(dyng['at'], dyng['tau'], dyng['ityp']) if (nsym or 0) > 2 and dyng['at'] is not None else []
    ph_s = symmetrize(ph_h, ops, nat) if ops else ph_h
    Pc = ph_s.reshape(nat, 3, nat, 3)
    rowasr_c = np.abs(Pc.sum(axis=2)).max(axis=2).reshape(-1)
    out = dict(nat=nat, nirr=nirr, npert_max=int(max(npert)), phx_sym_ops=nsym, n_symops_used=len(ops),
               hermiticity_maxabs=herm, rowASR_max=float(rowasr.max()),
               rowASR_cart_sym_max=float(rowasr_c.max()), rowASR_cart_sym_median=float(np.median(rowasr_c)),
               rebuild_sym_vs_dynG=stats(ph_s, dyng['phi']),
               rowASR_median=float(np.median(rowasr)),
               rowASR_worst=[dict(irr=int(row_irr[i]), value=float(rowasr[i])) for i in np.argsort(-rowasr)[:6]],
               rebuild_vs_dynG=stats(ph_h, dyng['phi']), dynG_max_abs=float(np.nanmax(np.abs(dyng['phi']))),
               dynG_nan=int(np.isnan(dyng['phi']).sum()))
    try:
        eps_t, z_t = read_tensors(os.path.join(ph, 'tensors.xml'), nat)
    except (AttributeError, ValueError) as e:      # no EFFECTIVE_CHARGES_EU block (e.g. an lrpa/lnoloc tensors.xml)
        out['tensors_error'] = str(e)
        eps_t = z_t = None
    if eps_t is not None and dyng['eps'] is not None:
        out['eps_dynG_vs_tensors'] = stats(dyng['eps'], eps_t)
        out['zeu_dynG_vs_tensors'] = stats(dyng['zeu'], z_t)
    if a.fresh_tensors and eps_t is not None:
        e2, z2 = read_tensors(a.fresh_tensors, nat)
        out['eps_vs_fresh_tensors'] = stats(eps_t, e2)
        out['zeu_vs_fresh_tensors'] = stats(z_t, z2)
    if a.fresh_out and eps_t is not None:
        e3, z3 = printed_eps_zeu(a.fresh_out)
        out['eps_vs_fresh_printed'] = stats(eps_t, e3)
        out['zeu_vs_fresh_printed'] = stats(z_t, z3)
    irs = [x for x in (os.path.join(D, 'dynmat.out'),) if os.path.isfile(x)]
    if irs and read_ir(irs[0]).ndim == 2:
        ir = read_ir(irs[0])
        f = ir[:, 0]
        out['dynmat_freqs_cm1'] = [round(x, 1) for x in f]
        out['n_below_minus10'] = int((f < -10).sum())
        out['n_abs_below_10'] = int((np.abs(f) < 10).sum())
        out['max_freq'] = float(f.max())
    return out


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd', required=True)
    c = sub.add_parser('compare')
    c.add_argument('a')
    c.add_argument('b')
    c.add_argument('--ir', nargs=2)
    c.add_argument('--json')
    p = sub.add_parser('partial')
    p.add_argument('a')
    p.add_argument('b')
    p.add_argument('--json')
    k = sub.add_parser('check')
    k.add_argument('dir')
    k.add_argument('prefix')
    k.add_argument('--fresh-tensors')
    k.add_argument('--fresh-out')
    k.add_argument('--json')
    a = ap.parse_args()
    out = dict(compare=cmd_compare, partial=cmd_partial, check=cmd_check)[a.cmd](a)
    s = json.dumps(out, indent=1)
    print(s)
    if a.json:
        open(a.json, 'w').write(s + '\n')


if __name__ == '__main__':
    main()
