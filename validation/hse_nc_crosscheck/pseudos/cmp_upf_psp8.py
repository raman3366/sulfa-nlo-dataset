#!/usr/bin/env python3
"""Compare a PseudoDojo ONCVPSP UPF (v2) with the psp8 of the same element.

Checks: generation input (all lines except comments and the psfile token), header
(z_valence, lmax, nproj per l, core correction, functional), and the numerical data on
the common radial grid: local potential (UPF Ry vs psp8 Ha), KB projectors (combination
invariant sum_ij beta_i D_ij beta_j per l, compared on the grid), model core charge and
valence density where both files carry them.
Usage: cmp_upf_psp8.py UPF PSP8 [--json out.json]
"""
import json
import re
import sys

import numpy as np


def parse_psp8(path):
    lines = open(path).read().splitlines()
    title = lines[0]
    zatom, zion, pspd = lines[1].split()[:3]
    pspcod, pspxc, lmax, lloc, mmax, r2well = [int(float(x)) for x in lines[2].split()[:6]]
    rchrg, fchrg, qchrg = [float(x.replace('D', 'E')) for x in lines[3].split()[:3]]
    nproj = [int(x) for x in lines[4].split()[:5]]
    ext = int(lines[5].split()[0])
    i = 6
    proj = {}
    ekb = {}
    for l in range(lmax + 1):
        if nproj[l] == 0:
            continue
        hdr = lines[i].replace('D', 'E').split()
        assert int(hdr[0]) == l, (path, l, hdr)
        ekb[l] = np.array([float(x) for x in hdr[1:1 + nproj[l]]])
        i += 1
        rows = np.array([[float(x) for x in lines[i + k].replace('D', 'E').split()[1:]] for k in range(mmax)])
        r = rows[:, 0]
        proj[l] = rows[:, 1:1 + nproj[l]]
        i += mmax
    vloc = None
    if lloc > lmax:
        assert int(lines[i].split()[0]) == lloc
        i += 1
        rows = np.array([[float(x) for x in lines[i + k].replace('D', 'E').split()[1:]] for k in range(mmax)])
        r = rows[:, 0]
        vloc = rows[:, 1]
        i += mmax
    rhoc = None
    if fchrg > 0:
        rows = np.array([[float(x) for x in lines[i + k].replace('D', 'E').split()[1:]] for k in range(mmax)])
        rhoc = rows[:, 1]
        i += mmax
    rhov = None
    if ext in (1, 3):
        rows = np.array([[float(x) for x in lines[i + k].replace('D', 'E').split()[1:]] for k in range(mmax)])
        rhov = rows[:, 1]
        i += mmax
    txt = '\n'.join(lines)
    m = re.search(r'<INPUT>(.*?)</INPUT>', txt, re.S)
    inp = m.group(1) if m else ''
    ver = re.search(r'scalar-relativistic version (\S+ \S+)', inp)
    return dict(title=title, zatom=float(zatom), zion=float(zion), pspd=pspd, pspcod=pspcod, pspxc=pspxc,
                lmax=lmax, lloc=lloc, mmax=mmax, rchrg=rchrg, fchrg=fchrg, nproj=nproj, ext=ext, r=r,
                proj=proj, ekb=ekb, vloc=vloc, rhoc=rhoc, rhov=rhov, input=inp,
                code=(ver.group(1) if ver else title.split()[1]))


def _arr(txt, tag):
    m = re.search(r'<%s\b([^>]*)>(.*?)</%s>' % (re.escape(tag), re.escape(tag)), txt, re.S)
    if not m:
        return None, None
    return m.group(1), np.array([float(x) for x in m.group(2).split()])


def parse_upf(path):
    txt = open(path).read()
    hm = re.search(r'<PP_HEADER(.*?)/>', txt, re.S)
    hdr = dict(re.findall(r'(\w+)="([^"]*)"', hm.group(1)))
    _, r = _arr(txt, 'PP_R')
    _, vloc = _arr(txt, 'PP_LOCAL')
    nb = int(hdr['number_of_proj'])
    betas = []
    for j in range(1, nb + 1):
        attrs, b = _arr(txt, 'PP_BETA.%d' % j)
        a = dict(re.findall(r'(\w+)="\s*([^"]*?)\s*"', attrs))
        betas.append((int(a['angular_momentum']), b))
    _, dij = _arr(txt, 'PP_DIJ')
    dij = dij.reshape(nb, nb)
    _, rhoc = _arr(txt, 'PP_NLCC')
    _, rhoat = _arr(txt, 'PP_RHOATOM')
    m = re.search(r'<PP_INPUTFILE>(.*?)</PP_INPUTFILE>', txt, re.S)
    inp = m.group(1) if m else ''
    ver = re.search(r'scalar-relativistic version (\S+ \S+)', txt)
    return dict(hdr=hdr, r=r, vloc=vloc, betas=betas, dij=dij, rhoc=rhoc, rhoat=rhoat, input=inp,
                code=(ver.group(1) if ver else ''))


def input_lines(inp):
    out = []
    for ln in inp.splitlines():
        s = ln.strip()
        if not s or s.startswith('#'):
            continue
        toks = s.split()
        out.append(toks)
    # first data line: atsym z nc nv iexc psfile -> drop psfile
    if out:
        out[0] = out[0][:5]
    return out


def relmax(a, b):
    a = np.asarray(a)
    b = np.asarray(b)
    den = np.max(np.abs(b))
    return float(np.max(np.abs(a - b)) / den) if den > 0 else float(np.max(np.abs(a - b)))


def main():
    upf_path, psp_path = sys.argv[1], sys.argv[2]
    out_json = sys.argv[sys.argv.index('--json') + 1] if '--json' in sys.argv else None
    p = parse_psp8(psp_path)
    u = parse_upf(upf_path)
    res = dict(upf=upf_path, psp8=psp_path)
    res['code_psp8'] = p['code']
    res['code_upf'] = u['code']
    res['pspd_psp8'] = p['pspd']
    res['date_upf'] = u['hdr'].get('date')
    il_p, il_u = input_lines(p['input']), input_lines(u['input'])
    res['input_identical_except_psfile'] = (il_p == il_u)
    if il_p != il_u:
        res['input_diff'] = [(a, b) for a, b in zip(il_p, il_u) if a != b] + \
            ([('len', len(il_p), len(il_u))] if len(il_p) != len(il_u) else [])
    h = u['hdr']
    res['z_valence'] = (p['zion'], float(h['z_valence']))
    res['functional_upf'] = h['functional'].strip()
    res['pspxc_psp8'] = p['pspxc']
    res['core_correction'] = (p['fchrg'] > 0, h['core_correction'].strip())
    nproj_u = [sum(1 for l, _ in u['betas'] if l == ll) for ll in range(p['lmax'] + 1)]
    res['nproj'] = (p['nproj'][:p['lmax'] + 1], nproj_u)
    res['lmax'] = (p['lmax'], int(h['l_max']))
    res['mesh'] = (p['mmax'], int(h['mesh_size']))
    n = p['mmax']
    ru = u['r'][:n]
    res['grid_maxdiff'] = float(np.max(np.abs(ru - p['r'])))
    # local potential: UPF in Ry, psp8 in Ha
    res['vloc_relmax'] = relmax(u['vloc'][:n] / 2.0, p['vloc'])
    # tail of UPF vloc beyond psp8 grid: should be -2 zion / r (Ry)
    rt = u['r'][n:]
    vt = u['vloc'][n:]
    res['vloc_tail_coulomb_relmax'] = float(np.max(np.abs(vt + 2 * p['zion'] / rt) / (2 * p['zion'] / rt))) if len(rt) else None
    # nonlocal: compare the kernel K_l(r,r') = sum_ij beta_i(r) D_ij beta_j(r') per l, diagonal r=r'
    nl = {}
    for l in range(p['lmax'] + 1):
        if p['nproj'][l] == 0:
            continue
        idx = [k for k, (ll, _) in enumerate(u['betas']) if ll == l]
        B = np.array([u['betas'][k][1][:n] for k in idx])  # r*beta, Ry units in D
        D = u['dij'][np.ix_(idx, idx)]
        Ku = (B.T @ D @ B)  # Ry
        P = p['proj'][l].T
        Kp = (P.T @ np.diag(p['ekb'][l]) @ P)  # Ha
        nl[l] = dict(kernel_relmax=relmax(Ku / 2.0, Kp),
                     beta_tail_max=float(np.max(np.abs(np.array([u['betas'][k][1][n:] for k in idx])))) if len(u['r']) > n else 0.0)
    res['nonlocal'] = nl
    if p['rhoc'] is not None and u['rhoc'] is not None:
        # psp8 model core is 4 pi r^2 rho? ABINIT psp8: rhoc(r) (not times 4pi r^2); UPF PP_NLCC rho_c(r)
        a, b = u['rhoc'][:n], p['rhoc']
        # try both conventions
        c1 = relmax(a, b)
        c2 = relmax(a * 4 * np.pi, b)
        res['nlcc_relmax'] = min(c1, c2)
        res['nlcc_convention'] = 'same' if c1 <= c2 else 'psp8 = 4 pi x upf'
    if p['rhov'] is not None and u['rhoat'] is not None:
        r = p['r']
        a = u['rhoat'][:n]
        b = p['rhov']
        cands = {'same': relmax(a, b), 'upf=4pi r^2 psp8': relmax(a, 4 * np.pi * r ** 2 * b),
                 'upf=r^2 psp8': relmax(a, r ** 2 * b)}
        k = min(cands, key=cands.get)
        res['rhoval_relmax'] = cands[k]
        res['rhoval_convention'] = k
    print(json.dumps(res, indent=1, default=str))
    if out_json:
        json.dump(res, open(out_json, 'w'), indent=1, default=str)


if __name__ == '__main__':
    main()
