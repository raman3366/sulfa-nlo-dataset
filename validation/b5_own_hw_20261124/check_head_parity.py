#!/usr/bin/env python3
"""Cross-machine parity checks of the B5 own-hardware head runs against the s7 runs of record (standard library only;
/usr/bin/python3 -I on msi and piserver). validation/b5_own_hw_20261124/README.md section 3.

On own hardware the pw.x ground state and the D3 Hessian of each salt are recomputed from the inputs of record
(option b), instead of being copied from s7's stopped data disk. These checks make sure the new ground state is the same
physical state as the one the s7 E-field runs used, within numerical noise, before any ph.x hour is spent on it.

  check_head_parity.py scf --out OUT --ref REF [--json F]
      OUT = scf_ph.out of this machine, REF = s7's scf_ph.seg0.out (archive copy). PASS only if
       1. OUT has 'convergence has been achieved' and 'JOB DONE.';
       2. equal in OUT and REF: atoms per cell, Kohn-Sham states, k points, the 'N Sym. Ops.' line, the dense and
          smooth FFT dimensions and G-vector counts, the 'Sum' sticks line;
       3. |E_total - E_ref| <= 1e-5 Ry, |E_D3 - E_D3,ref| <= 1e-7 Ry, max |F - F_ref| <= 1e-5 Ry/bohr over all atoms
          (KDP_b, msi 2 ranks vs s7 4 ranks, 18 Nov: 0 Ry at the printed 1e-8 Ry, forces 1.7e-7 Ry/bohr).
  check_head_parity.py d3hess --out OUT --ref REF [--json F]
      OUT = d3hess.out of this machine, REF = s7's d3hess.seg0.out. PASS only if OUT has 'Writing Hessian on file' and
      'JOB DONE.', the same sequence of 'Displacement step' lines and the same number of |G(force)| values as REF, and
      max relative difference of the |G(force)| values <= 1e-6 (the D3 term depends on the geometry only). The
      |H(unit cell)| values are reported, not gated.
  check_head_parity.py eps --out OUT --ref REF [--json F]
      OUT = the B5 c01 output (fresh E-field part of this machine's chain), REF = s7's ph_eps_full.seg0.out (fresh
      E-field run of record on s7's ground state). PASS only if both print the dielectric tensor and the effective
      charges (without ASR) for the same number of atoms, max |eps - eps_ref| <= 1e-4 and max |Z* - Z*_ref| <= 1e-3 e.
Exit 0 on PASS, 1 on FAIL; the report is printed as JSON (and written to --json).
"""
import argparse
import json
import os
import re
import sys

TOL = dict(e_total_ry=1e-5, e_d3_ry=1e-7, force_ry_bohr=1e-5, g_rel=1e-6, eps=1e-4, zeu=1e-3)


def read(fn):
    return open(fn, errors='replace').read()


def first(pat, txt, flags=re.M):
    m = re.search(pat, txt, flags)
    return None if m is None else m.group(1).strip()


def scf_fields(txt):
    f = dict(nat=first(r'number of atoms/cell\s*=\s*(\d+)', txt),
             nbnd=first(r'number of Kohn-Sham states=\s*(\d+)', txt),
             nks=first(r'number of k points=\s*(\d+)', txt),
             symops=first(r'^\s*(\d+ Sym\. Ops\..*)$', txt),
             dense=first(r'Dense\s+grid:\s*(.+)$', txt), smooth=first(r'Smooth grid:\s*(.+)$', txt),
             sticks=first(r'^\s*Sum\s+(.+)$', txt))
    e = re.findall(r'^!\s+total energy\s+=\s+(-?[\d.]+)\s+Ry', txt, re.M)
    d3 = re.findall(r'DFT-D3 Dispersion\s+=\s+(-?[\d.]+)\s+Ry', txt)
    forces = []
    if 'Forces acting on atoms' in txt:
        blk = txt.split('Forces acting on atoms', 1)[1].split('Total force', 1)[0]
        forces = [tuple(float(x) for x in m) for m in
                  re.findall(r'atom\s+\d+\s+type\s+\d+\s+force =\s+(\S+)\s+(\S+)\s+(\S+)', blk)]
    it = first(r'convergence has been achieved in\s+(\d+) iterations', txt)
    return f, (float(e[-1]) if e else None), (float(d3[-1]) if d3 else None), forces, it


def cmd_scf(a, fails, info):
    t, r = read(a.out), read(a.ref)
    if 'convergence has been achieved' not in t or 'JOB DONE.' not in t:
        fails.append('OUT: no "convergence has been achieved" + JOB DONE.')
    fo, eo, do, Fo, io = scf_fields(t)
    fr, er, dr, Fr, ir = scf_fields(r)
    info.update(fields=fo, iterations=io, iterations_ref=ir, e_total=eo, e_total_ref=er, e_d3=do, e_d3_ref=dr)
    for k in fo:
        if fo[k] is None or fo[k] != fr[k]:
            fails.append(f'{k}: {fo[k]!r} != ref {fr[k]!r}')
    if eo is None or er is None or abs(eo - er) > TOL['e_total_ry']:
        fails.append(f"total energy {eo} vs ref {er} (tolerance {TOL['e_total_ry']} Ry)")
    if do is None or dr is None or abs(do - dr) > TOL['e_d3_ry']:
        fails.append(f"DFT-D3 dispersion {do} vs ref {dr} (tolerance {TOL['e_d3_ry']} Ry)")
    if not Fo or len(Fo) != len(Fr):
        fails.append(f'forces: {len(Fo)} atoms vs ref {len(Fr)}')
    else:
        dmax = max(abs(x - y) for p, q in zip(Fo, Fr) for x, y in zip(p, q))
        info['force_max_abs_diff'] = dmax
        if dmax > TOL['force_ry_bohr']:
            fails.append(f"max force difference {dmax:.3e} Ry/bohr > {TOL['force_ry_bohr']}")
    if eo is not None and er is not None:
        info['e_total_abs_diff'] = abs(eo - er)


def d3_fields(txt):
    steps = re.findall(r'Displacement step:\s+(\d+\s+\d+\s+-?\d+)', txt)
    g = [float(x) for x in re.findall(r'\|G\(force\)\|\s*=\s*(\S+)', txt)]
    h = [float(x) for x in re.findall(r'\|H\(unit cell\)\|\s*=\s*(\S+)', txt)]
    return [' '.join(s.split()) for s in steps], g, h


def cmd_d3hess(a, fails, info):
    t, r = read(a.out), read(a.ref)
    if 'Writing Hessian on file' not in t or 'JOB DONE.' not in t:
        fails.append('OUT: no "Writing Hessian on file" + JOB DONE.')
    so, go, ho = d3_fields(t)
    sr, gr, hr = d3_fields(r)
    info.update(displacement_steps=len(so), g_values=len(go), h_values=len(ho))
    if not so or so != sr:
        fails.append(f'displacement steps differ ({len(so)} vs ref {len(sr)})')
    if not go or len(go) != len(gr):
        fails.append(f'|G(force)| values: {len(go)} vs ref {len(gr)}')
    else:
        rel = max(abs(x - y) / max(abs(y), 1e-300) for x, y in zip(go, gr))
        info['g_max_rel_diff'] = rel
        if rel > TOL['g_rel']:
            fails.append(f"max relative |G(force)| difference {rel:.3e} > {TOL['g_rel']}")
    if ho and len(ho) == len(hr):
        info['h_max_abs_diff'] = max(abs(x - y) for x, y in zip(ho, hr))
        info['h_max_ref'] = max(abs(y) for y in hr)


def eps_zeu(txt):
    m = re.search(r'Dielectric constant in cartesian axis\s*\n\s*\n((?:\s*\(.*\)\s*\n){3})', txt)
    if m is None:
        return None, None
    eps = [[float(x) for x in l.strip().strip('()').split()] for l in m.group(1).strip().splitlines()]
    key = 'Effective charges (d Force / dE) in cartesian axis without acoustic sum rule applied'
    if key not in txt:
        return eps, None
    part = txt.split(key, 1)[1].split('Effective charges Sum', 1)[0]
    part = part.split('Effective charges (d Force / dE) in cartesian axis with asr', 1)[0]
    rows = re.findall(r'E[xyz]\s+\(\s*(\S+)\s+(\S+)\s+(\S+)\s*\)', part)
    return eps, [[float(x) for x in r] for r in rows]


def cmd_eps(a, fails, info):
    eo, zo = eps_zeu(read(a.out))
    er, zr = eps_zeu(read(a.ref))
    if eo is None or er is None:
        fails.append('dielectric tensor not printed in OUT or REF')
        return
    de = max(abs(x - y) for p, q in zip(eo, er) for x, y in zip(p, q))
    info.update(eps=eo, eps_ref=er, eps_max_abs_diff=de)
    if de > TOL['eps']:
        fails.append(f"max |eps - eps_ref| {de:.3e} > {TOL['eps']}")
    if zo is None or zr is None or not zo or len(zo) != len(zr):
        fails.append(f'effective charges: {0 if not zo else len(zo)} rows vs ref {0 if not zr else len(zr)}')
        return
    dz = max(abs(x - y) for p, q in zip(zo, zr) for x, y in zip(p, q))
    info.update(zeu_rows=len(zo), zeu_max_abs_diff=dz)
    if dz > TOL['zeu']:
        fails.append(f"max |Z* - Z*_ref| {dz:.3e} > {TOL['zeu']} e")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['scf', 'd3hess', 'eps'])
    ap.add_argument('--out', required=True)
    ap.add_argument('--ref', required=True)
    ap.add_argument('--json')
    a = ap.parse_args()
    fails, info = [], {}
    for p in (a.out, a.ref):
        if not os.path.isfile(p):
            fails.append(f'missing {p}')
    if not fails:
        dict(scf=cmd_scf, d3hess=cmd_d3hess, eps=cmd_eps)[a.mode](a, fails, info)
    rep = dict(mode=a.mode, out=os.path.abspath(a.out), ref=os.path.abspath(a.ref), tolerances=TOL,
               verdict='PASS' if not fails else 'FAIL', fails=fails, **info)
    s = json.dumps(rep, indent=1)
    print(s)
    if a.json:
        open(a.json, 'w').write(s + '\n')
    sys.exit(0 if not fails else 1)


if __name__ == '__main__':
    main()
