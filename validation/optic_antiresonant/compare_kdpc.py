#!/usr/bin/env python3
"""Compare SHG outputs of several ABINIT optic runs for the KDP_c components xyz (d14) and zxy (d36).

usage: python3 compare_kdpc.py LABEL=DIR:ROOT:KIND [...] [--ref LABEL] [--json OUT]
  KIND = nlin    -> ROOT_000i_000j_000k-ChiTotRe.out / -ChiTotIm.out      (nlinopt, nonlin_comp)
  KIND = nonlin2 -> ROOT_000i_000j_000k-ChiSHGTotRe.out / -ChiSHGTotIm.out (nonlinopt, nonlin2_comp)
Column 1 = hbar*omega of the fundamental (eV), column 3 = chi(2)(-2w;w,w) in pm/V (both routines write the same
format, m_optic_tools.F90 of ABINIT 10.0.3; the nonlin2 header text 'Chi(-w,w,0)' is a mislabel: the code uses the
(wmn - 2w) and (wmn - w) SHG denominators). d = chi/2. Values at 1064 and 1550 nm by linear interpolation on the
omega grid (as scripts/optic_analysis.py); 'static' = the first grid point (lowest omega, 0.008163 eV here).
Frame: calculation frame of KDP_c_midH = tetragonal frame (x || a, y || b, z || c)."""
import json, math, os, sys
HC = 1239.84198
COMPS = {'xyz (d14)': (1, 2, 3), 'zxy (d36)': (3, 1, 2)}
POINTS = [('static', None), ('1550 nm', HC / 1550.0), ('1064 nm', HC / 1064.0)]

def load(path):
    rows = [[float(x) for x in l.split()] for l in open(path) if l.strip() and not l.lstrip().startswith('#')]
    return [r[0] for r in rows], [r[2] for r in rows]

def interp(E, y, e0):
    for i in range(len(E) - 1):
        if E[i] <= e0 <= E[i + 1]:
            t = (e0 - E[i]) / (E[i + 1] - E[i])
            return y[i] + t * (y[i + 1] - y[i])
    return None

def values(d, root, kind, c):
    suf = {'nlin': ('ChiTotRe', 'ChiTotIm'), 'nonlin2': ('ChiSHGTotRe', 'ChiSHGTotIm')}[kind]
    stem = os.path.join(d, '%s_%04d_%04d_%04d-' % ((root,) + c))
    if not os.path.isfile(stem + suf[0] + '.out'):
        return None
    E, re_ = load(stem + suf[0] + '.out')
    Ei, im_ = load(stem + suf[1] + '.out') if os.path.isfile(stem + suf[1] + '.out') else (E, [0.0] * len(E))
    assert Ei == E, stem
    out = {}
    for name, e0 in POINTS:
        if e0 is None:
            out[name] = dict(E=E[0], d=complex(re_[0], im_[0]) / 2)
        else:
            out[name] = dict(E=e0, d=complex(interp(E, re_, e0), interp(E, im_, e0)) / 2)
    return out

def main(argv):
    ref, js, runs = None, None, []
    it = iter(argv)
    for a in it:
        if a == '--ref': ref = next(it)
        elif a == '--json': js = next(it)
        else:
            lab, spec = a.split('=', 1); d, root, kind = spec.split(':'); runs.append((lab, d, root, kind))
    res = {}
    for lab, d, root, kind in runs:
        res[lab] = {cn: values(d, root, kind, c) for cn, c in COMPS.items()}
    print(__doc__.split('usage')[0].strip())
    for cn in COMPS:
        print('\n== %s, d in pm/V (Re + i Im)%s' % (cn, ', ratio = Re d / Re d(%s)' % ref if ref else ''))
        print('%-34s' % 'run' + ''.join('%28s' % p for p, _ in POINTS))
        for lab, *_ in runs:
            v = res[lab][cn]
            if v is None:
                print('%-34s  (not computed)' % lab); continue
            cells = []
            for p, _ in POINTS:
                dd = v[p]['d']; s = '%8.4f%+.1ei' % (dd.real, dd.imag)
                if ref and res[ref][cn] is not None:
                    r = dd.real / res[ref][cn][p]['d'].real; s += ' x%.4f' % r
                cells.append('%28s' % s)
            print('%-34s' % lab + ''.join(cells))
    if js:
        conv = lambda z: [z.real, z.imag]
        json.dump({lab: {cn: ({p: dict(E_eV=x['E'], d_pm_V=conv(x['d'])) for p, x in v.items()} if v else None)
                         for cn, v in r.items()} for lab, r in res.items()}, open(js, 'w'), indent=1)

if __name__ == '__main__':
    main(sys.argv[1:])
