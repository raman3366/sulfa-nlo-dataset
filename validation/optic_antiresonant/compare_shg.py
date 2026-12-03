#!/usr/bin/env python3
"""Compare SHG outputs of several ABINIT optic runs, any set of components (generalises compare_kdpc.py; same reading,
interpolation and d = chi/2 convention), plus linear combinations of d (e.g. the KDP tetragonal-frame d36_t of KDP_a).

usage: python3 compare_shg.py --comp NAME=ijk [...] [--combo NAME=c1*COMP1,c2*COMP2,...] [--frame TEXT]
                              LABEL=DIR:ROOT:KIND [...] [--ref LABEL] [--json OUT]
  KIND = nlin    -> ROOT_000i_000j_000k-ChiTotRe.out / -ChiTotIm.out      (nlinopt, nonlin_comp)
  KIND = nonlin2 -> ROOT_000i_000j_000k-ChiSHGTotRe.out / -ChiSHGTotIm.out (nonlinopt, nonlin2_comp)
  --comp  'd15 (xxz)=113': component name and its optic indices (x=1, y=2, z=3 of the calculation frame)
  --combo 'd36_t=0.5*d31 (zxx),-0.5*d32 (zyy)': complex d of a combination of --comp names (exact linear algebra:
          a rotated tensor element is a fixed linear combination of the calculation-frame elements)
Column 1 = hbar*omega of the fundamental (eV), column 3 = chi(2)(-2w;w,w) in pm/V (both routines write the same
format, m_optic_tools.F90 of ABINIT 10.0.3; the nonlin2 header 'Chi(-w,w,0)' is a mislabel: the code uses the
(wmn - 2w) and (wmn - w) SHG denominators). d = chi/2. Values at 1064 and 1550 nm by linear interpolation on the omega
grid (as scripts/optic_analysis.py); 'static' = the first grid point (lowest omega, 0.008163 eV here)."""
import json, os, sys
HC = 1239.84198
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
    ref, js, frame, runs, comps, combos = None, None, '', [], {}, {}
    it = iter(argv)
    for a in it:
        if a == '--ref': ref = next(it)
        elif a == '--json': js = next(it)
        elif a == '--frame': frame = next(it)
        elif a == '--comp':
            n, ijk = next(it).split('=')
            comps[n] = tuple(int(x) for x in ijk)
        elif a == '--combo':
            n, terms = next(it).split('=', 1)
            combos[n] = [(float(t.split('*', 1)[0]), t.split('*', 1)[1]) for t in terms.split(',')]
            assert all(c in comps for _, c in combos[n]), terms
        else:
            lab, spec = a.split('=', 1); d, root, kind = spec.split(':'); runs.append((lab, d, root, kind))
    res = {}
    for lab, d, root, kind in runs:
        r = {cn: values(d, root, kind, c) for cn, c in comps.items()}
        for cb, terms in combos.items():
            if any(r[c] is None for _, c in terms):
                r[cb] = None
                continue
            r[cb] = {p: dict(E=r[terms[0][1]][p]['E'], d=sum(w * r[c][p]['d'] for w, c in terms)) for p, _ in POINTS}
        res[lab] = r
    print(__doc__.split('usage')[0].strip())
    if frame:
        print('Frame: ' + frame)
    for cb, terms in combos.items():
        print('combination %s = %s' % (cb, ' '.join('%+g*%s' % (w, c) for w, c in terms)))
    for cn in list(comps) + list(combos):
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
                    s += ' x%.4f' % (dd.real / res[ref][cn][p]['d'].real)
                cells.append('%28s' % s)
            print('%-34s' % lab + ''.join(cells))
    if js:
        conv = lambda z: [z.real, z.imag]
        meta = dict(frame=frame, comps={k: list(v) for k, v in comps.items()}, combos=combos,
                    runs={lab: dict(dir=d, root=root, kind=kind) for lab, d, root, kind in runs})
        out = {lab: {cn: ({p: dict(E_eV=x['E'], d_pm_V=conv(x['d'])) for p, x in v.items()} if v else None)
                     for cn, v in r.items()} for lab, r in res.items()}
        out['_meta'] = meta
        json.dump(out, open(js, 'w'), indent=1)


if __name__ == '__main__':
    main(sys.argv[1:])
