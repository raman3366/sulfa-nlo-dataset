#!/usr/bin/env python3
"""Write the ph.x inputs of a QE 7.5 Gamma-phonon rescue from the input of record (ph_gamma.in).

Usage:
  make_rescue_inputs.py --src systems/<ID>/04_phonons/ph_gamma.in --out DIR --label ID \
                        --chunk TAG:START:LAST:EPSIL [--chunk ...]
    EPSIL is T or F: T recomputes the electric-field part (eps_inf, Z*) in that chunk.

Writes into DIR:
  ph_rescue_<TAG>.in  fresh run (recover = .false.) of irreps START..LAST only (start_irr/last_irr);
  ph_collect.in       the collection run: the input of record + recover = .true. (it must solve no irrep);
  inputs.json         chunk table and md5 of every file written and of the source.
Only &inputph keys are touched: max_seconds, recover, start_irr, last_irr and epsil are removed from the source
and set here; everything else (prefix, outdir, fildyn, tr2_ph, trans, dftd3_hess, the q point) is kept verbatim.
max_seconds is not set in the rescue inputs (QE default, 1e7 s): a chunk is never stopped by ph.x itself, and a
chunk that does not finish is rerun fresh (never recovered).
"""
import argparse
import hashlib
import json
import os
import re

DROP = {'max_seconds', 'recover', 'start_irr', 'last_irr', 'epsil'}


def md5(path):
    return hashlib.md5(open(path, 'rb').read()).hexdigest()


def split_input(txt):
    lines = txt.splitlines()
    title = lines[0]
    i0 = next(i for i, l in enumerate(lines) if l.strip().lower().startswith('&inputph'))
    i1 = next(i for i in range(i0 + 1, len(lines)) if lines[i].strip() == '/')
    body = lines[i0 + 1:i1]
    tail = lines[i1 + 1:]
    keys = {}
    for l in body:
        m = re.match(r'\s*([A-Za-z_0-9]+)\s*=', l)
        if not m:
            raise SystemExit(f'cannot parse &inputph line: {l!r}')
        keys[m.group(1).lower()] = l
    return title, body, tail, keys


def build(title, body, tail, extra):
    kept = [l for l in body if re.match(r'\s*([A-Za-z_0-9]+)', l).group(1).lower() not in DROP]
    out = [title, '&inputph'] + kept + ['  %s = %s' % kv for kv in extra] + ['/'] + tail
    return '\n'.join(out) + '\n'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--src', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--label', required=True)
    ap.add_argument('--chunk', action='append', required=True)
    a = ap.parse_args()
    txt = open(a.src).read()
    title, body, tail, keys = split_input(txt)
    for k in ('trans', 'epsil', 'prefix', 'outdir', 'fildyn'):
        if k not in keys:
            raise SystemExit(f'{a.src}: &inputph has no {k}')
    if '.true.' not in keys['trans'].lower() or '.true.' not in keys['epsil'].lower():
        raise SystemExit('the input of record must have trans = .true. and epsil = .true.')
    if [l.strip() for l in tail if l.strip()] != ['0.0 0.0 0.0']:
        raise SystemExit('only a Gamma-point input is handled')
    os.makedirs(a.out, exist_ok=True)
    rec = dict(source=os.path.abspath(a.src), source_md5=md5(a.src), label=a.label, chunks=[], files={})
    seen = set()
    for c in a.chunk:
        tag, s, l, e = c.split(':')
        s, l = int(s), int(l)
        if not (1 <= s <= l) or e not in ('T', 'F'):
            raise SystemExit(f'bad chunk {c!r}')
        ir = set(range(s, l + 1))
        if ir & seen:
            raise SystemExit(f'chunk {c!r} overlaps another chunk')
        seen |= ir
        eps = '.true.' if e == 'T' else '.false.'
        t = f'{a.label} ph rescue {tag}: fresh irreps {s}-{l} (recover=.false.)'
        fn = os.path.join(a.out, f'ph_rescue_{tag}.in')
        open(fn, 'w').write(build(t, body, tail, [('epsil', eps), ('start_irr', s), ('last_irr', l),
                                                   ('recover', '.false.')]))
        rec['chunks'].append(dict(tag=tag, start_irr=s, last_irr=l, epsil=e == 'T', input=os.path.basename(fn)))
        rec['files'][os.path.basename(fn)] = md5(fn)
    if sum(ch['epsil'] for ch in rec['chunks']) != 1:
        raise SystemExit('exactly one chunk must recompute the electric field (EPSIL = T): it provides the '
                         'control_ph.xml (epsil/trans/zeu flags) and tensors.xml of the collection run')
    fn = os.path.join(a.out, 'ph_collect.in')
    t = f'{a.label} ph rescue collect: recover=.true., all irreps on file, none solved'
    open(fn, 'w').write(build(t, body, tail, [(k, re.sub(r'^\s*\w+\s*=\s*', '', keys[k]).strip())
                                             for k in ('epsil',)] + [('recover', '.true.')]))
    rec['files']['ph_collect.in'] = md5(fn)
    json.dump(rec, open(os.path.join(a.out, 'inputs.json'), 'w'), indent=1)
    print(json.dumps(rec, indent=1))


if __name__ == '__main__':
    main()
