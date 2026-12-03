#!/usr/bin/env python3
"""Assemble the phsave of the ph.x collection run (standard library only; /usr/bin/python3 -I).

Run in the collection work folder after stage_rescue.sh (which copied the pw.x save and ph_collect.in):
  assemble_collect.py --prefix P --nirr N --patterns-md5 MD5
      --part DIR:A-B[:MD5LIST] [--part ...]     every irrep 0..N exactly once; irrep 0 and the irreps solved in
                                               fresh segments of the original run come from the original phsave
                                               (MD5LIST: md5 list checked file by file), the bad irreps from the
                                               phsave of the rescue chunk that solved them
      --flags-from DIR                         phsave of the rescue chunk that ran with epsil = .true.: gives
                                               control_ph.xml (epsil/trans/zeu flags of the collect input) and
                                               tensors.xml (eps_inf and Z* from a fresh solve_e + zstar_eu)
      [--tensors-from DIR[:MD5]]               optional other fresh tensors.xml (e.g. a preserved copy written by
                                               the original fresh segment); default: --flags-from
      --status-from DIR                        phsave whose status_run.xml (RECOVER_CODE 2, 20 or 30) is used
      [--check-patterns DIR ...]               further phsaves whose patterns.1.xml must have MD5 too
Writes tmp/_ph0/P.phsave/ (control_ph.xml, status_run.xml, patterns.1.xml, tensors.xml, dynmat.1.0..N.xml),
COLLECT_MANIFEST.json (source and md5 of every file) and ASSEMBLE_OK. Exit 0 on success, 1 on any failed check.
Source folders are only read.
"""
import argparse
import hashlib
import json
import os
import re
import shutil
import sys
import time


def md5(fn):
    return hashlib.md5(open(fn, 'rb').read()).hexdigest()


def tag(txt, t):
    m = re.search(r'<%s>\s*(.*?)\s*</%s>' % (t, t), txt, re.S)
    return None if m is None else m.group(1).strip()


def die(msg):
    print('FAIL: ' + msg)
    sys.exit(1)


def read_md5list(fn):
    d = {}
    for ln in open(fn):
        p = ln.split()
        if len(p) == 2:
            d[os.path.basename(p[1])] = p[0]
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--prefix', required=True)
    ap.add_argument('--nirr', type=int, required=True)
    ap.add_argument('--patterns-md5', required=True)
    ap.add_argument('--part', action='append', required=True)
    ap.add_argument('--flags-from', required=True)
    ap.add_argument('--tensors-from')
    ap.add_argument('--status-from', required=True)
    ap.add_argument('--check-patterns', nargs='*', default=[])
    a = ap.parse_args()
    if not os.path.isfile('STAGE_OK'):
        die('STAGE_OK missing: run stage_rescue.sh first (pw.x save + ph_collect.in)')
    dst = os.path.join('tmp', '_ph0', a.prefix + '.phsave')
    if os.path.exists(dst):
        if os.path.isfile('ASSEMBLE_OK'):
            os.remove('ASSEMBLE_OK')
        os.rename(dst, dst + '.stale.%d' % int(time.time()))
    src_of = {}
    md5ref = {}
    for p in a.part:
        f = p.split(':')
        d, rng = f[0], f[1]
        lo, hi = map(int, rng.split('-'))
        ref = read_md5list(f[2]) if len(f) > 2 and f[2] else None
        for k in range(lo, hi + 1):
            if k in src_of:
                die(f'irrep {k} given twice ({src_of[k]} and {d})')
            src_of[k] = d
            if ref is not None:
                key = f'dynmat.1.{k}.xml'
                if key not in ref:
                    die(f'{key} not in md5 list {f[2]}')
                md5ref[k] = ref[key]
    if sorted(src_of) != list(range(0, a.nirr + 1)):
        die(f'irreps covered {sorted(src_of)[:3]}..{sorted(src_of)[-3:]} (n={len(src_of)}), expected 0..{a.nirr}')
    # identical displacement patterns everywhere
    pat_dirs = sorted(set([a.flags_from, a.status_from] + a.check_patterns +
                          [d for d in set(src_of.values()) if os.path.exists(os.path.join(d, 'patterns.1.xml'))]))
    pat = {}
    for d in pat_dirs:
        h = md5(os.path.join(d, 'patterns.1.xml'))
        pat[d] = h
        if h != a.patterns_md5:
            die(f'{d}/patterns.1.xml md5 {h} != {a.patterns_md5}')
    # flags and tensors
    ctl = open(os.path.join(a.flags_from, 'control_ph.xml')).read()
    want = dict(DISPERSION_RUN='false', ELECTRIC_FIELD='true', PHONON_RUN='true', ELECTRON_PHONON='false',
                EFFECTIVE_CHARGE_EU='true', EFFECTIVE_CHARGE_PH='false', RAMAN_TENSOR='false',
                ELECTRO_OPTIC='false', FREQUENCY_DEP_POL='false')
    for k, v in want.items():
        if tag(ctl, k) != v:
            die(f'control_ph.xml from {a.flags_from}: {k}={tag(ctl, k)} (need {v})')
    tsrc = a.tensors_from or a.flags_from
    tmd5 = None
    if ':' in tsrc:
        tsrc, tmd5 = tsrc.split(':', 1)
    tfile = tsrc if tsrc.endswith('.xml') else os.path.join(tsrc, 'tensors.xml')
    if tmd5 and md5(tfile) != tmd5:
        die(f'{tfile} md5 {md5(tfile)} != {tmd5}')
    ten = open(tfile).read()
    for k in ('DONE_ELECTRIC_FIELD', 'DONE_EFFECTIVE_CHARGE_EU'):
        if tag(ten, k) != 'true':
            die(f'{tfile}: {k}={tag(ten, k)}')
    if tag(ten, 'DIELECTRIC_CONSTANT') is None or tag(ten, 'EFFECTIVE_CHARGES_EU') is None:
        die(f'{tfile}: no DIELECTRIC_CONSTANT / EFFECTIVE_CHARGES_EU')
    st = open(os.path.join(a.status_from, 'status_run.xml')).read()
    rc = int(tag(st, 'RECOVER_CODE'))
    if rc not in (2, 20, 30):
        die(f'status_run.xml from {a.status_from}: RECOVER_CODE {rc} (need 2, 20 or 30)')
    if os.path.exists(dst + '.partial'):           # left by an interrupted earlier attempt: keep it aside
        os.rename(dst + '.partial', dst + '.partial.stale.%d' % int(time.time()))
    os.makedirs(dst + '.partial')
    man = dict(prefix=a.prefix, nirr=a.nirr, assembled_at=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
               host=os.uname().nodename, patterns_md5=a.patterns_md5, patterns_checked=pat, files={})

    def put(src, name):
        out = os.path.join(dst + '.partial', name)
        shutil.copy2(src, out)
        h = md5(out)
        if h != md5(src):
            die(f'copy of {src} differs')
        man['files'][name] = dict(source=os.path.abspath(src), md5=h)
        return h

    put(os.path.join(a.flags_from, 'control_ph.xml'), 'control_ph.xml')
    put(tfile, 'tensors.xml')
    put(os.path.join(a.status_from, 'status_run.xml'), 'status_run.xml')
    put(os.path.join(a.flags_from, 'patterns.1.xml'), 'patterns.1.xml')
    for k in range(0, a.nirr + 1):
        name = f'dynmat.1.{k}.xml'
        src = os.path.join(src_of[k], name)
        if not os.path.isfile(src):
            die(f'missing {src}')
        if tag(open(src).read(), 'DONE_IRR') != 'true':
            die(f'{src}: DONE_IRR not true')
        h = put(src, name)
        if k in md5ref and h != md5ref[k]:
            die(f'{src}: md5 {h} != reference {md5ref[k]}')
        man['files'][name]['md5_reference_checked'] = k in md5ref
    os.rename(dst + '.partial', dst)
    json.dump(man, open('COLLECT_MANIFEST.json', 'w'), indent=1)
    open('ASSEMBLE_OK', 'w').write(f"{man['assembled_at']} {len(man['files'])} files\n")
    print(f"assembled {dst}: {len(man['files'])} files; RECOVER_CODE {rc}; patterns {a.patterns_md5}")


if __name__ == '__main__':
    main()
