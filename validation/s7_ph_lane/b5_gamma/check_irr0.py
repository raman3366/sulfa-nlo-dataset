#!/usr/bin/env python3
"""Irrep-0 check of the first chunk (c01) of a fresh B5 Gamma-phonon set (standard library only; /usr/bin/python3 -I).

check_fresh.py (validation/ph_rescue_20261119) checks the solved irreps 1..N of a chunk, but not irrep 0: the
partial dynamical matrix of dynmat0 (ionic Ewald term d2ionq, US/PAW term dynmat_us, NLCC dynmatcc and the Grimme-D3
Hessian). In the rescue it was always taken from the original fresh segment. In B5 the c01 chunk (start_irr = 1, so
comp_irr(0) stays true: check_if_partial_dyn.f90 clears irrep 0 only for start_irr > 1) computes it, so this tool checks:

  check_irr0.py --out OUT --phsave DIR --hess HESS [--json F]
  PASS only if
   1. OUT reads the D3 Hessian ('Reading Grimme-D3 Hessian from file: <...>/<HESS basename>' and 'Grimme-D3 Hessian
      read') and does not compute one ('Computing d3hess.' absent);
   2. the clock report shows dynmat0 with 1 call (dynmat0_new ran in this run, not skipped as done);
   3. DIR/dynmat.1.0.xml exists, has DONE_IRR true, a PARTIAL_DYN block of (3 nat)^2 finite complex numbers that is not
      all zero (nat from DIR/patterns.1.xml), and was written after the run started (start time printed by ph.x;
      same rule as check_fresh.py);
   4. HESS exists (the file ph.x read; size, mtime and md5 are recorded, for the provenance of the D3 term).
Exit 0 on PASS, 1 on FAIL; the report is printed as JSON (and written to --json).
"""
import argparse
import datetime
import hashlib
import json
import math
import os
import re
import sys

MONTHS = dict(Jan=1, Feb=2, Mar=3, Apr=4, May=5, Jun=6, Jul=7, Aug=8, Sep=9, Oct=10, Nov=11, Dec=12)


def start_time(txt):
    """as check_fresh.py: the 'starts on' line of ph.x, in the local time zone of the machine (UTC on the VMs)"""
    m = re.search(r'starts on\s+(\d+)(\w{3})(\d{4}) at\s*(\d+):\s*(\d+):\s*(\d+)', txt)
    if not m:
        return None
    d, mon, y, H, M, S = m.groups()
    return datetime.datetime(int(y), MONTHS[mon], int(d), int(H), int(M), int(S)).timestamp()


def block(txt, tag):
    m = re.search(r'<%s[^>]*>(.*?)</%s>' % (re.escape(tag), re.escape(tag)), txt, re.S)
    return None if m is None else m.group(1)


def md5(fn):
    h = hashlib.md5()
    with open(fn, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--phsave', required=True)
    ap.add_argument('--hess', required=True)
    ap.add_argument('--json')
    a = ap.parse_args()
    txt = open(a.out, errors='replace').read()
    fails, info = [], {}
    hb = os.path.basename(a.hess)
    m = re.search(r'Reading Grimme-D3 Hessian from file:\s*(\S+)', txt)
    info['hessian_read_from'] = m.group(1) if m else None
    if not (m and os.path.basename(m.group(1)) == hb and 'Grimme-D3 Hessian read' in txt):
        fails.append(f'D3 Hessian {hb} not read (no "Reading Grimme-D3 Hessian from file: .../{hb}" + "Grimme-D3 Hessian read")')
    if 'Computing d3hess.' in txt:
        fails.append('ph.x computed a D3 Hessian itself (Computing d3hess.)')
    c = re.findall(r'^\s+dynmat0\s+:\s+[\d.hms ]+CPU\s+[\d.hms ]+WALL\s+\(\s*(\d+) calls\)', txt, re.M)
    info['dynmat0_calls'] = int(c[0]) if c else 0
    if info['dynmat0_calls'] != 1:
        fails.append(f"dynmat0 clock calls = {info['dynmat0_calls']} (expected 1)")
    if 'JOB DONE.' not in txt:
        fails.append('no JOB DONE.')
    pat = os.path.join(a.phsave, 'patterns.1.xml')
    fn = os.path.join(a.phsave, 'dynmat.1.0.xml')
    if not os.path.isfile(fn) or not os.path.isfile(pat):
        fails.append(f'missing {fn} or {pat}')
    else:
        p = open(pat).read()
        nirr = int(block(p, 'NUMBER_IRR_REP'))
        n3 = sum(int(block(block(p, 'REPRESENTION.%d' % i), 'NUMBER_OF_PERTURBATIONS')) for i in range(1, nirr + 1))
        x = open(fn).read()
        done = (block(x, 'DONE_IRR') or '').strip().lower() == 'true'
        v = [float(t) for t in (block(x, 'PARTIAL_DYN') or '').split()]
        t0 = start_time(txt)
        info.update(n3=n3, nirr=nirr, done_irr=done, n_values=len(v), finite=all(math.isfinite(t) for t in v),
                    max_abs=max((abs(t) for t in v), default=0.0), mtime=os.path.getmtime(fn), run_start=t0,
                    written_after_start=t0 is not None and os.path.getmtime(fn) >= t0 - 1, md5=md5(fn))
        if not done:
            fails.append('dynmat.1.0.xml: DONE_IRR not true')
        if len(v) != 2 * n3 * n3 or not info['finite'] or info['max_abs'] == 0.0:
            fails.append(f'dynmat.1.0.xml: {len(v)} values (need {2 * n3 * n3} finite, not all zero)')
        if not info['written_after_start']:
            fails.append('dynmat.1.0.xml was not written by this run (mtime before the ph.x start)')
    if os.path.exists(a.hess):
        st = os.stat(a.hess)
        info['hess'] = dict(path=os.path.realpath(a.hess), size=st.st_size, mtime=st.st_mtime, md5=md5(a.hess))
    else:
        fails.append(f'missing {a.hess}')
    rep = dict(mode='irr0', out=os.path.abspath(a.out), verdict='PASS' if not fails else 'FAIL', fails=fails, **info)
    s = json.dumps(rep, indent=1)
    print(s)
    if a.json:
        open(a.json, 'w').write(s + '\n')
    sys.exit(0 if not fails else 1)


if __name__ == '__main__':
    main()
