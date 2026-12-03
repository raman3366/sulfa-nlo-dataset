#!/usr/bin/env python3
"""Post-run check of a QE 7.5 ph.x run (standard library only; runs with /usr/bin/python3 -I on msi and the VMs).

Mode 'fresh' (a rescue chunk, or ANY future ph.x job whose results are used):
  check_fresh.py fresh --out OUT --input IN --phsave DIR [--irr A B] [--epsil] [--patterns-md5 MD5] [--json F]
  PASS only if all of the following hold:
   1. the input has recover = .false. (or no recover key);
   2. OUT ends with JOB DONE. and has the clock report;
   3. no irrep is listed as 'modes -  Done' at start-up (nothing was taken from an earlier segment);
   4. the clock report shows dvanqq (1 call): int1/int2/int4/int5 were computed in this run (US/PAW);
   5. with --epsil: the clock report shows solve_e and zstar_eu, and the output prints the dielectric tensor and
      the effective charges; with --eps-only (lrpa / lnoloc runs, trans = .false.): solve_e ran and a dielectric
      tensor is printed (no Z* expected); with neither: no 'Electric Fields Calculation';
   6. with --irr A B: exactly irreps A..B were solved ('Representation # k' followed by 'Convergence has been
      achieved', no 'No convergence'), each once; their phsave files dynmat.1.k.xml exist, have DONE_IRR true and
      non-zero entries only in the rows of irrep k (pattern basis), and were written after the run started;
   7. with --patterns-md5: phsave/patterns.1.xml has that md5 (identical displacement patterns).
Mode 'collect' (the collection run, recover = .true., all irreps on file):
  check_fresh.py collect --out OUT --input IN --phsave DIR --nirr N [--json F]
  PASS only if: the input has recover = .true.; every irrep 1..N is listed as 'modes -  Done'; no
  'Representation #' was solved; no 'Electric Fields Calculation' and no solve_e/dvanqq clock; the dielectric
  tensor and the effective charges are printed; 'Diagonalizing the dynamical matrix' and JOB DONE. appear.
Exit code 0 on PASS, 1 on FAIL; the report is printed as JSON.
"""
import argparse
import datetime
import hashlib
import json
import os
import re
import sys

MONTHS = dict(Jan=1, Feb=2, Mar=3, Apr=4, May=5, Jun=6, Jul=7, Aug=8, Sep=9, Oct=10, Nov=11, Dec=12)


def clock_calls(txt, name):
    m = re.findall(r'^\s+%s\s+:\s+[\d.hms ]+CPU\s+[\d.hms ]+WALL\s+\(\s*(\d+) calls\)' % re.escape(name), txt, re.M)
    return int(m[0]) if m else 0


def recover_flag(inp):
    m = re.search(r'^\s*recover\s*=\s*\.(true|false|t|f)\.', open(inp).read(), re.I | re.M)
    return None if m is None else m.group(1).lower() in ('true', 't')


def start_time(txt):
    m = re.search(r'starts on\s+(\d+)(\w{3})(\d{4}) at\s*(\d+):\s*(\d+):\s*(\d+)', txt)
    if not m:
        return None
    d, mon, y, H, M, S = m.groups()
    return datetime.datetime(int(y), MONTHS[mon], int(d), int(H), int(M), int(S)).timestamp()


def xml_block(txt, tag):
    m = re.search(r'<%s[^>]*>(.*?)</%s>' % (re.escape(tag), re.escape(tag)), txt, re.S)
    return None if m is None else m.group(1)


def patterns_npert(fn):
    txt = open(fn).read()
    nirr = int(xml_block(txt, 'NUMBER_IRR_REP'))
    return [int(xml_block(xml_block(txt, 'REPRESENTION.%d' % i), 'NUMBER_OF_PERTURBATIONS'))
            for i in range(1, nirr + 1)]


def partial_rows(fn, n3):
    txt = open(fn).read()
    done = xml_block(txt, 'DONE_IRR').strip().lower() == 'true'
    v = [float(x) for x in xml_block(txt, 'PARTIAL_DYN').split()]
    if len(v) != 2 * n3 * n3:
        return done, None
    rows = set()
    for k in range(n3 * n3):          # Fortran column-major: element (i, j) at k = i + n3*j
        if v[2 * k] != 0.0 or v[2 * k + 1] != 0.0:
            rows.add(k % n3)
    return done, rows


def solved_irreps(txt):
    solved, cur, bad = [], None, []
    for ln in txt.splitlines():
        m = re.search(r'Representation #\s*(\d+) mode', ln)
        if m:
            cur = int(m.group(1))
        elif 'No convergence has been achieved' in ln:
            bad.append(cur)
        elif 'Convergence has been achieved' in ln and cur is not None:
            solved.append(cur)
            cur = None
    return solved, bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['fresh', 'collect'])
    ap.add_argument('--out', required=True)
    ap.add_argument('--input', required=True)
    ap.add_argument('--phsave', required=True)
    ap.add_argument('--irr', nargs=2, type=int)
    ap.add_argument('--nirr', type=int)
    ap.add_argument('--epsil', action='store_true')
    ap.add_argument('--eps-only', action='store_true')
    ap.add_argument('--patterns-md5')
    ap.add_argument('--json')
    a = ap.parse_args()
    txt = open(a.out, errors='replace').read()
    fails, info = [], {}
    rec = recover_flag(a.input)
    done_listed = [int(x) for x in re.findall(r'Representation\s+(\d+)\s+\d+ modes?\s+-\s+Done\s*$', txt, re.M)]
    solved, bad = solved_irreps(txt)
    info.update(recover=rec, done_listed=len(done_listed), solved=solved, no_convergence=bad,
                dvanqq_calls=clock_calls(txt, 'dvanqq'), solve_e_calls=clock_calls(txt, 'solve_e'),
                zstar_eu_calls=clock_calls(txt, 'zstar_eu'), job_done='JOB DONE.' in txt)
    if 'JOB DONE.' not in txt:
        fails.append('no JOB DONE.')
    if 'PHONON       :' not in txt:
        fails.append('no clock report (run did not end normally)')
    has_e = 'Electric Fields Calculation' in txt
    eps_printed = re.search(r'dielectric constant in cartesian axis', txt, re.I) is not None
    zeu_printed = 'Effective charges (d Force / dE) in cartesian axis' in txt
    if a.mode == 'fresh':
        if rec:
            fails.append('input has recover = .true.')
        if done_listed:
            fails.append(f'{len(done_listed)} irreps listed as Done at start-up (taken from an earlier segment)')
        if info['dvanqq_calls'] != 1:
            fails.append(f"dvanqq clock calls = {info['dvanqq_calls']} (expected 1: int1/int2 computed in this run)")
        if a.epsil:
            if not (info['solve_e_calls'] >= 1 and info['zstar_eu_calls'] >= 1 and eps_printed and zeu_printed):
                fails.append('electric-field part (solve_e, zstar_eu, eps, Z*) not complete in this run')
        elif a.eps_only:
            if not (info['solve_e_calls'] >= 1 and eps_printed):
                fails.append('electric-field part (solve_e, dielectric tensor) not complete in this run')
        elif has_e:
            fails.append('electric-field calculation ran although neither --epsil nor --eps-only was given')
        if bad:
            fails.append(f'no convergence for irreps {bad}')
        if a.irr:
            want = list(range(a.irr[0], a.irr[1] + 1))
            if sorted(solved) != want:
                fails.append(f'solved irreps {solved} != {a.irr[0]}..{a.irr[1]}')
            pat = os.path.join(a.phsave, 'patterns.1.xml')
            npert = patterns_npert(pat)
            n3 = sum(npert)
            t0 = start_time(txt)
            files = {}
            for k in want:
                fn = os.path.join(a.phsave, f'dynmat.1.{k}.xml')
                if not os.path.exists(fn):
                    fails.append(f'missing {fn}')
                    continue
                done, rows = partial_rows(fn, n3)
                i0 = sum(npert[:k - 1])
                own = set(range(i0, i0 + npert[k - 1]))
                ok_rows = rows is not None and rows <= own and len(rows) > 0
                fresh_t = t0 is None or os.path.getmtime(fn) >= t0 - 1
                files[k] = dict(done=done, rows_ok=ok_rows, written_after_start=fresh_t,
                                md5=hashlib.md5(open(fn, 'rb').read()).hexdigest())
                if not (done and ok_rows and fresh_t):
                    fails.append(f'dynmat.1.{k}.xml: done={done} rows_ok={ok_rows} written_after_start={fresh_t}')
            info['partials'] = files
        if a.patterns_md5:
            got = hashlib.md5(open(os.path.join(a.phsave, 'patterns.1.xml'), 'rb').read()).hexdigest()
            info['patterns_md5'] = got
            if got != a.patterns_md5:
                fails.append(f'patterns.1.xml md5 {got} != {a.patterns_md5}')
    else:
        if rec is not True:
            fails.append('collect input does not have recover = .true.')
        if a.nirr is None or sorted(done_listed) != list(range(1, a.nirr + 1)):
            fails.append(f'irreps listed as Done: {len(done_listed)} (expected 1..{a.nirr})')
        if solved or re.search(r'Representation #\s*\d+ mode', txt):
            fails.append(f'collect run solved irreps {solved}')
        if has_e or info['solve_e_calls'] or info['dvanqq_calls']:
            fails.append('collect run computed something (E-field or dvanqq)')
        if not (eps_printed and zeu_printed):
            fails.append('dielectric tensor / effective charges not printed (tensors.xml not read?)')
        if 'Diagonalizing the dynamical matrix' not in txt:
            fails.append('no Diagonalizing the dynamical matrix')
    rep = dict(mode=a.mode, out=os.path.abspath(a.out), verdict='PASS' if not fails else 'FAIL', fails=fails, **info)
    s = json.dumps(rep, indent=1)
    print(s)
    if a.json:
        open(a.json, 'w').write(s + '\n')
    sys.exit(0 if not fails else 1)


if __name__ == '__main__':
    main()
