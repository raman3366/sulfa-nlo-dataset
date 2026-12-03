#!/usr/bin/env python3
"""Per-segment timing of a QE 7.5 ph.x Gamma run, read from its .out file (no other input).

Usage: ph_timing.py OUT [OUT ...] [--json FILE]

For each file it reports
  - recover: whether the segment restarted from a phsave (an irrep listed as 'modes -  Done' at start-up);
  - setup_s: CPU time at the first 'PHONON : ... CPU' line (read + phq_setup + phq_init, incl. dynmat0/D3 when done);
  - efield: CPU time at the last E-field iteration, E-field iteration count;
  - per irrep solved in this segment: SCF iterations and CPU duration. The duration of irrep k is the CPU time of its
    last iteration minus that of the preceding solved irrep; for the first irrep of a segment it is
    (t_last - t_first_iter) + (t_second_iter - t_first_iter), i.e. its own SCF without the work done before it
    (zstar_eu after the E-field, set-up), which is reported separately as pre_first_irrep_s;
  - last_cpu_s: the last 'total cpu time' in the file; stopped: 'Maximum CPU time exceeded' seen.
CPU times are ph.x's own 'total cpu time' of rank 0. Despite its label, QE 7.5 prints wall time there (verifier,
19 Nov: KDP_a seg1 ends at 28008.2 s = the 7h46m WALL of its clock report, whose CPU is 7h34m; KDP_b seg0 28051.1 s
vs GNU time 7:47:32), so the *_s / cpu_s values below are wall seconds.
"""
import json
import re
import sys

ITER = re.compile(r'iter #\s*(\d+) total cpu time :\s*([\d.]+) secs')
REP = re.compile(r'Representation #\s*(\d+) mode')
PHON = re.compile(r'PHONON\s*:\s*(.+?)CPU')


def cpu_to_s(txt):
    s = 0.0
    for val, unit in re.findall(r'([\d.]+)\s*([hms])', txt):
        s += float(val) * {'h': 3600, 'm': 60, 's': 1}[unit]
    return s


def parse(fn):
    res = dict(file=fn, recover=False, stopped=False, job_done=False, setup_s=None, efield_iters=0,
               efield_end_s=None, irreps=[], pre_first_irrep_s=None, last_cpu_s=None)
    mode, cur, iters = None, None, []
    prev_end = None
    lines = open(fn, errors='replace').read().splitlines()
    for ln in lines:
        if re.search(r'modes -\s+Done\s*$', ln):      # an irrep taken from a previous segment's phsave
            res['recover'] = True
        if 'Maximum CPU time exceeded' in ln:
            res['stopped'] = True
        if 'JOB DONE.' in ln:
            res['job_done'] = True
        m = PHON.search(ln)
        if m and res['setup_s'] is None:
            res['setup_s'] = cpu_to_s(m.group(1))
        if 'Electric Fields Calculation' in ln:
            mode = 'E'
            iters = []
            continue
        if 'End of electric fields calculation' in ln:
            res['efield_iters'] = len(iters)
            res['efield_end_s'] = iters[-1][1] if iters else None
            prev_end = res['efield_end_s']
            mode = None
            continue
        m = REP.search(ln)
        if m:
            mode, cur, iters = 'P', int(m.group(1)), []
            continue
        m = ITER.search(ln)
        if m:
            t = float(m.group(2))
            iters.append((int(m.group(1)), t))
            res['last_cpu_s'] = t
            continue
        if 'Convergence has been achieved' in ln and mode == 'P' and iters:
            t_last = iters[-1][1]
            if not res['irreps']:
                own = (t_last - iters[0][1]) + ((iters[1][1] - iters[0][1]) if len(iters) > 1 else 0.0)
                res['pre_first_irrep_s'] = (t_last - own) - (prev_end if prev_end is not None else 0.0)
            else:
                own = t_last - prev_end
            res['irreps'].append(dict(irr=cur, iters=len(iters), cpu_s=round(own, 1), end_s=t_last))
            prev_end = t_last
            mode = None
    return res


def summary(r):
    d = [x['cpu_s'] for x in r['irreps']]
    out = dict(file=r['file'], recover=r['recover'], stopped=r['stopped'], job_done=r['job_done'],
               setup_s=r['setup_s'], efield_iters=r['efield_iters'], efield_end_s=r['efield_end_s'],
               pre_first_irrep_s=None if r['pre_first_irrep_s'] is None else round(r['pre_first_irrep_s'], 1),
               n_irreps=len(d), irr_first=r['irreps'][0]['irr'] if d else None,
               irr_last=r['irreps'][-1]['irr'] if d else None, last_cpu_s=r['last_cpu_s'])
    if d:
        s = sorted(d)
        out.update(irrep_cpu_mean_s=round(sum(d) / len(d), 1), irrep_cpu_median_s=s[len(s) // 2],
                   irrep_cpu_min_s=s[0], irrep_cpu_max_s=s[-1],
                   iters_mean=round(sum(x['iters'] for x in r['irreps']) / len(d), 2))
    return out


if __name__ == '__main__':
    args = sys.argv[1:]
    js = None
    if '--json' in args:
        i = args.index('--json')
        js = args[i + 1]
        del args[i:i + 2]
    allres = []
    for fn in args:
        r = parse(fn)
        s = summary(r)
        allres.append(dict(summary=s, irreps=r['irreps']))
        print(json.dumps(s))
    if js:
        json.dump(allres, open(js, 'w'), indent=1)
