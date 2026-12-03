#!/usr/bin/env python3
"""B5 salt Gamma phonons (ph.x + D3, eps_inf, Z*) on OWN HARDWARE (msi + piserver, zero credit): the minimal-change
adaptation of validation/s7_ph_lane/b5_gamma/make_b5_jobs.py (Anantha, 24 Nov 2026: run B5 now on piserver + msi).
The procedure is the validation/ph_rescue_20261119 one with its tools UNCHANGED (stage_rescue.sh, check_fresh.py,
assemble_collect.py, make_rescue_inputs.py) plus b5_gamma/check_irr0.py; no ph.x run ever recovers except the collect
run that solves nothing. Prepared only: this script submits nothing and touches no machine.

  python3 -I make_b5_ownhw.py sizing
        sizing_ownhw.json: s7 per-system sizing (b5_gamma/sizing.json; SA_NO3 now MEASURED from its own s7
        ph_eps_full.seg0.out) times the per-machine time factors (README section 2).
  python3 -I make_b5_ownhw.py head [--machine M --systems A,B]
        inputs_record/<ID>/ (copies of the inputs of record, md5 = system_info.json), refs_s7/<ID>/ (archived s7 outputs
        used as parity references), jobs_head/<machine>/: <ID>-b5h_scf -> <ID>-b5h_d3hess -> <ID>-b5h_setcheck for
        the machine's systems (phase A: ground state + D3 Hessian recomputed on that machine, then the design patterns).
  python3 -I make_b5_ownhw.py build --machine M [--systems A,B] [--target-h 24] [--speed LO,HI,MAX] [--draft]
        phase B, after pull_design.sh M ID: inputs/<M>/<ID>/ (make_rescue_inputs.py, unchanged), jobs/<M>/ (+ ORDER.txt,
        MD5SUMS), CHUNKS_<M>.json/.md. Needs refs/<M>/<ID>_patterns.1.xml (the patterns pinned on M by <ID>-b5h_setcheck).
        --draft: review-only set from the s7 production patterns (refs_s7/<ID>/patterns.1.xml), patterns md5 PENDING ->
        jobs_draft/<M>/, inputs_draft/<M>/, CHUNKS_draft_<M>.*; never staged.
  python3 -I make_b5_ownhw.py check
        re-validates jobs_head/<M>/ and every jobs/<M>/ (runner normalize_job with M's config and capacity, MD5SUMS,
        pinned tool md5s = the Pi files, input md5s, collect = the chunks, no DRAFT job).
  python3 -I make_b5_ownhw.py selftest       offline tests on the Pi (python only, no QE)
  python3 -I make_b5_ownhw.py speed --system ID OUT [OUT ...]
        measured time factor of a machine vs s7 from finished chunk outputs (rebalancing rule, SUBMIT.md section 6).

Differences from the s7 lane (README section 4; each one listed there):
  1. head jobs per system on the target (pw.x scf_ph.in + d3hess.x d3hess.in of record, the s7 commands unchanged
     apart from the rank count), each followed by check_head_parity.py against the archived s7 outputs;
  2. the design patterns come from vm/ph_setcheck.sh (unchanged, md5 e11aab35, the tool that made the s7 references)
     run on THIS machine's ground state, pinned in /data/runs/<ID>/04_phonons_b5/design/; step 0 of every chunk
     compares with that file instead of the production phsave of the s7 eps runs (which do not exist on the target);
  3. <ID>-b5h_epscheck after c01: eps_inf/Z* of c01 vs the s7 ph_eps_full values (cross-machine gate); cNN depend on it;
  4. cores/ranks per machine (msi 2, piserver 4; d3hess.x/dynmat.x serial), chunk sizes/timeouts from the machine
     sizing, lane text in the notes.
Unchanged: the chunk/collect/dynmat commands, success_if, restart policy, cleanup, check_fresh/check_irr0/assemble.
"""
import argparse
import hashlib
import importlib.util
import json
import math
import os
import re
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True     # no __pycache__ in the repo folders this script imports from
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
RESCUE = os.path.join(REPO, 'validation', 'ph_rescue_20261119')
B5 = os.path.join(REPO, 'validation', 's7_ph_lane', 'b5_gamma')
B = '/data/runs/b5_gamma'                              # staged tools/inputs/refs/jobs on msi and piserver
TOOLS = f'{B}/tools'
ARCH = '/root/sulfa-nlo-archive/skdt3/s7/runs/{sid}/04_phonons_20261120'
SETCHECK_SRC = os.path.join(REPO, 'vm', 'ph_setcheck.sh')
SETCHECK_SECONDS = 1200
RESCUE_TOOLS = ('stage_rescue.sh', 'check_fresh.py', 'assemble_collect.py')
SYSTEMS = ('SA_NO3', 'SA_H2PO4', 'SA_ClO4')
RECORD = ('scf_ph.in', 'd3hess.in', 'ph_gamma.in', 'dynmat.in')
REFS = ('scf_ph.seg0.out', 'd3hess.seg0.out', 'ph_eps_full.seg0.out')
MACHINES = {
    'msi': dict(cfg='msi_sulfa-runner.json', capacity=2, systems=('SA_NO3', 'SA_ClO4'),
                lane='msi lane (own hardware, zero credit: i3-1115G4 2 cores, 7 GiB; x86-64 QE 7.5 h19104ac_2 = the '
                     'build of record; 2 ranks -nk 1)',
                speed=dict(lo=1.93, hi=2.23, max=2.60,
                           basis='measured, KDP_b scf_ph.in (md5 a48c0fe6) pw.x msi 2 ranks (probe 18 Nov) vs s7 4 ranks: '
                                 'electrons per SCF iteration 20.88/10.84 s = 1.93, h_psi per call 0.3073/0.1378 s = 2.23; '
                                 'max = 2.23 x 1.165 (sustained-load margin for the laptop, not measured)')),
    'piserver': dict(cfg='piserver_sulfa-runner.json', capacity=4, systems=('SA_H2PO4',),
                     lane='piserver lane (own hardware, zero credit: Raspberry Pi 5, 4 x Cortex-A76, 16 GB; ARM64 QE 7.5 '
                          'hc91ee90_1, build validation PASS 14 Nov; 4 ranks -nk 1)',
                     speed=dict(lo=2.5, hi=3.5, max=4.5,
                                basis='ESTIMATE (no same-input QE run on piserver): ABINIT optic per rank 2.0 x msi '
                                      '(optic1083/RESULT_piserver_arm64.md), msi core ~ s7 core (pw.x above), DGEMM 20.1 '
                                      'GFLOP/s on 4 cores (27 W stress test) for the ~35 % BLAS3 share of the s7 ph.x '
                                      'clock (calbec+s_psi+add_vuspsi); graphite ph.x 0.5 x msi is a small-cell upper bound')),
    # rit-hpc (added 25 Nov 2026; Anantha: free, night-only 19:00-07:00 IST). SA_ClO4 moves here from msi under the
    # rebalancing rule (README section 1 rule 1 / SUBMIT section 6: not started on msi; phase A redone here). Each job
    # uses 8 ranks (one socket holds 3 such lanes); the runner's capacity is 48 (rit-hpc_sulfa-runner.json), so up to 6
    # chunks run at once. validation/rit-hpc_20261125: build validation PASS (QE 7.5 h19104ac_2, md5 = msi).
    'rit-hpc': dict(cfg='rit-hpc_sulfa-runner.json', capacity=8, systems=('SA_ClO4',),
                    lane='rit-hpc lane (own hardware, zero credit: 2 x Xeon Gold 6240R, 48 cores, 187 GiB; x86-64 QE 7.5 '
                         'h19104ac_2 = the build of record, md5 = msi; build validation PASS 25 Nov; 8 ranks -nk 1 per '
                         'chunk, up to 6 chunks at once; night window 19:00-07:00 IST)',
                    speed=dict(lo=0.7, hi=1.0, max=1.3,
                               basis='ESTIMATE before phase A (replace with --speed from the measured head scf vs s7): '
                                     'Cascade Lake per core ~1.45-1.62 x slower than C2D (validation/n2_20261116), T2D ~ '
                                     'C2D per core assumed, 8 ranks vs s7 4 ranks at ~0.75-0.85 parallel efficiency')),
}


def md5(p):
    return hashlib.md5(open(p, 'rb').read()).hexdigest()


def tool_src(name):
    if name == 'check_irr0.py':
        return os.path.join(B5, name)
    if name == 'check_head_parity.py':
        return os.path.join(HERE, name)
    if name.startswith('ph_setcheck.'):
        return SETCHECK_SRC
    return os.path.join(RESCUE, name)


def setcheck_name():
    return f'ph_setcheck.{md5(SETCHECK_SRC)[:8]}.sh'      # as vm/s7_ph_lane.py setcheck_path(): named by its md5


def tool_md5(name):
    return md5(tool_src(name))


def guard(name):
    h = tool_md5(name)
    return f"[ \"$(md5sum < {TOOLS}/{name} | cut -d' ' -f1)\" = {h} ] || {{ echo '{TOOLS}/{name}: md5 is not {h}'; exit 4; }}"


def xml_block(txt, tag):
    m = re.search(r'<%s[^>]*>(.*?)</%s>' % (re.escape(tag), re.escape(tag)), txt, re.S)
    return None if m is None else m.group(1)


def read_patterns(fn):
    t = open(fn).read()
    nirr = int(xml_block(t, 'NUMBER_IRR_REP'))
    npert = [int(xml_block(xml_block(t, 'REPRESENTION.%d' % i), 'NUMBER_OF_PERTURBATIONS')) for i in range(1, nirr + 1)]
    return nirr, npert


def patterns(sid, machine, draft):
    s7 = os.path.join(HERE, 'refs_s7', sid, 'patterns.1.xml')
    s7nirr, s7npert = read_patterns(s7)
    if draft:
        return dict(file=os.path.relpath(s7, HERE), md5=None, nirr=s7nirr, npert=s7npert, assumed=True,
                    s7_md5=md5(s7), same_as_s7=None)
    fn = os.path.join(HERE, 'refs', machine, f'{sid}_patterns.1.xml')
    if not os.path.isfile(fn):
        raise SystemExit(f'{fn} missing: run pull_design.sh {machine} {sid} after {sid}-b5h_setcheck is done on '
                         f'{machine} (or --draft for a review-only set)')
    nirr, npert = read_patterns(fn)
    if (nirr, npert) != (s7nirr, s7npert):
        print(f'WARN {sid} on {machine}: {nirr} irreps / {sum(npert)} modes, multi-mode {[i + 1 for i, p in enumerate(npert) if p > 1]}'
              f' vs s7 {s7nirr} / {sum(s7npert)}, {[i + 1 for i, p in enumerate(s7npert) if p > 1]} (allowed: the grouping of '
              f'accidentally degenerate random-matrix eigenvalues may differ between builds; the chunks follow {machine})')
    return dict(file=os.path.relpath(fn, HERE), md5=md5(fn), nirr=nirr, npert=npert, assumed=False, s7_md5=md5(s7),
                same_as_s7=md5(fn) == md5(s7))


# ----------------------------------------------------------------------------- sizing
def cmd_sizing(a):
    sys.dont_write_bytecode = True
    sys.path.insert(0, B5)
    import sizing as S7                      # b5_gamma/sizing.py: measured() and its ph_timing import only
    base = json.load(open(os.path.join(B5, 'sizing.json')))
    r_lo, r_hi, r_mx = base['r_mean_lo'], base['r_mean_hi'], base['r_max']
    s7 = {}
    for sid in ('SA_H2PO4', 'SA_ClO4'):
        s7[sid] = {k: base['systems'][sid][k] for k in ('source', 'setup_s', 'T_E_s', 'zstar_eu_s', 'method')}
    no3 = S7.measured(os.path.join(ARCH.format(sid='SA_NO3'), 'ph_eps_full.seg0.out'))
    s7['SA_NO3'] = {k: no3[k] for k in ('source', 'setup_s', 'T_E_s', 'zstar_eu_s', 'method')}
    for sid, s in s7.items():
        third = s['T_E_s'] / 3.0
        s.update(t_mode_lo_s=round(r_lo * third, 1), t_mode_hi_s=round(r_hi * third, 1),
                 t_mode_max_s=round(r_mx * third, 1), efield_chunk_extra_s=round(s['T_E_s'] + s['zstar_eu_s'], 1))
    res = dict(made_by='validation/b5_own_hw_20261124/make_b5_ownhw.py sizing', kdp_ratios=dict(
        r_mean_lo=r_lo, r_mean_hi=r_hi, r_max=r_mx, source='validation/s7_ph_lane/b5_gamma/sizing.json'),
        s7=s7, machines={})
    for m, p in MACHINES.items():
        sp = p['speed']
        res['machines'][m] = dict(ranks=p['capacity'], factors=dict(lo=sp['lo'], hi=sp['hi'], max=sp['max']),
                                  basis=sp['basis'], systems={})
        for sid, s in s7.items():
            res['machines'][m]['systems'][sid] = dict(
                setup_s=dict(lo=round(s['setup_s'] * sp['lo'], 1), hi=round(s['setup_s'] * sp['hi'], 1),
                             max=round(s['setup_s'] * sp['max'], 1)),
                efield_extra_s=dict(lo=round(s['efield_chunk_extra_s'] * sp['lo'], 1),
                                    hi=round(s['efield_chunk_extra_s'] * sp['hi'], 1),
                                    max=round(s['efield_chunk_extra_s'] * sp['max'], 1)),
                t_mode_s=dict(lo=round(s['t_mode_lo_s'] * sp['lo'], 1), hi=round(s['t_mode_hi_s'] * sp['hi'], 1),
                              max=round(s['t_mode_max_s'] * sp['max'], 1)))
    json.dump(res, open(os.path.join(HERE, 'sizing_ownhw.json'), 'w'), indent=1)
    for sid, s in s7.items():
        print(f"s7 {sid:9s} {s['method']:28s} setup {s['setup_s']:6.0f} s T_E {s['T_E_s']:6.0f} s zstar {s['zstar_eu_s']:6.0f} s"
              f" per mode {s['t_mode_lo_s']:.0f} / {s['t_mode_hi_s']:.0f} / max {s['t_mode_max_s']:.0f} s")
    print('wrote sizing_ownhw.json')


def machine_sizing(machine, sid, speed=None):
    """this machine's sizing of one system; speed = {'lo','hi','max'} overrides the machine factors (build --speed,
    e.g. factors measured with 'speed' on finished chunks of the same machine)"""
    res = json.load(open(os.path.join(HERE, 'sizing_ownhw.json')))
    if not speed:
        return res['machines'][machine]['systems'][sid]
    s = res['s7'][sid]
    return dict(setup_s={k: round(s['setup_s'] * v, 1) for k, v in speed.items()},
                efield_extra_s={k: round(s['efield_chunk_extra_s'] * v, 1) for k, v in speed.items()},
                t_mode_s={k: round(s[f't_mode_{k}_s'] * v, 1) for k, v in speed.items()})


# ----------------------------------------------------------------------------- phase A: head jobs
def record_md5s(sid):
    info = json.load(open(os.path.join(REPO, 'systems', sid, 'system_info.json')))['files']
    out = {}
    for f in RECORD:
        h = md5(os.path.join(REPO, 'systems', sid, '04_phonons', f))
        if h != info[f'04_phonons/{f}']:
            raise SystemExit(f'{sid}: {f} md5 {h} != system_info.json {info[f"04_phonons/{f}"]}')
        out[f] = h
    return out


def pin_cmd(sid, rec_ph_md5):
    """The part of <ID>-b5h_setcheck after vm/ph_setcheck.sh: pin this machine's patterns as the design."""
    prefix = f'{sid}_ph'
    P = f'/data/runs/phE_probe/{sid}/setcheck_ph_gamma_seg$SULFA_SEGMENT'
    D = f'/data/runs/{sid}/04_phonons_b5/design'
    F = f'{P}/tmp/_ph0/{prefix}.phsave/patterns.1.xml'
    return (f"P={P}; D={D}; F={F}; "
            f"grep -q '^SETCHECK PASS' $P/setcheck.txt || {{ echo 'setcheck not PASS: nothing pinned'; exit 3; }}; "
            f"grep -q '^ph_gamma.in md5 {rec_ph_md5} ' $P/setcheck.txt || {{ echo 'setcheck input is not ph_gamma.in of record'; exit 4; }}; "
            f"[ -s $F ] || {{ echo \"no $F\"; exit 3; }}; h=$(md5sum < $F | cut -d' ' -f1); mkdir -p $D; "
            f"if [ -f $D/patterns.1.xml ]; then [ \"$(md5sum < $D/patterns.1.xml | cut -d' ' -f1)\" = \"$h\" ] || "
            f"{{ echo \"patterns md5 $h != the pinned $D/patterns.1.xml: not reproducible on this machine, stop\"; exit 5; }}; "
            f"else cp -f $F $D/patterns.1.xml.part && mv -f $D/patterns.1.xml.part $D/patterns.1.xml || exit 4; fi; "
            f"(cd $D && md5sum patterns.1.xml > patterns.md5) && "
            f"{{ echo \"pinned_utc=$(date -u +%FT%TZ) host=$(hostname) arch=$(uname -m) source=$F md5=$h\"; "
            f"grep -E '^SETCHECK|There are|Mode symmetry|FFT dimensions|measured peak' $P/setcheck.txt; }} > $D/DESIGN_SOURCE.txt && "
            f"find $P/tmp -type f ! -path '*/_ph0/{prefix}.phsave/*' -printf '%s %p\\n' > $P/CLEANUP_LIST.txt && "
            f"find $P/tmp -type f ! -path '*/_ph0/{prefix}.phsave/*' -delete && echo \"$h\" > $D/PIN_OK")


def head_jobs(sid, machine):
    m = MACHINES[machine]
    prefix = f'{sid}_ph'
    w = f'/data/runs/{sid}/04_phonons'
    R = f'{B}/inputs/{sid}/record'
    RF = f'{B}/refs_s7/{sid}'
    rec = record_md5s(sid)
    refs = {f: md5(os.path.join(HERE, 'refs_s7', sid, f)) for f in REFS}
    lane = m['lane']
    chk = ''.join(f"echo '{h}  {R}/{f}' | md5sum -c --quiet || exit 4; " for f, h in rec.items()) + \
          ''.join(f"echo '{h}  {RF}/{f}' | md5sum -c --quiet || exit 4; " for f, h in refs.items())
    stage = (f"if [ -d tmp ] && [ ! -f STAGE_HEAD_OK ]; then echo 'refused: {w}/tmp exists without STAGE_HEAD_OK "
             f"(not a B5 head folder)'; exit 3; fi; " + chk +
             f"cp -f {' '.join(f'{R}/{f}' for f in RECORD)} . || exit 4; " +
             ''.join(f"echo '{h}  {f}' | md5sum -c --quiet || exit 4; " for f, h in rec.items()) +
             f"{{ echo \"staged_utc=$(date -u +%FT%TZ) host=$(hostname) arch=$(uname -m) qe=$(ls $CONDA_PREFIX/conda-meta | "
             f"grep '^qe-' | head -n 1)\"; for f in {' '.join(RECORD)}; do echo \"$f $(md5sum < $f | cut -d' ' -f1)\"; done; }} "
             f"> STAGE_HEAD_OK")
    pw = ("/usr/bin/time -v -o scf_ph.seg$SULFA_SEGMENT.time $MPIRUN pw.x -nk 1 -in scf_ph.in > scf_ph.seg$SULFA_SEGMENT.out; "
          "rc=$?; cp -f scf_ph.seg$SULFA_SEGMENT.out scf_ph.out; exit $rc")
    pw_ok = "grep -q 'convergence has been achieved' scf_ph.seg$SULFA_SEGMENT.out && grep -q 'JOB DONE.' scf_ph.seg$SULFA_SEGMENT.out"
    par = lambda mode, out, ref, js: (f"{guard('check_head_parity.py')}; /usr/bin/python3 -I {TOOLS}/check_head_parity.py "
                                      f"{mode} --out {out} --ref {RF}/{ref} --json {js}")
    ok = lambda js: f"grep -q '\"verdict\": \"PASS\"' {js}"
    note0 = (f"{sid} B5 Gamma phonons on own hardware (validation/b5_own_hw_20261124; Anantha 24 Nov 2026), phase A: "
             f"ground state + D3 Hessian recomputed on this machine from the inputs of record (md5 = system_info.json), "
             f"parity-checked against the archived s7 runs; {lane}")
    cap = m['capacity']
    d3 = ("$MPIRUN d3hess.x < d3hess.in > d3hess.seg$SULFA_SEGMENT.out; rc=$?; cp -f d3hess.seg$SULFA_SEGMENT.out d3hess.out; "
          "exit $rc")
    sc = setcheck_name()
    jobs = [
        {"job_id": f"{sid}-b5h_scf", "env": "qe", "cores": cap, "ranks": cap, "threads": 1, "timeout_h": 6.0,
         "workdir": w, "depends_on": [], "commands": [stage, pw, par('scf', 'scf_ph.out', 'scf_ph.seg0.out', 'check_scf_parity.json')],
         "success_if": ["test -f STAGE_HEAD_OK", pw_ok, ok('check_scf_parity.json')],
         "qe": {"outdir": "tmp", "prefix": prefix}, "restartable": False, "rerun_on_interrupt": True,
         "note": note0 + f"; pw.x scf_ph.in (md5 {rec['scf_ph.in']}), the s7 ph_scf command with {cap} ranks, rerun fresh "
                         f"on interrupt (s7 7-12 min on 4 ranks); then check_head_parity.py scf vs s7 scf_ph.seg0.out "
                         f"(md5 {refs['scf_ph.seg0.out']})"},
        {"job_id": f"{sid}-b5h_d3hess", "env": "qe", "cores": 1, "ranks": 1, "threads": 1, "timeout_h": 3.0,
         "workdir": w, "depends_on": [f"{sid}-b5h_scf"],
         "commands": [d3, par('d3hess', 'd3hess.out', 'd3hess.seg0.out', 'check_d3hess_parity.json')],
         "success_if": ["grep -q 'JOB DONE.' d3hess.seg$SULFA_SEGMENT.out", ok('check_d3hess_parity.json')],
         "rerun_on_interrupt": True,
         "note": note0 + f"; d3hess.x d3hess.in (md5 {rec['d3hess.in']}), the s7 command (serial); then check_head_parity.py "
                         f"d3hess vs s7 d3hess.seg0.out (md5 {refs['d3hess.seg0.out']})"},
        {"job_id": f"{sid}-b5h_setcheck", "env": "qe", "cores": cap, "ranks": cap, "threads": 1, "timeout_h": 1.0,
         "workdir": w, "depends_on": [f"{sid}-b5h_d3hess"],
         "commands": [f"{guard(sc)}; bash {TOOLS}/{sc} {sid} ph_gamma.in {SETCHECK_SECONDS} 1 || exit $?; {pin_cmd(sid, rec['ph_gamma.in'])}"],
         "success_if": f"test -f /data/runs/{sid}/04_phonons_b5/design/PIN_OK", "restartable": False,
         "rerun_on_interrupt": True,
         "note": note0 + f"; vm/ph_setcheck.sh (md5 {tool_md5(sc)}, unchanged; the tool that made the s7 references) on "
                         f"ph_gamma.in of record for <= {SETCHECK_SECONDS} s on a scratch copy of this machine's SCF + D3 "
                         f"Hessian: FFT/symmetry set-up check, then this machine's patterns.1.xml is pinned as the design in "
                         f"/data/runs/{sid}/04_phonons_b5/design/ (a later rerun must reproduce its md5); scratch copy deleted "
                         f"(find -delete), phsave kept"},
    ]
    return jobs, rec, refs


def cmd_head(a):
    for sid in SYSTEMS:
        d = os.path.join(HERE, 'inputs_record', sid)
        os.makedirs(d, exist_ok=True)
        for f in RECORD:
            shutil.copy2(os.path.join(REPO, 'systems', sid, '04_phonons', f), os.path.join(d, f))
        write_md5s(d)
        r = os.path.join(HERE, 'refs_s7', sid)
        os.makedirs(r, exist_ok=True)
        arch = ARCH.format(sid=sid)
        amd5 = {l.split()[1]: l.split()[0] for l in open(os.path.join(arch, 'MD5SUMS')) if len(l.split()) == 2}
        for f in REFS:
            if md5(os.path.join(arch, f)) != amd5.get(f):
                raise SystemExit(f'{arch}/{f}: md5 differs from the archive MD5SUMS')
            shutil.copy2(os.path.join(arch, f), os.path.join(r, f))
        if not os.path.isfile(os.path.join(r, 'patterns.1.xml')):
            raise SystemExit(f'{r}/patterns.1.xml missing (the s7 production patterns; README section 7)')
        write_md5s(r)
    bad = 0
    # default: every machine with its assigned systems; --machine M --systems A,B (rebalancing, SUBMIT.md section 6):
    # only M's head set, for the given systems
    todo = {a.machine: [s for s in a.systems.split(',') if s]} if a.machine else \
        {m: list(p['systems']) for m, p in MACHINES.items()}
    for machine, systems in todo.items():
        jd = os.path.join(HERE, 'jobs_head', machine)
        if os.path.isdir(jd):
            shutil.rmtree(jd)
        os.makedirs(jd)
        jobs = []
        for sid in systems:
            jobs += head_jobs(sid, machine)[0]
        bad += validate(jobs, machine)
        for j in jobs:
            with open(os.path.join(jd, j['job_id'] + '.json'), 'w') as f:
                json.dump(j, f, indent=1)
                f.write('\n')
        open(os.path.join(jd, 'ORDER.txt'), 'w').write(''.join(j['job_id'] + '\n' for j in jobs))
        write_md5s(jd)
        print(f"head {machine}: {len(jobs)} jobs for {systems} -> {os.path.relpath(jd, REPO)}/")
    sys.exit(1 if bad else 0)


# ----------------------------------------------------------------------------- phase B: chunks, collect, dynmat
def split(npert, sz, target_h):
    """make_b5_jobs.split() unchanged, on this machine's 'hi' sizing."""
    tm = sz['t_mode_s']['hi']
    work = [p * tm for p in npert]
    total = sz['efield_extra_s']['hi'] + sum(work)
    n = max(2, math.ceil(total / (target_h * 3600 - sz['setup_s']['hi'])))
    bounds, acc, start = [], sz['efield_extra_s']['hi'], 1
    for i, w in enumerate(work, start=1):
        acc += w
        j = len(bounds) + 1
        if j < n and acc >= j * total / n - 0.5 * w and i < len(work):
            bounds.append((start, i))
            start = i + 1
    bounds.append((start, len(work)))
    return bounds


def estimate(npert, a, b, sz, eps):
    modes = sum(npert[a - 1:b])
    e = {lv: (sz['setup_s'][lv] + (sz['efield_extra_s'][lv] if eps else 0.0) + modes * sz['t_mode_s'][lv]) / 3600
         for lv in ('lo', 'hi', 'max')}
    return dict(modes=modes, lo_h=round(e['lo'], 2), hi_h=round(e['hi'], 2), max_h=round(e['max'], 2))


def phx(inp, extra_ok=None):
    """make_b5_jobs.phx() unchanged."""
    b = inp[:-3]
    cmd = (f"/usr/bin/time -v -o {b}.seg$SULFA_SEGMENT.time $MPIRUN ph.x -nk 1 -in {inp} > {b}.seg$SULFA_SEGMENT.out; "
           f"rc=$?; cp -f {b}.seg$SULFA_SEGMENT.out {b}.out; exit $rc")
    ok = (f"grep -q 'JOB DONE.' {b}.seg$SULFA_SEGMENT.out && ! grep -q -e 'stopped by user request' "
          f"-e 'Maximum CPU time exceeded' {b}.seg$SULFA_SEGMENT.out"
          + (f" && grep -q '{extra_ok}' {b}.seg$SULFA_SEGMENT.out" if extra_ok else ''))
    return cmd, ok


def system_jobs(sid, pat, sz, machine, target_h, draft):
    m = MACHINES[machine]
    cap = m['capacity']
    prefix = f'{sid}_ph'
    src04 = f'/data/runs/{sid}/04_phonons'
    base = f'/data/runs/{sid}/04_phonons_b5'
    rec = os.path.join(REPO, 'systems', sid, '04_phonons')
    record_md5s(sid)
    chunks = split(pat['npert'], sz, target_h)
    tags = [f'c{k:02d}' for k in range(1, len(chunks) + 1)]
    out_in = os.path.join(HERE, 'inputs_draft' if draft else 'inputs', machine, sid)
    if os.path.isdir(out_in):
        shutil.rmtree(out_in)
    args = [sys.executable, '-I', os.path.join(RESCUE, 'make_rescue_inputs.py'), '--src', os.path.join(rec, 'ph_gamma.in'),
            '--out', out_in, '--label', f'{sid} B5']
    for t, (a, b) in zip(tags, chunks):
        args += ['--chunk', f"{t}:{a}:{b}:{'T' if t == 'c01' else 'F'}"]
    subprocess.run(args, check=True, stdout=subprocess.DEVNULL)
    shutil.copy2(os.path.join(rec, 'dynmat.in'), os.path.join(out_in, 'dynmat.in'))
    inp = json.load(open(os.path.join(out_in, 'inputs.json')))
    inp['source'] = os.path.relpath(inp['source'], REPO)          # repo-relative (make_rescue_inputs writes abspath)
    json.dump(inp, open(os.path.join(out_in, 'inputs.json'), 'w'), indent=1)
    pmd5 = pat['md5'] or 'PATTERNS_MD5_PENDING'
    design = f'{base}/design/patterns.1.xml'
    pre = (f"echo '{pmd5}  {design}' | md5sum -c --quiet || {{ echo 'design patterns md5 {pmd5} != {design} "
           f"(pinned by {sid}-b5h_setcheck on this machine): regenerate the B5 jobs'; exit 4; }}")
    note0 = (f"{sid} B5 Gamma phonons on own hardware (validation/b5_own_hw_20261124; reports/PLAN_quality_novelty_2026-11-17.md "
             f"3.1, PLAN 6.4.2): fresh start_irr/last_irr chunks + collect + dynmat.x, the validation/ph_rescue_20261119 "
             f"procedure (QE 7.5 ph.x recover is never used: US/PAW recover bug); {pat['nirr']} irreps / {sum(pat['npert'])} "
             f"modes, patterns md5 {pmd5} (pinned on this machine by {sid}-b5h_setcheck); {m['lane']}"
             + ('; DRAFT (s7 patterns assumed, md5 pending): do not submit' if draft else ''))
    jobs, table = [], []
    for t, (a, b) in zip(tags, chunks):
        eps = t == 'c01'
        fin = f'ph_rescue_{t}.in'
        est = estimate(pat['npert'], a, b, sz, eps)
        tmo = float(max(6, math.ceil(1.5 * est['max_h'])))
        stage = f"{guard('stage_rescue.sh')}; {pre}; bash {TOOLS}/stage_rescue.sh {src04} {prefix} {B}/inputs/{sid}/{fin} {inp['files'][fin]}"
        run, run_ok = phx(fin)
        check = (f"{guard('check_fresh.py')}; /usr/bin/python3 -I {TOOLS}/check_fresh.py fresh --out ph_rescue_{t}.out "
                 f"--input {fin} --phsave tmp/_ph0/{prefix}.phsave --irr {a} {b}" + (' --epsil' if eps else '') +
                 f" --patterns-md5 {pmd5} --json check_{t}.json")
        ok_check = f"grep -q '\"verdict\": \"PASS\"' check_{t}.json"
        if eps:
            check += (f"; rc=$?; {guard('check_irr0.py')}; /usr/bin/python3 -I {TOOLS}/check_irr0.py --out ph_rescue_{t}.out "
                      f"--phsave tmp/_ph0/{prefix}.phsave --hess tmp/{prefix}.hess --json check_irr0.json || exit 1; exit $rc")
            ok_check += " && grep -q '\"verdict\": \"PASS\"' check_irr0.json"
        first = 0 if eps else a
        cleanup = (f"{ok_check} || {{ echo 'check not PASS: nothing deleted'; exit 4; }}; "
                   f"for k in $(seq {first} {b}); do md5sum tmp/_ph0/{prefix}.phsave/dynmat.1.$k.xml || exit 4; done > PARTIALS.md5; "
                   f"find tmp -type f ! -path 'tmp/_ph0/{prefix}.phsave/*' -printf '%s %p\\n' > CLEANUP_LIST.txt && "
                   f"find tmp -type f ! -path 'tmp/_ph0/{prefix}.phsave/*' -delete && "
                   f"echo \"$(date -u +%FT%TZ) deleted $(wc -l < CLEANUP_LIST.txt) scratch files, "
                   f"$(awk '{{s+=$1}} END {{print s}}' CLEANUP_LIST.txt) B; kept tmp/_ph0/{prefix}.phsave\" > CLEANUP_OK")
        jid = f'{sid}-b5_{t}'
        jobs.append({
            "job_id": jid, "env": "qe", "timeout_h": tmo, "workdir": f"{base}/{t}",
            "depends_on": [f'{sid}-b5h_setcheck'] if eps else [f'{sid}-b5h_epscheck'], "cores": cap, "ranks": cap,
            "threads": 1, "commands": [stage, run, check, cleanup],
            "success_if": ["test -f STAGE_OK", run_ok, ok_check, "test -f CLEANUP_OK"],
            "qe": {"outdir": "tmp", "prefix": prefix}, "restartable": False, "rerun_on_interrupt": True,
            "note": note0 + (f"; chunk {t}: fresh irreps {a}-{b} ({est['modes']} modes)"
                             + (" + irrep 0 (dynmat0, D3 Hessian) + epsil (eps_inf, Z*)" if eps else ", epsil=F")
                             + f"; input {fin} md5 {inp['files'][fin]}; est. {est['lo_h']}-{est['hi_h']} h wall "
                               f"(max-per-irrep bound {est['max_h']} h); timeout {tmo:g} h = 1.5 x the bound")})
        table.append(dict(job=jid, tag=t, irr=[a, b], epsil=eps, **est, timeout_h=tmo))
        if eps:
            ref = f'{B}/refs_s7/{sid}/ph_eps_full.seg0.out'
            rmd5 = md5(os.path.join(HERE, 'refs_s7', sid, 'ph_eps_full.seg0.out'))
            jobs.append({
                "job_id": f'{sid}-b5h_epscheck', "env": "qe", "timeout_h": 0.5, "workdir": f"{base}/{t}",
                "depends_on": [jid], "cores": 1, "ranks": 0, "threads": 1,
                "commands": [f"{guard('check_head_parity.py')}; echo '{rmd5}  {ref}' | md5sum -c --quiet || exit 4; "
                             f"/usr/bin/python3 -I {TOOLS}/check_head_parity.py eps --out ph_rescue_{t}.out --ref {ref} "
                             f"--json check_eps_parity.json"],
                "success_if": "grep -q '\"verdict\": \"PASS\"' check_eps_parity.json", "rerun_on_interrupt": True,
                "note": note0 + f"; cross-machine gate after c01: eps_inf and Z* (no ASR) printed by c01 vs s7's fresh "
                                f"ph_eps_full.seg0.out (md5 {rmd5}), |d eps| <= 1e-4, |d Z*| <= 1e-3 e "
                                f"(check_head_parity.py eps); every later chunk depends on it"})
    parts = []
    for t, (a, b) in zip(tags, chunks):
        lo = 0 if t == 'c01' else a
        parts.append(f"--part {base}/{t}/tmp/_ph0/{prefix}.phsave:{lo}-{b}:{base}/{t}/PARTIALS.md5")
    stage = f"{guard('stage_rescue.sh')}; bash {TOOLS}/stage_rescue.sh {src04} {prefix} {B}/inputs/{sid}/ph_collect.in {inp['files']['ph_collect.in']}"
    assemble = (f"{guard('assemble_collect.py')}; /usr/bin/python3 -I {TOOLS}/assemble_collect.py --prefix {prefix} "
                f"--nirr {pat['nirr']} --patterns-md5 {pmd5} " + ' '.join(parts) +
                f" --flags-from {base}/c01/tmp/_ph0/{prefix}.phsave --status-from {base}/{tags[-1]}/tmp/_ph0/{prefix}.phsave")
    run, run_ok = phx('ph_collect.in', 'Diagonalizing the dynamical matrix')
    check = (f"{guard('check_fresh.py')}; /usr/bin/python3 -I {TOOLS}/check_fresh.py collect --out ph_collect.out "
             f"--input ph_collect.in --phsave tmp/_ph0/{prefix}.phsave --nirr {pat['nirr']} --json check_collect.json")
    cid = f'{sid}-b5_collect'
    jobs.append({"job_id": cid, "env": "qe", "timeout_h": 2.0, "workdir": f"{base}/collect",
                 "depends_on": [j['job_id'] for j in jobs if re.fullmatch(re.escape(sid) + r'-b5_c\d\d', j['job_id'])],
                 "cores": cap, "ranks": cap, "threads": 1,
                 "commands": [stage, assemble, run, check],
                 "success_if": ["test -f STAGE_OK", "test -f ASSEMBLE_OK", run_ok,
                                "grep -q '\"verdict\": \"PASS\"' check_collect.json"],
                 "qe": {"outdir": "tmp", "prefix": prefix}, "restartable": False, "rerun_on_interrupt": True,
                 "note": note0 + f"; collection: phsave = irrep 0..{chunks[0][1]} of c01 + the other chunks' partials, "
                                 f"each md5-checked against its chunk's PARTIALS.md5; control_ph.xml and tensors.xml (eps_inf, "
                                 f"Z*) from c01; status_run.xml from {tags[-1]}; ph.x recover=.true. must solve no irrep "
                                 f"(check_fresh collect)"})
    did = f'{sid}-b5_dynmat'
    dmd5 = md5(os.path.join(out_in, 'dynmat.in'))
    jobs.append({"job_id": did, "env": "qe", "timeout_h": 1.0, "workdir": f"{base}/collect", "depends_on": [cid],
                 "cores": 1, "ranks": 1, "threads": 1,
                 "commands": [f"cp -f {B}/inputs/{sid}/dynmat.in dynmat.in && [ \"$(md5sum < dynmat.in | cut -d' ' -f1)\" "
                              f"= {dmd5} ] || exit 4; $MPIRUN dynmat.x < dynmat.in > dynmat.seg$SULFA_SEGMENT.out; rc=$?; "
                              f"cp -f dynmat.seg$SULFA_SEGMENT.out dynmat.out; exit $rc"],
                 "rerun_on_interrupt": True, "success_if": "grep -q 'JOB DONE.' dynmat.seg$SULFA_SEGMENT.out",
                 "note": note0 + f"; dynmat.x (asr='crystal') on the collected {prefix}.dynG; dynmat.in md5 {dmd5}"})
    return jobs, table, inp


def load_runner():
    spec = importlib.util.spec_from_file_location('sulfa_runner', os.path.join(REPO, 'vm', 'runner', 'sulfa_runner.py'))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def validate(jobs, machine, quiet=False):
    R = load_runner()
    m = MACHINES[machine]
    cfg = dict(R.DEFAULT_CONFIG)
    cfg.update(json.load(open(os.path.join(HERE, m['cfg']))))
    bad = 0
    rcap = cfg.get('capacity_cores') or m['capacity']     # runner capacity (rit-hpc 48: several 8-rank chunks at once)
    for j in jobs:
        try:
            n = R.normalize_job(json.loads(json.dumps(j)), j['job_id'], os.path.join(cfg['queue_dir'], j['job_id']), cfg,
                                rcap)
            whole = n['cores'] >= rcap
            if not quiet:
                print(f"VALID {machine} {j['job_id']}: {len(n['commands'])} commands, cores {n['cores']} ranks {n['ranks']} "
                      f"timeout {n['timeout_h']:g} h depends_on {n['depends_on']} MPIRUN '"
                      f"{R.mpirun_string(cfg['envs'][n['env']], n['ranks'], n['cores'], whole, n['threads'])}'")
        except R.JobError as e:
            bad += 1
            print(f"INVALID {machine} {j['job_id']}: {e}")
    return bad


def write_md5s(d):
    with open(os.path.join(d, 'MD5SUMS'), 'w') as f:
        for root, _, files in sorted(os.walk(d)):
            for fn in sorted(files):
                if fn == 'MD5SUMS':
                    continue
                p = os.path.join(root, fn)
                f.write(f'{md5(p)}  {os.path.relpath(p, d)}\n')


def cmd_build(a):
    machine = a.machine
    systems = [s for s in (a.systems or ','.join(MACHINES[machine]['systems'])).split(',') if s]
    speed = None
    if a.speed:
        lo, hi, mx = (float(x) for x in a.speed.split(','))
        if not 0 < lo <= hi <= mx:
            raise SystemExit('--speed LO,HI,MAX needs 0 < LO <= HI <= MAX')
        speed = dict(lo=lo, hi=hi, max=mx)
    sp = dict(MACHINES[machine]['speed'], **(dict(speed, basis='override --speed ' + a.speed) if speed else {}))
    tag = '_draft' if a.draft else ''
    jd = os.path.join(HERE, f'jobs{tag}', machine)
    if os.path.isdir(jd):
        shutil.rmtree(jd)
    os.makedirs(jd)
    all_jobs = []
    design = dict(made_by='validation/b5_own_hw_20261124/make_b5_ownhw.py', machine=machine, target_h=a.target_h,
                  draft=a.draft, speed=sp,
                  tools={n: tool_md5(n) for n in RESCUE_TOOLS + ('check_irr0.py', 'check_head_parity.py')},
                  runner_config=dict(file=MACHINES[machine]['cfg'], md5=md5(os.path.join(HERE, MACHINES[machine]['cfg']))),
                  systems={})
    for sid in systems:
        pat = patterns(sid, machine, a.draft)
        sz = machine_sizing(machine, sid, speed)
        jobs, table, inp = system_jobs(sid, pat, sz, machine, a.target_h, a.draft)
        all_jobs += jobs
        tot = {k: round(sum(r[k] for r in table), 1) for k in ('lo_h', 'hi_h', 'max_h')}
        design['systems'][sid] = dict(nirr=pat['nirr'], modes=sum(pat['npert']),
                                      multi_mode_irreps=[i + 1 for i, p in enumerate(pat['npert']) if p > 1],
                                      patterns=pat['file'], patterns_md5=pat['md5'], patterns_assumed=pat['assumed'],
                                      s7_patterns_md5=pat['s7_md5'], same_as_s7=pat['same_as_s7'],
                                      chunks=table, total_h=tot, inputs=inp['files'], input_of_record_md5=inp['source_md5'])
    bad = validate(all_jobs, machine)
    for j in all_jobs:
        with open(os.path.join(jd, j['job_id'] + '.json'), 'w') as f:
            json.dump(j, f, indent=1)
            f.write('\n')
    open(os.path.join(jd, 'ORDER.txt'), 'w').write(''.join(j['job_id'] + '\n' for j in all_jobs))
    write_md5s(jd)
    for s in systems:
        write_md5s(os.path.join(HERE, 'inputs_draft' if a.draft else 'inputs', machine, s))
    json.dump(design, open(os.path.join(HERE, f'CHUNKS{tag}_{machine}.json'), 'w'), indent=1)
    with open(os.path.join(HERE, f'CHUNKS{tag}_{machine}.md'), 'w') as f:
        f.write(f"# B5 chunk table, {machine}{' (DRAFT: s7 patterns assumed)' if a.draft else ''} (est.; make_b5_ownhw.py)\n\n"
                f"Wall on {machine} ({MACHINES[machine]['capacity']} ranks) = s7 sizing (b5_gamma/sizing.json; SA_NO3 measured "
                f"from its own s7 ph_eps_full) x time factor lo {sp['lo']} / hi {sp['hi']} / bound {sp['max']} ({sp['basis']}). "
                f"Low / high: low / high KDP mean irrep ratio; bound: the largest KDP irrep ratio for every irrep. Chunk "
                f"target {a.target_h:g} h at the high estimate.\n\n"
                "| Job | Irreps | Modes | eps | Est. wall (h) | Bound (h) | timeout_h |\n|---|---|---|---|---|---|---|\n")
        for sid in systems:
            for r in design['systems'][sid]['chunks']:
                f.write(f"| {r['job']} | {r['irr'][0]}-{r['irr'][1]}{' + 0' if r['epsil'] else ''} | {r['modes']} | "
                        f"{'yes' if r['epsil'] else ''} | {r['lo_h']}-{r['hi_h']} | {r['max_h']} | {r['timeout_h']:g} |\n")
            t = design['systems'][sid]['total_h']
            f.write(f"| **{sid} chunks** | 1-{design['systems'][sid]['nirr']} | {design['systems'][sid]['modes']} | | "
                    f"**{t['lo_h']}-{t['hi_h']}** | **{t['max_h']}** | |\n")
        g = {k: round(sum(design['systems'][s]['total_h'][k] for s in systems), 1) for k in ('lo_h', 'hi_h', 'max_h')}
        f.write(f"| **all on {machine}** | | | | **{g['lo_h']}-{g['hi_h']}** | **{g['max_h']}** | |\n\n"
                f"Plus per system: phase A (scf + d3hess + setcheck, est. 1-1.5 h), the eps check (seconds), collect + dynmat "
                f"(minutes).\n")
    print(f"{'DRAFT ' if a.draft else ''}build {machine}: {len(all_jobs)} jobs for {systems}, {len(all_jobs) - bad}/"
          f"{len(all_jobs)} VALID (runner normalize_job, {MACHINES[machine]['cfg']}, capacity {MACHINES[machine]['capacity']}); "
          f"wrote {os.path.relpath(jd, REPO)}/")
    sys.exit(1 if bad else 0)


# ----------------------------------------------------------------------------- check
def check_dir(jd, machine, phase, inputs_root):
    bad = 0
    r = subprocess.run(['md5sum', '-c', '--quiet', 'MD5SUMS'], cwd=jd)
    if r.returncode:
        print(f'{jd}/MD5SUMS: FAIL')
        return 1
    order = [l.strip() for l in open(os.path.join(jd, 'ORDER.txt')) if l.strip()]
    jobs = [json.load(open(os.path.join(jd, j + '.json'))) for j in order]
    bad += validate(jobs, machine, quiet=True)
    pins = 0
    for j in jobs:
        txt = ' '.join(j['commands'])
        if 'DRAFT' in j['note'] or 'PENDING' in txt:
            bad += 1
            print(f"DRAFT job in {os.path.relpath(jd, HERE)}: {j['job_id']}")
        for name, h in re.findall(r"md5sum < /data/runs/b5_gamma/tools/(\S+) \| cut -d' ' -f1\)\" = ([0-9a-f]{32})", txt):
            pins += 1
            if tool_md5(name) != h:
                bad += 1
                print(f"{j['job_id']}: pinned md5 of {name} {h} != Pi file {tool_md5(name)}")
        for path, h in re.findall(r'/data/runs/b5_gamma/inputs/(\S+?\.in) ([0-9a-f]{32})', txt):
            if md5(os.path.join(inputs_root, path)) != h:
                bad += 1
                print(f"{j['job_id']}: input {path} md5 differs from {h}")
        for h, path in re.findall(r"echo '([0-9a-f]{32})  /data/runs/b5_gamma/(inputs/[^/]+/record/\S+|refs_s7/\S+)'", txt):
            loc = path.replace('inputs/', 'inputs_record/', 1).replace('/record/', '/') if path.startswith('inputs/') else path
            if md5(os.path.join(HERE, loc)) != h:
                bad += 1
                print(f"{j['job_id']}: {path} md5 differs from {h}")
    if phase == 'B':
        byid = {j['job_id']: j for j in jobs}
        for sid in sorted({j['job_id'].split('-')[0] for j in jobs}):
            r = subprocess.run(['md5sum', '-c', '--quiet', 'MD5SUMS'], cwd=os.path.join(inputs_root, sid))
            bad += r.returncode != 0
            chunks = sorted(k for k in byid if re.fullmatch(re.escape(sid) + r'-b5_c\d\d', k))
            col = byid[f'{sid}-b5_collect']
            asm = col['commands'][1]
            nirr = int(re.search(r'--nirr (\d+)', asm).group(1))
            parts = re.findall(r'--part (\S+?):(\d+)-(\d+):(\S+)', asm)
            rng = [(int(lo), int(hi)) for _, lo, hi, _ in parts]
            okp = (len(parts) == len(chunks) and rng[0][0] == 0 and rng[-1][1] == nirr and
                   all(rng[i][1] + 1 == rng[i + 1][0] for i in range(len(rng) - 1)) and sorted(col['depends_on']) == chunks)
            for (d, lo, hi, mm), cid in zip(parts, chunks):
                wd = byid[cid]['workdir']
                ir = re.search(r'--irr (\d+) (\d+)', byid[cid]['commands'][2])
                okp &= (d.startswith(wd + '/tmp/_ph0/') and mm == wd + '/PARTIALS.md5' and int(hi) == int(ir.group(2)) and
                        int(lo) == (0 if cid.endswith('_c01') else int(ir.group(1))) and
                        f'$(seq {lo} {hi})' in byid[cid]['commands'][3])
            okp &= f"--flags-from {byid[chunks[0]]['workdir']}/tmp/" in asm and f"--status-from {byid[chunks[-1]]['workdir']}/tmp/" in asm
            # dependency chain: c01 -> b5h_setcheck; epscheck -> c01; cNN -> epscheck
            okp &= byid[chunks[0]]['depends_on'] == [f'{sid}-b5h_setcheck']
            okp &= byid[f'{sid}-b5h_epscheck']['depends_on'] == [chunks[0]]
            okp &= all(byid[c]['depends_on'] == [f'{sid}-b5h_epscheck'] for c in chunks[1:])
            print(f"{machine} {sid}: collect joins {len(parts)} chunks, irreps 0..{nirr}; dependencies: {'OK' if okp else 'FAIL'}")
            bad += not okp
    print(f"check {os.path.relpath(jd, HERE)}: {len(jobs)} jobs, {pins} pinned tool md5 = Pi files: {'PASS' if not bad else 'FAIL'}")
    return bad


def cmd_check(a):
    bad = 0
    for machine in MACHINES:
        jd = os.path.join(HERE, 'jobs_head', machine)
        if os.path.isdir(jd):
            bad += check_dir(jd, machine, 'A', None)
        jd = os.path.join(HERE, 'jobs', machine)
        if os.path.isdir(jd):
            bad += check_dir(jd, machine, 'B', os.path.join(HERE, 'inputs', machine))
    for sid in SYSTEMS:
        for d in (os.path.join(HERE, 'inputs_record', sid), os.path.join(HERE, 'refs_s7', sid)):
            r = subprocess.run(['md5sum', '-c', '--quiet', 'MD5SUMS'], cwd=d)
            bad += r.returncode != 0
    print(f"CHECK {'PASS' if not bad else 'FAIL'}")
    sys.exit(1 if bad else 0)


# ----------------------------------------------------------------------------- speed (rebalancing)
def cmd_speed(a):
    sys.dont_write_bytecode = True
    sys.path.insert(0, RESCUE)
    import ph_timing
    s7 = json.load(open(os.path.join(HERE, 'sizing_ownhw.json')))['s7'][a.system]
    nirr, npert = read_patterns(a.patterns or os.path.join(HERE, 'refs_s7', a.system, 'patterns.1.xml'))
    secs, modes = 0.0, 0
    for fn in a.outs:
        p = ph_timing.parse(fn)
        if p['recover']:
            raise SystemExit(f'{fn}: a recovered segment; never used')
        for r in p['irreps']:
            secs += r['cpu_s']
            modes += npert[r['irr'] - 1]
        print(f"{fn}: setup {p['setup_s']} s, {len(p['irreps'])} irreps"
              + (f", E-field end {p['efield_end_s']} s" if p['efield_end_s'] else ''))
    if not modes:
        raise SystemExit('no solved irrep in the given outputs')
    t = secs / modes
    print(f"{a.system}: measured {t:.0f} s per mode over {modes} modes; s7 estimate {s7['t_mode_lo_s']:.0f}-"
          f"{s7['t_mode_hi_s']:.0f} s -> time factor vs s7 {t / s7['t_mode_hi_s']:.2f}-{t / s7['t_mode_lo_s']:.2f} "
          f"(compare with the machine factors in sizing_ownhw.json; rebalancing rule: SUBMIT.md section 6)")


# ----------------------------------------------------------------------------- selftest
def cmd_selftest(a):
    """Offline tests on the Pi (python + bash only, no QE, no machine contacted)."""
    import tempfile
    sys.dont_write_bytecode = True     # no __pycache__ in validation/ph_rescue_20261119
    sys.path.insert(0, RESCUE)
    import make_rescue_inputs as MRI
    res = []

    def ok(name, cond, detail=''):
        res.append(bool(cond))
        print(f"{'PASS' if cond else 'FAIL'} {name}{(': ' + detail) if detail else ''}")

    def keys(fn):
        _, _, tail, k = MRI.split_input(open(fn).read())
        return {x: re.sub(r'^\s*\w+\s*=\s*', '', v).strip() for x, v in k.items()}, tail

    # 1. inputs of record and s7 references
    for sid in SYSTEMS:
        info = json.load(open(os.path.join(REPO, 'systems', sid, 'system_info.json')))['files']
        good = all(md5(os.path.join(HERE, 'inputs_record', sid, f)) == info[f'04_phonons/{f}'] for f in RECORD)
        arch = ARCH.format(sid=sid)
        amd5 = {l.split()[1]: l.split()[0] for l in open(os.path.join(arch, 'MD5SUMS')) if len(l.split()) == 2}
        good &= all(md5(os.path.join(HERE, 'refs_s7', sid, f)) == amd5[f] for f in REFS)
        ok(f'{sid} record copies = system_info.json, s7 refs = archive MD5SUMS', good)
    # 2. chunk inputs vs the input of record, key by key (drafts and real builds)
    sets = []
    for tag in ('_draft', ''):
        for machine in MACHINES:
            fn = os.path.join(HERE, f'CHUNKS{tag}_{machine}.json')
            if os.path.isfile(fn):
                sets.append((tag, machine, json.load(open(fn))))
    for tag, machine, design in sets:
        for sid, s in design['systems'].items():
            rk, rt = keys(os.path.join(REPO, 'systems', sid, '04_phonons', 'ph_gamma.in'))
            cover, good = [], True
            idir = os.path.join(HERE, f'inputs{tag}', machine, sid)
            for r in s['chunks']:
                k, t = keys(os.path.join(idir, f"ph_rescue_{r['tag']}.in"))
                diff = {x for x in set(k) | set(rk) if k.get(x) != rk.get(x)}
                good &= (diff <= {'start_irr', 'last_irr', 'recover', 'epsil', 'max_seconds'} and t == rt and
                         k['start_irr'] == str(r['irr'][0]) and k['last_irr'] == str(r['irr'][1]) and
                         k['recover'] == '.false.' and 'max_seconds' not in k and
                         k['epsil'] == ('.true.' if r['epsil'] else '.false.') and r['epsil'] == (r['tag'] == 'c01'))
                cover += range(r['irr'][0], r['irr'][1] + 1)
            k, t = keys(os.path.join(idir, 'ph_collect.in'))
            diff = {x for x in set(k) | set(rk) if k.get(x) != rk.get(x)}
            good &= diff <= {'recover', 'max_seconds'} and k['recover'] == '.true.' and t == rt and 'max_seconds' not in k
            good &= md5(os.path.join(idir, 'dynmat.in')) == md5(os.path.join(REPO, 'systems', sid, '04_phonons', 'dynmat.in'))
            ok(f'{machine}{tag} {sid} inputs', good and sorted(cover) == list(range(1, s['nirr'] + 1)),
               f"{len(s['chunks'])} chunks cover irreps 1..{s['nirr']} once; only start_irr/last_irr/recover/epsil differ "
               f"from ph_gamma.in and max_seconds is removed; epsil only in c01; collect = record + recover; dynmat = record")
    # 3. runner validation of every job file (head, draft, real) under the machine's config
    for sub in ('jobs_head', 'jobs_draft', 'jobs'):
        for machine in MACHINES:
            jd = os.path.join(HERE, sub, machine)
            if not os.path.isdir(jd):
                continue
            order = [l.strip() for l in open(os.path.join(jd, 'ORDER.txt')) if l.strip()]
            jobs = [json.load(open(os.path.join(jd, j + '.json'))) for j in order]
            bad = validate(jobs, machine, quiet=True)
            ok(f'{sub}/{machine}: runner normalize_job', bad == 0, f'{len(jobs)} jobs, capacity {MACHINES[machine]["capacity"]}')
    # 4. check_head_parity.py on archived outputs (incl. real cross-machine pairs)
    cp = os.path.join(HERE, 'check_head_parity.py')
    S7 = '/root/sulfa-nlo-archive/skdt3/s7/runs'
    ML = os.path.join(REPO, 'validation', 'msi_ph_lane')
    tmp = tempfile.mkdtemp(prefix='b5ownhw_selftest_')
    shifted = os.path.join(tmp, 'scf_shift.out')
    txt = open(os.path.join(HERE, 'refs_s7', 'SA_NO3', 'scf_ph.seg0.out')).read()
    open(shifted, 'w').write(txt.replace('-828.27830914 Ry', '-828.27828914 Ry'))
    cases = [
        ('scf SA_NO3 s7 vs itself', 'scf', f'{HERE}/refs_s7/SA_NO3/scf_ph.seg0.out', f'{HERE}/refs_s7/SA_NO3/scf_ph.seg0.out', 0),
        ('scf KDP_b msi 2 ranks vs s7 4 ranks (cross-machine)', 'scf', f'{ML}/probes/KDP_b_ice/scf_ph_probe.out',
         f'{S7}/KDP_b_ice/04_phonons_20261119/scf_ph.seg0.out', 0),
        ('scf SA_H2PO4 vs SA_NO3 (wrong system)', 'scf', f'{HERE}/refs_s7/SA_H2PO4/scf_ph.seg0.out',
         f'{HERE}/refs_s7/SA_NO3/scf_ph.seg0.out', 1),
        ('scf SA_NO3 with E_total shifted by 2e-5 Ry', 'scf', shifted, f'{HERE}/refs_s7/SA_NO3/scf_ph.seg0.out', 1),
        ('d3hess KDP_b msi vs s7 (cross-machine)', 'd3hess', f'{ML}/setup_check/KDP_b_ice/d3hess.out',
         f'{S7}/KDP_b_ice/04_phonons_20261119/d3hess.seg0.out', 0),
        ('d3hess SA_ClO4 vs SA_NO3 (wrong system)', 'd3hess', f'{HERE}/refs_s7/SA_ClO4/d3hess.seg0.out',
         f'{HERE}/refs_s7/SA_NO3/d3hess.seg0.out', 1),
        ('eps KDP_b b1 chunk (s5) vs s7 fresh seg0 (cross-machine)', 'eps',
         '/root/sulfa-nlo-archive/skdt2/s5/runs/KDP_b_ice/04_phonons_rescue_20261120/b1/ph_rescue_b1.out',
         f'{S7}/KDP_b_ice/04_phonons_20261119/ph_gamma.seg0.out', 0),
        ('eps SA_H2PO4 vs SA_NO3 (wrong system)', 'eps', f'{HERE}/refs_s7/SA_H2PO4/ph_eps_full.seg0.out',
         f'{HERE}/refs_s7/SA_NO3/ph_eps_full.seg0.out', 1),
    ]
    for name, mode, out, ref, want in cases:
        if not (os.path.isfile(out) and os.path.isfile(ref)):
            ok(f'check_head_parity {name}', False, 'input file missing')
            continue
        r = subprocess.run([sys.executable, '-I', cp, mode, '--out', out, '--ref', ref], capture_output=True, text=True)
        ok(f'check_head_parity {name}', r.returncode == want, f'rc {r.returncode} (want {want})')
    # 5. check_irr0.py (as the b5_gamma selftest)
    ci = os.path.join(B5, 'check_irr0.py')
    t2 = os.path.join(RESCUE, 'proof', 'results', 'T2_ns')
    kc = '/root/sulfa-nlo-archive/msi/runs/KDP_c_midH'
    for nm in ('KCl_ph.hess', 'KDP_c_midH_ph.hess'):
        open(os.path.join(tmp, nm), 'w').write('stand-in for the D3 Hessian file\n')
    cases = [('T2 ref (fresh, irrep 0)', f'{t2}/ref/ph_gamma.out', f'{t2}/collect/phsave_assembled', 'KCl_ph.hess', 0),
             ('T2 r1 (start_irr 3)', f'{t2}/r1/ph_rescue_r1.out', f'{t2}/collect/phsave_assembled', 'KCl_ph.hess', 1)]
    if os.path.isdir(kc):
        ph = f'{kc}/04_phonons_rescue_20261120/collect/tmp/_ph0/KDP_c_midH_ph.phsave'
        cases += [('KDP_c seg1 (fresh)', f'{kc}/04_phonons_20261120/ph_gamma.seg1.out', ph, 'KDP_c_midH_ph.hess', 0),
                  ('KDP_c seg2 (recovered)', f'{kc}/04_phonons_20261120/ph_gamma.seg2.out', ph, 'KDP_c_midH_ph.hess', 1)]
    for name, out, ph, hs, want in cases:
        r = subprocess.run([sys.executable, '-I', ci, '--out', out, '--phsave', ph, '--hess', os.path.join(tmp, hs)],
                           capture_output=True, text=True)
        ok(f'check_irr0 {name}', r.returncode == want, f"rc {r.returncode} (want {want})")
    # job files used by the bash tests: a real build if present, else the draft
    pick = None
    for sub in ('jobs', 'jobs_draft'):
        jd = os.path.join(HERE, sub, 'msi')
        if os.path.isdir(jd):
            pick = jd
            break
    hd = os.path.join(HERE, 'jobs_head', 'msi')
    sid = 'SA_NO3'
    hjobs = {j: json.load(open(os.path.join(hd, f'{sid}-b5h_{j}.json'))) for j in ('scf', 'd3hess', 'setcheck')}

    def bash(cmd, cwd, env=None):
        e = dict(os.environ, SULFA_SEGMENT='0', **(env or {}))
        return subprocess.run(['/bin/bash', '-c', f'( {cmd} )'], cwd=cwd, capture_output=True, text=True, env=e)

    # 6. head stage step on a mock tree (record + refs md5, copies, refusal on a foreign tmp/)
    root = os.path.join(tmp, 'B')
    for sub, src in ((f'inputs/{sid}/record', os.path.join(HERE, 'inputs_record', sid)), (f'refs_s7/{sid}', os.path.join(HERE, 'refs_s7', sid))):
        shutil.copytree(src, os.path.join(root, sub))
    stg = hjobs['scf']['commands'][0].replace('/data/runs/b5_gamma', root)
    w1 = os.path.join(tmp, 'w1')
    os.makedirs(w1)
    r1 = bash(stg, w1, dict(CONDA_PREFIX=os.path.join(tmp, 'conda')))
    good = r1.returncode == 0 and os.path.isfile(os.path.join(w1, 'STAGE_HEAD_OK')) and \
        all(md5(os.path.join(w1, f)) == md5(os.path.join(HERE, 'inputs_record', sid, f)) for f in RECORD)
    w2 = os.path.join(tmp, 'w2')
    os.makedirs(os.path.join(w2, 'tmp'))
    r2 = bash(stg, w2)
    open(os.path.join(root, f'inputs/{sid}/record/ph_gamma.in'), 'a').write('\n')
    w3 = os.path.join(tmp, 'w3')
    os.makedirs(w3)
    r3 = bash(stg, w3)
    ok('head stage: copies the record (md5), refuses a foreign tmp/ (3) and a changed input (4)',
       good and r2.returncode == 3 and r3.returncode == 4 and not os.path.exists(os.path.join(w3, 'STAGE_HEAD_OK')),
       f'rc {r1.returncode}/{r2.returncode}/{r3.returncode}')
    # 7. setcheck pin step on a mock setcheck folder
    sc = hjobs['setcheck']['commands'][0]
    pin = sc.split('|| exit $?; ', 1)[1]
    mock_runs = os.path.join(tmp, 'runs')
    pin_t = pin.replace('/data/runs/', mock_runs + '/')
    P = os.path.join(mock_runs, 'phE_probe', sid, 'setcheck_ph_gamma_seg0')
    phs = os.path.join(P, 'tmp', '_ph0', f'{sid}_ph.phsave')
    os.makedirs(phs)
    os.makedirs(os.path.join(P, 'tmp', f'{sid}_ph.save'))
    pat_src = os.path.join(HERE, 'refs_s7', sid, 'patterns.1.xml')
    shutil.copy2(pat_src, os.path.join(phs, 'patterns.1.xml'))
    open(os.path.join(P, 'tmp', f'{sid}_ph.save', 'wfc1.hdf5'), 'wb').write(b'\0' * 1000)
    open(os.path.join(P, 'tmp', f'{sid}_ph.hess'), 'wb').write(b'\0' * 500)
    rec_ph = record_md5s(sid)['ph_gamma.in']
    open(os.path.join(P, 'setcheck.txt'), 'w').write(f"ph_gamma.in md5 {rec_ph} (work copy /data/runs/{sid}/04_phonons); SCF\n"
                                                    f"layout: x\nSETCHECK PASS ({sid} ph_gamma.in): ph.x ran 1201 s\n")
    D = os.path.join(mock_runs, sid, '04_phonons_b5', 'design')
    ra = bash(pin_t, tmp)
    left = sorted(os.path.relpath(os.path.join(r_, f), P) for r_, _, fs in os.walk(os.path.join(P, 'tmp')) for f in fs)
    good = (ra.returncode == 0 and md5(os.path.join(D, 'patterns.1.xml')) == md5(pat_src) and
            open(os.path.join(D, 'PIN_OK')).read().strip() == md5(pat_src) and left == [f'tmp/_ph0/{sid}_ph.phsave/patterns.1.xml'])
    rb = bash(pin_t, tmp)                                    # rerun, same patterns: accepted
    open(os.path.join(phs, 'patterns.1.xml'), 'a').write(' ')
    rc_ = bash(pin_t, tmp)                                   # rerun, different patterns: refused
    shutil.copy2(pat_src, os.path.join(phs, 'patterns.1.xml'))
    open(os.path.join(P, 'setcheck.txt'), 'w').write(f"ph_gamma.in md5 {rec_ph} (x)\nSETCHECK FAIL ({sid})\n")
    rd = bash(pin_t, tmp)
    open(os.path.join(P, 'setcheck.txt'), 'w').write(f"ph_gamma.in md5 {'0' * 32} (x)\nSETCHECK PASS ({sid})\n")
    re_ = bash(pin_t, tmp)
    ok('setcheck pin: pins + deletes the scratch copy; rerun same md5 ok; changed md5 (5), setcheck FAIL (3), '
       'foreign input (4) refused', good and rb.returncode == 0 and rc_.returncode == 5 and rd.returncode == 3 and
       re_.returncode == 4, f'rc {ra.returncode}/{rb.returncode}/{rc_.returncode}/{rd.returncode}/{re_.returncode}')
    # 8. design check (step 0 pre-check of a chunk), cleanup and assemble on a mock pair (as the b5_gamma selftest)
    if pick is None:
        ok('chunk job files present for the bash tests', False, 'no jobs/msi or jobs_draft/msi')
    else:
        order = [l.strip() for l in open(os.path.join(pick, 'ORDER.txt')) if l.strip()]
        s0 = order[0].split('-')[0]
        j1 = json.load(open(os.path.join(pick, f'{s0}-b5_c01.json')))
        j2 = json.load(open(os.path.join(pick, f'{s0}-b5_c02.json')))
        pre = re.search(r"(echo '\w+  /data/runs/\S+/design/patterns\.1\.xml' \| md5sum -c --quiet \|\| \{.*?exit 4; \})",
                        j1['commands'][0]).group(1)
        pm = re.search(r"echo '(\S+)  ", pre).group(1)
        dpat = re.search(r"echo '\S+  (\S+)'", pre).group(1)
        os.makedirs(os.path.join(tmp, 'dc'), exist_ok=True)
        good_pat = os.path.join(tmp, 'dc', 'patterns.1.xml')
        # built (non-draft) jobs pin this machine's own pulled design (refs/<machine>/), drafts use s7's (24 Nov fix)
        own = os.path.join(HERE, 'refs', os.path.basename(pick), f'{s0}_patterns.1.xml')
        shutil.copy2(own if os.path.isfile(own) and 'jobs_draft' not in pick else
                     os.path.join(HERE, 'refs_s7', s0, 'patterns.1.xml'), good_pat)
        if pm == 'PATTERNS_MD5_PENDING':
            pre_t = pre.replace(pm, md5(good_pat))
        else:
            pre_t = pre
        pre_t = pre_t.replace(dpat, good_pat)
        rg = bash(pre_t, tmp)
        open(good_pat, 'a').write(' ')
        rw = bash(pre_t, tmp)
        ok(f'chunk step-0 design check ({os.path.basename(pick)}): accepts the pinned design, refuses another (4)',
           rg.returncode == 0 and rw.returncode == 4, f'rc {rg.returncode}/{rw.returncode}')
        src = f'{t2}/collect/phsave_assembled'
        Pk = 'KCl_ph'

        def mock(tag, irr, check_pass):
            d = os.path.join(tmp, tag)
            os.makedirs(os.path.join(d, 'tmp', '_ph0', Pk + '.phsave'))
            os.makedirs(os.path.join(d, 'tmp', Pk + '.save'))
            for f in ['control_ph.xml', 'tensors.xml', 'status_run.xml', 'patterns.1.xml'] + [f'dynmat.1.{k}.xml' for k in irr]:
                shutil.copy2(os.path.join(src, f), os.path.join(d, 'tmp', '_ph0', Pk + '.phsave', f))
            for f, n in ((os.path.join('tmp', Pk + '.save', 'wfc1.dat'), 1000), (os.path.join('tmp', '_ph0', Pk + '.dwf1'), 2000)):
                open(os.path.join(d, f), 'wb').write(b'\0' * n)
            os.symlink('/nonexistent/' + Pk + '.hess', os.path.join(d, 'tmp', Pk + '.hess'))
            v = 'PASS' if check_pass else 'FAIL'
            for f in (f'check_{tag}.json', 'check_irr0.json'):
                open(os.path.join(d, f), 'w').write(json.dumps({'verdict': v}, indent=1) + '\n')
            return d

        def cleanup_cmd(j, lo, hi):
            c = j['commands'][3].replace(f'{s0}_ph', Pk)
            return re.sub(r'\$\(seq \d+ \d+\)', f'$(seq {lo} {hi})', c)

        d1, d2 = mock('c01', range(0, 4), True), mock('c02', range(4, 7), True)
        r1 = bash(cleanup_cmd(j1, 0, 3), d1)
        r2 = bash(cleanup_cmd(j2, 4, 6), d2)
        left = sorted(os.path.relpath(os.path.join(r_, f), tmp) for d in (d1, d2) for r_, _, fs in os.walk(os.path.join(d, 'tmp'))
                      for f in fs if not os.path.islink(os.path.join(r_, f)))
        ok('cleanup keeps only the phsave + the Hessian symlink', r1.returncode == 0 and r2.returncode == 0 and
           all('.phsave/' in x for x in left) and os.path.islink(os.path.join(d1, 'tmp', Pk + '.hess')) and
           os.path.isfile(os.path.join(d1, 'CLEANUP_OK')), f"{len(left)} phsave files left; rc {r1.returncode}/{r2.returncode}")
        d3 = mock('c03', range(4, 7), False)
        r3 = bash(cleanup_cmd(j2, 4, 6).replace('check_c02', 'check_c03'), d3)
        ok('cleanup refuses when the check is not PASS', r3.returncode == 4 and
           os.path.isfile(os.path.join(d3, 'tmp', Pk + '.save', 'wfc1.dat')) and not os.path.exists(os.path.join(d3, 'CLEANUP_OK')))
        pmk = md5(os.path.join(src, 'patterns.1.xml'))
        asm = os.path.join(RESCUE, 'assemble_collect.py')

        def assemble(name):
            c = os.path.join(tmp, name)
            os.makedirs(c)
            open(os.path.join(c, 'STAGE_OK'), 'w').write('mock\n')
            return subprocess.run([sys.executable, '-I', asm, '--prefix', Pk, '--nirr', '6', '--patterns-md5', pmk,
                                   '--part', f'{d1}/tmp/_ph0/{Pk}.phsave:0-3:{d1}/PARTIALS.md5',
                                   '--part', f'{d2}/tmp/_ph0/{Pk}.phsave:4-6:{d2}/PARTIALS.md5',
                                   '--flags-from', f'{d1}/tmp/_ph0/{Pk}.phsave', '--status-from', f'{d2}/tmp/_ph0/{Pk}.phsave'],
                                  cwd=c, capture_output=True, text=True)
        ra = assemble('collect')
        man = json.load(open(os.path.join(tmp, 'collect', 'COLLECT_MANIFEST.json'))) if ra.returncode == 0 else {'files': {}}
        nchk = sum(1 for v in man['files'].values() if v.get('md5_reference_checked'))
        ok('assemble_collect with the PARTIALS.md5 lists', ra.returncode == 0 and nchk == 7, f'{nchk}/7 partials md5-checked')
        p5 = os.path.join(d2, 'tmp', '_ph0', Pk + '.phsave', 'dynmat.1.5.xml')
        open(p5, 'a').write(' ')
        rb = assemble('collect_tampered')
        ok('assemble_collect refuses a partial changed after its chunk check', rb.returncode == 1 and 'md5' in rb.stdout)
        # epscheck job present right after c01 and gating the later chunks
        ok('epscheck gates the chunks after c01', order[1] == f'{s0}-b5h_epscheck' and
           j2['depends_on'] == [f'{s0}-b5h_epscheck'] and j1['depends_on'] == [f'{s0}-b5h_setcheck'])
    shutil.rmtree(tmp)
    print(f"SELFTEST {'PASS' if all(res) else 'FAIL'} ({sum(res)}/{len(res)})")
    sys.exit(0 if all(res) else 1)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd', required=True)
    sub.add_parser('sizing')
    h = sub.add_parser('head')
    h.add_argument('--machine', choices=sorted(MACHINES))
    h.add_argument('--systems', default='')
    b = sub.add_parser('build')
    b.add_argument('--machine', required=True, choices=sorted(MACHINES))
    b.add_argument('--systems')
    b.add_argument('--target-h', type=float, default=24.0)
    b.add_argument('--draft', action='store_true')
    b.add_argument('--speed', help='LO,HI,MAX time factors vs s7 (override)')
    sub.add_parser('check')
    sub.add_parser('selftest')
    s = sub.add_parser('speed')
    s.add_argument('--system', required=True, choices=SYSTEMS)
    s.add_argument('--patterns')
    s.add_argument('outs', nargs='+')
    a = ap.parse_args()
    dict(sizing=cmd_sizing, head=cmd_head, build=cmd_build, check=cmd_check, selftest=cmd_selftest,
         speed=cmd_speed)[a.cmd](a)


if __name__ == '__main__':
    main()
