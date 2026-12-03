"""Independent checks of the SA_NO3 QE ph.x eps_inf set (full, lrpa, lnoloc; s7, 20 Nov 2026) on the archived copies.
Standard library only.
usage: python -I verify_no3.py ARCHIVE_DIR SNAP_MD5SUMS SNAP_MD5SUMS_VM ABINIT_EFIELD_ABI REF_INPUT_DIR CHECK_JSON...
  ARCHIVE_DIR      /root/sulfa-nlo-archive/skdt3/s7/runs/SA_NO3/04_phonons_20261120 (or an md5-checked copy)
  SNAP_MD5SUMS(.vm) the s7 hold snapshot's MD5SUMS (Pi) and MD5SUMS.vm (computed on s7)
  ABINIT_EFIELD_ABI the ABINIT DFPT input (efield_x_sciss0.abi of the 05_abinit_dfpt_eps_nc archive)
  REF_INPUT_DIR    repo copies: scf_ph.in, ph_eps_lrpa.in, ph_eps_lnoloc.in (systems/SA_NO3/04_phonons) and
                   ph_eps_full.in (validation/s2_lane2/ph_eps_full/SA_NO3)
  CHECK_JSON...    check_fresh.py --eps-only reports; each must be PASS, and each of full / lrpa / lnoloc must be covered
Checks (all must hold for PASS):
 1. archive: every MD5SUMS line matches its file; MD5SUMS == MD5SUMS.snapshot; every line equals the snapshot's
    line for the same file; the snapshot's MD5SUMS == MD5SUMS.vm; the archive holds every snapshot file of the three
    groups (runs/SA_NO3/04_phonons, runs/phE_probe/SA_NO3, queue/SA_NO3-ph_*);
 2. inputs: &inputph of lrpa / lnoloc = full's except fildyn and the one key lrpa / lnoloc (= .true.); no recover key in
    any of the three; epsil true, trans false; archived inputs and scf_ph.in equal the repo copies;
 3. outputs: X.out == X.seg0.out; JOB DONE.; for lrpa / lnoloc the part before 'Electric Fields Calculation' equals
    full's except volatile lines (start time, free memory, input name, title, clock, full's Z* banner);
 4. E-field: 'End of electric fields calculation'; last |ddv_scf|^2 < tr2_ph of the input; no 'No convergence';
 5. queue: status.json done, last_rc 0, segment 0, restarts 0, events submitted/started/ended (rc 0); job.json
    restartable false, rerun_on_interrupt true, no restart_command / continue_if; input md5 in the job note = archived
    input; success_if heading printed; log 'exit code 0'; run/step0.seg0.rc 0; the earlier steps (ramprobe, scf,
    d3hess, setcheck) done with rc 0 and 0 restarts; SETCHECK PASS;
 6. /usr/bin/time: exit status 0; wall time < max_seconds of the input;
 7. check_fresh verdicts PASS;
 8. structure: scf_ph.in CELL_PARAMETERS = ABINIT rprim, ATOMIC_POSITIONS (crystal) = ABINIT xred, same species per
    atom (ABINIT znucl(typat)); scf_ph.out converged, JOB DONE.
The phsave folder (tmp/_ph0/SA_NO3_ph.phsave: control_ph.xml, status_run.xml, tensors.xml) is not in the hold snapshot
(hold_snapshot.sh skips _ph0/); it stays on s7's kept data disk. It is reported, not checked.
"""
import hashlib, json, os, re, sys

arc, snap, snap_vm, abi, refd = sys.argv[1:6]
checks = sys.argv[6:]
md5 = lambda f: hashlib.md5(open(f, 'rb').read()).hexdigest()
rep, fails = dict(script='verify_no3.py', archive=os.path.abspath(arc)), []


def need(cond, msg):
    if not cond:
        fails.append(msg)
    return bool(cond)


# 1. archive vs snapshot
lines = open(os.path.join(arc, 'MD5SUMS')).read().splitlines()
bad = [l for l in lines if md5(os.path.join(arc, l[34:])) != l[:32]]
same_snapfile = open(os.path.join(arc, 'MD5SUMS')).read() == open(os.path.join(arc, 'MD5SUMS.snapshot')).read()
snap_lines = open(snap).read().splitlines()
snap_same_vm = open(snap).read() == open(snap_vm).read()
S = {l[34:]: l[:32] for l in snap_lines}


def to_snap(p):
    if p.startswith('_phE_probe/'):
        return 'runs/phE_probe/SA_NO3/' + p[len('_phE_probe/'):]
    if p.startswith('_queue/'):
        return 'queue/' + p[len('_queue/'):]
    return 'runs/SA_NO3/04_phonons/' + p


mism = [l[34:] for l in lines if S.get(to_snap(l[34:])) != l[:32]]
groups = [p for p in S if p.startswith(('runs/SA_NO3/04_phonons/', 'runs/phE_probe/SA_NO3/', 'queue/SA_NO3-ph_'))]
missing = sorted(set(groups) - {to_snap(l[34:]) for l in lines})
rep['archive'] = dict(files=len(lines), bad=bad, md5sums_equal_snapshot_list=same_snapfile,
                      lines_not_equal_snapshot=mism, snapshot_files_in_groups=len(groups), missing_from_archive=missing,
                      md5_of_MD5SUMS=md5(os.path.join(arc, 'MD5SUMS')), snapshot_md5sums_equal_vm=snap_same_vm,
                      md5_of_snapshot_MD5SUMS=md5(snap), snapshot_files=len(snap_lines))
need(not bad and same_snapfile and not mism and not missing and snap_same_vm and len(groups) == len(lines),
     f'archive: bad {bad} same {same_snapfile} mism {mism} missing {missing} snap_vm {snap_same_vm}')


# 2. inputs
def inputph(fn):
    t = open(fn).read()
    body = re.search(r'&inputph(.*?)\n\s*/', t, re.S | re.I).group(1)
    return t.splitlines()[0], {m.group(1).lower(): m.group(2).strip() for m in
                               re.finditer(r'^\s*(\w+)\s*=\s*(.+?)\s*,?\s*$', body, re.M)}


V = ('full', 'lrpa', 'lnoloc')
tf, kf = inputph(os.path.join(arc, 'ph_eps_full.in'))
rep['inputs'] = {}
for v in V:
    tv, kv = inputph(os.path.join(arc, f'ph_eps_{v}.in'))
    diff = sorted(k for k in set(kf) | set(kv) if kf.get(k) != kv.get(k))
    same_repo = md5(os.path.join(arc, f'ph_eps_{v}.in')) == md5(os.path.join(refd, f'ph_eps_{v}.in'))
    rep['inputs'][v] = dict(keys_differing_from_full=diff, value=kv.get(v), recover=kv.get('recover'),
                            epsil=kv.get('epsil'), trans=kv.get('trans'), max_seconds=kv.get('max_seconds'),
                            tr2_ph=kv.get('tr2_ph'), title=tv, md5=md5(os.path.join(arc, f'ph_eps_{v}.in')),
                            equals_repo_copy=same_repo)
    want = [] if v == 'full' else sorted(['fildyn', v])
    need(diff == want and 'recover' not in kv and kv.get('epsil', '').lower() == '.true.'
         and kv.get('trans', '').lower() == '.false.' and same_repo
         and (v == 'full' or kv.get(v, '').lower() == '.true.'),
         f'input {v}: differing keys {diff}, recover {kv.get("recover")}, repo copy {same_repo}')
need(md5(os.path.join(arc, 'scf_ph.in')) == md5(os.path.join(refd, 'scf_ph.in')), 'scf_ph.in != repo copy')
rep['scf_ph_in_md5'] = md5(os.path.join(arc, 'scf_ph.in'))

# 3.-7. outputs, E-field, queue, timing
VOL = [r'Program PHONON v\.7\.5 starts on', r'MiB available memory on the printing compute node',
       r'Reading input from ph_eps_\w+\.in', r'^\s*SA_NO3 eps_inf', r'^\s*PHONON\s+:',
       r'^\s*Born effective charges as d Force / d E\s*$']
HEADS = dict(full='Dielectric constant in cartesian axis', lrpa='RPA dielectric constant in cartesian axis',
             lnoloc='Dielectric constant in cartesian axis')
full_head = open(os.path.join(arc, 'ph_eps_full.out')).read().split('Electric Fields Calculation')[0].splitlines()
keep = lambda ls: [l for l in ls if not any(re.search(p, l) for p in VOL)]
for v in V:
    r = rep[v] = {}
    out = os.path.join(arc, f'ph_eps_{v}.out')
    txt = open(out).read()
    r['out_md5'] = md5(out)
    need(md5(out) == md5(os.path.join(arc, f'ph_eps_{v}.seg0.out')), f'{v}: out != seg0.out')
    need('JOB DONE.' in txt, f'{v}: no JOB DONE.')
    if v != 'full':
        head = txt.split('Electric Fields Calculation')[0].splitlines()
        kf_, kv_ = keep(full_head), keep(head)
        nonvol = [(i, a, b) for i, (a, b) in enumerate(zip(kf_, kv_)) if a != b][:4]
        r['pre_efield_lines'] = dict(full=len(full_head), variant=len(head), full_kept=len(kf_),
                                     variant_kept=len(kv_), dropped_full=len(full_head) - len(kf_),
                                     dropped_variant=len(head) - len(kv_))
        r['pre_efield_nonvolatile_diff'] = nonvol
        need(kf_ == kv_, f'{v}: pre-E-field part differs from full: {nonvol} (kept {len(kf_)} vs {len(kv_)})')
    ef = txt.split('Electric Fields Calculation')[1].split('End of electric fields calculation')
    need(len(ef) == 2, f'{v}: no End of electric fields calculation')
    dd = [float(x) for x in re.findall(r'\|ddv_scf\|\^2 =\s*([\d.E+-]+)', ef[0])]
    it = [int(x) for x in re.findall(r'iter #\s*(\d+)', ef[0])]
    tr2 = float(rep['inputs'][v]['tr2_ph'].lower().replace('d', 'e'))
    r.update(efield_iterations=max(it), last_ddv_scf2=dd[-1], tr2_ph=tr2, no_convergence='No convergence' in txt)
    need(dd[-1] < tr2 and 'No convergence' not in txt, f'{v}: E-field not converged ({dd[-1]} vs {tr2})')
    r['heading_printed'] = HEADS[v] in txt
    r['zstar_printed'] = 'Effective charges (d Force / dE) in cartesian axis' in txt
    q = os.path.join(arc, '_queue', f'SA_NO3-ph_eps_{v}')
    st, jb = json.load(open(os.path.join(q, 'status.json'))), json.load(open(os.path.join(q, 'job.json')))
    ev = [(h['event'], h.get('rc')) for h in st['history']]
    note_md5 = re.search(r'ph_eps_%s\.in \(md5 ([0-9a-f]{32})' % v, jb['note'])
    cmd = ' '.join(jb['commands']) if isinstance(jb['commands'], list) else str(jb['commands'])
    guard = re.search(r'md5sum < ph_eps_%s\.in \| cut -d. . -f1\)" = ([0-9a-f]{32})' % v, cmd)
    log = open(os.path.join(q, 'logs', 'step0.seg0.log')).read()
    rc_file = open(os.path.join(q, 'run', 'step0.seg0.rc')).read().strip()
    r['queue'] = dict(state=st['state'], message=st['message'], last_rc=st['last_rc'], segment=st['segment'],
                      restarts=st['restarts'], started_at=st['started_at'], ended_at=st['ended_at'],
                      elapsed_s=st['elapsed_s'], events=ev, restartable=jb.get('restartable'),
                      rerun_on_interrupt=jb.get('rerun_on_interrupt'), restart_command='restart_command' in jb,
                      continue_if='continue_if' in jb, note_input_md5=note_md5.group(1) if note_md5 else None,
                      command_md5_guard=guard.group(1) if guard else None, success_if=jb.get('success_if'),
                      log_exit_code_0='exit code 0' in log, rc_file=rc_file, ranks=jb.get('ranks'))
    need(st['state'] == 'done' and st['last_rc'] == 0 and st['segment'] == 0 and st['restarts'] == 0
         and [e for e, _ in ev] == ['submitted', 'started', 'ended'] and ev[-1][1] == 0, f'{v}: status {st["state"]} {ev}')
    need(jb.get('restartable') is False and jb.get('rerun_on_interrupt') is True and 'restart_command' not in jb
         and 'continue_if' not in jb, f'{v}: job.json recover path present')
    need(note_md5 is not None and note_md5.group(1) == rep['inputs'][v]['md5'], f'{v}: job note input md5 mismatch')
    need(guard is None or guard.group(1) == rep['inputs'][v]['md5'], f'{v}: command md5 guard mismatch')
    need(HEADS[v] in (jb.get('success_if') or '') and r['heading_printed'], f'{v}: success_if heading not printed')
    need('exit code 0' in log and rc_file == '0', f'{v}: log/rc not 0')
    tm = open(os.path.join(arc, f'ph_eps_{v}.seg0.time')).read()
    wall = re.search(r'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([\d:.]+)', tm).group(1).split(':')
    wall_s = sum(float(x) * 60 ** i for i, x in enumerate(reversed(wall)))
    rss = int(re.search(r'Maximum resident set size \(kbytes\): (\d+)', tm).group(1))
    ex = int(re.search(r'Exit status: (\d+)', tm).group(1))
    r['time'] = dict(wall_s=wall_s, max_rss_kB=rss, exit_status=ex)
    need(ex == 0 and wall_s < float(rep['inputs'][v]['max_seconds']), f'{v}: exit {ex} wall {wall_s}')
need(rep['full']['zstar_printed'] and not rep['lrpa']['zstar_printed'] and not rep['lnoloc']['zstar_printed'],
     'Z* printed pattern unexpected')
rep['earlier_steps'] = {}
for j in ('ramprobe', 'scf', 'd3hess', 'setcheck'):
    st = json.load(open(os.path.join(arc, '_queue', f'SA_NO3-ph_{j}', 'status.json')))
    rep['earlier_steps'][j] = dict(state=st['state'], last_rc=st['last_rc'], restarts=st['restarts'],
                                   started_at=st['started_at'], ended_at=st['ended_at'])
    need(st['state'] == 'done' and st['last_rc'] == 0 and st['restarts'] == 0, f'step {j}: {st["state"]}')
sc = open(os.path.join(arc, '_phE_probe', 'setcheck_ph_eps_full_seg0', 'setcheck.txt')).read()
rep['setcheck'] = re.search(r'SETCHECK \w+[^\n]*', sc).group(0)
need(rep['setcheck'].startswith('SETCHECK PASS'), 'setcheck not PASS')

# 7. check_fresh
rep['check_fresh'] = []
covered = set()
for chk in checks:
    c = json.load(open(chk))
    v = re.search(r'ph_eps_(full|lrpa|lnoloc)\.out$', c['out']).group(1)
    covered.add(v)
    rep['check_fresh'].append(dict(file=os.path.basename(chk), md5=md5(chk), variant=v, verdict=c['verdict'], out=c['out']))
    need(c['verdict'] == 'PASS', f'check_fresh {chk}: {c["verdict"]}')
need(covered == set(V), f'check_fresh covers {sorted(covered)}')

# 8. structure: QE scf_ph.in vs the ABINIT DFPT input
qe = open(os.path.join(arc, 'scf_ph.in')).read()
qcell = [[float(x) for x in l.split()] for l in re.search(r'CELL_PARAMETERS angstrom\n((?:.*\n){3})', qe).group(1).splitlines()]
nat = int(re.search(r'nat\s*=\s*(\d+)', qe).group(1))
qpos = [l.split() for l in re.search(r'ATOMIC_POSITIONS crystal\n((?:.*\n){%d})' % nat, qe).group(1).splitlines()]
ab = open(abi).read()
acell_ok = re.search(r'^acell 3\*1\.0 angstrom', ab, re.M) is not None
nums = lambda key, n: [float(x) for x in re.search(r'^%s\s*\n?(.*?)(?=^[a-z_]+\b)' % key, ab, re.M | re.S).group(1).split()[:n]]
rprim = nums('rprim', 9)
xred = nums('xred', 3 * nat)
typat = [int(x) for x in nums('typat', nat)]
znucl = [int(x) for x in re.search(r'^znucl\s+(.*)$', ab, re.M).group(1).split()]
Z = dict(H=1, C=6, N=7, O=8, S=16)
cell_diff = max(abs(a - b) for a, b in zip(sum(qcell, []), rprim))
pos_diff = max(abs(float(q[1 + i]) - xred[3 * k + i]) for k, q in enumerate(qpos) for i in range(3))
species_ok = all(Z[q[0]] == znucl[typat[k] - 1] for k, q in enumerate(qpos))
rep['structure_vs_abinit'] = dict(abinit_input=os.path.abspath(abi), abinit_input_md5=md5(abi), natom=nat,
                                  acell_1_angstrom=acell_ok, max_abs_cell_diff_A=cell_diff,
                                  max_abs_xred_diff=pos_diff, species_identical=species_ok)
need(acell_ok and cell_diff < 1e-9 and pos_diff < 1e-9 and species_ok, f'structure differs: {rep["structure_vs_abinit"]}')
so = open(os.path.join(arc, 'scf_ph.out')).read()
rep['scf_ph'] = dict(converged=re.search(r'convergence has been achieved in\s+(\d+) iterations', so).group(1),
                     nk=int(re.search(r'number of k points=\s*(\d+)', so).group(1)),
                     nbnd=int(re.search(r'number of Kohn-Sham states=\s*(\d+)', so).group(1)),
                     kpoints_input=re.search(r'K_POINTS automatic\n(.*)\n', qe).group(1).strip(),
                     job_done='JOB DONE.' in so)
need(rep['scf_ph']['job_done'] and rep['scf_ph']['nbnd'] == 84, 'scf_ph.out not done / nbnd')
rep['phsave'] = ('not archived: tmp/_ph0/SA_NO3_ph.phsave (control_ph.xml, status_run.xml, tensors.xml) is excluded by '
                 'tools/hold_snapshot.sh (_ph0/) and stays on the s7 data disk (kept)')

rep['verdict'] = 'PASS' if not fails else 'FAIL'
rep['fails'] = fails
print(json.dumps(rep, indent=1))
sys.exit(0 if not fails else 1)
