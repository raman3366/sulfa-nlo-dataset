"""Independent checks of the SA_ClO4 QE ph.x lrpa / lnoloc runs (s7, 20 Nov 2026) on their archived copies.
Standard library only. usage: python -I verify_lf.py LF_ARCHIVE_DIR FULL_ARCHIVE_DIR CHECK_JSON_LRPA CHECK_JSON_LNOLOC
Checks (all must hold for PASS):
 1. both archives: every MD5SUMS line matches the file; MD5SUMS == MD5SUMS.vm (md5 computed on s7);
 2. inputs: &inputph of lrpa / lnoloc = full's except fildyn and the one key lrpa / lnoloc (= .true.); no recover key;
    the inputs, scf_ph.in and ph_eps_full.in in the lf archive equal the full-run archive copies;
 3. outputs: X.out == X.seg0.out; JOB DONE.; the part before 'Electric Fields Calculation' equals full's except volatile
    lines (start time, free memory, input name, title, clock, and full's Z* banner, Z* off for lrpa / lnoloc);
 4. E-field: 'End of electric fields calculation' present; last |ddv_scf|^2 < tr2_ph of the input; no 'No convergence';
 5. queue: status.json done, last_rc 0, segment 0, restarts 0, one start and one end (rc 0); job.json restartable false,
    rerun_on_interrupt true, no restart_command / continue_if; the input md5 in the job note = archived input;
    success_if heading printed in the output; log exit code 0; run/step0.seg0.rc 0;
 6. /usr/bin/time: exit status 0; wall time < max_seconds of the input;
 7. check_fresh.py fresh --eps-only verdict PASS (the JSONs given);
 8. phsave after lnoloc (last run in the shared outdir): control_ph.xml ELECTRIC_FIELD true, PHONON_RUN false.
"""
import hashlib, json, os, re, sys

lf, full, chk_lrpa, chk_lnoloc = sys.argv[1:5]
md5 = lambda f: hashlib.md5(open(f, 'rb').read()).hexdigest()
rep, fails = dict(script='verify_lf.py', lf_archive=os.path.abspath(lf), full_archive=os.path.abspath(full)), []


def need(cond, msg):
    if not cond:
        fails.append(msg)
    return bool(cond)


# 1. archives
for tag, d in (('lf', lf), ('full', full)):
    lines = open(os.path.join(d, 'MD5SUMS')).read().splitlines()
    bad = [l for l in lines if md5(os.path.join(d, l[34:])) != l[:32]]
    same_vm = open(os.path.join(d, 'MD5SUMS')).read() == open(os.path.join(d, 'MD5SUMS.vm')).read()
    rep[f'archive_{tag}'] = dict(files=len(lines), bad=bad, md5sums_equal_vm=same_vm,
                                 md5_of_MD5SUMS=md5(os.path.join(d, 'MD5SUMS')))
    need(not bad and same_vm, f'archive {tag}: bad {bad} same_vm {same_vm}')


# 2. inputs
def inputph(fn):
    t = open(fn).read()
    body = re.search(r'&inputph(.*?)\n\s*/', t, re.S | re.I).group(1)
    return t.splitlines()[0], {m.group(1).lower(): m.group(2).strip() for m in
                               re.finditer(r'^\s*(\w+)\s*=\s*(.+?)\s*,?\s*$', body, re.M)}


tf, kf = inputph(os.path.join(full, 'ph_eps_full.in'))
rep['inputs'] = {}
for v in ('lrpa', 'lnoloc'):
    tv, kv = inputph(os.path.join(lf, f'ph_eps_{v}.in'))
    diff = sorted(k for k in set(kf) | set(kv) if kf.get(k) != kv.get(k))
    same_copy = md5(os.path.join(lf, f'ph_eps_{v}.in')) == md5(os.path.join(full, f'ph_eps_{v}.in'))
    rep['inputs'][v] = dict(keys_differing_from_full=diff, value=kv.get(v), recover=kv.get('recover'),
                            max_seconds=kv.get('max_seconds'), tr2_ph=kv.get('tr2_ph'), title=tv,
                            md5=md5(os.path.join(lf, f'ph_eps_{v}.in')), equals_full_archive_copy=same_copy)
    need(diff == sorted(['fildyn', v]) and kv.get(v, '').lower() == '.true.' and 'recover' not in kv and same_copy,
         f'input {v}: differing keys {diff}, recover {kv.get("recover")}, same copy {same_copy}')
for f in ('scf_ph.in', 'ph_eps_full.in'):
    need(md5(os.path.join(lf, f)) == md5(os.path.join(full, f)), f'{f} differs between archives')
rep['scf_ph_in_md5'] = md5(os.path.join(lf, 'scf_ph.in'))

# 3.-7. outputs, queue, timing, check_fresh
VOL = [r'Program PHONON v\.7\.5 starts on', r'MiB available memory on the printing compute node',
       r'Reading input from ph_eps_\w+\.in', r'^\s*SA_ClO4 eps_inf', r'^\s*PHONON\s+:',
       r'^\s*Born effective charges as d Force / d E\s*$']
HEADS = dict(lrpa='RPA dielectric constant in cartesian axis', lnoloc='Dielectric constant in cartesian axis')
full_txt = open(os.path.join(full, 'ph_eps_full.out')).read()
full_head = full_txt.split('Electric Fields Calculation')[0].splitlines()
for v, chk in (('lrpa', chk_lrpa), ('lnoloc', chk_lnoloc)):
    r = rep[v] = {}
    out = os.path.join(lf, f'ph_eps_{v}.out')
    txt = open(out).read()
    r['out_md5'] = md5(out)
    need(md5(out) == md5(os.path.join(lf, f'ph_eps_{v}.seg0.out')), f'{v}: out != seg0.out')
    need('JOB DONE.' in txt, f'{v}: no JOB DONE.')
    head = txt.split('Electric Fields Calculation')[0].splitlines()
    # drop the volatile lines from both sides, then the rest must be equal line by line (no alignment heuristics)
    keep = lambda ls: [l for l in ls if not any(re.search(p, l) for p in VOL)]
    kf_, kv_ = keep(full_head), keep(head)
    nonvol = [(i, a, b) for i, (a, b) in enumerate(zip(kf_, kv_)) if a != b][:4]
    r['pre_efield_lines'] = dict(full=len(full_head), variant=len(head), full_kept=len(kf_), variant_kept=len(kv_),
                                 dropped_full=len(full_head) - len(kf_), dropped_variant=len(head) - len(kv_))
    r['pre_efield_nonvolatile_diff'] = nonvol
    need(kf_ == kv_, f'{v}: pre-E-field part differs from full: {nonvol} (kept lines {len(kf_)} vs {len(kv_)})')
    ef = txt.split('Electric Fields Calculation')[1].split('End of electric fields calculation')
    need(len(ef) == 2, f'{v}: no End of electric fields calculation')
    dd = [float(x) for x in re.findall(r'\|ddv_scf\|\^2 =\s*([\d.E+-]+)', ef[0])]
    it = [int(x) for x in re.findall(r'iter #\s*(\d+)', ef[0])]
    tr2 = float(rep['inputs'][v]['tr2_ph'].lower().replace('d', 'e'))
    r.update(efield_iterations=max(it), last_ddv_scf2=dd[-1], tr2_ph=tr2,
             no_convergence='No convergence' in txt)
    need(dd[-1] < tr2 and 'No convergence' not in txt, f'{v}: E-field not converged ({dd[-1]} vs {tr2})')
    r['heading_printed'] = HEADS[v] in txt
    q = os.path.join(lf, '_queue', f'SA_ClO4-ph_eps_{v}')
    st, jb = json.load(open(os.path.join(q, 'status.json'))), json.load(open(os.path.join(q, 'job.json')))
    ev = [(h['event'], h.get('rc')) for h in st['history']]
    note_md5 = re.search(r'ph_eps_%s\.in \(md5 ([0-9a-f]{32})\)' % v, jb['note'])
    log = open(os.path.join(q, 'logs', 'step0.seg0.log')).read()
    rc_file = open(os.path.join(q, 'run', 'step0.seg0.rc')).read().strip()
    r['queue'] = dict(state=st['state'], message=st['message'], last_rc=st['last_rc'], segment=st['segment'],
                      restarts=st['restarts'], started_at=st['started_at'], ended_at=st['ended_at'],
                      elapsed_s=st['elapsed_s'], events=ev, restartable=jb.get('restartable'),
                      rerun_on_interrupt=jb.get('rerun_on_interrupt'),
                      restart_command='restart_command' in jb, continue_if='continue_if' in jb,
                      note_input_md5=note_md5.group(1) if note_md5 else None, success_if=jb.get('success_if'),
                      log_exit_code_0='exit code 0' in log, rc_file=rc_file)
    need(st['state'] == 'done' and st['last_rc'] == 0 and st['segment'] == 0 and st['restarts'] == 0
         and [e for e, _ in ev] == ['submitted', 'started', 'ended'] and ev[-1][1] == 0, f'{v}: status {st["state"]} {ev}')
    need(jb.get('restartable') is False and jb.get('rerun_on_interrupt') is True and 'restart_command' not in jb
         and 'continue_if' not in jb, f'{v}: job.json recover path present')
    need(note_md5 is not None and note_md5.group(1) == rep['inputs'][v]['md5'], f'{v}: job note input md5 mismatch')
    need(HEADS[v] in (jb.get('success_if') or '') and r['heading_printed'], f'{v}: success_if heading not printed')
    need('exit code 0' in log and rc_file == '0', f'{v}: log/rc not 0')
    tm = open(os.path.join(lf, f'ph_eps_{v}.seg0.time')).read()
    wall = re.search(r'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([\d:.]+)', tm).group(1).split(':')
    wall_s = sum(float(x) * 60 ** i for i, x in enumerate(reversed(wall)))
    rss = int(re.search(r'Maximum resident set size \(kbytes\): (\d+)', tm).group(1))
    ex = int(re.search(r'Exit status: (\d+)', tm).group(1))
    r['time'] = dict(wall_s=wall_s, max_rss_kB=rss, exit_status=ex)
    need(ex == 0 and wall_s < float(rep['inputs'][v]['max_seconds']), f'{v}: exit {ex} wall {wall_s}')
    c = json.load(open(chk))
    r['check_fresh'] = dict(file=chk, md5=md5(chk), verdict=c['verdict'], out=c['out'])
    need(c['verdict'] == 'PASS' and c['out'].endswith(f'ph_eps_{v}.out'), f'{v}: check_fresh {c["verdict"]}')

# 8. phsave control after lnoloc
cx = open(os.path.join(lf, 'tmp/_ph0/SA_ClO4_ph.phsave/control_ph.xml')).read()
ctl = {k: re.search(r'<%s>\s*(\w+)\s*</%s>' % (k, k), cx).group(1) for k in ('ELECTRIC_FIELD', 'PHONON_RUN')}
rep['phsave_control_after_lnoloc'] = ctl
need(ctl == dict(ELECTRIC_FIELD='true', PHONON_RUN='false'), f'control_ph.xml {ctl}')

rep['verdict'] = 'PASS' if not fails else 'FAIL'
rep['fails'] = fails
print(json.dumps(rep, indent=1))
sys.exit(0 if not fails else 1)
