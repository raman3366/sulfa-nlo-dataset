# Pi recheck of every chunk/collect with check_fresh.py a3b6df5d (run: python3 recheck_pi.py SA_NO3 | python3 recheck_pi.py SA_H2PO4 UTC); writes results/stage4/<ID>/b5_gamma/recheck_pi/
import json, os, subprocess, sys
REPO = '/root/workspace/R012_sulfa-nlo'
CF = REPO + '/validation/ph_rescue_20261119/check_fresh.py'
def run(sysid, base_of, prefix, chunks, pin, nirr, collect_dir, outdir, tz_of):
    os.makedirs(outdir, exist_ok=True)
    res = {}
    for tag, (a, b), epsil in chunks:
        d = base_of(tag)
        js = os.path.join(outdir, 'check_%s.recheck_pi.json' % tag)
        cmd = ['python3', '-I', CF, 'fresh', '--out', d + '/ph_rescue_%s.out' % tag, '--input', d + '/ph_rescue_%s.in' % tag,
               '--phsave', d + '/tmp/_ph0/%s.phsave' % prefix, '--irr', str(a), str(b), '--patterns-md5', pin, '--json', js]
        if epsil:
            cmd.insert(cmd.index('--patterns-md5'), '--epsil')
        env = dict(os.environ, TZ=tz_of(tag))
        p = subprocess.run(['nice', '-n', '19'] + cmd, capture_output=True, text=True, env=env)
        new = json.load(open(js)); old = json.load(open(d + '/check_%s.json' % tag))
        diff = sorted(k for k in set(new) | set(old) if k != 'out' and new.get(k) != old.get(k))
        res[tag] = dict(verdict=new['verdict'], rc=p.returncode, solved=[min(new['solved']), max(new['solved']), len(new['solved'])],
                        no_conv=new['no_convergence'], recover=new['recover'], equal_job_json_except_out=not diff, diff=diff, tz=tz_of(tag))
    js = os.path.join(outdir, 'check_collect.recheck_pi.json')
    cmd = ['python3', '-I', CF, 'collect', '--out', collect_dir + '/ph_collect.out', '--input', collect_dir + '/ph_collect.in',
           '--phsave', collect_dir + '/tmp/_ph0/%s.phsave' % prefix, '--nirr', str(nirr), '--json', js]
    p = subprocess.run(['nice', '-n', '19'] + cmd, capture_output=True, text=True, env=dict(os.environ, TZ=tz_of('collect')))
    new = json.load(open(js)); old = json.load(open(collect_dir + '/check_collect.json'))
    diff = sorted(k for k in set(new) | set(old) if k != 'out' and new.get(k) != old.get(k))
    res['collect'] = dict(verdict=new['verdict'], rc=p.returncode, done_listed=new['done_listed'], solved=new['solved'],
                          equal_job_json_except_out=not diff, diff=diff)
    return res

which = sys.argv[1]
if which == 'SA_NO3':
    A = '/root/sulfa-nlo-archive/rit-hpc/runs/SA_NO3/b5_ownhw_20261124/04_phonons_b5'
    ch = [('c01', (1, 16), True), ('c02', (17, 37), False), ('c03', (38, 59), False), ('c04', (60, 80), False),
          ('c05', (81, 101), False), ('c06', (102, 123), False), ('c07', (124, 144), False)]
    r = run('SA_NO3', lambda t: A + '/' + t, 'SA_NO3_ph', ch, '800f4e40df06eccb5c94a4e90201836d', 144, A + '/collect',
            REPO + '/results/stage4/SA_NO3/b5_gamma/recheck_pi', lambda t: 'Asia/Kolkata')
    # x17 cross-check chunk (rit-hpc), irrep 17 only
    d = A + '/x17'; js = REPO + '/results/stage4/SA_NO3/b5_gamma/recheck_pi/check_x17.recheck_pi.json'
    p = subprocess.run(['nice', '-n', '19', 'python3', '-I', CF, 'fresh', '--out', d + '/ph_rescue_x17.out', '--input', d + '/ph_rescue_x17.in',
                        '--phsave', d + '/tmp/_ph0/SA_NO3_ph.phsave', '--irr', '17', '17', '--patterns-md5', '800f4e40df06eccb5c94a4e90201836d', '--json', js],
                       capture_output=True, text=True, env=dict(os.environ, TZ='Asia/Kolkata'))
    new = json.load(open(js)); old = json.load(open(d + '/check_x17.json'))
    r['x17'] = dict(verdict=new['verdict'], equal_job_json_except_out=not [k for k in new if k != 'out' and new[k] != old.get(k)])
else:
    H = '/root/sulfa-nlo-archive/skdt3/s7/runs/SA_H2PO4'
    ch = [('c01', (1, 6), True)] + [('c%02d' % (i + 2), r_, False) for i, r_ in enumerate(
        [(7, 18), (19, 30), (31, 42), (43, 54), (55, 66), (67, 78), (79, 90), (91, 102), (103, 114), (115, 126), (127, 137), (138, 149), (150, 161)])]
    base = lambda t: H + ('/04_phonons_b5/' if int(t[1:]) <= 10 else '/04_phonons_b5_final/') + t
    r = run('SA_H2PO4', base, 'SA_H2PO4_ph', ch, '9e168fa60060fe7e2c60eeaf6b68fe22', 161, H + '/04_phonons_b5_final/collect',
            REPO + '/results/stage4/SA_H2PO4/b5_gamma/recheck_pi', lambda t: sys.argv[2])
print(json.dumps(r, indent=0))
