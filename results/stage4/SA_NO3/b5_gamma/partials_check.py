# partials vs PARTIALS.md5, patterns/save/control/tensors md5 per chunk (run: python3 partials_check.py SA_NO3|SA_H2PO4 > <ID>_partials_check.json)
import hashlib, json, os, sys, glob
def md5(f): return hashlib.md5(open(f,'rb').read()).hexdigest()
which = sys.argv[1]
if which == 'SA_NO3':
    A = '/root/sulfa-nlo-archive/rit-hpc/runs/SA_NO3/b5_ownhw_20261124/04_phonons_b5'
    P = 'SA_NO3_ph'; tags = ['c%02d' % i for i in range(1, 8)]; base = lambda t: A + '/' + t; col = A + '/collect'; nirr = 144
    extra = {'x17': A + '/x17', 'design': A + '/design'}
else:
    H = '/root/sulfa-nlo-archive/skdt3/s7/runs/SA_H2PO4'
    P = 'SA_H2PO4_ph'; tags = ['c%02d' % i for i in range(1, 15)]
    base = lambda t: H + ('/04_phonons_b5/' if int(t[1:]) <= 10 else '/04_phonons_b5_final/') + t; col = H + '/04_phonons_b5_final/collect'; nirr = 161
    extra = {}
out = {}
cph = col + '/tmp/_ph0/%s.phsave' % P
owner = {}
bad = []
for t in tags:
    d = base(t); ph = d + '/tmp/_ph0/%s.phsave' % P
    lst = {}
    for l in open(d + '/PARTIALS.md5'):
        m, f = l.split(); lst[os.path.basename(f)] = m
    own_ok = all(md5(ph + '/' + f) == m for f, m in lst.items())
    for f, m in lst.items():
        k = int(f.split('.')[2]); owner.setdefault(k, []).append(t)
        if md5(cph + '/' + f) != m: bad.append((t, f))
    out[t] = dict(n_partials_listed=len(lst), own_phsave_equal=own_ok, partials_md5_md5=md5(d + '/PARTIALS.md5')[:8],
                  patterns=md5(ph + '/patterns.1.xml')[:8], save_copy_md5=md5(d + '/save_copy.md5')[:8],
                  save_src_md5=md5(d + '/save_src.md5')[:8],
                  stage_ok=open(d + '/STAGE_OK').read().strip()[:300])
# irrep 0: listed by c01 PARTIALS.md5?
k_all = sorted(owner)
out['coverage'] = dict(irreps_listed=[k_all[0], k_all[-1], len(k_all)], each_once=all(len(v) == 1 for v in owner.values()),
                       complete=k_all == list(range(0 if 0 in owner else 1, nirr + 1)))
out['collect_partials_vs_lists_bad'] = bad
cfiles = sorted(glob.glob(cph + '/dynmat.1.*.xml'))
out['collect_n_partials'] = len(cfiles)
c01ph = base('c01') + '/tmp/_ph0/%s.phsave' % P
out['collect_control_ph_eq_c01'] = md5(cph + '/control_ph.xml') == md5(c01ph + '/control_ph.xml')
out['collect_tensors_eq_c01'] = md5(cph + '/tensors.xml') == md5(c01ph + '/tensors.xml')
out['tensors_md5'] = md5(cph + '/tensors.xml')[:8]
out['collect_patterns'] = md5(cph + '/patterns.1.xml')[:8]
out['collect_save_copy_md5'] = md5(col + '/save_copy.md5')[:8]
out['collect_stage_ok'] = open(col + '/STAGE_OK').read().strip()[:300]
last = base(tags[-1]) + '/tmp/_ph0/%s.phsave' % P
out['collect_status_run_eq_last_chunk'] = md5(cph + '/status_run.xml') == md5(last + '/status_run.xml') if os.path.exists(last + '/status_run.xml') else None
for k, d in extra.items():
    f = glob.glob(d + '/tmp/_ph0/%s.phsave/patterns.1.xml' % P) or glob.glob(d + '/patterns.1.xml')
    out['patterns_' + k] = md5(f[0])[:8] if f else None
    if os.path.exists(d + '/save_copy.md5'): out['save_copy_' + k] = md5(d + '/save_copy.md5')[:8]
saves = set(v['save_copy_md5'] for v in out.values() if isinstance(v, dict) and 'save_copy_md5' in v) | {out['collect_save_copy_md5']}
out['one_save'] = dict(distinct_save_copy_md5=sorted(saves))
print(json.dumps(out, indent=1))
