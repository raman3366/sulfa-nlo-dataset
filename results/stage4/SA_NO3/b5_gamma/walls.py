# wall, max RSS and rank count of the segment each chunk output equals (GNU time files)
import glob, hashlib, os, re, sys
def md5(f): return hashlib.md5(open(f,'rb').read()).hexdigest()
for d in sys.argv[1:]:
    tag = os.path.basename(d)
    out = glob.glob(d + '/ph_rescue_%s.out' % tag) or glob.glob(d + '/ph_collect.out')
    if not out: continue
    o = out[0]; m = md5(o)
    segs = sorted(glob.glob(o[:-4] + '.seg*.out'))
    used = [s for s in segs if md5(s) == m]
    t = used[0][:-4] + '.time' if used else None
    wall = rss = None
    if t and os.path.exists(t):
        tx = open(t).read()
        w = re.search(r'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)', tx); r = re.search(r'Maximum resident set size \(kbytes\): (\d+)', tx)
        wall = w.group(1) if w else None; rss = int(r.group(1)) if r else None
    txt = open(o).read()
    np_ = re.search(r'Number of MPI processes:\s+(\d+)', txt)
    print(tag, 'segs', [os.path.basename(s) for s in segs], 'used', [os.path.basename(s) for s in used], 'wall', wall, 'maxRSS_kB', rss, 'ranks', np_.group(1) if np_ else None)
