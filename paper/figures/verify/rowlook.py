"""Print summary.csv physical lines by L-number (verifier helper; own parser)."""
import csv, io, sys, hashlib
P='/root/workspace/R012_sulfa-nlo/results/summary.csv'
data=open(P,'rb').read()
lines=data.splitlines(keepends=True)
assert len(lines)==1099, len(lines)
assert hashlib.md5(data).hexdigest()=='e9da6ff2addd8b5ff142fc9621ddac94'
hdr=next(csv.reader(io.StringIO(lines[0].decode().rstrip('\r\n'))))
def rec(L):
    return next(csv.reader(io.StringIO(lines[L-1].decode('utf-8').rstrip('\r\n'))))
if __name__=='__main__':
    full = '-f' in sys.argv
    args=[a for a in sys.argv[1:] if a!='-f']
    for a in args:
        if '-' in a:
            lo,hi=map(int,a.split('-')); Ls=range(lo,hi+1)
        else: Ls=[int(a)]
        for L in Ls:
            r=rec(L)
            if full:
                print(f'L{L}:', ' | '.join(f'{h}={v}' for h,v in zip(hdr,r)))
            else:
                print(f'L{L}: {r[0]} | {r[1]} | {r[2]} | {r[3] if len(r)>3 else ""}')
