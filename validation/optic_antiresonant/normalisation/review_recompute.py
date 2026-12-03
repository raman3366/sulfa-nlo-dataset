import sys, re, glob, os
import numpy as np
root = sys.argv[1]
def load(p):
    a=[]
    for l in open(p):
        if l.lstrip().startswith('#') or not l.strip(): continue
        a.append([float(x) for x in l.split()])
    return np.array(a)
def anaddb_d(p):
    t=open(p).read().splitlines()
    for i,l in enumerate(t):
        if 'Non-linear optical coefficients d (pm/V)' in l:
            return [list(map(float,t[i+k].split())) for k in (1,2,3)]
def fit0(E,c,n):
    # polynomial fit through first n points, evaluate at 0
    p=np.polyfit(E[:n],c[:n],n-1); return np.polyval(p,0.0)
runs={'k6':'k6','k6c':'k6','k8':'k8','k12':'k12','e30k6':'e30k6'}
for lab,dl in runs.items():
    full=anaddb_d(f'{root}/{dl}/ddb/anaddb_{dl}_full.abo')
    pead=anaddb_d(f'{root}/{dl}/ddb/anaddb_{dl}_pead.abo')
    d14=full[0][3]
    print(f'== {lab}: anaddb full dvoigt row1 {full[0]} | rows2,3 d25 {full[1][4]} d36 {full[2][5]} ; pead d14 {pead[0][3]}')
    for od in sorted(glob.glob(f'{root}/{lab}/optic_{lab}_T_nb*')):
        nb=od.split('_nb')[1]; n=os.path.basename(od)
        R=load(f'{od}/{n}_0001_0002_0003-ChiTotRe.out'); R2=load(f'{od}/{n}_0001_0002_0003-ChiSHGTotRe.out')
        F=od.replace('_T_','_F_'); nF=os.path.basename(F)
        A=load(f'{F}/{nF}_0001_0002_0003-ChiSHGTotRe.out')
        E=R[:,0]
        r2=fit0(E,R[:,2],2); r3=fit0(E,R[:,2],3); r4=fit0(E,R[:,2],4)
        a2=fit0(A[:,0],A[:,2],2); a3=fit0(A[:,0],A[:,2],3)
        # even-in-omega check of R+AR: fit c0 + c2 w^2
        print(f'  nb{nb}: R(first)={R[0,2]/2:.4f} R0(lin)={r2/2:.4f} R0(quad)={r3/2:.4f} R0(cub)={r4/2:.4f}  nonlin2T0={fit0(E,R2[:,2],3)/2:.4f}  RAR0(lin)={a2/2:.4f} RAR0(quad)={a3/2:.4f}  R/D={r3/2/d14:.4f} RAR/D={a3/2/d14:.4f} RAR/R={a3/r3:.5f}')
        # check 1064 nm (1.1653 eV) factor
        w=1.16527
        rr=np.interp(w,E,R[:,2]); aa=np.interp(w,A[:,0],A[:,2])
        print(f'        at 1064nm: R={rr/2:.3f} RAR={aa/2:.3f} f={aa/rr:.4f}; ImR first row {load(od+"/"+n+"_0001_0002_0003-ChiTotIm.out")[0,2]:.4g}')
