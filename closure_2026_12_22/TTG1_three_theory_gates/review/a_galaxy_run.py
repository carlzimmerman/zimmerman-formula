import sys, time, numpy as np
from a_galaxy import *
t0=time.time(); foot=sys.argv[1]; Mc=float(sys.argv[2]); ac=float(sys.argv[3]); tab=Tab(Mc,ac,foot); print(f"[{foot}] clumps of {Mc:.0e} Msun, own size {ac} pc; lowest = lowest (lambda + 2 k^2/V) over round waves / dipole waves; > 0 wanted",flush=True)
for n in (8,10):
    for Mb,h in ((1e9,500.),(1e10,1500.),(1e11,2500.),(1e11,5000.),(3e11,4000.)):
        for fcl in (0.5,1.0):
            o_=[]
            for z in ((3.,5.,6.,7.,8.,10.) if n==8 else (2.,3.,4.,4.5,5.,6.)):
                g=Gal(Mb,h,fcl,tab,foot,n,z,N=200); o=g.answers(); E=np.array([q[2] for q in o]); i=int(E.argmin()); u=o[i][1]; X=np.abs(o[i][4]); good=[q for q in o if q[6]<1e-7]
                diff=max(np.max(np.abs(q[1]-u))/np.max(np.abs(u)) for q in good) if good else np.nan
                o_.append(f"z {z:g}: u(h) {np.interp(h,g.f,u):.2f}/{np.interp(h,g.f,g.uN):.2f} X {X.max():.2f} low {min(q[3] for q in good) if good else np.nan:+.2f}/{g.dipole(u):+.2f} diff {diff:.0e}({len(good)})")
            print(f"n {n} Mb {Mb:.0e} h {h/1000:.1f} f {fcl}: "+" | ".join(o_)+f" [{time.time()-t0:.0f} s]",flush=True)
