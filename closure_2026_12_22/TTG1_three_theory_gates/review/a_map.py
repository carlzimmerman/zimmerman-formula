"""a_map.py : which galaxies have two static fields? Coarse walk down in redshift to find where the pull switches on, then a fine walk both ways. Usage: foot n Mclump size ; share f and galaxies below."""
import sys, time, numpy as np
from a_galaxy import *
t0=time.time(); foot=sys.argv[1]; n=int(sys.argv[2]); Mc,ac=map(float,sys.argv[3:5]); tab=Tab(Mc,ac,foot); fs=[float(x) for x in sys.argv[5].split(",")]; Ms=[float(x) for x in sys.argv[6].split(",")]; hs=[float(x) for x in sys.argv[7].split(",")]
print(f"[{foot}] n {n}, clumps {Mc:.0e} Msun {ac:g} pc; per galaxy: redshifts with two fields (width) or lowest (lambda+2k^2/V); d = mean ordinary density inside the half-mass radius, Msun/pc^3",flush=True)
def go(Mb,h,f,z,u0,N=140):
    g=Gal(Mb,h,f,tab,foot,n,z,N=N,Rmax=max(9*h,7000.)); u,E,w,X,q,i,dc=g.solve(g.uN.copy() if u0 is None else u0); return u,w,np.abs(X).max(),dc
for Mb in Ms:
    for f in fs:
        row=[]
        for h in hs:
            zc=np.arange(3.,12.1,0.5) if n==8 else np.arange(2.,8.1,0.4); u=None; tr=[]
            for z in zc: u,w,X,dc=go(Mb,h,f,z,u); tr.append((z,X,w))
            on=[z for z,X,w in tr if X>0.25]; zt=(on[-1] if on else zc[0]); fine=np.round(np.arange(zt-0.45,zt+0.91,0.05),3); R=[{},{}]; lo=(9e9,0)
            for S,road in zip(R,(fine,fine[::-1])):
                u=None
                for z in road:
                    u,w,X,dc=go(Mb,h,f,z,u); S[z]=(u.copy(),dc); lo=min(lo,(w,z)) if dc<1e-7 else lo
            two=[z for z in fine if max(R[0][z][1],R[1][z][1])<1e-7 and np.max(np.abs(R[0][z][0]-R[1][z][0]))>1e-2*np.max(R[0][z][0])]
            row.append(f"h {h/1000:.1f} (d {0.5*Mb/(4.19*(2.67*h)**3):.2f}): "+(f"TWO z {two[0]:.2f}-{two[-1]:.2f}" if two else f"{lo[0]:+.2f} at {lo[1]:.2f}"))
        print(f"Mb {Mb:.0e} f {f}: "+" | ".join(row)+f" [{time.time()-t0:.0f} s]",flush=True)
