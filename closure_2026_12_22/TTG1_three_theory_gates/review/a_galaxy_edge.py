"""a_galaxy_edge.py : how close to zero does the lowest (lambda + 2 k^2/V) come in dense early galaxies? The answer is followed up and then down in redshift:
if the two roads differ there are two answers. Usage: foot clumpmass clumpsize(pc) ; f = share of ordinary mass in clumps. Round homogenised galaxy, own solver a_galaxy.py."""
import sys, time, numpy as np
from a_galaxy import *
t0=time.time(); foot=sys.argv[1]; Mc=float(sys.argv[2]); ac=float(sys.argv[3]); tab=Tab(Mc,ac,foot)
print(f"[{foot}] clumps {Mc:.0e} Msun, own size {ac:g} pc. low = lowest over round waves (dipole waves in brackets), at redshift z; two = largest difference between the two roads",flush=True)
for n,zs in ((8,np.arange(4.,9.01,0.2)),(10,np.arange(2.8,6.01,0.2))):
    for Mb in (3e10,1e11,3e11):
        for f in (0.3,1.0):
            row=[]
            for h in (500.,700.,1000.,1400.,2000.,2800.):
                U={}; best=(9e9,); two=0.; neg=[]
                for road in (zs,zs[::-1]):
                    u=None
                    for z in road:
                        g=Gal(Mb,h,f,tab,foot,n,z,N=160,Rmax=max(10*h,8000.)); u0=g.uN.copy() if u is None else u.copy(); u,E,w,X,q,i,dc=g.solve(u0)
                        if z in U:
                            d=np.max(np.abs(U[z][0]-u))/max(np.max(np.abs(u)),1e-3)
                            if d>1e-3 and dc<1e-7 and U[z][2]<1e-7: two=max(two,d)
                        else:
                            U[z]=(u.copy(),w,dc)
                        if dc<1e-7 and w<best[0]: best=(w,z,np.abs(X).max(),u.max())
                        if dc<1e-7 and w<=0: neg.append(round(float(z),1))
                g=Gal(Mb,h,f,tab,foot,n,best[1],N=160,Rmax=max(10*h,8000.)); d=g.dipole(U[best[1]][0])
                row.append(f"h {h/1000:.1f}: {best[0]:+.2f} ({d:+.2f}) z {best[1]:.1f} X {best[2]:.2f} two {two:.0e}"+(f" NEG at z {neg}" if neg else ""))
            print(f"n {n} Mb {Mb:.0e} f {f}: "+" | ".join(row)+f" [{time.time()-t0:.0f} s]",flush=True)
