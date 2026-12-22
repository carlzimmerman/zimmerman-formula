"""a_galaxy_push.py : finer redshift steps and extreme objects; f = 1: every gram of ordinary matter in compact clumps of 1e6 Msun, 3 pc."""
import sys, time, numpy as np
from a_galaxy import *
t0=time.time(); foot=sys.argv[1]; tab=Tab(1e6,3.,foot); print(f"[{foot}] lowest (lambda + 2 k^2/V) over redshift, round / dipole waves; > 0 wanted",flush=True)
for shape,Mb,h,why in (("exp",1e10,1000.,"compact galaxy"),("exp",1e11,2000.,"massive compact"),("exp",3e11,4000.,"heaviest galaxies"),("ball",1e11,6000.,"even ball"),("ball",3e11,10000.,"even ball"),("exp",1e12,8000.,"absurd"),("ball",3e12,20000.,"absurd even ball")):
    for n,zs in ((8,np.arange(4.5,8.01,0.25)),(10,np.arange(3.,5.6,0.25))):
        best=(9e9,)
        for z in zs:
            g=Gal(Mb,h,1.,tab,foot,n,z,N=200,Rmax=(max(12*h,8000.) if shape=="exp" else 4*h))
            if shape=="ball":
                r=1/(1+np.exp((g.c-h)/(0.08*h))); r*=Mb/np.sum(r*g.Vc); g.rho=r; g.n=np.interp(g.f,g.c,r)/tab.M; g.s=4*np.pi*G*r*MS/PC**3*PC/A0[foot]; g.uN=np.linalg.solve(g.Div,g.s)
            a=[g.solve(g.uN.copy()),g.solve(0.02*g.uN)]; i=0 if a[0][1]<=a[1][1] else 1; u=a[i][0]; lo=min(q[2] for q in a if q[6]<1e-7) if any(q[6]<1e-7 for q in a) else np.nan; d=g.dipole(u); df=np.max(np.abs(a[0][0]-a[1][0]))/np.max(np.abs(u))
            m=min(lo,d)
            if m<best[0]: best=(m,z,lo,d,np.abs(a[i][3]).max(),df)
        print(f"{why:18s} {shape} {Mb:.0e} Msun, {h/1000:.0f} kpc, n {n}: lowest {best[0]:+.3f} at z {best[1]:.2f} (round {best[2]:+.3f}, dipole {best[3]:+.3f}, largest X {best[4]:.2f}, two starts differ {best[5]:.0e})  mean density inside h {Mb*(0.08 if shape=='exp' else 1)/(4.19*h**3):.3f}/pc^3 [{time.time()-t0:.0f} s]",flush=True)
