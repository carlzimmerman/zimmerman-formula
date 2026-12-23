"""Reads end states: density slope of the point-seed run, and inside 0.9 of the edge the mean square speed of the
charge against the most the ordinary matter can hold (virial bound of the hand argument)."""
import numpy as np, sys, os
X=sys.argv[1]; G=4.49850e-12; k2=9.5606e5
p=os.path.join(X,"chk_seed.prof")
if os.path.exists(p):
    d=np.loadtxt(p); m=(d[:,0]>3)&(d[:,0]<100); lr=np.log(d[:,0]); lq=np.log(d[:,1])
    for lo,hi in ((3,30),(5,60),(10,60)):
        m=(d[:,0]>lo)&(d[:,0]<hi); s=np.polyfit(lr[m],lq[m],1)[0]; print("seed: enclosed charge slope %d-%d kpc %.3f -> density slope %.3f"%(lo,hi,s,s-3))
for n,R in [a.split(":") for a in sys.argv[2:]]:
    R=float(R); s=np.loadtxt(os.path.join(X,n+".prof.sh")); r,v,j,m=s[:,0],s[:,1],s[:,2],s[:,3]; d=np.loadtxt(os.path.join(X,n+".prof"))
    i=(r<.9*R)&(r>8); Mb=np.interp(np.log(r[i]),np.log(d[:,0]),d[:,4]); q=np.interp(np.log(r[i]),np.log(d[:,0]),d[:,1]); u=np.interp(np.log(r[i]),np.log(d[:,0]),d[:,2])
    w=m[i]/m[i].sum(); f=np.sum(w*(v[i]**2+(j[i]/r[i])**2))*k2; b=np.sum(w*G*Mb/r[i])*k2
    print("%s: 8 kpc to 0.9R: charge %.2e, inside 0.9R %.2f Mb, rms radial %.0f total %.0f km/s; most held by ordinary matter %.0f km/s (0.37 of it: %.0f)"%(n,m[i].sum(),m[r<.9*R].sum()/2e10,np.sqrt(np.sum(w*v[i]**2)*k2),f**.5,b**.5,(.37*b)**.5))
