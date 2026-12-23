"""SYN26, no vote: how fast must a stream fall through the Milky Way's halo to pay for joining its clock (way F: w^2/2 >= Xi)? Law halo inside R_3 only. python3 -B syn26_pay.py      Footings never pooled; kappa = 1/2 FITTED."""
import os,sys,json,math,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE+"/../SYN25_holder_equation")
import syn25_drift as D
from syn25_drift import S,A0
out={}
for ft in A0:
    a,b,rt,cut,R3,r3=S.galaxies(ft,"main",250.)
    for nm,z,R in (("Milky Way",a,R3),("Clouds",b,r3)):
        r=S.RQ; Q=D.law_charge(z[0],A0[ft]); Q3=np.interp(math.log(R),S.LQ,Q); Q=np.where(r<R,Q,Q3); s=S.G*Q/r**2/A0[ft]; k=r>3; p=A0[ft]*s/(1-np.minimum(s,.98)); xi=np.concatenate([np.cumsum((.5*(p[1:]+p[:-1])*np.diff(r))[::-1])[::-1],[0]])+S.G*Q3/r[-1]; w={x:float(np.sqrt(2*np.interp(x,r,xi))) for x in (10,20,30,47,70,100)}; out[f"{ft} {nm}"]=dict(edge=R,speed_needed=w); print(ft,nm,"law inside",round(R,1),"kpc; speed that pays for joining, km/s, at",{x:round(v) for x,v in w.items()})
json.dump(out,open(HERE+"/parts/pay.json","w"))
