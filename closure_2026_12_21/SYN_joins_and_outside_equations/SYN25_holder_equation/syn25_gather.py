"""SYN25, added after the cells were seen, no vote: from how far out can held charge be gathered? Shells start at rest in radius at k times their resting radii, turning at 0.3 of the round speed there, and run 13 Gyr with alpha = 10.
python3 -B syn25_gather.py <footing>      Footings never pooled; kappa = 1/2 FITTED."""
import sys,json,numpy as np
from syn25_shells import *
ft=sys.argv[1]; res=[]; N=1000
for M in GAL:
    for k in (1.5,2.,3.,5.):
        rh,X=GAL[M]; r,re=rest(M,rh,X*M,A0[ft],N); r=r*k; a,Mb=matter(M,rh); J=.3*r*np.sqrt(G*Mb(r)/r); R=np.geomspace(2.,.8*re,8); O,c=go(r,0*r,J,np.full(N,X*M/N),M,rh,A0[ft],10.,tend=13.,R=R); y=G*Mb(R)/R**2; D=np.log10(G*(Mb(R)+O[:,1:9])/R**2/law(y,A0[ft])); good=(abs(D)<=.1).all(1); i=np.flatnonzero(~good); ts=float(O[i[-1]+1,0]) if len(i) and i[-1]+1<len(O) else None; row=dict(M=M,stretch=k,edge=float(re),at_5_8_13_Gyr=[D[np.argmin(abs(O[:,0]-t))].round(3).tolist() for t in (5,8,13)],on_the_law_from_Gyr=ts); res.append(row); print(ft,f"{M:.0e}","stretched",k,"on the law from",ts,"Gyr; off at 8 Gyr",D[np.argmin(abs(O[:,0]-8))].round(2),"at 13",D[-1].round(2),flush=True)
json.dump(res,open(f"{HERE}/parts/gather_{ft}.json","w"))
