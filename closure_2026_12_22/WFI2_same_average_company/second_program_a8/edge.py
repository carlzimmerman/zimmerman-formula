# how much of the 1 Mpc circle of every sky host is really covered by targets
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
from sky_build import F,DC,SAMP
d=fits.open(F,memmap=True)[1].data; a=np.radians(np.asarray(d['RA'],float)); b=np.radians(np.asarray(d['DEC'],float))
X=np.c_[np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)]; T=cKDTree(X); S=np.load('sky_pairs.npz'); out={}
r3=2*np.sin(np.radians(3.5/60)/2)
for s in SAMP:
    ra=np.radians(S[s+'_ra']); de=np.radians(S[s+'_de']); z=S[s+'_z']; ang=1000/(DC(z)/(1+z)*1000)
    p=np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]; e=np.c_[-np.sin(ra),np.cos(ra),0*ra]; n=np.cross(p,e); c=np.zeros(len(z)); c5=np.zeros(len(z)); k=0
    for f in (.25,.5,.75,1.):
        for t in np.arange(12)*np.pi/6+.13*k:
            q=p*np.cos(f*ang)[:,None]+np.sin(f*ang)[:,None]*(np.cos(t)*e+np.sin(t)*n); D,_=T.query(q,distance_upper_bound=r3); ok=np.isfinite(D); c+=ok; c5+=ok*(f<=.5)
        k+=1
    out[s]=c/48; out[s+'_in']=c5/24; print(s,'mean cover',out[s].mean(),'share of hosts with >=0.95',(out[s]>=.95).mean(),'>=.8',(out[s]>=.8).mean(),np.percentile(out[s],[1,5,10,25,50]))
np.savez('edge.npz',**out)
