"""WFI2 addendum A6, step 1: the sky area of the catalogue. (a) the catalogue's own VMAX for galaxies right at the magnitude limit, (b) density where the coverage is full on small scales, (c) a pixel map corrected for Poisson empties"""
import os
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
R=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); S=41252.96
D=fits.open(R+"/_external_data/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits",memmap=True)[1].data
ra,de,z,ap,V=[np.array(D[k]).astype(float) for k in("RA","DEC","Z","APP_MAG_R","VMAX")]; N=len(ra)
zz=np.linspace(0,.6,6001); 
def chi(z,Om): E=np.sqrt(Om*(1+zz)**3+1-Om); return np.interp(z,zz,np.r_[0,np.cumsum(.5*(1/E[1:]+1/E[:-1])*np.diff(zz))])*2997.92458
for Om in (.25,.30,.315):
    o=[]
    for a,b in ((.05,.1),(.1,.15),(.15,.2),(.2,.25),(.25,.3),(.3,.35)):
        k=(z>a)&(z<b)&(ap>19.48)&(ap<19.5); o.append(np.median(V[k]/(4*np.pi/3*chi(z[k],Om)**3))*S)
    print(f"(a) Om {Om}: area from VMAX at the magnitude limit, by redshift:"," ".join(f"{x:6.0f}" for x in o),"counts",k.sum())
v=lambda r,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
P=v(ra,de); T=cKDTree(P); g=np.random.default_rng(77); n=600000; x=v(g.uniform(0,360,n),np.degrees(np.arcsin(g.uniform(-1,1,n))))
cnt=lambda y,r:np.asarray(T.query_ball_point(y,np.radians(r/60),return_length=True,workers=4))
q=np.flatnonzero(cnt(x,6.)>0)
for rr in (6.,10.):
    c=cnt(x[q],rr)/(np.pi*(rr/60)**2); h,e=np.histogram(c,np.arange(0,1800,50)); print(f"(b) {rr} arcmin circles, density histogram per 50/sq deg (all touched points {len(q)}):",h.tolist())
# points whose 6' circle is full in 8 octants on 4..12 arcmin with small probes: no empty 3' probe
up=np.array([0,0,1.])
def ring(y,r,m):
    e1=np.cross(up,y); e1/=np.linalg.norm(e1,axis=1)[:,None]; e2=np.cross(y,e1)
    for t in np.arange(m)*2*np.pi/m: w=y+np.tan(np.radians(r/60))*(np.cos(t)*e1+np.sin(t)*e2); yield w/np.linalg.norm(w,axis=1)[:,None]
y=x[q[:30000]]
for lim in (1,3,5,7):
    ok=cnt(y,4.)>=lim
    for r,m in ((8.,8),(16.,12),(24.,18)):
        for w in ring(y,r,m): ok&=cnt(w,4.)>=lim
    d=cnt(y[ok],20.)/(np.pi*(20/60)**2); print(f"(b) no 4-arcmin probe within 24 arcmin below {lim}: {ok.sum()} points, density {d.mean():.0f} +- {d.std()/max(ok.sum(),1)**.5:.0f}, N/density {N/d.mean():.0f}")
# at the galaxies' own places in a volume-limited way: how much of the sample lies in half covered places
c=cnt(P[g.permutation(N)[:200000]],6.)/(np.pi*.01); print("density around galaxies, percentiles 5 25 50 75 95:",np.percentile(c,[5,25,50,75,95]).round())
