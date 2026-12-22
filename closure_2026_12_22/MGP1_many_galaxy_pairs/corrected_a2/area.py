"""MGP1 addendum A2: the sky area of the DESI DR1 BGS group catalogue, measured three ways. python3 -B area.py <catalogue.fits>"""
import numpy as np, sys
from astropy.io import fits
from scipy.spatial import cKDTree
F = sys.argv[1]   # bgs-groups-dr1-v1.0.fits
h=fits.open(F,memmap=True); D=h[1].data; print(h[1].columns.names)
for hh in h: print({k:v for k,v in hh.header.items() if any(s in k.upper() for s in ("AREA","SKY","FRAC","DEG","FOOT"))})
ra,de,z,ap,fl,vm=(np.array(D[k]).astype(float) for k in ("RA","DEC","Z","APP_MAG_R","Z_ASSIGNED_FLAG","VMAX"))
print("n",len(ra),"mag pct",np.percentile(ap,[0,.1,50,99.9,100]))
# 1. equal-area cells: ra x sin(dec); occupied area against cell size, and the Poisson chance of an empty cell
s=np.sin(np.radians(de)); ALL=41252.961
for side in (2.,1.,.5,.35,.25,.18,.125):
    nr=int(round(360/side)); ns=int(round(2/np.radians(side))); i=np.minimum((ra/360*nr).astype(int),nr-1)*ns+np.minimum(((s+1)/2*ns).astype(int),ns-1); c=np.bincount(i,minlength=nr*ns); a=ALL/(nr*ns); occ=(c>0).sum()*a; m=np.median(c[c>0]); half=(c>m/2).sum()*a
    # interior density: cells whose 8 neighbours are all occupied
    g=(c>0).reshape(nr,ns); inn=g.copy()
    for x in (-1,0,1):
        for y in (-1,0,1): inn&=np.roll(np.roll(g,x,0),y,1)
    cd=c.reshape(nr,ns)[inn]; print(f"cell {side:5.3f} deg: occupied {occ:7.0f}  above half median {half:7.0f}  inner cells: mean density {cd.mean()/a if inn.any() else 0:6.1f}/deg2 -> effective area {len(ra)/(cd.mean()/a) if inn.any() else 0:7.0f} (inner {inn.sum()*a:.0f})")
# 2. random points: share with n in 6' and 10', and density weighted
rng=np.random.default_rng(11); N=1000000; u=lambda r,sd:np.c_[np.sqrt(1-sd**2)*np.cos(r),np.sqrt(1-sd**2)*np.sin(r),sd]
T=cKDTree(u(np.radians(ra),s)); q=u(rng.random(N)*2*np.pi,rng.uniform(-1,1,N))
for am in (3,5,8):
    n=T.query_ball_point(q,2*np.sin(np.radians(am/60)/2),workers=6,return_length=True); d=n/(np.pi*(am/60)**2); f=n>0; print(f"{am} arcmin: any {f.mean()*ALL:.0f}; >half the median {(d>np.median(d[f])/2).mean()*ALL:.0f}; median density where any {np.median(d[f]):.0f}/deg2 -> {len(ra)/np.median(d[f]):.0f}")
print("bright part r<19.5:",(ap<19.5).sum(),"/ 850 per deg2 =",(ap<19.5).sum()/850.)
# 3. VMAX
zz=np.linspace(0,1.2,6001);E=np.sqrt(.3*(1+zz)**3+.7);chi=np.r_[0,np.cumsum(.5*(1/E[1:]+1/E[:-1])*np.diff(zz))]*299792.458/100
print("VMAX pct",np.percentile(vm,[0,1,50,99,100]))
for a,b in ((.05,.06),(.1,.11),(.2,.21),(.3,.31),(.4,.41)):
    k=(z>a)&(z<b); r=vm[k]/(4*np.pi/3*np.interp(z[k],zz,chi)**3)*ALL; print(a,k.sum(),"area from VMAX, lowest 0.5,1,2,5 pct",np.percentile(r,[.5,1,2,5]).round(0))
