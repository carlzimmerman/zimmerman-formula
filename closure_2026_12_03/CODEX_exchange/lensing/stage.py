"""Restack KiDS shear in the physical Figure 3 annuli for z=.25 to .35."""
import sys
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
from compare import DATA, EDGES, KPC, G, MS

c = 2.998e8
units = 4*np.pi*G*1000*KPC/c**2
source = DATA/"KiDS_DR4.1_SOM_gold_WL_cat.fits"
ref = dict(np.load(DATA/"cfg110_perlens.npz"))
lens = dict(np.load(DATA/"lr_lenses.npz"))
ids = np.flatnonzero(abs(lens["z"]-.30)<=.05)

def angle(ra):
    return np.deg2rad(np.where(ra>300,ra-360,ra))

chunks = []
with fits.open(source,memmap=True) as hdus:
    rows = hdus[1].data
    for start in range(0,len(rows),200000):
        sl = rows[start:start+200000]
        use = sl["Z_B"]>.45
        names = ["RAJ2000","DECJ2000","Z_B","e1","e2","weight"]
        chunks.append(np.array([sl[name][use] for name in names],float))
ra,de,z,e1,e2,w = np.concatenate(chunks,axis=1)
del chunks
ra = angle(ra)
de = np.deg2rad(de)
grid = np.linspace(0.,np.max(z),10001)
invE = (.3*(1+grid)**3+.7)**-.5
dist = c/70000 * np.r_[0.,np.cumsum((invE[1:]+invE[:-1])*.5*np.diff(grid))]
chi = np.interp(z,grid,dist)
tree = cKDTree(np.column_stack((ra,de)))
print(len(ids),"lenses",len(z),"sources after z cut",flush=True)
values = np.zeros((len(ids),3,12),np.float32)
errmax,verified = 0.,0
for ix,i in enumerate(ids):
    center = (angle(lens["ra"][i]).item(),np.deg2rad(lens["dec"][i]))
    cd = np.cos(center[1])
    dl = lens["chi"][i]/(1+lens["z"][i])
    # Enlarging the search by 1/cos(dec) removes the June tree's directional
    # cutoff. Reapply the physical radial cut after the flat-sky rotation.
    take = np.array(tree.query_ball_point(center,3/dl/cd),int)
    take = take[z[take]>lens["z"][i]+.2]
    if len(take)<5:
        continue
    x = (ra[take]-center[0])*cd
    y = de[take]-center[1]
    r2 = x*x+y*y
    radius = 1000*dl*np.sqrt(r2)
    ct,st = (x*x-y*y)/r2,2*x*y/r2
    inv = units*dl*(1-lens["chi"][i]/chi[take])
    tangential = w[take]*inv*(e2[take]*st-e1[take]*ct)
    cross = w[take]*inv*(e1[take]*st+e2[take]*ct)
    weight = w[take]*inv**2
    col = np.searchsorted(EDGES[3:],radius,side="right")-1
    keep = (col>=0)&(col<12)
    for j,a in enumerate([tangential,cross,weight]):
        values[ix,j] = np.bincount(col[keep],weights=a[keep],minlength=12)
    if ix%200==0 and abs(center[0])>3/dl/cd:
        acc = G*MS*lens["Mgal"][i]/(radius*KPC)**2
        old = np.searchsorted(ref["gbar_edges"],acc,side="right")-1
        match = ((x/cd)**2+y*y <= (3/dl)**2) & (old>=0) & (old<15)
        for key,vec in [("WG",tangential),("WW",weight)]:
            row = np.bincount(old[match],weights=vec[match],minlength=15)
            scale = np.max(abs(ref[key][i]))
            if scale:
                errmax = max(errmax,np.max(abs(row-ref[key][i]))/scale)
        verified += 1
print("staging replays",verified,"maximum relative error",errmax,flush=True)
assert verified>=100 and errmax<1e-4
assert np.isfinite(values).all()
with open(sys.argv[1],"xb") as f:
    np.savez_compressed(f,index=ids,sums=values)
