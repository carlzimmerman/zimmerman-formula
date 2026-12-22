from common import *
rows=[]
with open(GIVEN+"ps1_rrlyrae_table5_subset.tsv") as f:
    for line in f:
        if line.startswith('#') or not line.strip(): continue
        p=line.rstrip('\n').split('\t')
        try: rows.append([float(x) for x in p[:5]])
        except ValueError: continue
a=np.array(rows); print("rows",a.shape)
s=a[a[:,2]>0.9]; print("S3ab>0.9",len(s))
l,b=eq2gal(s[:,0],s[:,1]); L,B=gal2sgr(l,b); lt=(360-L)%360; d=10**((s[:,4]-10)/5)   # DM = 5 log10(d/10pc); kpc = 10^((DM-10)/5)
np.savez(WORK+"rrl.npz",l=l,b=b,L=L,B=B,lt=lt,d=d)
# checks: astropy conversion, Sgr position
from astropy.coordinates import SkyCoord; import astropy.units as u
c=SkyCoord(s[:5,0]*u.deg,s[:5,1]*u.deg,frame='icrs').galactic; print("astropy-mine l,b",np.abs(c.l.deg-l[:5]).max(),np.abs(c.b.deg-b[:5]).max())
sg=eq2gal(np.array([283.8313]),np.array([-30.5453])); print("Sgr l,b",sg,"Lambda,Beta",gal2sgr(*sg)); print("pole of stream plane (l,b):",lonlat(A_SGR[2]), "debris plane pole asked 275,-14")
m=np.abs(B)<9
for lo in range(0,360,10):
    k=m&(lt>=lo)&(lt<lo+10); h,_=np.histogram(d[k],bins=np.arange(10,140,10)); print("lt %3d-%3d n=%4d"%(lo,lo+10,k.sum()),h)
