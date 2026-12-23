import pandas as pd, numpy as np
from scipy.spatial import cKDTree
s=pd.read_pickle('sga.pkl'); f=pd.read_pickle('fashi.pkl'); a=pd.read_pickle('fa.pkl')
c=299792.458
f['ia']=f.fashi_id.isin(set(a.FASHI_ID))
# distance scale
z=f.z_opt; 
for lo,hi in[(.01,.02),(.03,.04),(.05,.06),(.07,.08)]:
    m=(z>lo)&(z<hi); Dc=f.distance/(1+z); print('H0-like cz/Dc*(1-0.235z)',lo,np.median(c*z[m]*(1-0.235*z[m])/Dc[m]))
print('mass check', np.median(f.mass-np.log10(2.356e5*f.distance**2*f.S_bf/1e3)), np.std(f.mass-np.log10(2.356e5*f.distance**2*f.S_bf/1e3)), np.median(f.mass-np.log10(2.356e5*f.distance**2*f.S_sum/1e3)))
print('in ALFALFA',f.ia.sum(),'not',(~f.ia).sum())
def xyz(ra,dec):
    r,d=np.radians(ra),np.radians(dec); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
s['hasz']=s.z_leda>-1
s['lite']=(s.g_mag_sb26>0)&(s.r_mag_sb26>0)
s['lite2']=(s.flux_g>0)&(s.flux_r>0)
print(s.hasz.sum(),(s.hasz&s.lite).sum(),(s.lite2&s.hasz).sum())
ss=s[s.hasz].reset_index(drop=True); T=cKDTree(xyz(ss.ra,ss.dec))
n=f[~f.ia].reset_index(drop=True); P=xyz(n.ra,n.dec)
d,i=T.query(P,k=8,distance_upper_bound=np.radians(3/60.))
sep=np.degrees(d)*60; ok=np.isfinite(d); ii=np.where(ok,i,0)
dv=np.where(ok,np.abs(c*ss.z_leda.values[ii]-n.v_opt.values[:,None]),1e9)
lite=ss.lite.values[ii]&ok; lite2=ss.lite2.values[ii]&ok
for R in(1,1.5,2,3):
    for V in(200,300,500,600,1000):
        g=(sep<R)&(dv<V)
        print(R,V,(g.any(1)).sum(),((g&lite).any(1)).sum(),((g&lite2).any(1)).sum())
