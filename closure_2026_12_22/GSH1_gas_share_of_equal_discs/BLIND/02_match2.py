import pandas as pd, numpy as np
from scipy.spatial import cKDTree
s=pd.read_pickle('sga.pkl'); f=pd.read_pickle('fashi.pkl'); a=pd.read_pickle('fa.pkl')
c=299792.458
def xyz(ra,dec):
    r,d=np.radians(ra),np.radians(dec); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
s['hasz']=s.z_leda>-1
s['lite']=(s.g_mag_sb26>0)&(s.r_mag_sb26>0); s['lite2']=(s.flux_g>0)&(s.flux_r>0)
T=cKDTree(xyz(s.ra,s.dec))
n=f[~f.fashi_id.isin(set(a.FASHI_ID))].reset_index(drop=True); P=xyz(n.ra,n.dec)
d,i=T.query(P,k=8,distance_upper_bound=np.radians(4/60.))
sep=np.degrees(d)*60; ok=np.isfinite(d); ii=np.where(ok,i,0)
hz=s.hasz.values[ii]&ok
dv=np.where(hz,np.abs(c*s.z_leda.values[ii]-n.v_opt.values[:,None]),1e9)
lite=s.lite.values[ii]&ok; lite2=s.lite2.values[ii]&ok
snr=((n.snr>=15)&(n.W_50_err<0.1*n.W_50)).values
q=0.2
ci=np.sqrt(np.clip((s.ba.values**2-q*q)/(1-q*q),0,1)); inc=np.degrees(np.arccos(ci))
for R in(1,1.5,2,3):
  for V in(300,500,600,1000):
    for noz in (0,1):
      for L,ln in((lite,'mag26'),(lite2,'flux')):
        g=(sep<R)&((dv<V)|((~hz)&ok if noz else False))&L
        has=g.any(1); j=np.where(has,ii[np.arange(len(n)),np.argmax(g,1)],0)
        m1=has&(n.distance>15)&(n.mass>7); m2=m1&snr; m3=m2&(inc[j]>45)&(inc[j]<80); m4=m3&(s.ebv.values[j]<.15)
        print(R,V,noz,ln,has.sum(),m1.sum(),m2.sum(),m3.sum(),m4.sum())
