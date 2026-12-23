import sys; sys.path.insert(0,'BLIND_FOLDER/work')
import pandas as pd, numpy as np, json
from scipy.spatial import cKDTree
from lib import *
c=299792.458
def xyz(ra,dec):
    r,d=np.radians(ra),np.radians(dec); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
s=pd.read_pickle('sga.pkl'); f=pd.read_pickle('fashi.pkl'); a=pd.read_pickle('fa.pkl')
hz=(s.z_leda>-1).values
lite=((s.g_mag_sb26>0)&(s.r_mag_sb26>0)).values
g0=s.g_mag_sb26-3.214*s.ebv; r0=s.r_mag_sb26-2.165*s.ebv; z0=s.z_mag_sb26-1.211*s.ebv
s['gr']=g0-r0; s['lr']=3.4215195257945465+(22.5-r0)/2.5+.7547362145700331*(s.gr-.6)
s['lz']=np.where(s.z_mag_sb26>0,3.401939359923563+(22.5-z0)/2.5+.004148737016673142*(s.gr-.6),np.nan)
gg=-2.5*np.log10(np.clip(s.flux_g,1e-9,None))+22.5-3.214*s.ebv; rr=-2.5*np.log10(np.clip(s.flux_r,1e-9,None))+22.5-2.165*s.ebv
s['lr_tot']=3.4215195257945465+(22.5-rr)/2.5+.7547362145700331*(gg-rr-.6)
q0=.2
s['inc']=np.degrees(np.arccos(np.sqrt(np.clip((s.ba**2-q0**2)/(1-q0**2),0,1))))
S=xyz(s.ra,s.dec); T=cKDTree(S)
z_s=s.z_leda.values*c
def match(ra,dec,cz,R1=1.5,V=500,R2=1.5,k=8):
    P=xyz(ra,dec); d,i=T.query(P,k=k,distance_upper_bound=np.radians(R1/60)); ok=np.isfinite(d); ii=np.where(ok,i,0)
    h=hz[ii]&ok&(np.abs(z_s[ii]-np.asarray(cz)[:,None])<V)&lite[ii]; u=(~hz[ii])&ok&lite[ii]&(np.degrees(d)*60<R2)
    n=np.arange(len(P)); j=np.where(h.any(1),ii[n,np.argmax(h,1)],np.where(u.any(1),ii[n,np.argmax(u,1)],-1))
    return j,h.any(1),np.where(h.any(1),d[n,np.argmax(h,1)],d[n,np.argmax(u,1)])*180/np.pi*60
def neighbours(j,cz,V=500,R=3.):
    out=np.zeros(len(j),bool)
    for k,l in enumerate(T.query_ball_point(S[j],np.radians(R/60))):
        l=np.array([q for q in l if q!=j[k]],int)
        if len(l): out[k]=(hz[l]&(np.abs(z_s[l]-cz[k])<V)).any()
    return out
COL=['gr','lr','lz','lr_tot','inc','ba','ebv','d26','r_sma50','sersic','morphtype','group_mult','galaxy','r_mag_sb26','z_leda','type']
if __name__=='__main__':
    n=f[~f.fashi_id.isin(set(a.FASHI_ID))].reset_index(drop=True)
    j,known,sep=match(n.ra,n.dec,n.v_opt); has=j>=0; print('new with star mass',has.sum())
    n=n[has].reset_index(drop=True); j=j[has]; n['knownz']=known[has]; n['sep']=sep[has]; n['j']=j
    for k in COL: n['s_'+k]=s[k].values[j]
    m=(n.distance>15)&(n.mass>7); print('dist',m.sum()); n=n[m]
    m=(n.snr>=15)&(n.W_50_err<.1*n.W_50); print('snr',m.sum()); n=n[m]
    m=(n.s_inc>=45)&(n.s_inc<=80); print('tilt',m.sum()); n=n[m]
    m=n.s_ebv<.15; print('dust',m.sum()); n=n[m]
    m=~n.fashi_id.isin(set(W['used'])); print('calibrators out',m.sum()); n=n[m]
    # one atlas galaxy matched twice: keep nearest
    n=n.sort_values('sep').drop_duplicates('j').reset_index(drop=True); print('one per atlas galaxy',len(n))
    n['nb']=neighbours(n.j.values,n.v_opt.values); print('no neighbour',(~n.nb).sum())
    n['ms']=n.s_lr+2*np.log10(n.distance)+np.log10(.5); n['mg']=n.mass+L3; n['mt']=np.log10(10**n.ms+10**n.mg)
    m=(n.mt>9)&(n.mt<11.5); print('mass range',(m&~n.nb).sum(), 'with neighbours',m.sum())
    q=n[m&~n.nb]; print('by mass',np.histogram(q.mt,[9,9.5,10,10.5,11,11.5])[0],'spread of x',np.std(q.mg-q.ms-usual(q.mt)),'mean x by mass',[round(float((q.mg-q.ms-usual(q.mt))[(q.mt>a)&(q.mt<a+.5)].median()),3) for a in np.arange(9,11.5,.5)])
    print('known z share',q.knownz.mean(),'duplicated names',q.s_galaxy.duplicated().sum())
    n.to_pickle('sample_all.pkl')
