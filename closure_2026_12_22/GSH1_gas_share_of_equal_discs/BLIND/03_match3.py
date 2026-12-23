import pandas as pd, numpy as np, itertools
from scipy.spatial import cKDTree
s=pd.read_pickle('sga.pkl'); f=pd.read_pickle('fashi.pkl'); a=pd.read_pickle('fa.pkl')
c=299792.458
def xyz(ra,dec):
    r,d=np.radians(ra),np.radians(dec); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
hzs=(s.z_leda>-1).values
lite=((s.g_mag_sb26>0)&(s.r_mag_sb26>0)).values
S=xyz(s.ra,s.dec); T=cKDTree(S)
n=f[~f.fashi_id.isin(set(a.FASHI_ID))].reset_index(drop=True); P=xyz(n.ra,n.dec)
d,i=T.query(P,k=8,distance_upper_bound=np.radians(4/60.))
sep=np.degrees(d)*60; ok=np.isfinite(d); ii=np.where(ok,i,0)
hz=hzs[ii]&ok; cz=n.v_opt.values
dv=np.where(hz,np.abs(c*s.z_leda.values[ii]-cz[:,None]),1e9)
L=lite[ii]&ok
snr=((n.snr>=15)&(n.W_50_err<0.1*n.W_50)).values
ci=np.sqrt(np.clip((s.ba.values**2-.04)/.96,0,1)); inc=np.degrees(np.arccos(ci)); ebv=s.ebv.values
def ordm(j):
    g=s.g_mag_sb26.values[j]-3.214*ebv[j]; r=s.r_mag_sb26.values[j]-2.165*ebv[j]
    l=3.4215195+(22.5-r)/2.5+0.7547362*(g-r-.6)+2*np.log10(n.distance.values)
    ms=l+np.log10(.5); mg=n.mass.values+np.log10(1.33); return ms,mg
def nb(j,sel,V,R,noz):
    out=np.zeros(len(n),bool); w=np.where(sel)[0]
    lst=T.query_ball_point(S[j[w]],np.radians(R/60.))
    for k,l in zip(w,lst):
        l=np.array([q for q in l if q!=j[k]],int)
        if len(l)==0: continue
        dz=np.abs(c*s.z_leda.values[l]-cz[k])<V
        out[k]=(dz|((~hzs[l]) if noz else False)).any()
    return out
def run(R1,V,R2,order,light_first=True):
    g1=(sep<R1)&(dv<V); g2=(sep<R2)&(~hz)&ok
    if light_first: g1&=L; g2&=L
    if order=='near': g=g1|g2; has=g.any(1); j=np.where(has,ii[np.arange(len(n)),np.argmax(g,1)],0)
    elif order=='zfirst':
        h1=g1.any(1); h2=g2.any(1); has=h1|h2
        j=np.where(h1,ii[np.arange(len(n)),np.argmax(g1,1)],np.where(h2,ii[np.arange(len(n)),np.argmax(g2,1)],0))
    elif order=='nearest_only': # nearest atlas object, must be consistent
        has=(g1|g2)[:,0]; j=ii[:,0]
    if not light_first: has&=lite[j]
    m1=has&(n.distance>15)&(n.mass>7); m2=m1&snr; m3=m2&(inc[j]>=45)&(inc[j]<=80); m4=m3&(ebv[j]<.15)
    return has,j,m1,m2,m3,m4
if __name__=='__main__':
    print('target 37990 37698 18470 10707 10613 8835 8523')
    for R1,V,R2,o,lf in [(1.5,500,1,'zfirst',1),(1.5,300,1.5,'zfirst',1),(1.5,300,1.5,'near',0),(1.5,300,1.5,'zfirst',0),(1.5,500,1.5,'near',0),(2,300,1,'zfirst',1),(2,500,1,'zfirst',1),(1.5,300,1.5,'nearest_only',0),(2,300,2,'nearest_only',0),(3,500,1,'zfirst',1)]:
        has,j,m1,m2,m3,m4=run(R1,V,R2,o,lf); ms,mg=ordm(j)
        mt=np.log10(10**ms+10**mg)
        r=[has.sum(),m1.sum(),m2.sum(),m3.sum(),m4.sum()]
        for VV,noz in((500,0),(500,1)):
            q=m4&~nb(j,m4,VV,3,noz); r+=[q.sum(),(q&(mt>9)&(mt<11.5)).sum()]
        print(R1,V,R2,o,lf,r,flush=True)
