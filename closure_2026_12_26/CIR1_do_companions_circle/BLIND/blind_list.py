# Builds list A (blind second program). Run from the repo root.
import numpy as np, glob
from scipy.spatial import cKDTree
from astropy.io import fits
X='_external_data/'; O='closure_2026_12_26/CIR1_do_companions_circle/BLIND/'
C=299792.458
def vec(ra,de):
    r,d=np.radians(ra),np.radians(de); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
def ch(sec): return 2*np.sin(np.radians(sec/3600)/2)
def match(u,z,U,Z,sec,dv,val=None,k=4):
    """nearest entry of (U,Z) inside sec and dv; index or -1"""
    d,i=cKDTree(U).query(u,k=k,distance_upper_bound=ch(sec),workers=1)
    ok=np.isfinite(d); j=np.where(ok,i,0)
    ok&=np.abs(Z[j]-z[:,None])*C/(1+z[:,None])<dv
    f=ok.argmax(1); return np.where(ok.any(1),j[np.arange(len(u)),f],-1)
n=np.load(X+'cgs1/near.npz'); u=n['u']; u=u/np.linalg.norm(u,axis=1)[:,None]; z=n['cz']/C; lm=n['lm']; src=n['src']
print('near',len(u),'finite lm',np.isfinite(lm).sum())
# once each again at 8 arcsec, 500 km/s, best source first
p=cKDTree(u).query_pairs(ch(8),output_type='ndarray')
p=p[np.abs(z[p[:,0]]-z[p[:,1]])*C<500]
print('left-over doubles at 8 arcsec, 500 km/s',len(p),'by source',[(a,b,int(((src[p].min(1)==a)&(src[p].max(1)==b)).sum())) for a in range(5) for b in range(a,5)])
drop=np.zeros(len(u),bool)
for a,b in p:
    if drop[a] or drop[b]: continue
    drop[b if src[a]<=src[b] else a]=True
u,z,lm,src=u[~drop],z[~drop],lm[~drop],src[~drop]
S=np.load(X+'sup2/sdss.npz'); SU=vec(S['ra'],S['dec'])
L=[]
for f in sorted(glob.glob(X+'lam1_sdss_specobj_2026_11_03/*.csv')):
    h=open(f).readlines()
    h=[l for l in h if not l.startswith('#')]
    if len(h)<2: print('short',f); continue
    c=h[0].strip().split(','); ii=[c.index(k) for k in('ra','dec','z')]
    L+= [[float(l.split(',')[i]) for i in ii] for l in h[1:] if l.count(',')>=3]
L=np.array(L); print('specobj',L.shape,L.min(0),L.max(0))
QU=np.r_[SU,vec(L[:,0],L[:,1])]; QZ=np.r_[S['z'],L[:,2]]
sd=(match(u,z,QU,QZ,8,500,k=8)>=0)|(src==2)
print('SDSS had it',sd.sum(),'by source',[int(sd[src==k].sum()) for k in range(5)])
G=fits.open(X+'desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits',memmap=True)[1].data
fl=np.array(G['Z_ASSIGNED_FLAG']); print('flags',np.unique(fl,return_counts=True))
gz=np.array(G['Z'],float); gm=np.array(G['LOGMSTAR'],float); gr,gd=np.array(G['RA'],float),np.array(G['DEC'],float); mr=np.array(G['ABS_MAG_R'],float)
own=(fl==0)|(fl==-1)
np.savez(O+'bgs_blind.npz',ra=gr,dec=gd,z=gz,m=gm,mr=mr,fl=fl)
near=own&(gz<.11); GU=vec(gr[near],gd[near])
m=np.full(len(u),np.nan); how=np.zeros(len(u),int)
i=match(u,z,SU,S['z'],3,300); ok=i>=0; m[ok]=S['lm'][i[ok]]; how[ok]=1; ms=np.where(ok,S['lm'][i],np.nan)
i=match(u,z,GU,gz[near],3,300); ok=i>=0; mg=np.where(ok,gm[near][i],np.nan); ok&=how==0; m[ok]=mg[ok]; how[ok]=2
bad=how>0; bad&=~((m>4)&(m<13)); print('odd masses',bad.sum()); m[bad]=np.nan; how[bad]=0
b=np.isfinite(ms)&np.isfinite(mg); print('SDSS list less group catalogue mass, same galaxy',np.percentile((ms-mg)[b],[16,50,84]),b.sum())
print('how: none, sdss, group',np.bincount(how),'by source',[np.bincount(how[src==k],minlength=3) for k in range(5)])
# move lm by the middle offset as a function of lm
g=how>0; ed=np.arange(6.5,12.01,.25); cen=[];off=[]
for a,bb in zip(ed[:-1],ed[1:]):
    q=g&(lm>=a)&(lm<bb)
    if q.sum()>=30: cen.append((a+bb)/2); off.append(np.median((m-lm)[q])); print('lm %.3f off %.3f scatter %.3f n %d'%(cen[-1],off[-1],1.4826*np.median(np.abs((m-lm)[q]-off[-1])),q.sum()))
mm=np.where(g,m,lm+np.interp(lm,cen,off))
print('no real mass: moved mass percentiles',np.isfinite(mm[~g]).sum(),'by source',[int((np.isfinite(mm)&~g&(src==k)).sum()) for k in range(5)],np.nanpercentile(mm[~g],[1,16,50,84,99]))
np.savez(O+'listA_blind.npz',u=u,z=z,m_real=m,m_all=mm,how=how,src=src,sdss=sd)
