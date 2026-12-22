import numpy as np, ctypes, os
from multiprocessing import Pool
H='./'
R='REPO/_external_data/rgx1/'
D='REPO/../_external_data/act_dr6_nilc/'
MAPS=[D+'strip_ComptonY_deproj_cib_1.0_10.7.f32be',D+'strip_ComptonY.f32be']
NROW,NCOL,ROW0=4802,43200,3239
KPC=np.array([250.,500.,1000.,2000.,3000.]); NR=5
_z=np.linspace(0,1,4001); _E=1/np.sqrt(.3*(1+_z)**3+.7)
_dc=np.concatenate([[0],np.cumsum((_E[1:]+_E[:-1])/2*np.diff(_z))])*299792.458/70*1000
def DA(z): return np.interp(z,_z,_dc)/(1+np.asarray(z))      # kpc proper per radian
def edges(z): return np.degrees(KPC[None,:]/DA(z)[:,None])
def _work(a):
    ra,dec,ed,ncand,nkeep,prof,dprof,pidx=a
    lib=ctypes.CDLL(H+'ringc.dylib'); P=ctypes.c_void_p
    m=[np.memmap(f,dtype='>u4',mode='r',shape=(NROW,NCOL)) for f in MAPS]
    n=len(ed); out=np.full((n*nkeep,2*NR),np.nan); sc=np.full(n*nkeep,np.nan)
    used=np.full(n*nkeep,-1,np.int32); ng=np.zeros(n,np.int32)
    p=lambda x: None if x is None else x.ctypes.data_as(P)
    ra=np.ascontiguousarray(ra,float);dec=np.ascontiguousarray(dec,float);ed=np.ascontiguousarray(ed,float)
    lib.run.argtypes=[P,P]+[ctypes.c_int]*3+[ctypes.c_long,ctypes.c_int,ctypes.c_int,P,P,P,P,ctypes.c_int,ctypes.c_double,P,P,P,P,P]
    lib.run.restype=None
    lib.run(p(m[0]),p(m[1]),NROW,NCOL,ROW0,n,ncand,nkeep,p(ra),p(dec),p(ed),p(prof),0 if prof is None else prof.shape[1],dprof,p(pidx),p(out),p(sc),p(used),p(ng))
    return out.reshape(n,nkeep,2,NR),sc.reshape(n,nkeep),used.reshape(n,nkeep),ng
def measure(ra,dec,z,nkeep=1,prof=None,dprof=1.0,pidx=None,nproc=4):
    ra=np.asarray(ra).reshape(len(z),-1);dec=np.asarray(dec).reshape(len(z),-1);ed=edges(z)
    o=np.argsort(dec[:,0]); parts=np.array_split(o,nproc*8)
    jobs=[(ra[q].ravel(),dec[q].ravel(),ed[q],ra.shape[1],nkeep,prof,dprof,None if pidx is None else pidx[q].astype(np.int32)) for q in parts]
    with Pool(nproc) as pool: res=pool.map(_work,jobs,chunksize=1)
    inv=np.argsort(np.concatenate(parts))
    return tuple(np.concatenate([r[k] for r in res])[inv] for k in range(4))
def randoms(ra,dec,ncand,seed,lo=.5,hi=2.):
    g=np.random.default_rng(seed); n=len(ra)
    r=np.radians(np.degrees(np.arccos(np.cos(np.radians(lo))-g.random((n,ncand))*(np.cos(np.radians(lo))-np.cos(np.radians(hi))))))
    t=g.random((n,ncand))*2*np.pi; d0=np.radians(dec)[:,None]; a0=np.radians(ra)[:,None]
    sd=np.sin(d0)*np.cos(r)+np.cos(d0)*np.sin(r)*np.cos(t); d=np.arcsin(sd)
    a=a0+np.arctan2(np.sin(t)*np.sin(r)*np.cos(d0),np.cos(r)-np.sin(d0)*sd)
    return np.degrees(a)%360,np.degrees(d)
def load():
    L=np.load(R+'lens.npz');F=np.load(R+'flags.npz'); ra,dec,z,mid,ur=[L[k] for k in('ra','dec','z','mid','ur')]; lam=F['lam']
    s=(mid>=10.9)&(mid<11.3)&(z>=.1)&(z<.5); red=ur>2.2
    sl=np.clip(np.floor((z-.1)/.05+1e-9).astype(int),0,7); q=np.full(len(z),-1)
    for k in range(8):
        i=np.where(s&red&(sl==k))[0]; e=np.quantile(lam[i],[.25,.5,.75])
        rk=np.argsort(np.argsort(lam[i],kind='stable'),kind='stable'); q[i]=np.minimum(4*rk//len(i),3)
        j=np.where(s&~red&(sl==k))[0]; q[j]=np.searchsorted(e,lam[j],side='right')
    return dict(ra=ra,dec=dec,z=z,mid=mid,lam=lam,s=s,red=red,sl=sl,q=q,cell=np.floor((mid-10.9)/.05+1e-9).astype(int),bg=F['bg'],ur=ur)
GROUPS={'Q1':(0,),'Q2':(1,),'Q3':(2,),'Q4':(3,),'LONELY':(0,1),'CROWDED':(3,)}
def weights(d,qs,keep):
    """weights on red galaxies of quarters qs; keep = usable galaxies"""
    g=np.isin(d['q'],qs)&d['s']&keep; w=np.zeros(len(g)); info=[]
    for c in range(8):
        r=g&d['red']&(d['cell']==c); b=g&~d['red']&(d['cell']==c); nr,nb=r.sum(),b.sum()
        if nr: w[r]=min(nr,nb)/nr
        info.append((int(nr),int(nb)))
    return w,info
def patches(ra,dec,n=40,seed=3):
    from scipy.cluster.vq import kmeans2
    a,b=np.radians(ra),np.radians(dec); X=np.c_[np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)]
    g=np.random.default_rng(seed); c,l=kmeans2(X[g.choice(len(X),15000,replace=False)],n,minit='++',seed=seed,iter=40)
    from scipy.spatial import cKDTree
    return cKDTree(c).query(X)[1]
def stack(w,v,pat):
    """weighted mean of v (n,k) and jackknife covariance"""
    u=np.unique(pat); W=np.array([w[pat==p].sum() for p in u]); S=np.array([(w[pat==p,None]*v[pat==p]).sum(0) for p in u])
    ok=W>0; W,S=W[ok],S[ok]; T=S.sum(0)/W.sum(); J=(S.sum(0)-S)/(W.sum()-W)[:,None]; n=len(W); e=J-J.mean(0)
    return T,(n-1)/n*e.T@e,n
