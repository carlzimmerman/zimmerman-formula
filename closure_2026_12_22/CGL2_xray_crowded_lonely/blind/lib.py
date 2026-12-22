import numpy as np
from scipy.stats import poisson
from scipy.cluster.vq import kmeans2
B='SCRATCH/blind_x/'
from count import rpix,dL,dA,PIX
def r4(C,E): # fine rings -> 0-250,250-500,500-1000,1000-2000
    return np.c_[C[:,0]+C[:,1],C[:,2:]].astype(float),np.c_[E[:,0]+E[:,1],E[:,2:]].astype(float)
def load(s=1):
    g=dict(np.load(B+'cnt_gal.npz')); e=dict(np.load(B+'cnt_e%d.npz'%s)); g['C'],g['E']=r4(g['C'],g['E']); e['C'],e['E']=r4(e['C'],e['E'])
    g['A']=np.pi*(np.array([250,500,1000,2000.])**2-np.array([0,250,500,1000.])**2)*((rpix(g['z'])*PIX/60)**2)[:,None]
    g['tx']=g['E'][:,0]/g['A'][:,0]
    return g,e
def background(g,e,use=None,pcut=1e-6):
    n=len(g['z']); i=e['i']; u=np.ones(len(i),bool) if use is None else use
    S=np.zeros((n,4));T=np.zeros((n,4))
    for j in range(4): S[:,j]=np.bincount(i[u],e['C'][u,j],n);T[:,j]=np.bincount(i[u],e['E'][u,j],n)
    Ba=S/np.maximum(T,1e-9)*g['E']; cnt=np.bincount(i[u],minlength=n)
    # flag rate: median over the galaxy's own empties of the 0-2000 kpc rate
    rt=e['C'].sum(1)/np.maximum(e['E'].sum(1),1e-9); ii=np.where(u)[0]; o=ii[np.lexsort((rt[ii],i[ii]))]; st=np.concatenate([[0],np.cumsum(cnt)[:-1]])
    med=np.full(n,np.nan); k=cnt>0; med[k]=.5*(rt[o][st[k]+(cnt[k]-1)//2]+rt[o][st[k]+cnt[k]//2])
    pe=poisson.sf(e['C']-1,med[i][:,None]*e['E']); pg=poisson.sf(g['C']-1,med[:,None]*g['E'])
    fe=(pe<pcut); fg=(pg<pcut)
    Sb=np.zeros((n,4));Tb=np.zeros((n,4))
    for j in range(4):
        v=u&~fe[:,j]; Sb[:,j]=np.bincount(i[v],e['C'][v,j],n);Tb[:,j]=np.bincount(i[v],e['E'][v,j],n)
    Bb=Sb/np.maximum(Tb,1e-9)*g['E']
    return dict(Ba=Ba,Bb=Bb,fg=fg,fe=fe,n=cnt,med=med,use=u)
def weights(m,red,sel):
    c=np.floor((m-10.9)/.05+1e-9).astype(int); w=np.zeros(len(m)); r=sel&red;b=sel&~red
    nr=np.bincount(c[r],minlength=8);nb=np.bincount(c[b],minlength=8)
    w[r]=(np.minimum(nr,nb)/np.maximum(nr,1))[c[r]]; w[b]=(np.minimum(nr,nb)/np.maximum(nb,1))[c[b]]
    return w
def patches(g,n=40,seed=5):
    r,d=np.radians(g['ra']),np.radians(g['dec']); v=np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
    rg=np.random.default_rng(seed); c0=v[rg.choice(len(v),n,replace=False)]
    for _ in range(60):
        with np.errstate(all='ignore'): l=np.argmax(v@c0.T,1)
        c0=np.array([v[l==k].mean(0) if (l==k).any() else v[rg.integers(len(v))] for k in range(n)]); c0/=np.linalg.norm(c0,axis=1)[:,None]
    return l
def jk(f,p): # f(mask)->array ; delete-one-patch
    u=np.unique(p); a=np.array([f(p!=k) for k in u]); n=len(u); m=a.mean(0)
    return np.sqrt((n-1)/n*((a-m)**2).sum(0))
GROUPS=[('Q1',(0,)),('Q2',(1,)),('Q3',(2,)),('Q4=CROWDED',(3,)),('LONELY Q1+2',(0,1))]
