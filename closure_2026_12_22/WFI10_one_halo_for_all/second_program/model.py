from common import *
N0=0                                   # first companion ring counted (attack rows change it)
HB=dict(np.load('simb_host.npz')); GB=np.load('simb_gal.npz'); NB=np.load('simb_nb.npy'); SMF=dict(np.load('sky_smf.npz'))
hi=HB['hi']; lMh=HB['lm']; cenh=HB['cen']; lo0=GB['lo'].astype('f8'); orph=GB['orph']; VB=(250/.7)**3; LB=301.015
PAIR=[dict(np.load(f'simb_pair{a}.npz')) for a in range(3)]; AR=np.pi*np.diff(RING**2)
star=2*np.log(RING[1:]/RING[:-1])/AR/1e12
cell=(np.minimum((HB['pos']/LB*3).astype(int),2)*np.array([9,3,1])).sum(1)

def match(key,keep,area=2720.,scat=0.,seed=0):
    lo=lo0.copy()
    if scat>0: lo+=np.random.default_rng(1000+seed).normal(0,scat,len(lo))
    a,b=key; e=SMF['bins'][:-1]; n=np.cumsum(SMF[f'{a}_{b}'][::-1])[::-1]/vol(a,b,area); ok=n>0; lgn=np.log(n[ok])
    lo=np.where(keep,lo,-9); o=np.argsort(-lo); r=np.empty(len(lo)); r[o]=np.arange(len(lo))+.5
    M=np.interp(np.log(r/VB),lgn[::-1],e[ok][::-1]); M[~keep]=-9; return M

def lone(ax,M,meas,dm=.15):
    p=PAIR[ax]; I,J=p['I'],p['J']; d=M[J]-M[hi][I]; bad=(meas[J]&(d>-dm))|(~meas[J]&(d>0)&(p['R']<.3)); L=np.ones(len(hi),bool); L[I[bad]]=False; return L

def comp(ax,M,mc):
    p=PAIR[ax]; k=(M[p['J']]>mc)&(p['R']>CR[0]); return np.bincount(p['I'][k]*7+np.clip(np.digitize(p['R'][k],CR)-1,0,6),minlength=len(hi)*7).reshape(-1,7).astype('f4')

def hosts(key,cls,orf=1.,seeds=2,area=2720.,scat=0.,dm=.15,prof='bmo',mc=None,rematch=True,sat0=True):
    """simulated lone hosts of one class; orf = share of orphans kept"""
    out={k:[] for k in ('M','lMh','cen','S','N','cell')}; sh=0
    for s in range(seeds):
        rng=np.random.default_rng(10+s); keep=~orph|(rng.random(len(orph))<orf); M=match(key,keep if rematch else np.ones(len(orph),bool),area,scat,s)
        M[~keep]=-9; meas=rng.random(len(M))<.804; Mh=M[hi]; t=(Mh>=cls[0])&(Mh<cls[1])
        for ax in range(3):
            lo=lone(ax,M,meas,dm); sh+=lo[t].mean()/3/seeds; L=np.flatnonzero(lo&t); ms=10**Mh[L]
            out['M'].append(Mh[L]); out['lMh'].append(lMh[L]); out['cen'].append(cenh[L]); out['cell'].append(cell[L])
            out['S'].append(HB['S_'+prof][L]*np.maximum(1-ms/10**lMh[L],0)[:,None]+ms[:,None]*star+NB[L])
            out['N'].append(comp(ax,M,mc)[L] if mc else np.zeros((len(L),7),'f4'))
    o={k:np.concatenate(v) for k,v in out.items()}; o['share']=sh; o['cls']=cls
    b=np.arange(cls[0],cls[1]+.001,.05); mid=.5*(b[1:]+b[:-1]); c=o['cen'] if sat0 else np.ones(len(o['M']),bool); md,sg,mm=[],[],[]
    for i in range(len(mid)):
        t=c&(o['M']>=b[i])&(o['M']<b[i+1])
        if t.sum()>30: q=np.percentile(o['lMh'][t],[16,50,84]); md.append(q[1]); sg.append((q[2]-q[0])/2); mm.append(mid[i])
    o['x']=np.where(c,np.clip((o['lMh']-np.interp(o['M'],mm,md))/np.interp(o['M'],mm,sg),-2.5,2.5),0); o['sg']=float(np.mean(sg))
    return o

def weights(o,k,Msky,wsky,db=.05):
    """the sky's star masses; halos lighter (k>0) or heavier (k<0) at fixed star mass"""
    a,b=o['cls']; n=int(round((b-a)/db)); i=np.clip(((o['M']-a)/db).astype(int),0,n-1); j=np.clip(((Msky-a)/db).astype(int),0,n-1); w=np.exp(-k*o['x'])
    T=np.bincount(j,wsky,n); B=np.bincount(i,w,n); T=np.where(B>0,T,0); return (w*(T/np.maximum(B,1e-300))[i])/T.sum()

def calc(o,k,Msky,wsky,sel=None):
    w=weights(o,k,Msky,wsky) if sel is None else None
    if sel is not None: o={a:(v[sel] if isinstance(v,np.ndarray) else v) for a,v in o.items()}; w=weights(o,k,Msky,wsky)
    c=o['cen']; bg=CA[N0:5].sum()/CA[6]; N=(w[:,None]*o['N']).sum(0); return dict(S=(w[:,None]*o['S']).sum(0),lMh=(w[c]*o['lMh'][c]).sum()/w[c].sum(),N=N,net=N[N0:5].sum()-bg*N[6])
