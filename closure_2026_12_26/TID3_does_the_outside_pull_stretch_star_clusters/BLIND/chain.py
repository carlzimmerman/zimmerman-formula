"""The chain of TID3: hearts and middle rings asked by Newton and by MOND with the outside pull, and the fits K and B.
Uses core.py (own program of TID2) for the clusters' numbers, the picture on the sky and the smooth function."""
import core; from core import *
EXT3=os.path.abspath(H+'/../../../_external_data/tid3_blind')
GN=27.2**2*8.178*1e6/3.0856776e19                          # the Galaxy's pull at the Sun's distance, m/s^2
A0={'A':9.3603e-11,'B':9.3603e-11,'C':1.1312e-10}
def stretch(R,a0): g=GN*R0/R; return np.sqrt(1+a0/(a0+g))-1            # flat turning: the outside pull falls as 1/R
ST=['heart','ring','sheart','sring','h1','outer','Q','rh','souter']
def measure3(x,y):
    """heart: sum(r cos 2a)/sum(r) within 0.25 (own measure: the innermost stars, whose angle hangs on the middle, count little); ring: mean cos 2a from 0.25 to 0.5"""
    x=x-np.median(x,-1,keepdims=True); y=y-np.median(y,-1,keepdims=True); r2=x*x+y*y+1e-12; r=np.sqrt(r2); c=(x*x-y*y)/r2; s=2*x*y/r2; S=lambda q:q.sum(-1)
    a=r<.25; b=(r>=.25)&(r<.5); o=(r>=.5)&(r<1); f=lambda q,w,k:np.where(k.sum(-1)>=2,S(q*w*k)/np.maximum(S(w*k),1e-9),np.nan); u=np.ones_like(r)
    return np.stack([f(c,r,a),f(c,u,b),f(s,r,a),f(s,u,b),f(c,u,a),f(c,u,o),f(c,r,r<1),np.median(r,-1),f(s,u,o)],-1)
def noise(r):
    """variance of heart and ring for these distances from the middle, if the angles were free"""
    a=r[r<.25]; n2=((r>=.25)&(r<.5)).sum(); return (.5*(a**2).sum()/a.sum()**2 if len(a)>=2 else np.nan),(.5/n2 if n2>=2 else np.nan)

class Lib3:
    def __init__(s,kinds,keep=None):
        P=[]
        for k in kinds.split('+'):
            fn=EXT3+'/lib%s_%s.pkl'%(os.environ.get('LIBSET','6'),k)       # LIBSET names the state of the sets: 6 batches for the made-up skies, all for the reading
            if not os.path.exists(fn): pickle.dump(s.build(k),open(fn,'wb'),4)
            P.append(pickle.load(open(fn,'rb')))
        for a in('pos','m'): setattr(s,a,[q for p in P for q in p[a]])
        for a in('q','h','par','b','batch'): setattr(s,a,np.concatenate([p[a] for p in P]))
        if keep is not None:
            g=np.flatnonzero(keep(s)); s.pos=[s.pos[i] for i in g]; s.m=[s.m[i] for i in g]
            for a in('q','h','par','b','batch'): setattr(s,a,getattr(s,a)[g])
    def build(s,kind,most=None):
        most=int(os.environ.get('LIBSET','6')) if kind!='N1' else 999      # number of batches of 24 used
        pos,ms,q,pa,bb,bt=[],[],[],[],[],[]; first=kind=='N1'
        for fn in sorted(glob.glob((EXT+'/newton' if first else EXT3+'/'+kind)+'_[0-9]*.npz')):
            k=int(fn[-7:-4])
            if k>=most: continue
            z=np.load(fn); par,n,t=z['par'],z['n'],z['times']; off=np.r_[0,np.cumsum(n)]; X=z['x'].reshape(len(t),off[-1],3); M=z['m']
            for b in range(len(n)):
                m=M[off[b]:off[b+1]]
                for a in range(len(t)):
                    if t[a]>27.8 or (first and a%2): continue
                    x=X[a,off[b]:off[b+1]]; c=np.median(x[np.linalg.norm(x,axis=1)<1],0)
                    for _ in range(5):
                        r=np.linalg.norm(x-c,axis=1); c=np.median(x[r<.5],0) if (r<.5).sum()>10 else c
                    r=np.linalg.norm(x-c,axis=1); rj=1.
                    for _ in range(14): rj=.5*rj+.5*m[r<rj].sum()**(1/3)
                    if rj<.35: break
                    g=(r<5*rj)&(m*par[b,6]>.3); pos.append(((x[g]-c)/rj).astype(np.float32)); ms.append((m[g]*par[b,6]).astype(np.float32)); q.append([par[b,6]*rj**3,t[a],par[b,4],par[b,2],par[b,3],par[b,1]]); pa.append(par[b]); bb.append(b); bt.append(k+(1000 if first else 0))
        h=np.zeros((len(q),len(MLG),len(RC)),np.float32)
        for i,(x,m) in enumerate(zip(pos,ms)):
            R=np.stack([np.hypot(x[:,1],x[:,2]),np.hypot(x[:,0],x[:,2]),np.hypot(x[:,0]*.7-x[:,1]*.7,x[:,2])],1)
            for j,a in enumerate(MLG): h[i,j]=np.histogram(R[m>a],RB)[0]
        return dict(pos=pos,m=ms,q=np.array(q),h=h,par=np.array(pa),b=np.array(bb),batch=np.array(bt))
Lib3.spread=Lib.spread
EDGES=np.array([0,.145,.217,.31,9])                      # groups of spread
def grp(c,one=False): return np.zeros(len(c),int) if one else np.digitize(c.rh.values,EDGES)-1
def near(lib,c,cw,scale,mm,fsize,K,usenu):
    """nearest made-up clusters; for the sets made near the Sun the squeeze is left out"""
    d=c.assign(t=np.clip(c.t,3.2,26)); q=lib.q
    if not usenu: d=d.assign(nu=3.2); lib.q=q.copy(); lib.q[:,2]=3.2
    r=neighbours(lib,d,cw,scale,mm,fsize,K); lib.q=q; return r
def ask3(lib,c,P,cws,g,way='far',K=6,nd=6,seed=1,fm=1.,mm=1.,fsize=1.,strangers=0.,usenu=True,hist=False,sel=None):
    rng=np.random.default_rng(seed); scale=fm**(1/3); A=np.full((len(c),len(ST)),np.nan); hh=np.zeros((len(c),len(CC))); ml,nn=c.mlim.values,np.minimum(c.n.values,300)
    for k in np.unique(g):
        i=np.flatnonzero(g==k)
        if sel is not None: i=i[sel[i]]
        if not len(i): continue
        nb=near(lib,c.iloc[i].reset_index(drop=True),cws[k],scale,mm,fsize,K,usenu)
        for a,j in enumerate(i):
            o=[]
            for s in nb[a]:
                z=look(lib,s,P[j],ml[j],scale,cws[k],way,rng,nn[j],nd,None,strangers)
                if z is None: continue
                if hist: r=np.hypot(z[0]-np.median(z[0],-1,keepdims=True),z[1]-np.median(z[1],-1,keepdims=True)); hh[j]+=np.histogram(r,CB)[0]/r.size/K
                else: o.append(measure3(*z))
            if o: A[j]=np.nanmean(np.concatenate(o),0)
    return hh if hist else A
def lost3(lib,c,P,realh,g,way,it=3,**k):
    cws=np.ones((g.max()+1,len(CC))); sel=np.zeros(len(c),bool)
    for q in np.unique(g):
        i=np.flatnonzero(g==q); sel[i[::max(1,len(i)//(110 if g.max()>0 else 330))]]=True
    for t in range(it):
        h=ask3(lib,c,P,cws,g,way,K=4,nd=2,seed=40+t,hist=True,sel=sel,**k)
        for q in np.unique(g):
            i=sel&(g==q); f=realh[i].sum(0)/np.maximum(h[i].sum(0),1e-9); f=np.convolve(np.r_[f[0],f,f[-1]],[.2,.6,.2],'valid'); cws[q]=np.clip(cws[q]*f,.02,None); cws[q]/=cws[q][:5].mean()
    return cws
def smooth3(c,A): return smooth(c.assign(t=np.clip(c.t,3.2,26)),A,None)
def full(lib,c,P,realh,g,way='far',seed=1,K=6,nd=6,**k):
    cws=lost3(lib,c,P,realh,g,way,**k); return smooth3(c,ask3(lib,c,P,cws,g,way,seed=seed,K=K,nd=nd,**k)),cws

def lsq(y,X,v,B,ids,seed=7):
    """weighted fit with an own scatter found from the data; errors by drawing the clusters again (heart and ring of a cluster together)"""
    g=np.isfinite(y+v+X.sum(1)); y,X,v,ids=y[g],X[g],v[g],ids[g]; tau=.03**2
    for _ in range(5):
        w=1/(v+tau); a=np.linalg.solve(X.T@(X*w[:,None]),X.T@(w*y)); e=y-X@a; tau=max((w**2*(e**2-v)).sum()/(w**2).sum(),1e-5)
    n=ids.max()+1; rng=np.random.default_rng(seed); bs=[]; XX=np.einsum('ni,nj,n->nij',X,X,w); Xy=X*(w*y)[:,None]
    for _ in range(B): r=np.bincount(rng.integers(0,n,n),minlength=n)[ids]; bs.append(np.linalg.solve(np.tensordot(r,XX,1),r@Xy))
    return a,np.std(bs,0)
def fits(Y,V,N,D,PP,EE,sel=None,B=200):
    """Y,V: heart and ring seen and their noise; N asked by Newton; D the step to MOND; PP the step to a stronger pull; EE the step to lost thin edges. U and its error for each fit"""
    s=np.ones(len(Y),bool) if sel is None else np.asarray(sel); n=s.sum(); st=lambda Q:np.r_[Q[s,0],Q[s,1]]; y=st(Y)-st(N); v=st(V); i=np.arange(n); ids=np.r_[i,i]; o,z=np.ones(n),np.zeros(n); c1,c2=np.r_[o,z],np.r_[z,o]; r={}
    for k,X in dict(K=[st(D),c2,st(PP),st(EE)],B=[st(D),c2,st(PP),st(EE),c1],A=[st(D),c1,c2],C=[st(D)]).items(): a,e=lsq(y,np.stack(X,1),v,B,ids); r[k]=(a[0],e[0],a,e)
    for k,j in(('H',0),('R',1)): a,e=lsq(Y[s,j]-N[s,j],D[s,j:j+1],V[s,j],B,i); r[k]=(a[0],e[0],a,e)
    return r
def word(R,libs,need=(5,3),fs='KB'):
    """R: {set: fits}; libs: {set: {fit: error of U from the made-up clusters}}"""
    no=yes=near0=True
    for k in R:
        for f,q in zip(fs,need): u,s=R[k][f][0],np.hypot(R[k][f][1],libs[k][f]); no&=bool(u<.5 and u<1-q*s); yes&=bool(u>.5 and u>q*s); near0&=bool(abs(u)<3*s)
    return ('NOT STRETCHED' if no else 'STRETCHED' if yes else 'CANNOT TELL'),('ROUND AS NEWTON SAYS' if no and near0 else "NOT NEWTON'S EITHER" if no else '-')
def mean3(y,v):
    g=np.isfinite(y+v); y,v=y[g],v[g]; w=1/(v+.02**2); rng=np.random.default_rng(4); f=lambda k:(w[k]*y[k]).sum()/w[k].sum(); return f(np.arange(len(y))),np.std([f(rng.integers(0,len(y),len(y))) for _ in range(200)])
