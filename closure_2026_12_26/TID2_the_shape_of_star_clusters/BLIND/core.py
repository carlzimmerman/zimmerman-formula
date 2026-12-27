"""Shared pieces: the made-up clusters, the asked shapes, the measures, the fit."""
import os
for _v in('VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'): os.environ[_v]='1'
import numpy as np, pandas as pd, glob, pickle
H=os.path.dirname(os.path.abspath(__file__)); EXT=os.path.abspath(H+'/../../../_external_data/tid2_blind')
R0,V0,G=8.178,229.,4.30091e-3; rad=np.radians
MG=np.array([.5,.55,.65,.72,.8,.9,1.,1.1,1.25,1.5,1.8,2.2]); GG=np.array([9.4,8.8,7.7,7.0,6.3,5.4,4.7,4.1,3.4,2.6,1.7,.9])   # mass of a main-sequence star against its absolute G
MLG=np.array([.5,.7,.9,1.1,1.4]); RB=np.linspace(0,1.7,103); RC=.5*(RB[1:]+RB[:-1]); CB=np.array([0,.06,.12,.18,.25,.33,.42,.5,.6,.7,.8,.9,1.0]); CC=.5*(CB[1:]+CB[:-1])
STATS=['E','T','Q','LR','C','ring','rh','Tq']

def density(R,z):
    s=lambda z,h:1/np.cosh(z/(2*h))**2
    d=np.minimum(R-R0,20.); return .043*np.exp(-d/2.6)*s(z,250.)+.041*np.exp(-np.maximum(R-R0,-3.)/6.)*s(z,110.)+.004*np.exp(-d/2.6)*np.exp(-abs(z)/900)+.010*(R/R0)**-2
def squeeze(R,z,mean=False):
    if mean:       # along an up-and-down path that reaches a bit higher than the place where the cluster is now
        a=np.sqrt(z**2+80.**2); r=np.mean([density(R,a*np.sin(p)) for p in np.linspace(.05,1.52,16)],0)
    else: r=density(R,z)
    return 4*np.pi*G*1e6*r/(2*(V0/R)**2)

def clusters():
    c=pd.read_pickle(EXT+'/cl.pkl'); c['nu']=squeeze(c.R.values,c.z.values); c['nub']=squeeze(c.R.values,c.z.values,True)
    c['t']=np.clip(10**(c.logAge50-6)/(977.79/(np.sqrt(2)*V0/c.R)),3,42); c['mlim']=np.clip(np.interp(c.Gfaint-5*np.log10(c.distance_50/10)-.83*c.AV50,GG[::-1],MG[::-1]),.5,1.4)
    l,b=rad(c.l.values),rad(c.b.values); o=0*l; r=np.stack([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)],-1); el=np.stack([-np.sin(l),np.cos(l),o],-1); eb=np.stack([-np.sin(b)*np.cos(l),-np.sin(b)*np.sin(l),np.cos(b)],-1)
    p=r*c.distance_50.values[:,None]/1e3-np.array([R0,0,0]); x=np.stack([p[:,0],p[:,1],o],-1)/np.hypot(p[:,0],p[:,1])[:,None]; y=np.stack([x[:,1],-x[:,0],o],-1); z=np.cross(x,y)
    P=np.stack([np.stack([(e*a).sum(1) for a in(x,y,z)],-1) for e in(el,eb)],1)          # (cluster, 2 sky directions, 3 axes)
    c['c2f']=2*P[:,0,0]**2-1; c['s2b']=np.sin(b)**2; return c.reset_index(drop=True),P

class Lib:
    """snapshots: places in units of the tidal radius of the mass still inside it"""
    def __init__(s,kind,keep=None):
        fn=EXT+'/cache_%s.pkl'%kind
        if not os.path.exists(fn): s.build(kind); pickle.dump(s.__dict__,open(fn,'wb'),4)
        else: s.__dict__.update(pickle.load(open(fn,'rb')))
        if keep is not None:          # keep(numbers of the birth, place in its batch)
            g=np.flatnonzero([bool(keep(p,int(b))) for p,b in zip(s.par,s.b)]); s.pos=[s.pos[i] for i in g]; s.m=[s.m[i] for i in g]; s.q=s.q[g]; s.h=s.h[g]; s.nm=s.nm[g]; s.par=s.par[g]; s.b=s.b[g]
    def build(s,kind):
        s.par=[];s.b=[]; s.pos=[];s.m=[];q=[]
        for k,fn in enumerate(sorted(glob.glob(EXT+'/%s_[0-9]*.npz'%kind))):
            z=np.load(fn); par,n,t=z['par'],z['n'],z['times']; off=np.r_[0,np.cumsum(n)]; tot=off[-1]; X=z['x'].reshape(len(t),tot,3); M=z['m']
            for b in range(len(n)):
                m=M[off[b]:off[b+1]]
                for a in range(0,len(t),2):
                    pp=[]
                    for i in(a,a+1):
                        x=X[i,off[b]:off[b+1]]; c=np.zeros(3) if kind[:3]=='law' else np.median(x[np.linalg.norm(x,axis=1)<1],0)
                        for _ in range(4): r=np.linalg.norm(x-c,axis=1); c=np.median(x[r<.5],0) if kind[:3]!='law' and (r<.5).sum()>10 else c
                        r=np.linalg.norm(x-c,axis=1); rj=1.
                        for _ in range(12): rj=.5*rj+.5*m[r<rj].sum()**(1/3)
                        if rj<.35: break
                        g=r<6*rj; pp.append(((x[g]-c)/rj,m[g]*par[b,6]/1.0,rj))
                    if len(pp)<2: continue
                    ms=np.concatenate([p[1] for p in pp])
                    if kind[:3]=='law': ms=ms*0+9.     # the pull is smooth, so heavy and light stars move alike: every star may stand for a listed one
                    s.pos.append(np.concatenate([p[0] for p in pp]).astype(np.float32)); s.m.append(ms.astype(np.float32)); q.append([par[b,6]*np.mean([p[2] for p in pp])**3,t[a],par[b,4],par[b,2],par[b,3],par[b,1]]); s.par.append(par[b]); s.b.append(b)
        s.par=np.array(s.par); s.b=np.array(s.b); s.q=np.array(q); s.h=np.zeros((len(q),len(MLG),len(RC)),np.float32); s.nm=np.zeros((len(q),len(MLG)))
        for i,(x,m) in enumerate(zip(s.pos,s.m)):
            R=np.stack([np.hypot(x[:,1],x[:,2]),np.hypot(x[:,0],x[:,2]),np.hypot(x[:,0]*.7-x[:,1]*.7,x[:,2])],1)
            for j,a in enumerate(MLG): g=m>a; s.nm[i,j]=g.sum(); s.h[i,j]=np.histogram(R[g],RB)[0]
    def spread(s,cw,scale):
        """half-star radius seen inside 1 (listed units), with weights cw and places times scale"""
        r=RC*scale; w=np.where(r<1,np.interp(r,CC,cw),0); c=np.cumsum(s.h*w,-1); T=c[...,-1:]; f=np.where(T>8,c/np.maximum(T,1e-9),np.nan)
        k=(f<.5).sum(-1); k=np.clip(k,1,len(RC)-1); a=np.take_along_axis(f,k[...,None]-1,-1)[...,0]; b=np.take_along_axis(f,k[...,None],-1)[...,0]
        return (r[k]+.5*(r[1]-r[0])-(b-.5)/np.maximum(b-a,1e-9)*(r[1]-r[0]))

def measure(x,y,w=None):
    """x along the disc, y up; (draws, stars). The measure E: sum(w cos 2a)/sum(w), w=u^3/(4+u^2), u = distance over the half-star radius:
    as the square of the distance where the tide has hardly any hold, so the middle counts for nothing, and only in step with it further out, so no single far star can lead."""
    g=np.isfinite(x); x=x-np.median(x,-1,keepdims=True); y=y-np.median(y,-1,keepdims=True); r2=x*x+y*y+1e-12; r=np.sqrt(r2); c=(x*x-y*y)/r2; s=2*x*y/r2
    rh=np.median(r,-1,keepdims=True); u=r/rh; w=u**3/(4+u*u); S=lambda q:q.sum(-1); W=S(w)
    o=(r>.5)&g; i=(r<.25)&g; k=(r>.25)&(r<.5)&g; mn=lambda a,l:np.where(a.sum(-1)>=l,S(np.where(a,c,0))/np.maximum(a.sum(-1),1),np.nan)
    return np.stack([S(w*c)/W,S(w*s)/W,S(r*c)/S(r),np.log(S(abs(x))/S(abs(y))),mn(o,3)-mn(i,3),mn(k,3),rh[...,0],S(r*s)/S(r)],-1)

SYM=np.array([[1,1,1],[-1,-1,1],[1,1,-1],[-1,-1,-1]],np.float32)
def look(lib,s,P,mlim,scale,cw,way,rng,n,nd,deep=None,strangers=0.,flat=None):
    """nd skies of n listed stars from snapshot s"""
    x=lib.pos[s]; m=lib.m[s]; a=(m>mlim).sum()
    if a>8*n and len(m)>1500:                 # enough stars: one random mirror picture and only some of the light stars
        g=(m>mlim)|(rng.random(len(m))<.3); x=x[g]*SYM[rng.integers(4)]; m=m[g]
    else: x=(x[None]*SYM[:,None]).reshape(-1,3); m=np.tile(m,4)
    if flat is not None: x=x*np.array([flat**.5,flat**.5,1/flat],np.float32)
    d=x*scale; p=d@P.T.astype(np.float32); r=np.hypot(p[:,0],p[:,1]); g=r<1
    if deep: g&=((d**2).sum(1)-r**2)<deep**2
    p,r,m=p[g],r[g],m[g]; q=r
    if way=='thin':
        c2=(p[:,0]**2-p[:,1]**2)/np.maximum(r*r,1e-9); s2=2*p[:,0]*p[:,1]/np.maximum(r*r,1e-9); e=np.array([0,.15,.3,.5,.75,1.0]); k=np.clip(np.digitize(r,e)-1,0,4); N=np.bincount(k,minlength=5)+4.
        ec=2*np.bincount(k,c2,5)/N; es=2*np.bincount(k,s2,5)/N; mid=np.r_[.08,.23,.4,.62,.87]; h=N/(e[1:]**2-e[:-1]**2); sl=np.clip(-np.gradient(np.log(h),np.log(mid)),1.5,5)
        q=r*np.exp(-np.log(np.maximum(1+np.interp(r,mid,ec)*c2+np.interp(r,mid,es)*s2,.25))/np.interp(r,mid,sl))
    w=np.interp(q,CC,cw); ml=mlim
    while ((m>ml)*w).sum()<1.6*n and ml>.2: ml*=.93
    j=np.flatnonzero((m>ml)&(w>1e-6)); n=min(n,len(j))
    if n<8: return None
    key=-np.log(rng.random((nd,len(j)),np.float32)+1e-12)/w[j].astype(np.float32); t=j[np.argpartition(key,n-1,-1)[:,:n]]; X,Y=p[t,0],p[t,1]
    if strangers>0:
        b=rng.random(X.shape)<strangers; rr,aa=np.sqrt(rng.random(X.shape)),rng.random(X.shape)*2*np.pi; X=np.where(b,rr*np.cos(aa),X); Y=np.where(b,rr*np.sin(aa),Y)
    return X,Y

def neighbours(lib,c,cw,scale,mm,fsize,K,nucol='nu'):
    sp=np.log(lib.spread(cw,scale)); jm=np.clip(np.interp(c.mlim,MLG,np.arange(5)),0,4); out=np.zeros((len(c),K),int); q=lib.q
    M=np.log(np.clip(c.MassJ.values*mm,60,2600)); t=np.log(c.t.values); nu=np.clip(c[nucol].values,.5,5.2); rh=np.log(c.rh.values*fsize)
    for i in range(len(c)):
        a=int(jm[i]); f=jm[i]-a; s=sp[:,a]*(1-f)+sp[:,min(a+1,4)]*f
        d=((s-rh[i])/.07)**2+((np.log(q[:,0])-M[i])/.5)**2+((np.log(q[:,1])-t[i])/.4)**2+((q[:,2]-nu[i])/.7)**2; d[~np.isfinite(d)]=1e9
        out[i]=np.argpartition(d,K)[:K]
    return out

def ask(lib,c,P,cw,way='far',K=12,nd=12,seed=1,fm=1.,fsize=1.,deep=None,strangers=0.,nucol='nu',hist=False,mm=None):
    """asked measures for every cluster: means and spreads over the skies; and the stacked places outward"""
    rng=np.random.default_rng(seed); scale=fm**(1/3); nb=neighbours(lib,c,cw,scale,mm or fm,fsize,K,nucol); mlim=c.mlim.values; n=np.minimum(c.n.values,300); A=np.full((len(c),len(STATS)),np.nan); S=A.copy(); hh=np.zeros((len(c),len(CC)))
    for i in range(len(c)):
        o=[];
        for s in nb[i]:
            z=look(lib,s,P[i],mlim[i],scale,cw,way,rng,n[i],nd,deep,strangers)
            if z is None: continue
            o.append(measure(*z))
            if hist: r=np.hypot(z[0]-np.median(z[0],-1,keepdims=True),z[1]-np.median(z[1],-1,keepdims=True)); hh[i]+=np.histogram(r,CB)[0]/r.size
        if o: o=np.concatenate(o); A[i]=np.nanmean(o,0); S[i]=np.nanstd(o,0); hh[i]/=max(len(nb[i]),1)
    return A,S,hh

def lost(lib,c,P,realh,way,it=4,**k):
    """share of stars listed at each distance, found by laying the stacked places outward on the real ones"""
    cw=np.ones(len(CC)); g=np.arange(len(c))[::4]; cc=c.iloc[g].reset_index(drop=True)
    for q in range(it):
        _,_,h=ask(lib,cc,P[g],cw,way,K=5,nd=2,seed=50+q,hist=True,**k); f=realh[g].sum(0)/np.maximum(h.sum(0),1e-9); f=np.convolve(np.r_[f[0],f,f[-1]],[.2,.6,.2],'valid'); cw=np.clip(cw*f,.02,None); cw/=np.average(cw[:5])
    return cw

def hists(ids,r,c):
    k=pd.Series(np.arange(len(c)),index=c.id).loc[ids].values; h=np.histogram2d(k,r,[np.arange(len(c)+1)-.5,CB])[0]; return h/h.sum(1,keepdims=True)

def smooth(c,A,S):
    """takes the noise of the made-up clusters out: second-order function of the clusters' numbers"""
    F=np.c_[np.log(c.rh),np.log(np.clip(c.MassJ,60,2600)),np.log(c.t),np.clip(c.nu,.5,5.2),c.c2f,c.s2b,np.log(np.minimum(c.n,300)),c.mlim]; F=(F-F.mean(0))/F.std(0); k=F.shape[1]
    X=np.c_[np.ones(len(F)),F,np.stack([F[:,i]*F[:,j] for i in range(k) for j in range(i,k)],1)]; X=np.clip(X,-4,4); B=A.copy(); g0=np.eye(X.shape[1])*2; g0[0,0]=0
    for j in range(A.shape[1]):
        g=np.isfinite(A[:,j]); a=np.linalg.solve(X[g].T@X[g]+g0,X[g].T@A[g,j]); e=A[g,j]-X[g]@a; h=np.where(g)[0][abs(e)<4*e.std()]; a=np.linalg.solve(X[h].T@X[h]+g0,X[h].T@A[h,j]); B[:,j]=X@a
    return B

def fit(y,N,L,v,const,B=300,seed=3,tau=None):
    g=np.isfinite(y+N+L+v); y,N,L,v=y[g],N[g],L[g],v[g]; X=(N-L)[:,None]; X=np.c_[X,np.ones(len(X))] if const else X; z=y-L; tau=.05**2
    for _ in range(4):
        w=1/(v+tau); a=np.linalg.solve(X.T@(X*w[:,None]),X.T@(w*z)); e=z-X@a; tau=max((w**2*(e**2-v)).sum()/(w**2).sum(),1e-5)
    rng=np.random.default_rng(seed); bs=[]
    for _ in range(B): k=rng.integers(0,len(z),len(z)); Xk=X[k]; bs.append(np.linalg.solve(Xk.T@(Xk*w[k,None]),Xk.T@(w[k]*z[k])))
    return a,np.std(bs,0),np.sqrt(tau)
def mean(y,v,B=300,w=None):
    g=np.isfinite(y+v); y,v=y[g],v[g]; w=1/(v+.03**2); rng=np.random.default_rng(4); f=lambda k:(w[k]*y[k]).sum()/w[k].sum(); return f(np.arange(len(y))),np.std([f(rng.integers(0,len(y),len(y))) for _ in range(B)])

def words(c,Y,V,asked,sel=None,verbose=True,need=5.,j=0):
    """asked: {way: (Newton, law)} smoothed. Returns the numbers and the words by the lines"""
    s=np.ones(len(c),bool) if sel is None else np.asarray(sel); v=V[s]**2; v=np.maximum(v,.2*np.nanmedian(v,0)); y=Y[s]   # no cluster counts for much more than its share because its spread was asked from too few skies
    con={w:[mean(q[s][:,4],v[:,4],1)[0] for q in asked[w]] for w in asked}; cy=mean(y[:,4],v[:,4])
    d={w:min(abs(cy[0]-q) for q in con[w]) for w in asked}; way=min(d,key=d.get); N,L=(q[s] for q in asked[way])
    tq=mean(y[:,1],v[:,1]); a0,e0,t0=fit(y[:,j],N[:,j],L[:,j],v[:,j],False); a1,e1,t1=fit(y[:,j],N[:,j],L[:,j],v[:,j],True); m=[mean(q[:,j],v[:,j]) for q in(y,N,L)]
    # the part of the measure that goes as cos 2f
    X=np.c_[c.c2f.values[s],np.ones(s.sum())]; w=1/(v[:,j]+.05**2)
    def sl(q,B=0):
        g=np.isfinite(q); f=lambda k:np.linalg.solve(X[k].T@(X[k]*w[k,None]),X[k].T@(w[k]*q[k]))[0]; k=np.flatnonzero(g); r=np.random.default_rng(5); return f(k),(np.std([f(r.choice(k,len(k))) for _ in range(B)]) if B else 0)
    b,bn,bl=sl(y[:,j],300),sl(N[:,j])[0],sl(L[:,j])[0]; F0,s0,F1,s1=a0[0],e0[0],a1[0],e1[0]; cn,clw=con[way]
    m1=cy[0]>4*cy[1] and abs(cy[0]-cn)<abs(cy[0]-clw); m2=b[0]>3*b[1] and abs(b[0]-bn)<abs(b[0]-bl); m3=F1>need*s1 and F1>.5; k=int(m1)+int(m2)+int(m3)
    w1='CANNOT TELL'
    if F0-.5>need*s0 and F1>need*s1 and F1>.5: w1="NEWTON'S TIDE"
    elif .5-F0>need*s0: w1='THE LAW'
    elif F0-.5>need*s0 and .5-F1>3*s1: w1='DRAWN OUT, NOT BY THE TIDE'
    w3=["NOT THE TIDE'S PATTERN",'PART OF IT','PART OF IT',"THE TIDE'S PATTERN"][k]
    if abs(tq[0])>4*tq[1]: w1=w3='CANNOT TELL (tilted)'
    o=dict(n=int(s.sum()),way=way,F0=F0,s0=s0,F1=F1,s1=s1,const=a1[1],sc=e1[1],E=m,T=tq,contrast=(cy,cn,clw),c2f=(b,bn,bl),marks=(bool(m1),bool(m2),bool(m3)),w1=w1,w3=w3,con=con,tau=t0)
    if verbose: print('n %d way %s | F %.3f +- %.3f | free F %.3f +- %.3f const %.4f +- %.4f | seen %.4f+-%.4f N %.4f L %.4f | T %.4f+-%.4f | contrast %.4f+-%.4f N %.4f L %.4f | cos2f %.4f+-%.4f N %.4f L %.4f | %s | %s'%(o['n'],way,F0,s0,F1,s1,a1[1],e1[1],*m[0],m[1][0],m[2][0],*tq,*cy,cn,clw,*b,bn,bl,w1,w3),flush=True)
    return o
