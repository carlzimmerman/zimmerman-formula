"""OCL3 second program: the tool. Own ways, in short:
- bulk motion: ONE space velocity vector per cluster (3 numbers), robust fit to both parts of every star's
  motion, projected at the star's own place on the sky; radial velocities of members enter as one more line.
  This holds the narrowing of the stream exactly. Read: the part ACROSS the cluster's own path, which a
  star's wrong distance cannot spoil.
- width: likelihood on a grid of widths for each cluster: single stars + doubles (kernel from simulated
  orbits, fitted by Gaia's straight line over 5.5 yr) + stray stars (2 km/s wide), offset integrated out.
- all clusters together: log width = Newton + A (law - Newton) + scatter; share of doubles free, common."""
import numpy as np, pandas as pd
from scipy.optimize import minimize
from scipy.integrate import cumulative_trapezoid as ct
G=4.30091e-3; ACC=3.2408e-11; K=4.74047
A0={'canonical':9.360e-11/ACC,'alt':1.130e-10/ACC}
trap=getattr(np,'trapezoid',None) or np.trapz
# ---------- speeds
r=np.logspace(-3,3,1200)
def layout(kind):
    if kind=='plummer': rho=(1+r*r)**-2.5
    else: # flatter fall, r^-3 outside, cut at 6 core radii
        rho=np.clip((1+r*r)**-1.5-(1+36)**-1.5,0,None)+1e-300
    m=ct(4*np.pi*rho*r*r,r,initial=0); m/=m[-1]; dm=np.gradient(m,r)
    Rg=np.logspace(-1.5,1.5,200) # share of stars inside R on the sky
    s=np.array([trap(dm*np.where(r>R,1-np.sqrt(np.clip(1-(R/r)**2,0,1)),1),r) for R in Rg])
    return rho,m,np.interp(.5,s,Rg)   # half-star radius on the sky in core radii
LAY={k:layout(k) for k in('plummer','king')}
def acc(gn,a0): return gn if a0 is None else (gn+np.sqrt(gn*gn+4*gn*a0))/2
def sig(M,R,a0=None,kind='plummer'):
    rho,m,h=LAY[kind]; dm=np.gradient(m,r); out=[]
    for Mi,Ri in zip(np.atleast_1d(M),np.atleast_1d(R)):
        a=Ri/h; g=acc(G*Mi*m/(a*r)**2,a0); out.append(np.sqrt(trap(dm*g*a*r,r)/trap(dm,r)/3))
    return np.array(out)
def jeans(M,R,a0):   # isotropic spread at each r (pc) for a Plummer ball
    rho,m,h=LAY['plummer']; a=R/h; f=rho*acc(G*M*m/(a*r)**2,a0)*a
    c=ct(f,r,initial=0); return a*r,np.sqrt(np.clip(c[-1]-c,0,None)/rho)
# ---------- doubles: straight-line fit over 5.5 years to the light centre
def doubles(n,Gm,dk,rng,recipe='main'):
    """two parts of the speed error (km/s) and 'kept' for n doubles; Gm magnitudes, dk kpc, arrays of size n"""
    MG=Gm-5*np.log10(dk*100)-1.0; m1=np.clip(10**(-.1*(MG-4.7)),.25,4)
    if recipe=='main': lP=rng.normal(5.0,2.3,n); q=rng.uniform(.1,1,n); e=rng.uniform(0,.9,n)
    else: lP=rng.uniform(1,8.5,n); q=rng.uniform(.4,1,n); e=np.sqrt(rng.uniform(0,.8,n))
    bad=(lP<0)|(lP>8.5); lP[bad]=rng.uniform(4,7,bad.sum())
    P=10**lP/365.25; mt=m1*(1+q); a=(mt*P*P)**(1/3); wide=a>3000; a[wide]=rng.uniform(300,3000,wide.sum()); P=np.sqrt(a**3/mt)
    l=q**4; f=q/(1+q)-l/(1+l); res=a/(dk*1000)>.5; f=np.where(res,q/(1+q),f)
    t=np.linspace(-2.75,2.75,34)[None]; M=(2*np.pi*(t/P[:,None]+rng.uniform(0,1,(n,1))))%(2*np.pi); ee=e[:,None]
    E=M+.85*ee*np.sign(np.sin(M))
    for _ in range(10): E=E-(E-ee*np.sin(E)-M)/(1-ee*np.cos(E))
    x=np.cos(E)-ee; y=np.sqrt(1-ee**2)*np.sin(E)
    w=rng.uniform(0,2*np.pi,n)[:,None]; ci=rng.uniform(-1,1,n)[:,None]; O=rng.uniform(0,2*np.pi,n)[:,None]
    u=x*np.cos(w)-y*np.sin(w); v=(x*np.sin(w)+y*np.cos(w))*ci; af=(a*f)[:,None]
    def fit(z): b=(z*t).sum(1)/(t*t).sum(); return b,(z-z.mean(1,keepdims=True)-b[:,None]*t).var(1)
    b,w1=fit((u*np.cos(O)-v*np.sin(O))*af); b2,w2=fit((u*np.sin(O)+v*np.cos(O))*af)
    wob=np.sqrt((w1+w2)/2)/(dk*1000)*1000            # au / kpc = mas
    wob=np.sqrt((w1+w2)/2)/dk
    al=.12*10**(.2*np.clip(Gm-14,0,None))
    return b*K,b2*K,wob<.8*al
def kernel(Gm,dk,recipe,seed=5,n=20000):
    g=np.random.default_rng(seed); i=g.integers(0,len(Gm),n); v,_,k=doubles(n,Gm[i],dk[i],g,recipe)
    v=np.sort(abs(v[k])); q=np.array([0,.3,.5,.65,.77,.86,.93,.97,1]); e=(q*len(v)).astype(int)
    return np.array([np.sqrt(np.mean(v[a:b]**2)) for a,b in zip(e[:-1],e[1:])]),np.diff(q),k.mean()
# ---------- bulk motion
def basis(ra,de):
    a,d=np.radians(ra),np.radians(de)
    return np.c_[-np.sin(a),np.cos(a),0*a],np.c_[-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)],np.c_[np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]
def across(ea,ed,r0,va,vd,ev,rv,erv):
    """across and along parts (km/s) after the bulk vector is taken out, and the path's direction"""
    X=np.vstack([ea,ed]); y=np.r_[va,vd]; e2=np.r_[ev,ev]**2; n=len(va)
    V=np.median(va)*ea.mean(0)+np.median(vd)*ed.mean(0)+rv*r0; s2=.3**2
    for _ in range(25):
        res=y-X@V; d2=res[:n]**2+res[n:]**2; w=1/(s2+e2); z=d2*w[:n]
        ww=w*np.tile(4/(2+z),2)     # Student-like weights, both parts together
        s2=max(np.median(d2)/1.386-np.median(ev)**2,.05**2)
        V=np.linalg.solve(X.T@(ww[:,None]*X)+np.outer(r0,r0)/erv**2,X.T@(ww*y)+r0*rv/erv**2)
    pa,pd_=ea@V,ed@V; p=np.hypot(pa,pd_)+1e-9; ra,rd=va-pa,vd-pd_
    return (-ra*pd_+rd*pa)/p,(ra*pa+rd*pd_)/p,pa/p,pd_/p
# ---------- widths
LS=np.arange(-1.7,.75,.05); FB=np.array([.0,.1,.2,.35,.5,.7,.9]); FO=np.array([.005,.03,.08,.16]); U=np.linspace(-3,3,9)
def like(v,e,ks,kw,vo=2.):
    """log-likelihood (width grid x share of doubles) of one cluster; offset and stray share integrated out"""
    S2=10**(2*LS); e2=(e*e)[:,None]; sm=np.sqrt(S2+np.median(e)**2)/np.sqrt(len(v))
    x2=(v[:,None,None]-(sm[:,None]*U[None])[None])**2          # star, width, offset
    def N(k2):
        t=S2[None]+e2+k2; return np.exp(-.5*x2/t[:,:,None])/np.sqrt(t)[:,:,None]
    n0=N(0.); nb=sum(w*N(k*k) for k,w in zip(ks,kw)); no=N(vo*vo); L=[]
    for fb in FB:
        t=n0*(1-fb)+nb*fb
        q=np.stack([np.log((1-fo)*t+fo*no+1e-300).sum(0) for fo in FO]); mx=q.max()
        L.append(mx+np.log(np.exp(q-mx).sum((0,2))*sm+1e-300))
    return np.array(L).T
class Joint:
    def __init__(s,L): s.L=np.asarray(L); s.mx=s.L.max((1,2),keepdims=True); s.P=np.exp(s.L-s.mx)
    def nll(s,mu,sc,fb,w):
        sc=np.hypot(sc,.03); g=np.exp(-.5*((LS[None]-mu[:,None])/sc)**2); g/=g.sum(1,keepdims=True)+1e-300
        j=np.clip(np.searchsorted(FB,fb)-1,0,len(FB)-2); t=(fb-FB[j])/(FB[j+1]-FB[j])
        a=(s.P[:,:,j]*g).sum(1); b=(s.P[:,:,j+1]*g).sum(1); s.last=g*((1-t)*s.P[:,:,j]+t*s.P[:,:,j+1])
        return -(w*np.log((1-t)*a+t*b+1e-60)).sum()
    def fit(s,X,off,w=None,p0=None):
        """mu = off + X p ; returns p, log scatter, logit of the share of doubles"""
        w=np.ones(len(off)) if w is None else w; k=X.shape[1]
        f=lambda q:s.nll(off+X@q[:k],np.exp(q[k]),.9/(1+np.exp(-q[k+1])),w)
        q0=np.r_[np.zeros(k)+.3,np.log(.12),-.5] if p0 is None else np.asarray(p0)
        st=np.r_[np.full(k,.15),.5,.5]
        o=minimize(f,q0,method='Nelder-Mead',options=dict(xatol=2e-3,fatol=2e-2,maxiter=900,initial_simplex=np.vstack([q0,q0+np.diag(st)])))
        f(o.x); return o.x
    def boot(s,X,off,p,n,rng):
        N=len(off); return np.array([s.fit(X,off,np.bincount(rng.integers(0,N,N),minlength=N).astype(float),p) for _ in range(n)])
    def widths(s,X,off,p):
        k=X.shape[1]; s.nll(off+X@p[:k],np.exp(p[k]),.9/(1+np.exp(-p[k+1])),np.ones(len(off)))
        return (s.last*LS).sum(1)/s.last.sum(1)      # each cluster's log width, given the whole
def shape(z): a=abs(z); return np.percentile(a,90)/np.percentile(a,50)
def shape_err(z,cl,n,rng):
    u,ix=np.unique(cl,return_inverse=True); g=[z[ix==i] for i in range(len(u))]
    return np.std([shape(np.concatenate([g[i] for i in rng.integers(0,len(u),len(u))])) for _ in range(n)])
if __name__=='__main__':
    print('Newton 200 suns, 3 pc:',sig(200,3),'pi G M/(32 R):',np.sqrt(np.pi*G*200/96),'the page prints 96 R:',np.sqrt(np.pi*G*200/288))
    print('deep-law ratio of sigma^2 to 2/9 sqrt(GMa0):',sig(1e-3,30,A0['canonical'])**2/(2/9*np.sqrt(G*1e-3*A0['canonical'])))
    for a in A0: print(a,'314 suns 3 pc: Newton',sig(314,3),'law',sig(314,3,A0[a]),'other layout N',sig(314,3,None,'king'),'law',sig(314,3,A0[a],'king'))
    print('half-star radii in core radii',{k:round(v[2],3) for k,v in LAY.items()})
    s=pd.read_parquet('_external_data/ocl3b/stars.parquet',columns=['good','phot_g_mean_mag','d'],filters=[('good','==',True)])
    for lo,hi in((0,.6),(.6,1.2),(1.2,2)):
        q=(s.d>lo)&(s.d<=hi)
        for rc in('main','other'):
            k,w,kept=kernel(s.phot_g_mean_mag[q].values,s.d[q].values,rc); print(lo,hi,rc,'kept',round(kept,3),'spreads km/s',k.round(3))
