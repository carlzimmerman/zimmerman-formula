"""SHO37 core: amplitude A of the pattern (true disc field minus round relation) in SPARC speeds. Information only; kappa = 1/2 is FITTED."""
import sys,os,warnings; sys.dont_write_bytecode=True; warnings.filterwarnings("ignore")
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,"..","SHO23_disc_field_kappa"))
import numpy as np, sho23_core as K
from scipy.optimize import minimize
c=K.c; LN10=c.LN10; ACC=c.ACC; SU,SV=K.SU,K.SV
AG=np.arange(-4,5.01,.5); LAG=np.linspace(np.log(.45e-10),np.log(2.4e-10),12); L0=np.log(9.36e-11); LALT=np.log(1.131e-10)
def load():
    raw=K.load(); m={}
    for l in open(os.path.join(c.DATA,"SPARC_Lelli2016c.mrt")):
        w=l.split()
        if len(w)>=18 and w[1].isdigit(): m[w[0]]=(int(w[1]),float(w[12]),float(w[15]))
    F=bars()
    for x in raw:
        x["Ty"],x["SBd"],x["Vflat"]=m[x["name"]]; x["fgas"]=1.33*x["MHI"]/(1.33*x["MHI"]+.5*x["L"]); x["bar"]=F.get(norm(x["name"]))
        x["beam"]=2*np.median(np.diff(x["R"][:6])) if len(x["R"])>1 else x["R"][0]
    return raw
def norm(s):
    import re
    s=s.replace(" ","").upper(); m=re.match(r"([A-Z]+)0*(\d+)(.*)",s); return m.group(1)+m.group(2)+m.group(3) if m else s
def bars():
    o={}
    for l in open(os.path.join(c.DATA,"s4g_morph_buta2015_cvrhs.tsv")):
        w=l.split("\t")
        if l[0]!="#" and len(w)>4:
            try: o[norm(w[0])]=float(w[4])
            except ValueError: o.setdefault(norm(w[0]),None)
    return o
def efe(gN,a0,eN):
    """equation 6 of arXiv:2207.11069: factor on the isolated round pull, and nothing for eN = 0"""
    if not eN: return np.ones_like(gN)
    y=gN/a0; z=np.sqrt(y*y+(1.1*eN)**2); nu=lambda s:.5+np.sqrt(.25+1/s); h=-(1/z)/(2*np.sqrt(.25+1/z)*nu(z)); return nu(z)*(1+np.tanh(1.1*eN/y)**1.2*h/3)/nu(y)
class Gal:
    """one galaxy, all grid nodes at once"""
    def __init__(s,x,k,wl=.1,flip=1.,eN=0.,logv=False,nuis=True):
        s.name=x["name"]; s.k=k; s.R=x["R"][k]; s.V=x["V"][k]; s.e=x["e"][k]; s.g=x["g"][k]/s.R*ACC; s.d=x["Yd"]*x["d"][k]/s.R*ACC; s.b=x["Yb"]*x["b"][k]/s.R*ACC
        s.C=x["Tc"][:,k]*flip; s.Y=x["Yd"]; s.q=x["q"]; s.law=x["law"]; s.sD=np.sqrt(np.log1p((x["eD"]/x["D"])**2)); s.i0=np.radians(x["inc"]); s.ei=max(np.radians(x["einc"]),1e-4)
        s.wl=wl*LN10; s.eN=eN; s.lR=np.log(s.R/ACC); s.idx=np.flatnonzero(k); s.nuis=nuis; s.logv=logv; s.grad=x["grad"][k] if "grad" in x else 0.
        if "grad" in x: s.d=s.d*10**s.grad
        s.lag=abs(s.idx[:,None]-s.idx[None]); s.Vf=s.V.copy(); s.t=None
    def pred(s,t,A,la,jac=False):
        """t (m,4), A (m), la (m) -> ln V (m,n)"""
        yd=np.exp(s.wl*t[:,:1])*s.d; yb=np.exp(s.wl*t[:,1:2])*s.b; gN=np.maximum(s.g+yd+yb,.02*(yd+yb)+1e-16); lg,q=c.lng(gN,0,0.,la[:,None],s.law)
        u=(np.log(s.Y/s.q/.5)+s.wl*t[:,0])/SU; v=(la-np.log(s.q)-np.log(9e-11))/SV; inn=(u>K.UR[0])&(u<K.UR[-1]); u=np.clip(u,K.UR[0],K.UR[-1]); v=np.clip(v,K.VR[0],K.VR[-1])
        lg=lg+A[:,None]*(K.basis(u,v).T@s.C)
        if s.eN: lg=lg+np.log(efe(gN,np.exp(la)[:,None],s.eN))
        inc=np.maximum(s.i0+s.ei*t[:,3:4],.05); lV=.5*(lg+s.lR)+.5*s.sD*t[:,2:3]+np.log(abs(np.sin(inc)))-np.log(np.sin(s.i0))
        if not jac: return lV
        J=np.empty(lV.shape+(4,)); J[...,0]=.5*q*s.wl*yd/gN+.5*A[:,None]*(K.dbasis(u,v).T@s.C)*(inn*s.wl/SU)[:,None]; J[...,1]=.5*q*s.wl*yb/gN; J[...,2]=.5*s.sD; J[...,3]=s.ei/np.tan(inc)
        return lV,J
    def white(s,f,r):
        V=s.Vf; Q=np.diag(s.e**2)+f*f*np.outer(V,V)*r**s.lag+1e-9*np.eye(len(V))
        if s.logv: Q=Q/np.outer(V,V)
        L=np.linalg.cholesky(Q); return np.linalg.inv(L),2*np.log(np.diag(L)).sum()+(2*np.log(V).sum() if s.logv else 0)
    def res(s,lV): return np.log(s.V)-lV if s.logv else s.V-np.exp(lV)
    def m2(s,A,la,W,ld,t=None,it=25):
        A,la=np.broadcast_arrays(np.atleast_1d(A).astype(float),np.atleast_1d(la).astype(float)); m=len(A); t=np.zeros((m,4)) if t is None else t.copy()
        if not s.nuis: r=s.res(s.pred(t,A,la))@W.T; s.t=t; return (r*r).sum(1)+ld
        cost=lambda t:((s.res(s.pred(t,A,la))@W.T)**2).sum(1)+(t*t).sum(1); lam=np.zeros(m); c0=cost(t)
        for _ in range(it):
            lV,J=s.pred(t,A,la,True); J=J if s.logv else J*np.exp(lV)[...,None]; r=s.res(lV)@W.T; J=np.einsum("ij,mjk->mik",W,J); H=np.einsum("mik,mil->mkl",J,J)+np.eye(4); g=np.einsum("mik,mi->mk",J,r)-t
            d=np.linalg.solve(H,g[...,None])[...,0]; d*=np.minimum(1,3/np.maximum(np.linalg.norm(d,axis=1),1e-12))[:,None]; c1=cost(t+d)
            for _ in range(8):
                bad=~(c1<=c0+1e-9)
                if not bad.any(): break
                d=np.where(bad[:,None],d/3,d); c1=cost(t+d)
            ok=c1<=c0+1e-9; t=np.where(ok[:,None],t+d,t); dc=np.where(ok,c0-c1,0); c0=np.where(ok,c1,c0)
            if dc.max()<1e-3: break
        lV,J=s.pred(t,A,la,True); J=J if s.logv else J*np.exp(lV)[...,None]; J=np.einsum("ij,mjk->mik",W,J); H=np.einsum("mik,mil->mkl",J,J)+np.eye(4); s.t=t
        return c0+ld+np.linalg.slogdet(H)[1]
def build(raw,keep=None,sub=None,wl=.1,flip=1.,eN=0.,logv=False,nuis=True,emax=None,**kw):
    out=[]
    for x,y in zip(raw,K.prepare(raw,**kw)):
        if sub and not sub(x): continue
        k=x["keep"]&(x["g"]+.5*x["d"]+.7*x["b"]>0)&(y["g"]+y["Yd"]*y["d"]+y["Yb"]*y["b"]>0)
        if keep: k=k&keep(x)
        if emax: k=k&(x["ecut"]<=emax if "ecut" in x else x["e"]/x["V"]<=emax)
        if "grad" in x: y["grad"]=x["grad"]
        if k.sum(): out.append(Gal(y,k,wl,flip,eN,logv,nuis))
    return out
def noise(G,fr=None):
    """f, r and the reference speeds at A = 1/2"""
    x=np.array([.06,.6]) if fr is None else np.array(fr); la=np.array([L0]); A=np.array([.5])
    for g in G:
        g.Vf=g.V.copy()
        for _ in range(2): W,ld=g.white(max(x[0],.03),x[1]); g.m2(A,la,W,ld); g.Vf=np.exp(g.pred(g.t,A,la))[0]
    if fr is not None: return x
    LL=np.linspace(np.log(.6e-10),np.log(1.8e-10),5); AA=np.full(5,.5)
    def fn(p):
        if not(.005<p[0]<.4 and 0<=p[1]<.98): return 1e9
        T=0
        for g in G: W,ld=g.white(*p); T=T+g.m2(AA,LL,W,ld,it=8)
        i=int(np.clip(np.argmin(T),1,3)); a,b,d=T[i-1:i+2]; q=a-2*b+d; return b-(a-d)**2/8/q if q>0 else T.min()
    return minimize(fn,x,method="Nelder-Mead",options=dict(initial_simplex=[x,x+[.02,0],x+[0,.15]],xatol=2e-3,fatol=.1,maxfev=60)).x
def table(G,fr):
    a,l=[q.ravel() for q in np.meshgrid(AG,LAG,indexing="ij")]; o=[]
    for g in G: W,ld=g.white(*fr); o.append(g.m2(a,l,W,ld).reshape(len(AG),len(LAG)))
    return np.array(o)
from scipy.interpolate import RectBivariateSpline
_fa=np.linspace(AG[0],AG[-1],361); _fl=np.linspace(LAG[0],LAG[-1],221)
def best(T,la=None):
    """minimum over A (a0 free, or held at la); returns A, ln a0, -2 ln L(field) minus -2 ln L(round)"""
    S=RectBivariateSpline(AG,LAG,T,kx=3,ky=3)
    if la is None:
        Z=S(_fa,_fl); i,j=np.unravel_index(np.argmin(Z),Z.shape); return _fa[i],_fl[j],S(1.,_fl).min()-S(0.,_fl).min()
    z=S(_fa,la)[:,0]; return _fa[np.argmin(z)],la,float(S(1.,la)[0,0]-S(0.,la)[0,0])
def boot(T,n=2000,seed=37,las=(None,L0,LALT)):
    rng=np.random.default_rng(seed); N=len(T); o=[]
    for _ in range(n):
        S=np.tensordot(np.bincount(rng.integers(0,N,N),minlength=N).astype(float),T,1); o.append([best(S,l)[k] for l in las for k in (0,1,2)])
    return np.array(o).reshape(n,len(las),3)
hw=lambda v,ax=0:np.diff(np.percentile(v,[16,84],axis=ax),axis=0)[0]/2
def run(raw,fr=None,n=400,**kw):
    G=build(raw,**kw); fr=noise(G) if fr is None else noise(G,fr); T=table(G,fr); B=boot(T,n); las=(None,L0,LALT)
    r=dict(N=len(G),n=int(sum(len(g.R) for g in G)),f=float(fr[0]),r=float(fr[1])); 
    for i,(nm,l) in enumerate(zip(("free","canonical","alt"),las)):
        a,q,d=best(T.sum(0),l); r[nm]=dict(A=float(a),s=float(hw(B[:,i,0])),a0=float(np.exp(q)),d=float(d),sd=float(hw(B[:,i,2])))
    return r,G,T
def line(l,r): return f"{l:44s} {r['N']:4d} {r['n']:5d}  "+"  ".join(f"{r[k]['A']:+.2f} +- {r[k]['s']:.2f} ({(r[k]['A']-.5)/max(r[k]['s'],1e-9):+5.1f})" for k in ("free","canonical","alt"))+f"   a0 {r['free']['a0']*1e10:.2f}  field-round {r['free']['d']:+.0f} +- {r['free']['sd']:.0f}"
