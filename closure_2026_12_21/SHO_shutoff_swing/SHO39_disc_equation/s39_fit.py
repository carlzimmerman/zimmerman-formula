"""SHO39: one global fit of SPARC discs. ln V = smooth part of L + q x ripples of L, L = round relation + sum_j A_j E_j / 2, then the real beam. E_j = ln(g / g_round) tables on SHO23's 5 x 5 nodes (T = the action's own).
Global numbers p = (ln a0, A_j, q) by Gauss-Newton with four nuisances per galaxy marginalised (two mass-to-light ratios, distance, inclination); errors by resampling galaxies. kappa = 1/2 stays FITTED."""
import os,sys,json
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k,"1")
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); L38=os.path.join(HERE,"..","SHO38_real_beams"); sys.path.insert(0,L38); _o=os.getcwd(); os.chdir(L38)
import s38_core as C, s38_beams as BT
P=BT.per_point(); os.chdir(_o)
SPLIT=dict(l.split() for l in open(os.path.join(HERE,"SPLIT.tsv")).read().splitlines()[1:]); LN,KPC,L0,LALT=C.LN,C.KPC,C.L0,C.LALT; GAM=.03; NM={x["n"]:x for x in C.RAW}
def names(sets): return [n for n in SPLIT if SPLIT[n] in sets]
IN=lambda x:x["R"]<2*x["Rd"]; OUT=lambda x:x["R"]>=2*x["Rd"]; ZONE={"whole":None,"inside":IN,"beyond":OUT}
def smoother(R,w):
    """local straight-line fit, Gaussian weight of width w (same unit as R)"""
    n=len(R); S=np.eye(n)
    for i in range(n):
        d=R-R[i]; g=np.exp(-d*d/2/w/w); s0,s1,s2=g.sum(),(g*d).sum(),(g*d*d).sum(); S[i]=g*(s2+1e-6*w*w-s1*d)/(s0*(s2+1e-6*w*w)-s1*s1)
    return S/S.sum(1,keepdims=True)
_M={}
def beam(x,k):
    if x["n"] not in _M:
        f=os.path.join(HERE,"cache","beam_"+x["n"]+".npz")
        if not os.path.exists(f):
            B,c=C.matrix(x,k,P[x["n"]]); t=f+f".{os.getpid()}.npz"; np.savez(t,B=B,c=c); os.replace(t,f)
        z=np.load(f); _M[x["n"]]=(z["B"],z["c"])
    return _M[x["n"]]
class Gx:
    def __init__(s,x,tabs,V=None,cut=None,cls="SCU",w=.5,gam=GAM,ml=.10,blur=True,split=False):
        """tabs: list of tables (5,5,n) in ln g on all radii of the galaxy, one per amplitude"""
        k=C.used(x); s.x=x; s.k=k; s.R=x["R"][k]; c=np.isin(P[x["n"]]["cls"],list(cls))&(cut(x) if cut else True); s.c=c[k]; s.ok=s.c.any()
        if not s.ok: return
        s.b=[x[q][k]/s.R for q in "gdb"]; s.b[1]=s.b[1]*10**C.grad(x,gam)[k]; s.E=[t[:,:,k] for t in tabs]; s.ml=ml*LN; s.V=(x["V"] if V is None else V)[k][s.c]; s.e=x["e"][k][s.c]
        i=np.flatnonzero(k)[s.c]; s.lag=abs(i[:,None]-i[None]); s.B=beam(x,k) if blur else None; n=len(s.R); s.Q=np.eye(n)-smoother(s.R/x["Rd"],w) if n>2 else np.zeros((n,n)); s.split=split; s.t=np.zeros(4); s.W=None
    def tab(s,E,u,v,i,j):
        a,b,c,d=E[i,j],E[i,j+1],E[i+1,j],E[i+1,j+1]; return (1-u)*((1-v)*a+v*b)+u*((1-v)*c+v*d),((1-v)*(c-a)+v*(d-b)),((1-u)*(b-a)+u*(d-c))
    def curve(s,t,p):
        """p: dict la, A (list), q (list of one, or two with split: gas, stars); returns speeds and derivatives (t: 4; la, A_j, q_j)"""
        x=s.x; yd,yb=np.exp(s.ml*t[0])*s.b[1],np.exp(s.ml*t[1])*s.b[2]; g=np.maximum(s.b[0]+yd+yb,.02*(yd+yb)+1e-9); a=np.exp(p["la"])*KPC; r=np.sqrt(.25+a/g); nu=.5+r; h=(a/g)/(2*r*nu); q_=1-h
        fu=np.clip(np.interp(C.UN[2]+s.ml*t[0],C.UN,np.arange(5)),0,3.999); fv=np.clip(np.interp(p["la"],C.AN,np.arange(5)),0,3.999); i,j=int(fu),int(fv); du=C.UN[i+1]-C.UN[i] if C.UN[0]<C.UN[2]+s.ml*t[0]<C.UN[-1] else np.inf; dv=C.AN[j+1]-C.AN[j] if C.AN[0]<p["la"]<C.AN[-1] else np.inf; L=.5*np.log(nu*g*s.R); Ju=np.zeros(len(g)); Ja=.5*h; JA=[]
        for A,E in zip(p["A"],s.E): e,eu,ev=s.tab(E,fu-i,fv-j,i,j); L=L+.5*A*e; Ju+=.5*A*eu/du; Ja=Ja+.5*A*ev/dv; JA.append(.5*e)
        inc=max(x["inc"]+x["ei"]*t[3],.05); J=[.5*q_*s.ml*yd/g+Ju*s.ml,.5*q_*s.ml*yb/g,np.full(len(g),.5*x["sD"]),np.full(len(g),x["ei"]/np.tan(inc)),Ja]+JA; J=np.stack(J,1); q=p["q"]
        if s.split: rg=.5*q_*(s.Q@s.b[0])/g; rs=s.Q@L-rg; L2=L-(1-q[0])*rg-(1-q[1])*rs; Jq=np.stack([rg,rs],1); J=J-(1-q[1])*(s.Q@J)
        else: rr=s.Q@L; L2=L-(1-q[0])*rr; Jq=rr[:,None]; J=J-(1-q[0])*(s.Q@J)
        V=np.exp(L2+x["lh"]+.5*x["sD"]*t[2]+np.log(np.sin(inc)/np.sin(x["inc"]))); J=np.concatenate([J,Jq],1)*V[:,None]
        if s.B is not None: V=np.maximum(s.B[0]@V+s.B[1],1.); J=s.B[0]@J
        return V[s.c],J[s.c]
    def inner(s,p,it=12):
        t=s.t
        for _ in range(it):
            M,J=s.curve(t,p); r=s.W@(s.V-M); Jt=s.W@J[:,:4]; d=np.linalg.solve(Jt.T@Jt+np.eye(4),Jt.T@r-t); m=np.sqrt(d@d); t=t+d*min(1,3/max(m,1e-12))
            if m<1e-5: break
        s.t=t; M,J=s.curve(t,p); return s.W@(s.V-M),s.W@J,M
    def white(s,nz=C.LANE):
        M=s.V; p=dict(la=L0,A=[.5]+[0.]*(len(s.E)-1),q=[1.,1.])
        for _ in range(3): Lc=np.linalg.cholesky(np.diag(s.e**2+1e-9)+nz[0]**2*np.outer(M,M)*nz[1]**s.lag); s.W=np.linalg.inv(Lc); M=s.inner(p)[2]
        s.ld=2*np.log(np.diag(Lc)).sum()
    def eval(s,p,free):
        """value, gradient and curvature of -2 ln L in the free global numbers (columns 4 = ln a0, 5.. = A_j, then q)"""
        r,J,_=s.inner(p); Jt,Jp=J[:,:4],J[:,4:][:,free]; H=Jt.T@Jt+np.eye(4); f=r@r+s.t@s.t+np.linalg.slogdet(H)[1]+s.ld; X=np.linalg.solve(H,Jt.T@Jp); return f,-2*Jp.T@r,2*(Jp.T@Jp-(Jp.T@Jt)@X)
    def slope(s,p,free,keys,h=1e-3):
        """gradient of the volume term ln det, by differences with the nuisances held"""
        o=[]
        for (n,i) in keys:
            v=[]
            for sg in (1,-1):
                z=dict(la=p["la"],A=list(p["A"]),q=list(p["q"]))
                if n=="la": z["la"]+=sg*h
                else: z[n][i]+=sg*h
                Jt=s.W@s.curve(s.t,z)[1][:,:4]; v.append(np.linalg.slogdet(Jt.T@Jt+np.eye(4))[1])
            o.append((v[0]-v[1])/2/h)
        return np.array(o)
def build(gal,tabs=None,V=None,**kw):
    """tabs: list of functions x -> table; default the action's own T"""
    tabs=tabs or [lambda x:x["T"]]; o=[]
    for n in gal:
        x=NM[n]; g=Gx(x,[f(x) for f in tabs],V=None if V is None else V[n],**kw)
        if g.ok: g.white(); o.append(g)
    return o
def fit(S,la=None,A=None,q=1.,split=False,start=None,it=25,nb=600,seed=1):
    """la None = free; A: list, None entries free; q None = free. Returns values, errors (resampling), -2 ln L"""
    A=[None] if A is None else A; nq=2 if split else 1; q=[q]*nq if not isinstance(q,list) else q; p=dict(la=L0 if la is None else la,A=[0. if a is None else a for a in A],q=[1. if z is None else z for z in q]+([1.] if nq==1 else []))
    if start: p=dict(la=start["la"],A=list(start["A"]),q=list(start["q"]))
    keys=([("la",0)] if la is None else [])+[("A",i) for i,a in enumerate(A) if a is None]+[("q",i) for i,z in enumerate(q) if z is None]; col=dict(la=0,A=1,q=1+len(A)); free=[col[n]+(i if n!="la" else 0) for n,i in keys]
    for g in S: g.t=np.zeros(4)
    lim=np.array([.3 if n=="la" else 1. if n=="A" else .3 for n,_ in keys]); old=None; lam=1e-6
    if not keys: return dict(p=p,f=sum(g.eval(p,[0])[0] for g in S),keys=[])
    for _ in range(it):
        R=[g.eval(p,free) for g in S]; f=sum(r[0] for r in R)
        if old is not None and f>old[0]+1e-7 and lam<1e6: lam=max(lam*30,1e-3); p=old[1]; G,H=old[2],old[3]
        else: lam=max(lam/10,1e-9); g1=np.array([r[1]+g.slope(p,free,keys) for r,g in zip(R,S)]); H1=np.array([r[2] for r in R]); G,H=g1.sum(0),H1.sum(0); old=(f,dict(la=p["la"],A=list(p["A"]),q=list(p["q"])),G,H,g1,H1)
        d=-np.linalg.solve(H+lam*np.diag(np.diag(H)),G); d=np.clip(d,-lim,lim)
        if np.abs(d/lim).max()<1e-3: break
        z=dict(la=p["la"],A=list(p["A"]),q=list(p["q"]))
        for (n,i),v in zip(keys,d):
            if n=="la": z["la"]=float(np.clip(z["la"]+v,np.log(.4e-10),np.log(2.4e-10)))
            else: z[n][i]+=float(v)
        p=z
    f,p,G,H,g1,H1=old; w=np.random.default_rng(seed).multinomial(len(S),np.ones(len(S))/len(S),nb).astype(float); D=np.array([-np.linalg.solve(np.tensordot(q_,H1,1)+1e-9*np.eye(len(keys)),q_@g1) for q_ in w]); e=np.diff(np.percentile(D,[16,84],axis=0),axis=0)[0]/2; val=[p["la"] if n=="la" else p[n][i] for n,i in keys]
    return dict(p=p,f=float(f),keys=[n+(str(i) if n!="la" else "") for n,i in keys],val=[float(v) for v in val],err=[float(v) for v in e],n=len(S),pts=int(sum(g.c.sum() for g in S)),each=[float(g.eval(p,free)[0]) for g in S],names=[g.x["n"] for g in S])
def mock(kind,q,seed,la=L0,w=.5,gam=GAM,nz=C.LANE,nuis=True):
    """own simulated speeds: truth A = kind, ripples times q, nuisances and noise drawn from the model"""
    r=np.random.default_rng(seed); o={}
    for n in SPLIT:
        x=NM[n]; g=Gx(x,[x["T"]],w=w,gam=gam,cls="SCUX"); V=x["V"].copy()
        if not g.ok: o[n]=V; continue
        M=g.curve(r.normal(size=4)*nuis,dict(la=la,A=[kind],q=[q,1.]))[0]; Lc=np.linalg.cholesky(np.diag(g.e**2+1e-9)+nz[0]**2*np.outer(M,M)*nz[1]**g.lag); v=np.maximum(M+Lc@r.normal(size=len(M)),2.); i=np.flatnonzero(g.k)[g.c]; V[i]=v; o[n]=V
    return o
