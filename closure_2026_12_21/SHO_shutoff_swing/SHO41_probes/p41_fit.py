"""SHO41 step 5: the fit. For each galaxy the predicted curve (law -> speed -> seeing and slit) is compared with the folded curve.
Per galaxy, free within its error: star scale (0.10 dex), gas mass (0.12 dex if measured, 0.27 if not), slope of mass-to-light against colour (0.2), overall speed scale (tilt 4 degrees, distance).
For the whole sample, free: a0 (or held); a common change of that slope (1.0, error 0.25); a common gas factor (error 0.10 dex); a common ripple factor q (0.8, error 0.3), as in SHO39: features of the law narrower than about 0.6 disc lengths count q times; how round the central light above the disc line is (b: 0 = in the disc, 1 = a ball; 0.5, error 0.35), and how much heavier per light than its colour says (h, in units of 40 per cent; 0, error 0.5); a common change of mass-to-light with radius on top of the colours (d, in units of 0.03 dex per disc length; 0, error 1); and the size of a pattern: A for a law's difference from the round relation (0 = round relation, 1 = that law), in ln(pull).
-2 ln L with the galaxy's own numbers integrated out (Gauss).
Noise: published errors; a part tied only between neighbours; a smooth misfit over about two disc lengths (sizes set on the practice group). Each galaxy has its own unknown noise scale (Student's t), so a disturbed galaxy counts less.
Bins used: beyond two disc lengths at any tilt, inside them only for discs tilted up to 70 degrees (dust slows the inner speeds of optical curves from about 70 degrees on: Giovanelli & Haynes 2002); not where seeing and slit change the predicted speed by more than 4 per cent."""
import os,sys,pickle
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k,"1")
import numpy as np
np.seterr(all="ignore"); HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); sys.dont_write_bytecode=True; import p41_laws as P
LN=P.LN; XE=P.XE; NOISE=dict(side=.025,tie=.4,smooth=.09,reach=2.,nu=7.); H75=.5*np.log(75/67.4); LINE=70.; SEE=.04; FWHM=1.8; PRI=dict(c=.25,lf=.10*LN,q=.3,b=.35,h=.5,d=1.,d2=1.,lu=.05*LN); Q0=.8; B0=.5
def frozen():
    """the rules are committed and unchanged"""
    import subprocess; q=lambda *a:subprocess.run(["git","-C",HERE,*a],capture_output=True,text=True).stdout.strip(); return bool(q("log","-1","--format=%h","--","FROZEN_CRITERIA.md")) and not q("status","--porcelain","--","FROZEN_CRITERIA.md")
def _smooth(w=.6):
    A=np.zeros((60,60))
    for i in range(60): d=XE-XE[i]; g=np.exp(-d*d/2/w/w); s0,s1,s2=g.sum(),(g*d).sum(),(g*d*d).sum(); A[i]=g*(s2+1e-6*w*w-s1*d)/(s0*(s2+1e-6*w*w)-s1*s1)
    return A
SM=_smooth()
def blur(x,ar,fwhm):
    """matrix from speeds on the radii XE to the speeds read at ar (arcsec): seeing and slit as a round Gaussian, light falling with the disc length, slit on the long axis"""
    n=len(ar); B=np.zeros((n,len(XE)+1)); xe=np.concatenate([[0],XE])*x["Rd"]; s=max(fwhm/2.355,1e-3); u=np.linspace(-3,3,25)*s; w=np.exp(-u*u/2/s/s); ci=np.cos(np.radians(x["inc"]))
    for i,a in enumerate(ar):
        X,Y=np.meshgrid(a+u,u/ci,indexing="ij"); r=np.hypot(X,Y)+1e-9; W=np.outer(w,w)*np.exp(-r/x["Rd"]); W=(W/W.sum()*X/r).ravel(); r=np.minimum(r.ravel(),xe[-1]*.9999); k=np.searchsorted(xe,r,side="right")-1; f=(r-xe[k])/(xe[k+1]-xe[k]); B[i]=np.bincount(k,W*(1-f),len(xe))+np.bincount(k+1,W*f,len(xe))
    return B[:,1:]
_mask={}
def mask(g,c,zone="clean",line=LINE,see=SEE):
    """bins used; decided from radii, tilt and the predicted seeing change of the round relation, never from speeds"""
    x=g.x; key=(g.n,see)
    if key not in _mask: v=np.sqrt(g.pulls(("round",))["round"]*g.R); ok=c["x"]<5.9; ar=np.minimum(c["as_"],5.9*x["Rd"]); _mask[key]=ok&(abs(np.log((blur(x,ar,1.8)@v)/(blur(x,ar,.02)@v)))<=see)
    a=c["x"]; return _mask[key]&dict(clean=(a>=2)|(x["inc"]<=line),all=a>0,inside=(a<2)&(x["inc"]<=line),beyond=a>=2,edge=(a<2)&(x["inc"]>line))[zone]
class One:
    """one galaxy: its bins, seeing matrix and noise"""
    def __init__(s,g,c,zone="clean",noise=None,fwhm=None,V=None,gsig=.2,usig=.10,isig=4.,flow=True,line=LINE,see=SEE,rmin=0.):
        noise=noise or NOISE; x=g.x; s.g=g; s.n=x["n"]; k=mask(g,c,zone,line,see)&(c["x"]>=rmin); s.k=k; s.ok=k.sum()>=2
        if not s.ok: return
        s.x=c["x"][k]; full=c["V"] if V is None else V; s.V=full[k]; s.B=blur(x,c["as_"][k],FWHM if fwhm is None else fwhm); s.top=np.median(np.sort(full)[-3:]); inc=np.radians(x["inc"]); sD=np.hypot(.05,2.7/x["D"]); s.sig=np.array([usig*LN,x["sHI"]*LN,gsig,np.sqrt((sD/2)**2+(np.radians(isig)/np.tan(inc))**2+.02**2)]); s.lh=H75 if flow and x["how"].startswith("Cosmic") else 0.
        d=abs(s.x[:,None]-s.x[None]); C=np.diag(c["e"][k]**2)+(noise["side"]*s.top)**2*np.exp(np.log(noise["tie"])*d/.25)+(noise["smooth"]*s.top)**2*np.exp(-d/noise["reach"]); s.L=np.linalg.cholesky(C); s.W=np.linalg.inv(s.L); s.ld=2*np.log(np.diag(s.L)).sum(); s.r0=s.W@s.V; s.nu=noise["nu"]
class Many:
    """all galaxies at once. relation: the curve of the law (simple = the framework's; mls = McGaugh, Lelli & Schombert 2016, a variant). press: pressure support of the gas, km/s (0 in the main run)"""
    def __init__(s,S,relation="simple",press=0.):
        s.S=S; s.n=len(S); g=[o.g for o in S]; nb=max(len(o.V) for o in S); s.nu,s.press=S[0].nu,press; s.f=P.nu if relation=="simple" else (lambda y:1/(1-np.exp(-np.sqrt(np.maximum(y,1e-12)))))
        for k in ("gs","gt","gg","ms","mt","mg","R","T"): setattr(s,k,np.array([getattr(q,k) for q in g]))
        z=[np.load(os.path.join(HERE,"cache",d,o.n.replace("/","_")+".npz")) for d in ("fields","fields_ball","fields_sphere") for o in S]                    # what a round centre changes
        for k in ("gs","ms","T"): v=np.array([q[k] for q in z]).reshape((3,s.n)+z[0][k].shape); setattr(s,"d"+k,v[1]-v[0]); setattr(s,"h"+k,v[2]-v[1])
        z=[np.load(os.path.join(HERE,"cache","fields_flat03",o.n.replace("/","_")+".npz")) for o in S]; s.fg=np.array([q["gt"]/q["gs"] for q in z]); s.fm=np.array([q["mt"]/q["ms"] for q in z])
        y=np.array([np.interp(1.,XE,q.gg+.5*q.gs) for q in g]); s.weak=(y*P.ACC<1.45e-10)[:,None]*1.; s.rd=np.array([q.rd for q in g])[:,None]; s.WB=np.zeros((s.n,nb,60)); s.r0=np.zeros((s.n,nb)); s.nb=np.array([len(o.V) for o in S],float)
        for i,o in enumerate(S): k=len(o.V); s.WB[i,:k]=o.W@o.B; s.r0[i,:k]=o.r0
        s.sig=np.array([o.sig for o in S]); s.lh=np.array([o.lh for o in S]); s.ld=np.array([o.ld for o in S])
    ARR=("gs","gt","gg","ms","mt","mg","R","T","dgs","dms","dT","hgs","hms","hT","fg","fm","weak","rd","WB","r0","nb","sig","lh","ld")
    def take(s,i):
        o=object.__new__(Many); o.n=len(i); o.nu,o.press,o.f=s.nu,s.press,s.f
        for k in s.ARR: setattr(o,k,getattr(s,k)[i])
        return o
    def lnp(s,law,t,G):
        """ln pull at the 60 radii"""
        z=t*s.sig; lu=P.LU[1]+z[:,0]+G.get("lu",0.); U=np.exp(lu)[:,None]; f=np.exp(z[:,1]+G["lf"])[:,None]; c=(z[:,2]+G["c"])[:,None]; la=G["la"]; a=np.exp(la)/P.ACC; b=B0+G["b"]; h=G["h"]; d=G["d"]+(G["d2"]*s.weak if "d2" in G else 0.); gs=s.gs*P.pos(1+(b*s.dgs+h*s.hgs)/s.gs)*P.pos(1+d*s.fg); gN=np.maximum(f*s.gg+U*gs*P.pos(1+c*s.gt/s.gs),1e-9); rnd=s.f(gN/a)*gN; need=[(law,G["A"])]+([("settling",G["B"])] if "B" in G else []); o=np.log(rnd)
        if any(l not in ("round","cloud","hollow") and v!=0 for l,v in need):
            w=P.lag(lu,P.LU,-.3,.3)[:,:,None]*P.lag(la,P.LA,-.15,.15)[None,None,:]; act=rnd*np.exp((w.reshape(s.n,1,12)@(s.T+b*s.dT+h*s.hT).reshape(s.n,12,60))[:,0])
        if any(l not in ("round","action") and v!=0 for l,v in need): M=f*s.mg+U*s.ms*P.pos(1+(b*s.dms+h*s.hms)/s.ms)*P.pos(1+d*s.fm)*P.pos(1+c*s.mt/s.ms); y=P.G*M/s.R**2; cl=(s.f(y/a)-1)*y
        for l,v in need:
            if l=="round" or v==0: continue
            if l=="action": g=act
            elif l=="cloud": g=gN+cl
            elif l=="hollow": g=gN+cl*s.R**2/(s.R**2+(.5*s.rd)**2)
            else: u=2*np.pi*np.sqrt(s.R/rnd)*P.H0/P.TAU if l=="settling" else s.R/2. if l=="kpc2" else s.R/s.rd; w=1/(1+u*u); g=gN+w*(act-gN)+(1-w)*cl
            o=o+v*(np.log(np.maximum(g,1e-3*rnd))-np.log(rnd))
        if s.press: o=np.log(np.maximum(np.exp(o)-s.press**2/s.rd,.2*np.exp(o)))
        return o
    def model(s,law,t,G):
        """G: la, c (common slope change), lf (common gas), q (ripple factor minus its start), b (roundness of the central light minus its start), h (extra mass of the central light), d (gradient of mass-to-light beyond the colours), d2 (its change in galaxies with weak pull), A (size of the law's difference from the round relation), B (the same for the settling rule, beside another law)"""
        l=.5*(s.lnp(law,t,G)+np.log(s.R)); m=l@SM.T; v=np.exp(m+(Q0+G["q"])*(l-m)); return (s.WB@v[:,:,None])[:,:,0]*np.exp(t[:,3]*s.sig[:,3]+s.lh)[:,None]
    def step(s,law,t,G,h=.05):
        m=s.model(law,t,G); r=s.r0-m; J=np.empty(m.shape+(4,))
        for a in range(3): q=t.copy(); q[:,a]+=h; J[:,:,a]=(s.model(law,q,G)-m)/h
        J[:,:,3]=m*s.sig[:,3:4]; w=(s.nu+s.nb)/(s.nu+(r*r).sum(1)); Jt=J.transpose(0,2,1); H=w[:,None,None]*(Jt@J)+np.eye(4); b=w[:,None]*(Jt@r[:,:,None])[:,:,0]-t; return r,H,np.linalg.solve(H,b[:,:,None])[:,:,0]
    def fit(s,law,G,T=None,it=60,tol=1e-5):
        """-2 ln L of each galaxy with its four numbers integrated out (Gauss), and their best values. A step that makes a galaxy's fit worse is shortened"""
        t=np.zeros((s.n,4)) if T is None else T.copy(); F=np.empty(s.n); act=np.arange(s.n); o=s; ob=lambda o,r,t:(o.nu+o.nb)*np.log1p((r*r).sum(1)/o.nu)+(t*t).sum(1); cl=lambda d:d*np.minimum(1,1.5/np.maximum(np.sqrt((d*d).sum(1)),1e-9))[:,None]
        r,H,d=o.step(law,t,G); d=cl(d); q=ob(o,r,t); sc=np.ones(s.n); F[:]=q+np.linalg.slogdet(H)[1]+s.ld
        for i in range(it):
            go=sc*np.sqrt((d*d).sum(1))>tol
            if not go.any(): break
            if go.sum()<.8*len(act): act=act[go]; o=s.take(act); d,q,sc=d[go],q[go],sc[go]
            t1=t[act]+sc[:,None]*d; r,H,d1=o.step(law,t1,G); q1=ob(o,r,t1); ok=q1<=q+1e-8; j=act[ok]; t[j]=t1[ok]; F[j]=(q1+np.linalg.slogdet(H)[1]+o.ld)[ok]; d=np.where(ok[:,None],cl(d1),d); q=np.where(ok,q1,q); sc=np.where(ok,1.,sc*.3)
        return F,t
FREE=("c","lf","q","b","h","d"); STEP=dict(la=.05,c=.05,lf=.05,A=.1,B=.1,lu=.03,q=.08,b=.15,h=.15,d=.3,d2=.3); LIM=dict(la=.4,c=.4,lf=.3,A=1.,B=1.,lu=.2,q=.4,b=.6,h=.6,d=1.5,d2=1.5)
def bend(M,law,G,T,K):
    """second derivatives of the summed -2 ln L in the common numbers, the galaxies' own numbers following along (from first derivatives of the curves)"""
    r,H,_=M.step(law,T,G); m=M.r0-r; w=(M.nu+M.nb)/(M.nu+(r*r).sum(1)); Q=np.empty(m.shape+(len(K),)); J=np.empty(m.shape+(4,))
    for a,k in enumerate(K): g=dict(G); h=.2*STEP[k]; g[k]+=h; Q[:,:,a]=(M.model(law,T,g)-m)/h
    for a in range(3): t=T.copy(); t[:,a]+=.02; J[:,:,a]=(M.model(law,t,G)-m)/.02
    J[:,:,3]=m*M.sig[:,3:4]; X=w[:,None,None]*(J.transpose(0,2,1)@Q); return 2*(w[:,None,None]*(Q.transpose(0,2,1)@Q)-X.transpose(0,2,1)@np.linalg.solve(H,X)).sum(0)
def solve(M,law,la=None,A=None,free=FREE,start=None,it=30,both=False,pri=None,exact=False,zero=None):
    """minimum of the summed -2 ln L over the common numbers. A None = size free, else held. both: the sizes of the law and of the settling rule free together. Newton steps; errors from the scatter of the galaxies' own slopes (err) and from the curvature (curv), both at the minimum. exact: second derivatives from repeated fits"""
    pri=dict(PRI,**(pri or {})); z0=dict(zero or {}); G=dict(la=P.L0+.1 if la is None else la,c=0.,lf=0.,q=0.,b=0.,h=0.,d=0.,A=.5 if A is None else A)
    if both: G["B"]=.3
    G.update(start or {}); K=(["la"] if la is None else [])+list(free)+(["A"] if A is None else [])+(["B"] if both else []); [G.setdefault(k,0.) for k in K]; st=STEP; n=len(K); pen=lambda g:sum(((g[k]-z0.get(k,0.))/pri[k])**2 for k in free); PP=np.diag([2/pri[k]**2 if k in free else 0 for k in K]); f0,T=M.fit(law,G); F=f0.sum()+pen(G); last=False
    for i in range(it+1):
        each=np.array([[M.fit(law,dict(G,**{k:G[k]+sg*st[k]}),T)[0] for sg in (1,-1)] for k in K]); J=((each[:,0]-each[:,1])/2/np.array([st[k] for k in K])[:,None]).T; g1=J.sum(0)+np.array([2*(G[k]-z0.get(k,0.))/pri[k]**2 if k in free else 0 for k in K]); H=bend(M,law,G,T,K)+PP
        if last or i==it: break
        d=-np.linalg.solve(H,g1); d*=min(1.,min(LIM[k]/max(abs(v),1e-12) for v,k in zip(d,K))); s=1.
        while s>.02:
            g=dict(G)
            for v,k in zip(d,K): g[k]+=s*v
            f1,T1=M.fit(law,g,T); F1=f1.sum()+pen(g)
            if F1<F+1e-5: break
            s/=2.5
        else: break
        last=F-F1<.002; G,F,f0,T=g,F1,f1,T1
    if exact:
        e=(each.sum(2)+np.array([[pen(dict(G,**{k:G[k]+sg*st[k]})) for sg in (1,-1)] for k in K])); H=np.diag([(e[a].sum()-2*F)/st[k]**2 for a,k in enumerate(K)])
        for a in range(n):
            for b in range(a):
                v=[]
                for sg in (1,-1): g=dict(G); g[K[a]]+=sg*st[K[a]]; g[K[b]]+=sg*st[K[b]]; v.append(M.fit(law,g,T)[0].sum()+pen(g))
                H[a,b]=H[b,a]=(v[0]+v[1]-e[a].sum()-e[b].sum()+2*F)/2/st[K[a]]/st[K[b]]
    Hi=np.linalg.pinv(H); cov=Hi@(M.n*np.cov(J.T).reshape(n,n)+np.diag([4/pri[k]**2 if k in free else 0 for k in K]))@Hi; return dict(F=float(F),each=f0,G={k:float(v) for k,v in G.items()},keys=K,err={k:float(np.sqrt(max(cov[a,a],0))) for a,k in enumerate(K)},curv={k:float(np.sqrt(max(2*Hi[a,a],0))) for a,k in enumerate(K)},n=M.n,T=T,steps=i,left=float(abs(g1@Hi@g1)/2),infl=-(J@Hi)[:,K.index("A")] if "A" in K else None)
def gain(a,b):
    """gain of b over a in -2 ln L, in errors from the scatter between galaxies, and without the best 1 per cent (at least three)"""
    e=a["each"]-b["each"]; pr=(a["F"]-a["each"].sum())-(b["F"]-b["each"].sum()); n=len(e); m=max(3,round(.01*n)); o=np.sort(e)[::-1]; return dict(gain=float(e.sum()+pr),z=float((e.sum()+pr)/(e.std()*np.sqrt(n))),cut=float(o[m:].sum()+pr),up=int((e>0).sum()),n=n,best=int(m))
def build(group,Vs=None,variant=None,pick=None,relation="simple",press=0.,**k):
    """group practice, locked or all. Real speeds of the locked group only after the rules are committed; simulated speeds (Vs) may use every galaxy's geometry"""
    if group!="practice" and Vs is None and not frozen(): sys.exit("refused: FROZEN_CRITERIA.md is not committed")
    C=pickle.load(open(os.path.join(HERE,"cache","curves.pkl"),"rb")); fd=os.path.join(HERE,"cache","fields"+("_"+variant if variant else "")); S=[One(g,C[g.n],V=None if Vs is None else Vs[g.n],**k) for g in P.load(None if group=="all" else group,fd=fd) if pick is None or pick(g)]; return Many([s for s in S if s.ok],relation,press)
