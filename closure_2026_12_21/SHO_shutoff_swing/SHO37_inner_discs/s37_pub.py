"""SHO37: a version of the published inner/outer estimator (arXiv:2207.11069) on SPARC. All points equal, catalogue parameters, orthogonal distance from the round relation."""
import s37_core as S, numpy as np, os
K,c,LN10,ACC=S.K,S.c,S.LN10,S.ACC
A0=1.2e-10; _ln=np.linspace(-15.5,-7,8501); _z=np.load
def Tall(x):
    """T tables in ln at every radius; an outward pull (no finite T) counts as one dex below the round relation"""
    if "Tall" not in x:
        t=_z(os.path.join(K.F.TD,x["name"]+".npz"))["T"]*LN10; x["Tall"]=np.where(np.isfinite(t),np.maximum(t,-LN10),-LN10)
    return x["Tall"]
def Tint(x,U,a0):
    T=Tall(x); u=np.clip(np.interp(np.log(U),np.log(K.F.UN),np.arange(5)),0,3.999); v=np.clip(np.interp(np.log(a0),np.log(K.F.AN),np.arange(5)),0,3.999); i,j=int(u),int(v); p,q=u-i,v-j
    return (1-p)*((1-q)*T[i,j]+q*T[i,j+1])+p*((1-q)*T[i+1,j]+q*T[i+1,j+1])
def speeds(x,A,a0,rng,eN=0.,f=.06,r=.7,sml=.1,H=67.4,floor=True):
    """simulated observed speeds of one galaxy; A = 1 field, 0 round. Distances drawn about the H0 = H value"""
    h=73/H if x["fD"]==1 else 1.; t=rng.standard_normal(4); U=.5*np.exp(sml*LN10*t[0]); B=.7*np.exp(sml*LN10*t[1]); gN=np.maximum(x["g"]+U*x["d"]+B*x["b"],1e-3)/x["R"]*ACC
    d=h*np.exp(np.sqrt(np.log1p((x["eD"]/x["D"])**2))*t[2]); i0=np.radians(x["inc"]); it=max(i0+np.radians(x["einc"])*t[3],.05)
    V=np.sqrt(gN*c.nu(gN/a0,"simple")*S.efe(gN,a0,eN)*np.exp(A*Tint(x,U,a0))*x["R"]*d/ACC)*abs(np.sin(it))/np.sin(i0)
    z=rng.standard_normal(len(V))
    for k in range(1,len(z)): z[k]=r*z[k-1]+np.sqrt(1-r*r)*z[k]
    return np.maximum(V+x["e"]*rng.standard_normal(len(V))+f*V*z,2.)
def flat(V):
    """flat speed of a curve as in the SPARC paper: mean of the outermost points while the next one inward stays within 5 per cent; 0 if fewer than three agree"""
    m=np.mean(V[-2:]); n=2
    if len(V)<3 or abs(V[-1]-V[-2])>.05*m: return 0.
    while n<len(V) and abs(V[-n-1]-m)<=.05*m: n+=1; m=np.mean(V[-n:])
    return m if n>=3 else 0.
def turn(x,q):
    """first radius that reaches q times the flat speed of the SAME curve (real or simulated); beyond the last point if there is no flat part"""
    F=flat(x["V"]); k=np.flatnonzero(x["V"]>=q*F) if F else []; return x["R"][k[0]] if len(k) else x["R"][-1]*1.001
class Pub:
    """fixed arrays of the estimator; settings are the published ones unless changed"""
    def __init__(s,raw,q=.9,inner="turn",labels="own",a0=A0,H0=73.,emax=None,centre=True,gas=1.,sub=None,keep=None,eN=.0061,U=.5,B=.7):
        s.raw=[x for x in raw if x["name"]!="UGC06787" and (sub is None or sub(x))]; s.o=dict(q=q,inner=inner,labels=labels,emax=emax,keep=keep,centre=centre); s.a0=a0; s.eN=eN; s.H0=H0; s.U,s.B,s.gas=U,B,gas
        s.lc=_ln; s.lg=np.log10(10**_ln*c.nu(10**_ln/a0,"simple"))
    def resid(s,Vs=None):
        """per galaxy: orthogonal residuals and inner flags"""
        out=[]
        for i,x in enumerate(s.raw):
            V=x["V"] if Vs is None else Vs[i]; f=73/s.H0 if x["fD"]==1 else 1.; b=s.gas*x["g"]+s.U*x["d"]+s.B*x["b"]; k=b>0
            if s.o["emax"]: k&=x["e"]/V<=s.o["emax"]
            if not s.o["centre"]: k&=x["keep"]
            if s.o["keep"]: k&=s.o["keep"](x)
            y=dict(x,V=V if s.o["labels"]=="own" else x["V"]); rt=turn(y,s.o["q"]) if s.o["inner"]=="turn" else s.o["inner"]*x["Rd"]; R=x["R"][k]
            u=np.log10(b[k]/R*ACC); v=np.log10(V[k]**2/(R*f)*ACC); out.append((s.orth(u,v),R<rt,u,v))
        return out
    def orth(s,u,v):
        d=v-np.interp(u,s.lc,s.lg); x=u+0.
        for _ in range(12):                                             # foot point by Newton steps on the curve
            g=np.interp(x,s.lc,s.lg); m=(np.interp(x+.01,s.lc,s.lg)-np.interp(x-.01,s.lc,s.lg))/.02; x=x+((u-x)+m*(v-g))/(1+m*m)
        return np.sign(d)*np.hypot(u-x,v-np.interp(x,s.lc,s.lg))
def D(res,w=None,stat=np.median):
    """inner minus outer, inner, outer"""
    idx=range(len(res)) if w is None else w; a=np.concatenate([res[i][0] for i in idx]); f=np.concatenate([res[i][1] for i in idx])
    i,o=(stat(a[f]) if f.any() else np.nan),(stat(a[~f]) if (~f).any() else np.nan); return i-o,i,o
def simulate(P,A,n=12,seed=1,f=0.,sml=.1):
    """n simulated samples (quoted errors, scatter of mass-to-light, distance, inclination)"""
    rng=np.random.default_rng(seed); return [P.resid([speeds(x,A,P.a0,rng,P.eN,f,.7,sml,P.H0) for x in P.raw]) for _ in range(n)]
def amp(P,Vs=None,n=12,nb=400,seed=5,f=0.,sims=None):
    d=P.resid(Vs); s0,s1=sims or (simulate(P,0.,n,11,f),simulate(P,1.,n,12,f)); rng=np.random.default_rng(seed); N=len(d)
    def one(w):
        a=D(d,w)[0]; z=np.mean([D(q,w)[0] for q in s0]); u=np.mean([D(q,w)[0] for q in s1]); return a,z,u,(a-z)/(u-z)
    v=one(range(N)); B=np.array([one(rng.integers(0,N,N)) for _ in range(nb)]) if nb else np.zeros((2,4))
    return dict(D=v[0],D0=v[1],D1=v[2],A=v[3],sD=float(S.hw(B[:,0])),s=float(S.hw(B[:,3])),N=N,n=sum(len(q[0]) for q in d),inn=D(d)[1],out=D(d)[2],inn0=np.mean([D(q)[1] for q in s0]),out0=np.mean([D(q)[2] for q in s0]),inn1=np.mean([D(q)[1] for q in s1]),out1=np.mean([D(q)[2] for q in s1]))
