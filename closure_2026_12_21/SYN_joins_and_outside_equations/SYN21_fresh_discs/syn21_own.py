"""SYN21, after the one run, decides nothing: is it each galaxy's own predicted shape, or only the average shape, that the speeds like?
The law's table T is split into its average over the 616 galaxies (at equal R/Rd, star scale and a0) and each galaxy's own departure from that average.
python3 -B syn21_own.py both <V1|V2>      size of the average part and of the own part, free together
python3 -B syn21_own.py mean <V1|V2>      the average shape alone, for every galaxy the same: size and gain over the round relation
python3 -B syn21_own.py shuffle <seed>    average part and own part free together, own parts dealt to the wrong galaxies (V1)
python3 -B syn21_own.py mock <seed>       simulated speeds with this law true (V1): both sizes
python3 -B syn21_own.py show              -> syn21_own.out
Information only; kappa = 1/2 FITTED; footings never pooled."""
import os,sys,json
sys.dont_write_bytecode=True; HERE=os.path.dirname(os.path.abspath(__file__)); A=sys.argv[1:]; sys.argv=["syn21.py","none"]; sys.path.insert(0,HERE)
import numpy as np, syn21 as S; F,P,FD,NOW,VER=S.F,S.P,S.FD,S.NOW,S.VER
MODE=[None,None]; init,lnp=F.Many.__init__,F.Many.lnp; F.Many.ARR=F.Many.ARR+("Tm",)
def new_init(s,*a,**k):
    init(s,*a,**k); m=s.T.mean(0,keepdims=True); s.Tm=np.repeat(m,s.n,0)
    if MODE[0]=="mean": s.T=s.Tm.copy(); s.dT=np.repeat(s.dT.mean(0,keepdims=True),s.n,0); s.hT=np.repeat(s.hT.mean(0,keepdims=True),s.n,0)
    if MODE[0] in ("own","shuffle"):
        s.T=s.T-s.Tm
        if MODE[0]=="shuffle": i=np.random.default_rng(MODE[1]).permutation(s.n); s.T,s.dT,s.hT=s.T[i],s.dT[i],s.hT[i]
def new_lnp(s,law,t,G):
    """size A belongs to the own part, B to the average part"""
    if MODE[0] not in ("own","shuffle") or law=="round": return lnp(s,law,t,G)
    g=dict(G); B=g.pop("B",1.); lu=np.clip(P.LU[1]+t[:,0]*s.sig[:,0]+G.get("lu",0.),-50,50); w=P.lag(lu,P.LU,-.3,.3)[:,:,None]*P.lag(G["la"],P.LA,-.15,.15)[None,None,:]
    return lnp(s,law,t,g)+B*(w.reshape(s.n,1,12)@s.Tm.reshape(s.n,12,60))[:,0]
F.Many.__init__=new_init; F.Many.lnp=new_lnp
def run(mode,ver,seed=None,Vs=None):
    MODE[:]=[mode,seed]; NOW[0]=FD; b,k=VER[ver]; M=F.build("locked",Vs=Vs,**b); o=dict(n=M.n)
    if mode=="mean": r=F.solve(M,"round",A=0,**k); f=F.solve(M,"action",A=1,**k); p=F.solve(M,"action",A=None,**k); o.update(P=p["G"]["A"],err=p["err"]["A"],gain=F.gain(r,f),F=dict(round=r["F"],mean=f["F"]))
    else:
        p=F.solve(M,"action",A=None,both=True,**k); o.update(own=p["G"]["A"],own_err=p["err"]["A"],own_curv=p["curv"]["A"],mean=p["G"]["B"],mean_err=p["err"]["B"])
        if mode=="own": a=F.solve(M,"action",A=0.,zero=None,start=dict(B=1.),**k); f=F.solve(M,"action",A=1.,start=dict(B=1.),**k); o["over_mean"]=F.gain(a,f)
    return o
if A[0]=="check":                                                                     # own part + average part = the law
    NOW[0]=FD; MODE[0]=None; M=F.build("locked"); G=dict(la=P.L0+.1,c=.1,lf=.05,q=0.,b=.2,h=.3,d=.4,A=1.); t=np.random.default_rng(1).normal(size=(M.n,4))*.5; a=M.lnp("action",t,G); MODE[0]="own"; M=F.build("locked"); print("largest difference",np.abs(a-M.lnp("action",t,dict(G,B=1.))).max(),"without the average part",np.abs(a-M.lnp("action",t,dict(G,B=0.))).max())
if A[0] in ("both","mean"): json.dump(run("own" if A[0]=="both" else "mean",A[1]),open(HERE+f"/parts/own_{A[0]}_{A[1]}.json","w"),default=float)
if A[0]=="shuffle": json.dump(run("shuffle","V1",int(A[1])),open(HERE+f"/parts/own_shuffle_{int(A[1]):02d}.json","w"),default=float)
if A[0]=="mock":
    MODE[0]=None; NOW[0]=FD; V,_=S.W.sample("action",int(A[1]),"locked"); json.dump(run("own","V1",Vs=V),open(HERE+f"/parts/own_mock_{A[1]}.json","w"),default=float)
if A[0]=="show":
    import glob; O=open(HERE+"/syn21_own.out","w"); w=lambda t:(print(t),print(t,file=O)); J=lambda f:json.load(open(f)); w("SYN21, after the one run, decides nothing. The law's disc pull split into the average shape and each galaxy's own departure from it (1 = the law, 0 = absent)")
    for v in ("V1","V2"):
        o=J(HERE+f"/parts/own_mean_{v}.json"); w(f"   {v}: the average shape alone, the same for all: size {o['P']:+.2f} +- {o['err']:.2f}; gain over the round relation {o['gain']['gain']:+.1f} = {o['gain']['z']:+.1f} errors")
        o=J(HERE+f"/parts/own_both_{v}.json"); w(f"   {v}: free together: average part {o['mean']:+.2f} +- {o['mean_err']:.2f}, own part {o['own']:+.2f} +- {o['own_err']:.2f} (curvature {o['own_curv']:.2f}); the full law over the average shape {o['over_mean']['gain']:+.1f} = {o['over_mean']['z']:+.1f} errors")
    D=[J(f) for f in sorted(glob.glob(HERE+"/parts/own_shuffle_*.json"))]
    if len(D)>1: p=np.array([d["own"] for d in D]); m=np.array([d["mean"] for d in D]); w(f"   own parts dealt to the wrong galaxies, {len(D)} deals: own part {p.mean():+.2f} (spread {p.std(ddof=1):.2f}; {p.min():+.2f} to {p.max():+.2f}); average part {m.mean():+.2f}")
    D=[J(f) for f in sorted(glob.glob(HERE+"/parts/own_mock_*.json"))]
    if len(D)>1: p=np.array([d["own"] for d in D]); m=np.array([d["mean"] for d in D]); g=np.array([d["over_mean"]["gain"] for d in D]); w(f"   simulated, this law true, {len(D)} copies: own part {p.mean():+.2f} (spread {p.std(ddof=1):.2f}), average part {m.mean():+.2f} (spread {m.std(ddof=1):.2f}), full law over the average shape {g.mean():+.1f} ({g.min():+.1f} to {g.max():+.1f})")
