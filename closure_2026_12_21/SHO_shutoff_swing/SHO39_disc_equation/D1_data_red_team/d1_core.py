"""D1 red team: simulated set-A speeds with truth A = 0 or 1 plus an ordinary effect, analysed exactly as the real ones (s39_try samples, thick gas layer and random gas motion at size 1, a0, q and nuisances free).
An effect is a function (x, A, rng) -> change of ln V (all radii of the galaxy) before the beam, or it changes the beam or the noise. Paired seeds: the shift is the fit with the effect minus the fit without it on the same noise."""
import os,sys,json,time
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),".."))
import numpy as np, s39_fit as F, s39_try as Y, s39_vars as W, s39_ord as O
C=F.C; T=W.T; N=F.names("A"); ORD=O.ord_("10"); HERE=os.path.dirname(os.path.abspath(__file__)); LANE=os.path.join(HERE,"..")
assert all(F.SPLIT[n]=="A" for n in N)
SAM={z:Y.SAM[z] for z in ("clean","beyond","clean inside")}
_c={}
def base(n):
    """model object on all usable radii of the main classes, once per galaxy"""
    if n not in _c: x=F.NM[n]; _c[n]=F.Gx(x,[T(x),ORD(x)],cls="SCUX")
    return _c[n]
def truth(n,A,q,t,la,ln=None,B="same"):
    """noise-free reading of the true curve at the used radii; ln: change of ln V before the beam"""
    g=base(n); s=g.B; g.B=None; c=g.c; g.c=np.ones(len(g.R),bool); v=g.curve(t,dict(la=la,A=[A,1.],q=[q,1.]))[0]; g.B,g.c=s,c
    if ln is not None: v=v*np.exp(ln[g.k])
    b=g.B if isinstance(B,str) else B
    return np.maximum(b[0]@v+b[1],1.) if b is not None else v
def speeds(A,seed,q=1.,la=F.L0,eff=None,beam=None,noise=None,nuis=True,nz=C.LANE):
    """seed None: no noise and no nuisances. Random numbers of the effect come from their own stream, so noise is paired"""
    o={}
    for i,n in enumerate(N):
        x=F.NM[n]; g=base(n); V=x["V"].copy(); r=np.random.default_rng([4000 if seed is None else seed,i]); r2=np.random.default_rng([77,4000 if seed is None else seed,i]); t=r.normal(size=4)*(nuis and seed is not None)
        M=truth(n,A,q,t,la,None if eff is None else eff(x,A,r2),"same" if beam is None else beam(x)); k=np.flatnonzero(g.k); z=r.normal(size=len(M))
        if seed is not None:
            e=x["e"][g.k]; f,rr=nz if noise is None else noise(x,r2)[:2]; M=np.maximum(M+np.linalg.cholesky(np.diag(e**2+1e-9)+f*f*np.outer(M,M)*rr**abs(k[:,None]-k[None]))@z,2.)
        V[k]=M; o[n]=V
    return o
def ana(V=None,sams=("clean","beyond"),gal=None,q=None,la=None,tab=None,nb=2,build=None,start=None):
    """A, q, ln a0 per sample; errors too when nb is large"""
    o={}
    for z in sams:
        S=F.build(gal or N,tabs=[tab or T,ORD],V=V,cut=SAM[z],**(build or {})); r=F.fit(S,A=[None,1.],q=q,la=la,nb=nb,start=start); d=dict(zip(r["keys"],zip(r["val"],r["err"]))); o[z]=dict(A=d["A0"],q=d.get("q0",(q,0)),la=d.get("la",(la,0)),f=r["f"],n=r["n"],pts=r["pts"])
    return o
def out(name,o): json.dump(o,open(os.path.join(HERE,"parts",name+".json"),"w"),indent=1)
def log(rows,name,extra=""):
    """one row per try in parts/trials_D1.tsv"""
    f=os.path.join(LANE,"parts","trials_D1.tsv"); new=not os.path.exists(f)
    with open(f,"a") as h:
        if new: h.write("when\ttry\twhat\tsample\tA_or_shift\terr\tnote\n")
        for z,a,e,nt in rows: h.write("\t".join([time.strftime("%Y-%m-%d %H:%M"),name,extra,z,f"{a:.3f}",f"{e:.3f}",str(nt)])+"\n")
