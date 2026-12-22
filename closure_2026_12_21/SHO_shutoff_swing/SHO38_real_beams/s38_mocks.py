"""SHO38 sealed simulated curves. The blurring here is a separate route (random clouds in the beam), not the matrix of the analysis. s38_mocks.py make BEAMS|proxy N ; s38_mocks.py open PART [MUTATE]"""
import sys,os,json,hashlib
import numpy as np, s38_core as C
from scipy.interpolate import PchipInterpolator
def clouds(x,k,v,b,rng,n=3000,disp=8.):
    """reads the speed at each radius from n clouds drawn inside the beam"""
    R=x["R"][k]*206.265/x["D"]; f=PchipInterpolator(np.concatenate([[0],R]),np.concatenate([[0],v])); ci=max(np.cos(x["inc"]),.05); si=np.sin(x["inc"]); o=v.copy()
    for i in range(len(R)):
        bm=b["beam"][k][i]*b["scale"][k][i]
        if bm<=0: continue
        s=bm/2.355; X=R[i]+s*rng.standard_normal(n); Ym=min(3*s/ci,1.3*R[-1]+3*s); Y=rng.uniform(-Ym,Ym,n); r=np.hypot(X,Y)+1e-9; w=np.exp(-(Y*ci)**2/2/s/s)*np.interp(r,R,(x["star"] if b["opt"][k][i] else x["gas"])[k])*np.where(r>R[-1],np.exp(-(r-R[-1])/(.3*R[-1])),1)
        u=f(np.minimum(r,R[-1]))*X/r; how=b["how"][k][i]
        if how=="mean": o[i]=(w*u).sum()/w.sum(); continue
        sg=disp/si; q=np.arange(u.min()-6*sg,u.max()+6*sg,.5); h=np.histogram(u,np.append(q,q[-1]+.5)-.25,weights=w)[0]; m=np.arange(-np.ceil(8*sg),np.ceil(8*sg)+1)*.5; p=np.convolve(h,np.exp(-m*m/2/sg/sg),"same"); a=p.argmax(); o[i]=q[a] if how=="peak" else q[np.flatnonzero(p>=.2*p[a])[-1]]-sg*np.sqrt(2*np.log(5))
    return np.maximum(o,1.)
def proxy(how="mix"):
    o={}
    for x in C.RAW: a=x["R"]*206.265/x["D"]; n=len(a); b=2*np.median(np.diff(a[:6])) if n>1 else a[0]; h=("mean","peak","envelope")[len(o)%3] if how=="mix" else how; o[x["n"]]=dict(beam=np.full(n,b),how=np.full(n,h),opt=np.zeros(n,bool),scale=np.ones(n))
    return o
def load(name):
    if name.startswith("proxy"): return proxy(name[6:] or "mix")
    import s38_beams; P=s38_beams.per_point()
    if name=="allblur":
        for n,b in P.items(): x=C.NAME[n]; r=x["R"]*206.265/x["D"]; b["beam"][b["beam"]==0]=.72*2*np.median(np.diff(r[:6])) if len(r)>1 else r[0]; b["scale"][:]=1.
    return P
if __name__=="__main__":
    step,src=sys.argv[1:3]; SEAL=os.path.join(C.HERE,f"sealed_{src}.json"); SP=os.path.join(C.HERE,f"mock_speeds_{src}.npz"); bm=load(src)
    if step=="make":
        N=int(sys.argv[3]); q=np.random.default_rng(int.from_bytes(os.urandom(8),"big")); s=dict(kind=q.integers(0,2,N).tolist(),a0=np.exp(q.uniform(np.log(.8e-10),np.log(1.4e-10),N)).tolist(),seed=int(q.integers(1<<31))); json.dump(s,open(SEAL,"w")); rng=np.random.default_rng(s["seed"]); V={}
        for x in C.RAW:
            k=C.used(x); g=C.G(x,k=k); L=np.linalg.cholesky(np.diag(g.e**2/np.maximum(g.V,1)**2+1e-9)+C.LANE[0]**2*C.LANE[1]**g.lag); o=np.tile(x["V"].astype(float),(N,1))
            for j in range(N): v=g.true(rng.standard_normal(4)*[1,1,1,1],float(s["kind"][j]),np.log(s["a0"][j]))[0]; o[j,k]=np.maximum(clouds(x,k,v,bm[x["n"]],rng)*(1+L@rng.standard_normal(k.sum())),1.)
            V[x["n"]]=o.astype(np.float32)
        np.savez_compressed(SP,**V); print("sealed file sha256",hashlib.sha256(open(SEAL,"rb").read()).hexdigest()); sys.exit(0)
    import s38_est2 as E
    part,npart=[int(q) for q in sys.argv[3].split("/")]; mut="MUTATE" in sys.argv; s=json.load(open(SEAL)); Z=np.load(SP); Z={k:Z[k].astype(float) for k in Z.files}; cls=(lambda x,l="SCUX" if src=="allblur" else "SCU":np.isin(bm[x["n"]]["cls"],list(l))) if "cls" in next(iter(bm.values())) else (lambda x,l="":np.ones(len(x["R"]),bool))
    SAM={"whole":lambda x:cls(x),"inside":lambda x:cls(x)&(x["R"]<2*x["Rd"]),"beyond":lambda x:cls(x)&(x["R"]>=2*x["Rd"]),"U alone":lambda x:cls(x,"U")}
    for x in C.RAW: k=C.used(x); n=k.sum(); bm[x["n"]]=dict(bm[x["n"]],M=(np.eye(n),np.zeros(n)) if mut else C.matrix(x,k,bm[x["n"]]))
    ub={k:dict(v,scale=v["scale"]*0) for k,v in bm.items()} if mut else bm
    for j in range(part,len(s["kind"]),npart):
        V={k:v[j] for k,v in Z.items()}; rw=E.raw(V); r={}
        for n,c in SAM.items(): r[n]=[float(C.best(C.table(C.sample(bm,V,cut=c)).sum(0))[0]),float(E.fit(E.sample(rw,ub,"mut" if mut else "main",c))[0])]
        print(json.dumps(dict(mock=j,kind=s["kind"][j],a0=s["a0"][j],A=r)),flush=True)
