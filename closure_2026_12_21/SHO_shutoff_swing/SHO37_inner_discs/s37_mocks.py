"""SHO37 blind mocks. s37_mocks.py [wide] make | [MUTATE] [wide] analyse | [MUTATE] [wide] open. "wide": noise as large as fitted to the real curves (f 0.155, r 0.98). The kind (field or round) and a0 of each mock are sealed; the analysis sees speeds only."""
import s37_core as S, s37_pub as P, numpy as np, os, sys, json, hashlib
MUT="MUTATE" in sys.argv[1:2]; step=sys.argv[-1]; NM=24; WIDE="wide" in sys.argv; TAG="_wide" if WIDE else ""; SEAL=f"mock_sealed{TAG}.json"; SP=f"mock_speeds{TAG}.npz"; OUT="mock_fits"+TAG+("_MUTATE" if MUT else "")+".json"
def one(j):
    raw=S.load(); V=np.load(SP); m=[dict(x,V=V[x["name"]][j].astype(float)) for x in raw]; r,_,_=S.run(m,n=100,flip=-1. if MUT else 1.); a=None
    if not MUT:
        p=P.Pub(raw,q=json.load(open("turn_proxy.json"))["q"]); a={k:float(v) for k,v in P.amp(p,[y["V"] for y in m if y["name"]!="UGC06787"],n=6,nb=60).items()}
    return dict(own=[r["free"]["A"],r["free"]["s"],r["free"]["a0"]],pub=a and [a["A"],a["s"],a["D"],a["D0"],a["D1"]])
if __name__=="__main__":
    if step=="make":
        q=np.random.default_rng(int.from_bytes(os.urandom(8),"big")); kind=q.integers(0,2,NM).tolist(); a0=np.exp(q.uniform(np.log(.8e-10),np.log(1.4e-10),NM)).tolist(); seed=int(q.integers(1<<31)); json.dump(dict(kind=kind,a0=a0,seed=seed),open(SEAL,"w"))
        print("sealed file sha256",hashlib.sha256(open(SEAL,"rb").read()).hexdigest()); raw=S.load(); rng=np.random.default_rng(seed); o={x["name"]:[] for x in raw}
        for k,a in zip(kind,a0):
            for x in raw: o[x["name"]].append(P.speeds(x,float(k),a,rng,**(dict(f=.155,r=.98) if WIDE else {})))
        np.savez_compressed(SP,**{k:np.array(v,np.float32) for k,v in o.items()}); print("speeds written:",NM,"mocks,",len(raw),"galaxies"); sys.exit(0)
    if step=="analyse":
        from multiprocessing import Pool
        with Pool(2) as p: R=p.map(one,range(NM),chunksize=1)
        json.dump(R,open(OUT,"w")); print("analysed",len(R)); sys.exit(0)
    b=open(SEAL,"rb").read(); print("sealed file sha256",hashlib.sha256(b).hexdigest()); s=json.loads(b); R=json.load(open(OUT)); k=np.array(s["kind"]); A=np.array([r["own"] for r in R]); fail=0
    print("mock kind   a0 true  own A +- err   a0 fitted"+("" if MUT else "   published-type A +- err"))
    for i,r in enumerate(R): print(f"{i:3d}  {'field' if k[i] else 'round'}  {s['a0'][i]*1e10:.3f}   {r['own'][0]:+.2f} +- {r['own'][1]:.2f}   {r['own'][2]*1e10:.3f}"+("" if MUT else f"      {r['pub'][0]:+.2f} +- {r['pub'][1]:.2f}"))
    n=int(((A[:,0]>.5)==(k==1)).sum()); ok=n==NM; fail+=not ok; print(f"own estimator: {n} of {NM} right {'PASS' if ok else 'FAIL'}")
    for z,l in ((1,"field"),(0,"round")):
        v=A[k==z,0]; ok=len(v)>0 and abs(v.mean()-z)<.15; fail+=not ok; print(f"  {l}: {len(v)} mocks, mean A {v.mean():+.3f}, scatter {v.std(ddof=1):.3f}, mean quoted error {A[k==z,1].mean():.3f} (limit 0.15 from {z}) {'PASS' if ok else 'FAIL'}")
    if not MUT:
        B=np.array([r["pub"][:2] for r in R]); n=int(((B[:,0]>.5)==(k==1)).sum()); print(f"published-type estimator: {n} of {NM} right; mean A field {B[k==1,0].mean():+.2f} (scatter {B[k==1,0].std(ddof=1):.2f}), round {B[k==0,0].mean():+.2f} (scatter {B[k==0,0].std(ddof=1):.2f}); told apart: {'yes' if n>=22 else 'no'}")
    print(fail,"fail"); sys.exit(int(fail>0))
