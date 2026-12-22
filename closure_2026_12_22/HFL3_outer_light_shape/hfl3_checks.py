"""HFL3 checks of the outer-light tables. python3 hfl3_checks.py cache/tables3.npz   (HFL3_MUTATE=mass: F is put on the round part of the outer light too)
K1: a direct solve at F = 0.5 against the straight line between F = 0.3 and 0.7. K3a: this lane's program at F = 0.7 gives the tables HFL1 and HFL2 made."""
import os,sys,types; HERE=os.path.dirname(os.path.abspath(__file__)); D1,D2=[os.path.join(HERE,"..",d) for d in ("HFL1_halo_flattening","HFL2_window_law_halo_shape")]; sys.path[:0]=[HERE,D1,D2]; MUT=os.environ.get("HFL3_MUTATE","")
if MUT:
    for name,f,a,b in (("hfl1_law",D1,"M=m0+(M-m0)*(1+(body.outer[1]-1)*w)","M=M*(1+(body.outer[1]-1)*w)"),("hfl2_window",D2,"m=m0+(m-m0)*(1+(body.outer[1]-1)*w)","m=m*(1+(body.outer[1]-1)*w)")):
        p=os.path.join(f,name+".py"); s=open(p).read(); assert s.count(a)==1; m=types.ModuleType(name); m.__file__=p; sys.modules[name]=m; exec(compile(s.replace(a,b),p,"exec"),m.__dict__)
import numpy as np, multiprocessing as mp, hfl3_tables as T
N=np.load(sys.argv[1]); X=N["X"]; w=(X>=3)&(X<=25); Z1=np.load(os.path.join(D1,"cache/tables.npz")); Z2=np.load(os.path.join(D2,"cache/tables2.npz")); old=lambda i,q: np.concatenate([Z1[f"red|out0.7|{i}|{q}"],Z2[f"red|out0.7|{i}|{q}"]]); L=["FLAT-A","P","S-gauss","S-poisson"]; ix=[T.LAWS.index(l) for l in L]
if __name__=="__main__":
    J=[("A",.7,i,q) for i in (1,6) for q in (.4,.7)]; [T.T2.S.Hm1(s,1.) for s in ("gauss","poisson")]; bad=[]; say=lambda n,ok,t:(bad.append(n) if not ok else None,print(("PASS " if ok else "FAIL ")+n+" "+t,flush=True))
    with mp.get_context("fork").Pool(4) as P: new=dict(P.imap_unordered(T.one,J))
    e=np.array([[[abs(new[j][l,c][w]/old(*j[2:])[l,c][w]-1).max() for l in ix] for c in (0,1)] for j in J]); say("K3a F = 0.7 against the older tables",e.max()<.01,"largest difference, shape signal "+" ".join(f"{a} {b:.4f}" for a,b in zip(L,e[:,0].max(0)))+"; round signal "+" ".join(f"{b:.4f}" for b in e[:,1].max(0)))
    if not MUT:
        e=np.array([[abs(.5*(N[f"A|0.3|{i}|{q}"][l,0]+old(i,q)[l,0])[w]/N[f"A|0.5|{i}|{q}"][l,0][w]-1).max() for l in ix] for i in (1,6) for q in (.4,.7)]); say("K1 straight line at F = 0.5",e.max()<.03,"largest difference at 3 to 25 r_M: "+" ".join(f"{a} {b:.4f}" for a,b in zip(L,e.max(0))))
        r=np.array([[(N[f"A|0.3|{i}|{q}"][l,0]/old(i,q)[l,0])[w].mean() for l in ix] for i in (1,6) for q in (.4,.7)]); print("     shape signal at F = 0.3 over F = 0.7, mean over 3 to 25 r_M, small and large galaxy, axis ratio 0.4 and 0.7:"," | ".join(f"{a} "+" ".join(f"{v:.2f}" for v in r[:,k]) for k,a in enumerate(L)))
    print("all checks","PASS" if not bad else "FAIL: "+", ".join(bad)); sys.exit(1 if bad else 0)
