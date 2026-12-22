"""SHO41, after the opening: looks at the opened galaxies that were not in the rules. They decide nothing. python3 -I s41_after.py PROCS -> s41_after.out
1 where the curves depart from each law; 2 the same fits with the stars' common numbers free separately in galaxies of weak and strong pull; 3 simulated samples whose stars differ between the two halves the way the fit says: what does the frozen fit make of them?"""
import os,sys,json,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); sys.dont_write_bytecode=True; import p41_fit as F,p41_run as R,p41_power as W; P=F.P
E=np.array([0,.25,.4,.6,.8,1.,1.25,1.5,1.75,2.,2.5,3.,4.,5.9]); CUTS={"halves":[0,1.45,99],"quarters":[0,.75,1.45,2.2,99]}
def within(a,b): return lambda g:a<=R.low(g)<b
def leftover(law,A,free,tag):
    """mean leftover ln(speed) in steps of radius, each galaxy's own four numbers free"""
    M=F.build("locked"); y=np.array([R.low(o.g) for o in M.S]); r=F.solve(M,law,A=A,free=free); T,g=r["T"],r["G"]; m=M.model(law,T,g); res=M.r0-m; _,H,_=M.step(law,T,g); w=(M.nu+M.nb)/(M.nu+(res**2).sum(1)); J=np.empty(m.shape+(4,)); L=[f"{tag}: a0 {np.exp(g['la'])*1e10:.2f}, colour slope {1+g['c']:.2f}, gradient {.03*g['d']:+.3f}, gas {np.exp(g['lf']):.2f}, -2 ln L {r['F']:.1f}"]
    for a in range(3): t=T.copy(); t[:,a]+=.02; J[:,:,a]=(M.model(law,t,g)-m)/.02
    J[:,:,3]=m*M.sig[:,3:4]
    for nm,sel in (("all",y>0),("weaker pull",y<1.45),("stronger pull",y>=1.45)):
        S=np.eye(len(E)-1)/.3**2; b=np.zeros(len(E)-1)
        for i in np.flatnonzero(sel): o=M.S[i]; k=len(o.V); D=np.array([(o.x>=E[j])&(o.x<E[j+1]) for j in range(len(E)-1)]).T*1.; Q=o.W@(D*np.linalg.solve(o.W,m[i,:k])[:,None]); X=J[i,:k]; pr=w[i]*(np.eye(k)-w[i]*X@np.linalg.solve(H[i],X.T)); S+=Q.T@pr@Q; b+=Q.T@pr@res[i,:k]
        C=np.linalg.inv(S); p=C@b; L.append(f"   {nm:14s}"+" ".join(f"{100*v:+5.1f}" for v in p)); L.append(f"   {'  error':14s}"+" ".join(f"{100*np.sqrt(C[j,j]):5.1f}" for j in range(len(b))))
    return L
def job(a):
    kind=a[0]
    if kind=="left": return a,leftover(*a[1:])
    if kind=="law": _,c,k,l=a; q=CUTS[c]; M=F.build("locked",pick=within(q[k],q[k+1])); r=F.solve(M,l,A=0 if l=="round" else 1); return a,(M.n,r["F"],r["each"].tolist(),r["G"])
    if kind=="size": _,c,k,l=a; q=CUTS[c]; M=F.build("locked",pick=within(q[k],q[k+1])); r=F.solve(M,l,A=None,exact=True); return a,(M.n,r["G"]["A"],r["err"]["A"],r["G"])
    if kind=="mock":
        _,truth,seed,GG=a; V={}
        for k,(lo,hi) in enumerate(((0,1.45),(1.45,99))): V.update(split(truth,seed+100*k,within(lo,hi),GG[k]))
        o={}
        for l,n in (("action","A"),("settling","B")):
            z=F.solve(F.build("locked",Vs=V),l,A=None); h=[F.solve(F.build("locked",Vs=V,pick=within(*q)),l,A=None) for q in ((0,1.45),(1.45,99))]; w=[1/x["err"]["A"]**2 for x in h]; o[n]=(z["G"]["A"],sum(x["G"]["A"]*v for x,v in zip(h,w))/sum(w))
        return a,o
def split(truth,seed,pick,G):
    """simulated speeds for part of the galaxies, with given common numbers"""
    r=np.random.default_rng(seed); C=W.pickle.load(open(os.path.join(HERE,"cache","curves.pkl"),"rb")); S=[]; V={}
    for g in P.load("locked"):
        c=C[g.n]; top=.95*np.sqrt(max((g.pulls(("round",))["round"]*g.R)[5:35])); V[g.n]=np.full(len(c["x"]),top)
        if pick(g):
            o=F.One(g,dict(c,V=V[g.n]),zone="all",see=9.)
            if o.ok: S.append(o)
        else: del V[g.n]
    M=F.Many(S); t=r.normal(size=(M.n,4)); m=M.model(truth,t,dict(G,A=0. if truth=="round" else 1.)); nu=F.NOISE["nu"]
    for i,o in enumerate(S): k=len(o.V); V[o.n][o.k]=np.maximum(o.L@(m[i,:k]+r.normal(size=k)*np.sqrt(nu/r.chisquare(nu))),1.)
    return V
if __name__=="__main__":
    from multiprocessing import get_context
    out=open(os.path.join(HERE,"s41_after.out"),"w"); p=lambda *a:(print(*a,file=out,flush=True)); J=[("left","round",0,("lf","q"),"round relation, stars as their colours say"),("left","round",0,F.FREE,"round relation, common star numbers free"),("left","action",1,("lf","q"),"action's own field, stars as their colours say"),("left","action",1,F.FREE,"action's own field, common star numbers free")]+[("law",c,k,l) for c in CUTS for k in range(len(CUTS[c])-1) for l in P.LAWS]+[("size",c,k,l) for c in CUTS for k in range(len(CUTS[c])-1) for l in ("action","settling")]
    with get_context("fork").Pool(int(sys.argv[1])) as pool:
        D={a:o for a,o in pool.imap_unordered(job,J)}; p("After the opening. Decides nothing.\n\n1. Leftover speed (curve over law, per cent) by R/Rd, middle of the step: "+" ".join(f"{(a+b)/2:.2f}" for a,b in zip(E[:-1],E[1:])))
        for a in J[:4]: [p(l) for l in D[a]]
        main=json.load(open(os.path.join(HERE,"parts","run_locked.json"))); p("\n2. Common numbers of the stars free separately in groups of galaxies by Newton's pull at one disc length (1e-10 m/s^2)")
        for c,q in CUTS.items():
            n=len(q)-1; F0=sum(D["law",c,k,"round"][1] for k in range(n)); p(f"{c}, cut at {q[1:-1]}: the round relation improves by {main['law']['round']['F']-F0:.1f} for {(n-1)*7} more numbers")
            for k in range(n): g=D["law",c,k,"round"][3]; p(f"   {q[k]} to {q[k+1]}: {D['law',c,k,'round'][0]} galaxies, a0 {np.exp(g['la'])*1e10:.2f}, colour slope {1+g['c']:.2f}, gradient {.03*g['d']:+.3f}, gas {np.exp(g['lf']):.2f}, ripple {F.Q0+g['q']:.2f}, central light round {F.B0+g['b']:.2f} heavy {1+.4*g['h']:.2f} | A {D['size',c,k,'action'][1]:+.2f} +- {D['size',c,k,'action'][2]:.2f}, B {D['size',c,k,'settling'][1]:+.2f} +- {D['size',c,k,'settling'][2]:.2f}")
            for l,t in (("action","A"),("settling","B")): s=np.array([D["size",c,k,l][1:3] for k in range(n)]); w=1/s[:,1]**2; p(f"   {t}, weighted mean of the groups: {(s[:,0]*w).sum()/w.sum():+.2f} +- {w.sum()**-.5:.2f}, chi2 {((s[:,0]-(s[:,0]*w).sum()/w.sum())**2*w).sum():.1f} for {n-1}")
            for l in P.LAWS[1:]: e=np.concatenate([np.array(D["law",c,k,"round"][2])-np.array(D["law",c,k,l][2]) for k in range(n)]); t=F0-sum(D["law",c,k,l][1] for k in range(n)); o=np.sort(e)[::-1]; p(f"   {l:9s} over the round relation {t:+.1f} = {t/e.std()/len(e)**.5:+.1f} errors ({t-o[:3].sum():+.1f} without its best three)")
        GG=[D["law","halves",k,"round"][3] for k in (0,1)]; GA,GS=([D["law","halves",k,l][3] for k in (0,1)] for l in ("action","settling")); K=[("mock",t,700+i,g) for i in range(12) for t,g in (("round",GG),("action",GA),("settling",GS))]; M={}
        for a,o in pool.imap_unordered(job,K): M.setdefault(a[1],[]).append(o)
        p("\n3. Simulated samples (12 each) whose stars differ between the two halves the way the fits say: size found by the frozen fit, and by the two halves fitted separately")
        for t in ("round","action","settling"):
            for n in "AB": v=np.array([o[n] for o in M[t]]); p(f"   truth {t:8s} {n}: frozen fit {v[:,0].mean():+.2f}, spread {v[:,0].std(ddof=1):.2f}; halves {v[:,1].mean():+.2f}, spread {v[:,1].std(ddof=1):.2f}")
    out.close()
