"""SHO39: the leftover from the round relation by radius, in ln V, by ADDENDUM_A13 (H4, H5).   s39_dip.py SETS      SETS = A (rehearsal), B, AB, X
Free steps in R / disc length (straight lines between nodes, 0 at two disc lengths), ordinary gas effects in, a0, ripple factor and nuisances refitted; clean sample. Method of W2_from_the_shape/w2_target.py.
Refuses B, AB and X unless ADDENDUM_A13.md is committed. Nothing is chosen here."""
import os,sys,json,numpy as np, s39_fit as F, s39_vars as W, s39_ord as O, s39_final as Z
C=F.C; T=W.T; ND=np.array([.25,.5,.8,1.2,2,3,4.5,7,11]); REF=4; LN=np.log(ND); I=np.eye(len(ND)); cut=O.SAM["clean"]
def hat(k): return W.tabf(lambda x,i,j:np.interp(np.clip(np.log(x["R"]/x["Rd"]),LN[0],LN[-1]),LN,I[k]))
def run(a):
    sets,fn=a; N=F.names(sets); la=dict(free=None,can=F.L0,alt=F.LALT)[fn]; p=np.concatenate([np.log(F.NM[n]["R"]/F.NM[n]["Rd"])[C.used(F.NM[n])&cut(F.NM[n])] for n in N]); p=np.clip(p,LN[0],LN[-1])
    cnt=[int((np.interp(p,LN,I[k])>.5).sum()) for k in range(len(ND))]; K=[k for k in range(len(ND)) if k!=REF and cnt[k]>=8]; S=F.build(N,tabs=[T]+[hat(k) for k in K]+[O.ordfix("10")],cut=cut)
    b=F.fit(S,la=la,A=[0.]+[0.]*len(K)+[1.],q=None); r=F.fit(S,la=la,A=[0.]+[None]*len(K)+[1.],q=None); o=1 if la is None else 0
    return fn,dict(n=r["n"],a0=float(np.exp(r["p"]["la"])*1e10),gain=b["f"]-r["f"],node=[float(ND[k]) for k in K],lnV=[.5*q for q in r["val"][o:o+len(K)]],err=[.5*q for q in r["err"][o:o+len(K)]],count=[cnt[k] for k in K])
if __name__=="__main__":
    s=sys.argv[1]
    if s!="A" and not Z.frozen(): sys.exit("refused: ADDENDUM_A13.md is not committed")
    from multiprocessing import get_context
    with get_context("fork").Pool(3) as p: D=dict(p.map(run,[(s,f) for f in ("free","can","alt")]))
    json.dump(D,open(os.path.join(Z.H,"parts",f"dip_{s}.json"),"w"),indent=1); print(f"SET {s}, clean discs: leftover from the round relation in per cent of the speed (error), by radius in disc lengths; 0 at two lengths")
    for f,r in D.items(): print(f"   a0 {f:4s} {r['a0']:.2f} | {r['n']} gal | "+"  ".join(f"{a:g}: {100*q:+.1f} ({100*e:.1f})" for a,q,e in zip(r["node"],r["lnV"],r["err"]))+f" | gain {r['gain']:.1f}")
