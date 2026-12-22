"""W2: honest version of 'pick the best variable': the pick itself is made on the training half (largest gain there), then scored on the other half. 100 halvings, both ways. Then survival of the switched T (tau = 0.02), full fits."""
import pickle,collections,w2_vars as v,w2_eq as Q,numpy as np
F,O,T=v.F,v.O,v.T
for sm in v.SAM:
    s=pickle.load(open(f"W2_from_the_shape/out/scores_{sm.replace(' ','')}.pkl","rb")); g,H=s["g"],s["H"]; Z=v.splits(len(g),100); te=v.cvall(g,H,Z); tr=np.empty_like(te); q=g.shape[1]-1
    for a,z in enumerate(Z):
        G,h=g[z].sum(0),H[z].sum(0); val=lambda t:(lambda d:-(G[t]@d+.5*d@h[np.ix_(t,t)]@d))(v.solve(G[t],h[np.ix_(t,t)])); b=val([0,q]); tr[a]=[val([0,k,q])-b for k in range(1,q)]
    for nm,m in (("24 singles" if False else f"{len(v.NAMES)} singles",len(v.NAMES)),(f"all {len(v.LAB)}",len(v.LAB))):
        p=tr[:,:m].argmax(1); y=te[np.arange(len(Z)),p]; print(f"{sm:12s} best of {nm}: mean held-back gain {y.mean():+.1f}, median {np.median(y):+.1f}, positive {100*(y>0).mean():.0f}%; picks: "+"; ".join(f"{v.LAB[k]} {c/2:.0f}%" for k,c in collections.Counter(p).most_common(3)),flush=True)
    i=v.LAB.index("stars' pull rises with radius"); j=v.LAB.index("ln R/Rd"); print(f"             100 halvings: stars' rise {te[:,i].mean():+.1f}, plain ln R/Rd {te[:,j].mean():+.1f}, T {te[:,v.LAB.index(v.PHYS[12])].mean():+.1f}, gas share {te[:,1].mean():+.1f}")
tab=Q.switch(.02)
for sm in ("clean","clean inside","beyond"):
    r=Q.Y.one(sm,tab,nb=100); top=sorted(r["each"],key=lambda n:-r["each"][n])[:3]; a=Q.Y.one(sm,tab,gal=[n for n in F.names("A") if n not in top],nb=100); g0=Q.Y.one(sm,tab,gam=0.,nb=100); print(f"switched T, tau .02, {sm}: gain over round {r['gain']:+.1f}; without {top}: {a['gain']:+.1f}; no gradient {g0['gain']:+.1f}",flush=True)
