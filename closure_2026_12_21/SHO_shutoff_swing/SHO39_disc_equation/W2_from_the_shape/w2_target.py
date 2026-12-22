"""W2: the target. Leftover from the round relation (ordinary gas effects in) in ln V, free steps (straight lines between nodes). Reference node is 0. Set A. w2_target.py SAMPLE [gam]"""
import sys,json,os; import w2_vars as v, numpy as np
F,W,O,C,T=v.F,v.W,v.O,v.C,v.T; sm=sys.argv[1]; gam=float(sys.argv[2]) if len(sys.argv)>2 else F.GAM; cut=v.SAM[sm]; N=F.names("A")
AX={"R/Rd":(np.array([.25,.5,.8,1.2,2,3,4.5,7,11]),4,lambda x,i,j:x["R"]/x["Rd"]),"g_N/a0":(np.array([.01,.02,.04,.08,.16,.32,.7,1.6,5,15]),4,lambda x,i,j:W.yb(x,i,j)[0])}; out={}
for ax,(nd,ref,f) in AX.items():
    ln=np.log(nd); I=np.eye(len(nd)); K=[k for k in range(len(nd)) if k!=ref]
    hat=lambda k:W.tabf(lambda x,i,j:np.interp(np.clip(np.log(f(x,i,j)),ln[0],ln[-1]),ln,I[k]))
    pts=np.concatenate([np.log(f(F.NM[n],2,2))[C.used(F.NM[n])&cut(F.NM[n])] for n in N]); pts=np.clip(pts,ln[0],ln[-1]); cnt=[int((np.interp(pts,ln,I[k])>.5).sum()) for k in range(len(nd))]; K=[k for k in K if cnt[k]>=8]
    S=F.build(N,tabs=[T]+[hat(k) for k in K]+[O.ord_("10")],cut=cut,gam=gam)
    for fn,la in (("free",None),("canonical",F.L0),("alt",F.LALT)):
        b=F.fit(S,la=la,A=[0.]+[0.]*len(K)+[1.],q=None); r=F.fit(S,la=la,A=[0.]+[None]*len(K)+[1.],q=None); o=1 if la is None else 0
        out[f"{ax} {fn}"]=dict(a0=float(np.exp(r["p"]["la"])*1e10),gain=b["f"]-r["f"],nodes=[float(nd[k]) for k in K],ref=float(nd[ref]),lnV=[.5*q for q in r["val"][o:o+len(K)]],err=[.5*q for q in r["err"][o:o+len(K)]],count=[cnt[k] for k in K],q=r["val"][-1])
        z=out[f"{ax} {fn}"]; print(f"{sm} gam {gam} | {ax:7s} {fn:9s} a0 {z['a0']:.2f} q {z['q']:.2f} gain {z['gain']:.1f} | "+"  ".join(f"{a:g}: {100*q:+.1f}({100*e:.1f})" for a,q,e in zip(z["nodes"],z["lnV"],z["err"])),flush=True)
json.dump(out,open(f"W2_from_the_shape/out/target_{sm.replace(' ','')}_{gam:g}.json","w"),indent=1)
