"""SHO39, set A: does the verdict on the action's disc field survive if an unknown outer decline (or rise), an unknown gas share effect or an unknown stellar slope is left free beside it? s39_free.py K | print"""
import sys,json,numpy as np, s39_fit as F, s39_ord as O, s39_vars as W, s39_side as D
C=F.C; T=W.T; N=F.names("A"); O10=O.ord_("10")
X={"nothing":None,"outer slope beyond 2 lengths":W.tabf(lambda x,i,j:np.maximum(np.log(x["R"]/2/x["Rd"]),0)),"straight line in R beyond 2 lengths":W.tabf(lambda x,i,j:np.maximum(x["R"]/x["Rd"]-2,0)/3),"slope in ln R everywhere":W.tabf(lambda x,i,j:np.log(x["R"]/x["Rd"])),"R over the last radius":W.tabf(lambda x,i,j:x["R"]/x["R"][-1]),
   "slope in the disc stars":D.V2["slope in disc stars"],"gas share of the pull":W.VAR["gas share of pull"],"external field, 0.03 a0":None}
import s39_phys as Q
X["external field, 0.03 a0"]=Q.efe(.03)
SAM={"clean":O.CLEAN,"beyond":F.OUT,"inside up to 65":O.SAM["clean inside"],"up to 65, all radii":O.LOW}
if sys.argv[1]=="print":
    for z in SAM:
        print(z)
        for k,n in enumerate(X): r=json.load(open(f"parts/free_{k}.json"))[z]; print(f"   {n:36s} T {r['A']:+.2f} +- {r['e']:.2f}, {(1-r['A'])/r['e']:.1f} errors below 1"+(f" | it {r['x']:+.3f} +- {r['xe']:.3f}, gain {r['gain']:.0f}" if n!="nothing" else "")+f" | action minus round with it free {r['d']:+.0f}")
else:
    k=int(sys.argv[1]); n=list(X)[k]; f=X[n]; o={}
    for z,cut in SAM.items():
        S=F.build(N,tabs=[T]+([f] if f else [])+[O10],cut=cut); t=[None]*bool(f); r=F.fit(S,A=[None]+t+[1.],q=None); a=F.fit(S,A=[0.]+t+[1.],q=None); b=F.fit(S,A=[1.]+t+[1.],q=None); g=F.fit(S,A=[None]+[0.]*bool(f)+[1.],q=None) if f else r
        o[z]=dict(A=r["val"][1],e=r["err"][1],x=r["val"][2] if f else 0,xe=r["err"][2] if f else 0,gain=g["f"]-r["f"],d=b["f"]-a["f"])
    json.dump(o,open(f"parts/free_{k}.json","w"))
