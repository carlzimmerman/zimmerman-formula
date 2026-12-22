"""quick look at the stored pulls: agreement of the two static fields and size of each candidate, central node"""
import numpy as np, r6_score as Q, s39_fit as F, sys
E=Q.E; keys=sys.argv[1:] or ["heat_s_1","heat_s_2","heat_s_8","flat"]
for n in F.names("A"):
    x=F.NM[n]; q,s=E.z(x),Q.st(x); d=np.abs(s["ql"]+s["gN"]-q["act"])/q["act"]; b=[(k,np.nanmax(np.abs(Q.tab(Q.make(k)[2])(x)))) for k in keys]; rs=np.abs(s["round_s"]/Q.Z.CLOUD["s"](q,q["R"][None,None])-1)
    print(f"{n:12s} ql/act-1 max {d.max():.3f} at centre {d[2,2].max():.3f} | cloud own/e4 {rs[2,2].max():.3f} | "+" ".join(f"{k} {v:.2f}" for k,v in b)+f" | {F.C.used(x).sum()} pts, R {x['R'][0]:.2f}")
