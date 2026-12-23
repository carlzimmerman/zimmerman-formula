from core import *
import json as J
A=J.load(open("all.json"))
def bias(var,NM,sm,foot="canonical",seed=5):
    ga=[q for q in S0 if use(q,var)]; ba=[prep(q) for q in ga]; g=np.random.default_rng(seed); o=[]
    for t in range(NM):
        V=[];pert=[]
        for q,(r,b,lms,m,x) in zip(ga,ba):
            v=np.sqrt(law_v2(r,b,foot)); k=len(r); e=np.minimum(np.maximum(q["eV"],3.3),0.3*q["V"]); ly=np.zeros(k); ly[-1]=g.normal(0,.05)
            V.append(np.maximum(v*10**ly+g.normal(0,1,k)*e*v/q["V"],5.)); eD=min(q["eD"]/q["D"],.3)/2.3026
            pert.append((g.normal(0,sm),g.normal(0,.05),g.normal(0,.08),g.normal(0,eD)))
        m,x,ye,yi=table(ga,"law_"+foot,var,V=V,pert=pert); ok=m>9
        o.append(slope(m[ok],x[ok],(ye-yi)[ok]))
    return np.mean(o),np.std(o)/math.sqrt(NM)
for var in ("main","e1","e2","e3","e6","e7","e8"):
    b,eb=bias(var,80,.15)
    a=A["law_canonical/%s/d"%var]; c=A["law_alt/%s/d"%var]
    print("%-5s fake slope from star-mass noise 0.15: %+.4f +- %.4f | canonical corrected %+.4f (%+.1f) %s %s | alt %+.4f (%+.1f) %s %s"%(var,b,eb,a["slope"]-b,(a["slope"]-b)/a["err"],modelword(a["slope"]-b,a["err"]),laneword(a["slope"]-b,a["err"]),c["slope"]-b,(c["slope"]-b)/c["err"],modelword(c["slope"]-b,c["err"]),laneword(c["slope"]-b,c["err"])),flush=True)
