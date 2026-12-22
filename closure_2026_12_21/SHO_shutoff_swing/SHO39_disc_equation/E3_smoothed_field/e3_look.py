"""median over set-A galaxies of ln(g/g_round) at R/Rd for stored tables (central node), and how rough they are point to point. No speeds. python e3_look.py NAME ..."""
import e3_core, sys, os, numpy as np, s39_fit as F, warnings; warnings.simplefilter("ignore")
q=np.array([.5,1,1.5,2,3,4,5,6]); print("table".ljust(20)+" ".join(f"{a:6.1f}" for a in q)+"   median point-to-point roughness, radii without solution")
for n in ["T"]+sys.argv[1:]:
    a,r,b=[],[],0
    for g in F.names("A"):
        x=F.NM[g]; p=f"../cache/eq_{n}_{g}.npz"; t=(x["T"] if n=="T" else np.load(p)["t"])[2,2] if n=="T" or os.path.exists(p) else None
        if t is None: continue
        k=F.C.used(x); b+=(~np.isfinite(t[k])).sum(); k&=np.isfinite(t); R=x["R"][k]/x["Rd"]; t=t[k]/2
        if len(t)>3: a.append(np.interp(q,R,t,left=np.nan,right=np.nan)); r.append(np.median(abs(t[1:-1]-(t[2:]+t[:-2])/2)))
    print(n.ljust(20)+" ".join(f"{v:+.3f}" for v in np.nanmedian(a,0)),f"  {np.median(r):.4f} {b}")
