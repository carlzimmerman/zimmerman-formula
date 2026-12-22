"""Resampled errors without the top three or without one galaxy, a0 at A = 1 (is the grid edge hit?), outer points split at 65 degrees, small-T points only."""
from d2_core import *
G=load(); z=np.load(os.path.join(H,"d2_gas_cache.npz")); kw=dict(dvg={g["nm"]:z["nu|"+g["nm"]+"|d"] for g in G},s2={g["nm"]:z["nu|"+g["nm"]+"|s2"] for g in G})
i1,i0=np.argmin(abs(AG-1)),np.argmin(abs(AG))
for lab,k in (("no layer",{}),("layer",kw),("layer,2nd",dict(noise="second",**kw))):
    for s in ("out","clean"):
        r=run(G,s,**k); t=[b for a,b in r["inf"]]; Ls=np.sum([like(g,masks(g)[s],**{a:(b[g["nm"]] if isinstance(b,dict) else b) for a,b in k.items()}) for g in G if masks(g)[s].any()],0)
        print(lab,s,"a0 at A=1: %.2f, at A=0: %.2f"%(A0[Ls[:,i1].argmin()],A0[Ls[:,i0].argmin()]))
        show(lab+" w/o3",s,run([g for g in G if g["nm"] not in t],s,**k))
show("layer out<=65","out",run([g for g in G if g["i"]<=65],"out",**kw)); show("layer out>65","out",run([g for g in G if g["i"]>65],"out",**kw))
for g in G: g["fin"]=g["fin"]&(abs(g["T"][2,2])<.1)
for s in ("out","clean","in_lo","in_hi"): show("layer |T|<.1",s,run(G,s,**kw))
