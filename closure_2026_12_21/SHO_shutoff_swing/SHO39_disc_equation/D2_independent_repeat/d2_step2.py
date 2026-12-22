from d2_gas import *
import sys
G=load(); C={}
for tag,kw in (("nu",{}),("round",dict(mode="round")),("s8",dict(sig=8.)),("s12",dict(sig=12.))): C[tag]={g["nm"]:gas_terms(g,**kw) for g in G}
c=C["nu"]
np.savez(os.path.join(H,"d2_gas_cache.npz"),**{f"{t}|{n}|{k}":v[k] for t in C for n,v in C[t].items() for k in v})
fr=[];
for g in G:
    q=c[g["nm"]]; fr.append([np.sqrt(np.mean((q["back"]-g["vg"])**2))/abs(g["vg"]).max(),np.median(q["h"]/g["R"]),q["d"].min()/abs(g["vg"]).max()])
print("inversion rms/peak: median %.3f max %.3f; median h/R %.2f; max drop of gas V2/peak: median %.3f"%(np.median([f[0] for f in fr]),max(f[0] for f in fr),np.median([f[1] for f in fr]),np.median([f[2] for f in fr])))
dv={t:{n:v["d"] for n,v in C[t].items()} for t in C}; s2={t:{n:v["s2"] for n,v in C[t].items()} for t in C}
for s in SEL: show("thick only",s,run(G,s,dvg=dv["nu"]))
for t in C:
    for s in (SEL if t=="nu" else ("out","clean")): show("both "+t,s,run(G,s,dvg=dv[t],s2=s2[t]))
for s in SEL: show("both,2nd noise",s,run(G,s,dvg=dv["nu"],s2=s2["nu"],noise="second"))
