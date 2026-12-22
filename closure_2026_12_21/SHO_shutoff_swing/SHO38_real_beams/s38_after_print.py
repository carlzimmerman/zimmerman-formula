"""prints the after-the-fact checks from parts/after_*.json"""
import json,numpy as np
L=lambda p:json.load(open(f"parts/after_{p}.json"))
for p in ("src","rad","ml","two"):
    for k,v in L(p).items(): print(f"{k:42s} A {v['A']:+.2f} +- {v['e']:.2f}  canonical {v['can']:+.2f} alt {v['alt']:+.2f} (n {v['n']}, {v['pts']} pts, a0 {v['a0']*1e10:.2f})")
for p in ("e0","e1","e2"):
    r=L(p); z=list(r)[0].split(" eN")[0]; ref=r[f"{z} eN 0.0"]["round"]; print(z+", external field e_N: "+"; ".join(f"{k.split('eN ')[1]}: A {v['free'][0]:+.2f}, round {v['round']-ref:+.0f}, field {v['field']-ref:+.0f}" for k,v in r.items()))
r=L("prof"); b=r["bins"]; M=[v for m in range(4) for v in L(f"prof{m}").values()]; print("mean ln V minus round relation, bins in disc lengths "+"  ".join(f"{b[i]}-{b[i+1]}" for i in range(len(b)-1)))
for k,mk in (("all used classes","all"),("sharp only","sharp")):
    print(f"{k:22s} data  "+" ".join(f"{q:+.3f}({e:.3f})" for q,e in zip(r[k]["mean"],r[k]["err"])))
    for z,n in ((0,"round"),(1,"field")): q=np.array([m[mk] for m in M if m["kind"]==z]); print(f"{'':22s} {n:5s} "+" ".join(f"{u:+.3f}({s:.3f})" for u,s in zip(q.mean(0),q.std(0,ddof=1)/len(q)**.5))+f"   mean of {len(q)} simulated samples")
print("galaxies per bin",r["all used classes"]["n"],"sharp",r["sharp only"]["n"]); print(json.dumps(L("gal")))
