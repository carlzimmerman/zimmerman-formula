"""SHO39 part 1 on real speeds: A and the ripple factor q. s39_part1.py SET (A, B or AB) | print"""
import sys,json,numpy as np, s39_fit as F
FT=(("free",None),("canonical",F.L0),("alt",F.LALT))
if sys.argv[1]!="print":
    st=sys.argv[1]; G=F.names(st); r={}
    for z,c in F.ZONE.items():
        for w in (.5,.25,1.):
            S=F.build(G,cut=c,w=w)
            for fn,la in FT:
                if w!=.5 and fn!="free": continue
                a=F.fit(S,la=la); b=F.fit(S,la=la,q=None); i=0 if la is not None else 1; f0=F.fit(S,la=la,A=[0.])["f"]; f1=F.fit(S,la=la,A=[1.])["f"]; r[f"{z}|{w}|{fn}"]=dict(A1=[a["val"][i],a["err"][i]],A=[b["val"][i],b["err"][i]],q=[b["val"][i+1],b["err"][i+1]],gain_q=a["f"]-b["f"],round=f0-a["f"],field=f1-a["f"],n=a["n"],pts=a["pts"],a0=float(np.exp(b["p"]["la"])*1e10))
        S=F.build(G,cut=c,split=True); d=F.fit(S,q=[None,None],split=True); r[f"{z}|gas and stars"]=dict(A=[d["val"][1],d["err"][1]],qgas=[d["val"][2],d["err"][2]],qstar=[d["val"][3],d["err"][3]])
    json.dump(r,open(f"parts/part1_{st}.json","w"),indent=1)
else:
    for st in ("A","B","AB"):
        try: r=json.load(open(f"parts/part1_{st}.json"))
        except FileNotFoundError: continue
        print("SET",st)
        for k,v in r.items():
            if "gas" in k: print(f"  {k:26s} A {v['A'][0]:+.2f} +- {v['A'][1]:.2f}  q gas {v['qgas'][0]:+.2f} +- {v['qgas'][1]:.2f}  q stars {v['qstar'][0]:+.2f} +- {v['qstar'][1]:.2f}")
            else: print(f"  {k:26s} q=1: A {v['A1'][0]:+.2f} +- {v['A1'][1]:.2f} | q free: A {v['A'][0]:+.2f} +- {v['A'][1]:.2f}, q {v['q'][0]:.2f} +- {v['q'][1]:.2f}, gain {v['gain_q']:.1f} | above best, q=1: round {v['round']:.0f}, field {v['field']:.0f} | {v['n']} gal {v['pts']} pts a0 {v['a0']:.2f}")
