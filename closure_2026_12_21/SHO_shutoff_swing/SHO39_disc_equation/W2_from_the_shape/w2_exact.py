"""W2: full fits (no linearisation) of leading templates: ten random halvings, both ways, a0 and q refitted on each training half; then the three survival checks. w2_exact.py SAMPLE LABEL..."""
import sys,json; import w2_vars as v, numpy as np
F,O,T=v.F,v.O,v.T; sm=sys.argv[1]; cut=v.SAM[sm]; N=F.names("A"); nm=v.norm(cut)
def ex(k,gam=F.GAM,splits=True,drop=(),blur=True):
    S=F.build([n for n in N if n not in drop],tabs=[T,lambda x:v.stack(x,nm)[k],O.ord_("10")],cut=cut,gam=gam,blur=blur); kw=dict(q=None,nb=200); b=F.fit(S,A=[0.,0.,1.],**kw); r=F.fit(S,A=[0.,None,1.],**kw); d=np.array(b["each"])-np.array(r["each"]); o=dict(full=b["f"]-r["f"],c=r["val"][1],e=r["err"][1],d=d,names=b["names"]); w=F.fit(S,A=[None,None,1.],**kw); o["T"]=(w["val"][1],w["err"][1]); o["cT"]=(w["val"][2],w["err"][2])
    if splits:
        g=[]
        for z in v.splits(len(S),10):
            tr=[s for s,q in zip(S,z) if q]; te=[s for s,q in zip(S,z) if not q]; h=[]
            for A,st in (([0.,0.,1.],b),([0.,None,1.],r)): p=F.fit(tr,A=A,q=None,start=st["p"],nb=2)["p"]; h.append(F.fit(te,la=p["la"],A=p["A"],q=p["q"][0])["f"])
            g.append(h[0]-h[1])
        o["cv"]=(np.mean(g),np.mean(np.array(g)>0),np.std(g))
    return o
for l in sys.argv[2:]:
    k=v.LAB.index(l); o=ex(k); top=np.argsort(-o["d"])[:3]; dr=[o["names"][t] for t in top]; a=ex(k,splits=False,drop=dr); g0=ex(k,gam=0.,splits=False)
    print(f"{sm} | {l}: full gain {o['full']:.1f}, amp {o['c']:+.3f} +- {o['e']:.3f} per spread; held back {o['cv'][0]:+.1f} (spread {o['cv'][2]:.1f}, wins {100*o['cv'][1]:.0f}%); {int((o['d']>0).sum())} of {len(o['d'])} better; with T free: T {o['T'][0]:+.2f} +- {o['T'][1]:.2f}, it {o['cT'][0]:+.3f} +- {o['cT'][1]:.3f} | without {', '.join(dr)}: gain {a['full']:.1f}, amp {a['c']:+.3f} +- {a['e']:.3f} | no mass-to-light gradient: gain {g0['full']:.1f}, amp {g0['c']:+.3f} +- {g0['e']:.3f}",flush=True)
