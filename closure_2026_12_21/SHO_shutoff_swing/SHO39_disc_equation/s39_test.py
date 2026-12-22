"""SHO39 test of the fit on simulated samples only. s39_test.py sealed J (SHO38's own samples J, J+8, J+16) | own J (four of 32 new samples) | print"""
import sys,json,glob,os,numpy as np, s39_fit as F
m=sys.argv[1]; ALL=F.names("AB"); r={}
if m=="sealed":
    s=json.load(open(os.path.join(F.L38,"sealed_beams.json"))); Z=np.load(os.path.join(F.L38,"mock_speeds_beams.npz"))
    for j in range(int(sys.argv[2]),24,8):
        V={n:Z[n][j].astype(float) for n in ALL}
        for z,c in F.ZONE.items(): S=F.build(ALL,V=V,cut=c,gam=0.); a=F.fit(S,nb=50); b=F.fit(S,q=None,nb=50); r[f"{j} {z}"]=dict(kind=s["kind"][j],q=1.,A1=a["val"][1],A=b["val"][1],qq=b["val"][2],e=b["err"])
elif m=="own":
    for j in range(int(sys.argv[2]),32,8):
        kind,q=[(0.,1.),(0.,.5),(1.,1.),(1.,.5)][j//8]; V=F.mock(kind,q,900+j)
        for z,c in F.ZONE.items(): S=F.build(ALL,V=V,cut=c); a=F.fit(S,nb=50); b=F.fit(S,q=None,nb=50); r[f"own{j} {z}"]=dict(kind=kind,q=q,A1=a["val"][1],A=b["val"][1],qq=b["val"][2],e=b["err"])
else:
    D={}
    for f in sorted(glob.glob("parts/test_*.json")): D.update(json.load(open(f)))
    for src in ("sealed","own"):
        for z in F.ZONE:
            for k in (0,1):
                for q in (1.,.5):
                    v=[x for n,x in D.items() if n.endswith(" "+z) and n.startswith("own")==(src=="own") and x["kind"]==k and x["q"]==q]
                    if v: A=np.array([x["A"] for x in v]); Q=np.array([x["qq"] for x in v]); A1=np.array([x["A1"] for x in v]); print(f"{src:6s} {z:6s} truth A {k} q {q:.1f}: A {A.mean():+.2f} (scatter {A.std(ddof=1):.2f}, quoted {np.mean([x['e'][1] for x in v]):.2f})  q {Q.mean():.2f} (scatter {Q.std(ddof=1):.2f}, quoted {np.mean([x['e'][2] for x in v]):.2f});  with q held at 1: A {A1.mean():+.2f}   [{len(v)}]")
    sys.exit()
json.dump(r,open(f"parts/test_{m}{sys.argv[2]}.json","w"))
