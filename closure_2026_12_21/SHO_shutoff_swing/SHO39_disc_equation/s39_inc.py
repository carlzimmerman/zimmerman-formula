"""SHO39 exploration, set A: does the inner deficit depend on the viewing angle? and what carries the outer misfit? s39_inc.py cuts | outer | print"""
import sys,json,numpy as np, s39_fit as F, s39_side as D
C=F.C; T=D.T; SL=D.V2["slope in disc stars"]; deg=lambda n:np.degrees(F.NM[n]["inc"]); N=F.names("A")
def two(g,z,**kw):
    S=F.build(g,tabs=[T,SL],cut=F.ZONE[z],**kw)
    if len(S)<5: return None
    b=F.fit(S,A=[0.,0.]); t=F.fit(S,A=[None,0.]); u=F.fit(S,A=[0.,None]); v=F.fit(S,A=[None,None]); return dict(T=[t["val"][1],t["err"][1]],gT=b["f"]-t["f"],s=[u["val"][1],u["err"][1]],gs=b["f"]-u["f"],both=[v["val"][1],v["err"][1],v["val"][2],v["err"][2]],gb=b["f"]-v["f"],n=len(S),pts=t["pts"])
if sys.argv[1]=="cuts":
    r={}
    for n,lo,hi in (("30-55",30,55),("55-65",55.01,65),("65-75",65.01,75),("75-90",75.01,90.1),("30-65",30,65),("30-70",30,70),("65-90",65.01,90.1)):
        for z in ("inside","beyond","whole"): r[f"{n} {z}"]=two([x for x in N if lo<=deg(x)<=hi],z)
    json.dump(r,open("parts/inc_cuts.json","w"),indent=1)
elif sys.argv[1]=="outer":
    r={}; X=C.NAME; top={"UGC00731"}
    ref=lambda n:F.NM[n]["refs"]
    for n,g,kw in (("all",N,{}),("without UGC 731",[x for x in N if x not in top],{}),("class C",N,dict(cls="C")),("classes S and U",N,dict(cls="SU")),("class X",N+[],dict(cls="X")),("no blur",N,dict(blur=False)),("inclination to 65",[x for x in N if deg(x)<=65],{}),("inclination above 65",[x for x in N if deg(x)>65],{}),("no gradient",N,dict(gam=0.))): r[n]=two(g,"beyond",**kw)
    json.dump(r,open("parts/inc_outer.json","w"),indent=1)
else:
    for f in ("inc_cuts","inc_outer"):
        for n,v in json.load(open(f"parts/{f}.json")).items():
            if v: print(f"{n:24s} T alone {v['T'][0]:+.2f} +- {v['T'][1]:.2f} (gain {v['gT']:.0f}) | star slope alone {v['s'][0]:+.2f} +- {v['s'][1]:.2f} (gain {v['gs']:.0f}) | both: T {v['both'][0]:+.2f} +- {v['both'][1]:.2f}, slope {v['both'][2]:+.2f} +- {v['both'][3]:.2f} (gain {v['gb']:.0f})  {v['n']} gal {v['pts']} pts")
