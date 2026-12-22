"""D1: shift of A by every suspect, truth A = 1 and 0. python3 d1_run.py FIRST LAST [seeds] (effects by number; parts/eff_NAME.json, skipped if there) | print"""
import sys,json,os,time,numpy as np,d1_core as D,d1_effects as E
F,C=D.F,D.C
NZ=lambda fs,r0=None:(lambda x,r:(C.LANE[0]*np.exp(fs*r.normal()),C.LANE[1] if r0 is None else r.uniform(*r0)))
L=[("molecular gas, 7 % of the stars, along 0.9 disc lengths",dict(eff=E.M("molecular gas 7 %"))),
("molecular gas 16 %",dict(eff=E.M("molecular gas 16 %"))),
("helium and metals by mass",dict(eff=E.M("helium and metals"))),
("HI mass +10 %",dict(eff=E.M("gas mass +10 %"))),
("true gradient .03 solved in full",dict(eff=E.gradient(.03))),
("true gradient .055",dict(eff=E.gradient(.055))),
("true gradient .005",dict(eff=E.gradient(.005))),
("true gradient -.02 (dwarf sign)",dict(eff=E.gradient(-.02))),
("gradient scatter .05 per galaxy",dict(eff=E.grad_scatter(),rand=1)),
("stars 1.5 x thicker",dict(eff=E.M("stars 1.5 x thicker"))),
("stars half as thick",dict(eff=E.M("stars half as thick"))),
("gas layer solved in full",dict(eff=E.layer("h10"))),
("gas layer twice as thick, in full",dict(eff=E.layer("2h"))),
("gas beyond the last point",dict(eff=E.M("gas beyond the last point"))),
("gas profile not smoothed",dict(eff=E.ptable("raw"))),
("quasi-linear equation",dict(eff=E.ptable("Tq"))),
("dispersion falling 16 to 6 km/s",dict(eff=E.decl(16,6))),
("dispersion 8 km/s",dict(eff=E.const(8))),
("dispersion 12 km/s",dict(eff=E.const(12))),
("random motion already corrected by all authors",dict(eff=E.rnd(None,None))),
("random motion already corrected, 7 galaxies",dict(eff=E.four)),
("line of sight through the gas layer",dict(eff=E.los(1.))),
("warps, random",dict(eff=E.warp(),rand=1)),
("warps, all to edge-on",dict(eff=E.warp(1),rand=1)),
("warps, all to face-on",dict(eff=E.warp(-1),rand=1)),
("bars 20 %, random angle",dict(eff=E.bar(),rand=1)),
("bars, all lowering the speed",dict(eff=E.bar(always=-1),rand=1)),
("streaming 4.5 %",dict(eff=E.stream(),rand=1)),
("corrected curves still half smeared",dict(beam=E.beamfac(.5))),
("distance error x 1.5, inclination x 1.5",dict(eff=E.tot(E.scale("D",1.1),E.scale("i",1.1)),rand=1)),
("external field .0061",dict(eff=E.efe(.0061))),
("external field .003, scatter x 2.7",dict(eff=E.efe(.003,1.),rand=1)),
("external field .02",dict(eff=E.efe(.02))),
("noise differs per galaxy (x 1.65)",dict(noise=NZ(.5),rand=1)),
("noise correlation .9 to .995",dict(noise=NZ(0,(.9,.995)),rand=1)),
("ripples at .65",dict(q=.65)),
("a0 at the alt footing",dict(la=F.LALT))]
slug=lambda s:"".join(c if c.isalnum() else "_" for c in s)[:48]
def fit(A,seed,k): 
    r=D.ana(D.speeds(A,seed,q=k.get("q",1.),la=k.get("la",F.L0),eff=k.get("eff"),beam=k.get("beam"),noise=k.get("noise"))); return [[r[z]["A"][0],r[z]["q"][0],r[z]["la"][0]] for z in ("clean","beyond")]
def basefit(A,s):
    f=os.path.join(D.HERE,"parts",f"base_{A}_{s}.json")
    if not os.path.exists(f): json.dump(fit(A,s,{}),open(f,"w"))
    return json.load(open(f))
def do(name,k,seeds):
    f=os.path.join(D.HERE,"parts","eff_"+slug(name)+".json"); o=json.load(open(f)) if os.path.exists(f) else dict(name=name,d={})
    for A in (1,0):
        for s in ([None] if not k.get("rand") else [])+list(range(1,(seeds if k.get("rand") else 2)+1)):
            i=f"{A} {s}"
            if i in o["d"]: continue
            try: v=np.array(fit(A,s,k)); o["d"][i]=[v.tolist(),(v-np.array(basefit(A,s))).tolist()]
            except np.linalg.LinAlgError: o["d"][i]=None
    json.dump(o,open(f,"w"))
def summ(name):
    o=json.load(open(os.path.join(D.HERE,"parts","eff_"+slug(name)+".json")))["d"]; r={}
    for A in (1,0):
        d=np.array([v[1] for i,v in o.items() if i.startswith(f"{A} ") and "None" not in i and v]); n=o.get(f"{A} None"); r[A]=(None if not n else np.array(n[1])[:,0],d[:,:,0].mean(0),d[:,:,0].std(0,ddof=1)/len(d)**.5,d[:,:,0].std(0,ddof=1),len(d))
    return r
if __name__=="__main__":
    if sys.argv[1]!="print":
        for name,k in L[int(sys.argv[2-1]):int(sys.argv[2])]: t=time.time(); do(name,k,int(sys.argv[3]) if len(sys.argv)>3 else 6); print(name,round(time.time()-t),flush=True)
    else:
        print("shift of A (mean of paired noisy sets +- its error; in brackets the noise-free shift)\n"+" "*50+"truth 1: clean             beyond          | truth 0: clean             beyond"); rows=[]
        for name,_ in L:
            if not os.path.exists(os.path.join(D.HERE,"parts","eff_"+slug(name)+".json")): continue
            r=summ(name); print(f"{name:50s}"+" | ".join("  ".join(f"{r[A][1][j]:+.2f} +- {r[A][2][j]:.2f} "+(f"({r[A][0][j]:+.2f})" if r[A][0] is not None else "   -   ") for j in (0,1)) for A in (1,0)),r[1][4])
            rows+=[(z+f", truth {A}",r[A][1][j],r[A][2][j],r[A][4]) for A in (1,0) for j,z in enumerate(("clean","beyond"))]
            if len(sys.argv)>2: D.log(rows[-4:],"simulated shift",name)
