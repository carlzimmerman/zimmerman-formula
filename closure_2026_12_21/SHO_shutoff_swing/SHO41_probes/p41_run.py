"""SHO41 step 7: the test itself. python3 -I p41_run.py all GROUP PROCS [MOCK] -> parts/run_GROUP.json and s41_GROUP.out. GROUP = locked needs the committed rules (p41_fit.build refuses otherwise).
MOCK = truth:seed runs the same steps on simulated speeds (a rehearsal, no rules needed)."""
import os,sys,json,pickle,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); sys.dont_write_bytecode=True; import p41_fit as F,p41_power as W; P=F.P
SECOND=dict(side=.04,tie=.3,smooth=.07,reach=3.,nu=4.); STAR=.1*F.LN
def low(g): return float(np.interp(1.,F.XE,g.gg+.5*g.gs))*P.ACC/1e-10          # Newton's pull at one disc length, in 1e-10 m/s^2
SPLIT={"tilt up to 57":lambda g:g.x["inc"]<=57,"tilt above 57":lambda g:g.x["inc"]>57,"weaker pull (under 1.45e-10 at one length)":lambda g:low(g)<1.45,"stronger pull":lambda g:low(g)>=1.45,"Mathewson curves":lambda g:g.x["survey"].startswith("Mathewson"),"other surveys":lambda g:not g.x["survey"].startswith("Mathewson"),"typed as barred":lambda g:g.x["bar"]=="B","not typed as barred":lambda g:g.x["bar"]!="B","up to 3.5 kpc disc length":lambda g:g.x["rd"]<=3.5,"larger discs":lambda g:g.x["rd"]>3.5}
# name -> (options of build, options of solve). MARK = the variants that can earn the tag FRAGILE
VAR={"main":({},{}),"canonical a0, common star scale free (0.1 dex)":({},dict(la=P.L0,free=F.FREE+("lu",),pri=dict(lu=STAR))),"alt a0, common star scale free (0.1 dex)":({},dict(la=P.LALT,free=F.FREE+("lu",),pri=dict(lu=STAR))),"second noise setting":(dict(noise=SECOND),{}),
"central light held in the disc":({},dict(free=("c","lf","q","h","d"),start=dict(b=-F.B0))),"central light held as a ball":({},dict(free=("c","lf","q","h","d"),start=dict(b=1-F.B0))),"thicker stars (1.6 times)":(dict(variant="thick"),{}),"gas ring 1.35 times wider":(dict(variant="gaswide"),{}),"gas ring 0.75 times as wide":(dict(variant="gastight"),{}),"seeing and slit 1.2 arcsec":(dict(fwhm=1.2),{}),"seeing and slit 3 arcsec":(dict(fwhm=3.),{}),"gas pressure support 10 km/s":(dict(press=10.),{}),"another curve of the relation (MLS)":(dict(relation="mls"),{}),"inside only up to 65 degrees":(dict(line=65.),{}),"no bins inside half a disc length":(dict(rmin=.5),{}),"galaxies not typed as barred":(dict(pick=SPLIT["not typed as barred"]),{}),"gas measured, not estimated":(dict(pick=lambda g:g.x["meas"]),{})}
MARK=list(VAR)[1:]
MORE={"SPARC's star gradient, colours ignored":(dict(variant="flat03"),{}),"central ball held 1.4 times heavier":({},dict(free=("c","lf","q","d"),start=dict(b=1-F.B0,h=1.))),"own gradient for weak-pull galaxies":({},dict(free=F.FREE+("d2",))),"gas pressure support 20 km/s":(dict(press=20.),{}),"all tilts up to 78 degrees inside":(dict(line=90.),{}),"no seeing limit on the bins":(dict(see=9.),{}),"no gradient beyond the colours":({},dict(free=("c","lf","q","b","h"))),"colour slope held at 1.0":({},dict(free=("lf","q","b","h","d"))),"ripple factor held at 1":({},dict(free=F.FREE,pri=dict(q=1e-3),start=dict(q=1-F.Q0),zero=dict(q=1-F.Q0))),"inside two lengths only":(dict(zone="inside"),{}),"beyond two lengths only":(dict(zone="beyond"),{}),"within 60 Mpc":(dict(pick=lambda g:g.x["D"]<60),{}),"beyond 60 Mpc":(dict(pick=lambda g:g.x["D"]>=60),{}),**{k:(dict(pick=v),{}) for k,v in SPLIT.items()}}
def get(group,mock,**b):
    if mock: t,s=mock.rsplit(":",1); V,_=W.sample(t,int(s),group); return F.build(group,Vs=V,**b)
    return F.build(group,**b)
def job(a):
    kind,name,group,mock=a; t0=time.time(); b,s=(VAR.get(name) or MORE.get(name)) if kind!="law" else ({},{}); M=get(group,mock,**b)
    if kind=="law":
        R=F.solve(M,name,A=0 if name=="round" else 1); return kind,name,dict(F=R["F"],each=R["each"].tolist(),pen=R["F"]-float(R["each"].sum()),a0=float(np.exp(R["G"]["la"])*1e10),err_lna0=R["err"]["la"],slope=1+R["G"]["c"],gas=float(np.exp(R["G"]["lf"])),q=F.Q0+R["G"]["q"],names=[o.n for o in M.S])
    law="action" if kind=="A" else "settling"; both=kind=="AB"
    R=F.solve(M,"action" if both else law,A=None,both=both,exact=True,**s); k="A"; o=dict(n=M.n,bins=int(M.nb.sum()),size=R["G"]["A"],err=R["err"]["A"],curv=R["curv"]["A"],a0=float(np.exp(R["G"]["la"])*1e10),slope=1+R["G"]["c"],gas=float(np.exp(R["G"]["lf"])),q=F.Q0+R["G"]["q"],round=F.B0+R["G"]["b"],heavy=1+.4*R["G"]["h"],grad=.03*R["G"]["d"],star=.5*float(np.exp(R["G"].get("lu",0.))),F=R["F"],left=R["left"],s=time.time()-t0)
    if both: o.update(B=R["G"]["B"],Berr=R["err"]["B"])
    if name=="main" and not both:                                                   # without the three galaxies that pull the size up most, and down most
        pull=R["infl"]; j=np.argsort(pull); n=[q.n for q in M.S]; o["top"]=[n[i] for i in j[-3:]]; o["low"]=[n[i] for i in j[:3]]
        for w in ("top","low"): z=F.solve(get(group,mock,pick=lambda g:g.n not in o[w]),law,A=None); o["without_"+w]=[z["G"]["A"],z["err"]["A"]]
    return kind,name,o
def lead(D,a,b):
    """gain of law b over law a"""
    x,y=np.array(D["law"][a]["each"]),np.array(D["law"][b]["each"]); e=x-y; pr=D["law"][a]["pen"]-D["law"][b]["pen"]; n=len(e); o=np.sort(e)[::-1]; return dict(gain=float(e.sum()+pr),z=float((e.sum()+pr)/e.std()/np.sqrt(n)),cut=float(o[3:].sum()+pr),up=int((e>0).sum()),n=n)
def report(D,out):
    p=lambda *a:print(*a,file=out); m=D["A"]["main"]; p(f"{m['n']} galaxies, {m['bins']} bins. Sizes: 0 = round relation, 1 = that law. a0 in 1e-10 m/s^2 for 0.5 solar masses per infrared solar light. Errors from the scatter of the galaxies"); p(f"{'':46s} action's disc field A      settling rule B        a0(A)  a0(B)  slope  gradient  gas   ripple round heavy  galaxies")
    for n in list(VAR)+list(MORE):
        if n in D["A"]: a,b=D["A"][n],D["B"][n]; p(f"{n:46s} {a['size']:+.2f} +- {a['err']:.2f}          {b['size']:+.2f} +- {b['err']:.2f}         {a['a0']:.2f}   {b['a0']:.2f}   {a['slope']:.2f}  {a['grad']:+.3f}    {a['gas']:.2f}  {a['q']:.2f}   {a['round']:.2f}  {a['heavy']:.2f}   {a['n']}"+(f"   star scale {a['star']:.2f} {b['star']:.2f}" if "star scale" in n else ""))
    for k,t in (("A","action's disc field"),("B","settling rule")): q=D[k]["main"]; p(f"{t}: without {', '.join(q['top'])}: {q['without_top'][0]:+.2f} +- {q['without_top'][1]:.2f}; without {', '.join(q['low'])}: {q['without_low'][0]:+.2f} +- {q['without_low'][1]:.2f}")
    j=D["AB"]["main"]; p(f"both sizes free together: A {j['size']:+.2f} +- {j['err']:.2f}, B {j['B']:+.2f} +- {j['Berr']:.2f}"); p("laws at full strength, a0 free: gain over the round relation in -2 ln L (errors; without its best three; galaxies that gain) | over the action's field | a0, slope, gas, ripple")
    for l in P.LAWS:
        q=D["law"][l]; g=lead(D,"round",l) if l!="round" else None; h=lead(D,"action",l) if l!="action" else None; f=lambda g:"-" if g is None else f"{g['gain']:+7.1f} = {g['z']:+.1f} ({g['cut']:+.1f}; {g['up']} of {g['n']})"; p(f"  {l:9s} {f(g):40s} | {f(h):40s} | {q['a0']:.3f} (+-{100*q['err_lna0']:.0f} %) {q['slope']:.2f} {q['gas']:.2f} {q['q']:.2f}")
if __name__=="__main__":
    from multiprocessing import get_context
    group,pr=sys.argv[2],int(sys.argv[3]); mock=sys.argv[4] if len(sys.argv)>4 else None; tag=group+("_mock_"+mock.replace(":","_") if mock else ""); J=[(k,n,group,mock) for n in list(VAR)+list(MORE) for k in ("A","B")]+[("AB","main",group,mock)]+[("law",l,group,mock) for l in P.LAWS]; D={"A":{},"B":{},"AB":{},"law":{}}; t0=time.time()
    if group!="practice" and not mock and not F.frozen(): sys.exit("refused: FROZEN_CRITERIA.md is not committed")
    with get_context("fork").Pool(pr) as p:
        for i,(k,n,o) in enumerate(p.imap_unordered(job,J)): D[k][n]=o; print(i+1,"of",len(J),k,n,f"{time.time()-t0:.0f} s",flush=True)
    json.dump(D,open(os.path.join(HERE,"parts",f"run_{tag}.json"),"w")); out=open(os.path.join(HERE,(f"s41_{tag}.out" if not mock else f"parts/s41_{tag}.out")),"w"); report(D,out); out.close()
