"""SHO39: the one opening of the kept-back set B, by ADDENDUM_A13.   s39_final.py all SETS | run SETS TASK | words SETS      SETS = A (rehearsal), B, AB, X
Refuses B, AB and X unless ADDENDUM_A13.md is committed. Everything is computed with the committed tools; nothing is chosen here."""
import os,sys,json,subprocess,numpy as np, s39_fit as F, s39_vars as W, s39_ord as O
H=os.path.dirname(os.path.abspath(__file__)); C=F.C; T=W.T
def frozen():
    f=os.path.join(H,"..","ADDENDUM_A13.md"); g=lambda *a:subprocess.run(["git",*a],capture_output=True,text=True,cwd=H).stdout.strip()
    return bool(g("log","-1","--format=%h","--",f)) and not g("status","--porcelain","--",f)
def at(hi,lo=0.): return lambda x:np.full(len(x["R"]),lo<np.degrees(x["inc"])<=hi)&F.IN(x)
CUT={"clean":O.CLEAN,"beyond":F.OUT,"inside up to 65":O.SAM["clean inside"],"inside above 65":O.SAM["edge-on inside"]}; MORE={"inside up to 70":at(70.),"inside above 70":at(91.,70.)}
def spread(S,p):
    """second estimator: each galaxy's own best size near the common fit (one Newton step, a0 and q as fitted), then the mean of a population with scatter (maximum likelihood); error by resampling galaxies"""
    a,v=[],[]
    for s in S:
        f,g,h=s.eval(p,[1])
        if h[0,0]>1e-3: a.append(p["A"][0]-g[0]/h[0,0]); v.append(2/h[0,0])
    a,v=np.array(a),np.array(v); t=np.concatenate([[0],np.geomspace(.02,8,60)])
    def ml(i):
        w=1/(v[i]+t[:,None]**2); m=(w*a[i]).sum(1)/w.sum(1); k=np.argmin((np.log(v[i]+t[:,None]**2)+w*(a[i]-m[:,None])**2).sum(1)); return m[k],t[k]
    r=np.random.default_rng(3); n=len(a); b=[ml(r.integers(0,n,n))[0] for _ in range(400)]; m,sc=ml(np.arange(n)); return dict(mean=float(m),err=float(np.diff(np.percentile(b,[16,84]))[0]/2),scatter=float(sc),n=n)
def size(g,z,gas,la,gam=.03,drop=(),share=False):
    """size of T on top of the round relation, with a0, the ripple factor q and the nuisances free; gas = 1 puts the thick gas layer and random gas motion in the prediction"""
    S=F.build([n for n in g if n not in drop],tabs=[T,O.ordfix("10")]+([W.VAR["gas share of pull"]] if share else []),cut={**CUT,**MORE}[z],gam=gam); o=[float(gas)]+[None]*bool(share); k=dict(q=None,la=la); r=F.fit(S,A=[None]+o,**k); a=F.fit(S,A=[0.]+o,**k); b=F.fit(S,A=[1.]+o,**k); i=r["keys"].index("A0")
    pull=np.array([s.eval(r["p"],[1])[1][0] for s in S]); top=[r["names"][j] for j in np.argsort(-np.abs(pull))[:3]]
    return dict(A=r["val"][i],err=r["err"][i],action_minus_round=b["f"]-a["f"],n=r["n"],pts=r["pts"],a0=float(np.exp(r["p"]["la"])*1e10),q=float(r["p"]["q"][0]),top=top,own=spread(S,r["p"]),a0_round=float(np.exp(a["p"]["la"])*1e10))
TASK=[(z,g,fn) for z in CUT for g in (1,0) for fn in ("free","can","alt")]+[(z,2,"free") for z in ("clean","beyond")]+[(z,1,"free") for z in MORE]+[(z,3,"free") for z in ("clean","beyond")]
def run(sets,k):
    z,gas,fn=TASK[k]; g=F.names(sets); la=dict(free=None,can=F.L0,alt=F.LALT)[fn]
    if gas==2: s=size(g,z,1,la); r=dict(gam0=size(g,z,1,la,gam=0.),drop3=size(g,z,1,la,drop=s["top"]),top=s["top"])
    elif gas==3: r=size(g,z,1,la,share=True)
    else: r=size(g,z,gas,la)
    json.dump(r,open(os.path.join(H,"parts",f"final_{sets}_{k}.json"),"w"))
def words(sets):
    print(f"SET {sets}. Size of the action's disc effect on top of the round relation (0 = round relation, 1 = the action's field)")
    for k,(z,gas,fn) in enumerate(TASK):
        r=json.load(open(os.path.join(H,"parts",f"final_{sets}_{k}.json")))
        if gas==2: print(f"   {z:16s} no mass-to-light gradient {r['gam0']['A']:+.2f} +- {r['gam0']['err']:.2f}; without {', '.join(r['top'])}: {r['drop3']['A']:+.2f} +- {r['drop3']['err']:.2f}")
        else: print(f"   {z:16s} {['no gas effects','gas effects in','','gas pull free '][gas]:14s} a0 {fn:4s} {r['A']:+.2f} +- {r['err']:.2f} | -2 ln L of the action minus round {r['action_minus_round']:+.0f} | {r['n']} gal {r['pts']} pts | a0 {r['a0']:.2f} (round {r['a0_round']:.2f}) q {r['q']:.2f} | galaxies with their own size: mean {r['own']['mean']:+.2f} +- {r['own']['err']:.2f}, scatter {r['own']['scatter']:.1f}")
if __name__=="__main__":
    m,s=sys.argv[1],sys.argv[2]
    if s!="A" and not frozen(): sys.exit("refused: ADDENDUM_A13.md is not committed")
    if m=="all":
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(5) as p: print("exit codes",set(p.map(lambda k:subprocess.run([sys.executable,"-B",os.path.abspath(__file__),"run",s,str(k)]).returncode,range(len(TASK)))))
        words(s)
    elif m=="run": run(s,int(sys.argv[3]))
    else: words(s)
