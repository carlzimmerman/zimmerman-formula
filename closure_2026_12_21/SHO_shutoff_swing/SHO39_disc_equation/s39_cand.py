"""SHO39 part 2, the one test of the finalists by ADDENDUM_A13.   s39_cand.py all SETS | run SETS K | words SETS      SETS = A (rehearsal), B, AB, X
Refuses B, AB and X unless ADDENDUM_A13.md is committed. The finalists and their constants are the list FIN below, frozen with that addendum; nothing is chosen here.
Every equation gets the same freedom: a0, the ripple factor q and four nuisances per galaxy are refitted for the round relation, the action's field and the finalist.
Printed per zone: gain in -2 ln L over the round relation and over the action; the same without the finalist's three best galaxies; how many galaxies gain;
size of the finalist's effect if free and the leftover size of the action's effect T with the finalist in place, each in two estimators (common fit | galaxies with their own size, mean with scatter)."""
import os,sys,json,subprocess,numpy as np, s39_fit as F, s39_ord as O, s39_final as Z
H=os.path.dirname(os.path.abspath(__file__)); T=Z.T
def cloud(kind,w=None):
    """round cloud of extra mass: RMphi = the law's own flux through each sphere, RMs = the law on the mean enclosed baryons; w caps its mean density inside each radius, in units of the critical density today"""
    def f(x):
        import sys as _s; _s.path.insert(0,os.path.join(H,"E4_cold_dark_energy")); import e4_score as E
        return E.tab(E.LIST[kind if w is None else f"{dict(RMphi='capphi',RMs='caps')[kind]}_{w:g}"][2])(x)
    return f
FIN={"RMphi":cloud("RMphi"),"RMphi capped 3e5":cloud("RMphi",3e5)}
ZON={"clean":O.CLEAN,"clean inside":O.SAM["clean inside"],"beyond":F.OUT,"all":None}; SMALL=35.        # km/s: galaxies whose observed speed never passes this are left out in one check
def own(S,p,k):
    """each galaxy's own best amplitude k near the common fit, then the mean of a population with scatter; error by resampling galaxies (s39_final.spread for any amplitude)"""
    a,v=[],[]
    for s in S:
        f,g,h=s.eval(p,[1+k])
        if h[0,0]>1e-3: a.append(p["A"][k]-g[0]/h[0,0]); v.append(2/h[0,0])
    a,v=np.array(a),np.array(v)
    if len(a)<4: return dict(mean=float("nan"),err=float("nan"),n=len(a))
    t=np.concatenate([[0],np.geomspace(.02,8,60)])
    def ml(i): w=1/(v[i]+t[:,None]**2); m=(w*a[i]).sum(1)/w.sum(1); return m[np.argmin((np.log(v[i]+t[:,None]**2)+w*(a[i]-m[:,None])**2).sum(1))]
    r=np.random.default_rng(3); n=len(a); b=[ml(r.integers(0,n,n)) for _ in range(400)]; return dict(mean=float(ml(np.arange(n))),err=float(np.diff(np.percentile(b,[16,84]))[0]/2),n=n)
def judge(g,z,tab,la=None,gam=.03,small=False):
    if small: g=[n for n in g if F.NM[n]["V"].max()>SMALL]
    S=F.build(g,tabs=[T,tab,O.ord_("10")],cut=ZON[z],gam=gam); k=dict(q=None,la=la)
    r=F.fit(S,A=[0.,0.,1.],**k); a=F.fit(S,A=[1.,0.,1.],**k); c=F.fit(S,A=[0.,1.,1.],**k); s=F.fit(S,A=[0.,None,1.],**k); t=F.fit(S,A=[None,1.,1.],**k); v=lambda w,n:[w["val"][w["keys"].index(n)],w["err"][w["keys"].index(n)]]
    e=np.array(r["each"])-np.array(c["each"]); ea=np.array(a["each"])-np.array(c["each"]); i=np.argsort(-e)[:3]; j=np.argsort(-ea)[:3]
    return dict(n=r["n"],pts=r["pts"],over_round=r["f"]-c["f"],over_action=a["f"]-c["f"],round3=float(np.delete(e,i).sum()),action3=float(np.delete(ea,j).sum()),better=int((e>0).sum()),best=[r["names"][q] for q in i],size=v(s,"A1"),left=v(t,"A0"),size_own=own(S,s["p"],1),left_own=own(S,t["p"],0),a0=float(np.exp(c["p"]["la"])*1e10),q=float(c["p"]["q"][0]))
TASK=[(f,z,"free",.03,False) for f in FIN for z in ZON]+[(f,z,la,.03,False) for f in FIN for z in ("clean","beyond") for la in ("can","alt")]+[(f,z,"free",0.,False) for f in FIN for z in ("clean","beyond")]+[(f,z,"free",.03,True) for f in FIN for z in ("clean","beyond")]
def run(sets,k): f,z,la,gam,small=TASK[k]; json.dump(judge(F.names(sets),z,FIN[f],dict(free=None,can=F.L0,alt=F.LALT)[la],gam,small),open(os.path.join(H,"parts",f"cand_{sets}_{k}.json"),"w"))
def words(sets):
    print(f"SET {sets}. Finalists against the round relation and the action's own disc field")
    for k,(f,z,la,gam,small) in enumerate(TASK):
        r=json.load(open(os.path.join(H,"parts",f"cand_{sets}_{k}.json"))); w=f"a0 {la}"+(", no mass-to-light gradient" if gam==0 else "")+(f", without galaxies under {SMALL:.0f} km/s" if small else "")
        print(f"   {f:18s}{z:13s}{w:38s} over round {r['over_round']:+6.1f} ({r['round3']:+6.1f} without its best three), over action {r['over_action']:+6.1f} ({r['action3']:+6.1f}); gains in {r['better']}/{r['n']}; size {r['size'][0]:+.2f} +- {r['size'][1]:.2f} | {r['size_own']['mean']:+.2f} +- {r['size_own']['err']:.2f}; leftover T {r['left'][0]:+.2f} +- {r['left'][1]:.2f} | {r['left_own']['mean']:+.2f} +- {r['left_own']['err']:.2f}; a0 {r['a0']:.2f} q {r['q']:.2f}; best {', '.join(r['best'])}")
if __name__=="__main__":
    m,s=sys.argv[1],sys.argv[2]
    if s!="A" and not Z.frozen(): sys.exit("refused: ADDENDUM_A13.md is not committed")
    if m=="all":
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(5) as p: print("exit codes",set(p.map(lambda k:subprocess.run([sys.executable,"-B",os.path.abspath(__file__),"run",s,str(k)]).returncode,range(len(TASK)))))
        words(s)
    elif m=="run": run(s,int(sys.argv[3]))
    else: words(s)
