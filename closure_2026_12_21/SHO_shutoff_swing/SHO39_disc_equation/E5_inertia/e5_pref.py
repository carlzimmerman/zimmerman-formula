"""E5 task 1: round relation (every inertia-type law on circular orbits) against the action's disc field, set A. e5_pref.py run | print. a0 free or held on one footing; footings never pooled."""
import os,sys,json,time,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.dirname(H)); os.chdir(os.path.dirname(H))
import s39_try as Y
F=Y.F; T=Y.T; OUT=os.path.join(H,"e5_pref.json"); SM=("clean","clean inside","beyond"); A=F.names("A"); assert len(A)==57
def boot(e,n=4000): v=np.array(list(e.values())); r=np.random.default_rng(3); return float(np.std([v[r.integers(0,len(v),len(v))].sum() for _ in range(n)]))
def row(z,gal=None,**k):
    r=Y.one(z,T,gal=gal,nb=300,**k); return dict(n=r["n"],pts=r["pts"],round_over_action=-r["gain"],sd=boot(r["each"]),size=r["size"],a0=r["a0"],each=r["each"])
if __name__=="__main__":
    if sys.argv[1]=="run":
        o=json.load(open(OUT)) if os.path.exists(OUT) else {}
        for lab,k in [("base",{}),("gam 0",dict(gam=0.)),("no blur",dict(blur=False)),("gam 0, no blur",dict(gam=0.,blur=False))]:
            for an,la in (("free",None),("canonical",F.L0),("alt",F.LALT)):
                for z in SM:
                    key=f"{lab}|{an}|{z}"
                    if key in o: continue
                    t=time.time(); o[key]=row(z,la=la,**k); json.dump(o,open(OUT,"w")); print(key,round(o[key]["round_over_action"],1),f"{time.time()-t:.0f}s",flush=True)
        for an,la in (("free",None),("canonical",F.L0),("alt",F.LALT)):
            for z in SM:
                key=f"less 3|{an}|{z}"
                if key in o: continue
                e=o[f"base|{an}|{z}"]["each"]; top=sorted(e,key=lambda n:e[n])[:3]     # most negative round-minus-action = pull most toward round
                o[key]=row(z,gal=[n for n in A if n not in top],la=la); o[key]["out"]=top; json.dump(o,open(OUT,"w")); print(key,top,flush=True)
    else:
        o=json.load(open(OUT)); print("round relation better than the action's field by (-2 ln L, +- resampled galaxies); size of T on top of the round relation (round = 0, action = 1)")
        for k,v in o.items(): print(f"{k:38s} {v['n']:3d} gal {v['round_over_action']:+6.1f} +- {v['sd']:4.1f}   size {v['size'][0]:+.2f} +- {v['size'][1]:.2f}   a0 {v['a0']:.2f}"+("   without "+", ".join(v["out"]) if "out" in v else ""))
