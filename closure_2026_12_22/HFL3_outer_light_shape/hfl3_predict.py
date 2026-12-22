"""HFL3: halo flattening of red galaxies with measured outer light, all laws, both footings, words. python3 hfl3_predict.py cache/tables3.npz F.json OUT.json
Everything is HFL1's and HFL2's own code (masses, sizes, tilts, estimator, words); only the outer light's flattening factor F differs by mass column."""
import os,sys,json; HERE=os.path.dirname(os.path.abspath(__file__)); D1,D2=[os.path.join(HERE,"..",d) for d in ("HFL1_halo_flattening","HFL2_window_law_halo_shape")]; sys.path[:0]=[D1,D2]; T3,FJ,OUT=sys.argv[1:4]
import numpy as np
sys.argv=["x",os.path.join(D1,"cache/tables.npz")]; import hfl1_predict as P1
sys.argv=["x",os.path.join(D2,"cache/tables2.npz")]; import hfl2_predict as P2
import hfl1_template as TP; TP.MUT=""
N=np.load(T3); assert np.allclose(N["X"],P1.X) and np.allclose(N["X"],np.exp(P2.lX))
new=lambda r: np.array([[N[f"{r}|0.3|{i}|{q}"] for q in (.4,.7)] for i in range(8)])                          # size, axis ratio, law, (A, DeltaSigma), X
for r in "AB": a=new(r); P1.RT[r]=a[:,:,:3]; P2.RT[r]=a[:,:,3:]
LAW=["FLAT-A","ROUND","P","S-gauss","S-poisson","T(5.55)","T(178)"]; HEAD=["FLAT-A","P"]
B=TP.load(); PR=TP.PR; CELLS=[(z,m) for z in range(3) for m in range(3)]
def fits(z,m,foot,seen=False,**kw):
    """fitted flattening for each law"""
    b=B["red",z,m]; r=b["r"]; S=np.concatenate([P1.seen(z,m,foot,r),P2.seen(z,m,foot,r)]) if seen else np.concatenate([P1.model("red",z,m,foot,r,**kw)[:,0],P2.model("red",z,m,foot,r,**kw)[:,0]]); f=np.array([TP.fit(b,s)[0] for s in S]); return f[[0,2,3,6,7,4,5]]
def at(F,node): 
    """straight lines in F between the tables; beyond the last ones the nearest line goes on"""
    n=sorted(node); i=int(np.clip(np.searchsorted(n,F)-1,0,len(n)-2)); a,b=n[i],n[i+1]; return node[a]+(node[b]-node[a])*(F-a)/(b-a)
VARY=dict(mass=(dict(ups=1.7),dict(ups=.8)),size=(dict(dsize=.1),dict(dsize=-.1),dict(mode="vdw")),bin=(dict(dm=.1),dict(dm=-.1)))
def cell(z,m,foot,F,Flo,Fhi,cache={}):
    """middle value and range (brackets in quadrature, as ratios) for one bin"""
    k=(z,m,foot)
    if k not in cache:
        g=lambda **kw: {1.:fits(z,m,foot,var="base",**kw) if not kw else fits(z,m,foot,**kw),.7:fits(z,m,foot,var="out0.7",**kw),.3:fits(z,m,foot,var="A",**kw)}
        c=dict(base={**g(),1.5:fits(z,m,foot,var="out1.5")},B={1.:fits(z,m,foot),.3:fits(z,m,foot,var="B")}); c.update({n:[g(**s) for s in v] for n,v in VARY.items()}); c["shape"]=[g(qm=q) for q in (.60,.75)]; b1=c["base"][1.]
        c["light"]=[fits(z,m,foot,var="n6")/b1,fits(z,m,foot,var="n2.5")/b1,np.maximum(fits(z,m,foot,seen=True)/b1,1)]; cache[k]=c
    c=cache[k]; f=at(F,c["base"]); up=np.zeros(len(LAW)); dn=np.zeros(len(LAW)); L={}
    q=dict(outer=[at(Flo,c["base"])/f,at(Fhi,c["base"])/f],change=[at(F,c["B"])/f],light=c["light"],**{n:[at(F,x)/f for x in c[n]] for n in (*VARY,"shape")})
    for n,v in q.items(): v=np.log(np.maximum(np.array(v),1e-6)); a,b=np.maximum(v.max(0),0),np.minimum(v.min(0),0); L[n]=(np.exp(a),np.exp(b)); up+=a**2; dn+=b**2
    return f,f*np.exp(-np.sqrt(dn)),f*np.exp(np.sqrt(up)),L
COL=[("log M* 10-10.5",[c for c in CELLS if c[1]==0]),("log M* 10.5-11",[c for c in CELLS if c[1]==1]),("log M* 11-11.5",[c for c in CELLS if c[1]==2]),("all red",CELLS)]
def run(foot,FF):
    R={c:cell(*c,foot,*FF[c[1]]) for c in CELLS if FF[c[1]] is not None}; o={}
    for lab,cs in COL:
        if any(c not in R for c in cs): continue
        p=np.array([PR["red"][z][m] for z,m in cs]); w=1/p[:,1]**2; fo=(w*p[:,0]).sum()/w.sum(); e=w.sum()**-.5; g=[(w[:,None]*np.array([R[c][i] for c in cs])).sum(0)/w.sum() for i in range(3)]
        for l,n in enumerate(LAW): o[lab,n]=dict(obs=fo,err=e,f=g[0][l],lo=g[1][l],hi=g[2][l],word=P2.word(fo,e,g[0][l],g[1][l],g[2][l]))
    return o,R
if __name__=="__main__":
    J=json.load(open(FJ)); K=["10.0-10.5","10.5-11.0","11.0-11.5"]; FF=[None if J[k] is None or J[k]["F"] is None else (J[k]["F"],J[k]["lo"],J[k]["hi"]) for k in K]; print("F and its range by mass column:",FF); bad=[]; say=lambda n,ok,t:(bad.append(n) if not ok else None,print(("PASS " if ok else "FAIL ")+n+" "+t))
    old1,old2=[json.load(open(os.path.join(d,n))) for d,n in ((D1,"hfl1_predict.json"),(D2,"hfl2_predict.json"))]; res={}
    for foot in ("canonical","alt"):
        o,_=run(foot,[(1.,.7,1.5)]*3); d=[]
        for (lab,n),v in o.items():
            t=old1 if n in ("FLAT-A","ROUND") else old2; k=[x for x in t if x.startswith(f"{foot}|red|") and x.endswith("|"+n) and ((lab=="all red" and "|all|" in x) or (lab!="all red" and "("+lab+")" in x))]; assert len(k)==1,(lab,n,k); q=t[k[0]]; d.append(abs(v["f"]-q.get("pred",q.get("f"))))
        say(f"K2 {foot}: F = 1 returns the printed predictions",max(d)<.001,f"largest difference {max(d):.5f}")
        c=[cell(z,m,foot,1.,.7,1.5)[3]["outer"][1] for z,m in CELLS]; a=np.array([x[LAW.index("P")] for x in c]); say(f"K3 {foot}: F = 0.7 gives HFL2's lower edge for P",(abs(a-.685)<.03).all(),f"factors {a.min():.3f} to {a.max():.3f}")
        c=[cell(z,m,foot,1.,.7,1.5)[3]["outer"] for z,m in CELLS]; a=np.array([[x[0][0],x[1][0]] for x in c]); print("     FLAT-A, outer light x 1.5 and x 0.7:",np.array2string(a.min(0),precision=2),"to",np.array2string(a.max(0),precision=2))
    for name,ff in (("the set values",FF),("my by-hand values, for comparison only",[(.35,.35,.35),(.40,.40,.40),(.68,.68,.68)])):
        for foot in ("canonical","alt"):
            o,R=run(foot,ff); print(f"=== {name}, {foot}")
            for lab,_ in COL:
                if (lab,"P") not in o: print(lab,"no value of F, no word"); continue
                v=o[lab,"P"]; print(f"{lab:15s} measured {v['obs']:.3f} +- {v['err']:.3f}")
                for n in LAW:
                    v=o[lab,n]; print(f"      {n:9s} {v['f']:.3f} "+(f"[{v['lo']:.3f}, {v['hi']:.3f}] measured minus law {(v['obs']-v['f'])/v['err']:+.1f} errors, at the nearer edge {(v['obs']-(v['hi'] if v['obs']>v['f'] else v['lo']))/v['err']:+.1f}: {v['word']}"+("   <- headline" if lab=="all red" and n in HEAD else "") if name=="the set values" else f"{(v['obs']-v['f'])/v['err']:+.1f}"))
            if name=="the set values":
                res.update({f"{foot}|{lab}|{n}":v for (lab,n),v in o.items()})
                for l,n in ((0,"FLAT-A"),(2,"P"),(3,"S-gauss")): print(f"   input ranges {n}, middle redshift bin, light / middle / heavy: "+"; ".join(k+" "+" ".join(f"x{R[1,m][3][k][0][l]:.2f}/{R[1,m][3][k][1][l]:.2f}" for m in range(3) if (1,m) in R) for k in ("outer","change","light","size","mass","bin","shape")))
    json.dump(res,open(OUT,"w"),indent=0); print("all checks","PASS" if not bad else "FAIL: "+", ".join(bad)); sys.exit(1 if bad else 0)
