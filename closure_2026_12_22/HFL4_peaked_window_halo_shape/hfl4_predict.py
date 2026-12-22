"""HFL4: halo flattening of red galaxies under the peaked window law, m = 3 and 4, with HFL3's outer light, galaxies, brackets and words. python3 hfl4_predict.py cache/tables4.npz OUT.json
HFL3's program does the averages; only the tables of the law are exchanged."""
import os,sys,json; HERE=os.path.dirname(os.path.abspath(__file__)); D3=os.path.join(HERE,"../HFL3_outer_light_shape"); T4,OUT=sys.argv[1:3]; sys.path.insert(0,D3); sys.argv=["x",os.path.join(D3,"cache/tables3.npz"),os.path.join(D3,"F.json"),"/dev/null"]
import hfl3_predict as P3; import numpy as np; P2,TP=P3.P2,P3.TP; Z=np.load(T4); assert np.allclose(Z["X"],np.exp(P2.lX))
P2.NL=2; P2.Z={k:Z[k] for k in Z.files}; P2.RT={v:np.array([[Z[f"red|{v}|{i}|{q}"] for q in (P2.QF if v=="base" else [.4,.7])] for i in range(8)]) for v in ("base","n6","n2.5","out1.5","out0.7","A","B")}; P3.LAW=LAW=["m = 3","m = 4"]
def fits(z,m,foot,seen=False,**kw): b=P3.B["red",z,m]; r=b["r"]; S=P2.seen(z,m,foot,r) if seen else P2.model("red",z,m,foot,r,**kw)[:,0]; return np.array([TP.fit(b,s)[0] for s in S])
P3.fits=fits; J=json.load(open(P3.FJ)); FF=[(J[k]["F"],J[k]["lo"],J[k]["hi"]) for k in ("10.0-10.5","10.5-11.0","11.0-11.5")]; old=json.load(open(os.path.join(D3,"hfl3_predict.json"))); res={}
for name,ff in (("measured outer light",FF),("outer light as flat as the body (HFL2's assumption), for comparison only",[(1.,.7,1.5)]*3)):
    for foot in ("canonical","alt"):
        o,R=P3.run(foot,ff); print(f"=== {name}, {foot}")
        for lab,_ in P3.COL:
            v=o[lab,"m = 3"]; print(f"{lab:15s} measured {v['obs']:.3f} +- {v['err']:.3f}"+(" | present field %.3f, S-gauss %.3f, sharp balls %.3f"%tuple(old[f"{foot}|{lab}|{n}"]["f"] for n in ("FLAT-A","S-gauss","P")) if ff is FF else ""))
            for n in LAW: v=o[lab,n]; print(f"      {n} {v['f']:.3f} [{v['lo']:.3f}, {v['hi']:.3f}] measured minus law {(v['obs']-v['f'])/v['err']:+.1f} errors, at the nearer edge {(v['obs']-(v['hi'] if v['obs']>v['f'] else v['lo']))/v['err']:+.1f}: {v['word']}"+("   <- headline" if lab=="all red" and n=="m = 3" and ff is FF else ""))
        if ff is FF:
            res.update({f"{foot}|{lab}|{n}":v for (lab,n),v in o.items()}); print("   input ranges m = 3, middle redshift bin, light / middle / heavy: "+"; ".join(k+" "+" ".join(f"x{R[1,m][3][k][0][0]:.2f}/{R[1,m][3][k][1][0]:.2f}" for m in range(3)) for k in ("outer","change","light","size","mass","bin","shape")))
json.dump(res,open(OUT,"w"),indent=0)
