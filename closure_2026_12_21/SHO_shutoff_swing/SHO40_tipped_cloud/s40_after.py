"""SHO40, written AFTER the one run and deciding nothing: which galaxies make the two fits differ, and which carry the outcome. Refits nothing new: the same laws, tables, sample and freedom as the run.   s40_after.py [SET]"""
import sys,json,os,io,contextlib,numpy as np; SETS=sys.argv[1] if len(sys.argv)>1 else "B"; sys.argv=["x",SETS]
with contextlib.redirect_stdout(io.StringIO()): import s40_second as W
import s40_core as C; from s40_test import st
Q=W.Q; o=json.load(open(os.path.join(C.H,"parts",f"t_{SETS}_0.json"))); X=[(g["nm"],Q.like(g,"clean",W.LAW,{})) for g in W.G if Q.K.masks(g)["clean"].any()]; X=[x for x in X if x[1]]; N=[x[0] for x in X]; S={q:np.array([x[1][0][q] for x in X]) for q in W.LAW}
def per(a,b): pa,pb=S[a][:,:,Q.I0],S[b][:,:,Q.I0]; return dict(zip(N,pa[:,pa.sum(0).argmin()]-pb[:,pb.sum(0).argmin()]))
for a,b,a2,b2 in (("round","tipped","round","tipped"),("settle","tipped","settling","tipped"),("round","settle","round","settling")):
    s=per(a,b); f=dict(zip(o["names"],st(o,a2,b2)["e"])); both=[n for n in N if n in f]; x=np.array([f[n] for n in both]); y=np.array([s[n] for n in both]); d=y-x; i=np.argsort(d)
    k=np.argsort(np.abs(x)+np.abs(y))[::-1][:3]; keep=np.delete(np.arange(len(both)),k)
    print(f"set {SETS}, clean, a0 free, {b2} over {a2}: main fit {sum(f.values()):+.1f}, second fit {sum(s.values()):+.1f}; {len(both)} galaxies in both, correlation {np.corrcoef(x,y)[0,1]:.2f}, median {np.median(x):+.2f} / {np.median(y):+.2f}, up in {(x>0).sum()} / {(y>0).sum()}")
    print("   second fit lower by most:",", ".join(f"{both[j]} {x[j]:+.1f} / {y[j]:+.1f}" for j in i[:6])); print("   second fit higher by most:",", ".join(f"{both[j]} {x[j]:+.1f} / {y[j]:+.1f}" for j in i[::-1][:4]))
    print(f"   without the three largest of either sign ({', '.join(both[j] for j in k)}): main {x[keep].sum():+.1f}, second {y[keep].sum():+.1f}")
    if "NGC5585" in both: j=both.index("NGC5585"); print(f"   NGC5585 alone: {x[j]:+.1f} / {y[j]:+.1f}; without it: main {x.sum()-x[j]:+.1f}, second {y.sum()-y[j]:+.1f}")
x=C.F.NM["NGC5585"]
if SETS=="B": k=C.F.C.used(x); t=C.tab("tipped")(x)[2,2][k][:5]; print("NGC5585, pull of the tipped cloud over the round relation's, inner points (central mass-to-light and a0): "+", ".join(f"{r:.2f} kpc {100*np.exp(v):.0f} %" for r,v in zip(x["R"][k],t)))
