"""SHO23, written AFTER the result (DEPARTURES.md, item 2): why does the disc field lower route B, and does the disc field fit better? Changes no number of the result."""
import json
import numpy as np, sho23_core as K
c=K.c; raw=K.load(); R=json.load(open("sho23_fit.json")); k=lambda x:float(c.kap(x,"canonical")); f=np.linspace(.02,.10,17); la=np.log(10)*np.linspace(-10.6,-9.5,56); rng=np.random.default_rng(5)
def run(gal,**kw):
    g=K.prepare(gal,**kw); P=K.Pack(g); x=K.fitB(P); L=P.m2(x[0],P.sig("f",x[1])); return P,x,L
P,x,L=run(raw); PR,xr,LR=run(raw,field="round"); d=L-LR; L,LR=L.copy(),LR.copy()
print(f"1. fit quality of route B, same points: -2 ln L disc minus round {d.sum():+.1f}; floor {100*xr[1]:.1f} % round, {100*x[1]:.1f} % disc")
o=np.argsort(d); print("   galaxies most in favour of the disc field: "+", ".join(f"{P.names[i]} {d[i]:+.1f}" for i in o[:6])); print("   most against: "+", ".join(f"{P.names[i]} {d[i]:+.1f}" for i in o[::-1][:6]))
b=np.array([d[rng.integers(0,len(d),len(d))].sum() for _ in range(4000)]); print(f"   galaxy resampling: {d.sum():+.0f} +- {b.std():.0f}; better in {int((d<0).sum())} of {len(d)} galaxies")
print(f"   mean pull of the nuisances (in prior widths), round then disc: disc mass-to-light {PR.t[:,0].mean():+.2f} {P.t[:,0].mean():+.2f}, bulge {PR.t[:,1].mean():+.2f} {P.t[:,1].mean():+.2f}, distance {PR.t[:,2].mean():+.2f} {P.t[:,2].mean():+.2f}, inclination {PR.t[:,3].mean():+.2f} {P.t[:,3].mean():+.2f}")
def grid(P): return np.array([[P.m2(a,P.sig("f",q)) for q in f] for a in la]).transpose(2,0,1)
G,GR=grid(P),grid(PR); s=[]
for _ in range(1000):
    w=np.bincount(rng.integers(0,P.N,P.N),minlength=P.N).astype(float); s.append(c.peak(np.tensordot(w,G,1),la)-c.peak(np.tensordot(w,GR,1),la))
A=np.array(json.load(open("sho23_mock_fits.json"))["analysis"]); M=np.array(json.load(open("sho23_mock_fits_MUTATE.json"))["m1 round relation"]); m=A-M; t=np.array(R["base"])-np.array(R["round_same_points"])
print(f"2. shift of ln a0, disc minus round.  route A: real {t[0]:+.3f}, mocks {m[:,0].mean():+.3f} (scatter {m[:,0].std(ddof=1):.3f});  route B: real {t[1]:+.3f} +- {np.std(s):.3f} (galaxy resampling), mocks {m[:,1].mean():+.3f} (scatter {m[:,1].std(ddof=1):.3f})")
print("3. route B by part of the disc (kappa canonical: round, disc)")
for l,F in (("all radii",lambda x:x["R"]>0),("inside 2 disc lengths",lambda x:x["R"]<2*x["Rd"]),("outside 2 disc lengths",lambda x:x["R"]>=2*x["Rd"]),("outside 3 disc lengths",lambda x:x["R"]>=3*x["Rd"])):
    g=[dict(x,keep=x["keep"]&F(x)) for x in raw]; a,b_=run(g,field="round"),run(g); print(f"   {l:24s} {k(a[1][0]):.3f}  {k(b_[1][0]):.3f}   {b_[0].N} galaxies, {len(b_[0].R)} points, -2 ln L {b_[2].sum()-a[2].sum():+.1f}")
print("4. route B with the mass-to-light prior ten times tighter (round, disc)"); v=[]
for fl in ("round","T"):
    P=K.Pack(K.prepare(raw,field=fl)); P.wl=.01*c.LN10; v.append(k(K.fitB(P)[0]))
print(f"   {v[0]:.3f}  {v[1]:.3f}")
Z=np.load("sho23_mock_speeds.npz"); v=[]; io=[]
F=lambda x:x["R"]<2*x["Rd"]
for j in range(0,36,3):
    m=[dict(x,V=Z[x["name"]][j].astype(float)) for x in raw]; q=[]
    for gal,fl in ((m,"T"),(m,"round"),([dict(x,keep=x["keep"]&F(x)) for x in m],"T"),([dict(x,keep=x["keep"]&~F(x)) for x in m],"T")):
        g=K.prepare(gal,field=fl)
        for y,x in zip(g,raw): y["ecut"]=x["e"]/x["V"]
        P=K.Pack(g); x=K.fitB(P); q.append((x[0],P.m2(x[0],P.sig("f",x[1])).sum()))
    v.append(q[0][1]-q[1][1]); io.append(q[2][0]-q[3][0])
print(f"5. the same comparison on 12 mocks made with the disc field: -2 ln L disc minus round {np.mean(v):+.0f} (scatter {np.std(v,ddof=1):.0f}); ln a0 inside minus outside 2 disc lengths, disc field: mocks {np.mean(io):+.3f} (scatter {np.std(io,ddof=1):.3f}), real {np.log(.711/.495):+.3f}")
