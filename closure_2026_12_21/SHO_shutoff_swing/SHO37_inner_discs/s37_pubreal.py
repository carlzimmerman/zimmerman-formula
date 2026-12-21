"""SHO37: the published-type estimator on real data, its splits, single changes, and the external-field fit of equation 6. Writes s37_pub.json."""
import s37_core as S, s37_pub as P, numpy as np, json
raw=S.load(); q=json.load(open("turn_proxy.json"))["q"]; O={}; med=np.median([x["SBd"] for x in raw])
def go(l,n=12,**kw):
    p=P.Pub(raw,**dict(dict(q=q),**kw)); a={k:float(v) for k,v in P.amp(p,n=n).items()}; O[l]=a
    print(f"{l:44s} {a['N']:3.0f} {a['n']:5.0f}  inner {a['inn']:+.4f} outer {a['out']:+.4f}  D {a['D']:+.4f} +- {a['sD']:.4f} | round {a['D0']:+.4f} field {a['D1']:+.4f} | A {a['A']:+.2f} +- {a['s']:.2f} ({(a['A']-.5)/a['s']:+.1f})",flush=True); return p
p=go("published settings"); z=O["published settings"]; print(f"   simulated medians: round inner {z['inn0']:+.4f} outer {z['out0']:+.4f}; field inner {z['inn1']:+.4f} outer {z['out1']:+.4f}")
bar=lambda x:x["bar"] is not None and x["bar"]>=.5
print("splits")
for l,kw in (("gas-rich",dict(sub=lambda x:x["fgas"]>.5)),("star-dominated",dict(sub=lambda x:x["fgas"]<=.5)),("high surface brightness",dict(sub=lambda x:x["SBd"]>med)),("low surface brightness",dict(sub=lambda x:x["SBd"]<=med)),("inner points removed (1 kpc or beam proxy)",dict(keep=lambda x:x["R"]>=max(1.,x["beam"]))),("external field off",dict(eN=0.)),("barred removed",dict(sub=lambda x:not bar(x)))): go(l,**kw)
print("one change at a time towards the own settings")
for l,kw in (("inner = R < 2.6 disc lengths",dict(inner=2.6)),("inner = R < 2 disc lengths",dict(inner=2.)),("e_V/V <= 0.10",dict(emax=.1)),("disc centres removed",dict(centre=False)),("a0 = 1.0e-10",dict(a0=1e-10)),("distances at H0 = 67.4",dict(H0=67.4)),("mass-to-light 0.4 and 0.56",dict(U=.4,B=.56)),("mass-to-light 0.6 and 0.84",dict(U=.6,B=.84)),("no galaxies without an outer part",dict(sub=lambda x:P.turn(x,q)<=x["R"][-1])),("gas x1.07",dict(gas=1.07)),("simulated points keep the real labels",dict(labels="real"))): go(l,**kw)
print("within galaxies: each inner residual minus the median outer residual of the same galaxy")
def within(res):
    e=(np.zeros(0),np.zeros(0,bool)); return [(a[f]-np.median(a[~f]),np.ones(f.sum(),bool)) if f.sum()>1 and (~f).sum()>1 else e for a,f,_,_ in res]
def med1(res,w): return np.median(np.concatenate([res[i][0] for i in w]))
def amp_within(p,l,n=12,nb=400):
    d=within(p.resid()); s0,s1=[[within(y) for y in P.simulate(p,A,n,sd)] for A,sd in ((0.,11),(1.,12))]; rng=np.random.default_rng(5); N=len(d)
    def one(w): a=med1(d,w); y=np.mean([med1(k,w) for k in s0]); u=np.mean([med1(k,w) for k in s1]); return a,y,u,(a-y)/(u-y)
    v=one(range(N)); B=np.array([one(rng.integers(0,N,N)) for _ in range(nb)]); s=float(S.hw(B[:,3])); O[l]=dict(D=float(v[0]),D0=float(v[1]),D1=float(v[2]),A=float(v[3]),s=s)
    print(f"{l:44s} {sum(len(x[0])>0 for x in d):3d} galaxies  D {v[0]:+.4f} | round {v[1]:+.4f} field {v[2]:+.4f} | A {v[3]:+.2f} +- {s:.2f} ({(v[3]-.5)/s:+.1f})",flush=True)
for l,kw in (("within galaxies, published settings",{}),("within, simulated points keep the real labels",dict(labels="real")),("within, inner = R < 2 disc lengths",dict(inner=2.)),("within, disc centres removed",dict(centre=False)),("within, centres removed, a0 = 1.0e-10",dict(centre=False,a0=1e-10))): amp_within(P.Pub(raw,**dict(dict(q=q),**kw)),l)
print("equation 6 fitted to the stacked points: e = sqrt(external field / a0), a0")
def stack(p,res):
    u,v,f,su,sv=[],[],[],[],[]
    for x,(o,fl,a,b) in zip(p.raw,res):
        k=p.gas*x["g"]+p.U*x["d"]+p.B*x["b"]>0; st=(p.U*x["d"]+p.B*x["b"])[k]; bb=st+x["g"][k]; u.append(a); v.append(b); f.append(fl); su.append(np.hypot(.1*st/bb,.04*x["g"][k]/bb)); i=np.radians(x["inc"]); sv.append(np.sqrt((2*x["e"][k]/x["V"][k])**2+(x["eD"]/x["D"])**2+(2*np.radians(x["einc"])/np.tan(i))**2)/S.LN10)
    return [np.concatenate(y) for y in (u,v,f,su,sv)]
EE=np.linspace(.0,.30,31); AA=np.geomspace(.7e-10,1.7e-10,19)
def fit6(u,v,su,sv):
    b=(1e99,); lc=np.linspace(-15,-7,1601)
    for a in AA:
        for e in EE:
            g=10**lc; y=lc+np.log10(S.c.nu(g/a,"simple")*S.efe(g,a,e*e)); m=np.gradient(y,lc); o=v-np.interp(u,lc,y); s=np.interp(u,lc,m); w=((s*su)**2+sv**2)/(1+s*s); L=(o*o/(1+s*s)/w+np.log(w)).sum()
            if L<b[0]: b=(L,e,a)
    return b[1:]
for l,r in (("data",p.resid()),("simulated, round",P.simulate(p,0.,1,21)[0]),("simulated, field",P.simulate(p,1.,1,22)[0])):
    u,v,f,su,sv=stack(p,r); a,b=fit6(u[f],v[f],su[f],sv[f]),fit6(u[~f],v[~f],su[~f],sv[~f]); O["eq6 "+l]=[float(y) for y in a+b]; print(f"{l:20s} inner e {a[0]:.2f} a0 {a[1]*1e10:.2f}   outer e {b[0]:.2f} a0 {b[1]*1e10:.2f}   (paper: inner 0.155, 1.11; outer 0.078, 1.20)",flush=True)
json.dump(O,open("s37_pub.json","w"),indent=1)
