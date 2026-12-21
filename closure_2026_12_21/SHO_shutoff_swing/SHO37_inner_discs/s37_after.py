"""SHO37, written AFTER the baseline was seen (DEPARTURES.md): where in the disc A comes from, what the e_V/V cut does, link to SHO23's number. Changes no planned number."""
import s37_core as S, s37_pub as P, numpy as np, json
raw=S.load(); meta={x["name"]:x for x in raw}; L=json.load(open("s37_real.json")); b=L["own estimator, baseline"]; FR=[b["f"],b["r"]]; k=json.load(open("mock_sealed.json"))["kind"]; Z=np.load("mock_speeds.npz")
print("1. mean ln V residual from the round relation, nuisances fitted at A = 0, equal weight per galaxy and bin; pattern = half the field term"); rng=np.random.default_rng(1)
def prof(rw,ed=(0,.5,1,1.5,2,3,4,6,20)):
    G=S.build(rw); S.noise(G,FR); la=np.array([np.log(b["free"]["a0"])]); out=[]
    for g in G:
        W,ld=g.white(*FR); g.m2([0.],la,W,ld); r=np.log(np.maximum(g.V,1)) -g.pred(g.t,np.array([0.]),la)[0]; p=g.pred(g.t,np.array([1.]),la)[0]-g.pred(g.t,np.array([0.]),la)[0]; x=g.R/(meta[g.name]["Rd"]*g.R[0]/meta[g.name]["R"][g.k][0]); j=np.digitize(x,ed)-1
        out.append([(r[j==i].mean(),p[j==i].mean()) if (j==i).any() else (np.nan,np.nan) for i in range(len(ed)-1)])
    return np.array(out),ed
q,ed=prof(raw); f1,_=prof([dict(x,V=Z[x["name"]][k.index(1)].astype(float)) for x in raw]); f0,_=prof([dict(x,V=Z[x["name"]][k.index(0)].astype(float)) for x in raw]); O={}
for i in range(len(ed)-1):
    v=q[:,i,0]; n=np.isfinite(v).sum(); m=lambda u:np.nanmean(u[:,i,0]); print(f"   {ed[i]:>4} to {ed[i+1]:>3} lengths: {n:3d} galaxies  data {np.nanmean(v):+.4f} +- {np.nanstd(v)/n**.5:.4f} (median {np.nanmedian(v):+.4f})  pattern {np.nanmean(q[:,i,1]):+.4f}   one field mock {m(f1):+.4f}, one round mock {m(f0):+.4f}"); O[str(ed[i])]=[float(np.nanmean(v)),float(np.nanstd(v)/n**.5),float(np.nanmean(q[:,i,1])),m(f1),m(f0)]
print("2. towards SHO23: r = 0, e_V/V <= 0.10, floor fitted"); G=S.build(raw,emax=.1)
for f in (.05,.06,.08): fr=S.noise(G,[f,0.]); T=S.table(G,fr).sum(0); a=S.best(T); print(f"   floor {f:.2f}: A {a[0]:+.2f}, -2 ln L field minus round {a[2]:+.0f} (SHO23: +506), total {T.min():.0f}")
print("3. e_V/V cut on mocks (planned set, six of each kind): shift of A by the cut")
for z in (0,1):
    d=[]
    for j in [i for i,q_ in enumerate(k) if q_==z][:6]:
        m=[dict(x,V=Z[x["name"]][j].astype(float)) for x in raw]; a=[]
        for e in (None,.1): G=S.build(m,emax=e); fr=S.noise(G,[.06,.7]); a.append(S.best(S.table(G,fr).sum(0))[0])
        d.append(a[1]-a[0])
    print(f"   {'field' if z else 'round'}: {np.mean(d):+.3f} +- {np.std(d,ddof=1)/6**.5:.3f}"); O[f"cut{z}"]=float(np.mean(d))
print("4. direct-solution mocks of SHO23 (all of the field kind)"); Y=np.load(S.K.F.HERE+"/sho23_mock_speeds.npz"); d=[]
for j in range(0,36,3): m=[dict(x,V=Y[x["name"]][j].astype(float)) for x in raw]; G=S.build(m); fr=S.noise(G,[.06,.7]); d.append(S.best(S.table(G,fr).sum(0))[0])
print(f"   mean A {np.mean(d):+.3f}, scatter {np.std(d,ddof=1):.3f}, 12 mocks {'PASS' if abs(np.mean(d)-1)<.15 else 'FAIL'}"); O["direct"]=[float(np.mean(d)),float(np.std(d,ddof=1))]
print("5. external field in the field term itself: mu sees sqrt(|grad Phi|^2 + g_ext^2), g_ext = 0.078 a0; change of T in dex, five galaxies"); import s37_solver as C,os; a=9e-11/S.ACC; e=.078; al=[]
for x in raw[::30][:5]:
    z=np.load(os.path.join(S.K.F.TD,x["name"]+".npz")); cy=C.Cyl(min(.02*x["Rd"]+.02,x["R"][0]/3),min(.3,.196*x["Rd"]**.633),200*x["R"][-1]); M=C.dens(x,z,cy); Mt=2*M.sum()
    mu=lambda u:u/(1+u); mE=lambda u:mu(np.sqrt(u*u+e*e)); gN=cy.solve(M,0,Mt,None)(x["R"]); g0,g1=cy.solve(M,a,Mt,mu)(x["R"]),cy.solve(M,a,Mt,mE)(x["R"]); ok=(gN>0)&(g0>0)&(g1>0)&x["keep"]
    y=np.geomspace(1e-9,1e4,40001); h=lambda gn:np.interp(gn,y*mE(y),y)*a; d=np.log10(g1[ok]/g0[ok])-(np.log10(h(gN[ok]/a))-np.log10(a*(.5*gN[ok]/a+np.sqrt((.5*gN[ok]/a)**2+gN[ok]/a)))); T=z["T"][2,2][ok]; al.append(d); print(f"   {x['name']:12s} largest |T| {abs(T).max():.3f}; change of T: median {np.median(d):+.4f}, largest {abs(d).max():.4f}")
print("6. profile and A after undoing smearing with half the proxy beam and with the full one"); import s37_smear
G=S.build(raw); S.noise(G,FR); st=json.load(open("s37_real.json"))
for fac in (.25,.5,1.):
    m=s37_smear.smeared(raw,G,FR,b["free"]["a0"],fac); dv=np.concatenate([np.log(y["V"]/x["V"])[(x["R"]<x["Rd"])&x["keep"]] for x,y in zip(raw,m)]); w,_=prof(m); r,_,_=S.run(m,fr=FR,n=200); ri,_,_=S.run(m,fr=FR,n=200,keep=lambda x:x["R"]<2*x["Rd"])
    print(f"   {fac:4.2f} beam: speeds inside one length raised by median {100*np.median(dv):.1f} %; mean residual by bin "+" ".join(f"{u:+.3f}" for u in np.nanmean(w[:,:,0],0))+f"; A {r['free']['A']:+.2f} +- {r['free']['s']:.2f}, R < 2 lengths {ri['free']['A']:+.2f} +- {ri['free']['s']:.2f}",flush=True); O[f"smear{fac}"]=[r["free"]["A"],ri["free"]["A"],ri["free"]["s"]]
json.dump(O,open("s37_after.json","w"),indent=1)
