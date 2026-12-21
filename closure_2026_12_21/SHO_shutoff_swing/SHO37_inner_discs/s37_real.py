"""SHO37: A for real data, own estimator. Whole sample, the splits of A10, types, variants, systematics (PLAN 2, 3, 6). Writes s37_real.json and per_galaxy.csv."""
import s37_core as S, s37_smear, numpy as np, json, os
K,c,LN10,ACC=S.K,S.c,S.LN10,S.ACC; raw=S.load(); O={}; NB=2000
def go(l,rw=raw,grp="",n=400,**kw): r,G,T=S.run(rw,n=n,**kw); O[l]=dict(r,grp=grp); print(S.line(l,r),flush=True); return r,G,T
print(f"{'':44s} gal.  pts  a0 free                 a0 canonical            a0 alt   [A +- err (distance from 1/2 in sigma)]")
b,G,T=go("own estimator, baseline",n=NB,grp="word"); FR=[b["f"],b["r"]]; print(f"   noise floor f {b['f']:.3f}, correlation r {b['r']:.2f}")
A0=b["free"]["a0"]; med=np.median([x["SBd"] for x in raw]); isbar=lambda x:x["bar"] is not None and x["bar"]>=.5
gc=lambda x:x["R"]>=max(1.,x["beam"]); g30=lambda x:x["R"]>=max(1.,30/206265*x["D"]*1e3)
for l,kw in (("gas-rich (gas share > 0.5)",dict(sub=lambda x:x["fgas"]>.5)),("star-dominated",dict(sub=lambda x:x["fgas"]<=.5)),(f"high surface brightness (> {med:.0f} L/pc2)",dict(sub=lambda x:x["SBd"]>med)),("low surface brightness",dict(sub=lambda x:x["SBd"]<=med)),
    ("inner points removed (1 kpc or beam proxy)",dict(keep=gc)),("mass-to-light prior 0.05 dex",dict(wl=.05)),("mass-to-light prior 0.20 dex",dict(wl=.2)),("external field on",dict(eN=.0061)),("barred galaxies removed",dict(sub=lambda x:not isbar(x)))): go(l,grp="word",**kw)
bs=S.bars(); print("   S4G entry for",sum(S.norm(x["name"]) in bs for x in raw),"galaxies, barred",sum(isbar(x) for x in raw))
for l,kw in (("types S0 to Sbc (0 to 4)",dict(sub=lambda x:x["Ty"]<=4)),("types Sc to Sd (5 to 7)",dict(sub=lambda x:5<=x["Ty"]<=7)),("types Sdm to BCD (8 to 11)",dict(sub=lambda x:x["Ty"]>=8)),("barred only",dict(sub=isbar)),
    ("inner points removed (1 kpc or 30 arcsec)",dict(keep=g30)),("only R < 2 disc lengths",dict(keep=lambda x:x["R"]<2*x["Rd"])),("only R >= 2 disc lengths",dict(keep=lambda x:x["R"]>=2*x["Rd"])),("only R >= 1 disc length",dict(keep=lambda x:x["R"]>=x["Rd"])),("e_V/V <= 0.10 (observed speed)",dict(emax=.1)),("quality 1",dict(sub=lambda x:x["Q"]==1)),("no bulge",dict(sub=lambda x:x["b"].max()==0)),
    ("ladder distances",dict(sub=lambda x:x["fD"] in (2,3,5))),("inclination 40 to 80 deg",dict(sub=lambda x:40<=x["inc"]<=80))): go(l,grp="beside",**kw)
print("one change towards the published settings")
a=S.best(T.sum(0),np.log(1.2e-10)); O["baseline"]=dict(A12=float(a[0]),grp="none"); print(f"      baseline with a0 = 1.2e-10: A {a[0]:+.2f}")
for l,kw in (("nuisances off",dict(nuis=False)),("noise independent, r = 0",dict(fr=[b["f"],0.])),("quoted errors only, f = 0",dict(fr=[.005,0.])),("distances at H0 = 73",dict(H0=73.)),("all: nuisances off, H0 73, r = 0, field on",dict(nuis=False,H0=73.,fr=[b["f"],0.],eN=.0061))):
    r,g,t=go(l,grp="flip",**kw); a=S.best(t.sum(0),np.log(1.2e-10)); O[l]["A12"]=float(a[0]); print(f"      with a0 = 1.2e-10: A {a[0]:+.2f}")
print("systematics"); sy={}
def sysm(l,rw=raw,**kw): r=go(l,rw,n=60,grp="sys",**kw)[0]; sy[l]=r["free"]["A"]-b["free"]["A"]
smeared=lambda fac:s37_smear.smeared(raw,G,FR,A0,fac)
sysm("beam smearing undone, half the proxy beam",smeared(.5)); sysm("beam smearing undone, proxy beam",smeared(1.)); sysm("pressure support 8 km/s added",sigma=8.)
rng=np.random.default_rng(3); v=[]
for _ in range(20):
    m=[dict(x,V=x["V"]*(1+.07*np.cos(rng.uniform(0,2*np.pi))*np.clip(3-x["R"]/x["Rd"],0,1))) for x in raw]; g=S.build(m); S.noise(g,FR); v.append(S.best(S.table(g,FR).sum(0))[0]-b["free"]["A"])
sy["streaming 7 % (mean of 20)"]=float(np.mean(v)); sy["streaming 7 % (scatter of 20)"]=float(np.std(v,ddof=1)); print(f"streaming 7 % inside two lengths: shift {np.mean(v):+.3f}, scatter {np.std(v,ddof=1):.3f}",flush=True)
for l,f in (("star thickness x2","zs2"),("star thickness x0.5","zs05"),("gas thickness x2","zg2"),("gas thickness x0.5","zg05"),("gas rings unsmoothed","raw"),("gas beyond the data, length x2","t1"),("gas beyond the data, length x0.5","t025"),("quasi-linear equation","Tq")): sysm(l,field=f)
for l,z in (("mass-to-light higher inside",-1),("mass-to-light lower inside",1)): sysm(l,[dict(x,grad=z*np.clip(.1*(x["R"]/x["Rd"]-1),-.1,.1)) for x in raw])
sysm("likelihood in ln V",logv=True); sysm("molecular gas 7 % of the stars",stars=1.07); sysm("gas x1.07",gas=1.07); sysm("law shape (usual relation)",law="usual")
O["sys_shift"]=sy; print("shift of A (a0 free):")
for k,v in sorted(sy.items(),key=lambda q:-abs(q[1])): print(f"   {k:44s} {v:+.3f}")
# per galaxy at the common a0
rows=[]; meta={x["name"]:x for x in raw}
for g,t in zip(G,T):
    y=S.RectBivariateSpline(S.AG,S.LAG,t)(S._fa,np.log(A0))[:,0]; j=int(np.argmin(y)); cu=np.gradient(np.gradient(y,S._fa),S._fa)[int(np.clip(j,2,358))]; x=meta[g.name]
    rows.append((g.name,x["Ty"],round(x["fgas"],2),x["SBd"],len(g.R),round(float(S._fa[j]),2),round(float(np.sqrt(2/cu)),2) if cu>0 else 99,round(float(y[200]-y[160]),2)))
open("per_galaxy.csv","w").write("name,type,gas_share,SBdisk,points,A,err,m2lnL_field_minus_round\n"+"\n".join(",".join(map(str,r)) for r in rows)+"\n"); d=np.array([r[-1] for r in rows]); o=np.argsort(d)
print("field better in",int((d<0).sum()),"of",len(d),"galaxies; most for the field:",[(rows[k][0],rows[k][-1]) for k in o[:6]],"most against:",[(rows[k][0],rows[k][-1]) for k in o[::-1][:8]])
for q in (0,5,10):
    w=np.ones(len(d),bool); w[o[::-1][:q]]=False; w2=np.ones(len(d),bool); w2[o[:q]]=False; O[f"drop{q}"]=dict(A=float(S.best(T[w].sum(0))[0]),A_other=float(S.best(T[w2].sum(0))[0]),grp="none"); print(f"without the {q} galaxies most against the field: A {O[f'drop{q}']['A']:+.2f}; without the {q} most for it: {O[f'drop{q}']['A_other']:+.2f}")
json.dump(O,open("s37_real.json","w"),indent=1)
