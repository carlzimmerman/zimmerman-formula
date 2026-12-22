"""SHO38, WRITTEN AFTER THE REAL FIT WAS SEEN (DEPARTURES.md): where the outer misfit comes from. Changes no registered number or word. s38_after.py PART"""
import sys,json,numpy as np, s38_core as C, s38_after_est2 as E, s38_beams as BT
part=sys.argv[1]; wlt=.1; P=BT.per_point(); rw=E.raw(); G=.03; IN=lambda x:x["R"]<2*x["Rd"]; OUT=lambda x:x["R"]>=2*x["Rd"]; CL=lambda s,z=None:(lambda x:np.isin(P[x["n"]]["cls"],list(s))&(z(x) if z else True)); res={}
SRC={}
for l in list(open(BT.T))[1:]: w=l.rstrip("\n").split("\t"); SRC.setdefault(w[0],[]).append(w[9])
def f(nm,cut,nb=200,**kw): q=E.sample(rw,P,"main",cut,gam=G,**kw); r,e,b=E.fit(q,nb=nb); res[nm]=dict(A=r[0],e=e[0],can=r[1],alt=r[2],n=len(q),pts=int(sum(len(g.V) for g in q)),a0=float(np.exp(b[0])))
def tot(cut,eN,la=None):
    q=E.sample(rw,P,"main",cut,gam=G,eN=eN); S=E.S; fr=S.noise(q,list(C.LANE)); S.AG=np.arange(-3,3.01,1.); S.LAG=np.linspace(np.log(.5e-10),np.log(2.2e-10),8); T=S.table(q,fr).sum(0); return C.RectBivariateSpline(S.AG,S.LAG,T,kx=3,ky=3)
if part[0]=="e":
    z={"0":("whole",CL("SCU")),"1":("inside",CL("SCU",IN)),"2":("beyond",CL("SCU",OUT))}[part[1]]; a=np.linspace(-3,3,361); l=np.linspace(np.log(.5e-10),np.log(2.2e-10),121)
    for eN in (0.,.003,.0061,.0125,.025,.05):
        B=tot(z[1],eN); Z=B(a,l); i,j=np.unravel_index(Z.argmin(),Z.shape); r={"free":(float(a[i]),float(Z.min()),float(np.exp(l[j]))*1e10)}
        for n,la in (("canonical",C.L0),("alt",C.LALT)): y=B(a,la)[:,0]; r[n]=(float(a[y.argmin()]),float(y.min()),float(B(0.,la)[0,0]),float(B(1.,la)[0,0]))
        r["round"]=float(B(0.,l).min()); r["field"]=float(B(1.,l).min()); res[f"{z[0]} eN {eN}"]=r
elif part=="src":
    has=lambda *s:{n for n,v in SRC.items() if any(q in w for w in v for q in s)}; g={"Swaters 2009":has("Sw09"),"Ursa Major (VS01)":has("VS01"),"Noordermeer 2007":has("No07")}; g["all others"]=set(SRC)-set.union(*g.values())
    for n,s in g.items(): f(n+", beyond",CL("SCU",OUT),names=s); f(n+", inside",CL("SCU",IN),names=s)
    for c in "SCUX": f(f"class {c}, beyond",CL(c,OUT))
elif part=="rad":
    for a,b in ((0,1),(1,2),(2,3),(3,4),(4,20),(2,4),(3,20)): f(f"{a} to {b} lengths",CL("SCU",lambda x,a=a,b=b:(x["R"]>=a*x["Rd"])&(x["R"]<b*x["Rd"])))
    D={x["name"]:x for x in rw}
    for n,h in (("gas-rich",lambda x:x["fgas"]>.5),("star-dominated",lambda x:x["fgas"]<=.5),("inclination above 75",lambda x:x["inc"]>75),("inclination 40 to 75",lambda x:40<=x["inc"]<=75)): f(n+", beyond",CL("SCU",OUT),names={k for k,v in D.items() if h(v)})
    for n,kw in (("gas x1.3",dict(gas=1.3)),("gas x0.8",dict(gas=.8)),("gas beyond the data, length x2",dict(field="t1"))): f(n+", beyond",CL("SCU",OUT),nb=20,**kw)
elif part=="gal":
    q=E.sample(rw,P,"main",CL("SCU",OUT),gam=G); S=E.S; fr=S.noise(q,list(C.LANE)); S.AG=np.arange(-3,3.01,1.); S.LAG=np.linspace(np.log(.5e-10),np.log(2.2e-10),8); T=S.table(q,fr); S._fa=np.linspace(-3,3,361); S._fl=np.linspace(S.LAG[0],S.LAG[-1],221); b=S.best(T.sum(0)); d=np.array([float(np.diff(C.RectBivariateSpline(S.AG,S.LAG,t,kx=3,ky=3)([b[0],0.],b[1])[:,0])[0]) for t in T]); o=np.argsort(-d)
    res["gain of A = best over A = 0"]=dict(total=float(d.sum()),better=int((d>0).sum()),n=len(d),top=[(q[i].name,round(float(d[i]),1)) for i in o[:10]],bottom=[(q[i].name,round(float(d[i]),1)) for i in o[-5:]])
    for m in (5,10,20): w=np.ones(len(d),bool); w[o[:m]]=False; res[f"without the {m} galaxies that pull most"]=S.best(T[w].sum(0))[0]
elif part=="ml":
    for wl in (.05,.1,.2,.3):
        for n,c in (("whole",None),("inside",IN),("beyond",OUT)): f(f"{n}, mass-to-light prior {wl} dex",CL("SCU",c),nb=100 if wl!=.1 else 20,wl=wl)
elif part[:4]=="prof":
    ed=[0,.5,1,1.5,2,3,4,6,30]
    def prof(r_,cut,a0,gam):
        q=E.sample(r_,P,"main",cut,gam=gam); fr=E.S.noise(q,list(C.LANE)); la=np.array([np.log(a0)]); O=[]
        for g in q:
            x=C.NAME[g.name]; W,ld=g.white(*fr); g.m2([0.],la,W,ld); d=np.log(g.V)-g.pred(g.t,np.array([0.]),la)[0]; h=g.R[g.sel]/x["Rd"]*(x["R"][g.k][0]/g.R[0]); i=np.digitize(h,ed)-1; O.append([d[i==b].mean() if (i==b).any() else np.nan for b in range(len(ed)-1)])
        O=np.array(O); n=np.isfinite(O).sum(0); return dict(n=n.tolist(),mean=np.nanmean(O,0).tolist(),err=(np.nanstd(O,0)/np.sqrt(n)).tolist())
    if part=="prof": res=dict(bins=ed,**{n:prof(rw,c,1.17e-10,G) for n,c in (("all used classes",CL("SCU")),("sharp only",CL("S")),("corrected only",CL("C")))})
    else:
        m=int(part[4]); s_=json.load(open("sealed_beams.json")); Z=np.load("mock_speeds_beams.npz")
        for j in range(m,24,4): r_=[dict(x,V=Z[x["name"]][j].astype(float)) for x in rw]; res[str(j)]=dict(kind=s_["kind"][j],all=prof(r_,CL("SCU"),s_["a0"][j],0.)["mean"],sharp=prof(r_,CL("S"),s_["a0"][j],0.)["mean"])
elif part=="two":
    for n,s in (("without UGC 731 and F583-1",{"UGC00731","F583-1"}),):
        for z,c in (("whole",None),("inside",IN),("beyond",OUT)): f(f"{n}, {z}",CL("SCU",c),names=set(SRC)-s)
    D={x["name"]:x for x in rw}; hi=sorted(D,key=lambda k:D[k]["L"]); half=set(hi[:len(hi)//2])
    for n,s in (("fainter half",half),("brighter half",set(hi)-half)):
        for z,c in (("inside",IN),("beyond",OUT)): f(f"{n}, {z}",CL("SCU",c),names=s)
json.dump(res,open(f"parts/after_{part}.json","w"),indent=1)
