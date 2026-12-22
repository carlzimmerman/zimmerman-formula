"""apply the frozen selection; write sample_all.json with everything known per galaxy (before cuts on flag etc. where possible)"""
from blind_lib import *
gal=read_viz(GIV+"galaxies.tsv"); kin=read_viz(GIV+"kinem.tsv"); den=read_viz(GIV+"density.tsv")
print("rows",len(gal),len(kin),len(den))
K={};D={}
for r in kin: K.setdefault(r["AWES"],[]).append(r)
for r in den: D.setdefault(r["AWES"],[]).append(r)
print("unique names",len({g["AWES"] for g in gal}),"kin",len(K),"den",len(D))
rows=[]
with open(SGA) as f:
    for r in csv.DictReader(f): rows.append(r)
A={k:np.array([fl(r[k]) for r in rows]) for k in ("ra","dec","ba","d26","r_sma50","g_mag_sb26","r_mag_sb26","z_mag_sb26","z_leda","ebv","sma_sb26","sersic")}
nm=[r["galaxy"] for r in rows]; print("atlas",len(nm))
out=[]; bad=0
for g in gal:
    n=g["AWES"]; k=sorted(K.get(n,[]),key=lambda r: fl(r["rad-arcsec"])); d=sorted(D.get(n,[]),key=lambda r: fl(r["rad-arcsec"]))
    ra,de=fl(g["RAJ2000"]),fl(g["DEJ2000"]); dra=(A["ra"]-ra+180)%360-180
    sep=np.hypot(dra*np.cos(np.deg2rad(de)),A["dec"]-de)*3600
    lim=np.maximum(20.,A["d26"]*60/4); c=np.where(sep<lim)[0]; c=c[np.argsort(sep[c])]
    e=dict(name=n,alt1=g["AName1"],alt2=g["AName2"],ra=ra,dec=de,vsys=fl(g["Vsyskin"]),flag=int(fl(g["AccepFlag"])),nr=int(fl(g["Nrings"])),nk=len(k),inter=g["Inter"],edge=g["EdgeOn"],inc=fl(g["IncKin"]),D=fl(g["Dcf4-1"]),eD=fl(g["e_Dcf4-1"]),D2=fl(g["Dcf4-2"]),D3=fl(g["Dcf4-3"]),MHI=fl(g["MHI"]),eMHI=fl(g["e_MHI"]),DHI=fl(g["DHI"]),nres=fl(g["Nres"]),sn=fl(g["meanS/N"]),bmaj=fl(g["bmaj"]),bmin=fl(g["bmin"]),cc=g["contCorr"],
      kr=[fl(r["rad-arcsec"]) for r in k],kv=[fl(r["Vcirc"]) for r in k],ke=[fl(r["e_Vcirc"]) for r in k],kvr=[fl(r["Vrot"]) for r in k],kd=[fl(r["Vdisp"]) for r in k],ki=[fl(r["inc"]) for r in k],kk=[fl(r["rad-kpc"]) for r in k],
      dr=[fl(r["rad-arcsec"]) for r in d],ds=[fl(r["SigmaHI"]) for r in d],de=[fl(r["e_SigmaHI"]) for r in d])
    e["ncand"]=len(c); e["cands"]=[]
    for i in c: e["cands"].append(dict(sga=nm[i],sep=float(sep[i]),lim=float(lim[i]),dv=float(A["z_leda"][i]*299792.458-e["vsys"]) if A["z_leda"][i]>0 else None,**{q:float(A[q][i]) for q in ("ba","d26","r_sma50","g_mag_sb26","r_mag_sb26","z_mag_sb26","z_leda","ebv","sersic")}))
    out.append(e)
json.dump(out,open(WORK+"all_galaxies.json","w"))
# funnel
def cnt(t,f): 
    print("%-60s %d"%(t,len(f))); return f
f=cnt("all",out); f=cnt("flag 1/2",[e for e in f if e["flag"] in (1,2)]); f=cnt("not interacting",[e for e in f if e["inter"]=="0"])
f=cnt("tilt 40-80",[e for e in f if 40<=e["inc"]<=80]); print(" Nrings vs kinem rows differ",sum(e["nr"]!=e["nk"] for e in out))
f=cnt("rings>=3",[e for e in f if e["nr"]>=3]); f=cnt("distance",[e for e in f if e["D"]>0])
f=cnt("no 2nd distance >0.1 dex",[e for e in f if all(not(x>0) or abs(np.log10(x/e["D"]))<=0.1 for x in (e["D2"],e["D3"]))])
f1=cnt("position match",[e for e in f if e["ncand"]>0]); print(" >1 cand",sum(e["ncand"]>1 for e in f1), " no redshift nearest",sum(e["cands"][0]["dv"] is None for e in f1))
f2=cnt("redshift",[e for e in f1 if any(q["dv"] is not None and abs(q["dv"])<=600 for q in e["cands"])])
f3=cnt("g and r light",[e for e in f2 if any(q["dv"] is not None and abs(q["dv"])<=600 and q["g_mag_sb26"]>0 and q["r_mag_sb26"]>0 for q in e["cands"])])
print("z light too",sum(any(q["z_mag_sb26"]>0 for q in e["cands"]) for e in f3))
print("dv sd",np.std([e["cands"][0]["dv"] for e in f3 if e["cands"][0]["dv"] is not None]))
print("dist sep",np.percentile([e["cands"][0]["sep"] for e in f3],[5,50,90,100]))
print("flags",[sum(e["flag"]==q for e in f3) for q in (1,2)],"edge",sum(e["edge"]=="1" for e in f3),"rings",np.unique([e["nr"] for e in f3],return_counts=True))
print("multi",[ (e["name"],[(q["sga"],round(q["sep"]),q["dv"] and round(q["dv"])) for q in e["cands"]]) for e in f3 if e["ncand"]>1])
print("nan sigma/vcirc",sum(np.isnan(e["kv"]).any() for e in f3),sum(np.isnan(e["ds"]).any() for e in f3), "no density", sum(len(e["ds"])==0 for e in f3))
