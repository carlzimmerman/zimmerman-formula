#!/usr/bin/env python3
"""NWT31R clusters (X-COP) and groups (Lovisari), own reading of the files, written blind. The gas-scaled halo is the log-log line of M500 on Mgas500 through the 20 groups (as CANDIDATES.md says)."""
from rlib import *
from astropy.io import fits
X_=[]
for n in sorted(os.listdir(os.path.join(DATA,"xcop"))):
    b=os.path.join(DATA,"xcop",n,n)
    if not os.path.exists(b+"_mstar.fits"): continue
    with fits.open(b+"_hydro_mass.fits") as h: hr=np.array(h[1].data["RADIUS"],float); hM=np.array(h[1].data["M_FORW"],float); R5=float(h[1].header["R500"])
    with fits.open(b+"_fgas_profile.fits") as h: gr=np.array(h[1].data["RADIUS"],float)*float(h[1].header["R500"]); gM=np.array(h[1].data["MGAS"],float)
    with fits.open(b+"_mstar.fits") as h: sr=np.array(h[2].data["RADIUS"],float); sM=np.array(h[2].data["MSTAR"],float)
    X_.append((n,R5,hr,hM,gr,gM,sr,sM))
ZX=json.load(open(os.path.join(DATA,"xcop","xcop_r500_ettori2019.json")))
def ip(x,a,b): return np.exp(np.interp(np.log(x),np.log(a),np.log(b),left=np.nan,right=np.nan))
rows=[q.rstrip("\n").split("\t") for q in open(os.path.join(DATA,"lovisari2015_groups.tsv")) if not q.startswith("#")]; LOV=[dict(zip(rows[0],r)) for r in rows[1:]]; g=lambda d,k:float(d[k])
FIT=np.polyfit([math.log10(g(d,"Mgas500_1e12")*1e12) for d in LOV],[math.log10(g(d,"M500_1e13")*1e13) for d in LOV],1)
def M200H(Mg5,z,cf=1.):
    M5=10**np.polyval(FIT,math.log10(Mg5)); R5=(3*M5/(2000*math.pi*rhoc(z)))**(1/3); M=1.4*M5
    for _ in range(100): c=cf*duffy(M,z); R2=(3*M/(800*math.pi*rhoc(z)))**(1/3); M=M5*mu(c)/mu(R5*c/R2)
    return M
def xcop(arm,f,fr=(.1,.2,.3,.5,.7),s=1.,cf=.8,con="C20",ccon=False,by=False):
    o={}
    for n,R5,hr,hM,gr,gM,sr,sM in X_:
        z=ZX[n]["z"]; M=M200H(float(ip(R5,gr,gM)),z,cf if ccon else 1.)
        for x in fr:
            r=x*R5; Mo=float(ip(r,hr,hM)); Mb=float(ip(r,gr,gM)+ip(r,sr,sM))
            if not np.isfinite(Mo+Mb): continue
            m=float(combine(arm,law(Mb,r,f),Mb,float(cold(None,np.array(r),z,s,cf,con,Mbr=Mb,M=M)))); o.setdefault(x,[]).append(math.log10(Mo/m))
    a=np.concatenate(list(o.values())); return (float(a.mean()),{k:(round(float(np.mean(v)),3),len(v)) for k,v in o.items()}) if by else float(a.mean())
def groups(arm,f,st=.75,s=1.,cf=.8,con="C20",ccon=False):
    e=[]
    for d in LOV:
        z=g(d,"z"); r=g(d,"R2500_kpc"); M5=g(d,"M500_1e13")*1e13; ms=1.7e12*(M5/1e14)**.6; Mb=g(d,"Mgas2500_1e12")*1e12+st*ms; M=M200H(g(d,"Mgas500_1e12")*1e12,z,cf if ccon else 1.)
        e.append(math.log10(g(d,"M2500_1e13")*1e13/float(combine(arm,law(Mb,r,f),Mb,float(cold(None,np.array(r),z,s,cf,con,Mbr=Mb,M=M))))))
    e=np.array(e); b=np.random.default_rng(1).integers(0,len(e),(4000,len(e))); return float(np.median(e)),float(np.hypot(np.std(np.median(e[b],1)),.05))
if __name__=="__main__":
    OUT=[]; R={}
    def P(s=""): print(s,flush=True); OUT.append(str(s))
    P("NWT31R blind numbers, clusters and groups: mean of log10(observed / model). X-COP line 0.05; groups follow if |median| <= 0.10 or <= 2 errors.")
    for arm in ("max","bc","law"):
        for f in FEET:
            for con in ("C20",None):
                if arm=="law" and con is None: continue
                a,b=xcop(arm,f,con=con,by=True); c=xcop(arm,f,con=con,ccon=True); k=groups(arm,f,con=con); k1=groups(arm,f,con=con,st=1.)
                R[f"{arm}|{f}|{con}"]=dict(xcop=a,by=b,xcop_conv08=c,groups=k,groups_s1=k1); P(f"{arm:4s} {f:9s} contraction {con}: X-COP {a:+.3f} (M200 from M500 with the same 0.8: {c:+.3f}); by radius {b}; groups R2500 {k[0]:+.3f} +- {k[1]:.3f}, stars x1 {k1[0]:+.3f}")
    json.dump(R,open(os.path.join(HERE,"blind_hot.json"),"w"),indent=1); open(os.path.join(HERE,"blind_hot.out"),"w").write("\n".join(OUT)+"\n")
