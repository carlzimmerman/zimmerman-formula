"""R5 step 2: the sample and its mass models, by CRITERIA.md. Uses the published speeds only for the cuts on random motion and for binning; no law of gravity here.
build(name) -> dict as the lead's fitter wants it (radii = fillers inside the first data point + data bins). r5_sample.py -> data/sample.tsv"""
import os,sys,re,numpy as np
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
H=os.path.dirname(os.path.abspath(__file__)); D=os.path.join(H,"data"); UP=os.path.dirname(H); sys.path[:0]=[UP,os.path.join(UP,"..","SHO23_disc_field_kappa")]; sys.dont_write_bytecode=True
import s39_gas as GA, sho23_solver as S
SP={l.split()[0] for l in open(os.path.join(UP,"..","..","..","real_research","data","SPARC_Lelli2016c.mrt")) if len(l.split())>=18}
ALIAS=dict(cvnidwa="UGCA292",ddo43="UGC03860",ddo46="UGC03966",ddo47="UGC03974",ddo50="UGC04305",ddo52="UGC04426",ddo53="UGC04459",ddo70="UGC05373",ddo87="UGC05918",ddo101="UGC06900",ddo126="UGC07559",ddo133="UGC07698",ddo154="DDO154",ddo168="DDO168",ddo210="DDO210",ddo216="UGC12613",f564v3="F564-V3",ic10="UGC00192",ic1613="IC1613",ngc1569="UGC03056",ngc2366="UGC03851",ngc3738="UGC06565",ugc8508="UGC08508",wlm="UGCA444",haro29="UGCA281",haro36="UGC07950")
def tsv(f):
    L=[l.rstrip("\n").split("\t") for l in open(os.path.join(D,f)) if l.strip() and l[0]!="#"]; h=[c.strip() for c in L[0]]; L=[l for l in L[1:] if not set("".join(l).strip())<={"-"} ]; return [dict(zip(h,[c.strip() for c in l])) for l in L]
def num(v):
    try: return float(v)
    except (TypeError,ValueError): return np.nan
key=lambda n:re.sub("[ _-]","",n).lower()
def rebin(R,V,e,step,lo,extra=()):
    k=(R>=lo)&np.isfinite(V)&(V>0)&(e>0); R,V,e=R[k],V[k],e[k]; X=[q[k] for q in extra]
    if not len(R): return [np.zeros(0)]*(3+len(X))
    b=np.floor((R-R[0]+1e-9)/step).astype(int); u=np.unique(b); m=lambda q:np.array([q[b==j].mean() for j in u]); return [m(R),m(V),m(e)]+[m(q) for q in X]
def fill(R): return np.geomspace(min(.1,.2*R[0]),R[0]*.93,max(4,min(12,int(3*np.log(R[0]/min(.1,.2*R[0]))))+1))
def pull_gas(R,r,Sg):
    """V^2 of a thin gas layer with surface density Sg (Msun/pc^2) on the grid r (linear between, zero beyond)"""
    t=GA.thinof(R); g,dr=GA.grid(np.append(R,r[-1]/1.6),t); w=2*np.pi*g*dr*1e6*GA.G; s=np.interp(g,r,Sg,right=0.); return (GA.ring(R[:,None],g[None],np.full(len(g),t)[None],dr[None])*w)@s*R
def tail(MHI,RHI):
    """exponential disc with the galaxy's HI mass and 1 Msun/pc^2 at R_HI, as SHO15"""
    from scipy.optimize import brentq
    q=MHI/(2*np.pi*(RHI*1e3)**2); x=brentq(lambda x:x-2*np.log(x)-np.log(q),2,60) if q>np.e**2/4 else 2.; h=RHI/x; return h,MHI/(2*np.pi*(h*1e3)**2)
RHI=lambda M:.5*10**(.506*np.log10(M)-3.293)                           # Wang et al. 2016 size-mass relation
def pack(n,smp,D_,sD,inc,ei,Rd,Rdat,V,e,sb,gas,MHI,h,S0,b=None,beam=0.):
    """sb(R): 3.6-micron-like surface brightness (Lsun/pc^2) of the disc; gas(R): V^2 of the gas; b(R): V^2 of the bulge at mass-to-light 1"""
    f=fill(Rdat); R=np.concatenate([f,Rdat]); d=np.arange(len(R))>=len(f); o=lambda q,v:np.concatenate([np.full(len(f),v),q])
    return dict(name=n,n=n,smp=smp,D=D_,sD=sD,inc=np.radians(inc),ei=np.radians(ei),Rd=Rd,R=R,V=o(V,np.nan),e=o(e,np.nan),dat=d,sb=np.maximum(sb(R),0),vg=gas(R),bb=np.zeros(len(R)) if b is None else b(R),MHI=MHI/1e9,h=h,S0=S0,lh=0.,beam=beam)
def sersic_mass(L,Re,n):
    """light inside a sphere for a Sersic bulge (Prugniel-Simien deprojection)"""
    from scipy.special import gammainc
    p=1-.6097/n+.05463/n**2; bn=2*n-1/3+.009876/n; return lambda r:L*gammainc(n*(3-p),bn*(r/Re)**(1/n))
def dwarfs(log):
    hu={key(r["Name"]):r for r in tsv("hunter2012.tsv")}; C={}
    for r in tsv("oh2015_components.tsv"): C.setdefault(r["name"],[]).append([num(r[q]) for q in ("R_kpc","V","eV","Vgas_signed","Vstar","Sigma_star_shape","sigma_drift")])
    for g in tsv("oh2015_galaxies.tsv"):
        if not key(g.get("Name","")) in C: continue
        k=key(g["Name"]); c=np.array(C[k]).T; i,ei,D_=num(g["i"]),num(g["e_i"]),num(g["Dist"]); why=[]
        if ALIAS[k] in SP or k.upper() in SP: why.append("in SPARC as "+ALIAS[k])
        if g["f_alpha3.6"]=="*" or c[4].max()==0: why.append("no star model")
        if i<30: why.append(f"inclination {i}")
        if ei>10: why.append(f"inclination error {ei}")
        bm=num(g["Rmax"])/num(g["Rmax/HI"]); R,V,e,vg,vs,sh,sd=c; ok=sd**2<=.5*V**2; Rb,Vb,eb,vgb=rebin(np.where(ok,R,-1),V,e,max(bm,R[-1]/20),bm,(vg,)) if ok.any() else [np.zeros(0)]*4
        if len(Rb)<6: why.append(f"only {len(Rb)} points left")
        log.append((k,"dwarf",len(Rb),i,"; ".join(why) or "KEPT"))
        if why: continue
        h=num(hu[k]["Rd"]) if k in hu else num([v for q,v in hu.items() if q[:6]==k[:6]][0]["Rd"]); M=1.36*0+num(g["Mgas"])*1e7/1.33; hh,S0=tail(M,RHI(M))
        j=np.isfinite(sh); zd=.196*h**.633                                                # star profile: figure shape a*y + b, scaled so that the disc's pull gives the authors' V_star
        t=GA.thinof(R); B=GA.matrix(R,np.full(len(R),zd),1.,t)*R[:,None]; A=np.stack([B@sh,B@np.ones(len(R))],1); a,_,_,_=np.linalg.lstsq(A,vs**2,rcond=None); s=np.maximum(a[0]*sh+a[1],1e-3); fitq=np.sqrt(np.maximum(B@s,0)); log.append((k,"star profile check: worst difference of V_star, km/s",round(float(abs(fitq-vs)[1:].max()),2),round(float(vs.max()),1),f"inner Sigma {s[0]:.1f}, outer {s[-1]:.2f}"))
        yield pack(k,"dwarf",D_,.1,i,max(ei,3.),h,Rb,Vb,eb,lambda q,R=R,s=s,h=h:np.where(q<=R[-1],np.interp(q,R,s),s[-1]*np.exp(-(q-R[-1])/h))/.5,lambda q,R=R,vg=vg:np.interp(q,R,vg*abs(vg),left=0.)*np.where(q<R[0],0,1),M,hh,S0,beam=bm)
def things(log):
    C={}; A={r["Name"].replace(" ",""):r for r in tsv("leroy2008_sample.tsv") if r["Name"]}; P={}
    for r in tsv("leroy2008_table7.tsv"): P.setdefault(r["Name"].replace(" ",""),[]).append([num(r[q]) for q in ("r","SigmaHI","SigmaH2","Sigma*")])
    for r in tsv("things_curves.tsv"): C.setdefault(r["name"],[]).append([num(r[q]) for q in ("R_kpc","V","eV")])
    DB={r["name"]:num(r["D_Mpc"]) for r in tsv("things_curves.tsv")}
    for n,c in C.items():
        R,V,e=np.array(c).T; why=[]
        if n not in P: log.append((n,"things",len(R),"","no published star and gas profile (Leroy 2008)")); continue
        if n=="NGC3627": log.append((n,"things",len(R),"","used from PHANGS instead")); continue
        a=A[n]; D_=num(a["Dist"]); f=D_/DB[n]; R=R*f; p=np.nan_to_num(np.array(P[n])).T; i=num(a["i"]); bm=D_*1e3*10/206265; Rb,Vb,eb=rebin(R,V,e,max(bm,R[-1]/20),max(bm,p[0][0])); h=num(a["l*"]); M=10**num(a["logMHI"]); hh,S0=tail(M,RHI(M)); rg=np.append(p[0],[p[0][-1]+k*hh for k in (.5,1,2,3,4)]); sg=np.append(p[1]+p[2],(p[1]+p[2])[-1]*np.exp(-np.array([.5,1,2,3,4])))
        if i<30: why.append(f"inclination {i}")
        if len(Rb)<6: why.append("few points")
        log.append((n,"things",len(Rb),i,"; ".join(why) or "KEPT"))
        if why: continue
        yield pack(n,"things",D_,.1,i,3.,h,Rb,Vb,eb,lambda q,p=p,h=h:np.where(q<=p[0][-1],np.interp(q,p[0],p[3]),p[3][-1]*np.exp(-(q-p[0][-1])/h))/.394,lambda q,rg=rg,sg=sg:pull_gas(q,rg,sg),M,hh,S0,beam=bm)
def phangs(log):
    T1={r["ID"]:r for r in tsv("lang2020_table1.tsv") if r["ID"]}; LE={r["Name"]:r for r in tsv("leroy2021_galaxies.tsv") if r["Name"]}; C={}; S4={}
    for r in tsv("lang2020_tabled1.tsv"):
        if r["ID"]: C.setdefault(r["ID"],[]).append([num(r["Rad"]),num(r["VRot"]),.5*(num(r["E_VRot"])+num(r["e_VRot"]))])
    for r in tsv("salo2015_table7.tsv"):
        if r["Name"]: S4.setdefault(r["Name"],[]).append(r)
    for n,g in T1.items():
        i=num(g["i"]); why=[]; q=re.sub("^(NGC|IC)0*",r"\1",n); sp=[s for s in SP if re.sub("^(NGC|IC)0*",r"\1",s)==q]
        if sp: why.append("in SPARC")
        if i<30: why.append(f"inclination {i}")
        s4=S4.get(n) or S4.get(q) or S4.get(re.sub("^(NGC|IC)(\\d+)",lambda m:m[1]+m[2].zfill(4),q)); L=LE.get(n) or LE.get(q); c=np.array(C.get(n,[[0,0,0]])).T
        dk=[r for r in (s4 or []) if r["Fn"]=="expdisk"]
        if not s4 or not dk: why.append("no S4G decomposition with a disc")
        elif num(dk[0]["Q"])<4: why.append("decomposition quality below 4")
        if not L or not np.isfinite(num(L["logMHI"])) or not np.isfinite(num(L["logLCO"])): why.append("no gas masses")
        if why: log.append((n,"phangs",c.shape[1],i,"; ".join(why))); continue
        D0=num(g["Dist"]); D_=num(L["Dist"]); f=D_/D0; R,V,e=c[0]*f,c[1],c[2]; r25=num(L["r25"]); Rco=num(g["Rco/R25"])*r25; bar=num(g["Rbar/Rco"])*Rco; bar=max([bar]+[num(r["Rbar"])*D_/206.265 for r in s4 if r["Fn"]=="ferrer2"]); pc=D_/206.265
        Rb,Vb,eb=rebin(R,V,e,max(.3,R[-1]/20),max(bar,.45)); ei=max(num(L["e_i"]),3.)
        if len(Rb)<6: why.append(f"only {len(Rb)} points outside the bar")
        if ei>10: why.append(f"inclination error {ei}")
        log.append((n,"phangs",len(Rb),i,"; ".join(why) or "KEPT"))
        if why: continue
        dist=(D_*1e6/10)**2; lum=lambda m:10**(.4*(6.03-m))*dist; ds=[(lum(num(r["mag3"])),num(r["hr3"])*pc) for r in dk]; Ltot=ds[0][0]/num(dk[0]["f3"]); h=max(ds,key=lambda u:u[0])[1]
        bu=[(lum(num(r["mag1"])),num(r["Re"])*pc,max(num(r["n"]),.6)) for r in s4 if r["Fn"]=="sersic"]+[(lum(num(r["mag5"])),.05,1.) for r in s4 if r["Fn"]=="psf"]; ba=[(num(r["f4"])*Ltot,num(r["Rbar"])*pc) for r in s4 if r["Fn"]=="ferrer2"]
        def sb(q,ds=ds,ba=ba): return sum(L_/(2*np.pi*(h_*1e3)**2)*np.exp(-q/h_) for L_,h_ in ds)+sum(2*L_/(np.pi*(a_*1e3)**2)*np.clip(1-(q/a_)**2,0,1) for L_,a_ in ba)
        ms=[sersic_mass(*u) for u in bu]; b=(lambda q,ms=ms:sum(S.G*m(q)/q for m in ms)) if ms else None
        MH=10**num(L["logMHI"]); M2=4.35/.65*10**num(L["logLCO"]); hh,S0=tail(1.33*MH,RHI(MH)); rg=np.linspace(0,8*max(hh,h),400); sg=S0*np.exp(-rg/hh)+M2/(2*np.pi*(h*1e3)**2)*np.exp(-rg/h)
        yield pack(n,"phangs",D_,min(num(L["e_Dist"])/D_,.35),i,ei,h,Rb,Vb,eb,sb,lambda q,rg=rg,sg=sg:pull_gas(q,rg,sg),MH,hh,S0/1.33,b,beam=.15)
def sample():
    log=[]; o=list(dwarfs(log))+list(things(log))+list(phangs(log)); return o,log
if __name__=="__main__":
    o,log=sample(); f=open(os.path.join(H,"SAMPLE.tsv"),"w")
    for l in log: print(*l,sep="\t"); f.write("\t".join(map(str,l))+"\n")
    for x in o: d=x["dat"]; print(f"{x['n']:9s}{x['smp']:7s} D {x['D']:.1f} i {np.degrees(x['inc']):.0f} Rd {x['Rd']:.2f} pts {d.sum()} R {x['R'][d][0]:.2f}-{x['R'][-1]:.2f} ({x['R'][d][0]/x['Rd']:.1f}-{x['R'][-1]/x['Rd']:.1f} Rd) V {x['V'][d].min():.0f}-{x['V'][d].max():.0f} err {np.median(x['e'][d]):.1f} sb0 {x['sb'][0]:.0f} Vgas2 {x['vg'][-1]:.0f} Vb2 {x['bb'][-1]:.0f}")
    print(len(o),"galaxies",{s:sum(x['smp']==s for x in o) for s in ("dwarf","things","phangs")},"points",sum(x["dat"].sum() for x in o))
