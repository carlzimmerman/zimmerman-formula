"""SHO41 step 1: star, gas and tilt model of every PROBES galaxy with images, from images and catalogues only.
No speed is used: the curve files are opened for their radii alone. Run: python3 -I p41_data.py   -> cache/phot.pkl, prints the checks. kappa = 1/2 stays FITTED."""
import os,sys,csv,json,pickle,re
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); RAW=os.path.join(HERE,"raw"); ROOT=os.path.abspath(os.path.join(HERE,"..","..","..")); CACHE=os.path.join(HERE,"cache"); AS=206.265                 # kpc per Mpc and arcsec: D/AS
MSUN=dict(g=5.05,r=4.61,z=4.50,w1=5.91); Q0=.2; fl=lambda s:float(s) if s not in ("","nan") else np.nan        # absolute AB magnitudes of the Sun (Willmer 2018)
def table():
    return list(csv.DictReader(open(os.path.join(RAW,"main_table.csv")).read().splitlines()[1:]))
def prof(n,b):
    L=open(os.path.join(RAW,"profiles",f"{n}_{b}.prof")).read().splitlines()[1:]; h=L[0].split(","); a=np.array([[fl(q) for q in l.split(",")[:7]] for l in L[1:] if l.count(",")>=6]); return {k:a[:,h.index(k)] for k in ("R","SB","SB_e","ellip","ellip_e")}
def fwhm(n,b,pix):
    m=re.search(r"psf fwhm: ([\d.]+) pix",open(os.path.join(RAW,"profiles",f"{n}_{b}.aux")).read()); return float(m.group(1))*pix if m else np.nan
def rc(n):
    """radius (arcsec, signed), speed and error as published; callers of this module use the radii only"""
    return np.array([[float(q) for q in l.split(",")] for l in open(os.path.join(RAW,"profiles",n+"_rc.prof")).read().splitlines()[2:]])
def sep(a,d,A,D):
    a,d,A,D=(np.radians(q) for q in (a,d,A,D)); return np.degrees(2*np.arcsin(np.sqrt(np.sin((d-D)/2)**2+np.cos(d)*np.cos(D)*np.sin((a-A)/2)**2)))*3600
def hi_cat():
    """ALFALFA (Haynes 2018) and FASHI DR2: ra, dec, cz, flux in Jy km/s"""
    D=os.path.join(ROOT,"real_research","data"); g=lambda f:[l.rstrip("\n").split("\t") for l in open(os.path.join(D,f)) if l[:1] not in "#\n"]; P=g("alfalfa_a100_positions.tsv"); h=P[0]; o=[]
    hms=lambda s:sum(float(q)/60**k for k,q in enumerate(s.replace("+","").replace("-","").split()))
    for w in P[3:]:
        r=dict(zip(h,w))
        try: o.append((15*hms(r["RAJ2000"]),(-1 if r["DEJ2000"].strip()[0]=="-" else 1)*hms(r["DEJ2000"]),float(r["Vhel"]),float(r["HIflux"]),0))
        except (ValueError,KeyError): pass
    for r in csv.DictReader(open(os.path.join(ROOT,"_external_data","fashi_dr2_2026_10_18","fashi_dr2.csv"))): o.append((float(r["ra"]),float(r["dec"]),float(r["v_opt"]),float(r["S_sum"])/1e3,1))
    return np.array(o)
def one(r):
    n=r["name"]; z=float(r["redshift_helio"])/299792.458; o=dict(n=n,ra=float(r["RA"]),dec=float(r["DEC"]),z=z,cmb=float(r["redshift_cmb"]),D=float(r["distance"]),De=fl(r["distance_e"]),how=r["distance_method"],survey=r["RC_survey"],morph=r["morphology"],flags=r["AutoProf_flags"])
    A={b:float(r["ext_"+b]) for b in "grz"}; A["w1"]=.15*A["z"]; P={b:prof(n,b) for b in ("g","r","z","w1")}; o["psf"]={"z":fwhm(n,"z",.262),"r":fwhm(n,"r",.262),"w1":fwhm(n,"w1",2.75)}; R=P["r"]["R"]; m={}
    for b in P:
        if len(P[b]["R"])!=len(R) or abs(P[b]["R"]-R).max()>.01:                 # some bands stop earlier: match by radius
            j=np.array([abs(P[b]["R"]-x).argmin() for x in R]); g=abs(P[b]["R"][j]-R)<.02; P[b]={k:np.where(g,v[j],np.nan) for k,v in P[b].items()}
    for b in P: m[b]=np.where((P[b]["SB"]<90)&(P[b]["SB_e"]<.3),P[b]["SB"]-A[b],np.nan)
    ok=np.isfinite(m["r"])&np.isfinite(m["z"])&(m["r"]<25.7); 
    if ok.sum()<12: return dict(n=n,bad="too few isophotes")
    last=np.flatnonzero(ok)[-1]; bad=np.flatnonzero(~ok[:last+1]); last=bad[bad>5][0]-1 if (bad>5).any() else last; k=np.arange(len(R))<=last; k&=np.isfinite(m["z"])
    if k.sum()<12: return dict(n=n,bad="too few isophotes")
    Rk=R[k]; mz=m["z"][k]
    # disc length: straight line through the z-band profile from 0.75 to 3.5 lengths, repeated until it settles
    F=10**(-.4*mz); c=np.concatenate([[0],np.cumsum((F[1:]*Rk[1:]+F[:-1]*Rk[:-1])/2*np.diff(Rk))])+F[0]*Rk[0]**2/2; Rd=np.interp(.5*c[-1],c,Rk)/1.678; u=np.linspace(Rk[0],Rk[-1],400); mu=np.interp(u,Rk,mz)
    for _ in range(40):
        q=(u>.75*Rd)&(u<3.5*Rd)
        if q.sum()<8: return dict(n=n,bad="no disc length")
        s,b=np.polyfit(u[q],mu[q],1); new=1.0857/max(s,1.0857/Rk[-1]/2); 
        if abs(new/Rd-1)<1e-3: break
        Rd=.5*Rd+.5*new
    q=(u>.75*Rd)&(u<3.5*Rd); o.update(Rd=Rd,mu0=b,rms=float(np.std(mu[q]-s*u[q]-b)),Rmax=Rk[-1],conv=bool(abs(new/Rd-1)<.02)); disc=10**(-.4*(b+s*Rk)); I=lambda f:np.sum((f[1:]*Rk[1:]+f[:-1]*Rk[:-1])/2*np.diff(Rk)); o["excess"]=float(I(np.clip(F-disc,0,None)*(Rk<1.5*Rd))/I(F))
    # tilt: ellipticity of the r-band isophotes between 23.5 and 25.5 mag/arcsec^2
    q=np.isfinite(m["r"])&(m["r"]>23.5)&(m["r"]<25.5)&k0(R,Rk[-1]); q=q if q.sum()>=3 else (R>2*Rd)&k0(R,Rk[-1]); e=P["r"]["ellip"]
    if q.sum()<2: return dict(n=n,bad="no outer isophotes")
    ax=1-np.median(e[q]); inc=np.degrees(np.arccos(np.sqrt(np.clip((ax*ax-Q0*Q0)/(1-Q0*Q0),0,1)))); lo,hi=(np.degrees(np.arccos(np.sqrt(np.clip(((1-v)**2-Q0*Q0)/(1-Q0*Q0),0,1)))) for v in np.percentile(e[q],[16,84])); o.update(inc=float(inc),dinc=float((hi-lo)/2),axis=float(ax))
    o["R"]=Rk; 
    for b in P: o["m_"+b]=m[b][k]
    x=rc(n)[:,0]; o["rcR"]=x; o["both"]=float(min(x.max(),-x.min())); o["reach"]=float(abs(x).max()); return o
def k0(R,l): return R<=l*1.0001
if __name__=="__main__":
    from multiprocessing import Pool
    T=[r for r in table() if all(r[f"has_{b}-band"]=="True" for b in ("g","r","z","w1"))]
    with Pool(8) as p: X=p.map(one,T,chunksize=20)
    bad=[x for x in X if "bad" in x]; X=[x for x in X if "bad" not in x]; print(len(T),"with images;",len(X),"kept;",{b:sum(x["bad"]==b for x in bad) for b in {x["bad"] for x in bad}})
    H=hi_cat(); print("gas catalogue rows",len(H))
    for x in X:
        q=np.flatnonzero((abs(H[:,1]-x["dec"])<.05)&(abs(H[:,2]-x["z"]*299792.458)<200)); x["hi"]=[]
        if len(q): s=sep(x["ra"],x["dec"],H[q,0],H[q,1]); x["hi"]=[(float(H[j,3]),int(H[j,4]),float(d)) for j,d in zip(q,s) if d<100]
    pickle.dump(X,open(os.path.join(CACHE,"phot.pkl"),"wb"))
    pc=lambda v:np.percentile(v,[5,25,50,75,95]).round(2)
    print("disc length arcsec",pc([x["Rd"] for x in X])); print("disc length kpc",pc([x["Rd"]*x["D"]/AS for x in X])); print("not settled",sum(not x["conv"] for x in X)); print("tilt",pc([x["inc"] for x in X]),"spread",pc([x["dinc"] for x in X])); print("light above the inward line",pc([x["excess"] for x in X]))
    print("curve reach over disc length, both sides",pc([x["both"]/x["Rd"] for x in X])); print("image sharpness z arcsec",pc([x["psf"]["z"] for x in X if np.isfinite(x["psf"]["z"])])); print("gas measured for",sum(bool(x["hi"]) for x in X))
    H0=[x["cmb"]/x["D"] for x in X if x["how"].startswith("Cosmic") and x["D"]>60]; print("cz/D of the flow distances beyond 60 Mpc: median",round(np.median(H0),2))
