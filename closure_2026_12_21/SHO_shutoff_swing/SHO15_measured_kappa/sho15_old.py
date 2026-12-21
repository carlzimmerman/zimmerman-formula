"""SHO15 part 1: why the old values differ. One simple estimator (least squares in log g, K159's), one switch at a time. kappa canonical."""
import numpy as np, sho15_core as c
raw=c.start(); U=c.unit("canonical"); LA=np.log(np.geomspace(3e-11,2.5e-10,140))
def fit(gal,law,ups,cuts,si,emax=None,F=lambda x:True):
    T=0
    for x in gal:
        if cuts and (x["Q"]>2 or x["inc"]<30) or not F(x): continue
        k=x["e"]>0
        if emax: k=k&(x["ecut"]<=emax)
        if k.sum()<3: continue
        lo=np.log10(x["V"][k]**2/x["R"][k]*c.ACC); s=np.hypot(2*x["e"][k]/x["V"][k]/c.LN10,si); best=np.inf
        for u in (np.arange(.05,1.51,.02) if ups=="free" else [ups]):
            gN=np.maximum(np.abs(x["g"][k]+u*x["d"][k]+.7*x["b"][k])/x["R"][k]*c.ACC,1e-14); l=np.log(gN)
            best=np.minimum(best,((lo[None]-(l+c.lnnu(l-LA[:,None],law)[0])/c.LN10)**2/s**2).sum(1)) if ups=="free" else (((lo[None]-(l+c.lnnu(l-LA[:,None],law)[0])/c.LN10)**2/s**2).sum(1))
        T=T+best
    return np.exp(LA[int(np.argmin(T))])/U
T,P=c.prepare(raw,H0=73.0),c.prepare(raw)
print("CHAIN 1: from K159 (0.459) to K004 (0.575) and to the fixed mass-to-light values")
for n,a in (("K159 setting: usual law, disc M/L free 0.05-1.5 per galaxy, table distances, all 175",(T,"usual","free",False,.11)),
 ("  same, law sqrt(1+1/y) (K004's law)",(T,"alpha1","free",False,.0808)),("  same as K159, law x/(1+x)",(T,"simple","free",False,.11)),
 ("  same as K159, flow distances at 67.4",(P,"usual","free",False,.11)),
 ("  same as K159, disc M/L fixed 0.5",(T,"usual",.5,False,.11)),("  ... and quality 1-2, inc >= 30",(T,"usual",.5,True,.11)),("  ... and errV/V <= 0.1",(T,"usual",.5,True,.11,.1)),
 ("  ... and flow distances at 67.4 (about K558's standard fit, 0.560)",(P,"usual",.5,True,.11,.1)),("  ... with disc M/L 0.6",(P,"usual",.6,True,.11,.1)),("  ... with disc M/L 0.7",(P,"usual",.7,True,.11,.1))): print(f"  {n:92s} {fit(*a):.3f}")
print("CHAIN 2: K019 and K042 (law and type classes, table distances, M/L fixed)")
gas=lambda x:TT[x["name"]]>=8; star=lambda x:TT[x["name"]]<=5
TT={L.split()[0]:int(L.split()[1]) for L in open(c.DATA+"/SPARC_Lelli2016c.mrt") if len(L.split())>=18 and L.split()[1].isdigit()}
for n,a in (("K019 gas class (T >= 8), M/L 0.5",(T,"usual",.5,True,.11,None,gas)),("K019 star class (T <= 5), M/L 0.5",(T,"usual",.5,True,.11,None,star)),("K019 star class, M/L 0.6",(T,"usual",.6,True,.11,None,star)),
 ("K042 law sqrt(1+1/y), M/L 0.56",(T,"alpha1",.56,True,.11)),("   same, usual law",(T,"usual",.56,True,.11))): print(f"  {n:92s} {fit(*a):.3f}")
print("CHAIN 3: K368 (gas-dominated, line g^2 - gN^2 = a0 gN, all points weighted by errV only)")
def line(gal,fm,direct=False,law="alpha1",loggal=False):
    n=d=0; r=[]
    for x,y in zip(gal,raw):
        if x["Q"]>2 or y["inc"]<30 or (direct and x["fD"] not in (2,3,5)): continue
        vb=x["g"]+.5*(x["d"]+x["b"]); gN=vb/x["R"]*c.ACC; g=x["V"]**2/x["R"]*c.ACC; s=2*x["V"]*x["e"]/x["R"]*c.ACC
        with np.errstate(divide="ignore",invalid="ignore"): k=(vb>0)&(np.abs(x["g"])/np.abs(vb)>fm)&(gN<9.36e-10)&(s>0)
        k[0]=False
        if k.sum()<3: continue
        Y=g**2-(gN**2 if law=="alpha1" else g*gN); w=1/(2*g*s)[k]**2; n+=(w*gN[k]*Y[k]).sum(); d+=(w*gN[k]**2).sum(); r.append(np.log(max((Y[k]/gN[k]).mean(),1e-12)))
    return (np.exp(np.median(r)) if loggal else n/d)/U,len(r)
for n,a in (("K368 plain weighted line (record 0.374)",(T,.7)),("  same, law x/(1+x): a0 = g^2/gN - g",(T,.7,False,"simple")),("  same as K368, one value per galaxy, median",(T,.7,False,"alpha1",True)),("  same as K368, ladder distances only (record 0.537 with errors in both axes)",(T,.7,True)),("  same as K368, flow distances at 67.4",(P,.7))): v=line(*a); print(f"  {n:92s} {v[0]:.3f}  ({v[1]} galaxies)")
print("CHAIN 4: K406/K558-A, Tully-Fisher intercept V^4/(G M) = a0 x correction: size of the choices (galaxy median, uncorrected)")
vf={}
for L in open(c.DATA+"/SPARC_Lelli2016c.mrt"):
    w=L.split()
    if len(w)>=18 and w[1].isdigit() and float(w[15])>0: vf[w[0]]=float(w[15])
for u in (.5,.6,.7):
    for H in (73.,67.4):
        r=[]
        for x in raw:
            if x["name"] in vf and x["Q"]<=2 and x["inc"]>=30:
                f=(73/H if x["fD"]==1 else 1)**2; r.append((vf[x["name"]]*1e3)**4/(c.G*1.98841e30*1e9*f*(u*x["L"]+1.33*x["MHI"])))
        print(f"  disc M/L {u}, flow distances at H0 = {H}: {np.median(r)/U:.3f}  ({len(r)} galaxies)")
print("CHAIN 5: arithmetic of quoted values")
print(f"  K483: inverse-variance mean of 0.551 +- 0.043 and 0.465 +- 0.076 = {(.551/.043**2+.465/.076**2)/(1/.043**2+1/.076**2):.3f}")
print(f"  0.59: a0 = 1.10e-10 (centre of nine analyses, lane V, K099) gives {1.10e-10/U:.3f}; ladder gas-only 1.113e-10 (K504) gives {1.113e-10/U:.3f}")
print(f"  0.12: 20 % (published mass-to-light systematic, 1.20 +- 0.24) of 0.59 = {.2*.59:.3f}; lane V's own error, 12 % of 0.59 = {.12*.59:.3f}")
