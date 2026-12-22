"""attack: galaxies, points, sources, own damping for stars and gas, star-mass freedom"""
from ripfit import *
import sys,json
import ripfit
part=sys.argv[1]; foot=sys.argv[2] if len(sys.argv)>2 else "canonical"; G=load(); A=A0[foot]; OUT={}
X0=np.log([.003,.119,4.9]); K=dict(x0=X0,fast=True)
def go(tag,S,**k):
    kk={**K,**k}; F=fit(S,**kk); R,infl=summarize(S,F); OUT[tag]=R
    if kk.get("coef") is None:
        k2={a:b for a,b in kk.items() if a!="x0"}
        F1=fit(S,fix_t=1.0,x0=F["x"],**k2); F0=fit(S,fix_t=0.0,x0=F["x"],**k2); R["lead"]=2*(F1["lnL"]-F0["lnL"])
    else: R["lead"]=float("nan")
    R["p"]=[float(v) for v in F["p"]]
    print("%-24s N%4d n%5d lnL %.1f q %.2f+-%.2f t %+.2f +- %.2f (h %.2f) z0 %.2f z1 %.2f %s"%(tag,R["ngal"],R["npts"],R["lnL"],R["q"],R["eq"],R["t"],R["se"],R["se_hess"],R["z0"],R["z1"],R["word"]),["%.3f"%v for v in R["noise"]],"lead %.1f"%R["lead"],"p",np.round(F["p"],2),flush=True)
    json.dump(OUT,open("att1_%s_%s.json"%(part,foot),"w"),indent=1); return F,infl
if part=="drop":
    S=Sample(G,A); F,infl=go("main",S); o=np.argsort(-infl[:,1]); nm=[S.names[i] for i in o]
    for k in (3,5,10): go("drop_top%d"%k,Sample([g for g in G if g["name"] not in nm[:k]],A))
    for k in (1,3,5,10): go("drop_bottom%d"%k,Sample([g for g in G if g["name"] not in nm[-k:]],A))
    go("drop_5+5",Sample([g for g in G if g["name"] not in nm[:5]+nm[-5:]],A))
if part=="points":
    for c in (1,2,3): go("without_first_%d"%c,Sample(load(first_cut=c),A))
    G2=[]
    for g in G:   # leave out points where the bulge gives more than 10 per cent of b, or inside 2 kpc
        k=(0.7*g["vb"]<0.1*np.abs(bary(g)))&(g["r"]>2.0)
        if k.sum()>=6: G2.append({a:(b[k] if isinstance(b,np.ndarray) else b) for a,b in g.items()})
    go("no_bulge_pts_r>2kpc",Sample(G2,A))
    go("beyond_2.5Rd",Sample(load(rmin=2.5),A)); go("0.5-2.5Rd",Sample(load(rmin=0.5,rmax=2.5),A))
    go("late_T>=5",Sample([g for g in G if g["type"]>=5],A)); go("early_T<=4",Sample([g for g in G if g["type"]<=4],A))
    v=np.median([g["V"].max() for g in G]); go("slow_half",Sample([g for g in G if g["V"].max()<v],A)); go("fast_half",Sample([g for g in G if g["V"].max()>=v],A))
    fg=[1.33*g["MHI"]/(1.33*g["MHI"]+0.5*g["L36"]) for g in G]; m=np.median(fg); go("gas_rich",Sample([g for g,f in zip(G,fg) if f>=m],A)); go("star_rich",Sample([g for g,f in zip(G,fg) if f<m],A))
    n=np.median([len(g["r"]) for g in G]); go("well_sampled",Sample([g for g in G if len(g["r"])>=n],A)); go("poorly_sampled",Sample([g for g in G if len(g["r"])<n],A))
if part=="ref":
    from collections import Counter
    c=Counter(r for g in G for r in g["ref"].split(",")); print(c.most_common(12))
    for r,_ in c.most_common(7): go("without_ref_"+r,Sample([g for g in G if r not in g["ref"].split(",")],A))
    opt=("dB01","dB02","KN08","dB96","dB97","KN06")
    go("without_optical_smoothed",Sample([g for g in G if not any(r in g["ref"] for r in opt)],A))
if part=="split":
    def pv2(x,z,deg): return poly_smooth(x,z,deg)
    def cur4(g,A,ms=1.,mg=1.,degc=2):
        x=np.log(g["r"]); st=0.5*g["vd"]+0.7*g["vb"]; sts=np.exp(pv2(x,np.log(np.maximum(st,1e-3)),2)); gs=pv2(x,g["vg"],2)
        def c(a,b): 
            h=dict(g); h["vd"]=2*a; h["vb"]=0*a; h["vg"]=b; return curves(h,A,ms,mg,degc)
        Bf=c(st,g["vg"]); Bs=c(st,gs); Bn=c(sts,gs)
        return np.array([Bs[0]-Bn[0],Bf[0]-Bs[0]+Bn[0],Bs[1]-Bn[1],Bf[1]-Bs[1]+Bn[1]])   # star ripples S, gas+rest S, star D, gas+rest D
    S4=Sample(G,A,curvefun=cur4)
    go("two_dampings_one_t",S4,coef=lambda p:(p[0],p[2],p[0]*p[1],p[2]*p[1]),p0=(.6,.3,.5))
    go("two_dampings_two_t(star t)",S4,coef=lambda p:(p[0],p[2],p[0]*p[1],p[2]*p[3]),p0=(.6,.3,.5,.3))
    # wide star and gas masses; bulge mass free on its own is tested by the no-bulge sets
    a,b=ripfit.SM,ripfit.SG
    ripfit.SM,ripfit.SG=0.2*np.log(10),0.15*np.log(10); SM=ripfit.SM; SG=ripfit.SG
    go("wide_masses_0.2_0.15dex",Sample(G,A)); ripfit.SM,ripfit.SG=1e-4,1e-4; go("masses_fixed",Sample(G,A)); ripfit.SM,ripfit.SG=a,b
