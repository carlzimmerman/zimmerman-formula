"""attack: noise models"""
from ripfit import *
import sys,json
foot="canonical"; G=load(); A=A0[foot]; OUT={}
part=sys.argv[1]
def go(tag,S,mult=None,**k):
    F=fit(S,**k); R,infl=summarize(S,F); 
    k2={a:b for a,b in k.items() if a!="x0"}
    F1=fit(S,fix_t=1.0,x0=F["x"],fast=True,**k2); F0=fit(S,fix_t=0.0,x0=F["x"],fast=True,**k2); R["lead"]=2*(F1["lnL"]-F0["lnL"]); R["t0_worse"]=2*(F["lnL"]-F0["lnL"]); OUT[tag]=R
    print("%-24s lnL %.1f q %.2f+-%.2f t %+.2f +- %.2f (h %.2f) z0 %.2f z1 %.2f %s"%(tag,R["lnL"],R["q"],R["eq"],R["t"],R["se"],R["se_hess"],R["z0"],R["z1"],R["word"]),["%.4f"%v for v in R["noise"]],"lead %.1f t0 worse %.1f"%(R["lead"],R["t0_worse"]),flush=True)
    json.dump(OUT,open("noise_%s.json"%part,"w"),indent=1)
if part=="a":
    S=Sample(G,A)
    go("white_only",S,white=True)
    go("exp_lnr_l0.1",S,fix_ell=0.1); go("exp_lnr_l0.3",S,fix_ell=0.3); go("exp_lnr_l1",S,fix_ell=1.0); go("exp_lnr_l50",S,fix_ell=50.0,x0=np.log([.01,.35,1]))
    go("exp_rd",Sample(G,A,lenvar="rd"),bounds_ell=(0.05,20),x0=np.log([.01,.05,1.]))
    go("exp_kpc",Sample(G,A,lenvar="kpc"),bounds_ell=(0.05,60),x0=np.log([.01,.05,2.]))
    go("exp_idx",Sample(G,A,lenvar="idx"),bounds_ell=(0.3,60),x0=np.log([.01,.05,3.]))
if part=="b":
    for kn in ("gauss","m32"):
        go(kn+"_lnr",Sample(G,A,kernel=kn),x0=np.log([.01,.04,.3]))
        go(kn+"_rd",Sample(G,A,kernel=kn,lenvar="rd"),bounds_ell=(0.05,20),x0=np.log([.01,.04,.7]))
        go(kn+"_idx",Sample(G,A,kernel=kn,lenvar="idx"),bounds_ell=(0.3,60),x0=np.log([.01,.04,2.]))
    go("err_x2",Sample(G,A,errmult=2.0),x0=np.log([.003,.1,3.]))
    go("err_x0.5",Sample(G,A,errmult=0.5),x0=np.log([.003,.1,3.]))
