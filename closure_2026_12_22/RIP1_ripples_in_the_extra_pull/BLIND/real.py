"""the real speeds, once, by the frozen rules: main, variants, K1"""
from ripfit import *
import sys,json,copy
foot=sys.argv[1]; A=A0[foot]; OUT={}
def go(tag,S,**k):
    F=fit(S,**k); R,infl=summarize(S,F); OUT[tag]=R
    print("%-26s N %3d n %4d q %.2f+-%.2f t %+.2f +- %.2f (hess %.2f) z0 %.2f z1 %.2f %s"%(tag,R["ngal"],R["npts"],R["q"],R["eq"],R["t"],R["se"],R["se_hess"],R["z0"],R["z1"],R["word"]),["%.3f"%v for v in R["noise"]],flush=True)
    json.dump(OUT,open("real_%s.json"%foot,"w"),indent=1); return F,R,infl
G=load(); S=Sample(G,A); F,R,infl=go("main",S); x0=F["x"]
# local law against smooth cloud, noise refitted
F1=fit(S,fix_t=1.0,x0=x0); F0=fit(S,fix_t=0.0,x0=x0)
OUT["lead_law_over_cloud_m2lnL"]=2*(F1["lnL"]-F0["lnL"]); OUT["q_at_t1"]=F1["p"][0]; OUT["q_at_t0"]=F0["p"][0]
OUT["m2lnL_t0_minus_best"]=2*(F["lnL"]-F0["lnL"]); OUT["m2lnL_t1_minus_best"]=2*(F["lnL"]-F1["lnL"])
print("lead of law over cloud in -2lnL %.1f (q %.2f vs %.2f); t=0 worse than best by %.1f, t=1 by %.1f"%(OUT["lead_law_over_cloud_m2lnL"],F1["p"][0],F0["p"][0],OUT["m2lnL_t0_minus_best"],OUT["m2lnL_t1_minus_best"]))
# galaxies
l=lambda p,nz:S.lnLg(coef_qt(p),nz)
gain=2*(l(F["p"],F["noise"])-l(F0["p"],F0["noise"])); lead=2*(l(F1["p"],F1["noise"])-l(F0["p"],F0["noise"]))
gainfix=2*(l(F["p"],F["noise"])-l(F0["p"],F["noise"]))
o=np.argsort(-gain); OUT["say_most_for"]=[[S.names[i],float(gain[i]),float(lead[i]),float(infl[i,1])] for i in o[:12]]; OUT["say_most_against"]=[[S.names[i],float(gain[i]),float(lead[i]),float(infl[i,1])] for i in o[::-1][:8]]
print("for t>0 (name, gain -2lnL, lead law-cloud, influence on t):",[(S.names[i],round(gain[i],1),round(lead[i],1),round(infl[i,1],2)) for i in o[:12]])
print("against:",[(S.names[i],round(gain[i],1),round(lead[i],1),round(infl[i,1],2)) for i in o[::-1][:8]])
o2=np.argsort(-infl[:,1]); OUT["top_influence"]=[[S.names[i],float(infl[i,1])] for i in o2[:8]]+[[S.names[i],float(infl[i,1])] for i in o2[::-1][:8]]
print("influence:",[(a,round(b,3)) for a,b in OUT["top_influence"]]); print("sum lead",lead.sum(),"galaxies positive",(lead>0).sum())
top=S.names[o[0]]
V={"v1_from1.0":dict(rmin=1.0),"v2_from1.5":dict(rmin=1.5),"v7_Q1":dict(qmax=1),"v8_tilt40-80":dict(incmin=40,incmax=80),"v9_D<20":dict(Dmax=20.),"v10_nobulge":dict(nobulge=True)}
for v in ("v1_from1.0","v2_from1.5"): go(v,Sample(load(**V[v]),A),x0=x0)
go("v4_cubic",Sample(G,A,deg=3,degc=3),x0=x0); go("v4b_cubic_only_free_curve",Sample(G,A,deg=3,degc=2),x0=x0)
go("v5_stars0.7",Sample(G,A,star=0.7),x0=x0); go("v6_stars1.4",Sample(G,A,star=1.4),x0=x0)
for v in ("v7_Q1","v8_tilt40-80","v9_D<20","v10_nobulge"): go(v,Sample(load(**V[v]),A),x0=x0)
go("v11_normal",S,gauss=True,x0=x0)
go("v12_without_"+top,Sample([g for g in G if g["name"]!=top],A),x0=x0)
