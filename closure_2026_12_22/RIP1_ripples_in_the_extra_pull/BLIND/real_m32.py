"""robustness: all variants again with the shared part of the shape the data prefer (Matern 3/2 in ln r)"""
from ripfit import *
import sys,json
foot=sys.argv[1]; A=A0[foot]; OUT={}; X0=np.log([.0005,.144,.977]); KW=dict(kernel="m32")
def go(tag,S,lead=False,**k):
    F=fit(S,fast=True,x0=X0,**k); R,infl=summarize(S,F)
    F1=fit(S,fix_t=1.0,x0=F["x"],fast=True,**k); F0=fit(S,fix_t=0.0,x0=F["x"],fast=True,**k); R["lead"]=2*(F1["lnL"]-F0["lnL"]); OUT[tag]=R
    print("%-26s N %3d q %.2f+-%.2f t %+.2f +- %.2f (h %.2f) z0 %.2f z1 %.2f %s"%(tag,R["ngal"],R["q"],R["eq"],R["t"],R["se"],R["se_hess"],R["z0"],R["z1"],R["word"]),"lead %.1f"%R["lead"],["%.3f"%v for v in R["noise"]],flush=True)
    json.dump(OUT,open("real_m32_%s.json"%foot,"w"),indent=1); return F,R,infl,F1,F0
G=load(); S=Sample(G,A,**KW); F,R,infl,F1,F0=go("main",S); nz=F["noise"]
gain=2*(S.lnLg(coef_qt(F["p"]),nz)-S.lnLg(coef_qt(F0["p"]),nz)); o=np.argsort(-gain); print([(S.names[i],round(gain[i],1),round(infl[i,1],2)) for i in o[:8]],[(S.names[i],round(gain[i],1),round(infl[i,1],2)) for i in o[::-1][:8]])
top=S.names[o[0]]
V={"v1_from1.0":dict(rmin=1.0),"v2_from1.5":dict(rmin=1.5),"v7_Q1":dict(qmax=1),"v8_tilt40-80":dict(incmin=40,incmax=80),"v9_D<20":dict(Dmax=20.),"v10_nobulge":dict(nobulge=True)}
for v in V: go(v,Sample(load(**V[v]),A,**KW))
go("v4_cubic",Sample(G,A,deg=3,degc=3,**KW)); go("v5_stars0.7",Sample(G,A,star=0.7,**KW)); go("v6_stars1.4",Sample(G,A,star=1.4,**KW))
go("v11_normal",S,gauss=True); go("v12_without_"+top,Sample([g for g in G if g["name"]!=top],A,**KW))
