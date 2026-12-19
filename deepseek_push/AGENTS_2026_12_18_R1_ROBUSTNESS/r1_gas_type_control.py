#!/usr/bin/env python3
"""R1 review addendum: gas-dominated SBeff slope with a morphological-type (T) control, before/after a stellar M/L trend g=0.1. Info only; no gate word."""
import os, sys, json, importlib.util
import numpy as np
sys.argv[1:] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "r1_robustness.py")]
spec=importlib.util.spec_from_file_location("r1",sys.argv[1]); r1=importlib.util.module_from_spec(spec); spec.loader.exec_module(r1)
d=json.load(open(r1.DATA)); rows=[r for r in d["canonical"] if r["set"]=="SPARC"]; m=r1.parse_master()
y=np.array([r["yN"] for r in rows]); R=np.array([r["R"] for r in rows]); fg=np.array([r["fg"] for r in rows])
x=np.log10([m[r["name"]]["SBeff"] for r in rows]); T=np.array([m[r["name"]]["T"] for r in rows],float); med=np.median(x)
nu=lambda y:(1+np.sqrt(1+4/y))/2
def fit(cols,v,k):
    X=np.column_stack([np.ones(k.sum())]+[c[k] for c in cols]); b,res,_,_=np.linalg.lstsq(X,v[k],rcond=None)
    r=v[k]-X@b; s2=r@r/(k.sum()-X.shape[1]); se=np.sqrt(np.diag(np.linalg.inv(X.T@X))*s2); return b[1],se[1]
for g in (0.0,0.1):
    s=fg+(1-fg)*10**(g*(x-med)); yt=s*y; Rt=R*nu(y)/(s*nu(yt)); v=np.log10(r1.formb(yt,Rt))
    for n,k in (("all",fg>-1),("fg>0.5",fg>0.5),("fg>0.7",fg>0.7)):
        a,b=fit([x],v,k); c,e=fit([x,T],v,k)
        print(f"g={g} {n:7s} n={k.sum():3d}  SB only {a:+.3f}+-{b:.3f}   SB with T {c:+.3f}+-{e:.3f}   corr(SB,T) {np.corrcoef(x[k],T[k])[0,1]:+.2f}")
