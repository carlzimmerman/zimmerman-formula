#!/usr/bin/env python3
"""R1 review test: does the SBeff slope survive a stellar M/L trend in gas-dominated galaxies? Info only; no gate word."""
import os, sys, json, importlib.util
import numpy as np
sys.argv[1:] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "r1_robustness.py")]
spec=importlib.util.spec_from_file_location("r1",sys.argv[1]); r1=importlib.util.module_from_spec(spec); spec.loader.exec_module(r1)
d=json.load(open(r1.DATA)); rows=[r for r in d["canonical"] if r["set"]=="SPARC"]; m=r1.parse_master()
y=np.array([r["yN"] for r in rows]); R=np.array([r["R"] for r in rows]); fg=np.array([r["fg"] for r in rows])
x=np.log10([m[r["name"]]["SBeff"] for r in rows]); med=np.median(x)
nu=lambda y:(1+np.sqrt(1+4/y))/2
subs=[("all",fg>-1),("fg>0.5",fg>0.5),("fg>0.7",fg>0.7),("fg<=0.5",fg<=0.5)]
def sl(v,k): s,se,_,_=r1.ols(x[k],v[k]); return s,se
print("n:", {n:int(k.sum()) for n,k in subs})
print("\nNULL (law exact; true stellar M/L = assumed x (SB/med)^g; gas untouched)")
for g in (0.05,0.1,0.2):
    s=fg+(1-fg)*10**(g*(x-med)); Robs=s*nu(s*y)/nu(y); v=np.log10(r1.formb(y,Robs))
    print(f" g={g:.2f}: "+"  ".join(f"{n} {sl(v,k)[0]:+.3f}" for n,k in subs))
print("\nDATA, corrected for the M/L trend (stellar part only)")
out={}
for g in (0.0,0.05,0.1,0.2):
    s=fg+(1-fg)*10**(g*(x-med)); yt=s*y; Rt=R*nu(y)/(s*nu(yt)); v=np.log10(r1.formb(yt,Rt))
    row={n:sl(v,k) for n,k in subs}; out[g]=row
    print(f" g={g:.2f}: "+"  ".join(f"{n} {a:+.3f}+-{b:.3f}" for n,(a,b) in row.items()))
print("\ncorr(logSB, fg) %.2f; median fg in fg>0.5: %.2f" % (np.corrcoef(x,fg)[0,1], np.median(fg[fg>0.5])))
# gas-dominated: does stellar-only correction even matter? z of slope at g=0.1
a,b=out[0.1]["fg>0.5"]; print("fg>0.5 slope after g=0.1 correction: %.3f +- %.3f (z %.1f)" % (a,b,a/b))
# gas-scale systematic: HI->gas factor scale k on gas part (1.33 assumed) varying with SB? uniform k:
for k in (0.8,1.2):
    s=fg*k+(1-fg); Robs=s*nu(s*y)/nu(y); v=np.log10(r1.formb(y,Robs)); print(f"NULL uniform gas-mass factor {k}: fg>0.5 slope {sl(v,fg>0.5)[0]:+.3f}")
print("\nNULL gas-mass factor trending with SB, k = (SB/med)^-d (more unseen gas in low-SB):")
for dd in (0.05,0.1,0.2,0.3):
    s=fg*10**(-dd*(x-med))+(1-fg); Robs=s*nu(s*y)/nu(y); v=np.log10(r1.formb(y,Robs))
    print(f" d={dd:.2f}: fg>0.5 {sl(v,fg>0.5)[0]:+.3f}  fg>0.7 {sl(v,fg>0.7)[0]:+.3f}  all {sl(v,fg>-1)[0]:+.3f}  (gas factor spread over SB range x{10**(dd*(x.max()-x.min())):.1f})")
print("logSB range in fg>0.5: %.2f dex" % (x[fg>0.5].max()-x[fg>0.5].min()))
