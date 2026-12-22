#!/usr/bin/env python3
"""NWT31R step 1, blind. nice -n 10 python3 -B blind.py -> blind.out / blind.json. Information only; footings never pooled."""
from rlib import *
import sys, time
OUT=[]; R={}
def P(s=""): print(s,flush=True); OUT.append(str(s))
P("NWT31R blind numbers. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
P("s = 1, concentration 0.8 of Duffy, lump cut at R200, contraction by Cautun et al.'s formula as written in CANDIDATES.md unless said")
def shares(p):
    L,N,H_,Q=p; o=[]
    for j in (4,9,13): t=sum(x[30+j] for x in p); o.append((L[30+j]/t,(N[30+j]+Q[30+j])/t,H_[30+j]/t))
    return o
t=time.time(); K=KRR(); L=LI()
P(f"control: SPARC law alone {sparc('law','canonical'):.4f} / {sparc('law','alt'):.4f} (0.0541 / 0.0537)")
for arm in ("max","bc","law"):
    for q,f in enumerate(FEET):
        for con,out in ((("C20",None),(None,None),("C20",4.)) if arm!="law" else ((None,None),)):
            g=sparc(arm,f,con=con,out=out); fz=lambda z:(lambda Mb,r:total(arm,f,Mb,np.maximum(r,1e-6),z,con=con,out=out))
            p=K.parts(q,fz(.3)); k=K.chi2(sum(p)); a,b=L.parts(fz(.3)); li=L.chi2(a+b); lv=L.level(a+b); a1,b1=L.parts(fz(.1)); l1=L.chi2(a1+b1)
            R[f"{arm}|{f}|{con}|{out}"]=dict(g10a=g,krr=k,li=li,li_z01=l1,level=lv); P(f"{arm:5s} {f:9s} contraction {con}, {'cut at R200' if out is None else 'on to 4 R200'}: G10a {g:.4f}  KRR {k:.1f} (line 73.68)  Li chi2 {li:.1f} (30.58), data/model at 0.5-1.1 Mpc {lv[0]:.2f} +- {lv[1]:.2f}; at z 0.1 {l1:.1f}; KRR parts lens/neighbours/host at 0.3, 1, 2.4 Mpc: "+" ".join("/".join(f"{x:.2f}" for x in v) for v in shares(p)))
P(""); P("Where does the stronger pull come from the law? share of radii between 1 and 3000 kpc (even in ln r), z 0.3, point baryons, s 1, c 0.8, contracted")
rr=np.geomspace(1,3000,400)
for f in FEET:
    for lgm in (8.,9.,10.,10.5,11.,11.5):
        Mb=10**lgm; A=law(Mb,rr,f); B=Mb+cold(Mb,rr,.3); w=B>A; P(f"  {f:9s} lg M_b {lgm}: lump side "+(f"{rr[w][0]:.0f} to {rr[w][-1]:.0f} kpc, at most {np.max(B/A):.2f} times the law's mass" if w.any() else "nowhere"))
json.dump(R,open(os.path.join(HERE,"blind.json"),"w"),indent=1); open(os.path.join(HERE,"blind.out"),"w").write("\n".join(OUT)+"\n")
