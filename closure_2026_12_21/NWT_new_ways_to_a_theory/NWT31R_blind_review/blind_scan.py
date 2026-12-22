#!/usr/bin/env python3
"""NWT31R step 1, blind: the two arms over s and concentration (own small grid), lump cut at R200 or carried on to 4 R200. Li et al. read at z 0.3 and 0.1.
nice -n 10 python3 -B blind_scan.py -> blind_scan.json / .out. Information only; footings never pooled."""
from rlib import *; import rhot as Hc
K=KRR(); L=LI(); R={}; OUT=[]
def P(s): print(s,flush=True); OUT.append(s)
SS=(.5,.6,.7,.8,.9,1.,1.1,1.2,1.4,1.6,2.)
for arm,f in (("max","canonical"),("max","alt"),("bc","canonical"),("bc","alt")):
    for out in (None,4.):
        T=[]
        for cf in (.67,.8,1.):
            for s in SS:
                F=lambda z:(lambda Mb,r:total(arm,f,Mb,np.maximum(r,1e-6),z,s=s,cf=cf,out=out)); k=K.chi2(sum(K.parts(FEET.index(f),F(.3)))); l3=L.chi2(sum(L.parts(F(.3)))); l1=L.chi2(sum(L.parts(F(.1)))); g=sparc(arm,f,s=s,cf=cf,out=out); x=Hc.xcop(arm,f,s=s,cf=cf); gr=Hc.groups(arm,f,s=s,cf=cf)[0]; T.append((s,cf,g,k,l3,l1,x,gr))
        R[f"{arm}|{f}|{out}"]=T; T=np.array(T); ok=(T[:,2]<=.066)&(T[:,4]<=30.58)&(abs(T[:,6])<=.05)&(abs(T[:,7])<=.107); ok1=ok&(T[:,5]<=30.58)
        P(f"{arm:4s} {f:9s} {'cut at R200' if out is None else 'on to 4 R200'}: settings passing G10a, Li (z 0.3), X-COP and groups together: {ok.sum()} of {len(T)}, with Li at z 0.1 as well {ok1.sum()}"+(f"; best KRR among the first {T[ok,3].min():.0f} at s, c {T[ok][T[ok,3].argmin(),:2]}" if ok.any() else ""))
        for nm,c in (("G10a",2),("KRR",3),("Li z 0.3",4),("Li z 0.1",5)): j=T[:,c].argmin(); P(f"      least {nm:8s} {T[j,c]:8.4f} at s {T[j,0]}, c x {T[j,1]}  (there G10a {T[j,2]:.4f}, KRR {T[j,3]:.0f}, Li {T[j,4]:.0f} / {T[j,5]:.0f}, X-COP {T[j,6]:+.3f}, groups {T[j,7]:+.3f})")
json.dump(R,open(os.path.join(HERE,"blind_scan.json"),"w")); open(os.path.join(HERE,"blind_scan.out"),"w").write("\n".join(OUT)+"\n")
