"""how large the extra pull is in real mass models: shift of ln V per unit strength at the middle node, by R/Rd bin (median, rms), rough and smoothed; no speeds used"""
import warnings; warnings.filterwarnings("ignore")
import e2_lib as L, e2_basis as B, numpy as np, os, s39_try as Y, s39_fit as F
E=[0,.5,1,1.5,2,3,4,6,9]
for k in (0,1,2,3):
    for w in ("basis","smooth"):
        r=[];s=[];g=[]
        for n in F.names("A"):
            p=os.path.join(B.CA,f"E2{w}_{n}.npz")
            if not os.path.exists(p): continue
            z=np.load(p); x=F.NM[n]; u=Y.C.used(x); r+=list((x["R"]/x["Rd"])[u]); s+=list((z["x"][k,2,2]/z["q"][2,2]/2)[u]); g+=[n]*u.sum()
        r,s=np.array(r),np.array(s); print(B.B[k],w," ".join(f"[{a}-{b}] {np.median(s[(r>=a)&(r<b)]):+.3f}/{np.sqrt(np.mean(s[(r>=a)&(r<b)]**2)):.2f}" for a,b in zip(E[:-1],E[1:])))
        if k==1: i=np.argsort(-abs(s))[:8]; print("    largest:",[(g[j],round(r[j],1),round(s[j],2)) for j in i])
