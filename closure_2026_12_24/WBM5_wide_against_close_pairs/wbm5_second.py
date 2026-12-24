#!/usr/bin/env python3
"""WBM5, a second program for the main ratio, written by the checker without the lane's code (only the loader of the star tables is shared), and two looks at colour. After the word was read; no vote.
  python3 -B wbm5_second.py     -> wbm5_second.out (by redirect).  Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode=True
import numpy as np, os; from scipy.spatial import cKDTree; from scipy.optimize import linprog
R=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..",".."))+"/"; sys.path.insert(0,R+"closure_2026_12_23/WBJ4_hidden_share_from_motion_changes"); import wbj4 as C4
z=np.load(R+"_external_data/wbm_shared/pairs.npz"); A0={"can":9.3603e-11,"alt":1.1303e-10}; rng=np.random.default_rng(5)
def load(s):
    g=lambda k:z[f"{s}_main|{k}"]; S=np.load(os.path.join(C4.W.EXT[s],"stage_A.npz")); sid=S["source_id"]; o=np.argsort(sid)
    f=lambda c: np.stack([S[c][o[np.searchsorted(sid[o],g("source_id"+t))]].astype(float) for t in "12"],1)
    d=g("d_pc"); G=f("phot_g_mean_mag"); C=f("bp_rp"); MG=G-5*np.log10(d/10)[:,None]; i=np.argsort(MG,1); MG=np.take_along_axis(MG,i,1); C=np.take_along_axis(C,i,1)
    M=g("M1_msun")+g("M2_msun"); s_=g("sep_kAU"); u=g("v_perp_kms")/(29.7847*np.sqrt(M/(s_*1e3))); gN=6.6743e-11*M*1.98892e30/(s_*1e3*1.495978707e11)**2
    e=np.log(np.sqrt((f("pmra_error")**2+f("pmdec_error")**2).sum(1)/2)); return dict(MG=MG,C=C,d=d,u=u,gN=gN,e=e,ru=f("ruwe").max(1),s=s_,M=M,ok=np.isfinite(C).all(1))
P={s:load(s) for s in "UR"}
# running middle colour at each brightness, both samples together, my own track
mg=np.concatenate([P[s]["MG"].ravel() for s in "UR"]); cc=np.concatenate([P[s]["C"].ravel() for s in "UR"]); k=np.isfinite(cc); o=np.argsort(mg[k]); a,b=mg[k][o],cc[k][o]; n=301; ce=np.arange(150,len(a)-150,40); tr=np.array([np.median(b[i-150:i+151]) for i in ce])
for s in "UR": P[s]["x"]=P[s]["C"]-np.interp(P[s]["MG"],a[ce],tr)
def ratio(p,w,q,cols,unit,wt=None):
    X=np.concatenate([p["MG"]/.3,(p["d"]/unit)[:,None],(p["e"]/.15)[:,None],(p["ru"]/.1)[:,None]]+([p["C"]/.1] if cols else []),1); A,B=np.flatnonzero(w&p["ok"]),np.flatnonzero(q&p["ok"]); D,j=cKDTree(X[B]).query(X[A],k=3); g=D<3; K=g.any(1); return A[K],B[j[K]],(g/np.maximum(g.sum(1),1)[:,None])[K]
def wmed(x,w): i=np.argsort(x); c=np.cumsum(w[i]); return x[i][np.searchsorted(c,c[-1]/2)]
for f,a0 in A0.items():
    for cols in (True,False):
        out=[]
        for s,unit in (("U",30),("R",50)):
            p=P[s]; w,q=p["gN"]<a0,p["gN"]>4*a0; A,B,W=ratio(p,w,q,cols,unit); L=np.log(wmed(p["u"][A],np.ones(len(A)))/wmed(p["u"][B].ravel(),W.ravel())); bs=[]
            for _ in range(300): ra,rb=rng.exponential(size=len(A)),rng.exponential(size=len(p["u"])); bs.append(np.log(wmed(p["u"][A],ra)/wmed(p["u"][B].ravel(),(W*ra[:,None]*rb[B]).ravel())))
            out.append((L,np.std(bs)))
        l,e=np.array(out).T; h=1/e**2; print(f,"with colours   " if cols else "without colours",f"near {l[0]:+.3f}+-{e[0]:.3f} far {l[1]:+.3f}+-{e[1]:.3f} together {(l*h).sum()/h.sum():+.3f} +- {h.sum()**-.5:.3f}")
# strong pairs only: middle speed by colour excess at given brightness
print("\nstrong-pull pairs (g > 4 a0 canonical): middle scaled speed over that of the 201 nearest in both brightnesses, by redness (colour excess : speed)")
for s in "UR":
    p=P[s]; m=(p["gN"]>4*A0["can"])&p["ok"]; u=p["u"][m]; x=p["x"][m]; mg=p["MG"][m]
    t=cKDTree(mg/.3); _,j=t.query(mg/.3,k=201); base=np.array([np.median(u[i]) for i in j]); r=u/base
    for nm,y in (("brighter star",x[:,0]),("fainter star",x[:,1]),("both added",x.sum(1)),("difference",x[:,1]-x[:,0])):
        q=np.quantile(y,[0,.1,.3,.5,.7,.9,1]); print(" ",s,f"{nm:14s}"," ".join(f"{y[(y>=a)&(y<=b)].mean():+.3f}:{np.median(r[(y>=a)&(y<=b)]):.3f}+-{1.25*r[(y>=a)&(y<=b)].std()/np.sqrt(((y>=a)&(y<=b)).sum()):.3f}" for a,b in zip(q[:-1],q[1:])))
    w=(p["gN"]<A0["can"])&p["ok"]; print("   mean colour excess (bright, faint): weak",p["x"][w].mean(0).round(4),"strong",p["x"][m].mean(0).round(4),"  widths",p["x"][w].std(0).round(3),p["x"][m].std(0).round(3))
print()
def run(P,f,a0,cols,sel):
    out=[]
    for s,unit in (("U",30),("R",50)):
        p=P[s]; k=sel(p); w,q=(p["gN"]<a0)&k,(p["gN"]>4*a0)&k; A,B,W=ratio(p,w,q,cols,unit); L=np.log(wmed(p["u"][A],np.ones(len(A)))/wmed(p["u"][B].ravel(),W.ravel())); bs=[]
        for _ in range(200): ra,rb=rng.exponential(size=len(A)),rng.exponential(size=len(p["u"])); bs.append(np.log(wmed(p["u"][A],ra)/wmed(p["u"][B].ravel(),(W*ra[:,None]*rb[B]).ravel())))
        out.append((L,np.std(bs),len(A),len(np.unique(B[W>0]))))
    l,e,n,m=np.array(out).T; h=1/e**2; return f"near {l[0]:+.3f}+-{e[0]:.3f} far {l[1]:+.3f}+-{e[1]:.3f} together {(l*h).sum()/h.sum():+.3f} +- {h.sum()**-.5:.3f}  weak {n.astype(int)} partners {m.astype(int)}"
print("Newton's skies want +0.017 / +0.021, the law's +0.101 / +0.118")
for lim in (9,.3,.15,.1,.07):
    for f,a0 in A0.items():
        for cols in (True,False): print(f"colour within {lim}",f,"colours matched" if cols else "not matched   ",run(P,f,a0,cols,lambda p:(abs(p["x"])<lim).all(1)&p["ok"]))
for s in "UR":
    p=P[s]; w,q=(p["gN"]<A0["can"])&p["ok"],(p["gN"]>4*A0["can"])&p["ok"]
    for cols in (True,False):
        A,B,W=ratio(p,w,q,cols,30 if s=="U" else 50); W=W/W.sum(); t=p["x"][B]; print(s,"colours matched" if cols else "not matched   ","share with a star redder than 0.1: weak",round((p["x"][A]>.1).any(1).mean(),3),"partners",round(((t>.1).any(2)*W).sum(),3),"| bluer than -0.1: weak",round((p["x"][A]<-.1).any(1).mean(),3),"partners",round(((t<-.1).any(2)*W).sum(),3))
