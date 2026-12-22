"""SHO40: the same laws in the separately written fit of lane R1 (R1_independent/r1_fit.py: likelihood in ln V, own mass model and enclosed masses, mass-to-light marginalised on a grid). The tipped cloud enters through this lane's tables.
s40_second.py SETS [noise=second] [lin=1]"""
import os,sys,json; a=sys.argv[1:]; SETS=a[0]; OPT=dict(x.split("=") for x in a[1:]); import s40_core as C; C.guard(SETS); R=os.path.join(C.L,"R1_independent"); sys.path.insert(0,R); os.chdir(R)
import numpy as np; _k=sys.argv; sys.argv=[sys.argv[0]]; import r1_fit as Q
from r1_field import load
_c=Q.curves; tb={}
def table(n):
    if n not in tb: f=os.path.join(C.H,"cache",n+".npz"); tb[n]=np.load(f)["tipped"] if os.path.exists(f) else None
    return tb[n]
def curves(g,o):
    out,h=_c(g,o); n=g["nm"]; t=table(n); R_=g["R"]; hasb=np.any(g["vb"]!=0); mb=(Q.MB if hasb else np.zeros(1))[None,:,None]; ud=.5*10**Q.MD[:,None,None]; ub=.7*10**mb
    gN=np.maximum((ud*g["vd"]+ub*g["vb"]+g["vg"]+Q.Z[n+"|d"])/R_,1e-4*Q.U)[:,:,None]; a_=Q.A0[:,None]*Q.U; t=g["T"]*Q.LN if t is None else t; v=Q.nu(gN/a_)*gN*np.exp(Q.tab(t)); s2=Q.Z[n+"|s2"]; out["tipped"]=.5*np.log(np.maximum(v*R_+s2,.1*v*R_)); return out,h
Q.curves=curves; G=load(tuple(SETS)); LAW=["round","action","settle","tipped"]; print(f"SECOND FIT, sets {SETS}, options {OPT}, {len(G)} galaxies"); J={}
for lab,sel in Q.SEL.items():
    X=[(g["nm"],Q.like(g,sel,LAW,OPT)) for g in G if Q.K.masks(g)[sel].any()]; X=[x for x in X if x[1]]; N=[x[0] for x in X]; S={q:np.array([x[1][0][q] for x in X]) for q in LAW}
    for t,ia in (("a0 free",None),("a0 can",Q.FT[0]),("a0 alt",Q.FT[1])):
        f=lambda p,q:(lambda u:f"{u[0]:+6.1f} = {u[1]:+.1f} e ({u[2]:+6.1f}, {u[3]*len(N):.0f}/{len(N)})")(Q.gain(S[p],S[q],ia)); z=Q.size(S["tipped"],ia,nb=300); J[f"{lab}|{t}"]=dict(D=float(Q.gain(S["settle"],S["tipped"],ia)[0]),G=float(Q.gain(S["round"],S["tipped"],ia)[0]))
        print(f"  {lab+', '+t:20s} {len(N)} gal {sum(x[1][1] for x in X)} pts | tipped over settling {f('settle','tipped')} | tipped over round {f('round','tipped')} | tipped over action {f('action','tipped')} | settling over round {f('round','settle')} | leftover T {z[0]:+.2f} +- {z[1]:.2f}, own {z[2]:+.2f} +- {z[3]:.2f}",flush=True)
json.dump(J,open(os.path.join(C.H,"parts","second_"+SETS+"".join("_"+k+v for k,v in OPT.items())+".json"),"w"))
