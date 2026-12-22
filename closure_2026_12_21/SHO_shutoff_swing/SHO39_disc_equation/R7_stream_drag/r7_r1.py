"""R7 step 6: the tipped cloud in the separately written fit of lane R1 (R1_independent/r1_fit.py: likelihood in ln V or in V, own mass model, mass-to-light marginalised). The tipped cloud's tables come from the finite-volume solver (r7_solver.py) or the ring sums.
r7_r1.py SETS NAME [noise=second] [lin=1] [plus=0]    NAME = name of the stored table (tip02). Refuses sets other than A unless ../../SHO40_tipped_cloud/FROZEN_CRITERIA.md is committed"""
import os,sys,subprocess; H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H); R=os.path.join(L,"R1_independent"); sys.dont_write_bytecode=True
a=sys.argv[1:]; SETS,NAME=a[0],a[1]; OPT=dict(x.split("=") for x in a[2:])
if SETS!="A":
    c=os.path.join(L,"..","SHO40_tipped_cloud","FROZEN_CRITERIA.md"); q=lambda *z:subprocess.run(["git","-C",os.path.dirname(c),*z],capture_output=True,text=True).stdout.strip()
    if not (os.path.exists(c) and q("log","-1","--format=%h","--",c) and not q("status","--porcelain","--",c)): sys.exit("refused: the criteria of SHO40 are not committed")
sys.argv=[sys.argv[0]]; sys.path.insert(0,R); os.chdir(R)
import numpy as np, r1_fit as Q
from r1_field import load
tb={}
def table(n):
    if n not in tb:
        f=os.path.join(L,"cache",f"eq_{NAME}_{n}.npz"); tb[n]=np.load(f)["t"] if os.path.exists(f) else None
    return tb[n]
_c=Q.curves
def curves(g,o):
    out,h=_c(g,o); t=table(g["nm"]); n=g["nm"]; R_=g["R"]; hasb=np.any(g["vb"]!=0); mb=(Q.MB if hasb else np.zeros(1))[None,:,None]; ud=.5*10**Q.MD[:,None,None]; ub=.7*10**mb
    gN=np.maximum((ud*g["vd"]+ub*g["vb"]+g["vg"]+Q.Z[n+"|d"])/R_,1e-4*Q.U)[:,:,None]; a_=Q.A0[:,None]*Q.U; T=g["T"]*Q.LN if t is None else np.where(np.isfinite(t),t,g["T"]*Q.LN); v=Q.nu(gN/a_)*gN*np.exp(Q.tab(np.where(np.isfinite(T),T,0))); s2=Q.Z[n+"|s2"]; out["belt"]=.5*np.log(np.maximum(v*R_+s2,.1*v*R_)); return out,h
Q.curves=curves; G=load(tuple(SETS)); LAW=["round","action","settle","belt"]; print(f"sets {SETS} table {NAME} options {OPT} galaxies {len(G)}")
for lab,sel in Q.SEL.items():
    X=[(g["nm"],Q.like(g,sel,LAW,OPT)) for g in G if Q.K.masks(g)[sel].any()]; X=[x for x in X if x[1]]; N=[x[0] for x in X]; S={q:np.array([x[1][0][q] for x in X]) for q in LAW}; print(f"\n== {lab}: {len(N)} galaxies, {sum(x[1][1] for x in X)} points")
    for t,ia in (("a0 free",None),("canonical",Q.FT[0]),("alternative",Q.FT[1])):
        u=Q.gain(S["round"],S["settle"],ia); v=Q.gain(S["round"],S["belt"],ia); w=Q.gain(S["settle"],S["belt"],ia); y=Q.gain(S["action"],S["belt"],ia); z=Q.size(S["belt"],ia)
        print(f"  {t:11s} settling over round {u[0]:+6.1f} ={u[1]:+.1f} e | tipped over round {v[0]:+6.1f} ={v[1]:+.1f} e, w/o 3 best {v[2]:+6.1f}, share {v[3]:.2f} | tipped over settling {w[0]:+6.1f} ={w[1]:+.1f} e, w/o 3 {w[2]:+6.1f} | tipped over action {y[0]:+6.1f} ={y[1]:+.1f} e, w/o 3 {y[2]:+6.1f} | leftover {z[0]:+.2f}+-{z[1]:.2f} own {z[2]:+.2f}+-{z[3]:.2f}"+(f" | a0 {Q.A0[S['belt'][:,:,Q.I0].sum(0).argmin()]:.2f} best over settling "+" ".join(N[i] for i in w[4]) if ia is None else ""),flush=True)
