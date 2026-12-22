"""Blind repeat, part A: rings of a thin exponential disc under an outside pull that changes with time (AQUAL).
Units a0 = R_d = 1, G M = q. Static matrices from fem.py (SYN15 repeat); dynamics and checks written here."""
import os, sys, json
for k in ("OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OPENBLAS_NUM_THREADS"): os.environ[k]="1"
import numpy as np, scipy.linalg as la
here=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,os.path.join(here,"../../../closure_2026_12_21/SYN_joins_and_outside_equations/SYN15_law_alone_bends/repeat"))
sys.dont_write_bytecode=True
import fem
from scipy.interpolate import BSpline
A0=9.3603e-11; KPC=3.0856775814913673e19; GYR=3.15576e16
def basis(R,Rb,nk,k=3):
    t=np.r_[[0]*k,np.linspace(0,Rb,nk+1),[Rb]*k]; nb=len(t)-k-1; R=np.asarray(R,float)
    r=np.minimum(R.ravel(),Rb*(1-1e-12)); return BSpline.design_matrix(r,t,k).toarray().T.reshape((nb,)+R.shape)
def system(l,Rb,nk):
    """S (stiffness), M (mass matrix), P (outside push on the rings, mean pull 1), one = load of a uniform fall"""
    l.bend(Rb,nk); m=l.m; B=basis(m.R,Rb,nk); W=(m.w*l.rho).ravel(); F=B.reshape(len(B),-1)
    M=(F*W)@F.T; pz=(-m.grad(l.push)[1]).ravel(); P=F@(W*pz); one=F@W
    return (l.S+l.S.T)/2,M,P,one
def analyse(S,M,P,one,Rb,nk,Rs=(1,2,3,5),Ts=(.1,.25,.5,1,2),Rd=3.):
    w,V=la.eigh(S,M); at=lambda R:basis(np.atleast_1d(np.asarray(R,float)),Rb,nk)
    n0=np.argmin(np.abs(w)); keep=[i for i in range(len(w)) if i!=n0]
    c=V.T@(P-one)                       # modal load, frame that falls with the mean pull
    U=at(np.r_[0.,Rs]).T@V; dU=U[1:]-U[0]
    Z=(dU[:,keep]*c[keep]/w[keep]).sum(1); d3=at([3.])[:,0]@V-at([0.])[:,0]@V; Z3=(d3[keep]*c[keep]/w[keep]).sum()
    s0=A0/(Rd*KPC)                      # a0/R_d in 1/s^2
    g=lambda T:(d3[keep]*c[keep]/(w[keep]+1/((T*GYR)**2*s0))).sum()/Z3
    return dict(rigid=float(w[n0]),om2=w[keep][:5],Z=Z,growth=np.array([g(T) for T in Ts]),w=w[keep],V=V[:,keep],c=c[keep],d3=d3[keep],Z3=Z3,g=g,s0=s0)
if __name__=="__main__":
    np.set_printoptions(precision=5,suppress=True,linewidth=150)
    for q in (0.3,1.4,7.5):
        for nR,nz in ((60,56),(90,80)):
            l=fem.disc_case(q,.1,nR,nz); print("q",q,"mesh",nR,nz,"push at 0,1,2,3,5,8:",np.array(fem.pushprof(l,[0.01,1,2,3,5,8])),flush=True)
            for Rb,nk in ((6,12),(8,16),(10,16),(10,30),(14,28)) if nR==90 else ((10,16),):
                S,M,P,one=system(l,Rb,nk); a=analyse(S,M,P,one,Rb,nk)
                print("  Rb %g nk %d rigid %.1e load balance %.1e | Z(1,2,3,5) %s | om2 %s | growth %s"%(Rb,nk,a['rigid'],(P-one).sum(),a['Z'],a['om2'],a['growth']),flush=True)
