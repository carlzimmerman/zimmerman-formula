"""Blind repeat, parts A and C, with the ring check of Phi against a difference of U."""
from rp_core import *
from scipy.integrate import quad
from scipy.special import j1
print("A. one mass")
for k in (1,0):
    m=0
    for w in np.logspace(-4,4,81):
        r=w**-.5; s,ls=sgrid(r,r); C=coeff(s,1+0*s,0*s,0*s,k,1.,1.); m=max(m,abs(pull(r,0,s,ls,C)[0][0]/extra(w,1.)-1))
    print(f" k={k}: largest relative error of the extra pull {m:.2e};  E(1e-3,1,1e3) = "+" ".join(f"{v:.6e}" for v in E(np.array([1e-3,1,1e3]),k)[0]))
# disc
x,wx=np.polynomial.legendre.leggauss(16)
ed=np.concatenate([[0],np.geomspace(1e-4,60,160)]); Rq=(ed[1:,None]+ed[:-1,None])/2+np.diff(ed)[:,None]/2*x; wR=(np.diff(ed)[:,None]/2*wx).ravel(); Rq=Rq.ravel()
def mom(s,prof,h):
    zq=Rq*h; pz=2*np.exp(-Rq)/(2*h)*wR*h; er=np.exp(-Rq**2/2/s[:,None]); ez=np.exp(-zq**2/2/s[:,None]); m=TP*Rq*prof(Rq)*wR
    A0,A2=er@m,er@(m*Rq**2); Z0,Z2=ez@pz,ez@(pz*zq**2); return A0*Z0,A2/A0,Z2/Z0
H=.15
def newt(R,S0): return TP*S0*quad(lambda q:q*j1(q*R)/(1+q*q)**1.5/(1+q*H),0,400,limit=2000,epsabs=1e-12)[0]
RR=[.25,.5,1,2,3,5]; s,ls=sgrid(.25,1.); W,r2,z2=mom(s,lambda R:np.exp(-R),H)
print("C. exponential disc: log10(V/V_round) at R =",RR)
for k in (1,0):
    for y0 in (.03,1,10):
        S0=y0/np.pi; C=coeff(s,W*S0,r2,z2,k,1.,1.); gx=pull(RR,0,s,ls,C)[0]; gN=np.array([newt(R,S0) for R in RR])
        print(f" k={k} y0={y0:<5g}"," ".join(f"{v:+.4f}" for v in .5*np.log10((gN+gx)/law(gN,1.))),"  min a,b",f"{C['a'].min():.3f} {C['b'].min():.3f}")
# ring check: dU for a thin added ring of mass m at (R,z), full recomputation
print("check: (U(+m)-U(-m))/2m against Phi, ring at (R,z)")
for k in (1,0):
    S0=1/np.pi; C=coeff(s,W*S0,r2,z2,k,1.,1.)
    for R,z in ((1.,0.),(2.,.5),(.7,1.)):
        U=[]
        for m in (1e-4,-1e-4):
            e=np.exp(-(R*R+z*z)/2/s); w=W*S0+m*e; U.append(energy(s,ls,w,(W*S0*r2+m*e*R*R)/w,(W*S0*z2+m*e*z*z)/w,k,1.,1.))
        print(f" k={k} ({R},{z}) {(U[0]-U[1])/2e-4:.8f} {pot(R,z,s,ls,C):.8f}")
