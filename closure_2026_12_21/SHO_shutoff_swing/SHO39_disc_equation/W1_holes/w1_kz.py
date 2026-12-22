"""W1: vertical pull of an exponential disc and round balls for the companion family, against the action's field. python3 w1_kz.py > w1_kz.out"""
import numpy as np, w1_lib as W, s39_ideal as I
S=W.S; A0=I.A0; Rd=3.
EQ=[("quasi-linear",W.comp5(1.))]+[(f"companion geo {t:.2f}",W.comp5(t,"geo")) for t in (.5,2/3,.75)]+[("axis k=1",W.axis(1.))]
def kz(g,P,R,z):
    fr,tr,rt,ft=W.comps(g,P); t=g.tf[1:-1]; q=rt*np.cos(t)-ft*np.sin(t); r=np.hypot(R,z); th=np.arctan2(R,z); i=np.interp(np.log(r),g.xc,np.arange(g.nr)); k=int(i); u=i-k
    f=lambda v:np.interp(th,t,v)
    return (1-u)*f(q[k])+u*f(q[k+1])
print("vertical pull divided by Newton's, disc of thickness 0.1 lengths, at height 0.3 lengths; columns R = 1, 2, 3, 5 lengths")
for y0 in (.3,3.):
    M=y0*A0*Rd**2/S.G; g,m=I.disc("exp",Rd,.1*Rd,M,nr=240,nt=96); PN=g.newton(m)
    row=lambda P:" ".join(f"{kz(g,P,R*Rd,.3*Rd)/kz(g,PN,R*Rd,.3*Rd):.2f}" for R in (1,2,3,5))
    print(f" GM/Rd2a0 = {y0}: action      ",row(g.aqual(m,A0)[0]))
    for n,e in EQ: print(f"   {n:22s}",row(e(g,m,A0)),flush=True)
print("round ball (Plummer, b = 1 kpc): ln g/g_round at r/b = .3 .5 1 2 4 10 30, low and middle acceleration")
for y0 in (.01,1.):
    b=1.; M=y0*A0*b*b/S.G; g=S.Grid(.01,600,240,48); m=g.mass(lambda R,z:3*M/4/np.pi/b**3*(1+(R*R+z*z)/b**2)**-2.5); r=np.array([.3,.5,1,2,4,10,30]); gN=g.gplane(g.newton(m),r)
    for n,e in EQ[:-1]:
        P=e(g,m,A0); print(f"   {y0} {n:22s}"," ".join(f"{q:+.3f}" for q in np.log(g.gplane(P,r)/(S.nu_s(gN/A0)*gN))),flush=True)
