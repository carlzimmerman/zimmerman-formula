"""Question 2 (slow motion), 4 and 6: small numbers."""
import numpy as np
from s2_halo import *
kp3=MSUN/KPC**3; rc,rs=3e6*kp3,1e6*kp3; g4=4*np.pi*G
print("slow limit of the patch, w2 in s^-2 (compare s1_count.out, last two numbers): push + pull, two cold fluids")
for E in (0.3,10.):
    for th in (0,1,45,89,90):
        t=np.radians(th); D=float(Dof(E)); K=float(dD(E))*np.cos(t)**2+D/E*np.sin(t)**2
        M=np.array([[g4*rc*(1/K-1),-g4*rs],[-g4*rc,-g4*rs]]); print("  E",E,"angle",th,["%.5e"%v for v in sorted(np.linalg.eigvals(M))])
print("static law: new a0 E(D) = g exactly; RFM3 a0 E(D) = g (1+y). y at centre, and law residue of g_N = g^2/(a0+g) - eps g with g=a0E:")
for n,a0 in FOOT.items():
    h=Halo(a0); r=np.geomspace(1e-3,h.r0,200001); E=h.E(r); y=np.trapz(E,r)*h.acc
    print("  ",n,"y(0)-y(r0) = %.3e"%y, " at 10 kpc %.3e"%(np.trapz(np.where(r>10,E,0),r)*h.acc))
    # clock at small lam: L where lam k^2 = 2 a0^2 E D
    print("   lam at which push and lam hold the clock equally, k=pi/r0, E=0.3: %.2e"%(2*h.acc**2*0.3*float(Dof(0.3))/(np.pi/h.r0)**2))
    # state change in the inner halo: K' lam/(8 pi G) = Y X_r ; X_r = (dM_c/dt)/(4 pi r^2) -> slope v ~ K r
    M=1e10*MSUN; R=10*KPC; t=0.1*R/3e5
    print("   net 1e10 Msun changes state within 10 kpc in 0.1 r/s (s=300 km/s, %.2e yr): slope of slices about %.1e/lam"%(t/YR,2*G*M*y/c**3/t))
print("push's own speed across flux at lam=0, sqrt(D E'/E):",[(E,round(float(np.sqrt(Dof(E)/E/dD(E))),3)) for E in (1e-4,.01,.05,.0799,.0805,.3,1,10,100,1000)])
print("least over E of D E'/E:",min(float(Dof(E)/E/dD(E)) for E in np.geomspace(1e-5,1e6,20001)))
print("calm charge against its own weight, across flux needs D/E<1: fails for E below %.4f"%(D0/(1-EPS)))
