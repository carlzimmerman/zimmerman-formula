"""PART-067: what the boost modes of a framid give, and the nearest finish."""
import math
c=2.99792458e8; G=6.6743e-11; END="Adopts nothing. kappa = 1/2 FITTED; not theory closed."
print("A. Boost theorem on one-particle states, eq. (4.4) and (4.6) of 2001.06024, h=1, c=1")
print("   order parameter V (frame):  2 T00(p) V(p)/p ;  order parameter T0i:  T0i = (E/p) T00, so 2 T00 T0i/p")
def modes(M1,cL,p):
    E=cL*p
    T=M1*math.sqrt(E/2)*p            # <0|T00|p>, from T00 = Lambda + M1^2 div(eta_dot)
    V=1/(M1*math.sqrt(2*E))          # <0|V|p>, from V = eta
    return 2*T*V/p, 2*T*(E/p)*T/p
for M1 in (1.,30.,1000.):
    for p in (1e-2,1e-4):
        a,b=modes(M1,0.4,p); print(f"   M1={M1:7.1f} p={p:.0e}: frame sum {a:.6f} (must be 1)   T0i sum {b:.3e} (tends to rho+p = 0)")
print("   M1 drops out of the first and the second goes to 0 for every M1: neither knows rho_DE.")
print("B. Nearest finish: OWN-042 alone, inertia = rho_DE put in by hand, wave speed = v_b")
vb=900e3; x=vb/c
print(f"   v_b/c = {x:.6f}, (c/v_b)^2 = {1/x**2:.4e}")
for E in (0.,0.5,1.,2.):
    s=(1+E)**2/x**2; k=math.sqrt(4*math.pi/s)
    # second way: SI, any rho cancels
    rho=5.8e-27; a0=vb*math.sqrt(4*math.pi*G*rho)/(1+E); k2=a0/(c*math.sqrt(G*rho))
    print(f"   ambient E={E:3.1f}: s={s:.3e} kappa canonical {k:.5f} (SI way {k2:.5f}), alt {k/1.21:.5f}")
print(f"   speed asked for by kappa = 1/2 at E=0: {0.5/math.sqrt(4*math.pi):.4f} c = {0.5*c/math.sqrt(4*math.pi)/1e3:.0f} km/s; by 0.29: {0.29*c/math.sqrt(4*math.pi)/1e3:.0f} km/s")
print(END)
