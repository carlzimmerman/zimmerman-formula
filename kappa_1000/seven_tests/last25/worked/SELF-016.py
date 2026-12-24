"""SELF-016: does the push stop an inflow at a universal dimensionless flux?"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
np.seterr(all="ignore")
END="Adopts nothing. kappa = 1/2 FITTED; not theory closed."
# shell of calm charge, x=r/sqrt(G Mc/a0), D=1/x^2, b=Mb/Mc: x''=-b/x^2+1/(x^2(x^2-1))
print("b=Mb/Mc   rest: D   turn-back from far: D closed / D integrated")
def closed(b): return brentq(lambda x:x*np.arctanh(1/x)-1-b,1+1e-14,1e6)
for b in (.01,.05,1/5.41,1,3):
    xe=np.sqrt(1+1/b); De=1/xe**2; xc=closed(b)
    X0=400.; v0=-np.sqrt(2*((b+1)/X0-np.arctanh(1/X0)))
    ev=lambda t,y:y[1]; ev.terminal=True; ev.direction=1
    s=solve_ivp(lambda t,y:[y[1],-b/y[0]**2+1/(y[0]**2*(y[0]**2-1))],[0,1e7],[X0,v0],events=ev,rtol=1e-11,atol=1e-13)
    g=b/xe**2+De; print(f" {b:6.3f}   {De:.5f}   {1/xc**2:.5f} / {1/s.y[0,-1]**2:.5f}    law kept to 1e-12: {abs(g*g/(1+g)-b/xe**2)<1e-12}")
print("no mass flow enters. Dimensionless flux phi^2 = 4 pi^2 c^3 D^2/(G Mdot) at r=c^2/a0, for D at rest with b=1/5.41:")
D=1/(1+5.41); c,G=2.998e8,6.674e-11; Ms=1.989e30; yr=3.156e7
for m in (1e-2,1,1e2,1e4): print(f"  Mdot {m:8.0e} Msun/yr: phi = {np.sqrt(4*np.pi**2*c**3*D*D/(G*m*Ms/yr)):.3e}")
K=np.sqrt(8*np.pi/3)
print("forcing phi at r=c^2/a0 anyway, D=1 (its cap):")
for ph,n in ((50,"50, Gaussian units"),(50/np.sqrt(4*np.pi),"the same in Heaviside-Lorentz units, 14.1")):
    q1=ph**2/(4*np.pi**2); q2=(3*ph**2/(8*np.pi**2))**(1/3)
    print(f"  phi {n}: Mdot=H c^4/(G a0): q {q1:.2f} kappa {K*q1:.1f}/{K*q1/1.21:.1f};  Mdot=3H rho_DE volume: q {q2:.2f} kappa {K*q2:.2f}/{K*q2/1.21:.2f}")
q=.5/K; print(f"kappa=1/2 with phi=50, D=1 asks Mdot = {q*4*np.pi**2/2500:.2e} H c^4/(G a0)")
print(END)
