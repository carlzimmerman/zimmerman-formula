import os; os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from scipy.optimize import brentq
pi=np.pi
print("three-loop factor 64 pi^3 = %.1f ; (4 pi)^3 = %.1f ; square = %.4g = (16 pi^2)^3 = %.4g"%(64*pi**3,(4*pi)**3,(64*pi**3)**2,(16*pi**2)**3))
k=lambda s:np.sqrt(4*pi/s)
print("rho = c L^4 (c not given by the premise). kappa for four readings of 'field energy reaches the cutoff', canonical / alt")
for c in (1.,1/(16*pi**2),1/(64*pi**2)):
    print("  c=%.5f  E^2/2=L^4: %.3f / %.3f   E^2=L^4: %.3f / %.3f"%(c,k(c/2),k(c/2)/1.21,k(c),k(c)/1.21))
print("  kappa in 0.29..0.83 needs c between %.1f and %.1f (first reading); kappa=1/2 needs c=%.1f"%(8*pi/.83**2,8*pi/.29**2,8*pi/.25))
rho4=2.24e-3; M=2.435e18*1e9; mpc=1.973e-7/3.0857e22
print("third reading, g E = L^2: s = c g^2, kappa = %.3f/(g sqrt c). Weak push equal to gravity gives g = m_c/(sqrt2 M):"%k(1))
for mc in (rho4,1e9,1e27):
    g=mc/np.sqrt(2)/M; mA=g**3*rho4/(64*pi**3)
    print("  charge mass %.3g eV: g=%.3g, carrier mass at equality %.3g eV, range %.3g Mpc, kappa(c=1)=%.3g"%(mc,g,mA,mpc/mA,k(g*g)))
print("fourth reading, E^2 = (m/g)^4: s = c (64 pi^3/g^2)^4; kappa=1/2 at c=1 needs g = %.3f"%np.sqrt(64*pi**3/(4*pi/.25)**.25))
print("cancelling: E and rho rewritten through m = g^3 L/(64 pi^3)")
for g,m in ((.1,1.),(1.,.01),(1e-3,7.)):
    L=64*pi**3*m/g**3; E2=2*L**4; print("  g=%g m=%g: s = %.6f"%(g,m,L**4/E2))
print("bend: flux d (units a0/4piG) and push e. Law e=d/(1-d). Unitary completion, L=e^2/2+b e^4, b>0: d=e+4b e^3")
for d in (.05,.1,.2,.4,.8):
    b=.25; e=brentq(lambda x:x+4*b*x**3-d,0,2)
    q=4*b*d; e2=2/np.sqrt(3*4*b)*np.sinh(np.arcsinh(1.5*d*np.sqrt(3*4*b))/3)
    print("  d=%.2f  law e/d=%.4f   b>0: e/d=%.4f (closed form %.4f)"%(d,1/(1-d),e/d,e2/d))
print("\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.")
