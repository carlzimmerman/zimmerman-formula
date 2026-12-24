"""OWN-002: does 'energy never faster than light' put a floor under empty space?  Unit of energy density: a0^2/(4 pi G)."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
G = 6.674e-11; c = 2.998e8; Ms = 1.989e30; pc = 3.0857e16
FOOT = (("canonical", 9.36e-11), ("alt", 1.131e-10))
W = lambda E: np.log1p(E) - E/(1+E)
F = lambda E: E + 1 - 1/(1+E) - 2*np.log1p(E)          # P W' - 2 W
print("1. F = P W' - 2W: closed form against W by quadrature")
for E in (0.1, 1., 10., 100.):
    x = E/(1+E); Wq = quad(lambda t: t/(1-t), 0, x)[0]
    print(f"   E={E:6.1f}  D={x:.4f}  closed {F(E):.6e}  quadrature {x*E-2*Wq:.6e}   E^3/3 = {E**3/3:.2e}")
print("2. Largest load E_max = g_max/a0 needed for a given kappa (s = F/2 = 4 pi/kappa^2)")
for k in (0.29, 0.5, 0.83):
    s = 4*np.pi/k**2; E = brentq(lambda e: F(e)-2*s, 1e-3, 1e6)
    print(f"   kappa={k:.2f}  s={s:6.1f}  E_max={E:6.1f}  D_max={E/(1+E):.4f}")
print("3. With the slope eps = 0.003 kept (E/(1+E) + eps E = D) the left side still has no ceiling")
eps = 0.003
for E in (1e2, 1e3, 1e4, 1e5):
    D = E/(1+E) + eps*E; We = W(E) + eps*E*E/2
    print(f"   E={E:8.0f}  D={D:8.3f}  D E - 2W = {D*E-2*We:.4e}")
print("4. Settled calm charge round a point mass of 4.3e6 Msun (Galactic centre; mass from memory)")
for name, a0 in FOOT:
    for r in (10., 1., 0.1):
        gN = G*4.3e6*Ms/(r*pc)**2; g = (gN+np.sqrt(gN**2+4*a0*gN))/2; E = g/a0; s = F(E)/2
        print(f"   {name:9s} r={r:5.1f} pc  E={E:.3e}  V needed s={s:.3e}  -> kappa at most {np.sqrt(4*np.pi/s):.4f}")
print("5. Same states with the rest energy of the calm charge counted and V = 0: is F <= rho_c c^2 ?")


def ratio(M, b, r, a0):
    def gc(q):
        gN = G*M/(q+b)**2                    # Hernquist sphere; b = 0 is a point mass
        g = (gN+np.sqrt(gN**2+4*a0*gN))/2
        return a0*g/(a0+g), g
    h = 1e-4*r
    d = ((r+h)**2*gc(r+h)[0]-(r-h)**2*gc(r-h)[0])/(2*h)
    return F(gc(r)[1]/a0)/(d/r**2*c**2/a0**2)


for name, a0 in FOOT:
    a = max(ratio(4.3e6*Ms, 0, r*pc, a0) for r in np.logspace(-3, 2, 60))
    b = max(ratio(1e11*Ms, 3e3*pc, r*pc, a0) for r in np.logspace(0, 4.9, 60))
    print(f"   {name:9s} largest F/(rho_c c^2): point mass, 0.001 to 100 pc: {a:.2e};  galaxy 1e11 Msun, 1 pc to 79 kpc: {b:.2e}")
print(f"   algebra near the mass: ratio = GM/(2 c^2 r) = {G*4.3e6*Ms/c**2/pc/2/1e-3:.2e} at 0.001 pc")
print("6. A breaking speed gives E = w_b^2/(a0 r): it needs a radius. For kappa = 1/2:")
E = brentq(lambda e: F(e)-32*np.pi, 1, 1e4)
for name, a0 in FOOT:
    print(f"   {name:9s} r = {9e5**2/(a0*E)/pc/1e3:.2f} kpc")
print("   If streams falling on a point mass M head-on must stay below w_b, then r > 8 G M/w_b^2 and E < w_b^4/(64 G M a0):")
for name, a0 in FOOT:
    print(f"   {name:9s} M = 4.3e6 Msun: r > {8*G*4.3e6*Ms/9e5**2/pc:.2f} pc, E < {9e5**4/(64*G*4.3e6*Ms*a0):.2e};  kappa = 1/2 picks M = {9e5**4/(64*G*a0*E)/Ms:.1e} Msun")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
