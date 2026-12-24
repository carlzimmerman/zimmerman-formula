"""SELF-039: first non-round instability of a uniform fluid ball in a universe with vacuum energy.  G = R = rho = 1."""
import numpy as np
from scipy.integrate import quad
print("1. Surface waves: omega^2 = (4 pi G/3) l [ rho (2l-2)/(2l+1) - 2 rho_L ]  -> zero at rho_L/rho = (l-1)/(2l+1)")
for l in range(1, 7):
    print(f"   l={l}: rho_L/rho = {(l-1)/(2*l+1):.4f}")
print("   the ball as a whole lets go (surface pull zero) at rho_L/rho = 0.5000")
M = 4*np.pi/3


def grav(e):   # half axes exp(e), exp(-e/2), exp(-e/2): volume kept
    a2 = np.exp(2*e); b2 = np.exp(-e)

    def f(t):
        s = (t/(1-t))**2
        return 2*t/(1-t)**3/(np.sqrt(a2+s)*(b2+s))
    return -0.3*M*M*quad(f, 0, 1, epsabs=1e-13, epsrel=1e-13)[0]


size = lambda e: M/5*(np.exp(2*e)+2*np.exp(-e))
h = 0.02
d2 = lambda f: (-f(2*h)+16*f(h)-30*f(0)+16*f(-h)-f(-2*h))/(12*h*h)
crit = d2(grav)/(4*np.pi/3*d2(size))
print("2. Second way, energy of an ellipsoid of fixed volume: the ball stops being the least energy at")
print(f"   rho_L/rho = {crit:.5f};  check: self-energy of ball {grav(0):.6f}, exact {-0.6*M*M:.6f}")
sh = (4*np.pi/3*crit*size(0))/abs(grav(0))
print(f"   vacuum energy over binding there: {sh:.4f}   (spin case, from memory: T/|W| = 0.1375)")
print("3. Surface pull there: g = (4 pi G/3)(rho - 2 rho_L) R")
print(f"   g/(4 pi G rho_L R) = {(4*np.pi/3)*(1-2*crit)/(4*np.pi*crit):.4f}")
print("4. kappa if a0 is that pull, for different sizes R")


def out(n, k):
    print(f"   {n:20s} kappa = {k:.3f} canonical / {k/1.21:.3f} alt")


out("R = c^2/a0", np.sqrt(4*np.pi))
out("R = c/H_L", 1.5*np.sqrt(8*np.pi/3))
out("R = 0.01 c^2/a0", np.sqrt(4*np.pi*.01))
print(f"   kappa = 1/2 needs R = {0.25/(4*np.pi):.4f} c^2/a0, that is one part in {16*np.pi:.1f}")
for n, a0 in (("canonical", 9.36e-11), ("alt", 1.131e-10)):
    R = 0.25/(4*np.pi)*2.998e8**2/a0
    print(f"   = {R/3.0857e22:.0f} Mpc ({n})")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
