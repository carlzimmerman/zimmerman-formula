"""OWN-088: slope eps = w_b/c and the energy of the push where carried flux equals the cap.  Unit a0^2/(4 pi G)."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
c = 299792.458; G = 6.674e-11
W = lambda E, e: np.log1p(E)-E/(1+E)+e*E*E/2


def line(n, s):
    k = np.sqrt(4*np.pi/s)
    print(f"   {n:42s} s={s:8.2f}  kappa = {k:.4f} canonical / {k/1.21:.4f} alt")


e = 900/c
print(f"1. w_b/c = {e:.6f}; the page's eps = 0.003")
E1 = 1/e
q = quad(lambda E: E*(1/(1+E)**2+e), 0, E1, epsabs=1e-10, epsrel=1e-12, limit=400)[0]
print(f"   W at E = c/w_b = {E1:.1f}: closed form {W(E1, e):.4f}, quadrature {q:.4f}")
print("2. Readings")
line("carried flux = 1 (E = c/w_b)", W(E1, e))
line("both parts equal (E = c/w_b - 1)", W(E1-1, e))
line("cap part only, no carried part", W(E1, 0))
line("the other energy, D E - W", (E1/(1+E1)+1)*E1-W(E1, e))
D0 = .0741
line("with the threshold D0 = 0.0741", W(E1, e)-W(D0/(1-D0), 0))
print("3. The breaking speed sets the number: s ~ c/(2 w_b), kappa ~ sqrt(8 pi w_b/c)")
print(f"   short form at 900 km/s: {np.sqrt(8*np.pi*e):.4f}")
for w in (300, 900, 2700):
    line(f"w_b = {w} km/s", W(c/w, w/c))
w = brentq(lambda w: W(c/w, w/c)-16*np.pi, 500, 9000)
print(f"   kappa = 1/2 needs w_b = {w:.0f} km/s (eps = {w/c:.4f})")
print("4. Is E = c/w_b the most a state can bear? Pull round 4.3e6 Msun (Galactic centre, mass from memory)")
for n, a0 in (("canonical", 9.36e-11), ("alt", 1.131e-10)):
    r = np.sqrt(G*4.3e6*1.989e30/(a0*E1))/3.0857e16
    print(f"   {n:9s}: passed inside r = {r:.2f} pc; at 0.1 pc E = {E1*(r/.1)**2:.2e}")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
