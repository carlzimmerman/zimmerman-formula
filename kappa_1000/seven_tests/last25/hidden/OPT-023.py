"""OPT-023: can the push's energy be 'information gained' in the Duncan / I-MMSE sense?  Energy unit a0^2/(4 pi G)."""
import numpy as np
from scipy.integrate import quad
W = lambda E: np.log1p(E)-E/(1+E)
g = np.logspace(-3, 3, 2001)
print("1. Error m = 2 dI/d(snr) must be positive at zero and never rise.")
for n, snr in (("snr = E = g/a0", g), ("snr = D", g/(1+g)), ("snr = D^2", (g/(1+g))**2), ("snr = E^2", g**2)):
    m = 2*np.gradient(W(g), snr)[2:-2]
    print(f"   {n:15s} m(small)={m[0]:.4f}  rises somewhere: {bool(np.any(np.diff(m) > 1e-5*m[:-1]))}")
print("2. snr = E^2: m = 1/(1+E)^2. Is there a real signal with it? Gaussian signal whose modes have power 1/t, spread as")
print("   n(t) = 2 sqrt(t)/(pi (1+t)^2)")
n = lambda u: 4*u*u/(np.pi*(1+u*u)**2)             # t = u^2


def Q(f):
    o = dict(epsabs=1e-11, epsrel=1e-11, limit=400)
    return quad(f, 0, 1, **o)[0]+quad(lambda v: f(1/v)/v**2, 0, 1, **o)[0]


print(f"   number of modes = {Q(n):.6f}, total power = {Q(lambda u: n(u)/u**2):.6f}")
for E in (0.1, 1., 10.):
    m = Q(lambda u: n(u)/(u*u+E*E)); I = 0.5*Q(lambda u: n(u)*np.log1p(E*E/u**2))
    print(f"   E={E:5.1f}  error {m:.6f} (wanted {1/(1+E)**2:.6f})   information {I:.6f} (W = {W(E):.6f})")
print("3. Error at zero load, three readings, noise time = signal time")
for n_, s in (("the error itself, 1", 1.), ("half the error, as in Duncan's formula", .5)):
    k = np.sqrt(4*np.pi/s)
    print(f"   {n_:42s} s={s:.1f}  kappa = {k:.3f} canonical / {k/1.21:.3f} alt")
print("   error times snr (Duncan's running sum, 2W): s=0, no vacuum energy at all")
for E in (1e-1, 1e-2, 1e-3):
    print(f"      E={E:.3f}: error energy 2W = {2*W(E):.3e}")
print("4. With signal time T and noise time tau: s = T/tau or T/(2 tau).")
print(f"   kappa = 1/2 needs T/tau = {16*np.pi:.1f} or {32*np.pi:.1f}")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
