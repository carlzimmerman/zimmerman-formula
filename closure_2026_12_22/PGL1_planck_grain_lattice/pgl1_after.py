"""PGL1, added after the criteria (no frozen word): one more idea that gives form B's law and a number together, why it fails, and two textbook strengths of solids.
Run: python3 pgl1_after.py. No measured a0 enters."""
import math, sys
from scipy.integrate import quad
pi = math.pi; c, G, hbar, kB, Mpc, Gyr = 2.99792458e8, 6.67430e-11, 1.054571817e-34, 1.380649e-23, 3.0856775815e22, 3.15576e16
H0 = 67.4e3 / Mpc; bad = []
def check(name, ok, info=""):
    if not ok: bad.append(name)
    print(f"  {'pass' if ok else 'FAIL'}  {name}{'   ' + info if info else ''}")
print("A. A body's own quantum tail in the heat of the horizon")
print("  Tail: a massive body's field falls off as exp(-m c z/hbar). Heat: being raised by z in a pull g costs m g z, weight exp(-m g z/(k T)). Average of the heat factor over the tail = 1/(1 + g/a0), a0 = c k T/hbar; the mass drops out.")
for f, om in (("canonical", 0.6847), ("alt", 1.0)):
    H = H0 * math.sqrt(om); rho = 3 * H * H / (8 * pi * G); T = hbar * H / (2 * pi * kB); a0 = c * kB * T / hbar; k = a0 / (c * math.sqrt(G * rho)); worst = 0
    for m in (9.109e-31, 1.6726e-27, 1.0):
        lam = hbar / (m * c)
        for x in (0.01, 0.3, 1, 3, 100):
            v = quad(lambda s: math.exp(-s) * math.exp(-m * x * a0 * lam * s / (kB * T)), 0, 60, epsabs=1e-12, points=[0.01, 0.1, 1])[0]; worst = max(worst, abs(v * (1 + x) - 1))
    check(f"[{f}] average = 1/(1 + g/a0) for an electron, a proton and a kilogram, g/a0 from 0.01 to 100", worst < 1e-8, f"worst {worst:.0e}")
    print(f"  [{f}] horizon heat T = {T:.2e} K: a0 = c H/(2 pi) = {a0:.3e} m/s^2, kappa = sqrt(2/(3 pi)) = {k:.4f}; with the tail's square {2*k:.4f}")
    print(f"     time: the energy at stake is hbar g/c; telling it apart takes at least c/(2 g) = {c/(2*a0)/Gyr:.0f} Gyr at g = a0. Nothing at this heat settles faster than hbar/(2 pi k T) = 1/H = {1/H/Gyr:.1f} Gyr (Maldacena, Shenker, Stanford 2016). The universe is 13.8 Gyr old, an orbit takes 0.2 to 1 Gyr")
    check(f"[{f}] too slow by the milder of the two limits", 1 / H > 13.8 * Gyr)
print("  Known price of the shape 1/(1 + x): an extra pull of a0 is left at strong pulls, which the planets exclude (K173, 4.7 orders); form B has a separate rule for that.\n")
print("B. Solids that give way (stiffness set equal to dark energy's energy density by hand; field energy g^2/(8 pi G) = elastic energy)")
for nm, r in (("simple cubic, slip step = layer spacing", 1.0), ("face-centred, 1/sqrt 2", 0.5**0.5), ("body-centred, sqrt(3/2)", 1.5**0.5)): print(f"  Frenkel's textbook strength, stiffness/(2 pi) x {r:.3f}, {nm}: kappa = {r/math.sqrt(pi):.3f}")
print("  Lindemann's melting rule, motion of 7 to 18 per cent of the spacing: kappa = sqrt(8 pi) x that = " + " to ".join(f"{math.sqrt(8*pi)*l:.2f}" for l in (0.07, 0.18)))
print("failed checks:", bad if bad else "none"); sys.exit(1 if bad else 0)
