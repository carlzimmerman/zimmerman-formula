"""Symbolic stationary identities and a finite-width coefficient on four native rows."""
from pathlib import Path
import math
import sympy as sp


def equal(actual, expected, name):
    if sp.factor(sp.together(actual - expected)) != 0:
        raise ArithmeticError(name)
    print(name + " residual = 0")


# Mixed-index diagonal stress in the static Killing frame on the tilted branch.
r, th = sp.symbols("r theta", positive=True)
N, B, e, d = (sp.Function(symbol)(r) for symbol in ("N", "B", "e", "d"))
g = (-N**2, B**2, r**2, r**2 * sp.sin(th)**2)
mixed = (-e, -e, d-e, d-e)
cov_div_r = sp.diff(mixed[1], r) + sum(
    sp.diff(gi, r) / (2 * gi) * (mixed[1] - ti) for gi, ti in zip(g, mixed))
equal(cov_div_r, -sp.diff(e, r) - 2*d/r, "radial stress conservation")

# For x=K|P|/a0, dimensionless d-2W vanishes at x=0. Its derivative is positive.
x = sp.symbols("x", positive=True)
w = -x - sp.log(1 - x)
gap = x * sp.diff(w, x) - 2*w
equal(sp.diff(gap, x), x**2/(1-x)**2, "Legendre inequality derivative")

# Exact mu_K=0 sourced annulus with outward P. Signs reverse for P<0.
rstar, a0, K, q, C0 = sp.symbols("rstar a0 K q C0", positive=True)
kC = a0 * rstar**2
xr = (rstar/r)**2
W = a0**2 * w.subs(x, xr) / K
anisotropy = a0**2 * (x*sp.diff(w,x)).subs(x,xr) / K
inv_Q = C0 + kC * sp.log((r-rstar)/(r+rstar)) / (2*q*rstar)
equal(q * sp.diff(inv_Q, r), kC/(r**2-rstar**2), "tilted polarization equation")
equal(sp.diff(W,r), -2*anisotropy/r, "tilted solution radial stress")
u = sp.symbols("u", positive=True)
rho_NFW = 1/(u*(1+u)**2)
equal(-u*sp.diff(rho_NFW,u)/rho_NFW, 1+2*u/(1+u), "NFW energy slope")
rho_law = 1/(u*sp.sqrt(1+u**2))
equal(-u*sp.diff(rho_law,u)/rho_law, 1+u**2/(1+u**2), "uncapped law energy slope")

# Bound coefficient g_pol/(2 c^2 mu^2) in kpc. g_pol derives from nominal
# spherical point-source law at each already-verified mass and physical radius.
G, c = 6.67430e-11, 299792458.0
msun, kpc = 1.98892e30, 3.0856775814913673e19
acc = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
native = Path(__file__).resolve().parents[1] / "junction/verification/stdout.txt"
print("foot     log10_Mb     slope_in    width coefficient (kpc) at three mu_K values (/Mpc)")
print("                                       capped KiDS         forest            early FRW")
for line in native.read_text().splitlines():
    words = line.split()
    if not words or words[0] not in acc:
        continue
    foot, log_mass, radius_kpc = words[0], float(words[1]), float(words[2])
    radius = radius_kpc*kpc
    mb = 10**log_mass * msun
    rM = math.sqrt(G*mb/acc[foot])
    # Positive expression for M_c/M_b = sqrt(1/4+(r/rM)^2)-1/2.
    xc = (radius/rM)**2
    mpol = mb * xc / (math.sqrt(0.25+xc) + 0.5)
    gpol = G*mpol/radius**2
    mu_values = (1.0 if foot == "canonical" else 0.77, 17., 8.89e6)
    coeff = [gpol / (2*c**2*(mu/(1000*kpc))**2*kpc) for mu in mu_values]
    slope = 1+xc/(xc+0.25)
    print(f"{foot:9s} {log_mass:9.6f} {slope:10.7f} " + " ".join(f"{v:16.6e}" for v in coeff))
