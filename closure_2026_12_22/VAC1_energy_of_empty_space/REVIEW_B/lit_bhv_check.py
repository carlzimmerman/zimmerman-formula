#!/usr/bin/env python3
"""Reviewer B, routes LIT and BHV: numbers redone without the routes' programs.
MUTATE=1 leaves the factor 1/(16 pi^2) out, as the paper's printed number does; the check must then fail (exit 1)."""
import os, sys
import numpy as np
from math import pi, sqrt, log, exp
MUT = os.environ.get("MUTATE") == "1"
bad = []
def chk(n, ok, v=""):
    print(("PASS " if ok else "FAIL ")+n, v)
    if not ok: bad.append(n)
c, G, hb, eV, Mpc = 2.99792458e8, 6.6743e-11, 1.054571817e-34, 1.602176634e-19, 3.0856776e22
H0 = 67.4e3/Mpc; rc = 3*H0**2/(8*pi*G); rD = .685*rc; HL = H0*sqrt(.685)
GeV4 = 1e36*eV**4/(hb*c)**3                       # J/m^3
obs = rD*c*c/GeV4; EP = sqrt(hb*c**5/G)/eV/1e9
print("A. 2507.22096. Planck energy %.4e GeV, measured vacuum energy %.2e GeV^4" % (EP, obs))
full = EP**4; val = full/(1 if MUT else 16*pi**2)
print("  E^4 = %.3e; E^4/(16 pi^2) = %.3e; printed 2.0e76; mass density of E^4: %.3e kg/m^3 (printed 5.15e96)" % (full, full/(16*pi**2), full*GeV4/c**2))
chk("the stated formula gives 1.4e74, not 2.0e76", abs(val/1.41e74-1) < .02, "%.3e" % val)
for N in (1.8e123, 1.30e41**3): print("  N %.2e: corrected/measured %.5f (short by %.0f); as printed %.2f; with 16 gluon states short by %.0f" % (N, full/(16*pi**2)/N/obs, obs*N*16*pi**2/full, 2.0e76/N/obs, obs*N*pi**2/full))
print("  reduced Planck energy instead: E^4 = %.2e, with the factor %.2e: that does not give the printed number either" % (full/(8*pi)**2, full/(8*pi)**2/(16*pi**2)))
print("B. QCD vacuum energy")
def ratio(L, cH): s = cH*(L*1e6)**3; Hb = 8*pi*s/(3*(EP*1e9)**2); return s*Hb/(obs*1e36)
for L in (75.6, 100, 200, 332): print("  Lambda %5.1f MeV: ratio at c_H .01, .02, .05: %.3g %.3g %.3g; c_H needed for the measured size %.2e" % (L, ratio(L,.01), ratio(L,.02), ratio(L,.05), .02/sqrt(ratio(L,.02))))
chk("size goes as the sixth power of the scale", abs(ratio(200,.01)/ratio(100,.01)-64) < 1e-6)
print("C. QCD, one term for both. Sheet mass sigma = rho/H, so H = 8 pi G sigma/3. If a0 = q G sigma then kappa = q sqrt(3/(8 pi)): c_H and Lambda drop out")
s = rD/HL
for n, q in (("G sigma", 1), ("2 pi G sigma, pull of a sheet", 2*pi), ("4 pi G sigma, see D", 4*pi)):
    k = q*G*s*c/(c*sqrt(G*rD)); print("  a0 = %-32s kappa %.4f canonical (%+.1f errors of LCK3)" % (n, k, (k-.456)/.053)); chk("closed form", abs(k/(q*sqrt(3/(8*pi)))-1) < 1e-9)
print("  kappa 1/2 needs q = %.4f, 0.456 needs %.4f" % (.5/sqrt(3/(8*pi)), .456/sqrt(3/(8*pi))))
print("D. the same term near a galaxy: rate H -> sqrt(H^2 + g^2/c^2), energy density = sigma c^2 times that rate, added to the field's Lagrangian -g^2/(8 pi G)")
for sign, n in ((1, "sign of the QCD idea (energy grows with the rate)"), (-1, "opposite sign")):
    mu = lambda y: 1+sign*1.5/np.sqrt(1+y*y)
    print("  %s: b/g at g/(cH) = .01, 1, 10, 100: %s" % (n, np.round(mu(np.array([.01, 1, 10, 100.])), 3)), "| extra pull in strong fields %+.2f cH" % (-sign*1.5))
print("  first: gravity gets weaker, no flat curves. second: b/g < 0 below g = %.3f cH, unstable; its size would be kappa %.2f" % (sqrt(1.5**2-1), 1.5*sqrt(8*pi/3)))
print("E. black holes: ordinary matter left, against redshift (fast bursts look to z about 1)")
def md(z): return .015*(1+z)**2.7/(1+((1+z)/2.9)**5.6)
def sfr(z, slow): return 2*md(z) if slow and z <= 4 else (2*md(4.)*((1+z)/5)**-.87 if slow else md(z))
h = .7; r70 = 2.775e11*h*h; Ob = .0224/h**2; H70 = 100*h*1e3/Mpc*3.15576e7
def run(X, slow, zmax=20., n=40000):
    a = np.linspace(1/(1+zmax), 1, n); B = Ob; V = 0.; out = []
    for i in range(n-1):
        z = 1/a[i]-1; E = sqrt((B+.2449)*a[i]**-3+8.5e-5*a[i]**-4+V); J = X*sfr(z, slow)*(a[i+1]-a[i])/(a[i]*H70*E*r70)
        out.append((z, B/Ob, V)); B -= J; V += J*a[i]**-3
    out.append((0, B/Ob, V)); return np.array(out)
for slow, X in ((True, .979), (False, 4.036)):
    o = run(X, slow); z, b = o[::-1, 0], o[::-1, 1]; g = np.linspace(0, 1, 200); w = (1+g)/np.sqrt(.315*(1+g)**3+.685)
    left = np.interp(g, z, b); m = np.trapz(left*w, g)/np.trapz(w, g) if hasattr(np, "trapz") else np.trapezoid(left*w, g)/np.trapezoid(w, g)
    print("  %s: dark share %.3f, left today %.3f, at z .5 %.3f, z 1 %.3f; mean as the bursts weigh it to z = 1: %.3f, so %.1f errors of 0.131 below 1.116" % ("slow " if slow else "steep", o[-1,2], b[0], np.interp(.5, z, b), np.interp(1, z, b), m, (1.116-m)/.131))
print("  least ordinary matter needed if all holes are born at one redshift: share .685/(1+z)^3 of critical")
for zb in (2, 3, 5, 10, 20): print("    z %2d: %.3g per cent of ordinary matter, %.1e Msun/Mpc^3" % (zb, 100*.685/(1+zb)**3/Ob, .685*r70/(1+zb)**3))
print("RESULT", bad or "all checks pass"); sys.exit(bool(bad))
