#!/usr/bin/env python3
"""CRD1, gates G8 (health), G9, G14, G10c's supply: short numbers for the calm-charge form. python3 -B crd1_rest.py
Information only; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import math, os, sys
import numpy as np
OUT, OK = [], []; EPS, LAM = .003, .001
def P(s=""): print(s); OUT.append(s)
def check(n, ok, t=""): OK.append(bool(ok)); P("  %s  %s%s" % ("PASS" if ok else "FAIL", n, ": " + t if t else ""))
E = np.geomspace(.0805, 100, 4000); D = E / (1 + E) + EPS * E; along = 1 / (1 / (1 + E) ** 2 + EPS); across = E / D; c = np.linspace(0, 1, 201)[:, None]
R = 1 / (c ** 2 / along + (1 - c ** 2) / across)                     # push over own pull for a small lump of calm charge, any direction to the flux
P("== G8, health ==")
P("  H1. In slices of the clock the action reads K_ij K^ij - (1 + lam) K^2 + R: gravity waves positive; lam = %g > 0 adds no wave (RFM3, C6). Every stream carries the energy of a mass m(1 + u) > 0." % LAM)
check("H2a a lump of calm charge at rest pushes harder than it pulls, pulls of 0.08 to 100 a0, every direction", R.min() > 1, "smallest push over pull %.3f, at %.2f a0" % (R.min(), E[np.unravel_index(R.argmin(), R.shape)[1]]))
check("H2b the energy of the push is convex (its potential has one answer)", bool((np.diff(D) > 0).all()))
f = np.linspace(.01, .99, 99)[:, None]; r = R.min(0)[None, :]; s2 = .5 * ((f * (1 - r) + 1 - f) + np.sqrt((f * (1 - r) + 1 - f) ** 2 + 4 * r * f * (1 - f)))      # calm share f of the matter, the rest ordinary and cold: largest growth rate squared over 4 pi G rho_all
check("H2c with ordinary matter beside it growth never exceeds that of plain cold matter, at any length", s2.max() <= 1 + 1e-9, "largest growth rate squared %.3f of 4 pi G rho" % s2.max())
a = np.linspace(1e-3, 6, 4000); g = 0.                                # two equal cold streams of calm charge crossing: 1 = (1/2)[1/(w - a)^2 + 1/(w + a)^2], w and a = k v/2 in units of the push's own frequency
for x in a:
    w2 = np.roots([1., -(2 * x * x + 1), x ** 4 - x * x]); g = max(g, *[math.sqrt(-z.real) if abs(z.imag) < 1e-12 and z.real < 0 else 0. for z in w2])
hi = R.max(0); P("  crossing calm streams tangle like beams of charge: at most %.3f of the push's own frequency, sqrt(4 pi G rho (push/pull - 1)); that is %.2f sqrt(4 pi G rho) at 1 a0, %.1f at worst (just above the threshold and at very strong pulls)" % (g, g * math.sqrt(np.interp(1., E, hi) - 1), g * math.sqrt(hi.max() - 1)))
check("H2d it is bounded and goes away at short lengths", g < .36 and np.isreal(np.roots([1., -(2 * 36 + 1), 6 ** 4 - 36])).all() and (np.roots([1., -(2 * 36 + 1), 6 ** 4 - 36]) > 0).all(), "largest %.4f, by hand 1/sqrt(8) = 0.3536" % g)
P("  H3. The push and the clock act at once along a slice of one global time: passes by Carl's rule of 26 September as form B does; read by light cones it fails.")
P("\n== G9, preferred frame =="); al, be = 0., 0.; a1 = -4 * (al - 2 * be); a2 = (al - 2 * be) / (2 - al) * (1 - (al - 2 * be) * (1 + be + 2 * LAM) / ((be + LAM) * (2 - al)))
check("a clock with a theta^2 term only (no a^2 and no shear term): alpha1 = alpha2 = 0 (Blas, Pujolas and Sibiryakov's formulas)", a1 == 0 and a2 == 0)
P("\n== G14, microwave background, at lam = %g ==" % LAM); dG, gr = 1 / (1 + 1.5 * LAM) - 1, .0061; x1, x2 = (dG / .01) ** 2, (2 * gr / .065) ** 2
P("  expansion: gravity's strength in the Friedmann equation %.2f per cent lower, against about 1 per cent that the microwave background can tell; growth %+.2f per cent, light lensed %+.1f per cent more, against 6.5" % (100 * dG, 100 * gr, 200 * gr)); check("change of chi-square below 0.5", x1 + x2 < .5, "%.3f; with the lensing map itself (2.5 per cent) %.2f" % (x1 + x2, x1 + (2 * gr / .025) ** 2)); P("  Nothing asks for a larger lam, and smaller ones change less. The touches take nothing before galaxies form: all charge at one place moves together.")
P("\n== G10c, AGC 114905: what cold mass its slow turning leaves room for =="); G, KPC, MS = 6.674e-11, 3.0857e19, 1.989e30; gN = G * 1.4e9 * MS / (10 * KPC) ** 2
for f_, a0, off in (("canonical", 9.3603e-11, -.719), ("alt", 1.1312e-10, -.758)): x = gN / a0; law = .5 * (x + math.sqrt(x * x + 4 * x)); ob = law * 10 ** off; P("  %-9s inside 10 kpc the law asks for %.1f times the ordinary mass, the measured speed leaves room for %.1f" % (f_, law / x - 1, ob / x - 1))
P("\nchecks: %d of %d pass" % (sum(OK), len(OK))); open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "crd1_rest.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if all(OK) else 1)
