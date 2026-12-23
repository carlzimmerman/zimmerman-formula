#!/usr/bin/env python3
"""BLQ1 question 2: the numbers of the blind systems put on real scales. By hand formulas, no simulation.
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import math
from scipy.optimize import brentq
G = 4.30091e-6; Y = 14.1; fb = 1 / 6.4                   # kpc (km/s)^2 / Msun; 13.8 Gyr in kpc/(km/s)
lam = (fb + math.sqrt(fb * fb + 4 * fb * (1 - fb))) / 2; print(f"growth with one free push for all: t^{(-1/3 + math.sqrt(1/9 + 8 * lam / 3)) / 2:.3f} in place of t^0.667; pairs keep {1 - (5.4/6.4)**2:.3f} of their pull")
print(f"other lump's push under 20 per cent beyond {brentq(lambda x: 5.4/6.4*(1+x)*math.exp(-x)-.2, 1, 9):.2f} L")
for lab, a in (("canonical", 9.3603e-11 * 3.0857e13), ("alt", 1.1312e-10 * 3.0857e13)):
    for M in (2e10, 1e11):
        kap = 3 * 4 * math.pi * 5.88 * G * G * M * 1.0   # alpha = kap/(4 pi G r V^2) = 3 at the rim r = 5.88 V^2/a, V^4 = G M a
        N = lambda V: kap * a * a * Y / (4 * math.pi * G * 5.88 ** 2 * V ** 5)
        bul = 1.4e9 * kap / 3000 ** 4; lmc = 220 ** 2 / (4 * G * 50) * kap / 320 ** 4
        print(f"{lab:9s} lining-up strong enough at the rim of {M:.0e} Msun: Bullet {bul:.4f} encounters, Clouds through the Milky Way {lmc:.2f}, one encounter in 13.8 Gyr at the rim at V = {brentq(lambda V: N(V)-1, 10, 5000):.0f} km/s (rule 6 by hand: {668.5 if lab=='canonical' else 807.9})")
