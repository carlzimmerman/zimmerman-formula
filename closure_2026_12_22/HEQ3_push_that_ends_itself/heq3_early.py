#!/usr/bin/env python3
"""HEQ3 Q4 and the kick of Q2. The cold part's own pull in the young universe from a linear spectrum, against the pull where the push lets go and against a0, where the push equation has no answer.
    python3 -B heq3_early.py -> heq3_early.out.   Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

OUT, BAD = [], 0
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10)
G, MPC, H, OM, S8, NS, OB = 6.6743e-11, 3.0856776e22, .674, .315, .81, .965, .315 / 6.41
H0 = 1e5 * H / MPC


def P(s=""):
    OUT.append(str(s))
    print(s, flush=True)


def ck(ok, s):
    global BAD
    BAD += not ok
    P(("PASS " if ok else "FAIL ") + s)


def T(k):
    """Eisenstein and Hu 1998, no wiggles; k in h/Mpc"""
    om, ob = OM * H * H, OB * H * H
    s = 44.5 * np.log(9.83 / om) / np.sqrt(1 + 10 * ob ** .75)
    al = 1 - .328 * np.log(431 * om) * ob / om + .38 * np.log(22.3 * om) * (ob / om) ** 2
    ga = OM * H * (al + (1 - al) / (1 + (.43 * k * H * s) ** 4))
    q = k * (2.7255 / 2.7) ** 2 / ga
    L = np.log(2 * np.e + 1.8 * q)
    return L / (L + (14.2 + 731 / (1 + 62.5 * q)) * q * q)


k = np.logspace(-5, 3, 40001)
dl = np.log(k[1] / k[0])
x = 8 * k
W = 3 * (np.sin(x) - x * np.cos(x)) / x ** 3
raw = k ** NS * T(k) ** 2
AMP = S8 ** 2 / ((raw * W * W * k ** 3).sum() * dl / (2 * np.pi ** 2))
PK = AMP * raw
disp = np.sqrt((PK * k).sum() * dl / (2 * np.pi ** 2))  # three-dimensional, Mpc/h


def D(z):
    a = 1 / (1 + z)
    f = lambda a: quad(lambda b: (b / (OM + (1 - OM) * b ** 3)) ** 1.5, 0, a)[0] * np.sqrt(OM / a ** 3 + 1 - OM)
    return f(a) / f(1.)


def pull(z, R=0.):
    """typical pull (three-dimensional rms) of the cold part's own unevenness, m/s^2; R: smoothed over R Mpc/h"""
    y = np.maximum(k * R, 1e-9)
    w = 3 * (np.sin(y) - y * np.cos(y)) / y ** 3 if R else 1.
    d = np.sqrt((PK * k * w ** 2).sum() * dl / (2 * np.pi ** 2)) / H * MPC
    rho = OM * 3 * H0 ** 2 / (8 * np.pi * G) * (1 + z) ** 3 * 5.41 / 6.41
    return 4 * np.pi * G * rho / (1 + z) * D(z) * d


pE = lambda E: E * E / (1 + E) - E + np.log1p(E)
P("HEQ3 Q4. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
P(f"displacement today {disp:.2f} Mpc/h in three dimensions, {disp / np.sqrt(3):.2f} in one; matter {OM}, h {H}, sigma8 {S8}")
ck(abs(disp / np.sqrt(3) / 6. - 1) < .1, "the one-dimensional displacement is the usual 6 Mpc/h within 10 per cent")
ck(abs(D(0) - 1) < 1e-9 and abs(D(1100) * 1101 / 1.28 - 1) < .02, f"growth: D(z)(1 + z) early = {D(1100) * 1101:.3f}")
word = {}
for f, a0 in A0.items():
    P(f"\n{f}: push lets go below E0 a0; typical own pull of the cold part over a0 and over the let-go pull D0 = E0/(1 + E0)")
    P("z | pull, m/s^2 | over a0 | over let-go pull at cost 7.834e-4 (E0 0.0407) | at cost 1e-2 (E0 0.156)")
    for z in (0, 1, 2, 3, 5, 10, 30, 100, 300, 1100):
        g = pull(z)
        r = [g / a0 / (E / (1 + E)) for E in (brentq(lambda E: pE(E) - b, 1e-9, 9) for b in (7.834e-4, 1e-2))]
        P(f"{z:5d} | {g:.2e} | {g / a0:7.3f} | {r[0]:7.2f} | {r[1]:6.2f}")
        if z == 10:
            word[f] = "ON WHEN IT MUST BE OFF" if r[0] > 1 else "QUIET EARLY"
    zs = brentq(lambda z: pull(z) / a0 - 1, 1, 1100)
    P(f"the typical pull passes a0, where the push equation has no answer, above redshift {zs:.0f}; smoothed over 8 Mpc/h above {brentq(lambda z: pull(z, 8.) / a0 - 1, 1, 1100):.0f}")
    P(f"to be quiet at redshift 1100 the push would have to let go only at {pull(1100) / a0:.0f} a0, which is past every galaxy")
P("\nKick that starts the push from zero (Q2): xi must reach b a0^2/(4 pi G rho); given as a speed, sqrt(2 xi)")
for f, a0 in A0.items():
    s = []
    for n, d in (("cosmic mean today", 1.), ("200 times the critical density, the edge of a halo", 200 / OM), ("1e4 times the mean, inside a halo", 1e4), ("cosmic mean at redshift 10", 11. ** 3), ("cosmic mean at redshift 1100", 1101. ** 3)):
        rho = OM * 3 * H0 ** 2 / (8 * np.pi * G) * 5.41 / 6.41 * d
        s.append(f"{n} {np.sqrt(2 * 7.834e-4 * a0 ** 2 / (4 * np.pi * G * rho)) / 1e3:.3g} km/s")
    P(f"  {f}: " + "; ".join(s))
P("")
for f in A0:
    P(f"WORD Q4, {f}: {word[f]}")
P(f"checks failed: {BAD or 'none'}. Radiation is left out; before redshift 3400 it slows the growth, so earlier pulls are not given")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "heq3_early.out"), "w").write("\n".join(OUT) + "\n")
