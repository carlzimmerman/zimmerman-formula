#!/usr/bin/env python3
"""WILD: numbers of LOCK (9) and CELLS (10). Run: python3 -B wild.py [MUTATE]. Exit 1 when a check fails.
MUTATE replaces the mean slip rate sqrt(g^2-k^2) by g-k and the K^2 weight by K: checks must fail."""
import sys
from math import pi, sqrt, log, exp
MUT = "MUTATE" in sys.argv
C, G, HBAR, YR, KPC = 2.99792458e8, 6.6743e-11, 1.054571817e-34, 3.15576e7, 3.0856775814913673e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
MEAS = {"canonical": (0.456, 0.053), "alt": (0.377, 0.044)}
bad = 0
def check(name, ok):
    global bad; bad += (not ok); print(("ok   " if ok else "FAIL ") + name)
def simpson(f, a, b, n=4000):
    h = (b - a) / n
    return h / 3 * (f(a) + f(b) + sum((4 if i % 2 else 2) * f(a + i * h) for i in range(1, n)))
def err(k, f): m, s = MEAS[f]; return (k - m) / s

print("LOCK. unit s = 1 (width of the couplings times c)")
half = lambda k: sqrt(2 / pi) * exp(-k * k / 2)
expo = lambda k: exp(-k)
def gN(g, p):   # k = g sin t
    from math import sin, cos
    slip = (lambda t: g * (1 - sin(t))) if MUT else (lambda t: g * cos(t))
    return simpson(lambda t: p(g * sin(t)) * slip(t) * g * cos(t), 0, pi / 2)
for nm, p, want in (("half-normal", half, 4 / sqrt(2 * pi)), ("exponential", expo, 4 / pi)):
    a = 1e-4 ** 2 / gN(1e-4, p)
    print(f"  {nm}: a0/s = {a:.5f}, formula {want:.5f}"); check("deep law g^2/a0 with a0 = 4 s/(pi p(0))", abs(a / want - 1) < 3e-3)
    for rate, r in (("sqrt(4 pi G rho)", sqrt(4 * pi)), ("H = sqrt(8 pi G rho/3)", sqrt(8 * pi / 3))):
        k = want * r
        print(f"    s = {rate}: kappa {k:.4f}  errors " + " ".join(f"{f} {err(k, f):+.1f}" for f in A0))
ah = 4 / sqrt(2 * pi)
print("  shape against form B at equal a0, g_N/(form B g_N):", " ".join(f"x={x}: {gN(x * ah, half) / ah / (x * x / (1 + x)):.3f}" for x in (.01, .1, .3, 1, 3, 10)))
t = 1 - gN(30., half) / 30
check("strong pull: extra pull = s^2/(2 g)", abs(t * 900 * 2 - 1) < 0.02)
for f, a0 in A0.items():
    s = a0 / ah
    g8 = (2.2e5) ** 2 / (8 * KPC); turn = 2 * pi * 8 * KPC / 2.2e5
    slip = 2 * pi * C / g8
    print(f"  {f}: c/a0 = {C / a0 / YR / 1e9:.1f} Gyr; one slip at a0 {2 * pi * C / a0 / YR / 1e9:.0f} Gyr; at 8 kpc {slip / YR / 1e9:.0f} Gyr, turn {turn / YR / 1e9:.3f} Gyr, ratio {slip / turn:.0f}")
    N = slip / turn
    print(f"    faster signal by N: kappa = 5.657/N; N needed for one slip per turn {N:.0f} gives kappa {4 * sqrt(2) / N:.5f}; kappa measured needs N {4 * sqrt(2) / MEAS[f][0]:.1f}, slip then {slip / (4 * sqrt(2) / MEAS[f][0]) / YR / 1e9:.0f} Gyr")
    print(f"    extra pull with a0 set by hand: Saturn {s * s / 2 / 6.5e-5:.2e} (limit 7.0e-15), Sun {s * s / 2 / 2.06e-7:.2e} (limit {1.5 / (65.8 / 1.4e-13):.2e})")

print("CELLS. list p(K) = 2 a0^2/(a0+K)^3 from form B")
p = lambda K: 2 / (1 + K) ** 3
for x in (0.1, 1., 10.):
    v = simpson(lambda K: p(K) * (x - K), 0, x); check(f"stack gives form B at x={x}", abs(v / (x * x / (1 + x)) - 1) < 1e-6)
def I(M): return 2 * log(1 + M) + 4 / (1 + M) - 1 / (1 + M) ** 2 - 3
q = simpson(lambda u: p(exp(u) - 1) * ((exp(u) - 1) ** (1 if MUT else 2)) * exp(u), 0, log(1e6 + 1)); check("mean K^2 up to M", abs(q / I(1e6) - 1) < 1e-6)
aP = sqrt(C ** 7 / (HBAR * G)); print(f"  Planck acceleration {aP:.4e} m/s^2")
for f, a0 in A0.items():
    M = aP / a0
    print(f"  {f}: ln M {log(M):.2f}, mean K^2/a0^2 {I(M):.2f}")
    for nm, c3 in (("K^2/(8 pi G), the premise", 1 / (8 * pi)), ("K^2/(4 pi G)", 1 / (4 * pi)), ("K^2/(16 pi G)", 1 / (16 * pi)), ("K^2/G", 1.)):
        k = 1 / sqrt(c3 * I(M)); print(f"    {nm}: kappa {k:.4f} errors {err(k, f):+.2f}")
    k = sqrt(8 * pi / I(M / sqrt(8 * pi))); print(f"    premise with the reduced Planck acceleration: kappa {k:.4f} errors {err(k, f):+.2f}")
    if f == "alt":
        rr = (A0["canonical"] / A0["alt"]) ** 2
        k = sqrt(8 * pi / I(M)) * sqrt(rr); print(f"    alt, locked energy counted as dark energy only (share {rr:.3f}): kappa {k:.4f} errors {err(k, f):+.2f}")
    print(f"    extra pull of the stack at g = a0: {a0 / 2:.2e}, so at least that at Saturn (limit 7.0e-15): factor {a0 / 2 / 7e-15:.0f}")

print("COMMON. a0^2 = 4 pi G P, P = share of rho c^2")
for w in (1 / 3, 1.): print(f"  share {w:.3f}: kappa {sqrt(4 * pi * w):.3f}")
for f, (m, s) in MEAS.items(): print(f"  {f}: measured kappa needs share {m * m / 4 / pi:.4f} (2 errors: {(m - 2 * s) ** 2 / 4 / pi:.4f} to {(m + 2 * s) ** 2 / 4 / pi:.4f}); fall time of the footing density {C / sqrt(4 * pi) / (2 * A0[f]) / YR / 1e9:.1f} Gyr")
print(f"  bubble wall at the decay limit: kappa {sqrt(6 * pi) / 3:.4f}")
print("failed checks:", bad); sys.exit(1 if bad else 0)
