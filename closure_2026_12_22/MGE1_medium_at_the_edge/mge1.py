"""MGE1: a thin medium held by a constant force and jostled, on the edge of collapse. Gates of FROZEN_CRITERIA.md.
python3 mge1.py [MUTATE]   (MUTATE: heights from a spring instead of a constant force; gate M must fail, exit 1)
Information only; adopts nothing; footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
import sys, os, math
import numpy as np
MUT = "MUTATE" in sys.argv; HERE = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
G = 6.6743e-11; C = 2.99792458e8; YR = 3.15576e7; A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); CG = dict(canonical=1.8721e-10, alt=2.2624e-10)
P("MGE1, a medium on the edge of collapse" + (" MUTATE (spring in place of the constant force)" if MUT else "") + ". Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
P("\n== M, the shape: 10^6 pieces walk by Metropolis steps under the holding force plus the weight; units kT = m = a0 = 1")
rng = np.random.default_rng(7); N = 1_000_000; X = np.array([0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30]); worst = 0; EN = (lambda z, x: z ** 2 / 2 + x * z) if MUT else (lambda z, x: z + x * z)
def heights(x):
    z = rng.random(N) * 0.5; w = 2.5 / (1 + x)
    for k in range(150):
        y = np.abs(z + w * rng.normal(size=N)); d = EN(y, x) - EN(z, x); z = np.where(rng.random(N) < np.exp(-np.maximum(d, 0)), y, z)      # reflecting floor at z = 0
    return z.mean()
h0 = heights(0.0); P(f"mean height without a pull {h0:.4f} (1 expected); L = 1 needs 4 pi G n kT = a0^2, so the medium's share of the pull is (h0 - h)/x")
for x in X:
    # share of the pull that comes from the medium: a0 (h0 - h) in units a0; the ordinary pull b = g - that; form B then gives g back
    h = heights(x); extra = h0 - h if x > 0.05 else None
    if extra is None: # weak pull: difference of two nearly equal means; use the variance, the slope of the mean with x (linear response), at x/2
        zz = []; z = rng.random(N) * 0.5; w = 2.5
        for k in range(150):
            y = np.abs(z + w * rng.normal(size=N)); d = EN(y, x / 2) - EN(z, x / 2); z = np.where(rng.random(N) < np.exp(-np.maximum(d, 0)), y, z)
            if k >= 60: zz.append(z.var())
        extra = x * float(np.mean(zz))
    mu = 1 - extra / x; want = x / (1 + x); worst = max(worst, abs(extra / (x / (1 + x)) - 1)); P(f"  x {x:6.2f}: the medium's pull {extra:.5f} a0, form B needs {x / (1 + x):.5f}; ratio {extra / (x / (1 + x)):.4f}")
xx = np.geomspace(1e-3, 1e3, 4001); F = xx ** 2 - 2 * (xx - np.log1p(xx)); mu = np.gradient(F, xx) / (2 * xx); e = np.abs(mu / (xx / (1 + xx)) - 1)[(xx > 0.01) & (xx < 100)].max(); P(f"energy x^2 - 2 [x - ln(1 + x)], numerical slope against 2 x^2/(1 + x): worst {e:.1e}")
M = worst < 0.01 and e < 1e-3; P(f"M: {'PASS' if M else 'FAIL'} (worst {100 * worst:.2f} per cent, line 1)")
W = {}
for f in A0:
    rho = (CG[f] / C) ** 2 / G; t = 1 / math.sqrt(4 * math.pi * G * rho); P(f"\n== [{f}] density {rho:.3e} kg/m^3")
    s = A0[f] * t; P(f"K: FAIL. a0 = s sqrt(4 pi G rho_m), kappa = 3.545 (s/c) sqrt(rho_m/rho). Nothing in the medium fixes s or rho_m. With rho_m = rho, kappa = 1/2 needs s = {s / 1e3:.0f} km/s = {s / C:.4f} c = c/(4 sqrt(pi)); s = c/sqrt(3) would give {math.sqrt(4 * math.pi / 3):.3f}, s = c {math.sqrt(4 * math.pi):.3f}")
    P(f"T: {'PASS' if t / YR < 1e9 else 'FAIL'}. A medium as thin as this settles in {t / YR / 1e9:.1f} Gyr, whatever kappa is")
    for u in (5e7, 1e8, 1e9): r = 1 / (4 * math.pi * G * (u * YR) ** 2); P(f"   to settle in {u / 1e6:5.0f} Myr: density at least {r / rho:9.0f} times this one ({r / 6.7703e-20:.5f} Msun/pc^3), pieces no faster than {A0[f] * u * YR / 1e3:6.0f} km/s")
    P(f"E: FAIL. L = 4 pi G n kT/a0^2: 1 per cent hotter gives L 1.01, 1 per cent denser gives L 1.01. Collapse makes the medium denser and, if anything, hotter, so L runs further from 1; short of 1 nothing pushes it up. For the coefficient at x = 0.01 to be right within 10 per cent, 1 - L must be below {0.1 * 0.01:.0e}")
    r = np.geomspace(10, 100, 5); v = 150e3; sg = v / math.sqrt(2); rh = sg ** 2 / (2 * math.pi * G * (r * 3.0857e19) ** 2); al = sg * np.sqrt(4 * math.pi * G * rh); g = v ** 2 / (r * 3.0857e19); sp = math.log10(al.max() / al.min())
    P(f"H: {'PASS' if sp < 0.1 else 'FAIL'}. Halo with a flat curve of 150 km/s, 10 to 100 kpc: the medium's own scale {al[0]:.2e} to {al[-1]:.2e} m/s^2 ({sp:.2f} dex, line 0.1); pull over scale {np.min(g / al):.3f} to {np.max(g / al):.3f} at every radius: the weak-pull part of the law never opens")
    W[f] = "SHAPE ONLY" if M else "BREAKS"; P(f"[{f}] WORD: {W[f]}")
rc = 0 if M else 1; P(f"exit {rc}"); open(os.path.join(HERE, f"mge1{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(rc)
