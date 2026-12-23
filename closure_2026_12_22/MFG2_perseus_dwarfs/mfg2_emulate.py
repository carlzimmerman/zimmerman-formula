#!/usr/bin/env python3
"""MFG2: from distances in space of sunk clusters (MFG1's grids or runs) to the radius a galaxy would get in the published table.
published_radius(r3, w, Re): r3 = distances in kpc from the galaxy's middle, w = weights (share of clusters of that mass, brighter than the turnover). Steps, as in Saifollahi et al. 2025,
section 4.2: seen on the sky from every side; blurred by the centring error; all candidates inside 10 kpc give a first radius; then an exponential profile (Sersic index 1) is fitted to the counts in
rings inside three times that radius, mean of 6 to 10 rings; repeated once. The background is taken as known. No published radius is read here. Adopts nothing.
  python3 -I mfg2_emulate.py      self-test: an exponential system must come back with its own radius"""
import numpy as np
from scipy.optimize import minimize_scalar
B1 = 1.67835
def inside(X, r3, w):
    """share seen within X (array, kpc) on the sky"""
    return np.array([(w * (1 - np.sqrt(np.maximum(1 - (x / r3) ** 2, 0)) * (r3 > x))).sum() for x in X]) / w.sum()
def published_radius(r3, w, Re, centre=0.1):
    r3 = np.sqrt(np.maximum(np.asarray(r3, float), 1e-4) ** 2 + 3 * (centre * Re) ** 2); w = np.asarray(w, float); X = np.geomspace(0.02, 30, 260); P = inside(X, r3, w); f = lambda x: np.interp(x, X, P, left=0)
    R = np.interp(0.5 * f(10.0), P, X)
    E = lambda x, q: 1 - (1 + B1 * x / q) * np.exp(-B1 * x / q)
    for _ in range(2):
        new = []
        for k in range(6, 11):
            e = np.linspace(0, min(3 * R, 10.0), k + 1); n = np.diff(f(e)) + 1e-9
            def cost(lq): m = np.diff(E(e, np.exp(lq))) + 1e-9; m = m * n.sum() / m.sum(); return (m - n * np.log(m)).sum()
            new.append(np.exp(minimize_scalar(cost, bounds=(np.log(0.05), np.log(20)), method="bounded").x))
        R = float(np.mean(new))
    return R
def mass_weights(MC, turnover=1.28e5, sigma=0.4):
    """share of the clusters brighter than the turnover near each mass of the grid (log-normal, 1 magnitude wide)"""
    e = np.log10(MC); d = np.gradient(e); g = np.exp(-0.5 * ((e - np.log10(turnover)) / sigma) ** 2) * d * np.clip((e - np.log10(turnover)) / d + 0.5, 0, 1); return g / g.sum()
if __name__ == "__main__":
    rng = np.random.default_rng(1); bad = 0
    for Rt in (0.6, 1.5, 3.0):
        x = rng.gamma(2, Rt / B1, 40000); z = np.sort(x)                                                    # distances on the sky; the distance in space of an exponential disc on the sky: deproject by the known law K0
        q = np.geomspace(1e-3, 60, 4000) * Rt / B1; from scipy.special import k0; c = np.cumsum(q ** 2 * k0(q * B1 / Rt) * np.gradient(q)); r3 = np.interp((np.arange(4000) + 0.5) / 4000, c / c[-1], q)
        R = published_radius(r3, np.ones(4000), Rt, centre=0.0); print(f"true {Rt}: comes back {R:.3f}; half inside {np.median(z):.3f}"); bad += abs(R / Rt - 1) > 0.04
        r = np.sort(r3); s = np.where(r < 0.4 * Rt, 0.05 * Rt, r); print(f"   with everything nearer than 0.4 radii sunk to the middle: {published_radius(s, np.ones(4000), Rt, 0.1):.3f}")
    print("weights", mass_weights(10 ** np.arange(4.6, 6.8, 0.3)).round(3)); raise SystemExit(bad)
