#!/usr/bin/env python3
"""SSC1: ten billion years of all star clusters in one world. Writes a pool of (mass, projected distances) for each start size s.
  python3 -B ssc1_pool.py WORLD FOOT VARIANT [galaxies]        VARIANT: base, ln0.67, ln1.5, m1.3, t8, t12, nopair, D0.9, nostop, or nfw9.0 ... (world H)
Cluster masses: 2 x V light, drawn from the galaxy's own published brightness function (Gaussian, peak M_V = -7.5, width 1.1) between V = 22.2 and 25
(M_V = -9.9 to -7.1 at 26.5 Mpc; the brightest is said to have about 15e5 Msun). Their number is set so that about 33 lie within two effective radii at the start. kappa = 1/2 FITTED. Adopts nothing."""
import json, os, sys, time
import numpy as np
from ssc1_fast import Fast, run_c, start, HERE
def cfg(var):
    c = dict(lnfac=1.0, mf=1.0, gyr=10.0, pair=True, D=26.5, stop=True, nfw=None)
    if var.startswith("ln"): c["lnfac"] = float(var[2:])
    if var == "m1.3": c["mf"] = 1.3
    if var[0] == "t" and var[1:].isdigit(): c["gyr"] = float(var[1:])
    if var == "nopair": c["pair"] = False
    if var == "D0.9": c["D"] = 26.5 * 0.9
    if var == "nostop": c["stop"] = False
    if var.startswith("nfw"): M = 10 ** float(var[3:]); c["nfw"] = (M, 10 ** (1.025 - 0.097 * np.log10(M * 0.7 / 1e12)))          # Dutton & Maccio 2014
    return c
def masses(n, rng, D):
    out = np.empty(0); lim = 25 - 5 * np.log10(D * 1e5)
    while len(out) < n: a = rng.normal(-7.5 + 5 * np.log10(26.5 / D), 1.1, 4 * n); out = np.concatenate([out, a[(a < lim) & (a > lim - 2.8)]])
    return 2 * 10 ** (-0.4 * (out[:n] - 4.83))
def pool(world, foot, var, nrun=0, dev="cpu", seed=1, cal=None, ss=(1, 1.5, 2, 3)):
    c = cfg(var); cal = cal or json.load(open(os.path.join(HERE, "ssc1_calibration.json"))); k = cal[f"{world}_canonical"]; F = Fast(world, foot, k["C"], k["stop"] if c["stop"] else 0.0, bsoft=0.005, lnfac=c["lnfac"], D=c["D"], nfw=c["nfw"], dev=dev); out = {}
    for s in ss:
        rng = np.random.default_rng([seed, int(s * 10)]); x0, _ = start(F, s, 1, 20000, rng); inside = np.mean(np.hypot(x0[0, :, 0], x0[0, :, 1]) < 2 * F.M.Re); nc = int(round(33 / inside)); ng = nrun or max(8, int((2000 if var == 'base' else 1100) / nc)); m = masses(ng * nc, rng, c["D"]).reshape(ng, nc); x, v = start(F, s, ng, nc, rng); t = time.time()
        X, V, _ = run_c(F, x, v, m * c["mf"], c["gyr"], dt=0.001 if var == 'base' else 0.002, pair=c["pair"]); r3 = np.linalg.norm(X, axis=2); u = rng.normal(size=(20, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; al = np.einsum("rci,ki->rck", X, u); P = np.sqrt(np.maximum(r3[..., None] ** 2 - al ** 2, 0)) / F.M.Re
        sunk = (m * (r3 < 0.1)).sum(1); los = np.einsum("rci,ki->rck", V, u); near = P < 2; out[s] = dict(m=m.ravel(), P=P.reshape(-1, 20), v=los.reshape(-1, 20), sunk=sunk, nin=near.sum(1).mean(), nc=nc)
        print(f"{world} {foot} {var} s = {s}: {ng} galaxies of {nc} clusters, {near.sum(1).mean():.1f} within 2 Re at the end; mean distance/Re by mass (<2.5e5, 2.5 to 5e5, >5e5): " + ", ".join("%.2f" % P[(m > a) & (m <= b)][near[(m > a) & (m <= b)]].mean() for a, b in ((0, 2.5e5), (2.5e5, 5e5), (5e5, 1e9))) + f"; speed {los[near].std():.1f} km/s; sunk {np.median(sunk):.1e} Msun; {time.time() - t:.0f} s", flush=True)
    return out
if __name__ == "__main__":
    w, f, v = sys.argv[1:4]; O = pool(w, f, v, int(sys.argv[4]) if len(sys.argv) > 4 else 0); d = os.environ.get("SSC1_CACHE", HERE)
    np.savez_compressed(os.path.join(d, f"pool_{w}_{f}_{v}.npz"), **{f"{k}_{s}": np.asarray(a, dtype=np.float32) for s, o in O.items() for k, a in o.items()})
