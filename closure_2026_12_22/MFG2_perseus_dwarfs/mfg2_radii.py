#!/usr/bin/env python3
"""MFG2: from the orbits (mfg2_orbits.py) to the radius each galaxy would get in the published table (mfg2_emulate.py), for every start size. Weights only: nothing is fitted, no sealed column is read.
  MFG_CACHE=dir python3 -B mfg2_radii.py       [canonical|alt]: takes every orb_*.npz (of that footing) not done yet, one rad_*.npz each in the cache
  MFG_CACHE=dir python3 -B mfg2_radii.py merge gathers them in mfg2_radii.npz beside this file: ln(radius now / effective radius)[galaxy, start size]
From each base file also: friction x 0.67 / x 1.5 (read off at 0.67 / 1.5 times the cluster mass), 8 billion years, turnover 0.3 mag brighter / fainter, clusters that arrive kept apart, clusters beyond the tidal
radius taken out; and for the 105 galaxies the share of clusters inside 1.5 effective radii. kappa = 1/2 FITTED. Adopts nothing."""
import glob, json, os, sys, time
import numpy as np
from mfg2_emulate import mass_weights, inside
from mfg2_fast import published_radius                                                                                   # mfg2_emulate.published_radius in C
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "mfg2_radii.npz"); CACHE = os.environ["MFG_CACHE"];
if sys.argv[1:] == ["merge"]:
    D = {}
    for f in sorted(glob.glob(os.path.join(CACHE, "rad_*.npz"))): D.update(np.load(f))
    np.savez_compressed(OUT, **D); print(len(D), "tables;", len(D["ids"]), "galaxies with a radius,", len(D["ids105"]), "in all"); sys.exit()
G = {g["id"]: g for g in json.load(open(os.path.join(HERE, "mfg2_sample_blind.json")))["galaxies"]}; GN = 4.30091e-6; A0 = {"canonical": 9.3603e-11 * 3.0856776e13, "alt": 1.1312e-10 * 3.0856776e13}
def tidal(g, w, foot):
    """tidal radius, kpc: own pull against twice the tide of the Perseus cluster; L, H, S have the law's pull, E the weak one"""
    R = 1.2 * g["Rcl"]; x = R / 358; M = 6.65e14 * (np.log(1 + x) - x / (1 + x)) / (np.log(6) - 5 / 6); T = 2 * GN * M / R ** 3; m = 10 ** g["logM"]; ge = GN * M / R ** 2; gNe = ge * ge / (A0[foot] + ge)
    return (GN * (0.5 + np.sqrt(0.25 + A0[foot] / gNe)) * m / T) ** (1 / 3) if w == "E" else np.sqrt(np.sqrt(GN * m * A0[foot]) / T)
def weight(r, wt, g, apart):
    """clusters nearer than 0.05 effective radii have arrived: one source in all, unless kept apart"""
    a = r < 0.05 * g["Re"]; n = max(0.42 * g["NGC"], 3); s = (wt * a).sum() / wt.sum(); return wt if apart or s == 0 else np.where(a, wt * min(1.0, 1 / (n * s)), wt)
def table(R, W, gs, w, foot, apart=False, tide=False):
    """R[galaxy, start, mass, orbit]; W: share of each mass"""
    Y = np.empty(R.shape[:2]); k = W > 1e-3
    for i, g in enumerate(gs):
        rt = tidal(g, w, foot) if tide else 1e9
        for j in range(R.shape[1]): r = R[i, j][k].ravel().astype(float); wt = np.repeat(W[k], R.shape[3]); q = r < rt; Y[i, j] = np.log(published_radius(r[q], weight(r[q], wt[q], g, apart), g["Re"]) / g["Re"]) if q.sum() > 20 else np.nan
    return Y
for f in sorted(glob.glob(os.path.join(CACHE, "orb_*.npz"))):
    w, foot, var = os.path.basename(f)[4:-4].split("_"); key = lambda v: f"{w}_{foot}_{v}"; t = time.time(); D = {}; out = os.path.join(CACHE, "rad_" + os.path.basename(f)[4:])
    if ".part" in f or os.path.exists(out) or (len(sys.argv) > 1 and foot != sys.argv[1]): continue
    z = dict(np.load(f))
    gs = [G[i] for i in z["ids"]]; n = sum(g["radius"] for g in gs); D["SS"] = z["SS"]; D["ids"] = np.array([g["id"] for g in gs if g["radius"]])
    if var == "pair":
        c = np.concatenate([[0], np.cumsum(z["n"].ravel())]); Y = np.empty(z["n"].shape)
        for q in range(Y.size):
            i, j = np.unravel_index(q, Y.shape); m, r = z["m"][c[q]:c[q + 1]], z["r"][c[q]:c[q + 1]].astype(float); k = m >= 1.28e5; Y[i, j] = np.log(published_radius(r[k], weight(r[k], np.ones(k.sum()), gs[i], False), gs[i]["Re"]) / gs[i]["Re"])
        D[key(var)] = Y
    elif var == "more":                                                                                                      # after the opening: the base orbits and further ones with other random numbers, together
        b = dict(np.load(os.path.join(CACHE, f"orb_{w}_{foot}_base.npz"))); W = mass_weights(b["MC"]); Y = np.empty((n, len(b["SS"]))); at = lambda a, x: int(np.argmin(abs(np.asarray(a) - x)))
        for i in range(n):
            for j, s in enumerate(b["SS"]):
                r, wt = [], []
                for q, m in enumerate(b["MC"]):
                    if W[q] < 1e-3: continue
                    a = b["R"][0, i, j, q]
                    if abs(z["SS"] - s).min() < 1e-6 and abs(z["MC"] / m - 1).min() < 1e-6: a = np.concatenate([a, z["R"][0, i, at(z["SS"], s), at(z["MC"], m)]])
                    r.append(a); wt.append(np.full(len(a), W[q] / len(a)))
                r, wt = np.concatenate(r).astype(float), np.concatenate(wt); Y[i, j] = np.log(published_radius(r, weight(r, wt, gs[i], False), gs[i]["Re"]) / gs[i]["Re"])
        D[key(var)] = Y; D["SS"] = b["SS"]
    else:
        R, MC = z["R"], z["MC"]; W = mass_weights(MC); D[key(var)] = table(R[0, :n], W, gs[:n], w, foot)
        if var == "base":
            for nm, kw in (("fr0.67", dict(W=mass_weights(MC / 0.67))), ("fr1.5", dict(W=mass_weights(MC / 1.5))), ("bright", dict(W=mass_weights(MC, turnover=1.28e5 * 10 ** 0.12))), ("faint", dict(W=mass_weights(MC, turnover=1.28e5 * 10 ** -0.12))), ("apart", dict(W=W, apart=True)), ("tide", dict(W=W, tide=True))): D[key(nm)] = table(R[0, :n], kw.pop("W"), gs[:n], w, foot, **kw)
            D[key("age8")] = table(R[1, :n], W, gs[:n], w, foot); s = np.empty(R.shape[1:3])
            for i, g in enumerate(gs):
                for j in range(R.shape[2]): r = np.sqrt(R[0, i, j].ravel().astype(float) ** 2 + 3 * (0.1 * g["Re"]) ** 2); s[i, j] = inside(np.array([1.5 * g["Re"]]), r, weight(R[0, i, j].ravel(), np.repeat(W, R.shape[4]), g, False))[0]
            D[key("share")] = s; D["ids105"] = z["ids"]
        D[key(var + "_settings")] = z["cal"]
    np.savez_compressed(out, **D); Y = D[key(var)]; print(f"{w} {foot} {var}: median ln(radius now / start) at starts {D['SS'][[2, 4, 5]]}: {np.round(np.nanmedian(Y - np.log(D['SS']), 0)[[2, 4, 5]], 2)}; missing {np.isnan(Y).sum()}; {time.time() - t:.0f} s", flush=True)
