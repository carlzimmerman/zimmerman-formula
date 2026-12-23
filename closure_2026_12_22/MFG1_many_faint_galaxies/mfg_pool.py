#!/usr/bin/env python3
"""MFG1: where clusters are after ten billion years, on a grid of galaxies (stellar mass, effective radius), cluster masses and start sizes.
  python3 -B mfg_pool.py WORLD FOOT VARIANT        VARIANT: base, ln0.67, ln1.5, gas (hydrogen like the stars' mass, twice their size), stop (no creep inside the
                                                   stopping radius, world L), nocreepstop (no stopping at all, world L), n0.6 or n1.1 (Sersic index of the stars, else 0.8)
Writes $MFG_CACHE/pool_WORLD_FOOT_VARIANT.npz: r3[galaxy mass, radius, start, cluster mass, orbit] in kpc. Clusters do not pull on each other. kappa = 1/2 FITTED. Adopts nothing."""
import json, os, sys, time
import numpy as np
from mfg_model import fast, shape, HERE, sf
os.environ.setdefault("SSC1_CACHE", os.environ.get("MFG_CACHE", "/tmp"))
LM = np.arange(6.25, 9.3, 0.5); LR = np.arange(-0.5, 0.76, 0.25); SS = (1, 1.5, 2, 3, 4.5, 6.5); MC = 10 ** np.arange(4.6, 6.8, 0.3); NO = 160
def creep(F, cal, ms, Re):
    """world L: below the stopping radius a Re (m/M)^p the friction is multiplied by e (all three from the wake runs)"""
    ax = [np.exp(np.linspace(*a)) for a in F.ax]; rs = cal["a"] * Re * (ax[2] / ms) ** cal["p"]; import torch
    k = np.where(ax[0][:, None] < rs[None], max(cal["e"], 1e-6), 1.0)[:, None, :] * np.ones((1, len(ax[1]), 1)); F.R = F.R + torch.log(torch.tensor(k.ravel(), dtype=torch.float32))
def one(world, foot, var, ms, Re, cal, no=NO, gyr=10.0, seed=1):
    c = cal[world]; ns = float(var[1:]) if var in ("n0.6", "n1.1") else 0.8; F = fast(world, foot, ms, Re, ns, c["C"], 0.0, gas=ms if var == "gas" else 0.0, lnfac=float(var[2:]) if var[:2] == "ln" else 1.0); F.build()
    if "a" in c and var != "nocreepstop": creep(F, dict(c, e=0.0) if var == "stop" else c, ms, Re)
    out = np.empty((len(SS), len(MC), no * 4), dtype=np.float32)
    for i, s in enumerate(SS):
        rng = np.random.default_rng([seed, i]); a, b = F.M.sample(no, shape(Re * s, 1.0), F.g, min(60.0, 40 * Re * s), rng)
        X = np.repeat(a[:, None], len(MC), 1); V = np.repeat(b[:, None], len(MC), 1)
        _, _, o = sf.run_c(F, X, V, np.tile(MC, (no, 1)), gyr, dt=0.002, pair=False, keep=int(round(0.5 / sf.GY / 0.002))); o = o[-4:]; out[i] = np.linalg.norm(o[..., :3], axis=3).transpose(2, 1, 0).reshape(len(MC), -1)
    return out
if __name__ == "__main__":
    w, foot, var = sys.argv[1:4]; cal = json.load(open(os.path.join(HERE, "mfg_calibration.json"))); t = time.time(); R = np.full((len(LM), len(LR), len(SS), len(MC), NO * 4), np.nan, dtype=np.float32)
    for i, lm in enumerate(LM):
        for j, lr in enumerate(LR): R[i, j] = one(w, foot, var, 10 ** lm, 10 ** lr, cal)
        print(f"{w} {foot} {var}: log M {lm:.2f} done, {time.time() - t:.0f} s", flush=True)
    np.savez_compressed(os.path.join(os.environ.get("MFG_CACHE", "/tmp"), f"pool_{w}_{foot}_{var}.npz"), R=R, LM=LM, LR=LR, SS=SS, MC=MC)
