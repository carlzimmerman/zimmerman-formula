"""Grid of forecasts over galaxy mass, galaxy radius and cluster mass. Needs BSP_CACHE = a folder outside the repository.

Usage: bsp_grid.py footing [sersic] [stall]     footing: canonical | alt; stall: main | full | none
"""
import json
import os
import sys
import time
import bsp_model as B
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LOGM = np.arange(5.1, 10.21, 0.3)
LOGRE = np.arange(-1.05, 1.36, 0.15)
LOGm = np.arange(4.5, 6.91, 0.3)


def name(foot, n, stall):
    return os.path.join(os.environ["BSP_CACHE"], f"bsp_grid_{foot}_n{n:g}_{stall}.npz")


def needed():
    gal = json.load(open(os.path.join(HERE, "..", "mfg_sample_blind.json")))["galaxies"]
    use = np.zeros((len(LOGM), len(LOGRE)), bool)
    for v in gal.values():
        hi = v["logM"] + 0.35
        if v["HI"] == v["HI"]:
            hi = max(hi, np.log10(10 ** v["logM"] + 1.33 * 10 ** v["HI"]))
        a = (LOGM > v["logM"] - 0.35 - 2.9 * v["eM"] - 0.3) & (LOGM < hi + 2.9 * v["eM"] + 0.3)
        lr = np.log10(v["Re"])
        b = (LOGRE > lr - 0.1 - 2.9 * v["eR"] - 0.15) & (LOGRE < lr + 0.1 + 2.9 * v["eR"] + 0.15)
        use |= a[:, None] & b[None, :]
    return use


if __name__ == "__main__":
    foot = sys.argv[1]
    n = float(sys.argv[2]) if len(sys.argv) > 2 else 0.8
    stall = sys.argv[3] if len(sys.argv) > 3 else "main"
    t0 = time.time()
    use = needed()
    shp = (len(LOGM), len(LOGRE), 3, len(B.S_GRID), len(LOGm), len(B.T_OUT))
    cdf = np.full(shp + (len(B.X_EDGES),), np.nan, np.float32)
    mid = np.full(shp, np.nan, np.float32)
    # galaxies with the same M/Re^2 share a shape: go along those lines
    order = sorted(np.argwhere(use).tolist(), key=lambda q: (q[0] - q[1], q[0]))
    last = None
    for c, (i, j) in enumerate(order):
        if i - j != last:
            B._shape_cache.clear()
            last = i - j
        cdf[i, j], mid[i, j] = B.forecast_galaxy(LOGM[i], LOGRE[j], LOGm, foot, n, stall)
        if c % 40 == 0:
            print(f"{c}/{len(order)} {time.time() - t0:.0f} s", flush=True)
    np.savez_compressed(name(foot, n, stall), cdf=cdf, mid=mid, use=use)
    print(f"done {foot} n={n:g} stall={stall}: {len(order)} galaxies, {time.time() - t0:.0f} s")
