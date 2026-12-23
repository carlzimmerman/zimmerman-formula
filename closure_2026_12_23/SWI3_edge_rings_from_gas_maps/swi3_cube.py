#!/usr/bin/env python3
"""SWI3 control: whole made-up radio cubes for the WALLABY galaxies, built from clouds of gas, not from the fit's own recipe.
python3 -B swi3_cube.py SEED PLANT     thick disc, random motions 10 km/s, bend, 30 arcsec beam, 4 km/s channels, noise, a mask, then moments; the fit has to find the edge speed planted
Information only. Adopts nothing; kappa = 1/2 FITTED."""
import sys, os, glob, json, math
sys.dont_write_bytecode = True
import swi3 as W
import numpy as np
from scipy.ndimage import gaussian_filter


def profile(g):
    a = open(sorted(glob.glob(os.path.join(W.DATA, "wallaby", "WALLABY_" + g["n"].split()[1] + "*AvgMod.txt")))[-1]).read().split("Surface Density Profile")[1].split("\n")[4:]
    return np.array([[float(v) for v in l.split()[:2]] for l in a if len(l.split()) >= 3]).T


def cube(g, rng, d, inc, tilt, turn, n=300000, peak=25):
    re = g["r"][-1]
    hr, hs = profile(g)
    e = np.linspace(0, hr[-1] * 1.1, 400)
    p = np.maximum(np.interp(e, hr, hs, right=0), 0) * e
    c = np.cumsum(p)
    r = np.interp(rng.random(n) * c[-1], c, e)
    a = 2 * np.pi * rng.random(n)
    t = W.ramp(r, re)
    i, pa = np.clip(inc + tilt * t, 2, 89.5) * W.D2R, (40 + turn * t) * W.D2R
    z = rng.normal(size=n) * 0.04 * re
    u, w = r * np.cos(a), r * np.sin(a) * np.cos(i) + z * np.sin(i)
    x, y = u * np.sin(pa) - w * np.cos(pa), u * np.cos(pa) + w * np.sin(pa)
    v = W.curve(g, r, 0, d) * np.cos(a) * np.sin(i) + 10 * rng.normal(size=n)
    R = 1.6 * re + 60
    m = int(2 * R / 6) + 1
    vm = g["V"].max() * 1.25 + 40
    k = int(2 * vm / 4) + 1
    H = np.histogramdd(np.stack([v, y, x], 1), bins=(np.linspace(-vm, vm, k + 1), np.linspace(-R, R, m + 1), np.linspace(-R, R, m + 1)))[0]
    s = 30 / 2.3548 / 6
    H = gaussian_filter(H, (0, s, s))
    N = gaussian_filter(rng.normal(size=H.shape), (0, s, s))
    H = H / H.max() * peak + N / N.std()
    S = gaussian_filter(H, (1.5, s, s))
    b = gaussian_filter(N / N.std(), (1.5, s, s)).std()
    M = np.where(S > 4 * b, H, 0)
    q = np.linspace(-R, R, m + 1)
    q = 0.5 * (q[1:] + q[:-1])
    vv = np.linspace(-vm, vm, k + 1)
    vv = 0.5 * (vv[1:] + vv[:-1])
    m0 = M.sum(0)
    m1 = np.tensordot(vv, M, 1) / np.where(m0 > 0, m0, 1)
    X, Y = np.meshgrid(q, q)
    ok = (m0 > 2 * math.sqrt(8)) & (abs(m1) < vm)
    return dict(x=X, y=Y, m=np.where(ok, m0, 0.0), v=np.where(ok, m1, 0.0), ok=ok, sig=s, step=6.0, beam=30.0)


if __name__ == "__main__":
    rng, plant = np.random.default_rng(1000 + int(sys.argv[1])), float(sys.argv[2])
    G = [g for g in W.ours() if g["src"] == "WALLABY"]
    d = []
    for g in G:
        W.field(g)
        inc = min(g["inc"], 84)
        a = W.fit(g, cube(g, rng, plant * g["x"], inc + 2 * rng.normal(), *np.clip([5 * rng.normal(), 7 * rng.normal()], (-20, -20), (min(88 - inc, 20), 20))))
        d.append(float(a["q"][8]))
    json.dump(dict(plant=plant, d=d), open(os.path.join(W.DATA, "cube_%s_%g.json" % (sys.argv[1], plant)), "w"))
    print("seed %s plant %g: %d galaxies, middle edge number %+.3f, spread %.3f, lean %+.4f" % (sys.argv[1], plant, len(G), np.median(d), 1.4826 * np.median(abs(np.array(d) - np.median(d))), W.lean(np.array(d), G)))
