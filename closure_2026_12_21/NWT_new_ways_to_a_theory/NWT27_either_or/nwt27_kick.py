#!/usr/bin/env python3
"""NWT27 POST HOC, no word (DEPARTURES D10): can one sudden kick empty the cold lump around a galaxy and leave a cluster's? Cold feels Newton only.
    nice -n 10 python3 -B nwt27_kick.py   -> nwt27_kick.out / .json     (exit 0 iff the controls pass)
NFW lump, M200 = B M_b (B = NWT28's counted 30, 29, 34, 36, unreviewed, or 6.41), Duffy concentration, cut at R200 (h 0.7, z 0), baryons a Hernquist ball of 3 kpc (galaxies) or following the
lump (group, cluster). Isotropic Jeans speeds, Gaussian, cut at escape; one kick of fixed size, random direction, everywhere at once. Two brackets:
  fixed  the potential stays (keeps the most);   loose  the unbound part leaves at once, iterated to a fixed point (keeps the least).
What stays is spread over its orbits by time average. No later infall, no kicks in earlier smaller lumps, no web. Information only; kappa = 1/2, 5.41 and L* FITTED."""
import os, json, math, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); G = 4.30091e-6; H = 0.07; RC = 3 * H * H / (8 * math.pi * G); OUT = []; BAD = []; RES = {}        # kpc, km/s, Msun
def P(s=""): print(s, flush=True); OUT.append(str(s))
R = np.geomspace(0.3, 6000, 500); m = lambda x: np.log1p(x) - x / (1 + x)
def pot(M): g = G * M / R ** 2; return -(np.concatenate([np.cumsum(((g[1:] + g[:-1]) / 2 * np.diff(R))[::-1])[::-1], [0]]) + G * M[-1] / R[-1])
def setup(lgMb, B, point):
    Mb = 10 ** lgMb; M2 = B * Mb; r2 = (3 * M2 / (800 * math.pi * RC)) ** (1 / 3); c = 5.71 * (M2 / (2e12 / .7)) ** -0.084; rs = r2 / c
    cold = (M2 - Mb) * m(np.minimum(R, r2) / rs) / m(c); bar = Mb * (R / (R + 3)) ** 2 if point else Mb * m(np.minimum(R, r2) / rs) / m(c); return cold, bar, r2, rs
def run(cold, bar, r2, rs, vk, mode, n=6000, seed=1):
    rng = np.random.default_rng(seed); M = cold + bar; phi = pot(M); rho = np.where(R < r2, 1 / (R * (1 + R / rs) ** 2), 0); g = G * M / R ** 2
    s2 = np.concatenate([np.cumsum(((rho * g)[1:] + (rho * g)[:-1])[::-1] / 2 * np.diff(R)[::-1])[::-1], [0]]) / np.maximum(rho, 1e-300); s2 = np.where(R < r2, s2, 0)
    q = (np.arange(n) + .5) / n * cold[-1]; k = np.searchsorted(cold, cold[-1], side="left"); r = np.interp(q, cold[:k + 1], R[:k + 1]); sg = np.sqrt(np.interp(r, R, s2)); v = rng.normal(size=(n, 3)) * sg[:, None]; ve = np.sqrt(-2 * np.interp(r, R, phi))
    for _ in range(50):
        bad = np.linalg.norm(v, axis=1) > ve
        if not bad.any(): break
        v[bad] = rng.normal(size=(bad.sum(), 3)) * sg[bad, None]
    d = rng.normal(size=(n, 3)); v = v + vk * d / np.linalg.norm(d, axis=1)[:, None]; v2 = (v ** 2).sum(1); L2 = r * r * (v2 - v[:, 0] ** 2); mp = cold[-1] / n; ph = phi
    for it in range(1 if mode == "fixed" else 40):
        E = v2 / 2 + np.interp(r, R, ph); b = E < 0; kr = 2 * (E[b, None] - ph[None, :]) - L2[b, None] / R[None, :] ** 2; w = np.where(kr > 0, 1 / np.sqrt(np.maximum(kr, 1.0)), 0) * np.gradient(R)[None, :]
        tot = w.sum(1); w = np.where(tot[:, None] > 0, w / np.maximum(tot, 1e-300)[:, None], 0); Mc = mp * np.cumsum(w.sum(0)); Mc = Mc + mp * (tot == 0).sum()
        new = pot(Mc + bar); done = np.abs(new - ph).max() < 1e-3 * np.abs(phi).max(); ph = ph if mode == "fixed" else 0.5 * (ph + new)
        if done: break
    return b.mean(), Mc
at = lambda y, x: float(np.interp(x, R, y))
S = [("lg 10, counted", 10, 30, 1), ("lg 10.75, counted", 10.75, 29, 1), ("lg 11.2, counted", 11.2, 34, 1), ("lg 11.3, counted", 11.3, 36, 1), ("lg 10.75, 6.41", 10.75, 6.41, 1), ("lg 11.2, 6.41", 11.2, 6.41, 1), ("group lg 12.5, 6.41", 12.5, 6.41, 0), ("group lg 13, 6.41", 13, 6.41, 0), ("cluster lg 14, 6.41", 14, 6.41, 0)]
P("NWT27 kick, POST HOC, no word. Unreviewed inputs from NWT28. Share of the lump's cold MISSING after one kick: inside 30 kpc / 300 kpc (galaxies) or R200 (hot systems); range = potential fixed to unbound part gone at once")
c0 = run(*setup(10.75, 29, 1), 0.0, "fixed"); s0 = setup(10.75, 29, 1); d0 = [at(c0[1], x) / at(s0[0], x) for x in (30, 100, 300)]; ok = c0[0] > 0.999 and all(abs(x - 1) < .1 for x in d0); P(f"{'PASS' if ok else 'FAIL'} no_kick: bound {c0[0]:.4f}; mass inside 30, 100, 300 kpc over the start " + " ".join(f"{x:.3f}" for x in d0)); BAD += [] if ok else ["no_kick"]
c1 = run(*setup(10.75, 29, 1), 5000.0, "fixed"); P(f"{'PASS' if c1[0] == 0 else 'FAIL'} huge_kick: bound {c1[0]:.4f}"); BAD += [] if c1[0] == 0 else ["huge_kick"]
for n, l, B, p in S:
    s = setup(l, B, p); ph = pot(s[0] + s[1]); xs = (30, 300) if p else (s[2],); line = []
    for vk in (300, 450, 550, 650):
        z = []
        for mode in ("fixed", "loose"): b, Mc = run(*s, vk, mode); z.append([1 - at(Mc, x) / at(s[0], x) for x in xs])
        RES[f"{n}|{vk}"] = z; line.append(f"{vk}: " + ", ".join(f"{z[0][i]:.2f} to {z[1][i]:.2f}" for i in range(len(xs))))
    P(f"  {n:20s} M200 {10**l*B:.1e} R200 {s[2]:.0f} kpc, escape speed at 30 / 100 kpc / R200 {math.sqrt(-2*at(ph,30)):.0f} / {math.sqrt(-2*at(ph,100)):.0f} / {math.sqrt(-2*at(ph,s[2])):.0f} | " + " | ".join(line))
P("Needed at least (NWT28 step 3, unreviewed, canonical / alt): inside 30 kpc 14 / 25 per cent for lg M_b 10.25 to 10.9 and 59 / 65 above; inside 300 kpc 44 / 62 at 10.7, 75 / 87 at 11.2. Clusters: at most 10 per cent missing (this lane's frozen line)")
json.dump(RES, open(os.path.join(HERE, "nwt27_kick.json"), "w"), indent=0, default=float); open(os.path.join(HERE, "nwt27_kick.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
