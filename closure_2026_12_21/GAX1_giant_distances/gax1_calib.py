#!/usr/bin/env python3
"""GAX1 calib: how wrong are the spectral distances, measured against DR4's own parallaxes alone (no speed is read). Fixes the simulation's one free number, the real scatter.
  python3 -B gax1_calib.py GAX1_GIANTS.npz GDL1_GIANTS.npz"""
import json, os, sys, time
import numpy as np
import gax1_core as C
t = time.time(); C.load(*sys.argv[1:3]); D = C.D; T = C.tables(); LOG = []; O = {}
def say(s=""): print(s, flush=True); LOG.append(s)
def rob(x): q = np.percentile(x, [16, 50, 84]); return q[1], (q[2] - q[0]) / 2
w, e, wD, sD = D["z_w"], D["z_werr"], D["wD"], D["sD"]; ok = C.tracer(); M = D["rp"] + 5 * np.log10(np.maximum(wD, 1e-3) / 100) - 1.6 * D["z_E"]
say("GAX1 calib. Information; adopts nothing. Spectral = Zhang et al. 2023 parallax w; Gaia = DR4 parallax minus tentative_parallax_bias.")
say("\n== nearby giants, Gaia good to better than 4 % (S/N > 25): spectral / Gaia - 1, by brightness M_RP (stars 1.7 to 5 kpc away) =="); off = []
for a, b in zip(np.arange(-3.5, .5, .5), np.arange(-3., 1., .5)):
    k = ok & (M >= a) & (M < b) & (wD > .2) & (wD < 1 / 1.7) & (wD > 25 * sD)
    if k.sum() > 200: m, h = rob(w[k] / wD[k] - 1); q = float(np.median(e[k] / w[k])); g = float(np.median(sD[k] / wD[k])); off.append((a + .25, m, h, q, g, int(k.sum()))); say(f"  M {a:+.1f} to {b:+.1f}: N {k.sum():6d}  offset {100 * m:+6.1f} %  scatter {100 * h:4.1f} %  claimed {100 * q:3.1f} %  Gaia's own {100 * g:3.1f} %")
O["offsets"] = off; C.OFFM, C.OFFV = np.array([x[0] for x in off]), np.array([x[1] for x in off])
say("\n== distant giants (azimuth within 60 degrees, spectral R 12 to 18 kpc, S/N >= 5): Gaia minus spectral, in microarcsec ==")
Rz, th = (lambda p: (np.hypot(p[0], p[1]), np.degrees(np.arctan2(p[1], -p[0]))))(C.place(D["l"], D["b"], 1 / w)[0]); far = ok & (Rz >= 12) & (Rz < 18) & (np.abs(th) < 60) & (w >= 5 * e); B = [(12., 13.), (13., 13.5), (13.5, 14.), (14., 14.5)]; real = []
for a, b in B: k = far & (D["rp"] >= a) & (D["rp"] < b); m, h = rob(wD[k] - w[k]); real.append((m, h)); say(f"  RP {a}-{b}: N {k.sum():6d}  median {1e3 * m:+5.1f}  half-width {1e3 * h:4.1f}; Gaia's error {1e3 * np.median(sD[k]):4.1f}, spectral claimed {1e3 * np.median(e[k]):4.1f}")
S = C.disc(T, .67, 0., 5, n=3_000_000); say("\n== the same stars simulated, for a real scatter A (mas) on top of the brightness offsets =="); res = {}; g = np.random.default_rng(1)
for A in (.015, .018, .021, .024, .027, .030):
    wz = (1 + np.interp(S["M"], C.OFFM, C.OFFV)) / S["d"] + A * S["g2"]; p = C.place(S["l"], S["b"], 1 / np.maximum(wz, .02))[0]; R = np.hypot(p[0], p[1]); x = 1 / S["d"] + S["sD"] * S["g1"] - wz; k0 = (wz >= 5 * S["sZ"]) & (R >= 12) & (R < 18) & (np.abs(np.degrees(np.arctan2(p[1], -p[0]))) < 60); r = []
    for a, b in B: i = np.where(k0 & (S["rp"] >= a) & (S["rp"] < b))[0]; i = g.choice(i, 60000, p=S["W"][i] / S["W"][i].sum()); r.append(rob(x[i]))
    res[A] = r; say(f"  A {A:.3f}: half-widths " + " ".join(f"{1e3 * h:4.1f}" for _, h in r) + "   medians " + " ".join(f"{1e3 * m:+5.1f}" for m, _ in r))
As = np.array(sorted(res)); hw = np.array([[h for _, h in res[a]] for a in As]); best = [float(np.interp(real[j][1], hw[:, j], As)) for j in range(len(B))]; O.update(A_by_mag=best, A=float(np.mean(best)), real=real); say(f"\n  scatter that matches, by magnitude: " + " ".join(f"{x:.4f}" for x in best) + f"; mean A = {np.mean(best):.4f} mas, against a claimed error of {np.median(e[far]):.4f}: {np.mean(best) / np.median(e[far]):.1f} times larger, before the brightness offsets")
json.dump(O, open(os.path.join(C.HERE, "gax1_calib.json"), "w"), indent=1, default=float); say(f"{time.time() - t:.0f} s"); open(os.path.join(C.HERE, "gax1_calib.out"), "w").write("\n".join(LOG) + "\n")
