#!/usr/bin/env python3
"""GSP2, AFTER THE FACT, changes no word. How much would star masses have to follow age at one colour to make age's slope, and do they?
  python3 -B gsp2_after.py
1. the size of that fault which takes A2 to zero; 2. what DESI's own star masses (fitted to spectrum and colours) say of it; 3. gas share and colour with age in the fit.
Information only. Adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import gsp2 as Q, numpy as np, glob, os
L10 = np.log10
for w in Q.SEED:
    t, q, _ = Q.load(w)
    for ft, a0 in Q.A0.items():
        s = Q.Set(t, q, a0, np.random.default_rng(1)); y = t["v"] - s.f; X = np.column_stack([np.ones(s.n), s.mb, s.mb ** 2, q["c"], q["c"] ** 2]); u = q["d"] - X @ np.linalg.lstsq(X, q["d"], rcond=None)[0]; o = []
        for k in (0, 0.05, 0.10, 0.15, 0.20, 0.25): m = Q.heavier(t, k * u / u.std()); b = s.raw(m["v"] - Q.S.fore(m, "law", a0), x=m["x"], mb=m["mb"])[0] - s.null; o.append((k, b[4], b[2]))
        z = np.interp(0, [-a for _, a, _ in o], [k for k, _, _ in o]); c4 = Q.fit(y, [s.x, q["s"], q["d"], q["c"]], s.mb)[0]; W = np.stack([np.bincount(s.rng.integers(0, s.n, s.n), minlength=s.n) for _ in range(100)]).astype(float); e4 = Q.fit(y, [s.x, q["s"], q["d"], q["c"]], s.mb, W).std(0); c3 = Q.fit(y, [s.x, q["s"], q["c"]], s.mb)[0]
        print(f"[{w} {ft}] spread of Dn4000 at one mass and colour {u.std():.3f}; star masses following it by dex per spread: " + ", ".join(f"{k:.2f}: A2 {a:+.3f}" for k, a, _ in o) + f"; zero at {'more than 0.25' if o[-1][1] > 0 else f'{z:.2f}'} ({z / u.std():.1f} dex per unit)"); print(f"    all four in one fit (false trends not taken off): gas share {c4[0]:+.3f} +- {e4[0]:.3f}, size {c4[1]:+.3f} +- {e4[1]:.3f}, age {c4[2]:+.3f} +- {e4[2]:.3f}, colour {c4[3]:+.3f} +- {e4[3]:.3f}; without age colour is {c3[2]:+.3f}", flush=True)
C = ["TARGETID", "Z", "DN4000", "DN4000_IVAR", "LOGMSTAR", "FLUX_G", "FLUX_R", "FLUX_Z", "SPECTYPE"]; F = np.concatenate([np.load(f)[C] for f in sorted(glob.glob(os.path.join(Q.EXT, "fjd1_fastspec", "*.npy"))) + sorted(glob.glob(os.path.join(Q.EXT, "desi_dr1_fastspecfit_iron", "*.npy")))]); F = F[np.unique(F["TARGETID"], return_index=True)[1]]
for zc in (0.06, 0.10):
    k = (F["Z"] > 0.01) & (F["Z"] < zc) & (F["DN4000_IVAR"] > 400) & (F["DN4000"] > 0.8) & (F["DN4000"] < 2.5) & (F["LOGMSTAR"] > 8.5) & (F["LOGMSTAR"] < 11.3) & (F["FLUX_G"] > 0) & (F["FLUX_R"] > 0); f = F[k]; g = 2.5 * L10(f["FLUX_R"] / f["FLUX_G"]); ml = f["LOGMSTAR"] - L10(f["FLUX_R"]) - 2 * L10(f["Z"] * (1 + 0.75 * f["Z"])); b = (g > 0.2) & (g < 0.85); g, ml, d, m, z = g[b], ml[b], f["DN4000"][b], f["LOGMSTAR"][b], f["Z"][b]
    X = np.column_stack([np.ones(len(g)), g, g ** 2, m, z, z ** 2]); r = lambda v: v - X @ np.linalg.lstsq(X, v, rcond=None)[0]; a, e = r(d), r(ml); j = abs(e) < 3 * e.std(); p = np.polyfit(a[j], e[j], 1)[0]; bt = [np.polyfit(a[j][i], e[j][i], 1)[0] for i in np.random.default_rng(2).integers(0, j.sum(), (200, j.sum()))]
    print(f"DESI, z below {zc}: {j.sum()} galaxies; star mass per r light at one colour and mass against Dn4000: {p:+.2f} +- {np.std(bt):.2f} dex per unit; scatter of mass per light there {e[j].std():.3f} dex, spread of Dn4000 {a[j].std():.3f}, tie {np.corrcoef(a[j], e[j])[0, 1]:+.2f}")
