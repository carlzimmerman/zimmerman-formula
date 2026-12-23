#!/usr/bin/env python3
"""GSP2, AFTER THE FACT, second look, changes no word. 1. DESI's star masses against Dn4000 at one colour, with and without mass in the fit, for all galaxies and star-forming ones.
2. The measured rotation curves with a spectrum: gas share alone, beside size, beside size and age.   python3 -B gsp2_after2.py
Information only. Adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import gsp2 as Q, numpy as np, glob, os
import gsh1_edge as E
L10 = np.log10
C = ["TARGETID", "Z", "DN4000", "DN4000_IVAR", "LOGMSTAR", "FLUX_G", "FLUX_R", "SFR"]; F = np.concatenate([np.load(f)[C] for f in sorted(glob.glob(os.path.join(Q.EXT, "fjd1_fastspec", "*.npy"))) + sorted(glob.glob(os.path.join(Q.EXT, "desi_dr1_fastspecfit_iron", "*.npy")))]); F = F[np.unique(F["TARGETID"], return_index=True)[1]]
k = (F["Z"] > 0.01) & (F["Z"] < 0.10) & (F["DN4000_IVAR"] > 400) & (F["DN4000"] > 0.8) & (F["DN4000"] < 2.5) & (F["LOGMSTAR"] > 8.5) & (F["LOGMSTAR"] < 11.3) & (F["FLUX_G"] > 0) & (F["FLUX_R"] > 0); f = F[k]; g = 2.5 * L10(f["FLUX_R"] / f["FLUX_G"]); L = L10(f["FLUX_R"]) + 2 * L10(f["Z"] * (1 + 0.75 * f["Z"])); ml = f["LOGMSTAR"] - L
for lab, cut in (("all", (g > 0.2) & (g < 0.85)), ("g - r below 0.65", (g > 0.2) & (g < 0.65)), ("Dn4000 below 1.5", (g > 0.2) & (g < 0.85) & (f["DN4000"] < 1.5))):
    for fix, m in (("mass", f["LOGMSTAR"]), ("light", L), ("neither", None)):
        G, y, d, z = g[cut], ml[cut], f["DN4000"][cut], f["Z"][cut]; X = np.column_stack([np.ones(len(G)), G, G ** 2, z, z ** 2] + ([m[cut]] if m is not None else [])); r = lambda v: v - X @ np.linalg.lstsq(X, v, rcond=None)[0]; a, e = r(d), r(y); j = abs(e) < 3 * e.std(); print(f"DESI, {lab}, {fix} held: {j.sum()} galaxies, star mass per r light against Dn4000 at one colour {np.polyfit(a[j], e[j], 1)[0]:+.2f} dex per unit")
old = E.mk; E.mk = lambda n, D_, a, *r: dict(old(n, D_, a, *r), at=(a["ra"], a["dec"], a["z"] * Q.C_ if a["z"] > 0 else np.nan)); T = E.atlas(); G = E.prep(E.apertif(T) + E.wallaby(T)); P = np.array([q["at"] for q in G]); S = Q.spectra(); m = Q.fibres(P[:, 0], P[:, 1], P[:, 2], S); G = [q for q, i in zip(G, m) if i >= 0]; d = S[m[m >= 0], 4]; n = len(G)
x, mb = (np.array([q[a] for q in G]) for a in ("x", "mb")); s = L10([q["Rd"] for q in G]); rng = np.random.default_rng(5); W = np.stack([np.bincount(rng.integers(0, n, n), minlength=n) for _ in range(300)]).astype(float)
for ft, a0 in Q.A0.items():
    e = E.misses(G, "law", a0)[0]; mock = [E.misses(E.fake(G, rng, a0), "law", a0)[0] for _ in range(20)]
    for lab, c in (("gas share alone", [x]), ("beside size", [x, s]), ("beside size and age", [x, s, d])):
        f_ = lambda y, W=None: Q.fit(y, c, mb, W, step=0.5, need=5); p = f_(e)[0] - np.mean([f_(y)[0] for y in mock], 0); r = f_(e, W).std(0); print(f"curves [{ft}] n {n}, {lab}: gas share {p[0]:+.3f} +- {r[0]:.3f}" + (f", age {p[2]:+.3f} +- {r[2]:.3f}" if len(c) > 2 else ""))
