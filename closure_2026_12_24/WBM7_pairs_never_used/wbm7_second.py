#!/usr/bin/env python3
"""WBM7, a check by the checker with own code: no star shared with earlier pairs; how fast the new strong-pull pairs are against plain Newton orbits, and by redness; the new weak pairs beside new strong ones. After the reading; no vote.
  python3 -B wbm7_second.py     -> wbm7_second.out (by redirect).  Information only; kappa = 1/2 FITTED; footings never pooled."""
import os
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); B = os.path.join(R, "_external_data"); rng = np.random.default_rng(7)
N, r, S = np.load(B + "/wbm7/pairs7.npz"), np.load(B + "/wbm7/red7.npz"), np.load(B + "/wbm_shared/pairs.npz"); T = [np.load(B + f"/wbm_shared/trials_{s}.npz") for s in "UR"]
ids = lambda z, k: np.concatenate([z[f"{k}|source_id1"], z[f"{k}|source_id2"]]); new = ids(N, "N_main"); old = np.concatenate([ids(S, k) for k in ("U_main", "R_main")] + [np.concatenate([t["i1"][t["reg"]], t["i2"][t["reg"]]]) for t in T])
print("weak-pull set:", len(new) // 2, "pairs; each star once:", len(np.unique(new)) == len(new), "; stars also in an earlier wide pair:", int(np.isin(new, old).sum()), "; in an earlier close pair:", int(np.isin(new, np.concatenate([ids(S, "cU_main"), ids(S, "cR_main")])).sum()))


def u(z, k):
    M = z[f"{k}|M1_msun"] + z[f"{k}|M2_msun"]; s = z[f"{k}|sep_kAU"]; return z[f"{k}|v_perp_kms"] / (29.7847 * np.sqrt(M / (s * 1e3))), 6.6743e-11 * M * 1.98892e30 / (s * 1.495978707e14) ** 2, s


def newton(al, n=600000, cut=True):
    """scaled speeds at fixed projected separation: e^alpha, sizes a^-1.6, no noise, no hidden stars; the middle and its change by noise"""
    e = rng.random(n) ** (1 / (al + 1)) * .99; M = rng.random(n) * 2 * np.pi; E = M + e * np.sin(M)
    for _ in range(60): E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    q = np.sqrt(1 - e * e); w, c = rng.random(n) * 2 * np.pi, rng.random(n) * 2 - 1; p = lambda x: np.stack([x[0] * np.cos(w) - x[1] * np.sin(w), (x[0] * np.sin(w) + x[1] * np.cos(w)) * c])
    s = np.hypot(*p((np.cos(E) - e, q * np.sin(E)))); v = p((-np.sin(E), q * np.cos(E))) / (1 - e * np.cos(E)) * np.sqrt(s); return v, s ** .6


def mid(x, w=None):
    if w is None: return np.median(x)
    i = np.argsort(x); c = np.cumsum(w[i]); return x[i][np.searchsorted(c, c[-1] / 2)]


v, w = newton(1.32); base = {sg: mid(np.hypot(*(v + rng.normal(size=v.shape) * sg)), w) for sg in (0, .05, .1, .15)}; print("plain Newton orbits, alpha 1.32, middle scaled speed with noise 0, .05, .10, .15:", {k: round(float(a), 4) for k, a in base.items()})
for k, z, nm in (("cN_main", N, "new close, 0.5 to 2"), ("cU_main", S, "old close near"), ("cR_main", S, "old close far")):
    x, g, s = u(z, k); m = s > .5; t = mid(x[m]); e = 1.25 * x[m].std() / m.sum() ** .5; print(f"{nm:22s} {m.sum():6d} pairs: middle {t:.4f} +- {e:.4f}, over plain Newton with noise .05 / .10: {t / base[.05]:.3f} / {t / base[.1]:.3f}")
x, g, s = u(N, "cN_main"); red = np.maximum(r["cN1"], r["cN2"]); q = np.nanquantile(red, [0, .2, .4, .6, .8, 1]); print("new close pairs by the redder star's colour excess, fifths:", " ".join(f"{np.nanmean(red[(red >= a) & (red <= b)]):+.2f}:{mid(x[(red >= a) & (red <= b)]) / base[.1]:.3f}" for a, b in zip(q[:-1], q[1:])))
x, g, s = u(N, "N_main"); red = np.maximum(r["N1"], r["N2"])
for f, a0 in (("canonical", 9.3603e-11), ("alt", 1.1303e-10)):
    for nm, m in (("all", np.ones(len(x), bool)), ("no star redder by 0.05", red < .05)):
        a, b = x[m & (g < a0)], x[m & (g > 4 * a0)]; e = np.hypot(1.25 * a.std() / a.mean() / len(a) ** .5, 1.25 * b.std() / b.mean() / len(b) ** .5); print(f"{f:9s} new wide pairs, {nm:22s}: ln(middle below a0 / middle above 4 a0) = {np.log(mid(a) / mid(b)):+.3f} +- {e:.3f}   ({len(a)} and {len(b)}, not matched)")
