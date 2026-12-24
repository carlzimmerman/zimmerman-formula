#!/usr/bin/env python3
"""WBJ4, Addendum A: the predicted share again, now with the pair finder's cut on fast pairs. `wbj4.py` predicts how often a pair with a hidden star
changes its motion, but counted hidden stars whose kick would have thrown the pair out of the catalogue. Here a made-up pair counts only if its
orbital speed (thermal orbit at the pair's separation) plus the hidden star's kick stays below the cut (wbj1_cut.py). Also the separations of
the slow hidden stars that WBJ3 would need, which had no stored output.
  python3 -B wbj4_cut.py CATS      -> wbj4_cut.out, wbj4_cut.json      CATS = cats.npz of `wbj1.py data`
Information only; adopts nothing; kappa = 1/2 FITTED."""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
import wbj4 as X
W, TL = X.W, X.TL


def predict(p, k, seed, reps=8, shape="published", cut=True):
    rng = np.random.default_rng(seed); C = p["C"] * k[:, None, None]; n = len(p["d"]); out = {i: [] for i in X.LINE}; kept = []
    pool = W.nz.orbit_pool(1_000_000, np.random.default_rng(3)); vc = 29.7847 * np.sqrt(p["M"] / (p["s"] * 1e3)); plx = 1000 / p["d"]; th = p["s"] * plx              # arcsec
    lim = 4.74047 * p["d"] / 1000 * (.44428 * plx ** 1.5 * th ** -.5 + 2 * p["sig"])
    for _ in range(reps):
        dv, v4, _ = X.hidden(p, rng, shape); oi = W.nz.draw_orbits(pool, p["s"], rng); a = rng.uniform(0, 2 * np.pi, n); u = np.stack([pool["vx"][oi], pool["vy"][oi]], 1) * vc[:, None]
        ok = np.hypot(u[:, 0] + np.cos(a) * v4[:, 0] - np.sin(a) * v4[:, 1], u[:, 1] + np.sin(a) * v4[:, 0] + np.cos(a) * v4[:, 1]) < lim if cut else np.ones(n, bool)
        x = X.chi(dv + X.noise(C, rng), C); kept.append(ok.mean()); [out[i].append(float((x[ok] > X.LINE[i]).mean())) for i in X.LINE]
    return {i: float(np.mean(v)) for i, v in out.items()}, float(np.mean(kept))


def slow(p, seed=77):
    """hidden stars of the published mix with periods over 30 years: distance from their host on the sky (thermal orbits, random view)."""
    rng = np.random.default_rng(seed); n = len(p["d"]); A = []; T = []
    for _ in range(8):
        q = rng.uniform(.02, 1, n); eo = np.clip(rng.uniform(0, 1, n) ** (1 / (1 + TL.GAMMA_E)), 0, TL.EOUT_CAP); top = np.maximum(.342 * (1 - eo) ** 2, .01) * p["s"] * 1e3; r = rng.uniform(.3, 1, n); M = p["M"] * r / (1 + r) * (1 + q); lo = np.full(n, TL.MIN_AINN / 1.495978707e11)
        a = np.exp(rng.uniform(np.log(lo), np.log(np.maximum(top, lo)))); g = np.sqrt(a ** 3 / M) > 30; e = np.sqrt(rng.uniform(0, 1, n)); E = TL.kepler_E(rng.uniform(0, 2 * np.pi, n), e); x, y = a * (np.cos(E) - e), a * np.sqrt(1 - e * e) * np.sin(E); w = rng.uniform(0, 2 * np.pi, n); ci = rng.uniform(-1, 1, n)
        s = np.hypot(x * np.cos(w) - y * np.sin(w), (x * np.sin(w) + y * np.cos(w)) * ci) / p["d"]; A.append(a[g]); T.append(s[g])
    A, T = np.concatenate(A), np.concatenate(T); return dict(share_of_mix=len(A) / 8 / n, median_au=float(np.median(A)), beyond={str(t): float((T > t).mean()) for t in (.05, .1, .2, .5, 1.0)})


def main(cats):
    Z = np.load(cats); J = {}
    for s in "UR":
        p = X.pairs(s, Z); ok = p["ok"]; raw = {k: Z[s + "_raw|" + k] for k in W.COLS}; st = X.B.star_columns(s, raw, ("pmra_error", "pmdec_error")); p["sig"] = np.sqrt(sum(st[c + n][ok] ** 2 for c in ("pmra_error", "pmdec_error") for n in "12") / 2)
        x = X.chi(p["D"], p["C"]); k = X.scale(x, X.bins(p)); x = x / k; J[s] = {}
        for nm, kw in (("without the cut (wbj4.py)", dict(cut=False)), ("with the cut", {}), ("with the cut, inner orbits from 1 day", dict(shape="short")), ("with the cut, hidden stars dark", dict(shape="dark"))):
            h, keep = predict(p, k, 11, **kw); o = {i: float((x > X.LINE[i]).mean()) for i in X.LINE}; f = {i: (o[i] - X.NOISE[i]) / (h[i] - X.NOISE[i]) for i in X.LINE}; e = float(np.sqrt((np.sqrt(o[3] * (1 - o[3]) / len(x)) / (h[3] - X.NOISE[3])) ** 2 + (.5 * (f[3] - f[4])) ** 2))
            J[s][nm] = dict(kept=keep, observed=o, predicted=h, f=f, err=e, word=X.say(f[3], e)); print("%s %-40s kicked pairs that stay in %.3f  change seen %.4f  predicted %.4f  share %.3f +- %.3f  (4 / 5 errors: %.3f / %.3f)  %s" % (s, nm, keep, o[3], h[3], f[3], e, f[4], f[5], X.say(f[3], e)))
        J[s]["slow"] = slow(p); print(s, "hidden stars with periods over 30 years:", J[s]["slow"])
    json.dump(J, open(os.path.join(X.HERE, "wbj4_cut.json"), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1])
