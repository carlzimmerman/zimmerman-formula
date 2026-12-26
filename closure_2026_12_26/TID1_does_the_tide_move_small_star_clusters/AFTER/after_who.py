"""AFTER THE READING, exploratory, no word rests on it. Which stars make the slope, and what is it made of? Followed in the made-up Newton clusters; no real star's motion is opened. The slope is measured against the fixed sky. It is split exactly, with one set of weights, (1) by star: outside the tidal radius now, inside now but gone 59 million years later (beyond 1.5 tidal radii), all others; (2) by motion: what a star does in the frame that turns with the cluster, and what the turning of that frame adds to a star at rest in it.
first program: its made-up clusters laid beside the 664 real ones, as for the test. second program: its made-up clusters (lib1) as they are, half-star radius .2 to .45 tidal radii, over 100 million years old, seen from twelve sides, no star more than 3 tidal radii in front of the middle or behind it (as that program takes them; the first has no such limit).
python3 -B -W ignore after_who.py part 0 4 (.. 3 4) | second | sum      (parts go to _external_data/tid1)
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import glob, json, os, sys, numpy as np
ME = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(ME, ".."))
from tid1_flow import *
GROUPS, KINDS = ("all stars", "outside the tidal radius now", "inside now, gone 59 million years later", "all others"), ("against the sky", "in the turning frame", "added by the turning")
def robust(X, y):
    """line through the speeds, stars far off get no weight -> the weights"""
    b = np.r_[np.median(y), np.zeros(X.shape[1] - 1)]
    for _ in range(25): d = y - X @ b; s = max(1.4826 * np.median(abs(d)), .03); w = np.clip(1 - (d / s / 4) ** 2, 0, None) ** 2; b = np.linalg.solve((X * w[:, None]).T @ X, (X * w[:, None]).T @ y)
    return w
def split(w, p, y, t, g):
    """slope of y with p, and its parts: y = (y - t) + t, stars in the groups g; every part is a share of one and the same sum"""
    c = lambda v: v - (w * v).sum() / w.sum(); p, y, t = c(p), c(y), c(t); I = (w * p * p).sum(); return [(w * p * v)[i].sum() / I for v in (y, y - t, t) for i in g] + [i.mean() for i in g]
def part(k, n):
    c, m = flowload(); z = np.load(os.path.join(BIG, "flow_read.npz")); use, U = pick(c, m, dmax=3000.); ml, mu = faint(c, m, use); ml, mu = dict(zip(c.id, ml)), dict(zip(c.id, mu)); U = U[np.isfinite(U.radial_velocity) & (U.age > 8) & (U.distance_50 < 2000) & U.id.isin(z["id"])].sort_values("id").reset_index(drop=True); L = Library("", None, tmin=15.); ts = np.sort(np.unique(np.round(L.t, 1))); key = {(a, round(float(b), 1)): j for j, (a, b) in enumerate(zip(L.run, L.t))}; R = []
    for r in U.iloc[k::n].itertuples():
        g = np.random.default_rng(int(r.id)); S = side(r.l, r.b, r.distance_50); J, _ = match(L, r.R / r.RJ, r.M, 10 ** (r.age - 6)); X, Y, T, Z = [], [], [], []
        for j in g.permutation(J)[:60]:
            q_ = np.searchsorted(ts, round(float(L.t[j]), 1)) + 3; n_ = key.get((L.run[j], ts[q_])) if q_ < len(ts) else None; muse = min(mu[r.id], .8)
            if n_ is None: continue
            x, v, q = stars(L, j, S, r.RJ, r.M, muse, min(ml[r.id], .8)); i = np.flatnonzero(q["k"] & (L.m[j] > muse))
            if len(x) < 6: continue
            f = r.RJ / q["RJ"]; om = OM * np.sqrt(GN * r.M / r.RJ ** 3 / TX); t = np.stack([-om * x[:, 1], om * x[:, 0], 0 * x[:, 0]], 1); a = lambda s: s - np.median(s, 0); X.append(a(x)); Y.append(a(v)); T.append(a(t)); out = np.linalg.norm(x, axis=1) > r.RJ; gone = np.linalg.norm(L.X[n_][i], axis=1) > 1.5 * q["RJ"]; Z.append(np.where(out, 1, np.where(gone, 2, 3)))
        X, Y, T, Z = map(np.concatenate, (X, Y, T, Z)); y = Y @ S[1]; k_ = abs(y) < WIN; p, b, y, t, Z = (X @ S[1])[k_], (X @ S[2])[k_], y[k_], (T @ S[1])[k_], Z[k_]; w = robust(np.c_[np.ones(len(p)), p, b], y); a = np.arctan2(*(side(r.l, 0., r.distance_50)[1][[1, 0]])); R.append([a] + split(w, p, y, t, [Z > 0, Z == 1, Z == 2, Z == 3]))
    np.savez(os.path.join(BIG, f"tidn_who_{k}.npz"), R=np.array(R))
def second():
    E = os.path.join(BIG, "..", "tid1_blind"); KK, MYR_ = np.sqrt(TX), .9778; F = np.radians(np.arange(0, 180, 15)); R = []
    def middle(x, m):
        c = np.zeros(3)
        for D in (25., 12., 6., 4., 3., 3.):
            i = np.linalg.norm(x - c, axis=1) < D
            if i.sum() < 8: return None
            c = (m[i, None] * x[i]).sum(0) / m[i].sum()
        return c
    def radius(r, m): o = np.argsort(r); M = np.cumsum(m[o]); w = np.flatnonzero(r[o] ** 3 * TX < GN * M); return (GN * M[w[-1]] / TX) ** (1 / 3) if len(w) else 0.
    for f in sorted(glob.glob(os.path.join(E, "lib1_[0-9]*.npz"))):
        z = np.load(f); o = z["x"].astype(float); m = z["m"].astype(float) * float(z["Ms"]); rj = (GN * m.sum() / TX) ** (1 / 3); one = .75 / KK * MYR_; step = int(round(59 / one))
        for k in range(0, len(o) - step, 3):
            if (k + 1) * one < 100: continue
            x, u, x2 = o[k, :, :3] * rj, o[k, :, 3:] * rj * KK, o[k + step, :, :3] * rj; c, c2 = middle(x, m), middle(x2, m)
            if c is None or c2 is None: continue
            x, x2 = x - c, x2 - c2; r, r2 = np.linalg.norm(x, axis=1), np.linalg.norm(x2, axis=1); u = u - np.median(u[r < 4], 0); RJ, RJ2 = radius(r, m), radius(r2, m); t = np.stack([-OM * x[:, 1], OM * x[:, 0], 0 * r], 1); q, h = [], []
            if RJ < 3 or RJ2 < 2: continue
            for a in F:
                e = np.array([np.cos(a), np.sin(a), 0.]); p, b, deep = x @ e, x[:, 2], x @ np.array([-np.sin(a), np.cos(a), 0.]); s = (np.hypot(p, b) < RJ) & (abs(deep) < 3 * RJ) & (m > .3)
                if s.sum() < 20: break
                y = (u + t) @ e; w = robust(np.c_[np.ones(s.sum()), p[s], b[s]], y[s]); out, gone = (r > RJ)[s], (r2 > 1.5 * RJ2)[s]; q.append([a] + split(w, p[s], y[s], (t @ e)[s], [out | ~out, out, ~out & gone, ~out & ~gone])); h.append(np.median(np.hypot(p[s], b[s])) / RJ)
            if len(q) == len(F) and .2 < np.mean(h) < .45: R += q
    np.savez(os.path.join(BIG, "tidn_who_second.npz"), R=np.array(R))
def total():
    J = {}; o = open(os.path.join(ME, "after_who.out"), "w")
    def say(s): print(s); o.write(s + "\n")
    for lab, R in (("first program: made-up Newton clusters laid beside the real ones", np.concatenate([np.load(f)["R"] for f in sorted(glob.glob(os.path.join(BIG, "tidn_who_[0-9]*.npz")))])), ("second program: made-up Newton clusters as they are, from twelve sides", np.load(os.path.join(BIG, "tidn_who_second.npz"))["R"])):
        a = R[:, 0]; X = np.stack([np.cos(a) ** 2, np.sin(a) ** 2, np.sin(2 * a)], 1); d = {}; say(f"{lab} ({len(R)} views). Own motion through space set to zero. km/s per kpc: along the line to the centre, along the turning, first less second, share of the whole difference"); whole = None
        for i, k in enumerate(KINDS):
            for j, g in enumerate(GROUPS): b = 1e3 * np.linalg.lstsq(X, R[:, 1 + 4 * i + j], rcond=None)[0]; whole = b[0] - b[1] if whole is None else whole; d[f"{k}, {g}"] = [float(b[0]), float(b[1]), float(b[0] - b[1])]; say(f"  {k:22s} {g:42s} {b[0]:+6.1f} {b[1]:+6.1f} {b[0] - b[1]:+6.1f}   {(b[0] - b[1]) / whole:+.2f}")
        d["stars"] = [float(v) for v in R[:, 13:17].mean(0)]; say("  shares of the stars: " + ", ".join(f"{g} {v:.2f}" for g, v in zip(GROUPS, d["stars"]))); J[lab.split(":")[0]] = d
    json.dump(J, open(os.path.join(ME, "after_who.json"), "w"), indent=1)
if sys.argv[1] == "part": part(int(sys.argv[2]), int(sys.argv[3]))
elif sys.argv[1] == "second": second()
else: total()
