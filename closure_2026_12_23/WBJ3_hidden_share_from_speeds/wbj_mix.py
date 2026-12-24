#!/usr/bin/env python3
"""The engine of WBJ3, WBJ5 and WBJ6 (rules: their FROZEN_CRITERIA.md, 204e55631e): mock pairs drawn once per sample, with orbital motion, noise
and hidden-star kick kept apart, then re-weighted into any mixture; multinomial fit of the scaled speeds in bins of acceleration.
  python3 -B wbj_mix.py draws CATS OUT NPROC SET ...        SET: U R U_raw R_raw cU cR   (c = close pairs, 0.3 to 2 kAU)
  python3 -B wbj_mix.py long  CATS OUT NPROC SET:CASE ...   CASE: N Bcanonical Balt (share 0.179, made the long way) or N0 Bcanonical0 Balt0 (none)
CATS = cats.npz of `wbj1.py data`; OUT is outside the repository. Skies: WBJ1's functions, with the builder's cut on fast pairs.
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import csv, os, time
import multiprocessing as mp
import numpy as np
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "WBJ1_two_samples_ordinary_causes"))
import wbj1 as W, wbj1_cut  # noqa: E402
wbj1_cut.patch(W.M); H, M, nz, wbp, TL = W.H, W.M, W.nz, W.wbp, W.TL
CLOSE = {"cU": os.path.join(W.W, "dr4_extract_bulk/sx1/sx1_sample_U.csv"), "cR": os.path.join(W.ROOT, "_external_data/dr4pz1_inputs/asx1_sample_V_copy.csv")}
KDRAW = {"U": 48, "R": 32, "U_raw": 32, "R_raw": 24, "cU": 24, "cR": 32}
ZG = 9.36e-11 * 10 ** np.array([-1.5, -1.1, -.8, -.5, -.2, .1, .5, 1.0, 2.2])                                    # acceleration bins, m/s^2 (the pipeline's)
ZS = np.array([.3, .55, 1.0, 1.4, 2.0])                                                                          # separation bins of the close pairs, kAU
VB = np.array([0, .15, .25, .35, .45, .55, .65, .75, .85, .95, 1.05, 1.15, 1.25, 2 ** .5, 1.55, 1.7, 2.0, 2.5, 3.5, 6.0])
LF = np.linspace(np.log(.01), np.log(10), 461); ALPH = np.array([0, .5, 1, 1.5, 2, 2.5]); GL = W.GL


# ---------------------------------------------------------------- samples
def close_catalogue(s, cats):
    """close pairs with WBJ1's star-by-star parallax correction (mean of the 8 nearest of U's stars)."""
    rows = [r for r in csv.DictReader(open(CLOSE[s])) if 0.3 < float(r["sep_kAU"]) < 2.0]
    c = {k: np.array([int(r[k]) if k.startswith("source_id") else float(r[k] or "nan") for r in rows]) for k in W.COLS if k != "R_chance"}; c["R_chance"] = np.zeros(len(rows))
    b = s[1]; S = np.load(os.path.join(W.EXT[b], "stage_A.npz")); sid = S["source_id"]; o = np.argsort(sid); st = {}
    A = {f: S[f] for f in ("parallax", "phot_g_mean_mag", "bp_rp", "ra", "dec")}
    for n in "12":
        k = o[np.searchsorted(sid[o], c["source_id" + n])]; assert np.all(sid[k] == c["source_id" + n])
        for f in A:
            st[f + n] = A[f][k].astype(float)
    mg = {n: st["phot_g_mean_mag" + n] + 5 * np.log10(st["parallax" + n] / 100) for n in "12"}; X = np.concatenate([mg["1"], mg["2"]]); Y = np.concatenate([st["bp_rp1"], st["bp_rp2"]])
    for n in "12":                                                       # a star without a colour gets the median colour of the 201 nearest in absolute magnitude
        for i in np.flatnonzero(~np.isfinite(st["bp_rp" + n])):
            q = np.where(np.isfinite(Y), abs(X - mg[n][i]), np.inf); st["bp_rp" + n][i] = np.median(Y[np.argpartition(q, 200)[:201]])
    cU, sU = W.load("U"); B = {int(r["source_id"]): float(r["tentative_parallax_bias"]) for r in csv.DictReader(open(W.BIAS))}
    bias = W.predicted(sU, {n: np.array([B[i] for i in cU["source_id" + n]]) for n in "12"}, st, False); z = W.corrected(c, st, {n: np.zeros(len(rows)) for n in "12"})
    print(s, len(rows), "close pairs; formulas give the catalogue back within", max(float(np.max(abs(z[k] / c[k] - 1))) for k in ("sep_kAU", "d_pc", "M1_msun", "v_perp_kms")))
    return W.corrected(c, st, bias), bias


def close_mask(o, star, dwin):
    p1, p2 = o["p1"], o["p2"]; e1, e2 = star["parallax_error1"], star["parallax_error2"]
    with np.errstate(invalid="ignore", divide="ignore"):
        sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2)
        ok = (o["dist"] >= dwin[0]) & (o["dist"] < dwin[1]) & (p1 / e1 >= 40) & (p2 / e2 >= 40) & (p1 > 0) & (p2 > 0) & (abs(1000 / p1 - 1000 / p2) < np.minimum(4 * sd, 8))
        return ok & (o["sep_au"] > 300) & (o["sep_au"] < 2000) & (o["Mt"] > 0.464) & (o["Mt"] < 4.31) & wbj1_cut.allowed(o, star)


def close_orbits(pool, s, rng, lo=0.1, hi=60.0):
    u, V = pool["u"], pool["W"]; i0, i1 = np.searchsorted(u, s / hi, "left"), np.searchsorted(u, s / lo, "right")
    return np.clip(np.searchsorted(V, V[i0] + rng.random(len(s)) * (V[i1] - V[i0]), "right") - 1, i0, i1 - 1)


def pool_with_e():
    """the registered orbit pool, and the eccentricity of each of its orbits (its own random numbers, traced)."""
    class R:
        def __init__(s): s.r, s.got = np.random.default_rng(M.POOL_SEED), []
        def uniform(s, *a):
            x = s.r.uniform(*a); s.got.append(x); return x
    r = R(); pool = nz.orbit_pool(nz.NPOOL, r); e = np.sqrt(r.got[0]); E = r.got[1].copy()
    for _ in range(60):
        E -= (E - e * np.sin(E) - r.got[1]) / (1 - e * np.cos(E))
    Om, w, ci = r.got[2], r.got[3], r.got[4]; x, y = np.cos(E) - e, np.sqrt(1 - e ** 2) * np.sin(E); X = x * np.cos(w) - y * np.sin(w); Y = (x * np.sin(w) + y * np.cos(w)) * ci
    u = np.hypot(X, Y); o = np.argsort(u); assert np.max(abs(u[o] - pool["u"])) < 1e-6; pool["e"] = e[o]
    return pool


def setup(cats, s, pool):
    raw = s.endswith("_raw"); b = s.replace("_raw", "").replace("c", "")
    if s[0] == "c":
        c, bias = close_catalogue(s, cats); M.cut_mask = close_mask; M.vt_cut_pass = lambda o, star, L1, L2, idx, r: np.ones(len(idx), bool); nz.draw_orbits = close_orbits
    else:
        Z = np.load(cats); t = b + ("_raw|" if raw else "_cor|"); c = {k: Z[t + k] for k in W.COLS}; bias = {n: Z["b" + b + n] * (0 if raw else 1) for n in "12"}
    star = M.load_star_errors(os.path.join(W.EXT[b], "stage_A.npz"), os.path.join(W.EXT[b], "stage_G_corr_primary.npz"), c["source_id1"], c["source_id2"], missing_corr_zero=s[0] == "c")
    for n in "12":
        star["bias" + n] = bias[n]
    star = {k: v for k, v in star.items() if isinstance(v, np.ndarray)}
    GL.update(c=c, star=star, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"), pool=pool, dw=W.DWIN[b])
    return c


def accepted(k, case, ginf, a0):
    """WBJ1's sky, up to the accepted draw of every pair."""
    c, star, L1, L2, pool, dw = (GL[x] for x in ("c", "star", "L1", "L2", "pool", "dw")); c = {q: v for q, v in c.items() if q != "v_perp_kms"}
    n = len(c["sep_kAU"]); rng = np.random.default_rng(M.SEED0 + k); oi = nz.draw_orbits(pool, c["sep_kAU"], rng); z1, z2, zv = (rng.standard_normal((n, 3)) for _ in range(3))
    sr, kr = np.random.default_rng([M.SEED0 + k, 77, 0]), np.random.default_rng([M.SEED0 + k, 88]); num = W.hidden(case, kr, n); kick = W.kicks(c, num, kr); todo = np.arange(n)
    sub = lambda d, i: {q: (v[i] if isinstance(v, np.ndarray) and v.ndim and len(v) == n else v) for q, v in d.items()}
    for _ in range(M.SEL_ITERS):
        cs, ss = sub(c, todo), sub(star, todo); o = W.as_seen(W.observe(cs, ss, L1[todo], L2[todo], pool, oi[todo], z1[todo], z2[todo], zv[todo], kick[todo], ginf, a0), ss)
        ok = M.cut_mask(o, ss, dw); j = np.flatnonzero(ok); okv = np.zeros(len(todo), bool)
        if len(j):
            okv[j] = M.vt_cut_pass(o, ss, L1[todo], L2[todo], j, sr)
        todo = todo[~(ok & okv)]; m = len(todo)
        if not m:
            break
        oi[todo] = nz.draw_orbits(pool, c["sep_kAU"][todo], sr); z1[todo], z2[todo], zv[todo] = (sr.standard_normal((m, 3)) for _ in range(3)); kick[todo] = W.kicks(sub(c, todo), num[todo], kr)
    return c, star, oi, z1, z2, zv, kick, kr


def one_draw(k):
    c, star, oi, z1, z2, zv, _, kr = accepted(k, {}, None, None); P = GL["pool"]; n = len(oi)
    a = M.mock_core(c, star, GL["L1"], GL["L2"], oi, P, z1, z2, zv, boost=np.ones(n)); b = M.mock_core(c, star, GL["L1"], GL["L2"], oi, P, z1, z2, zv, boost=np.zeros(n))
    conv = 4.74047 * a["dist"] / np.sqrt(H.G * a["Mt"] * H.MSUN / (a["sk"] * H.KAU)); rest = b["pm1"] - b["pm2"]; orb = a["pm1"] - a["pm2"] - rest
    s = np.sqrt((star["pmra_error1"] ** 2 + star["pmra_error2"] ** 2 + star["pmdec_error1"] ** 2 + star["pmdec_error2"] ** 2) / 2)
    lim = (0.44428 * (a["p1"] + star["bias1"]) ** 1.5 * a["th"] ** -0.5 + 2 * s) * conv; kick = W.kicks(c, np.ones(n, int), kr); ku = conv / (4.74047 * c["d_pc"] / 1000)
    g3 = H.G * (c["M1_msun"] + c["M2_msun"]) * H.MSUN / M.r3d_of(c, P, oi) ** 2; f = lambda x: x.astype(np.float32)
    return dict(orb=f(orb * conv[:, None]), rest=f(rest * conv[:, None]), kick=f(kick * ku[:, None]), ku=f(ku), lim=f(lim), g3=g3, gN=a["gN"], sk=f(a["sk"]), e=f(P["e"][oi]), gauss=f(kr.standard_normal((n, 2))), u=f(kr.random(n)))


def one_long(a):
    k, case, ginf, a0 = a; c, star, oi, z1, z2, zv, kick, _ = accepted(k, case, ginf, a0); o = W.observe(c, star, GL["L1"], GL["L2"], GL["pool"], oi, z1, z2, zv, kick, ginf, a0)
    return o["vt"].astype(np.float32), o["gN"], o["sk"].astype(np.float32)


# ---------------------------------------------------------------- model
MINBIN = 80


def n_draws(D):
    """how many times the sample was drawn."""
    return int(D["n_draws"])


class Mix:
    """histograms of every component on a grid of boosts and eccentricity slopes. mode 'law': boost A of the registered shape; 'pull': factor G on the
    pull where the true acceleration is below a0; 'false': factor F on the pull beyond a separation."""
    def __init__(self, path, mode, foot="canonical", kinds=("published",), kfac=1.0, step=1.0, zones="g"):
        D = np.load(path); D = {k: D[k] for k in D.files}; self.mode = mode; self.kinds = list(kinds)
        self.grid = np.arange(-1, 2.01, .25) if mode == "law" else np.array([.5, .6, .7, .8, .9, 1, 1.1, 1.2, 1.3, 1.45, 1.6, 1.8, 2.0]); a0 = H.FOOT[foot]
        z = np.digitize(D["gN"], ZG) - 1 if zones == "g" else np.digitize(D["sk"], ZS) - 1; self.nz = nzn = len(ZG if zones == "g" else ZS) - 1; good = (z >= 0) & (z < nzn)
        q = (1 + ALPH)[:, None] / 2 * np.maximum(D["e"], .02)[None] ** (ALPH[:, None] - 1); nb = len(LF) - 1; self.C = np.zeros((len(self.grid), len(ALPH), len(self.kinds) + 1, nzn, nb + 1))
        shape = wbp.y_extN(a0) / (wbp.y_extN(a0) + D["g3"] / a0) * (W.FLOOR[foot] - 1)
        add = [None] + [D["kick"] * kfac if k == "published" else D["gauss"] * (float(k) * D["ku"])[:, None] for k in self.kinds]
        for i, x in enumerate(self.grid):
            b = 1 + x * shape if mode == "law" else np.where(D["g3"] < a0, np.sqrt(x), 1.0) if mode == "pull" else np.where(D["sk"] > step, np.sqrt(x), 1.0); core = D["orb"] * b[:, None] + D["rest"]
            for j, ad in enumerate(add):
                v = np.hypot(*(core if ad is None else core + ad).T); ok = good & (v < D["lim"]) & (v < 6) & (v > .01); t = z[ok] * nb + np.clip(((np.log(v[ok]) - LF[0]) / (LF[1] - LF[0])).astype(int), 0, nb - 1)
                for m in range(len(ALPH)):
                    self.C[i, m, j, :, 1:] = np.bincount(t, q[m][ok], nzn * nb).reshape(nzn, nb).cumsum(1)
        self.keep = np.bincount(z[good], minlength=nzn) / n_draws(D) >= MINBIN    # the pipeline's rule: bins with fewer than 80 pairs are left out
        self.C /= np.maximum(self.C[..., -1:], 1e-300); v = np.minimum(D["lim"], 6) * np.sqrt(D["u"]); ok = good & (v > .01)      # unrelated pairs: even in velocity space up to the cut
        r = D["sk"] ** 1.6; t = z[ok] * nb + np.clip(((np.log(v[ok]) - LF[0]) / (LF[1] - LF[0])).astype(int), 0, nb - 1); self.U = np.zeros((nzn, nb + 1)); self.U[:, 1:] = np.bincount(t, None, nzn * nb).reshape(nzn, nb).cumsum(1); self.U /= np.maximum(self.U[:, -1:], 1e-300)
        self.rho = np.array([r[good & (z == i)].mean() if (good & (z == i)).any() else 0 for i in range(nzn)]) / r[good].mean(); self.zones = zones

    def data(self, vt, gN, sk, vmax=6.0):
        z = np.digitize(gN, ZG) - 1 if self.zones == "g" else np.digitize(sk, ZS) - 1; ok = (z >= 0) & (z < self.nz) & (vt < vmax)
        return np.histogram2d(z[ok], vt[ok], [np.arange(self.nz + 1) - .5, VB])[0] * self.keep[:, None]

    def prob(self, x, al, scale, shares, c, vmax=6.0, near=None):
        """shares: one per kind; near: another set for the two fastest-accelerated bins."""
        g = self.grid; i = int(np.clip(np.searchsorted(g, x) - 1, 0, len(g) - 2)); a = (x - g[i]) / (g[i + 1] - g[i]); j = int(np.clip(np.searchsorted(ALPH, al) - 1, 0, len(ALPH) - 2)); b = (al - ALPH[j]) / (ALPH[j + 1] - ALPH[j])
        e = np.clip((np.log(np.maximum(VB, 1e-9) / scale) - LF[0]) / (LF[1] - LF[0]), 0, len(LF) - 1); k = np.minimum(e.astype(int), len(LF) - 2); t = e - k; at = lambda C: C[..., k] * (1 - t) + C[..., k + 1] * t
        X = (1 - a) * ((1 - b) * at(self.C[i, j]) + b * at(self.C[i, j + 1])) + a * ((1 - b) * at(self.C[i + 1, j]) + b * at(self.C[i + 1, j + 1])); w = np.repeat(np.asarray(shares, float)[:, None], self.nz, 1)
        if near is not None:
            w[:, -2:] = np.asarray(near, float)[:, None]
        P = np.diff(np.maximum(1 - w.sum(0), 0)[:, None] * X[0] + (w[:, :, None] * X[1:]).sum(0) + c * self.rho[:, None] * at(self.U), axis=1); P = np.maximum(P, 1e-9)
        if vmax < 6:
            P = P * (VB[1:] <= vmax + 1e-9)
        return P / P.sum(1, keepdims=True)


def nll(n, P):
    return -float((n * np.log(np.maximum(P, 1e-12))).sum())


def fit(mx, n, al=None, chance=True, vmax=6.0, apart=False, x=None, start=None, scale=None):
    """best fit; x fixed if given. Returns dict(x, al, scale, shares, c, nll, p)."""
    K = len(mx.kinds); lo, hi = mx.grid[0], mx.grid[-1]; names = ["x"] * (x is None) + ["al"] * (al is None) + ["s"] * (scale is None) + ["f%d" % i for i in range(K)] + ["n%d" % i for i in range(K if apart else 0)] + ["c"] * chance
    B = dict(x=(lo, hi), al=(0, 2.5), s=(.85, 1.2), c=(0, .15)); B.update({"f%d" % i: (0, .9) for i in range(K)}); B.update({"n%d" % i: (0, .9) for i in range(K)}); u = np.array([1.0 if q in ("x", "al") else .05 if q == "s" else .1 if q[0] in "fn" else .01 for q in names])

    def un(p):
        d = dict(zip(names, p * u)); return (x if x is not None else d["x"], al if al is not None else d["al"], scale if scale is not None else d["s"], [d["f%d" % i] for i in range(K)], d.get("c", 0.0), [d["n%d" % i] for i in range(K)] if apart else None)

    def val(p):
        X, a, s, f, c, nr = un(p); over = max(sum(f) - .95, 0) + (max(sum(nr) - .95, 0) if nr else 0); return nll(n, mx.prob(X, a, s, f, c, vmax, nr)) + 1e5 * over ** 2
    best = None; s0 = dict(x=1.0 if mx.mode != "law" else .5, al=1.2, s=1.02, c=.003); s0.update({"f%d" % i: .1 / K for i in range(K)}); s0.update({"n%d" % i: .1 / K for i in range(K)})
    starts = [start] if start is not None else [s0, dict(s0, x=(1.3 if mx.mode != "law" else 0.0), al=1.0, s=1.0, **{"f%d" % i: .3 / K for i in range(K)})]
    for st in starts:
        r = minimize(val, np.array([np.clip(st[q], *B[q]) for q in names]) / u, method="L-BFGS-B", bounds=[(B[q][0] / k, B[q][1] / k) for q, k in zip(names, u)], options=dict(maxiter=300, eps=1e-4, ftol=1e-11))
        if best is None or r.fun < best.fun:
            best = r
    X, a, s, f, c, nr = un(best.x); d = dict(zip(names, (best.x * u).tolist())); d.setdefault("x", X)
    return dict(x=float(X), al=float(a), scale=float(s), shares=[float(q) for q in f], near=nr, c=float(c), nll=float(best.fun), start=d)


def error(mx, n, b, d, **kw):
    """half-width of the profile where it has risen by 0.5, from two points each side, from the curvature."""
    out = []
    for sg in (-1, 1):
        x = b["x"] + sg * d
        if mx.grid[0] <= x <= mx.grid[-1]:
            r = fit(mx, n, x=x, start=b["start"], **kw)["nll"] - b["nll"]; out.append(d / np.sqrt(2 * max(r, 1e-6)))
    return float(np.mean(out))


def share_error(mx, n, b, i=0, d=.03, **kw):
    """the same for a share: the likelihood with the share held, all else free, by a stiff spring."""
    out = []
    for sg in (-1, 1):
        t = b["shares"][i] + sg * d
        if t < 0:
            continue
        K = len(mx.kinds); f0 = b["start"]
        def val(p):
            X, a, s, c = p[0], p[1], p[2] * .05, p[3] * .01; return nll(n, mx.prob(X, a, s, [t], c, kw.get("vmax", 6.0)))
        assert K == 1
        r = minimize(val, [b["x"], b["al"], b["scale"] / .05, b["c"] / .01], method="L-BFGS-B", bounds=[(mx.grid[0], mx.grid[-1]), (0, 2.5), (.85 / .05, 1.2 / .05), (0, 15)], options=dict(maxiter=300, eps=1e-4, ftol=1e-11)); out.append(d / np.sqrt(2 * max(r.fun - b["nll"], 1e-6)))
    return float(np.mean(out))


def deviance(n, P):
    mu = P * n.sum(1, keepdims=True); m = n > 0; return 2 * float((n[m] * np.log(n[m] / mu[m])).sum())


def _good(a):
    mx, N, P, kw, seed, st = a; r = np.random.default_rng(seed); n = np.stack([r.multinomial(int(k), p) for k, p in zip(N, P)]).astype(float); b = fit(mx, n, start=st, **kw)
    return deviance(n, mx.prob(b["x"], b["al"], b["scale"], b["shares"], b["c"], kw.get("vmax", 6.0), b["near"]))


def goodness(mx, n, b, nproc=5, reps=200, **kw):
    P = mx.prob(b["x"], b["al"], b["scale"], b["shares"], b["c"], kw.get("vmax", 6.0), b["near"]); d = deviance(n, P); global _MX; _MX = mx
    with mp.get_context("fork").Pool(nproc) as p:
        r = np.array(p.map(_good_f, [(n.sum(1), P, kw, 100 + i, b["start"]) for i in range(reps)], chunksize=4))
    return dict(p=float((r >= d).mean()), deviance=round(d, 1), expected=round(float(r.mean()), 1))


def _good_f(a):
    return _good((_MX,) + a)


# ---------------------------------------------------------------- command line
def main(a):
    what, cats, out, nproc = a[0], a[1], a[2], int(a[3]); os.makedirs(out, exist_ok=True); H.models(); pool = pool_with_e(); base = (M.cut_mask, M.vt_cut_pass, nz.draw_orbits)
    for job in a[4:]:
        t0 = time.time(); M.cut_mask, M.vt_cut_pass, nz.draw_orbits = base; s, case = (job.split(":") + [""])[:2]; setup(cats, s, pool)
        with mp.get_context("fork").Pool(nproc) as P:
            if what == "draws":
                R = P.map(one_draw, range(20000, 20000 + KDRAW[s]), chunksize=1); np.savez(os.path.join(out, "draws_%s.npz" % s), n_draws=KDRAW[s], **{k: np.concatenate([r[k] for r in R]) for k in R[0]})
                c = GL["c"]; g, v = W.arr(c); np.savez(os.path.join(out, "real_%s.npz" % s), vt=v, gN=g, sk=c["sep_kAU"], d=c["d_pc"])
            else:
                foot = case.replace("0", "")[1:]; f = {} if case.endswith("0") else dict(f=W.F0); R = P.map(one_long, [(30000 + i, f, W.FLOOR[foot] if foot else None, H.FOOT[foot] if foot else None) for i in range(24)], chunksize=1)
                np.savez(os.path.join(out, "long_%s_%s.npz" % (s, case)), vt=np.stack([r[0] for r in R]), gN=np.stack([r[1] for r in R]), sk=np.stack([r[2] for r in R]))
        print("%s %s: %d pairs, %.0f s" % (what, job, len(GL["c"]["d_pc"]), time.time() - t0), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
