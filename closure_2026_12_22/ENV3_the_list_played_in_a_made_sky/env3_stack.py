"""ENV3: measured stacks of ALL and of list V8 (method F, no random points) with 60 sky patches, and made stacks. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from env3_lib import *
NP, NDRAW = 60, 400; DR = np.array([np.bincount(np.random.default_rng(1000 + i).integers(0, NP, NP), minlength=NP) for i in range(NDRAW)], float); MC = 1 + np.mean(Q32.MB); half = lambda v: (np.percentile(v, 84.1, -1) - np.percentile(v, 15.9, -1)) / 2
def measured():
    """patch sums for ALL and list; mean pair weight per lens by photometric redshift and ring"""
    f = os.path.join(W, "measured.npz")
    if os.path.exists(f): z = np.load(f); return {k: z[k] for k in z.files}
    p = E2.load("pool"); Z = [np.load(os.path.join(W2, "sh_V8all_0.npz"))] + [np.load(os.path.join(W, f"shall_{i}.npz")) for i in range(8) if os.path.exists(os.path.join(W, f"shall_{i}.npz"))]; r = np.concatenate([z["rows"] for z in Z]); D = {k: np.concatenate([z[k] for z in Z]).astype(float) for k in ("num", "x", "W", "W2")}; se = float(Z[0]["SE2"]); lm = p["lm"][r]; ok = (cb(lm) >= 0) & (p["zp"][r] > .1) & (p["zp"][r] < .5); r, lm = r[ok], lm[ok]; D = {k: v[ok] for k, v in D.items()}; b, V, zp = cb(lm), p["V"][r], p["zp"][r]
    ra, de = p["ra"][r], p["dec"][r]; n = de > -15; lab = np.zeros(len(r), int); c = [shift(ra) * np.cos(np.radians(de)), de]
    def cut(ix, k, base):
        if k == 1: lab[ix] = base; return base + 1
        v = c[0][ix] if np.ptp(c[0][ix]) >= np.ptp(c[1][ix]) else c[1][ix]; o = np.argsort(v, kind="stable"); m = k // 2; t = int(round(len(ix) * m / k)); return cut(ix[o[t:]], k - m, cut(ix[o[:t]], m, base))
    kn = int(round(NP * n.mean())); assert cut(np.flatnonzero(~n), NP - kn, cut(np.flatnonzero(n), kn, 0)) == NP
    O = {}
    for nm, s in (("all", np.ones(len(r), bool)), ("list", V)):
        i = lab[s] * NBIN + b[s]; O[nm] = np.array([[np.bincount(i, D[k][s][:, q] * f_, NP * NBIN) for q in range(NR)] for k, f_ in (("num", 1.), ("W", 1.), ("W2", se), ("x", 1.))]).transpose(0, 2, 1).reshape(4, NP, NBIN, NR); O["n_" + nm] = np.bincount(b[s], minlength=4)
    ZC = np.arange(.1, .501, .02); j = np.clip(np.digitize(zp, ZC) - 1, 0, 19); O["wz"] = np.array([np.bincount(j, D["W"][:, q], 20) / np.maximum(np.bincount(j, minlength=20), 1) for q in range(NR)]).T
    ce = lambda l, z: np.clip(np.digitize(l, np.arange(8.5, 11, .1)), 0, 30) * 40 + np.digitize(z, np.arange(.1, .5, .04)); O["cl"] = np.bincount(ce(lm[V], zp[V]), minlength=1600); O["ca"] = np.bincount(ce(lm, zp), minlength=1600); np.savez(f, **O); return O
def prof(q): return q[0].sum(0) / q[1].sum(0) / MC, np.sqrt(q[2].sum(0)) / q[1].sum(0) / MC
def draws(q): return np.einsum("dp,pbr->dbr", DR, q[0]) / np.einsum("dp,pbr->dbr", DR, q[1]) / MC
def ranges(y, c, keys=KN): return np.array([(y[..., RIX[k]] * c[..., RIX[k]]).sum((-1, -2)) / c[..., RIX[k]].sum() for k in keys])
def weights(S, Q, lst):
    """weight per made lens and ring"""
    w = Q["wz"][np.clip(((S["zp"] - .1) / .02).astype(int), 0, 19)]
    if lst: ce = np.clip(np.digitize(S["lm"], np.arange(8.5, 11, .1)), 0, 30) * 40 + np.digitize(S["zp"], np.arange(.1, .5, .04)); n = np.bincount(ce[S["iso"]], minlength=1600); w = w * (np.where(S["iso"], Q["cl"][ce] / np.maximum(n[ce], 1), 0))[:, None]
    return w
def stack(S, Q, Y, lst):
    """Y (lens, ring) -> mean per bin and ring, and per quarter of the box"""
    w = weights(S, Q, lst); q = (S["X"][:, 0] > BOX / 2) * 2 + (S["X"][:, 1] > BOX / 2); i = q * 4 + S["b"]; n = np.array([np.bincount(i, w[:, r] * Y[:, r], 16) for r in range(NR)]).T.reshape(4, 4, NR); d = np.array([np.bincount(i, w[:, r], 16) for r in range(NR)]).T.reshape(4, 4, NR); return n.sum(0) / d.sum(0), n / d
def made(Q, cf=1.0, light=None, uncut=False, tag=""):
    """made stacks for all and list: own halo, stars at the centre, surroundings; means over the three directions, and quarters"""
    O = {}
    for a in range(3):
        S = E3sky(a); s = load(f"sur{tag}_{a}_{cf}"); o = load(f"own{tag}_{a}_{cf}"); Y = dict(own=o["halo_uncut" if uncut else "halo"].astype(float), star=o["star"].astype(float), sur=s["res"] + (KAP if light is None else light) * s["light"].astype(float))
        for lst in (0, 1):
            for k, y in Y.items(): O.setdefault((("all", "list")[lst], k), []).append(stack(S, Q, y, lst))
    return {k: (np.mean([x[0] for x in v], 0), np.array([x[1] for x in v])) for k, v in O.items()}
_S = {}
def E3sky(a):
    if a not in _S: _S[a] = load(f"sky_{a}")
    return _S[a]
def spread(q):
    """q (direction, quarter, ...): error of the mean, the directions not independent"""
    return np.sqrt(np.mean(q.var(1, ddof=1) / 4, 0))
