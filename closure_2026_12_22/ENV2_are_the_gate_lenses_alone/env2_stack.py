"""ENV2: from per-lens ring sums to profiles, the three ranges, R and its error. Same draws of sky patches for every sample, so that the overlap of the samples is in the error.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from env2_lib import *
NP, NDRAW = 60, 300; DR = np.array([np.bincount(np.random.default_rng(1000 + i).integers(0, NP, NP), minlength=NP) for i in range(NDRAW)], float)
_P = {}
def pool():
    if not _P: _P.update(load("pool"))
    return _P
def shear(job): return load(f"sh_{job}_0")
def chance():
    """for every lens of either list in the north: one over the chance that such a lens has a real redshift, by mass bin, brightness and bright galaxies within 1 and 3 arcmin (any redshift). DESI misses lenses in crowded places (DEPARTURES D17)"""
    if "ipw" not in _P:
        from scipy.spatial import cKDTree
        p = pool(); q = np.flatnonzero(p["ok"] & (p["dec"] > -15)); T = cKDTree(unit(p["ra"][q], p["dec"][q])); w = np.zeros((2, len(p["ra"])))
        for i, (L, lm) in enumerate((("V", p["lm"]), ("G", p["lmW"]))):
            r = np.flatnonzero(p[L] & (p["dec"] > -15) & (cb(np.nan_to_num(lm)) >= 0)); X = unit(p["ra"][r], p["dec"][r]); n1, n3 = (T.query_ball_point(X, 2 * np.sin(m / 120 * D2R), return_length=True) - 1 for m in (1, 3)); h = np.isfinite(p["zs"][r]); y = n3 + np.random.default_rng(1).random(len(r)) * .9
            k = cb(lm[r]) * 1000 + np.digitize(p["r"][r], [18, 19, 19.5, 19.8]) * 100 + np.minimum(n1, 3) * 10 + np.digitize(y, np.quantile(y, [.2, .4, .6, .8])); u = np.unique(k, return_inverse=True)[1]; w[i, r] = np.bincount(u)[u] / np.maximum(np.bincount(u, h)[u], 1)
        _P["ipw"] = w
    return _P["ipw"]
def setup(job="spec", lst="V8", dist="real", ipw=False):
    """lenses of a list in the four mass bins. b: bin by the catalogue mass; m, z: mass and redshift at the distance used, for the weights"""
    p, S = pool(), shear(job); r = S["rows"]; lm = p["lm"][r] if lst == "V8" else p["lmW"][r]; k = p["V" if lst == "V8" else "G"][r] & (cb(np.nan_to_num(lm)) >= 0); r, lm = r[k], lm[k]; sh = p["lms"][r] - p["lm"][r]
    D = {q: S[q][k].astype(float) for q in ("num", "x", "W", "W2", "rot")}; D.update(SE2=float(S["SE2"]), row=r, lm=lm, b=cb(lm), m=lm + sh if dist == "real" else lm, zs=p["zs"][r], z=p["zs"][r] if dist == "real" else p["zp"][r], p=p["patch"][r]); D["cell"] = D["b"] * 1000000 + np.clip(((D["m"] - 7) / .1).astype(int), 0, 99) * 1000 + (D["z"] / .04).astype(int); D["u"] = np.unique(D["cell"], return_inverse=True)[1]; D["q"] = chance()[0 if lst == "V8" else 1][r] if ipw else np.ones(len(r)); return D
def match(D, sel, ref):
    """weights for sel and for ref, over the cells of mass and redshift where both have lenses; sel gets ref's distribution"""
    n = D["u"].max() + 1; q = D["q"]; a, b = np.bincount(D["u"][sel], q[sel], n), np.bincount(D["u"][ref], q[ref], n); ok = (a > 0) & (b > 0); f = np.where(ok, b / np.where(ok, a, 1), 0.); return np.where(sel, q * f[D["u"]], 0.), np.where(ref & ok[D["u"]], q, 0.)
def sums(D, w, key="num", add=None):
    """patch x bin x ring sums: signal, weight, noise"""
    s = np.flatnonzero(w > 0); i = D["p"][s] * NBIN + D["b"][s]; o = np.zeros((3, NP * NBIN, NR)); v = D[key][s] + (add[s] * D["W"][s] if add is not None else 0.)
    for r in range(NR): o[0][:, r] = np.bincount(i, w[s] * v[:, r], NP * NBIN); o[1][:, r] = np.bincount(i, w[s] * D["W"][s, r], NP * NBIN); o[2][:, r] = np.bincount(i, w[s] ** 2 * D["W2"][s, r] * D["SE2"], NP * NBIN)
    return o.reshape(3, NP, NBIN, NR)
def prof(q): return q[0].sum(0) / q[1].sum(0), np.sqrt(q[2].sum(0)) / q[1].sum(0)
def draws(q): return np.einsum("dp,pbr->dbr", DR, q[0]) / np.einsum("dp,pbr->dbr", DR, q[1])
def ranges(y, c):
    """inverse-variance mean over the rings of a range and all bins, the weights c the same for every sample"""
    return np.array([(y[..., RIX[k]] * c[..., RIX[k]]).sum((-1, -2)) / c[..., RIX[k]].sum() for k in RANGES])
half = lambda v: (np.percentile(v, 84.1, -1) - np.percentile(v, 15.9, -1)) / 2
def ratio(D, sel, ref, bins=None, key="num", add=None):
    """R = signal of sel over signal of ref in the three ranges, error from the patches; and the two signals"""
    ws, wr = match(D, sel, ref)
    if bins is not None: k = np.isin(D["b"], bins); ws, wr = ws * k, wr * k
    a, b = sums(D, ws, key, add), sums(D, wr, key, add); bb = range(NBIN) if bins is None else bins; a, b = a[:, :, bb], b[:, :, bb]; pa, _ = prof(a); pb, eb = prof(b); c = 1 / eb ** 2; A, B = ranges(pa, c), ranges(pb, c); dA, dB = ranges(draws(a), c), ranges(draws(b), c)
    return dict(R=A / B, e=half(dA / dB), S=A, eS=half(dA), Sref=B, eref=half(dB), n=int((ws > 0).sum()), nref=int((wr > 0).sum()), pa=pa, pb=pb, dd=half(dA - dB))
def word(R, e): return "LOWER" if R <= 1 - 2 * e else "HIGHER" if R >= 1 + 2 * e else "SAME" if e <= .10 else "CANNOT TELL"
