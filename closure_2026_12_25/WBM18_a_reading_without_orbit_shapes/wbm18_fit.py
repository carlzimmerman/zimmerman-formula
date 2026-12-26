"""WBM18: the fit and the made-up skies.
For every pair under UC times circular:  mean sum = A (1 + m ln(M/1.4)) (1 + beta B_i) + f H_i
  A, m: the masses' scale and its slope with mass; beta: share of the law's boost (0 Newton, 1 the law); f: share of pairs with a hidden star.
  B_i: what the law's own orbits add at this pair's separation over sqrt(GM/a0); H_i: what one hidden star adds, from made-up kicks. Close pairs (0.3 to 2 kAU), where the laws agree, hold A, m and f.
`python3 -B wbm18_fit.py lib` writes the libraries of orbits. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm18_lib import *
SIZES = {"main": SIZE, "wbm3": (1.50, 1.78, 2.13), "steep": tuple(a + b for a, b in zip(SIZE, SIZE_ERR)), "flat": tuple(a - b for a, b in zip(SIZE, SIZE_ERR))}
LIBN = 2_500_000


def make_library(foot):
    law = Law(None if foot == "newton" else foot); rng = np.random.default_rng([18, 7, len(foot)]); a, e, s, r2, t2, w = orbits(law, LIBN, rng, .008, 30.); o = np.argsort(s); np.savez(OUT / ("lib_%s.npz" % foot), **{k: v[o][w[o] > 0].astype(np.float32) for k, v in dict(a=a, e=e, s=s, r2=r2, t2=t2, w=w).items()})


class Lib:
    def __init__(self, foot): z = np.load(OUT / ("lib_%s.npz" % foot)); self.d = {k: z[k] for k in z.files}; self.ls = np.log(self.d["s"])
    def draw(self, x, rM, rng, shape="measured", size=SIZE, K=160):
        """for pairs at separation x r_M: ur^2 and ut^2 over GM/s of one orbit each, picked with the weights of the law of sizes (in kAU) and of the shapes"""
        n = len(x); lx = np.log(x); i = np.searchsorted(self.ls, lx - .03); j = np.maximum(np.searchsorted(self.ls, lx + .03), i + 2); r2, t2 = np.empty(n), np.empty(n); Z = W.Size(size, amax=200., amin=.05)
        for c in range(0, n, 5000):
            q = slice(c, c + 5000); m = len(x[q]); k = (i[q, None] + rng.random((m, K)) * (j[q] - i[q])[:, None]).astype(np.int64); k = np.minimum(k, len(self.ls) - 1); A = self.d["a"][k] * rM[q, None]; al = SHAPES[shape](A)
            p = self.d["w"][k] * np.exp(np.interp(np.log(A), Z.g, Z.h)) * (A < 200) * (A > .05) * (1 + al) * np.maximum(self.d["e"][k], 1e-9) ** al; g = np.cumsum(p, 1); h = (g < (rng.random(m) * g[:, -1])[:, None]).sum(1); h = np.minimum(h, K - 1); k = k[np.arange(m), h]; r2[q], t2[q] = self.d["r2"][k], self.d["t2"][k]
        return r2, t2


LIBS = {}
def lib(f):
    if f not in LIBS: LIBS[f] = Lib(f)
    return LIBS[f]


def rM_of(D, foot): return np.sqrt(P.G * D["M"] * P.MSUN / W.A0[foot]) / P.KAU


def sky(D, foot, truth, rng, shape="measured", size=SIZE, f=.25, slow=None, k2=1.17, scale=1., mslope=0., scat=.05, cuts=True, extra=None):
    """one made-up motion per pair (km/s); truth 0 = Newton, 1 = the law, between: a mixture of pairs of both"""
    n = len(D["s"]); out = np.full((n, 2), np.nan); hid = rng.random(n) < f; late = rng.random(n) < .5; todo = np.arange(n); L = D["L"]; law = rng.random(n) < truth
    for _ in range(60):
        if not len(todo): break
        i = todo; m = len(i); Mt = D["M"][i] * (scale + mslope * np.log(D["M"][i] / 1.4)) * (1 + scat * rng.standard_normal(m)); st = D["s"][i] * (1 + D["eps"][i] * rng.standard_normal(m)); rM = np.sqrt(P.G * Mt * P.MSUN / W.A0[foot]) / P.KAU; r2, t2 = np.empty(m), np.empty(m)
        for tr, nm in ((False, "newton"), (True, foot)):
            g = np.flatnonzero(law[i] == tr)
            if len(g): r2[g], t2[g] = lib(nm).draw(st[g] / rM[g], rM[g], rng, shape, size)
        vc = np.sqrt(P.G * Mt * P.MSUN / (st * P.KAU)) / 1e3; v = (np.sqrt(r2) * vc * rng.choice((-1, 1), m))[:, None] * D["u"][i] + (np.sqrt(t2) * vc * rng.choice((-1, 1), m))[:, None] * D["uo"][i]
        h = np.flatnonzero(hid[i])
        for sl in ((bool(slow),) if slow is not None else (False, True)):
            hh = h if slow is not None else h[late[i[h]] == sl]
            if len(hh): v[hh] += W.hidden(D["s"][i[hh]], D["M2"][i[hh]], rng, sl)
        z1, z2 = rng.standard_normal(m), rng.standard_normal(m); kd = D["kd"][i]; v = v + np.sqrt(k2) * kd[:, None] * np.stack([L[0][i] * z1, L[1][i] * z1 + L[2][i] * z2], 1)
        if cuts:
            raw = v + D["pers"][i]; mu = raw / kd[:, None]; dm = np.hypot(*mu.T); sg = np.sqrt(D["ca"][i] * mu[:, 0] ** 2 + D["cd"][i] * mu[:, 1] ** 2) / dm; ok = dm < D["fin"][i] + 2 * sg
            if "wide" in D and np.any(D["wide"]): vt = dm * W.K * D["d0"][i] / 1e3 / D["vc0"][i]; ok &= (D["S"][i] ** 2 + D["fr2"][i] * (vt ** 2 - D["vt0"][i] ** 2) <= (.1 * np.maximum(1, vt / 2)) ** 2) | ~D["wide"][i]
        else: ok = np.ones(m, bool)
        out[i[ok]] = v[ok]; todo = i[~ok]
    return out


def join(*Ds, grp=None):
    """several samples as one, with a mark of their own; the last cut of the catalogue holds for the wide ones only"""
    Ds = [dict(D) for D in Ds]
    for j, D in enumerate(Ds): D["wide"] = np.full(len(D["s"]), bool(np.any(D.get("wide", False)))); D["set"] = np.full(len(D["s"]), j); D["grp"] = np.full(len(D["s"]), j if grp is None else grp[j])
    keys = [k for k in Ds[0] if k != "L" and all(k in D for D in Ds) and isinstance(Ds[0][k], np.ndarray)]; o = {k: np.concatenate([D[k] for D in Ds]) for k in keys}; o["L"] = tuple(np.concatenate([D["L"][i] for D in Ds]) for i in range(3)); return o


def cut(D, q): o = {k: v[q] for k, v in D.items() if isinstance(v, np.ndarray)}; o["L"] = tuple(x[q] for x in D["L"]); return o


TAB = None
def boost(D, foot, shape="measured", size="main"):
    """B_i: mean sum on the law's orbits over the same on Newton's, less 1; and Newton's own level (1 up to the smoothing of k and C). From tables.npz (`wbm18_tables.py`: twenty million orbits a law, the same random numbers for all)"""
    global TAB
    if TAB is None: z = np.load(OUT / "tables.npz"); TAB = {k: z[k] for k in z.files}
    from scipy.interpolate import RegularGridInterpolator as I; rM = rM_of(D, foot); X = np.stack([np.log(D["s"] / rM), np.clip(np.log(rM), *np.log(TAB["RM"][[0, -1]]))], 1); z, k = list(SIZES).index(size), list(SHAPES).index(shape)
    n, l = [I((TAB["LX"], np.log(TAB["RM"])), TAB["T"][t, z, k].T, bounds_error=False, fill_value=None)(X) for t in (0, 1 + (foot == "alt"))]; return l / n - 1, n


UCS = (1.5, UC, 2.0)
def poisson(X, k, n, rounds=60):
    """smooth share exp(X b) for counts k out of n trials each. Newton's steps on columns of unit spread, each step halved until the likelihood rises (the first version took every step whole and ran away in a few tables)"""
    m, s = X.mean(0), X.std(0); m[0], s[0] = 0, 1; s = np.where(s > 0, s, 1); Z = (X - m) / s; b = np.zeros(X.shape[1]); b[0] = np.log(max(k.sum(), .5) / n / len(k)); R = np.r_[0, np.full(len(b) - 1, 1e-2)]
    like = lambda b: (lambda e: np.sum(k * e - n * np.exp(np.minimum(e, 5))) - .5 * np.sum(R * b * b))(Z @ b); L = like(b)
    for _ in range(rounds):
        mu = n * np.exp(np.minimum(Z @ b, 5)); d = np.linalg.solve((Z * mu[:, None]).T @ Z + np.diag(R + 1e-9), Z.T @ (k - mu) - R * b); t = 1.
        while t > 1e-4 and not like(b + t * d) > L: t /= 2
        if t <= 1e-4: break
        b = b + t * d; L1 = like(b); done = L1 - L < 1e-7 * abs(L1); L = L1
        if done: break
    o = b / s; o[0] = b[0] - np.sum(b[1:] * m[1:] / s[1:]); return o


def kick(D, N, foot, truth, slow=False, reps=32, seed=2, k2=1.17, **kw):
    """pairs that all have a hidden star, orbits by Newton (truth 0) or the law (1): how much higher their mean sum is than the clean one, for those under UC (and two other limits); the share that stays under it; the share lifted to UL to UT times circular. All smooth in ln vc, ln s, distance and the sample"""
    q = (np.arange(len(D["s"])) % max(1, len(D["s"]) // 15000)) == 0; E = cut(D, q); n = q.sum(); num, tot = np.zeros((3, n)), np.zeros((3, n)); tail = np.zeros(n); B, NL = boost(E, foot); base = NL * (1 + truth * B)
    for i in range(reps):
        y, u = y_of(E, sky(E, foot, truth, np.random.default_rng([18, 11, seed, i, 1]), f=1., slow=slow, k2=k2, **kw), N, k2); tail += (u >= UL) & (u < UT)
        for j, uc in enumerate(UCS): lo = u < uc; num[j] += lo; tot[j] += np.where(lo, y, 0)
    v0, s0 = np.log(E["vc"]).mean(), np.log(E["s"]).mean(); w = "wide" in D and 0 < E["wide"].mean() < 1
    X = lambda D: np.stack([np.ones(len(D["s"])), np.log(D["vc"]) - v0, np.log(D["s"]) - s0, (np.log(D["vc"]) - v0) ** 2, (np.log(D["s"]) - s0) ** 2, (np.log(D["vc"]) - v0) * (np.log(D["s"]) - s0), np.log(D["d"] / 200)] + ([D["wide"] * 1.] if w else []), 1); XE, XD = X(E), X(D); H, S = [], []
    for j in range(3): g = num[j] > 0; W_ = np.sqrt(num[j][g])[:, None]; H.append(XD @ np.linalg.lstsq(XE[g] * W_, (tot[j][g] / num[j][g] - base[g])[:, None] * W_, rcond=None)[0][:, 0]); S.append(np.clip(XD @ np.linalg.lstsq(XE, num[j] / reps, rcond=None)[0], .4, 1))
    return np.array(H), np.array(S), np.exp(np.clip(XD @ poisson(XE, tail, reps), -20, 0))


def mix(x, b): b = np.clip(b, -.5, 1.5); return x[0] + b * (x[1] - x[0])                      # between Newton's skies and the law's


def tail_trend(D, u, tail, A, prior=.25):
    """how the share of hidden stars runs with separation, f ~ (s/2 kAU)^c, from the pairs faster than any bound pair (UL to UT, clear of the blur of the errors): Poisson counts against what one hidden star lifts there. One free size per group; returns c, its error, counts seen"""
    x = u / np.sqrt(A); t = (x >= UL) & (x < UT); ls = np.log(D["s"] / 2); g = D["grp"]; G = np.unique(g); cs = np.linspace(-1.5, 1.5, 121); L = -.5 * (cs / prior) ** 2
    for h in G: q = (g == h) & np.isfinite(u); n = (q & t).sum(); L = L + np.array([np.sum(c * ls[q & t]) - n * np.log(np.sum(tail[q] * np.exp(c * ls[q]))) for c in cs])
    p = np.exp(L - L.max()); p /= p.sum(); m = (p * cs).sum(); return m, np.sqrt((p * (cs - m) ** 2).sum()), int(t.sum())


def fit(D, y, u, B, H, NL, tail, use=None, uc=UC, free_m=True, free_c=True, free_f=True, full=False, prior=None):
    """weighted least squares for beta, m, c, and A and f of every group; c is held by the tail. H = (what a hidden star adds, share that stays under the cut), each for Newton and the law; tail likewise. Mean of the pairs under the cut = clean + f st h / (1 - f (1 - st)). Rounds: the cut UC moves with A, the weights with the model"""
    lm = np.log(D["M"] / 1.4); ls = np.log(D["s"] / 2); o = np.isfinite(y) & np.isfinite(u); o = o if use is None else o & use; G = np.unique(D["grp"][o]); ng = len(G); gi = np.searchsorted(G, np.clip(D["grp"], G[0], G[-1])); p = np.r_[.4, 0., 0., np.ones(ng), np.full(ng, .2)]; c0, ec, nt = 0., .5, 0
    on = np.r_[True, free_m, free_c, np.ones(ng, bool), np.full(ng, free_f)]
    if not free_f: p[3 + ng:] = 0
    for it in range(8):
        A = np.clip(p[3:3 + ng][gi], .7, 1.6)
        if it in (2, 4) and free_c: E = cut(D, o); c0, ec, nt = tail_trend(E, u[o], np.maximum(mix(tail, p[0]), 1e-9)[o], A[o])
        q = o & (u < uc * np.sqrt(A)); lam = A[q] * (1 + p[1] * lm[q]); base = NL[q] * (1 + p[0] * B[q]); ex = np.exp(np.clip(p[2], -1.5, 1.5) * ls[q]); f = p[3 + ng:][gi[q]]; st = np.clip(mix(H[1], p[0]), .4, 1)[q]; hh = mix(H[0], p[0])[q] * st * ex / (1 - np.clip(f * ex, 0, .8) * (1 - st)); one = np.eye(ng)[gi[q]]; sd = np.sqrt((lam * base) ** 2 * .95 + 1.6 * np.abs(f) * hh + 1e-6)
        J = np.concatenate([np.stack([lam * NL[q] * B[q], A[q] * lm[q] * base, f * hh * ls[q]], 1), one * ((1 + p[1] * lm[q]) * base)[:, None], one * hh[:, None]], 1); r = y[q] - lam * base - f * hh; W_ = J / sd[:, None]; K = W_.T @ W_; g = W_.T @ (r / sd); K[2, 2] += ec ** -2; g[2] += (c0 - p[2]) / ec ** 2
        for j, (v0, e0) in (prior or {}).items(): K[j, j] += e0 ** -2; g[j] += (v0 - p[j]) / e0 ** 2      # outside knowledge of parameter j, if a set is too small to hold it
        C = np.linalg.pinv(K[np.ix_(on, on)]); d = np.zeros(len(p)); d[on] = C @ g[on]; p = p + d
    e = np.zeros(len(p)); e[on] = np.sqrt(np.diag(C)); return (p, e, (c0, ec, nt), q, r / sd, sd) if full else (p, e)


if __name__ == "__main__" and sys.argv[1:2] == ["lib"]:
    OUT.mkdir(exist_ok=True)
    for f in sys.argv[2:]: make_library(f); print("library", f, "done", flush=True)
