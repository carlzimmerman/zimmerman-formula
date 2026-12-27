"""WBM28, second program, step 2: the fit. Histograms, not a chance per pair: the pairs are sorted into 128 boxes (fewer for small lists) by how much A1's hidden stars add to the tail foretold for them, by the stated error and by orbital speed over error; in each box the scaled differences |difference - line shift| / joint error are counted in 18 bins and set against the sum of the chances of its pairs (pushes.py tab).
The line shifts (four numbers by colour, four by brightness) are fitted first, by a robust least-squares fit, and held; `pairwise` uses each pair's own bin instead of the boxes (a check of the method).
argv: made MODE VALUE FIRST LAST [CONFIG]   made-up speeds with a known answer (MODE phi or T) from a second, separate library; locked_dv.npz is not touched
      read                                  the one reading, checks C2 to C4 and all rows
      sum                                   collects the made-up skies
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from pushes import *
np.seterr(all="ignore")                                          # this Mac's matrix library raises false flags; every result is tested for being finite
from scipy.optimize import minimize
KC = (.45, .8, 1.15, 1.6, 2.4); KG = (7., 9., 10.5, 11.75, 13.); NB = len(TE)
LO = np.array([.7, 0., 1e-6, -3.]); HI = np.array([1.8, .9, .1, 3.])  # error scale, extra scatter, share unrelated, ln of the inner ones' number


def shifts(S):
    hat = lambda x, k: np.stack([np.interp(x, k, np.eye(len(k))[j]) for j in range(1, len(k))], 1); return np.c_[hat(S["bp_rp1"], KC) - hat(S["bp_rp2"], KC), hat(S["grvs1"], KG) - hat(S["grvs2"], KG)]


def line_shift(X, dv, s, vc):
    """robust fit of the eight shifts; far-off pairs lose their weight as in a Student law of 2"""
    c = np.zeros(X.shape[1]); s2 = 1.1 * s ** 2 + .01 + .2 * vc ** 2
    for _ in range(60): r = dv - X @ c; w = 3 / (2 + r ** 2 / s2) / s2; A = X.T * w; c = np.linalg.solve(A @ X + 1e-3 * np.eye(len(c)), A @ dv)
    return c, np.sqrt(np.diag(np.linalg.inv(A @ X + 1e-3 * np.eye(len(c)))))


class Fit:
    def __init__(self, S, tab, use, wt=None, inner=True, pairwise=False, boxes=None, odds=None):
        self.S = {k: v[use] for k, v in S.items()}; self.s = np.hypot(self.S["radial_velocity_error1"], self.S["radial_velocity_error2"]); self.T = tab["T"][:, use].transpose(1, 2, 0, 3).copy(); self.memo = {}; self.o = np.stack([(tab if odds is None else odds)[k][use] for k in ("OT", "OF", "OI")]); self.inner, self.pairwise = inner, pairwise; self.n = len(self.s); self.X = shifts(self.S); self.wt = wt
        q = np.array([1.08, .12, .003, 0.]); P0 = self.chance(q, 0., 0.); b0 = P0[:, 6:].sum(1); more = (self.chance(q, 1., 1.) - P0)[:, 6:].sum(1); self.box = np.zeros(self.n, int)      # tail: over 3 errors; more: what A1's hidden stars add to it
        for x, k in zip((more / b0, self.s, self.S["vc"] / self.s), boxes or ((8, 4, 4) if self.n > 3000 else (6, 3, 3) if self.n > 1200 else (4, 2, 2))):
            new = self.box * k
            for z in np.unique(self.box): w = self.box == z; new[w] += np.digitize(x[w], np.quantile(x[w], np.arange(1, k) / k))
            self.box = new
        self.box = np.unique(self.box, return_inverse=True)[1]; self.nb = self.box.max() + 1; self.order = np.argsort(self.box, kind="stable"); self.first = np.searchsorted(self.box[self.order], np.arange(self.nb))

    def chance(self, p, ft, ff):
        """chance of each bin for each pair; p = error scale, extra scatter, share unrelated, ln number of inner ones; ft, ff multiply the odds of the tight and the other hidden stars"""
        k, s0, out, li = p; u = np.sqrt(k ** 2 + (s0 / self.s) ** 2); x = np.clip(np.log(u / UN[0]) / np.log(1.13), 1e-6, len(UN) - 1 - 1e-6); j = np.clip(x.astype(int), 1, len(UN) - 3); d = x - j; W = np.stack([-d * (d - 1) * (d - 2) / 6, (d + 1) * (d - 1) * (d - 2) / 2, -(d + 1) * d * (d - 2) / 2, (d + 1) * d * (d - 1) / 6]); c = np.stack([np.ones(self.n), ft * self.o[0], ff * self.o[1], (np.exp(li) if self.inner else 0) * self.o[2]]); i = np.arange(self.n)
        if (k, s0) not in self.memo:
            if len(self.memo) > 6: self.memo.clear()
            self.memo[k, s0] = sum(W[a][:, None, None] * self.T[i, j + a - 1] for a in range(4))
        m = np.einsum("cn,ncb->nb", c, self.memo[k, s0]); m = np.maximum(m, 1e-12); m /= m.sum(1)[:, None]
        if not hasattr(self, "far"):
            from scipy.special import erf
            E = np.minimum(TE * self.s[:, None], CAP); e = erf(E / np.sqrt(2 * (40. ** 2 + self.s[:, None] ** 2))); self.far = np.c_[np.diff(e, axis=1), 1 - e[:, -1]]
        return (1 - out) * m + out * self.far

    def give(self, dv):
        self.dv = dv; self.c, self.ce = line_shift(self.X, dv, self.s, self.S["vc"]); self.r = np.abs(dv - self.X @ self.c); t = self.r / self.s; self.b = np.where(self.r >= CAP, NB - 1, np.clip(np.digitize(t, TE) - 1, 0, NB - 2)); w = np.ones(self.n) if self.wt is None else self.wt; self.N = np.zeros((self.nb, NB)); np.add.at(self.N, (self.box, self.b), w); return self

    def lnl(self, p, ft, ff):
        P = self.chance(p, ft, ff); L = np.log(P[np.arange(self.n), self.b]).sum() if self.pairwise else (self.N * np.log(np.maximum(np.add.reduceat(P[self.order], self.first, 0), 1e-12))).sum(); return L - .5 * (p[3] / np.log(2)) ** 2

    def best(self, f, p0, mode):
        """all other numbers free at one phi (or T; then the others' number is 1 +- 0.3)"""
        def neg(q):
            q = np.clip(q, lo, hi)
            if mode == "phi": return -self.lnl(q, f, f)
            return -self.lnl(q[:4], f, q[4]) + .5 * ((q[4] - 1) / .3) ** 2
        lo, hi = (LO, HI) if mode == "phi" else (np.r_[LO, 0.], np.r_[HI, 3.]); z = np.array([.1, .1, .003, 1., .3])[:len(lo)]; x0 = np.clip(p0 if len(p0) == len(lo) else np.r_[p0[:4], 1.][:len(lo)], lo + 1e-4 * (hi - lo), hi); r = minimize(lambda y: neg(y * z), x0 / z, method="L-BFGS-B", bounds=list(zip(lo / z, hi / z)), options=dict(maxiter=80, eps=1e-3, ftol=1e-9)); return -r.fun, r.x * z

    def run(self, mode="phi", top=12., full=False):
        """best phi (or T), half the width where ln L has fallen by 1/2, ln L over zero"""
        from scipy.interpolate import CubicSpline
        p = np.array([1.05, .12, .002, 0.]); K = {}

        def at(f): f = float(np.clip(f, 0, top)); near = min(K, key=lambda x: abs(x - f)) if K else None; K[f] = self.best(f, K[near][1] if K else p, mode); return K[f][0]
        for f in (0, .5, 1, 1.5, 2, 3, 4, 5.5, 7.5, 10, top):
            at(f)
            if K[f][0] < max(v[0] for v in K.values()) - 4: break
        xs = lambda: np.array(sorted(K)); ys = lambda: np.array([K[x][0] for x in sorted(K)]); fine = np.linspace(0, xs()[-1], 4001)
        for _ in range(3):
            f = fine[np.argmax(CubicSpline(xs(), ys())(fine))]
            if min(abs(xs() - f)) > .02: at(f)
        f = max(K, key=lambda x: K[x][0]); lm, pm = K[f]; h = lambda: CubicSpline(xs(), ys())(fine) - lm + .5
        for side in (1, -1, 1, -1):                               # the two places where ln L has fallen by 1/2
            z = h(); k = (fine > f) if side > 0 else (fine < f); k = k & (z < 0)
            if k.any(): y = fine[k][0] if side > 0 else fine[k][-1]; (min(abs(xs() - y)) > .02) and at(y)
        1. in K or at(1.)
        z = h(); u, d = fine[(fine > f) & (z < 0)], fine[(fine < f) & (z < 0)]; hi = float(u[0]) if len(u) else top; lo = float(d[-1]) if len(d) else 0.; e = (hi - lo) / 2 if len(d) else hi - f
        self.p, self.f = pm, f; self.ft, self.ff = (f, f) if mode == "phi" else (f, pm[4]); return dict(v=f, e=e, lo=lo, hi=hi, d0=float(lm - K[0.][0]), d1=float(lm - K[1.][0]), p=[float(x) for x in pm], n=self.n, lm=float(lm), profile=[xs().round(3).tolist(), (ys() - lm).round(3).tolist()])


def make_sky(S, s, W, L, g, ft=1., ff=1., fi=1., k=1.08, s0=.12, out=.003, c=None, cache={}):
    """made-up differences for pairs S (W, L: weights and library of those pairs): one hidden star at most, all steps drawn, the finder's cut on the motion across the sky applied"""
    n = len(s); O = np.stack([np.ones(n), ft * W["OT"], ff * W["OF"], fi * W["OI"]]); lim = S["fin"] * KMS * S["d"] / 1e3; dv = np.full(n, np.nan); todo = np.arange(n); vz, vt = wide(200000, g); H = [W["h"] * m for m in (W["tight"], ~W["tight"] & ~INNER, np.broadcast_to(INNER, W["h"].shape))]; CC = [np.cumsum(h, 1) for h in H]
    for _ in range(200):
        i = todo; m = len(i)
        if not m: break
        C = np.cumsum(O[:, i], 0); kind = (C < g.random(m) * C[-1]).sum(0); w = g.integers(0, len(vz), m); push, kx, ky, up = np.zeros((4, m))
        for t in (1, 2, 3):
            q = np.flatnonzero(kind == t); cc = CC[t - 1][i[q]]; j = np.minimum((cc < (g.random(len(q)) * cc[:, -1])[:, None]).sum(1), cc.shape[1] - 1); a = i[q]; push[q], kx[q], ky[q], up[q] = L["vz"][a, j], L["kx"][a, j], L["ky"][a, j], L["up"][a, j] - 1
        v = S["vc"][i] * np.sqrt(1 + up); th = g.uniform(0, 2 * np.pi, m); ok = np.hypot(v * vt[w, 0] + kx * np.cos(th) - ky * np.sin(th), v * vt[w, 1] + kx * np.sin(th) + ky * np.cos(th)) < lim[i]; x = v * vz[w] + push * g.choice((-1, 1), m); dv[i[ok]] = x[ok]; todo = i[~ok]
    dv = np.where(np.isnan(dv), 0, dv); far = g.random(n) < out; dv = np.where(far, 40 * g.standard_normal(n), dv) + np.sqrt((k * s) ** 2 + s0 ** 2) * g.standard_normal(n); return dv + (0 if c is None else shifts(S) @ c)


PLANT = np.array([.05, .1, .2, .3, 0, -.05, -.1, -.2])              # shifts put into the made-up speeds [km/s]
if __name__ == "__main__":
    a = sys.argv[1:]; t0 = time.time(); S = table(); s = np.hypot(S["radial_velocity_error1"], S["radial_velocity_error2"]); base = ~S["nss"] & (s < 1)
    if a[0] == "made":
        mode, val, i0, i1 = a[1], float(a[2]), int(a[3]), int(a[4]); cfg = a[5] if len(a) > 5 else "main"; tb = load_tab(cfg); L2 = lib(2); W2 = weights(S, L2, cfg); cut = lambda D: {k: v[base] for k, v in D.items()}; Sb, L2 = cut(S), cut(L2); W2 = cut(W2); F = Fit(S, tb, base); Fp = Fit(S, tb, base, pairwise=True); R = []
        for i in range(i0, i1):
            g = np.random.default_rng([28, 7, i, int(val * 10), mode == "T"]); dv = make_sky(Sb, s[base], W2, L2, g, ft=val, ff=val if mode == "phi" else 1., c=PLANT); r = F.give(dv).run(mode); q = Fp.give(dv).run(mode); R.append(dict(mode=mode, val=val, sky=i, box=r, pair=q)); print("%s planted %.1f sky %d | boxes %.2f +- %.2f (over 0: %.1f) scale %.3f scatter %.2f unrelated %.4f inner %.2f | pair by pair %.2f +- %.2f (%.1f) | shifts off by %.2f errors rms | %.0f s" % (mode, val, i, r["v"], r["e"], r["d0"], *r["p"][:3], np.exp(r["p"][3]), q["v"], q["e"], q["d0"], np.sqrt((((F.c - PLANT) / F.ce) ** 2).mean()), time.time() - t0), flush=True)
        json.dump(R, open(EXT / ("made_%s_%s_%.1f_%d.json" % (cfg, mode, val, i0)), "w"))
    if a[0] == "sum":
        R = [r for f in sorted(EXT.glob("made_%s_*.json" % (a[1] if len(a) > 1 else "main"))) for r in json.load(open(f))]
        for m, v, line in (("phi", 0., .35), ("phi", 1., .35), ("phi", 2., .35), ("T", 1., 1.), ("T", 2.5, 1.)):
            for w in ("box", "pair"):
                x = np.array([(r[w]["v"], r[w]["e"], r[w]["d0"]) for r in R if r["mode"] == m and r["val"] == v])
                if len(x): print("%-3s planted %.1f %-4s: mean %.2f +- %.2f, scatter %.2f, stated %.2f, ln L over zero %.1f, %d skies | first four %.2f -> %s" % (m, v, w, x[:, 0].mean(), x[:, 0].std(ddof=1) / len(x) ** .5, x[:, 0].std(ddof=1), x[:, 1].mean(), x[:, 2].mean(), len(x), x[:4, 0].mean(), "met" if abs(x[:, 0].mean() - v) < line else "FAILED"))
