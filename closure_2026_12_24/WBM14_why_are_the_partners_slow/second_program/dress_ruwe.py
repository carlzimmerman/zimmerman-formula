"""(copied from WBM13's second program; new: each star's RUWE is asked as well)
RUWE of a star without a hidden one: a bell as wide as the LOW side of the real RUWEs at that brightness, plus a thin tail whose share is fitted (EM). With a hidden one: RUWE^2 = bell^2 + what the hidden star adds.
Second program: skies with hidden stars. The skies without hidden stars (given) get, pair by pair, hidden stars from the store.
colour: chosen as the colours of both stars allow. For a hidden star that reddens by e the leftover r of its star must be e plus the star's own noise, and its partner's leftover falls by slope x e. The noise curve is the blue side of the mirror (sign.py).
blind: chosen without asking the colours. more / fewer: colours asked, but more / fewer hidden stars that do not show.   No real speed is read.
python3 -B dress.py em                     how many showing doubles the colours ask for, against the population, by brightness and reddening
python3 -B dress.py CASE LIST              -> sky_CASE_LIST_GRAV.npy, post_CASE_LIST.npz"""
from base import *
import wbm11_slip as W
from scipy.special import ndtr
RC1 = W.RC1; Z = np.load(os.path.join(OLD, "sign.npz")); LG, LT = Z["LG"], Z["LT"]; NSKY, TRY = 64, 6; MB, EB = np.array([4., 5, 6, 7, 8, 9, 10]), np.array([.03, .1, .2]); FAC = os.path.join(OLD, "factors.npy")


class Store:
    def __init__(self, l, p, qpop="C"):
        MG = p["MG"].ravel(); n = len(MG); self.n = n; A = [np.load(os.path.join(TMP, "storeR_%s_%s_%s.npz" % (l, a, h))) for a, h in (("C", "S"), (qpop, "Q"))]; self.st = np.concatenate([a["st"] for a in A]); self.ix = np.concatenate([a["ix"] for a in A]); self.w = np.concatenate([a["wt"][a["ix"]] for a in A]); self.S = np.concatenate([np.full(len(a["ix"]), h) for a, h in zip(A, (True, False))])
        o = np.argsort(self.ix, kind="stable"); self.st, self.ix, self.w, self.S = self.st[o], self.ix[o], self.w[o], self.S[o]; self.a = np.searchsorted(self.ix, np.arange(n + 1)); m = W.mass(MG); self.m0 = m
        # chance of no hidden star at all: 1 - (share with one) x (chance that its orbit is small enough to be stable)
        def none(pn): pop = RC1.pop_of(pn); L = np.log10(365.25 * np.sqrt((RC1.STAB * np.r_[p["sep"], p["sep"]] * 1e3) ** 3 / (m * 1.55))); return RC1.frac(m, pop["sf"]) * ndtr((L - pop["muP"]) / pop["sdP"])
        self.w0 = 1 - none(qpop)
        Ru, Gm = p["R"].ravel(), p["G"].ravel(); e = np.arange(6, 19.1, 1.); mo, sd = [], []
        for c in e: y = Ru[abs(Gm - c) < .75]; q = np.quantile(y, [.02, .5]) if len(y) > 60 else [np.nan] * 2; hh = np.histogram(y, np.arange(.7, 1.3, .02))[0] if len(y) > 60 else np.ones(30); s_ = np.convolve(hh, np.ones(3), "same"); z = .71 + .02 * s_[:29].argmax(); mo.append(z if len(y) > 60 else np.nan); sd.append(np.sqrt(np.mean((y[y < z] - z) ** 2)) if len(y) > 60 else np.nan)
        mo, sd = np.array(mo), np.array(sd); k = np.isfinite(mo); m_, s_ = np.interp(Gm, e[k], mo[k]), np.maximum(np.interp(Gm, e[k], sd[k]), .015); t = .03; ta = .1
        core = lambda c, m, s: np.exp(-.5 * ((c - m) / s) ** 2) / (s * 2.5066); tail = lambda c, m: np.where(c > m, np.exp(-(c - m) / ta) / ta, 0); i = self.ix; c2 = Ru[i] ** 2 - self.st[:, 4]; c = np.sqrt(np.maximum(c2, 1e-6)); jac = np.where(c2 > 0, Ru[i] / c, 0); ch, th = core(c, m_[i], s_[i]) * jac, tail(c, m_[i]) * jac
        for _ in range(60): c0, t0 = self.w0 * core(Ru, m_, s_), self.w0 * tail(Ru, m_); hc, ht = np.bincount(i, self.w * ch, n), np.bincount(i, self.w * th, n); tot = (1 - t) * (c0 + hc) + t * (t0 + ht) + 1e-12; t = float((t * (t0 + ht) / tot).mean())
        pr = np.bincount(i, self.w * np.where(self.st[:, 4] < 1.96 - 1.1, 1, 0), n).mean(); self.w = self.w * ((1 - t) * ch + t * th); self.w0 = self.w0 * ((1 - t) * core(Ru, m_, s_) + t * tail(Ru, m_)) + 1e-9; a_ = np.bincount(i, self.w, n); print(l, "RUWE model: middle %.3f, width %.3f, share of the tail %.3f; chance of a hidden star per star, before the colours: RUWE not asked about %.3f, asked %.3f; clean (below 1.05) %.3f, 1.05 to 1.15 %.3f, above %.3f" % (np.median(m_), np.median(s_), t, pr, (a_ / (a_ + self.w0)).mean(), *[(a_ / (a_ + self.w0))[(Ru >= x) & (Ru < y)].mean() for x, y in ((0, 1.05), (1.05, 1.15), (1.15, 9))]), flush=True)

    def pad(self, i):
        """the draws of stars i side by side; place 0 = no hidden star. -> index into st (-1 none, -2 empty), weight"""
        c = self.a[i + 1] - self.a[i]; K = c.max() + 1; j = np.arange(K - 1)[None] + self.a[i][:, None]; ok = np.arange(K - 1)[None] < c[:, None]; j = np.where(ok, j, 0); return np.c_[np.full(len(i), -1), np.where(ok, j, -2)], np.c_[self.w0[i], np.where(ok, self.w[j], 0)], np.c_[np.zeros(len(i)), np.where(ok, self.st[j, 3], 0)], np.c_[np.zeros(len(i), bool), ok & self.S[j]]


def expo(p):
    """the two leftovers of a pair are not independent (sign.out, last line): each counts for a little less than one"""
    return 1 / (1 + np.interp(abs(p["MG"][0] - p["MG"][1]), [.25, .75, 1.5, 3], [.19, .27, .37, .44]))


def noise(k, u): t = np.clip(abs(u) / LG[1], 0, 119.999); a = t.astype(np.int32); f = t - a; kk = k[:, None, None]; return LT[kk, a] * (1 - f) + LT[kk, a + 1] * f


def chunk(l, p, S, i, colour, fac):
    """joint weights of the draws for both stars of pairs i"""
    n = len(p["M"]); I = [S.pad(i), S.pad(i + n)]; w = []
    for s in (0, 1):
        q = I[s][1].copy()
        if colour and fac is not None: q = np.where(I[s][3], q * fac[np.digitize(p["MG"][s][i], MB)[:, None], np.digitize(I[s][2], EB)], q)
        w.append(q)
    J = w[0][:, :, None] * w[1][:, None, :]
    if colour:
        r, b, k = (Z[l + "|" + a][:, i] for a in "rbk"); e0, e1 = I[0][2][:, :, None], I[1][2][:, None, :]; J = J * (noise(k[0], r[0][:, None, None] - e0 + b[0][:, None, None] * e1) * noise(k[1], r[1][:, None, None] - e1 + b[1][:, None, None] * e0)) ** expo(p)[i][:, None, None]
    return I, J / J.sum((1, 2))[:, None, None]


def em():
    P = {l: pairs(l) for l in WIDE}; ST = {l: Store(l, P[l]) for l in WIDE}; g = np.random.default_rng(5); pick = {l: np.sort(g.choice(len(P[l]["M"]), 5000, replace=False)) for l in WIDE}; fac = np.ones((len(MB) + 1, len(EB) + 1)); fac0 = fac
    for it in range(8):
        a, b = np.zeros_like(fac), np.zeros_like(fac)
        for l in WIDE:
            for c in range(0, 5000, 250):
                i = pick[l][c:c + 250]; I, J = chunk(l, P[l], ST[l], i, True, fac)
                for s in (0, 1):
                    m = np.digitize(P[l]["MG"][s][i], MB)[:, None] * np.ones(I[s][2].shape, int); e = np.digitize(I[s][2], EB); q = J.sum(2 - s) * I[s][3]; pr = np.where(I[s][3], I[s][1], 0) / I[s][1].sum(1)[:, None]; np.add.at(a, (m, e), q); np.add.at(b, (m, e), pr)
        fac = np.where(b > 0, np.clip((a + 3) / (b + 3), .1, 6), 1); print("round", it, "largest step %.3f" % abs(np.log(fac / fac0)).max(), flush=True); fac0 = fac
    np.save(FAC, fac); print("showing doubles asked for by the colours over the population, rows MG below 4, 4-5, .. above 10; columns reddening 0.03-0.1, 0.1-0.2, above 0.2\n", fac[:, 1:].round(2)); N = np.array([sum((np.digitize(P[l]["MG"][:, pick[l]], MB) == j).sum() for l in WIDE) for j in range(len(MB) + 1)]); print("share of stars that hide one that shows: population", (b[:, 1:].sum(1) / N).round(3), " asked for", (a[:, 1:].sum(1) / N).round(3))


def dress(case, l):
    colour = case != "blind"; p = pairs(l); S = Store(l, p, dict(more="HI", fewer="LO").get(case, "C")); fac = np.load(FAC) if colour else None; n = len(p["M"]); g = np.random.default_rng([4242, WIDE.index(l), "main blind more fewer".split().index(case)]); sel = np.zeros((2, NSKY * TRY, n), np.int32); post = np.zeros((2, n), np.float32); had = np.zeros((2, n), np.float32)
    for c in range(0, n, 250):
        i = np.arange(c, min(c + 250, n)); I, J = chunk(l, p, S, i, colour, fac); K0, K1 = J.shape[1:]; F = np.cumsum(J.reshape(len(i), -1), 1)
        for a, x in enumerate(i): t = np.minimum(np.searchsorted(F[a], g.random(NSKY * TRY) * F[a, -1]), K0 * K1 - 1); sel[0, :, x] = I[0][0][a, t // K1]; sel[1, :, x] = I[1][0][a, t % K1]
        post[0, i] = (J.sum(2) * I[0][3]).sum(1); post[1, i] = (J.sum(1) * I[1][3]).sum(1); had[0, i] = 1 - J.sum(2)[:, 0]; had[1, i] = 1 - J.sum(1)[:, 0]
    np.savez(os.path.join(TMP, "post_ruwe_%s.npz" % l), show=post, any=had); k = 0. if l == "N" else np.sqrt(.17); print(case, l, "mean chance per star: hides one that shows %.3f, hides any %.3f" % (post.mean(), had.mean()), flush=True)
    st = np.r_[S.st, np.zeros((2, 5), np.float32)]; m0 = [S.m0[:n], S.m0[n:]]
    for gr in ("N", "B_canonical", "B_alt"):
        V = np.load(os.path.join(EXT, "wbm13", "new_nohidden_%s.npy" % gr), mmap_mode="r") if l == "N" else np.load(os.path.join(EXT, "wbm5", "sky_nohidden.npz"))["%s|%s" % (l, gr)]; out = np.empty((NSKY, n), np.float32); never = 0; shown = np.zeros(n)
        for y in range(NSKY):
            h = np.random.default_rng([99, WIDE.index(l), y]); v = V[y].astype(float); o = v.copy(); todo = np.ones(n, bool)              # the same chances for all three laws
            for t in range(TRY):
                a, b = sel[:, y * TRY + t]; u, ex, ey, t1, t2 = h.random(n) * 2 * np.pi, *h.normal(size=(2, n)), *(h.random((2, n)) * 2 * np.pi); mA, mB = np.where(a >= 0, st[a, 2], m0[0]), np.where(b >= 0, st[b, 2], m0[1]); up = np.sqrt((mA + mB) / p["M"]); kA, kB = (np.where(j[:, None] >= 0, st[j, :2], 0) for j in (a, b)); rot = lambda q, f: (q[:, 0] * np.cos(f) - q[:, 1] * np.sin(f), q[:, 0] * np.sin(f) + q[:, 1] * np.cos(f)); A, B = rot(kA, t1), rot(kB, t2)
                x = v * up * np.cos(u) + ex * k * p["long"] + (B[0] - A[0]) * p["u"]; z = v * up * np.sin(u) + ey * k * p["short"] + (B[1] - A[1]) * p["u"]; r = np.hypot(x, z); al = np.sqrt((x * p["long"]) ** 2 + (z * p["short"]) ** 2) / np.maximum(r, 1e-9); ok = todo & (r < p["lim"] + 2 * al); o[ok] = r[ok]; todo &= ~ok
            out[y] = o; never += todo.sum()
        np.save(os.path.join(TMP, "sky_ruwe_%s_%s.npy" % (l, gr)), out); print("  ", gr, "pairs per sky that never passed the pair finder's cut: %.1f of %d" % (never / NSKY, n), " middle speed, strong pairs, over the sky without hidden stars: ln %+.3f" % (np.median(np.log(np.median(out[:, p["strong"]], 1))) - np.median(np.log(np.median(V[:NSKY][:, p["strong"]].astype(float), 1)))), flush=True)


if __name__ == "__main__": em() if sys.argv[1] == "em" else dress(*sys.argv[1:3])
