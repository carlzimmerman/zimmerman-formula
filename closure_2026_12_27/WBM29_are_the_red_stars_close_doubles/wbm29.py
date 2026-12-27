"""WBM29: are the stars that look too red close doubles? See FROZEN_CRITERIA.md. No motion of a pair is read.
argv: prep               speed errors of the bright stars over those of like stars -> _external_data/wbm29/speed_LIST.npz (counts only are printed)
      parts MODEL LAW    eight numbers a pair from which every likelihood here follows -> parts_MODEL_LAW.npz
      made               C2, made-up colours with known answers
      read               C1, C3, the numbers, the rows, the word -> wbm29.json
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; from pathlib import Path; MINE = sys.argv[1:]; sys.argv[1:] = ["none"]; H29 = Path(__file__).resolve().parent; D26_ = H29.parents[1] / "closure_2026_12_26"; sys.path.insert(0, str(D26_ / "WBM26_do_colours_see_the_hidden_stars"))
from wbm26 import *
from scipy.optimize import minimize
ARG = MINE; O29 = R_ / "_external_data" / "wbm29"; W8 = ("t_quiet", "t_middle", "t_noisy", "t_U", "t_R", "t_N", "phi")


def prep():
    sys.path.insert(0, str(H29.parent / "WBM28_hidden_stars_along_the_line_of_sight")); import wbm28_sample as Q; from scipy.spatial import cKDTree
    A = np.load(Path(Q.I.EXT) / "stage_A.npz"); ids = A["source_id"]; o = np.argsort(ids); S = {k: A[k] for k in ("phot_g_mean_mag", "bp_rp", "radial_velocity_error", "ruwe", "ra", "dec")}; ok = np.isfinite(S["radial_velocity_error"]) & (S["ruwe"] < 1.1) & np.isfinite(S["bp_rp"]); g = Q.grvs(S["phot_g_mean_mag"][ok], S["bp_rp"][ok]); k = g < 11.5
    X = lambda g, c, r, d: np.stack([g / .15, c / .1, *(8 * np.array([np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]))], 1); tr = cKDTree(X(g[k], S["bp_rp"][ok][k], S["ra"][ok][k], S["dec"][ok][k])); ev = S["radial_velocity_error"][ok][k]
    for z in LISTS:
        y = np.load(R_ / "_external_data" / ("wbm7/pairs7.npz" if z == "N" else "wbm_shared/pairs.npz")); i = np.stack([o[np.searchsorted(ids, y[z + "_main|source_id" + n], sorter=o)] for n in "12"], 1); G, c, e = S["phot_g_mean_mag"][i], S["bp_rp"][i], S["radial_velocity_error"][i]; b = G.argmin(1); r = np.arange(len(b)); v = Q.grvs(G, c)[r, b]; q = (v < 11) & np.isfinite(e[r, b]) & (c[r, b] > .6); Y = np.full(len(b), np.nan); j = i[r, b][q]; _, nn = tr.query(X(v[q], S["bp_rp"][j], S["ra"][j], S["dec"][j]), 101); Y[q] = e[r, b][q] / np.quantile(ev[nn[:, 1:]], .4, axis=1); np.savez(O29 / ("speed_%s.npz" % z), y=Y, bright=b, v=v, c=c[r, b]); print(z, "bright stars", int(q.sum()), "| middle y %.3f" % np.nanmedian(Y))


def eight(z, name, law, foot="can", x_=None):
    """for each pair, with star 1 the bright one: sums over the shared excess of (nothing, tight) x (nothing, tight), and of a hidden star at 1 or 2 with the other (nothing, tight)"""
    D, ok = lists(z); CM, q = model(name); tr = CM.track(); S = np.load(os.path.join(CM.EXT, "wbm11/stars.npz")); o = CM.stars(z, S, tr); x, M, BP = (o[a][ok].copy() for a in ("x", "M", "BP")); c = np.load(O26 / ("s_%s_%s_%s.npz" % (z, law, foot))); P_ = np.where(D["swap"][:, None, None], c["P"][:, ::-1], c["P"]); sp = np.load(O29 / ("speed_%s.npz" % z)); b = sp["bright"][ok]; r = np.arange(len(b))
    if x_ is not None: x = x_
    n = len(x); out = np.full((n, 8), np.nan); good = np.isfinite(x).all(1); pk = np.diff(CM.QE) / .9; pk = np.where(CM.QC > .9, pk * 1.5, pk); pk /= pk.sum()
    for s in range(0, n, 2000):
        k = np.arange(s, min(s + 2000, n)); k = k[good[k]]; R = []
        for j in (b[k], 1 - b[k]): g0, dk = densities(CM, q, x[k, j], M[k, j], BP[k, j], 0.); R.append((g0, np.einsum("i,nit->nt", pk, dk), np.einsum("ni,nit->nt", P_[k, j], dk)))
        (a, ta, ha), (c0, tc, hc) = R; f = lambda u, v: (u * v * q.pt).sum(1); out[k] = np.stack([f(a, c0), f(ta, c0), f(a, tc), f(ta, tc), f(ha, c0), f(ha, tc), f(a, hc), f(ta, hc)], 1)
    return dict(X=out, S=c["S"], r=c["r"], y=sp["y"][ok], v=sp["v"][ok], c=sp["c"][ok], x=x, M=M, BP=BP, P=P_, b=b)


def cls(y, lim=1.3): return np.where(~np.isfinite(y), 3, np.where(y < lim, 0, np.where(y < 2, 1, 2)))


def load(name="1", law="zones"): z = np.load(O29 / ("parts_%s_%s.npz" % (name, law))); return {k: z[k] for k in z.files}


def fit(T, use=None, lim=1.3, phi=None, one=False, w=None):
    """most likely t of the classes and phi"""
    u = (T["r"] < 1.1) & np.isfinite(T["X"]).all(1); u = u if use is None else u & use; X, S, k, l = T["X"][u], T["S"][u], cls(T["y"][u], lim), T["l"][u]; w = np.ones(len(S)) if w is None else w[u]; i1 = np.where(k < 3, k, 3 + l); i2 = 3 + l; Od = S / (1 - S)
    if one: i1 = i2 = np.zeros(len(S), int)

    def f(p):
        t = p[:-1]; ph = np.exp(p[-1]) if phi is None else phi; t1, t2 = t[i1], t[i2]; s = ph * Od / (1 + ph * Od); A = (1 - t1) * (1 - t2) * X[:, 0] + t1 * (1 - t2) * X[:, 1] + (1 - t1) * t2 * X[:, 2] + t1 * t2 * X[:, 3]; B = (1 - t2) * X[:, 4] + t2 * X[:, 5] + (1 - t1) * X[:, 6] + t1 * X[:, 7]; L = (1 - s) * A + s * B; g = np.zeros(len(p)); a = w / L
        d1 = (1 - s) * ((1 - t2) * (X[:, 1] - X[:, 0]) + t2 * (X[:, 3] - X[:, 2])) + s * (X[:, 7] - X[:, 6]); d2 = (1 - s) * ((1 - t1) * (X[:, 2] - X[:, 0]) + t1 * (X[:, 3] - X[:, 1])) + s * (X[:, 5] - X[:, 4]); np.add.at(g, i1, a * d1); np.add.at(g, i2, a * d2); g[-1] = (a * (B - A) * s * (1 - s)).sum() * (phi is None); return -(w * np.log(L)).sum(), -g
    n = 1 if one else 6; r = minimize(f, np.r_[np.full(n, .08), -.3], jac=True, method="L-BFGS-B", bounds=[(0, .95)] * n + [(-4, 2)]); return np.r_[r.x[:-1], np.exp(r.x[-1]) if phi is None else phi], -r.fun


def mean3(T, p, use=None, lim=1.3): u = (T["r"] < 1.1) & np.isfinite(T["X"]).all(1); u = u if use is None else u & use; N = np.bincount(cls(T["y"][u], lim), minlength=4)[:3]; return float((N * p[:3]).sum() / N.sum()), N


if __name__ == "__main__":
    t0 = time.time()
    if ARG[0] == "prep": prep()
    if ARG[0] == "parts":
        A = [eight(z, ARG[1], ARG[2]) for z in LISTS]; np.savez(O29 / ("parts_%s_%s.npz" % tuple(ARG[1:3])), l=np.concatenate([np.full(len(a["S"]), i) for i, a in enumerate(A)]), **{k: np.concatenate([a[k] for a in A]) for k in ("X", "S", "r", "y", "v", "c")}); print("parts", *ARG[1:], "%.0f s" % (time.time() - t0), flush=True)
    if ARG[0] == "made":
        CM, q = model("1"); A = {z: eight(z, "1", "zones") for z in LISTS}; tq = float(ARG[1]); R = []
        for sd in range(5):
            B_ = []
            for i, z in enumerate(LISTS):
                a = A[z]; g = np.random.default_rng([29, sd, i, int(100 * tq)]); n = len(a["S"]); r = np.arange(n); cum = np.cumsum(q.pt); t = CM.TG[np.searchsorted(cum, g.random(n) * cum[-1]).clip(0, len(CM.TG) - 1)]; C = np.cumsum(a["P"].reshape(n, -1), 1); pick = (C < (g.random(n) * C[:, -1])[:, None]).sum(1).clip(0, C.shape[1] - 1); has = g.random(n) < share(.55, a["S"]); nq = a["P"].shape[2]; pk = np.diff(CM.QE) / .9; pk = np.where(CM.QC > .9, pk * 1.5, pk); pk /= pk.sum(); k = cls(a["y"]); tb = np.r_[tq, .15, .5, .1][k]; new = np.full(a["x"].shape, np.nan)
                for j in (0, 1): H = CM.hat(a["M"][:, j]); rd = q.red(H)[:, 1:]; e = H @ q.eps; hid = has & (pick // nq == j); ti = ~hid & (g.random(n) < np.where(a["b"] == j, tb, .1)); kt = g.choice(nq, n, p=pk); v = H @ q.m + (H @ q.g) * t + g.normal(size=n) * q.sig(H, a["BP"][:, j]) + np.where(hid, rd[r, pick % nq], 0) + np.where(ti, rd[r, kt], 0); new[:, j] = np.where(g.random(n) < e, g.uniform(-.5, 1.17, n), v)
                E_ = eight(z, "1", "zones", x_=np.where(np.isfinite(a["x"]), new, np.nan)); B_.append(dict(E_, l=np.full(n, i)))
            T = {k: np.concatenate([b[k] for b in B_]) for k in ("X", "S", "r", "y", "l")}; p, _ = fit(T); R.append(p); print("planted quiet %.2f middle 0.15 noisy 0.50 others 0.10 phi 0.55: back" % tq, dict(zip(W8, p.round(3).tolist())), "%.0f s" % (time.time() - t0), flush=True)
        print("C2 mean of t(quiet) %.4f, planted %.2f" % (np.mean([p[0] for p in R]), tq), flush=True)
    if ARG[0] == "read":
        T = load(); p, L = fit(T); m, N = mean3(T, p); g = np.random.default_rng(29); n = len(T["S"]); bs = []
        for _ in range(100): w = np.bincount(g.integers(0, n, n), minlength=n).astype(float); q_, _ = fit(T, w=w); u = (T["r"] < 1.1) & np.isfinite(T["X"]).all(1); k = cls(T["y"]); NN = np.array([w[u & (k == j)].sum() for j in range(3)]); bs.append(np.r_[q_, (NN * q_[:3]).sum() / NN.sum()])
        bs = np.array(bs); one, L1 = fit(T, one=True); print("C3 one t for all: t %.3f phi %.2f (WBM26: 0.102 and 0.55)" % tuple(one)); ch = [("near alone", dict(use=T["l"] == 0)), ("far alone", dict(use=T["l"] == 1)), ("never used alone", dict(use=T["l"] == 2)), ("quiet: y under 1.15", dict(lim=1.15)), ("stars brighter than 10", dict(use=T["v"] < 10)), ("BP-RP over 0.8", dict(use=T["c"] > .8)), ("phi held at 1", dict(phi=1.))]; rows = [("main", T, {})] + [(a, T, b) for a, b in ch] + [(a, load(*b), {}) for a, b in (("old weights", ("1", "old")), ("colour model, other seed", ("2", "zones")), ("colour model, more that do not show", ("HI1", "zones")), ("colour model, fewer", ("LO1", "zones")))]; out = []
        for nm, t, kw in rows: q_, _ = fit(t, **kw); mm, NN = mean3(t, q_, kw.get("use"), kw.get("lim", 1.3)); out.append((nm, q_, mm, NN))
        full = [o for o in out if not o[0].endswith("alone")]; sq = (max(o[1][0] for o in full) - min(o[1][0] for o in full)) / 2; df = [o[2] - o[1][0] for o in full]; sd = (max(df) - min(df)) / 2; eq, ed = np.hypot(bs[:, 0].std(), sq), np.hypot((bs[:, -1] - bs[:, 0]).std(), sd)

        def word(q_, mm, s=1.): a, b = q_[0] / (eq * s), (mm - q_[0]) / (ed * s); return "CLOSE DOUBLES REDDEN THEM" if q_[0] < mm / 3 and b >= 3 else "SOMETHING ELSE REDDENS THEM" if q_[0] > 2 * mm / 3 and a >= 3 else "BOTH" if a >= 3 and b >= 3 else "CANNOT TELL"
        w0 = word(p, m); print("bright stars: quiet %d, middle %d, noisy %d" % tuple(N)); print("t(quiet) %.3f +- %.3f (resampling %.3f, rows %.3f) | t(middle) %.3f +- %.3f | t(noisy) %.3f +- %.3f | t(all bright) %.3f | others near %.3f far %.3f never used %.3f | phi %.2f +- %.2f | ln L above one t for all: %.1f" % (p[0], eq, bs[:, 0].std(), sq, p[1], bs[:, 1].std(), p[2], bs[:, 2].std(), m, *p[3:6], p[6], bs[:, 6].std(), L - L1)); print("C1 t(noisy) over 0.20 and above t(quiet) by %.1f errors" % ((p[2] - p[0]) / np.hypot(bs[:, 2].std(), bs[:, 0].std())))
        for nm, q_, mm, NN in out: print("%-40s quiet %.3f middle %.3f noisy %.3f all bright %.3f others %s phi %.2f | %s | %s" % (nm, *q_[:3], mm, q_[3:6].round(3).tolist(), q_[6], NN.tolist(), word(q_, mm, np.sqrt(N.sum() / NN.sum()))))
        ws = [word(q_, mm, np.sqrt(N.sum() / NN.sum())) for _, q_, mm, NN in out]; print("WORD:", w0 + (", FRAGILE" if any(w != w0 for w in ws) else "")); json.dump(dict(word=w0, rows={o[0]: dict(p=o[1].tolist(), mean=o[2], n=o[3].tolist(), word=w) for o, w in zip(out, ws)}, err_quiet=float(eq), err_diff=float(ed)), open(H29 / "wbm29.json", "w"), indent=1)
