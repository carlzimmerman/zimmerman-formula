"""WBM24 addendum A1: KEEP' without the motion rule. Everything the page asks for; prints counts only. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.argv = ["x", "a1"]
from wbm24_count import *
from astropy.coordinates import SkyCoord
import astropy.units as u
sys.path[:0] = [str(REPO / "closure_2026_12_24/WBM8_blind_rebuild"), str(REPO / "closure_2026_12_25/WBM20_companion_census")]; import wbm20_grade as GR; import wbm8_data as D
LIM = .44428; A = np.load(D.SIDE / "stage_A.npz"); f = lambda k: np.nan_to_num(A[k].astype(float)); ra, dec, pr, pd, plx, e = f("ra"), f("dec"), f("pmra"), f("pmdec"), f("parallax"), f("parallax_error"); G, em, bb, rw, pk = f("phot_g_mean_mag"), np.hypot(f("pmra_error"), f("pmdec_error")) / 2 ** .5, f("b"), f("ruwe"), f("ipd_frac_multi_peak"); I = A["source_id"]; S0 = SkyCoord(ra - 17.5 * pr / 3.6e6 / np.cos(np.radians(dec)), dec - 17.5 * pd / 3.6e6, unit="deg")
R = systems(); R = [r for r in R if abs(SkyCoord(r["ra"][0], r["dec"][0], unit="deg").galactic.b.deg) > 15]; c = np.array([r["cls"] for r in R]); N = len(R)


def stands(shift=None):
    """which wide pairs have both stars in the table and pass every rule of the finder but the motion rule; and whether they pass that one too"""
    i, near = [], np.ones(N, bool)
    for w in (0, 1): x, y = np.array([r["ra"][w] for r in R]), np.array([r["dec"][w] for r in R]); dx, dy = (0, 0) if shift is None else shift; k, s, _ = SkyCoord(x + dx / np.cos(np.radians(y)), np.clip(y + dy, -89.9, 89.9), unit="deg").match_to_catalog_sky(S0); i.append(k); near &= s.arcsec < 3
    i, j = i; pm = (plx[i] / e[i] ** 2 + plx[j] / e[j] ** 2) / (e[i] ** -2 + e[j] ** -2); th = S0[i].separation(S0[j]).arcsec; ok = near & (i != j) & (G[i] < 17) & (G[j] < 17) & (plx[i] > 25 * e[i]) & (plx[j] > 25 * e[j]) & (th > 2 * pm) & (th < 30 * pm) & (abs(plx[i] - plx[j]) < np.where(th < 4, 6, 3) * np.hypot(e[i], e[j]))
    return i, j, ok, ok & (np.hypot(pr[i] - pr[j], pd[i] - pd[j]) < LIM * pm ** 1.5 * np.maximum(th, .1) ** -.5 + 2 * np.hypot(em[i], em[j])), pm, th


i, j, ok, bound, pm, th = stands(); g = np.random.default_rng(8); mv = []
for _ in range(5): r, t = g.uniform(1, 5, N) / 60, g.uniform(0, 2 * np.pi, N); mv.append(stands((r * np.cos(t), r * np.sin(t)))[2].mean())
L = GR.listed(np.unique(I[i])); ui = np.unique(I[i]); sol = np.any([L[k] for k in GR.SOLVED if k in L], 0)[np.searchsorted(ui, I[i])]; two = np.zeros(N, bool)
for n in np.flatnonzero(ok):                                              # a second star of this one by the census's rule (wbm20_find.third)
    a, b = i[n], np.flatnonzero((abs(dec - dec[i[n]]) < 2 * plx[i[n]] / 3600) & (abs(plx - plx[i[n]]) < .4 * plx[i[n]] + 3)); b = b[(b != a) & (b != j[n])]; q = np.hypot((ra[b] - ra[a]) * np.cos(np.radians(dec[a])), dec[b] - dec[a]) * 3600; k = (q > .05) & (q < 2 * plx[a]) & (q < .5 * th[n]) & (abs(plx[a] - plx[b]) < np.where(q < 4, 6, 3) * np.hypot(e[a], e[b])) & (np.hypot(pr[a] - pr[b], pd[a] - pd[b]) < LIM * plx[a] ** 1.5 * np.maximum(q, .05) ** -.5 + 2 * np.hypot(em[a], em[b])); two[n] = k.any()
marks = lambda line: (rw[i] < line) & (pk[i] <= 2) & ~two & ~sol; P, P11 = model(R), model(R, line=1.1); left = ok & marks(1.4); size, V, d = (np.array([r[k] for r in R]) for k in ("a", "V", "d")); acc = np.array([r["acc"] for r in R]); q = c == "control"
say = lambda t, r: print("%-26s known %3d, pass the rules %3d, left after the marks %3d | S' %.2f +- %.2f  f' %.3f  model P %.3f | KEEP' %.2f +- %.2f (68 %%: %.2f to %.2f)" % (t, r["n"], r["inlist"], r["left"], r["S"], r["eS"], r["f"], r["P"], r["keep"], r["err"], r["lo"], r["hi"]))
print("controls %d, pass the rules %d = %.0f %% | moved places %.3f %%" % (q.sum(), ok[q].sum(), 100 * ok[q].mean(), 100 * np.mean(mv))); main = keep(R, ok, left, P); say("tight, 3 to 100 au", main); test = keep(R, ok, left, P, "test"); say("test, 300 to 2,000 au", test)
for t, s in (("3 to 10 au", size < 10), ("10 to 30 au", (size >= 10) & (size < 30)), ("30 to 100 au", size >= 30), ("brighter than V 9", V < 9), ("fainter than V 9", V >= 9), ("nearer than 75 pc", d < 75), ("farther than 75 pc", d >= 75), ("without an acceleration", ~acc)): say("  " + t, keep(R, ok, left, P, sel=s))
say("  RUWE under 1.10", keep(R, ok, ok & marks(1.1), P11))
# K4': the motion rule as the model sees it: kick of the hidden star and a wide orbit by Newton at the real separation
import wbm20_hide as HD; n = 400; t = lambda x: np.repeat(np.asarray(x, float), n); rng = np.random.default_rng(6); pool = np.load(X / "wbm5/sky_nohidden.npz")["U|N"].astype(float).ravel(); pool = pool[np.isfinite(pool)]; aa, qq = t([r["a"] for r in R]), np.nan_to_num(t([r["q"] for r in R]), nan=.5).clip(.1, 1)


class Given:
    k = 0
    def uniform(s, *z): s.k += 1; return np.log(np.maximum(aa, .51)) if s.k == 1 else qq if s.k == 2 else rng.uniform(*z)
    def random(s, *z): return rng.random(*z)


Gm = t(np.nan_to_num(V, nan=9.) - .2); O = HD.library(t(d), t([r["s"] / 1e3 for r in R]), Gm - 5 * np.log10(t(d) / 10), Gm, Given(), chunk=10 ** 9); th0 = np.array([r["s"] for r in R]) / d; vc = 29.785 * np.sqrt(np.array([max(r["M"], .3) for r in R]) / np.array([r["s"] for r in R])) / 4.74047e-3 / d  # mas a year
z = pool[rng.integers(0, len(pool), N * n)] * t(vc); w = rng.uniform(0, 2 * np.pi, N * n); mu = O["mu"] * np.where(t(c == "control"), 0, 1)[:, None]; dm = np.hypot(z * np.cos(w) + mu[:, 0], z * np.sin(w) + mu[:, 1]); lim = LIM * (1e3 / d) ** 1.5 * th0 ** -.5 + .15; good = (dm < t(lim)); pas, _ = HD.passes(O, np.load(X / "wbm20/fit.npz")["p"], 1.01); mark = pas.reshape(N, n)
mr = lambda s: good.reshape(N, n)[s].mean(); T = c == "tight"; both = (good.reshape(N, n) * mark)[T].mean() / mark[T].mean(); first = json.load(open(X / "wbm24_keep.json"))["main"]; print("motion rule: model passes controls %.2f, tight %.2f (of those that pass the marks %.2f) | seen, of those that pass the other rules: controls %.2f, tight %.2f, tight and past the marks %.2f" % (mr(q), mr(T), both, bound[ok & q].mean(), bound[ok & T].mean(), bound[left & T].mean() if (left & T).any() else np.nan))
k4 = first["keep"] / (both / mr(q)); e4 = first["err"] / (both / mr(q)); print("K4' second way: first count %.2f +- %.2f over %.2f = %.2f +- %.2f" % (first["keep"], first["err"], both / mr(q), k4, e4)); m = ok & T; print("marks of the %d tight ones: RUWE over 1.4 %d, double images %d, seen as two %d, solved %d" % (m.sum(), (rw[i][m] > 1.4).sum(), (pk[i][m] > 2).sum(), two[m].sum(), sol[m].sum()))
print("K1'", q.sum() >= 40 and ok[q].mean() >= .4, "| K2' %.1f errors" % (abs(test["keep"] - 1) / max(test["err"], 1e-9)), "| K3'", np.mean(mv) < .01, "| K4' %.1f errors" % (abs(main["keep"] - k4) / np.hypot(main["err"], e4)))
