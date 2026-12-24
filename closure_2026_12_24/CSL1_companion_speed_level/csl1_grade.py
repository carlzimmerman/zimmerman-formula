"""CSL1: the level graded (FROZEN_CRITERIA.md). python3 -W ignore -B csl1_grade.py checks | forecast | word
checks: each simulated sky in turn is 'the sky', read with the other three. forecast: the models' levels at the real companions' places. word: the real reading set beside them.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from csl1_lib import *; from scipy.stats import chi2 as X2, norm; LG = []
def P(s=""): print(s, flush=True); LG.append(s)
def out(n, o): P(END2); open(os.path.join(ME, n + ".out"), "w").write("\n".join(LG) + "\n"); json.dump(o, open(os.path.join(ME, n + ".json"), "w"), default=lambda v: v.tolist())
SIMS = ("Simba", "TNG100", "TNG300", "EAGLE"); CV = {n: json.load(open(os.path.join(ME, "csl1_curve_%s.json" % n))) for n in SIMS}; F = L10(np.array(CV["Simba"]["F"])); MAIN = ("halo", "within 600 kpc", "within R200"); SELF = ("inside 190 kpc", "lone out to 1 Mpc"); row = lambda v: "  ".join("%.2f" % x for x in 10 ** np.asarray(v)); PLANTS = ("moster", "lensing", "calm2", "calm7")
def inv(r, c):
    """true level (log) from the read one, by a curve; straight on beyond its ends, never beyond a factor 5"""
    if np.isnan(c).any() or np.isnan(r): return np.nan
    c = np.maximum.accumulate(c + 1e-6 * np.arange(len(c))); j = np.clip(np.searchsorted(c, r) - 1, 0, len(c) - 2); return float(np.clip(F[j] + (r - c[j]) * (F[j + 1] - F[j]) / max(c[j + 1] - c[j], .005), -.7, .7))
def true(read, stat, sims=SIMS, rows=MAIN):
    """the sky's true level in the four steps, with its error matrix: scatter among skies, choices inside a sky, the sky's own counts"""
    get = lambda n, k, r=read: np.array([inv(r[q], np.array(CV[n]["sims"][n]["rows"][k])[:, q]) for q in range(4)]); A = np.array([np.nanmean([get(n, k) for k in rows], 0) for n in sims]); m = np.nanmean(A, 0); d = np.nan_to_num(A - m); C1 = d.T @ d / (len(sims) - 1)
    C2 = np.zeros((4, 4)); N = 0
    for a, n in enumerate(sims):
        for k in CV[n]["sims"][n]["rows"]:
            if k in SELF: continue
            e = np.nan_to_num(get(n, k) - A[a]); C2 += np.outer(e, e); N += 1
    h = np.array([np.nanmean([(get(n, k, read + stat)[q] - get(n, k, read - stat)[q]) / 2 for n in sims for k in rows]) for q in range(4)]); return m, C1 + C2 / N + np.diag(h ** 2), A, (np.sqrt(np.diag(C1)), np.sqrt(np.diag(C2 / N)), h)
def fore(t, sims=SIMS, rows=MAIN):
    """what the reading should show for a true level t (log, four steps): middle of the skies and the error matrix (scatter of skies, choices inside a sky)"""
    get = lambda n, k: np.array([np.interp(t[q], F, c[:, q]) if not np.isnan(c[:, q]).any() else np.nan for c in (np.array(CV[n]["sims"][n]["rows"][k]),) for q in range(4)]); A = np.array([np.nanmean([get(n, k) for k in rows], 0) for n in sims]); m = np.nanmean(A, 0); d = np.nan_to_num(A - m); N = len(sims); C1 = d.T @ d / (N - 1) * (1 + 1 / N); C1 = .5 * C1 + .5 * np.diag(np.diag(C1)) + np.eye(4) * .03 ** 2; C2, n_ = np.zeros((4, 4)), 0
    for a, n in enumerate(sims):
        for k in CV[n]["sims"][n]["rows"]:
            if k not in SELF: e = np.nan_to_num(get(n, k) - A[a]); C2 += np.outer(e, e); n_ += 1
    J = np.array([(np.nanmean([[np.interp(t[q] + .05, F, np.array(CV[n]["sims"][n]["rows"][k])[:, q]) - np.interp(t[q] - .05, F, np.array(CV[n]["sims"][n]["rows"][k])[:, q]) for q in range(4)] for n in sims for k in rows], 0)) / .1]).ravel(); return m, C1 + C2 / n_, J
def left(sims=SIMS):
    """what the curve of 'law times f' gives back for halos that are not of the law's shape, less the truth: middle and scatter"""
    d = np.array([np.array(CV[n]["sims"][n]["plant_" + m][2]) - CV[n]["sims"][n]["plant_" + m][0] for n in sims for m in PLANTS]); return np.nanmean(d, 0), np.nanstd(d, 0)
def miss(rd, st, t, extra, sims=SIMS, rows=MAIN):
    """errors between the reading and what level t should read; extra: error matrix of the true level itself"""
    m, C, J = fore(t, sims, rows); d = rd - m; C = C + np.diag(np.asarray(st) ** 2) + J[:, None] * np.asarray(extra) * J; c = float(d @ np.linalg.solve(C, d)); p = X2.sf(c, 4); return c, float(norm.isf(p / 2)) if p < 1 else 0., d / np.sqrt(np.diag(C))
WORD = lambda z: "HOLDS" if z <= 2 else "STRAINED" if z <= 3 else "BREAKS"
if __name__ == "__main__" and sys.argv[1] == "checks":
    P("each simulated sky read with the other three; errors of the real sky's counts put on"); st = np.array([.025, .018, .013, .012]); ok = {}; R = {}
    for n in SIMS:
        o = [k for k in SIMS if k != n]; S = CV[n]["sims"][n]; lf, ls = left(o)
        for m in ("law",) + PLANTS + ("None",):
            rd = np.array(S["rows"]["halo"])[7] if m == "law" else np.array(S["plant_" + m][1]); a, C, *_ = true(rd, st, o); g = {}
            for t in ("law",) + PLANTS + (("None",) if m == "None" else ()): tr = np.zeros(4) if t == "law" else np.array(S["plant_" + t][0]) + lf; g[t] = miss(rd, st, tr, np.zeros((4, 4)) if t == "law" else np.diag(ls ** 2), o)[1]
            P("%-7s planted %-8s found %s +- %s | misses: %s" % (n, "its own" if m == "None" else m, row(a), " ".join("%.2f" % q for q in np.sqrt(np.diag(C))), " ".join("%s %.1f" % (("own" if k == "None" else k), v) for k, v in g.items()))); R[n, m] = g
    good = [R[n, m][m] for n in SIMS for m in ("law",) + PLANTS]; bad = [R[n, m][t] for n in SIMS for m in ("law",) + PLANTS for t in ("law",) + PLANTS if t != m]; lawbad = [R[n, "calm2"]["law"] for n in SIMS] + [R[n, "lensing"]["law"] for n in SIMS]; P("the planted model holds in %d of %d, breaks in %d; a wrong one is refused (above 2) in %d of %d, broken in %d; the law refused when eta 2 or lensing halos are planted: %d of 8" % (sum(q <= 2 for q in good), len(good), sum(q > 3 for q in good), sum(q > 2 for q in bad), len(bad), sum(q > 3 for q in bad), sum(q > 2 for q in lawbad))); passed = sum(q <= 2 for q in good) >= 17 and not any(q > 3 for q in good); P("CHECK %s (asked: the planted model holds in at least 17 of 20 and never breaks)" % ("PASSED" if passed else "FAILED")); P("left over for halos not of the law's shape (dex): %s, scatter %s" % tuple(np.round(q, 3) for q in left())); out("csl1_checks", dict(ok=bool(passed), good=good, bad=bad))
ETA, AM = (0., 1., 2., 3., 4., 5.5, 7., 10., 14., 20.), (.35, .5, .7, 1., 1.4)
def slim(tag="sky", **kw):
    """the real sky, kept on disk after the first reading"""
    import pickle; p = os.path.join(STORE, tag + ".pkl")
    if not os.path.exists(p): s = Sky(**kw); pickle.dump(s.__dict__, open(p, "wb")); return s
    s = Sky.__new__(Sky); s.__dict__ = pickle.load(open(p, "rb")); return s
if __name__ == "__main__" and sys.argv[1] == "forecast":
    import cgs1_models as CM; CM.GH = np.polynomial.hermite_e.hermegauss(3); ft = sys.argv[2]; s = slim(); half = np.isin(s.i, s.u[::2]); Q = {k: v[half] for k, v in s.Q.items()}; st, x, mb = step_of(s.mb)[half], s.x[half], s.mb[half]; o = {}
    def lev(mod, K_=s.K, **kw): y = logsig(s.H, Q, mod, K_, **{"ft": ft, **kw}); b = logsig(s.H, Q, "law", K_, e=1e-6); return np.array([(y - b)[st == n].mean() for n in range(4)]), lsq(y, x, mb)
    for name, mod, kw in [("law", "law", {})] + ([(n, n, {}) for n in ("lensing", "moster", "behroozi", "count")] if ft == "canonical" else []) + [("eta 4", "calm", dict(eta=4.)), ("eta 2", "calm", dict(eta=2.)), ("eta 7", "calm", dict(eta=7.))]:
        t, b = lev(mod, **kw)
        if name in ("law", "lensing", "eta 4"): D = [lev(mod, **kw, **q)[0] - t for q in (dict(s=.1), dict(g=.06), dict(e=.16))] + [lev(mod, kernel(2.6), **kw)[0] - t, lev(mod, kernel(2.2, 600.), **kw)[0] - t]
        o[name] = dict(t=t.tolist(), C=sum(np.outer(d, d) for d in D).tolist(), b=b); P("%-9s %-9s true level over the law's %s, slope with gas share %+.3f | stars +0.1 dex moves the level by %s" % (ft, name, row(t), b, " ".join("%+.3f" % q for q in D[0])))
    o["grid"] = []
    for lam, am in [(0., a) for a in AM] + [(.47, .7)]:
        for e in ETA: t, b = lev("calm", eta=e, am=am, lam=lam); o["grid"].append([am, e, lam, *t.tolist(), b])
    P("grid of eta and growth stored: levels in four steps and the gas-share slope"); out("csl1_forecast_" + ft, o)
def forecasts_():
    o = {ft: json.load(open(os.path.join(ME, "csl1_forecast_%s.json" % ft))) for ft in FT}
    for ft in FT:
        g = np.array(o[ft]["grid"]); r = []
        for lam, am in sorted({(a, b) for a, b in g[:, [2, 0]].tolist()}): k = (g[:, 2] == lam) & (g[:, 0] == am); r += [[am, e, lam] + [float(np.interp(e, g[k, 1], g[k, c])) for c in range(3, 8)] for e in np.arange(0, 20.1, .5)]
        o[ft]["grid"] = r
    return o
LIGHT = dict(canonical=(2., 6.5), alt=(2.1, 8.1))      # GWP17: supplies the light of lone galaxies allows at 2 errors; growth 0.5 to 1
def sky_read(s, cells_=None, sub=None, seed=6, n=60):
    rg = np.random.default_rng(seed); st = step_of(s.mb); ce = np.digitize(s.R, RINGS) if cells_ is None else cells_; sub = np.ones(len(st), bool) if sub is None else sub; f = lambda w: np.array([fitx(s.dv[k], s.s0[k], np.ones((k.sum(), 1)), ce[k], 1000., None if w is None else w[k])[0] for k in (sub & (st == q) for q in range(4))]); return f(None), np.std([f(np.bincount(rg.integers(0, len(s.u), len(s.u)), minlength=len(s.u))[s.inv] + 1e-9) for _ in range(n)], 0)
def grade(rd, st, FCS, sims=SIMS, rows=MAIN):
    lf, ls = left(sims); o = {}
    for ft in FT:
        W = {}
        for n, v in FCS[ft].items():
            if n != "grid": law = n == "law"; W[n] = miss(rd, st, np.array(v["t"]) + (0 if law else lf), np.array(v["C"]) + (0 if law else np.diag(ls ** 2)), sims, rows)
        X = np.array(FCS[ft]["eta 4"]["C"]) + np.diag(ls ** 2); G_ = []
        for am, e, lam, t1, t2, t3, t4, b in FCS[ft]["grid"]: c, z, _ = miss(rd, st, np.array([t1, t2, t3, t4]) + lf, X, sims, rows); zs = (-.059 - (.91 * b + .012)) / math.hypot(.017, .014); G_.append((am, e, lam, c, z, zs, float(norm.isf(X2.sf(c + zs * zs, 5) / 2))))
        o[ft] = (W, np.array(G_))
    return o
def joint(G_, ft):
    both = (G_[:, 4] <= 2) & (abs(G_[:, 5]) <= 2); lt = (G_[:, 1] >= LIGHT[ft][0]) & (G_[:, 1] <= LIGHT[ft][1]) & (G_[:, 0] >= .5) & (G_[:, 0] <= 1.); return "A SETTING FITS BOTH" if (both & lt).any() else "ONLY WHERE THE LIGHT FORBIDS IT" if both.any() else "NONE", both, lt
def say_all(name, a, C, FCS, sims=SIMS, rows=MAIN, loud=False):
    g = grade(a, C, FCS, sims, rows); w = []
    for ft in FT:
        W, G_ = g[ft]; j, both, lt = joint(G_, ft); w += [WORD(W[n][1]) for n in ("law", "eta 2", "eta 4", "eta 7") if n in W] + [j]
        P("%-34s %-9s %s | %s; settings the light allows that fit level %d, slope %d, both %d of %d" % (name, ft, "; ".join("%s %.1f %s" % (n, v[1], WORD(v[1])) for n, v in W.items()), j, (lt & (G_[:, 4] <= 2)).sum(), (lt & (abs(G_[:, 5]) <= 2)).sum(), (lt & both).sum(), lt.sum()))
        if loud:
            for n, v in W.items(): P("      %-9s step by step (errors): %s" % (n, " ".join("%+.1f" % q for q in v[2])))
            for lam in (0., .47):
                for am in AM: q = (G_[:, 0] == am) & (G_[:, 2] == lam); r = lambda k: "none" if not (q & k).any() else "%g to %g" % (G_[q & k, 1].min(), G_[q & k, 1].max()); P("      growth %.2f, lam %.2f: eta by the level %s; by the slope %s; both %s" % (am, lam, r(G_[:, 4] <= 2), r(abs(G_[:, 5]) <= 2), r(both)))
            for nm, k in (("allowed by the light", lt), ("anywhere", np.ones(len(G_), bool))): i = np.flatnonzero(k)[np.argmin(G_[k, 6])]; P("      best %s: growth %g eta %g lam %g: level %.1f, slope %+.1f, all five numbers %.1f errors" % (nm, *G_[i, :3], G_[i, 4], G_[i, 5], G_[i, 6]))
    return w
if __name__ == "__main__" and sys.argv[1] == "word":
    assert json.load(open(os.path.join(ME, "csl1_checks.json")))["ok"] or "anyway" in sys.argv; FCS = forecasts_(); s = slim(); rd, st = sky_read(s); a, C, A, parts = true(rd, st); P("read level %s +- %s" % (row(rd), " ".join("%.3f" % q for q in st * 2.303 * 10 ** rd))); P("true level %s, errors (dex) %s; from skies %s, choices %s, counts %s" % (row(a), *[" ".join("%.3f" % x for x in q) for q in (np.sqrt(np.diag(C)), *parts)]))
    for n, q in zip(SIMS, A): P("   by %-7s alone: %s" % (n, row(q)))
    base = say_all("MAIN", rd, st, FCS, loud=True); R = []
    def again(name, a_, C_, sims=SIMS, rows=MAIN): w = say_all(name, a_, C_, FCS, sims, rows); ch = w != base; R.append(ch); P("      %s" % ("changes a word" if ch else "same words"))
    for n in SIMS: o = [k for k in SIMS if k != n]; again("without " + n, rd, st, o)
    for k in MAIN + ("hosts really centrals", "lighter half of halos", "strangers share half"): again("only: " + k, rd, st, rows=(k,))
    r2, s2 = sky_read(s, s.ce); P("read with CGS1's own cells: %s" % row(r2)); again("CGS1's own cells", r2, s2)
    r2, s2 = sky_read(s, sub=s.R < 190); P("inside 190 kpc, read: %s" % row(r2)); q = true(r2, s2, rows=("inside 190 kpc",)); P("   true %s +- %s" % (row(q[0]), " ".join("%.2f" % x for x in np.sqrt(np.diag(q[1]))))); again("inside 190 kpc, both skies", r2, s2, rows=("inside 190 kpc",))
    z = slim("sky_1mpc", iso=1000.); r2, s2 = sky_read(z); P("lone out to 1 Mpc, read: %s" % row(r2)); q = true(r2, s2, rows=("lone out to 1 Mpc",)); P("   true %s +- %s" % (row(q[0]), " ".join("%.2f" % x for x in np.sqrt(np.diag(q[1]))))); again("lone out to 1 Mpc, both skies", r2, s2, rows=("lone out to 1 Mpc",))
    P("%d of %d rows change a word: %s" % (sum(R), len(R), "FRAGILE" if any(R) else "not fragile")); out("csl1_word", dict(read=rd, stat=st, true=a, C=C.tolist(), words=base))
