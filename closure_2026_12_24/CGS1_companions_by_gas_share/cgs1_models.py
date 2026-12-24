"""CGS1: what each model says the companions' speeds do with gas share at equal ordinary mass; and what this sky can see. Made-up speeds only. python3 -W ignore -B cgs1_models.py forecast | power N
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from cgs1_lib import *; import time; LG = []
def P(s=""): print(s, flush=True); LG.append(s)
GH = np.polynomial.hermite_e.hermegauss(5)
def dens(H):
    """d ln(number) / d mass in stars and gas, from the sample itself, smoothed by 0.15 dex (GSH1's way)"""
    from scipy.ndimage import gaussian_filter; from scipy.interpolate import RegularGridInterpolator as RG_; h = .05; ex, ey = np.arange(5.5, 13, h), np.arange(6.5, 12.5, h); k = H["lone"]; D = np.log(gaussian_filter(np.histogram2d(H["ms"][k], H["mg"][k], (ex, ey))[0], 3) + 1e-3); a, b = np.gradient(D, h); c = (ex[1:] - h / 2, ey[1:] - h / 2); q = np.stack([H["ms"], H["mg"]], 1); return [np.clip(RG_(c, z, bounds_error=False, fill_value=0)(q), -10, 10) for z in (a, b)]
def logsig(H, Q, model, K, e=.12, s=0., sm=0., g=0., glean=0., **kw):
    """mean log speed spread at each companion, over the true star masses that can lie behind the listed one. e: random star-mass error; s, sm, g: shared shifts of stars, of their slope with mass, of gas"""
    i0, i = np.unique(Q["i"], return_inverse=True); a, b = (z[i0] for z in H["dens"]); ms, mg = H["ms"][i0], H["mg"][i0] + H["eg"][i0] ** 2 * b + g + glean * H["x"][i0]; o = 0
    for n, w in zip(*GH): o = o + w / GH[1].sum() * L10(sigma(v2(model, ms + e * e * a + e * n + s + sm * (ms - 10.5), mg, **kw), i, Q["R"], K))
    return o
def lsq(y, x, m, w=None):
    """slope of y on x with a level per step of ordinary mass and one slope with mass inside the steps"""
    w = np.ones(len(y)) if w is None else w; _, m_ = np.unique(np.digitize(m, MB), return_inverse=True); n = np.bincount(m_, w); q = lambda a: a - (np.bincount(m_, w * a) / n)[m_]; A = np.stack([q(x), q(m)], 1); return float(np.linalg.solve((A.T * w) @ A, (A.T * w) @ q(y))[0])
MODELS = [("law alone, canonical", "law", dict(ft="canonical")), ("law alone, alt", "law", dict(ft="alt")), ("ordinary halos by star mass: lensing", "lensing", {}), ("ordinary halos by star mass: Moster", "moster", {}), ("ordinary halos by star mass: Behroozi", "behroozi", {}), ("ordinary halos by ordinary mass", "count", {})] + [("calm charge, %s, eta %g, lam %g" % (f, e, l), "calm", dict(ft=f, eta=e, lam=l)) for f in FT for e in (0., 1., 2., 3., 4.5, 7.) for l in (0., .47)]
if __name__ == "__main__" and sys.argv[1] == "forecast":
    H, Q, o = sample(); H["dens"] = dens(H); K = kernel(); x, mb, R = H["x"][Q["i"]], H["mb"][Q["i"]], Q["R"]; inn, out = R < 100, R >= 100
    P("Slope of log speed with log gas over stars at equal ordinary mass, for the %d companions in the window at their own places; made from the models alone. Middle speed spread along the line of sight at ordinary mass 10.4 to 10.6." % len(x)); P("%-46s %8s %8s %8s | %6s | inputs: %s" % ("", "all", "30-100", "100-300", "km/s", "star error 0.16; stars +0.1; star slope +0.03; gas +0.06; gas lean +0.025; companions r^-2.6; out to 600 kpc"))
    for n, m, kw in MODELS:
        f = lambda K_=K, **k: logsig(H, Q, m, K_, **{**kw, **k}); y = f(); b = lsq(y, x, mb); k = (mb > 10.4) & (mb < 10.6); w = [lsq(f(**z), x, mb) - b for z in (dict(e=.16), dict(s=.1), dict(sm=.03), dict(g=.06), dict(glean=.025))] + [lsq(f(z), x, mb) - b for z in (kernel(2.6), kernel(2.2, 600.))]; P("%-46s %+8.3f %+8.3f %+8.3f | %6.0f | %s" % (n, b, lsq(y[inn], x[inn], mb[inn]), lsq(y[out], x[out], mb[out]), 10 ** np.median(y[k]), " ".join("%+.3f" % z for z in w)))
    P(END); open(os.path.join(HERE, "cgs1_forecast.out"), "w").write("\n".join(LG) + "\n")
if __name__ == "__main__" and sys.argv[1] == "power":
    n = int(sys.argv[2]); H, Q, o = sample(); H["dens"] = dens(H); K = kernel(); x, mb, R, i = H["x"][Q["i"]], H["mb"][Q["i"]], Q["R"], Q["i"]; ce, m = cells(H, Q), np.digitize(mb, MB); s0 = 10 ** logsig(H, Q, "law", K, e=1e-6); rg = np.random.default_rng(11); W = o["W"]; t = time.time(); i0, inv = np.unique(i, return_inverse=True); inn = R < 100
    for name, mod, kw in (MODELS[0], MODELS[2], MODELS[3], MODELS[6 + 4]):
        o_ = []; y = logsig(H, Q, mod, K, **kw)
        for _ in range(n):
            a, b = (z[i0] for z in H["dens"]); ms = H["ms"][i0] + .0144 * a + .12 * rg.normal(size=len(i0)); mg = H["mg"][i0] + H["eg"][i0] ** 2 * b + H["eg"][i0] * rg.normal(size=len(i0)); s = sigma(v2(mod, ms, mg, **kw), inv, R, K); s = s * 10 ** (.10 * rg.normal(size=len(i0)))[inv]; bg = rg.random(len(x)) < .17; v = np.where(bg, rg.uniform(-W, W, len(x)), rg.normal(size=len(x)) * np.sqrt(s * s + EV ** 2)); v = np.where(abs(v) < W, v, rg.uniform(-W, W, len(x)))
            o_.append([fit(v, s0, x, m, ce, W)[0]] + [fit(v[k], s0[k], x[k], m[k], ce[k], W)[0] for k in (inn, ~inn)])
        o_ = np.array(o_); P("truth %-42s slope expected %+.3f; found %+.3f, scatter %.3f | 30 to 100 kpc %+.3f, %.3f | 100 to 300 kpc %+.3f, %.3f" % (name, lsq(y, x, mb), *[z for k in range(3) for z in (o_[:, k].mean(), o_[:, k].std())])); print("%.0f s" % (time.time() - t))
    P("each host's own speed scattered by 0.10 dex; 17 per cent strangers; %d made-up skies each" % n); P(END); open(os.path.join(HERE, "cgs1_power.out"), "w").write("\n".join(LG) + "\n")
