"""CGS1 (FROZEN_CRITERIA.md): checks before the word, then the word, then the rows. python3 -W ignore -B cgs1.py checks | word | rows
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from cgs1_lib import *; from cgs1_models import *; from scipy.special import erf; LG = []; OUT = os.environ.get("CGS1_OUT", HERE)   # where the word is kept while the blind program is written
def P(s=""): print(s, flush=True); LG.append(s)
def save(n): P(END); open(os.path.join(OUT if n != "cgs1_checks" else HERE, n + ".out"), "w").write("\n".join(LG) + "\n")
def fitx(dv, s0, X, cell, W, w=None, ev=EV, it=80):
    """as cgs1_lib.fit, with any columns X for the log width. Returns the coefficients"""
    w = np.ones(len(dv)) if w is None else w; _, cell = np.unique(cell, return_inverse=True); th = np.zeros(X.shape[1]); f = np.full(cell.max() + 1, .2); nc = np.maximum(np.bincount(cell, w), 1e-9); q2 = dv ** 2
    for n in range(it):
        v = s0 ** 2 * 10 ** (2 * np.clip(X @ th, -1.5, 1.5)); s2 = v + ev ** 2; s = np.sqrt(s2); g = np.exp(-.5 * q2 / s2) / (s * math.sqrt(2 * math.pi)) / erf(W / s / math.sqrt(2)); p = (1 - f[cell]) * g; p = p / (p + f[cell] / (2 * W)); f = np.clip(np.bincount(cell, w * (1 - p)) / nc, 1e-4, .999); k = 2.302585 * v / s2; r = w * p * k * (q2 / s2 - 1); h = 2 * w * p * k * k; d = np.linalg.solve((X.T * h) @ X + 1e-9 * np.eye(X.shape[1]), X.T @ r); d = np.clip(d, -.15, .15); th = th + d
        if n > 8 and abs(d).max() < 1e-5: break
    return th
class Sky:
    def __init__(s, **o):
        s.H, s.Q, s.o = sample(**o); H, Q = s.H, s.Q; i = s.i = Q["i"]; s.x, s.mb, s.R, s.dv, s.W = H["x"][i], H["mb"][i], Q["R"], Q["dv"], s.o["W"]; H["dens"] = dens(H); s.K = kernel(); s.ce, s.m = cells(H, Q), np.digitize(s.mb, MB); s.s0 = 10 ** logsig(H, Q, "law", s.K, e=1e-6); s.shift = lsq(np.log10(s.s0), s.x, s.mb); s.u, s.inv = np.unique(i, return_inverse=True); s.steps = np.eye(s.m.max() + 1)[s.m][:, np.unique(s.m)]
    def b(s, dv=None, x=None, w=None, sub=None, ev=EV, ce=None, X=None):
        """b plus the slope of log s0 on x inside the mass steps"""
        dv = s.dv if dv is None else dv; x = s.x if x is None else x; ce = s.ce if ce is None else ce; k = slice(None) if sub is None else sub; w = None if w is None else w[k]
        X = np.c_[s.steps, x] if X is None else X; return fitx(dv[k], s.s0[k], X[k][:, X[k].any(0)], ce[k], s.W, w, ev)[-1] + (lsq(np.log10(s.s0[k]), x[k], s.mb[k]) if sub is not None else s.shift)
    def boot(s, n=200, seed=1, **kw):
        rg = np.random.default_rng(seed); nh = len(s.u); H = s.H; p = xyz(H["ra"], H["dec"])[s.u] * (H["cz"][s.u] / 70)[:, None]; cu = np.unique(np.floor(p / 40).astype(int), axis=0, return_inverse=True)[1].ravel(); nc = cu.max() + 1; o = []
        for g, k in ((np.arange(nh), nh), (cu, nc)): o.append(np.std([s.b(w=np.bincount(rg.integers(0, k, k), minlength=k)[g][s.inv] + 1e-9, **kw) for _ in range(n)]))
        return o
    def shuffled(s, n=200, seed=2):
        rg = np.random.default_rng(seed); xh = s.H["x"][s.u]; mh = np.digitize(s.H["mb"][s.u], MB); o = []
        for _ in range(n):
            y = xh.copy()
            for q in np.unique(mh): k = np.flatnonzero(mh == q); y[k] = xh[rg.permutation(k)]
            x = y[s.inv]; H2 = dict(s.H, x=s.H["x"].copy()); H2["x"][s.u] = y; o.append(s.b(x=x, ce=cells(H2, s.Q)) - s.shift)
        return np.array(o)
FC = [("law", "law", {}), ("lensing", "lensing", {}), ("moster", "moster", {}), ("behroozi", "behroozi", {}), ("count", "count", {}), ("calm0", "calm", dict(eta=2., lam=0.)), ("calm47", "calm", dict(eta=2., lam=.47)), ("calm_eta0", "calm", dict(eta=0., lam=0.))]; STAR = ("lensing", "moster", "behroozi"); PL = json.load(open(os.path.join(HERE, "cgs1_plant.json")))
def forecasts(s, errors=None, sub=None):
    """{footing: {model: (true, read, error)}}"""
    o = {}
    k = slice(None) if sub is None else sub
    for ft in FT:
        o[ft] = {}
        for n, m, kw in FC:
            if ft == "alt" and m not in ("law", "calm"): o[ft][n] = o["canonical"][n]; continue
            kw = {**kw, "ft": ft}; g = lambda K_=s.K, **q: lsq(logsig(s.H, s.Q, m, K_, **{**kw, **q})[k], s.x[k], s.mb[k]); t = g()
            e = errors[ft][n][2] if errors else math.sqrt(sum((g(**q) - t) ** 2 for q in (dict(e=.16), dict(s=.1), dict(sm=.03), dict(g=.06), dict(glean=.025))) + (g(kernel(2.6)) - t) ** 2 + (g(kernel(2.2, 600.)) - t) ** 2 + (PL["shift"] / 2) ** 2 + PL["left"] ** 2); o[ft][n] = (t, PL["share"] * t + PL["shift"], e)
    return o
say = lambda z: "FITS" if abs(z) <= 2 else "STRAINED" if abs(z) <= 3 else "BREAKS"
def word(b, e, F):
    z = {n: (b - v[1]) / math.hypot(e, v[2]) for n, v in F.items()}; L = abs(z["law"]) <= 2; H = [abs(z[n]) <= 2 for n in STAR]
    w = "THE PULL GOES WITH THE STARS" if z["law"] < -2 and any(H) else "THE EDGES WERE MISREAD" if L and not any(H) else "CANNOT TELL" if L and any(H) else "NEITHER"; st = (z["law"] < -3) if w[4:8] == "PULL" else all(abs(z[n]) > 3 for n in STAR) if w[4:9] == "EDGES" else False; return w + (", strict" if st else ""), z
if __name__ == "__main__" and sys.argv[1] == "checks":
    s = Sky(); ok = []; P("companions %d round %d hosts; slope of log s0 on x %+.4f" % (len(s.i), len(s.u), s.shift)); q = s.shuffled(); ok.append(abs(q.mean()) < .003); P("1 shuffled gas shares: mean %+.4f, scatter %.4f: %s" % (q.mean(), q.std(), ok[-1]))
    t = lambda w=None: fitx(s.dv, s.s0, np.c_[s.mb - 10.5, np.ones(len(s.x)), s.x], s.ce, s.W, w)[0]; rg = np.random.default_rng(4); c = lsq2 = np.polyfit(s.mb, np.log10(s.s0), 1)[0]; e = np.std([t(np.bincount(rg.integers(0, len(s.u), len(s.u)), minlength=len(s.u))[s.inv] + 1e-9) for _ in range(60)]); v = t() + c; ok.append(.1 < v < .6 and v / e > 5); P("2 companions' speed against the host's ordinary mass: %+.3f +- %.3f dex per dex: %s" % (v, e, ok[-1]))
    i0, inv = s.u, s.inv; H = s.H; r = []
    for name, mod, kw in (MODELS[0], MODELS[2], MODELS[10]):
        y = lsq(logsig(H, s.Q, mod, s.K, **kw), s.x, s.mb); o = []
        for _ in range(60):
            a, d = (z[i0] for z in H["dens"]); ms = H["ms"][i0] + .0144 * a + .12 * rg.normal(size=len(i0)); mg = H["mg"][i0] + H["eg"][i0] ** 2 * d + H["eg"][i0] * rg.normal(size=len(i0)); S = sigma(v2(mod, ms, mg, **kw), inv, s.R, s.K) * 10 ** (.10 * rg.normal(size=len(i0)))[inv]; n = len(S); bg = rg.random(n) < .17; v = np.where(bg, rg.uniform(-s.W, s.W, n), rg.normal(size=n) * np.sqrt(S * S + EV ** 2)); v = np.where(abs(v) < s.W, v, rg.uniform(-s.W, s.W, n)); o.append(s.b(dv=v))
        r.append(np.mean(o) - y); P("3 planted sky, %s: true %+.3f, read %+.3f, scatter %.3f" % (name, y, np.mean(o), np.std(o)))
    ok.append(max(map(abs, r)) < .008); P("  all within 0.008: %s" % ok[-1]); d = s.b(dv=s.dv * 10 ** (-.06 * s.x)) - s.b(); ok.append(abs(d + .06) < .015); P("4 sabotage, speeds times 10^(-0.06 x): b moves by %+.3f: %s" % (d, ok[-1])); P("same answer from both fitting programs: %s" % (abs(fit(s.dv, s.s0, s.x, s.m, s.ce, s.W)[0] + s.shift - s.b()) < 5e-4)); P("ALL PASSED" if all(ok) else "FAILED: no word"); json.dump(dict(ok=bool(all(ok)), shuffle=float(q.std())), open(os.path.join(HERE, "cgs1_checks.json"), "w")); save("cgs1_checks")
if __name__ == "__main__" and sys.argv[1] == "word":
    c = json.load(open(os.path.join(HERE, "cgs1_checks.json"))); assert c["ok"]; s = Sky(); b = s.b(); e2 = s.boot(); e = max(e2 + [c["shuffle"]]); F = forecasts(s); P("slope of the companions' log speed with log gas over stars at equal ordinary mass: %+.4f +- %.4f (hosts %.4f, cubes %.4f, shuffled %.4f)" % (b, e, *e2, c["shuffle"])); O = dict(b=b, e=e, e_hosts=float(e2[0]), F=F)
    for ft in FT:
        w, z = word(b, e, F[ft]); O[ft] = w; P("%s: %s" % (ft, w)); P("   " + "; ".join("%s: true %+.3f read %+.3f +- %.3f, miss %+.1f %s" % (n, *F[ft][n], z[n], say(z[n])) for n in z))
    json.dump(O, open(os.path.join(OUT, "cgs1_word.json"), "w")); save("cgs1_word")
if __name__ == "__main__" and sys.argv[1] == "rows":
    from concurrent.futures import ProcessPoolExecutor as PP; O = json.load(open(os.path.join(OUT, "cgs1_word.json"))); base = [O[f] for f in FT]
    from cgs1_rows import ROWS, SHOWN, one
    with PP(5) as pool: R = list(pool.map(one, range(len(ROWS + SHOWN))))
    n = 0
    for (name, *_), (b, e, F, N, nh, z0) in zip(ROWS + SHOWN, R):
        cnt = (name in [r[0] for r in ROWS]); w = [word(b, e, F[f])[0] for f in FT]; zz = word(b, e, F["canonical"])[1]; ch = cnt and [q.split(",")[0] for q in w] != [q.split(",")[0] for q in base]; n += ch; P("%s %-44s companions %5d  b %+.3f +- %.3f | law %+.1f lensing %+.1f moster %+.1f behroozi %+.1f calm %+.1f | %s%s" % ("row  " if cnt else "shown", name, N, b, e, *[zz[k] for k in ("law", "lensing", "moster", "behroozi", "calm0")], w[0] if w[0] == w[1] else " / ".join(w), "  <- changes" if ch else ""))
    P("%d counted rows change the word: %s" % (n, "FRAGILE" if n else "not fragile")); save("cgs1_rows")
