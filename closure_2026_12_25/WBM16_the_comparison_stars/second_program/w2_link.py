"""WBM16 second program, step 6: the link between bend and RUWE, fitted on the field (listed stars included), then gate G4.   -> link.npz
RUWE^2 = core^2 + y. x = what the 9-number path takes off the misfit of the straight path, per CCD, over the usual scatter of one CCD position. y = slope(G) x exp(spread z), z a normal number; core = RUWE of quiet field stars of that brightness.
Fitted: slope brighter and fainter than G 15.1, spread; by greatest likelihood on field stars with D above 20, each star's chance counted among RUWE below 1.4, where all our stars must lie."""
from w2_lib import *
from w2_world import *
from scipy.optimize import minimize
Z_ = np.linspace(-3, 3, 41); ZW = np.exp(-Z_ ** 2 / 2); ZW /= ZW.sum()


def cores(Q):
    """RUWE of quiet field stars per bin of brightness, the highest tenth left out (they have other troubles)"""
    D = Q.T["base|Dn"]; r = Q.C["ruwe"]; return [np.sort(r[Q.nol][(Q.bF[Q.nol] == i) & (D[Q.nol] < 9.2)])[: -max(1, int((Q.bF[Q.nol] == i).sum() * .1))] for i in range(10)]


def fit_link(x, ru, G, b, co):
    cg = [c[:: max(1, len(c) // 25)] ** 2 for c in co]; w = .02; br = G < GCUT; L14 = 1.4 ** 2
    def lnl(p):
        tot = 0; sl = np.where(br, np.exp(p[0]), np.exp(p[1])); sp = np.exp(p[2])
        for i in range(len(x)):
            m = cg[b[i]][:, None] + (sl[i] * x[i] * np.exp(sp * Z_))[None]; s = w; d = np.exp(-((ru[i] ** 2 - m) / s) ** 2 / 2) / s; ok = 1 / (1 + np.exp(-(L14 - m) / (s * .6))); tot += np.log(max((d @ ZW).mean(), 1e-12)) - np.log(max((ok @ ZW).mean(), 1e-9))
        return -tot
    best = min((minimize(lnl, p0, method="Nelder-Mead", options=dict(xatol=.01, fatol=.02, maxiter=400)) for p0 in ([.2, .2, -.7], [.7, .7, -.3])), key=lambda r: r.fun); return np.exp(best.x)


def ruwe_of(p, x, G, b, co, g):
    sl = np.where(G < GCUT, p[0], p[1]); c = np.empty(x.shape);
    for i in range(10): q = np.broadcast_to(b == i, x.shape); c[q] = g.choice(co[i], int(q.sum()))
    return np.sqrt(c ** 2 + sl * np.maximum(x, 0) * np.exp(p[2] * np.clip(g.standard_normal(x.shape), -3, 3)))


def sky(Q, where, kind, p, co, v="base", g=None):
    """sets of a made-up sky with RUWE and the weight of every star or pair: our cuts passed, over the share of sets in which it passes. D over the sky's own middle."""
    import glob
    F = [load(f) for f in sorted(glob.glob(os.path.join(DRY if MODE == "own" else OUT, "sky_%s_%s_%s_[0-9]*.npz" % (where, kind, v))))]; O = {k: np.concatenate([f[k] for f in F]) for k in F[0] if k not in ("rows", "b")}; r, b = F[0]["rows"], F[0]["b"]; O["rows"], O["b"] = r, b; g = g or np.random.default_rng(163); O["G"] = Q.G[r]
    bb = Q.bF[r]; O["ruwe"] = ruwe_of(p, O["x"] / Q.one[r], Q.G[r], bb, co, g); O["star_ok"] = (O["ruwe"] < 1.4) & ~O["flag"]; m = O["star_ok"]; k = np.array([np.median(O["D"][:, b == i][m[:, b == i]]) / MED for i in range(10)]); O["k"] = k; O["Dn"] = O["D"] / k[b]
    if where == "pairs": n = len(r) // 2; ok = m[:, :n] & m[:, n:] & O["vok"]; d, fi = O["Dn"], O["firm"] / k[b]; O["bend"] = lambda line, firm=False: (lambda y: y[:, :n] | y[:, n:])((d > line) & ((fi > FIRM) | (not firm)))
    else: ok = m
    O["ok"] = ok; O["w"] = ok / np.maximum(ok.sum(0), 1); return O          # w: summed over sets gives 1 per star (pair)


def ladder(D, ru, O):
    """middle RUWE at each step of D: field (error, number) and skies"""
    L = []
    for a, z in ((13.8, 20), (20, 30), (30, 50), (50, 100), (100, 200)):
        m = (D >= a) & (D < z); s = O["ok"] & (O["Dn"] >= a) & (O["Dn"] < z); w = np.broadcast_to(O["w"], s.shape)[s]; r = O["ruwe"][s]; o = np.argsort(r); md = r[o][np.searchsorted(np.cumsum(w[o]), w.sum() / 2)] if s.any() else np.nan
        L.append((a, z, np.median(ru[m]) if m.any() else np.nan, max(1.25 * ru[m].std() / np.sqrt(max(m.sum(), 1)), .01) if m.sum() > 2 else .1, m.sum(), md))
    return np.array(L)


if __name__ == "__main__":
    Q = Sample(); f = Q.f; D, x, ru, G = Q.T["base|Dn"][f], Q.x[f], Q.C["ruwe"][f], Q.G[f]; q = D > 20; co = cores(Q); p = fit_link(x[q], ru[q], G[q], Q.bF[f][q], co); say("star by star, %d field stars with D above 20: slope %.2f (brighter), %.2f (fainter), spread %.2f in the logarithm" % (q.sum(), *p))
    # At the same D the made-up bends are not as large on the sky as the real ones, so this link alone gives too low a RUWE. One factor on both slopes is fitted so that the skies meet the field's middle RUWE from D = 20 to 200.
    def miss(t): L = ladder(D, ru, sky(Q, "field", "C", (p[0] * t, p[1] * t, p[2]), co))[1:]; ok = np.isfinite(L[:, 2]); return np.nansum(((L[ok, 5] - L[ok, 2]) / L[ok, 3]) ** 2)
    fs = np.geomspace(.7, 5, 21); c = np.array([miss(t) for t in fs]); t = fs[c.argmin()]; say("factor on both slopes from the skies: %.2f (misfit %.1f in four steps; %.1f without it; factors within 1 of the best: %.2f to %.2f)" % (t, c.min(), miss(1.), fs[c < c.min() + 1].min(), fs[c < c.min() + 1].max()))
    P = dict(p=np.array([p[0] * t, p[1] * t, p[2]]), direct=p); np.savez(os.path.join(OUT, "link.npz"), **P); J = json.load(open(os.path.join(OUT, "gates.json")))
    for nm, lab in (("direct", "star-by-star link (shown)"), ("p", "link used")):
        L = ladder(D, ru, sky(Q, "field", "C", P[nm], co)); say(lab); [say("  D %5.1f to %5.1f: middle RUWE field %.3f +- %.3f (%d stars), skies %.3f" % tuple(r)) for r in L]; J["G4"] = bool((np.abs(L[2:4, 5] - L[2:4, 2]) <= .05).all()); say("  G4 (within 0.05 at 30 to 50 and 50 to 100):", "PASS" if J["G4"] else "FAIL: the skies do not fit the stars")
    json.dump(J, open(os.path.join(OUT, "gates.json"), "w"))
