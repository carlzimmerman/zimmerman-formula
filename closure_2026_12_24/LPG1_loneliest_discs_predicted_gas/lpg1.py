"""LPG1 (FROZEN_CRITERIA.md): python3 -W ignore -B lpg1.py forecast | checks | word | rows
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from lpg1_lib import *; import cgs1 as K1; from cgs1 import Sky, fitx, FC, STAR, PL, say; from cgs1_models import logsig, dens; LG = []; J = json.load(open(os.path.join(ME, "lpg1_gas.json")))
def P(s=""): print(s, flush=True); LG.append(s)
def save(n): P(END); open(os.path.join(ME, n + ".out"), "w").write("\n".join(LG) + "\n")
GN, GW = np.polynomial.hermite_e.hermegauss(3); GW = GW / GW.sum()
def ols(y, X, w=None): w = np.ones(len(y)) if w is None else w; X = X[:, X.any(0)]; return float(np.linalg.lstsq((X.T * w) @ X, (X.T * w) @ y, rcond=None)[0][-1])
def onedim(H):
    """d ln(number) / d star mass alone: predicted gas follows the listed star mass, so the two-way density of CGS1 would be a narrow ridge and mislead"""
    from scipy.ndimage import gaussian_filter1d; h = .05; e = np.arange(8, 12.5, h); c = e[1:] - h / 2; o = np.zeros(len(H["ms"]))
    for q in (0, 1): g = np.gradient(np.log(gaussian_filter1d(np.histogram(H["ms"][H["lone"] & (H["kind"] == q)], e)[0].astype(float), 3) + 1e-1), h); k = H["kind"] == q; o[k] = np.clip(np.interp(H["ms"][k], c, g), -6, 6)
    return [o, np.zeros(len(o))]
class Read:
    """one reading: the hosts H, lone out to iso; colour: levels for steps of 0.05 mag of colour too, atlas hosts only; keep: function of (H, lone1000) choosing hosts"""
    def __init__(s, H=None, iso=1000., colour=False, near=False, keep=None, **o):
        H = both() if H is None else H; L.hosts = lambda: H; o = {**dict(cz=CZ, beam=0.), **o}; s.k = Sky(iso=300. if near else iso, **o); k = s.k; k.H["dens"] = onedim(k.H); i = k.Q["i"]; u = np.ones(len(i), bool)
        if near: u &= ~sample(iso=1000., **o)[0]["lone"][i]
        if colour: u &= k.H["kind"][i] == 0
        if keep is not None: u &= keep(k.H)[i]
        s.u = np.flatnonzero(u); s.i = i[u]; s.x = k.x[u]; s.mb = k.mb[u]; s.dv, s.s0, s.ce, s.W = k.dv[u], k.s0[u], k.ce[u], k.W; X = [np.eye(12)[np.digitize(s.mb, MB)], (s.mb - 10.5)[:, None]]
        if colour: c = np.clip(np.round(k.H["dgr"][s.i] / .05), -5, 5).astype(int) + 5; X = X + [np.eye(11)[c][:, 1:], (k.H["dgr"][s.i])[:, None]]
        X = np.concatenate(X + [s.x[:, None]], 1); s.X = X[:, X.any(0)]; s.h, s.inv = np.unique(s.i, return_inverse=True); s.base = ols(np.log10(s.s0), s.X)
    def b(s, dv=None, w=None): return fitx(s.dv if dv is None else dv, s.s0, s.X, s.ce, s.W, w)[-1] + s.base
    def err(s, n=100, seed=1):
        rg = np.random.default_rng(seed); H = s.k.H; p = xyz(H["ra"], H["dec"])[s.h] * (H["cz"][s.h] / 70)[:, None]; cu = np.unique(np.floor(p / 40).astype(int), axis=0, return_inverse=True)[1].ravel(); o = []
        for g, m in ((np.arange(len(s.h)), len(s.h)), (cu, cu.max() + 1)): o.append(np.std([s.b(w=np.bincount(rg.integers(0, m, m), minlength=m)[g][s.inv] + 1e-9) for _ in range(n)]))
        return max(o)
    def model(me, m, kw, K=None, **q):
        """the model's mean log speed spread at each companion, over star-mass error and over the spread of true gas round the prediction"""
        K = me.k.K if K is None else K; i0 = np.unique(me.k.Q["i"]); sp = np.where(me.k.H["kind"][i0] == 0, J["s"], J["ds"]); g = q.pop("g", 0.); return sum(w * logsig(me.k.H, me.k.Q, m, K, g=g + n * sp, **{**kw, **q}) for n, w in zip(GN, GW))[me.u]
    def fore(s, names=("law", "lensing", "moster", "behroozi", "calm0"), full=True):
        o = {}
        for ft in FT:
            o[ft] = {}
            for n, m, kw in FC:
                if names and n not in names: continue
                if ft == "alt" and m not in ("law", "calm"): o[ft][n] = o["canonical"][n]; continue
                kw = {**kw, "ft": ft}; f = lambda K=None, **q: ols(s.model(m, kw, K, **q), s.X); t = f(); e = math.sqrt(sum((f(**q) - t) ** 2 for q in (dict(e=.16), dict(s=.1), dict(sm=.03), dict(g=.06), dict(glean=.12))) + (f(kernel(2.6)) - t) ** 2 + (PL["shift"] / 2) ** 2 + PL["left"] ** 2) if full and n in ('law', 'lensing') and ft == 'canonical' else o['canonical']['law' if n == 'law' else 'lensing'][2]; o[ft][n] = (t, PL["share"] * t + PL["shift"], e)
        return o
    def plant(s, m, kw, n=16, seed=4, extra=0.):
        """made-up speeds: true gas scattered round the prediction, star-mass error, 0.10 dex of host-to-host scatter, 10 per cent strangers"""
        rg = np.random.default_rng(seed); H, Q = s.k.H, s.k.Q; i0, inv = np.unique(Q["i"], return_inverse=True); sp = np.where(H["kind"][i0] == 0, J["s"], J["ds"]); a = H["dens"][0][i0]; o = []
        for _ in range(n):
            ms = H["ms"][i0] + .0144 * a + .12 * rg.normal(size=len(i0)); mg = H["mg"][i0] + sp * rg.normal(size=len(i0)); S = sigma(v2(m, ms, mg, **kw), inv, Q["R"], s.k.K)[s.u] * 10 ** (.10 * rg.normal(size=len(i0)))[inv][s.u] * 10 ** (extra * s.x); N = len(S); v = rg.normal(size=N) * np.sqrt(S * S + EV ** 2); bg = (rg.random(N) < .10) | (abs(v) > s.W); o.append(s.b(dv=np.where(bg, rg.uniform(-s.W, s.W, N), v)))
        return np.mean(o), np.std(o)
def word(b, e, F, bn, en):
    z = {n: (b - v[1]) / math.hypot(e, v[2]) for n, v in F.items()}; h = [abs(z[n]) <= 2 for n in STAR]; lw = F["law"]; zn = (bn - lw[1]) / math.hypot(en, lw[2]); w = "THE TREND IS THERE FOR THE LONELIEST DISCS" if z["law"] < -2 and any(h) else "IT NEEDS NEIGHBOURS" if abs(z["law"]) <= 2 and not any(h) and zn < -2 else "CANNOT TELL"; return w, z, zn
if __name__ == "__main__":
    M = sys.argv[1]; READS = [("main: nothing big within 1,000 kpc", {}), ("same, inside colour steps, atlas hosts", dict(colour=True))]
    if M == "forecast":
        for n, o in READS + [("near: nearest big one at 300 to 1,000 kpc", dict(near=True))]:
            r = Read(**o); F = r.fore(**(dict(names=("law", "lensing", "moster", "behroozi")) if o else {})); P("%s: hosts %d, companions %d, spread of predicted x %.3f" % (n, len(r.h), len(r.i), r.x.std()))
            for ft in FT: P("   %s: " % ft + "; ".join("%s true %+.3f read %+.3f +- %.3f" % (k, *v) for k, v in F[ft].items() if ft == "canonical" or k[:3] in ("law", "cal")))
        save("lpg1_forecast")
    if M == "checks":
        ok = []
        for n, o in READS:
            r = Read(**o); P(n)
            for name, m, kw in (("law", "law", dict(ft="canonical")), ("lensing", "lensing", {})): y = ols(r.model(m, kw), r.X); a, c = r.plant(m, kw); ok.append(abs(a - y) < .012 + 2 * c / 4); P("   planted %s: true %+.3f, read %+.3f, one sky's scatter %.3f: %s" % (name, y, a, c, ok[-1]))
            y = ols(r.model("law", dict(ft="canonical")), r.X); a2, c = r.plant("law", dict(ft="canonical"), extra=-.06); P("   law with speeds times 10^(-0.06 x): read %+.3f, scatter %.3f (expected %+.3f)" % (a2, c, y - .06)); ok.append(abs(a2 - y + .06) < .012 + 2 * c / 4)
        P("ALL PASSED" if all(ok) else "FAILED"); save("lpg1_checks")
ER = dict(law=.014, lensing=.012, moster=.012, behroozi=.012, calm0=.012)
def quick(r, names=("law", "lensing", "moster", "behroozi")):
    o = {}
    for n, m, kw in FC:
        if n in names: t = ols(r.model(m, {**kw, "ft": "canonical"}), r.X); o[n] = (t, PL["share"] * t + PL["shift"], ER[n])
    return o
ROWS = [("lone out to 500 kpc", dict(iso=500.), {}), ("lone out to 1,500 kpc", dict(iso=1500.), {}), ("inside colour steps, atlas hosts", dict(colour=True), {}), ("atlas hosts only (colour, size, stars per area)", dict(keep=lambda H: H["kind"] == 0), {}), ("DESI-only hosts (colour alone)", dict(keep=lambda H: H["kind"] == 1), {}), ("stars of blue discs lighter, red heavier: 0.10 dex per 0.15 mag", {}, dict(tilt=.10)), ("no correction for not being seen in hydrogen", {}, dict(corr=False)), ("outside the hydrogen surveys' sky", dict(keep=lambda H: H["src"] == 0), {}), ("companions within 700 km/s", dict(W=700.), {}), ("hosts below 21,000 km/s", dict(cz=(2100., 21000.)), {}), ("neighbours count as big from 0.8 dex below", dict(small=.8), {})]
if __name__ == "__main__" and sys.argv[1] == "word":
    n = Read(near=True); bn, en = n.b(), n.err(); r = Read(); b, e = r.b(), r.err(); F = quick(r, tuple(ER)); w, z, zn = word(b, e, F, bn, en); P("main: hosts %d, companions %d: slope %+.4f +- %.4f" % (len(r.h), len(r.i), b, e)); P("near (nearest big one at 300 to 1,000 kpc): hosts %d, companions %d: slope %+.4f +- %.4f, %+.1f errors from the law" % (len(n.h), len(n.i), bn, en, zn)); P("WORD, both footings: " + w); P("; ".join("%s reads %+.3f +- %.3f, miss %+.1f %s" % (k, *F[k][1:], z[k], say(z[k])) for k in F)); json.dump(dict(b=b, e=e, bn=bn, en=en, word=w), open(os.path.join(ME, "lpg1_word.json"), "w")); save("lpg1_word")
if __name__ == "__main__" and sys.argv[1] == "rows":
    W = json.load(open(os.path.join(ME, "lpg1_word.json")))
    for name, o, hk in ROWS:
        r = Read(H=both(**hk) if hk else None, **o); b, e = r.b(), r.err(50); F = quick(r); w, z, _ = word(b, e, F, W["bn"], W["en"]); P("%-62s hosts %5d companions %5d  b %+.3f +- %.3f | law %+.3f (%+.1f) lensing %+.3f (%+.1f) | %s%s" % (name, len(r.h), len(r.i), b, e, F["law"][1], z["law"], F["lensing"][1], z["lensing"], w, "" if w == W["word"] else "  <- changes")); open(os.path.join(ME, "lpg1_rows.out"), "w").write("\n".join(LG + [END]) + "\n")
