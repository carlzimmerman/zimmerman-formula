"""CAR1 (FROZEN_CRITERIA.md): the reading. python3 -W ignore -B car1.py widths | comp | rows_w | rows_c
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from car1_lib import *; import time; LG = []; OTH = CAND[1:]
def P(s=""): print(s, flush=True); LG.append(s)
def verdict(R):
    """R: gains, difference to gas with error, b_alone, b_left (error), own slope of the other beside gas (z)"""
    o = R["other"]; bl, e = R["left"], R["eleft"]; dz = R["ddiff"][o] / max(R["ediff"][o], 1e-9); zo = R["zown"]; fr = bl / R["alone"] if R["alone"] else 9
    if dz > 2 and abs(zo) > 2.7 and (abs(fr) < 1 / 3 or abs(bl) < e): return "A PASSENGER OF " + o
    if bl < -2 * e and abs(fr) >= 2 / 3 and dz <= 2: return "GAS SHARE ITSELF"
    if bl < -2 * e and abs(zo) > 2.7: return "SHARED with " + o
    return "CANNOT TELL"
class Widths:
    def __init__(s, ft="canonical", noise=None, off=False, blue=False, ownd=False):
        d = _d(); k = d["U"][:, 3] < np.median(d["U"][:, 3]) if blue else np.ones(len(d["v"]), bool); s.U = d["U"][k]; s.v, s.x = d["v"][k], d["x"][k]; s.V, _ = shrink(s.U, noise, off); s.m, z, s.sd = cands(s.V); s.ft = ft; s.X = steps(s.m); s.Z = np.stack([z[c] for c in CAND], 1); s.n = len(s.v); s.xw = d["xw"][k]
        if ownd: q = np.digitize(s.V[:, 7], np.percentile(s.V[:, 7], np.arange(10, 100, 10))); s.X = np.c_[s.X, np.eye(10)[q][:, 1:]]
        s.y = s.v - law(s.V[:, 0], s.V[:, 1], ft)
    def gain(s, js, splits=10):
        rg = np.random.default_rng(1); D = np.zeros((s.n, len(js)))
        for _ in range(splits):
            h = rg.permutation(s.n) < s.n // 2
            for a, b in ((h, ~h), (~h, h)):
                l0 = ll_t(s.X[b], s.y[b], fit_t(s.X[a], s.y[a]))
                for q, j in enumerate(js): X = np.c_[s.X, s.Z[:, j]]; D[b, q] += (ll_t(X[b], s.y[b], fit_t(X[a], s.y[a])) - l0) / splits
        return D
    def co(s, j, w=None, y=None): return fit_t(np.c_[s.X, s.Z[:, j]], s.y if y is None else y, w)[0][-len(j):]
    def err(s, j, n=60):
        rg = np.random.default_rng(2); b = s.co(j); st = np.std([s.co(j, np.bincount(rg.integers(0, s.n, s.n), minlength=s.n).astype(float)) for _ in range(n)], 0); sy = [s.co(j, y=s.v - law(s.V[:, 0], s.V[:, 1], s.ft, x=s.x, **kw)) - b for kw in SYS] + [s.co(j, y=s.y + JW["cov"][1][1] ** .5 * s.xw) - b, s.co(j, y=s.y + JW["elean"] * s.x) - b]; return b, st, np.sqrt(st ** 2 + (np.array(sy) ** 2).sum(0))
_D = {}
def _d():
    if not _D: _D.update(discs())
    return _D
class Speeds:
    def __init__(s, ft="canonical", noise=None, off=False, blue=False, floor=False, inner=30., c=None):
        c = s.c = c or Comp(); s.V, _ = shrink(c.U, noise, off); m, z, s.sd = cands(s.V); i = c.i; k = c.R >= inner
        if blue: k &= (c.U[:, 3] < np.median(c.U[:, 3]))[i]
        s.i = i[k]; s.dv = c.dv[k]; s.s0 = c.s0(s.V[:, 0], s.V[:, 1], ft)[k]; X = np.eye(12)[np.clip(np.digitize(m[s.i], L.MB), 0, 11)]; t = X.sum(0); X = X[:, t > 30]; s.X = np.c_[X, m[s.i] - 10.5]; s.Z = np.stack([z[q][s.i] for q in CAND], 1); s.ce = np.unique(c.cells(m, c.x if floor else None)[k], return_inverse=True)[1]; s.n = len(m); s.p0 = fit_c(s.dv, s.s0, s.X, s.ce, c.W)
    def fit(s, j, w=None, it=60): return fit_c(s.dv, s.s0, np.c_[s.X, s.Z[:, j]], s.ce, s.c.W, w, th=np.r_[s.p0[0], np.zeros(len(j))], f=s.p0[1], it=it)
    def co(s, j, w=None): return s.fit(j, w)[0][-len(j):]
    def gain(s, js, splits=10):
        rg = np.random.default_rng(1); D = np.zeros((s.n, len(js)))
        for _ in range(splits):
            h = (rg.permutation(s.n) < s.n // 2)[s.i]
            for a in (h, ~h):
                w = a + 1e-9; b = ~a; L_ = []
                for j in [[]] + js: t = s.fit(j, w, 30); L_.append(ll_c(s.dv[b], s.s0[b], np.c_[s.X, s.Z[:, j]][b], s.ce[b], s.c.W, t[0], t[1]))
                for q in range(len(js)): D[:, q] += np.bincount(s.i[b], L_[q + 1] - L_[0], s.n) / splits
        return D
    def err(s, j, n=60):
        rg = np.random.default_rng(2); b = s.co(j); cu = np.unique(np.floor(s.c.pos / 40).astype(int), axis=0, return_inverse=True)[1].ravel(); e = [np.std([s.co(j, np.bincount(rg.integers(0, k, k), minlength=k)[g][s.i] + 1e-9) for _ in range(n)], 0) for g, k in ((np.arange(s.n), s.n), (cu, cu.max() + 1))]; return b, e[0], np.maximum(*e)
def read(s, full=True, boot=60, splits=10):
    js = [[k] for k in range(len(CAND))] + [[k for k in range(len(CAND)) if CAND[k] != "area"], [k for k in range(1, len(CAND)) if CAND[k] != "area"]]; D = s.gain(js, splits); g = D.sum(0); d = D - D[:, [0]]; e = d.std(0) * math.sqrt(s.n); j = 1 + int(np.argmax(g[1:len(CAND)])); gs = s.sd["gas"]
    R = dict(gain={c: float(v) for c, v in zip(CAND, g)}, gall=float(g[-2]), gallbutgas=float(g[-1]), ddiff={c: float(v) for c, v in zip(CAND, d.sum(0))}, ediff={c: float(v) for c, v in zip(CAND, e)}, other=CAND[j]); a = s.err([0], boot); b = s.err([0, j], boot); R.update(alone=float(a[0][0] / gs), ealone=float(a[2][0] / gs), left=float(b[0][0] / gs), eleft=float(b[2][0] / gs), cleft=float(b[1][0] / gs), own=float(b[0][1]), eown=float(b[2][1]), zown=float(b[0][1] / b[2][1]))
    if full:
        q = [k for k in range(len(CAND)) if CAND[k] != "area"]; A = s.err(q, boot); R["all"] = {CAND[k]: (float(x), float(c), float(y)) for k, x, c, y in zip(q, *A)}; R["pairs"] = {}; R["one"] = {}
        for k in range(1, len(CAND)): t = s.err([0, k], 30); o = s.err([k], 30); R["pairs"][CAND[k]] = [float(v) for v in (t[0][0] / gs, t[2][0] / gs, t[0][1], t[2][1])]; R["one"][CAND[k]] = [float(o[0][0]), float(o[2][0])]
    R["gs"] = float(gs); R["word"] = verdict(R); return R
def tell(R, lab):
    P("%s: %s | best other %s; slope on gas share alone %+.3f +- %.3f, left with it in the fit %+.3f +- %.3f (chance %.3f), share left %.2f; own slope of %s beside gas %+.4f +- %.4f dex per usual step (%.1f errors)" % (lab, R["word"], R["other"], R["alone"], R["ealone"], R["left"], R["eleft"], R["cleft"], R["left"] / R["alone"], R["other"], R["own"], R["eown"], R["zown"]))
    if "all" in R:
        P("%-8s %9s %18s | %21s | %s" % ("trait", "gain", "less gas's", "alone, per usual step", "slope left on gas, own slope beside gas | with all in"))
        for c in CAND: P("%-8s %9.1f %+8.1f +- %5.1f | %21s | %s | %s" % (c, R["gain"][c], R["ddiff"][c], R["ediff"][c], "%+.4f +- %.4f" % tuple(R["one"][c]) if c in R["one"] else "%+.4f +- %.4f" % (R["alone"] * R["gs"], R["ealone"] * R["gs"]), "%+.3f +- %.3f, %+.4f +- %.4f" % tuple(R["pairs"][c]) if c in R["pairs"] else " " * 32, "%+.4f (chance %.4f, full %.4f)" % tuple(R["all"][c]) if c in R["all"] else ""))
        a = R["all"]["gas"]; P("all together: gain %.1f, all but gas %.1f; slope on gas share with all in %+.3f +- %.3f dex per factor ten" % (R["gall"], R["gallbutgas"], a[0] / R["gs"], a[2] / R["gs"]))
if __name__ == "__main__":
    c = sys.argv[1]; t = time.time(); O = {}
    if c in ("widths", "comp"):
        for ft in ("canonical", "alt"): R = O[ft] = read(Widths(ft) if c == "widths" else Speeds(ft, c=O.get("_c") or O.setdefault("_c", Comp())), full=ft == "canonical", boot=60 if c == "widths" else 40, splits=10 if c == "widths" else 6); tell(R, c + ", " + ft); P(); print("%.0f s" % (time.time() - t))
    else:
        n = lambda **k: dict(noise=k); V = [("star error 0.08", n(ms=.08)), ("star error 0.16", n(ms=.16)), ("colour error 0.05", n(colour=.05)), ("gas error 0.10", n(mg=.10)), ("no noise repair", dict(off=True)), ("blue half", dict(blue=True))] + ([("own level per distance", dict(ownd=True))] if c == "rows_w" else [("floor by gas share", dict(floor=True)), ("beyond 50 kpc", dict(inner=50.))]); cc = None if c == "rows_w" else Comp()
        for lab, kw in V: R = O[lab] = read(Widths(**kw) if c == "rows_w" else Speeds(c=cc, **kw), full=False, boot=20, splits=3); tell(R, lab)
        print("%.0f s" % (time.time() - t))
    O.pop("_c", None); P(END); open(os.path.join(HERE, "car1_%s.out" % c), "w").write("\n".join(LG) + "\n"); json.dump(O, open(os.path.join(HERE, "car1_%s.json" % c), "w"), indent=1)
