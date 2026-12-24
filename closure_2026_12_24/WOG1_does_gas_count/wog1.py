"""WOG1: with what weight w does gas count in V^4 = a0 G (stars + w gas), step by step in ordinary mass?
python3 -W ignore -B wog1.py forecast | run        forecast: made-up speeds only, no measured speed is touched; run needs FROZEN_CRITERIA.md committed
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, subprocess; sys.dont_write_bytecode = True
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k_, "1")
HERE = os.path.dirname(os.path.abspath(__file__)); C24 = os.path.dirname(HERE); REPO = os.path.dirname(C24); sys.path[:0] = [os.path.join(REPO, "closure_2026_12_22", "GSH1_gas_share_of_equal_discs"), os.path.join(C24, "CGS1_companions_by_gas_share")]
import numpy as np, gsh1 as Q, cgs1_lib as L; P, D, L10 = Q.P, Q.D, np.log10; mid = Q.mid
EDGE = np.array([8.0, 9.0, 9.5, 10.0, 10.5, 11.0, 11.5]); ESP = np.array([7.5, 9.25, 10.25, 11.5]); WG = np.array([0., .1, .2, .35, .5, .7, 1., 1.4, 2., 3., 5.]); LG = []; END = "WOG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."
def say(s=""): print(s, flush=True); LG.append(s)
_t0 = Q.X.table; Q.X.table = lambda **k: _t0(**{**k, "mmin": 8.0})
def widths(alf=False): t = Q.sample(mmin=8.0, dmin=15, alfalfa=alf); t["kind"] = "w"; t["sl"] = Q.slopes(t["ms"], t["mg"]); return t
def curves():
    T = D.rungs(); k = T["rung"] == "S"; T = {a: b[k] for a, b in T.items()}; ms, mg = L10(T["Ms"]), L10(T["Mg"]); mb = L10(T["Ms"] + T["Mg"]); d = ms - np.polyval(np.polyfit(mg, ms, 2), mg)
    return dict(kind="s", ms=ms, mg=mg, mb=mb, x=mg - ms - mid(np.clip(mb, 8.5, 11.5)), v=L10(T["V"]), r=T["r"], eg=np.full(len(ms), .05), p1=1., xw=ms * 0, sl=(-d / np.var(d), ms * 0), S=T["st"] / T["Ms"] / P.G * T["r"], U=T["gs"] / T["Mg"] / P.G * T["r"])
def geo(t, slean=0., glean=0.): return (1.12 * 10 ** (slean * t["x"]), 1.28 * 10 ** (glean * t["x"])) if t["kind"] == "w" else (t["S"] * 10 ** (slean * t["x"]), t["U"] * 10 ** (glean * t["x"]))
def law(b, r, a0): return .5 * L10(np.maximum(.5 * (b + np.sqrt(b * b + 4 * a0 * r * b)), 1))
def fore(t, a0, w=1., e=.12, s=0., sm=0., g=0., D_=0., ring=0., rlean=0., glean=0., slean=0.):
    a, b = t["sl"]; mg = 10 ** (t["mg"] + t["eg"] ** 2 * b + g + 2 * D_); r = t["r"] * 10 ** (D_ + ring + rlean * t["x"]); S, U = geo(t, slean, glean); o = 0.
    for x, q in zip(*Q.GH): o = o + q / Q.GH[1].sum() * law(P.G * (S * 10 ** (t["ms"] + e * e * a + e * x + s + sm * (t["ms"] - 10.5) + 2 * D_) + w * U * mg) / r, r, a0)
    return o
def beta(t, y, k, w=None):
    if t["kind"] == "w" and k.sum() < 40: return np.nan   # an empty step (only in the row beyond 60 Mpc)
    st, nd = (.25, 20) if t["kind"] == "w" else (.5, 4); return Q.beta(y[k], t["x"][k], t["mb"][k] - (0 if t["kind"] == "w" else .25), None if w is None else w[k], st, nd)
def steps(t): E = EDGE if t["kind"] == "w" else ESP; return [(t["mb"] >= a) & (t["mb"] < b) for a, b in zip(E[:-1], E[1:])]
_c = {}
def curve(t, a0, K, y):
    """beta of the misses for each weight on the grid, minus beta at w = 1: how a weight moves the slope in this step"""
    key = (id(t), a0)
    if key not in _c: _c[key] = [fore(t, a0, w) for w in WG]
    return np.array([[beta(t, y - f, k) for f in _c[key]] for k in K])
def weight(c):
    """root of beta(w) = 0; below w = 0 a straight line on; also d beta / d w there"""
    o = []
    for q in c:
        g = np.gradient(q, WG); s = np.flatnonzero(np.diff(np.sign(q)))
        if len(s): i = s[0]; w = WG[i] - q[i] * (WG[i + 1] - WG[i]) / (q[i + 1] - q[i]); o.append((w, (q[i + 1] - q[i]) / (WG[i + 1] - WG[i])))
        elif q[0] > 0 or True: d = (q[1] - q[0]) / WG[1]; w = -q[0] / d; o.append((float(np.clip(w, -2, 0)) if w < 0 else 5., d if w < 0 else (q[-1] - q[-2]) / 2))
    return np.array(o)
def speeds(t, model, ft, rg, k=0., w=1., noise=.07):
    """made-up speeds: true masses drawn round the listed ones with the real errors (stars 0.12, hydrogen flux, distance from 200 km/s of own motion), then the rival's speed at the same ring"""
    n = len(t["ms"]); a, b = t["sl"]; e = .12; dD = rg.normal(size=n) * (np.minimum(200 / 70 / t["D"], .15) / 2.3026 if "D" in t else .05); ms = t["ms"] + e * e * a + e * rg.normal(size=n) + 2 * dD - k * t["x"]; mg = t["mg"] + t["eg"] ** 2 * b + t["eg"] * rg.normal(size=n) + 2 * dD; r = t["r"] * 10 ** dD; S, U = geo(t); a0 = P.A0[ft]; st, gs = P.G * S * 10 ** ms / r, P.G * U * 10 ** mg / r
    if model == "law": v = law(st + w * gs, r, a0)
    elif model.startswith("calm"):
        kw = dict(eta=0. if model.endswith("0") else 2.); v = law(st + gs, r, a0); o = 0
        z = [np.array([np.interp(np.log(q), np.log(L.RR), y) for q, y in zip(r, L.v2(m, ms, mg, ft=ft, **(kw if m == "calm" else {})))]) for m in ("calm", "law")]; v = v + .5 * L10(z[0] / z[1])
    else: v = D.fore(dict(r=r, Ms=10 ** ms, Mg=10 ** mg, st=st, gs=gs), model, None)
    return v + rg.normal(size=n) * noise
RIV = [("e law, gas counts fully", "law", {}), ("c halos by star mass, lensing", "lensing", {}), ("c halos by star mass, Moster", "moster", {}), ("c halos by star mass, Behroozi", "behroozi", {}), ("c halos by ordinary mass", "count", {}), ("d calm charge, supply with stars", "calm", {})] + [("a stars wrong, k = %.1f" % k, "law", dict(k=k)) for k in (.25, .5, .75, 1.)] + [("b one weight, w = %.2f" % w, "law", dict(w=w)) for w in (0., .2, .4, .7)]
def table(t, ft, seeds=4, riv=RIV):
    K = steps(t); a0 = P.A0[ft]; f = fore(t, a0); O = {}
    for name, m, kw in riv:
        b, W, lv = [], [], []
        for s in range(seeds): v = speeds(t, m, ft, np.random.default_rng(100 + s), **kw); b.append([beta(t, v - f, k) for k in K]); lv.append([np.median((v - f)[k]) for k in K]); W.append(curve(t, a0, K, v) if s < 2 else W[-1])
        w = weight(np.mean(W, 0)); O[name] = dict(beta=np.mean(b, 0).tolist(), sd=(np.std(b, 0)).tolist(), w=w[:, 0].tolist(), level=np.mean(lv, 0).tolist())
    return O
def errs(t, ft, v, n=150, seed=5):
    """chance error and the shared errors (GSH1's own list) of beta in every step"""
    K = steps(t); a0 = P.A0[ft]; f = fore(t, a0); y = v - f; rg = np.random.default_rng(seed); N = len(y); B = np.array([[beta(t, y, k, np.bincount(rg.integers(0, N, N), minlength=N).astype(float)) for k in K] for _ in range(n)]); ch = B.std(0); b = np.array([beta(t, y, k) for k in K]); V = []
    for q, d in Q.SYS.items(): V.append(np.array([beta(t, v - fore(t, a0, **{q: d}), k) for k in K]) - b)
    V.append(.5 * np.array([beta(t, v - fore(t, a0, e=.16), k) - beta(t, v - fore(t, a0, e=.08), k) for k in K]))
    if t["kind"] == "w": V.append(np.array([beta(t, y + Q.J["cov"][1][1] ** .5 * t["xw"], k) for k in K]) - b); V.append(np.full(len(K), Q.J["elean"]))
    V = np.array(V); return b, ch, V, np.diag(ch ** 2) + V.T @ V
def show(t, O):
    for n, o in O.items(): say("   %-34s beta " % n + " ".join("%+.3f" % q for q in o["beta"]) + " | w " + " ".join("%+5.2f" % q for q in o["w"]) + " | level " + " ".join("%+.3f" % q for q in o["level"]))
def ok(): q = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip(); return bool(q("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md")) and not q("status", "--porcelain", "--", "FROZEN_CRITERIA.md")
if __name__ == "__main__" and sys.argv[1] == "forecast":
    R = {}
    for lab, t in (("FASHI", widths()), ("ALFALFA", widths(True)), ("SPARC", curves())):
        t = {**t, "v": None}; K = steps(t); say("%s: %d discs, steps of ordinary mass %s: numbers %s, gas over all %s" % (lab, len(t["ms"]), (EDGE if t["kind"] == "w" else ESP).tolist(), [int(k.sum()) for k in K], [round(float(np.median(10 ** (t["mg"] - t["mb"])[k])), 2) for k in K]))
        if lab == "FASHI": say("  own law against GSH1's: largest gap %.5f" % np.abs(fore(t, P.A0["canonical"]) - Q.fore(t, "law", P.A0["canonical"])).max())
        for ft in P.A0:
            if ft == "alt" and lab != "FASHI": continue
            v = speeds(t, "law", ft, np.random.default_rng(9)); b, ch, V, Cv = errs(t, ft, v, 40); say("  [%s] error of beta in each step: chance " % ft + " ".join("%.3f" % q for q in ch) + " | all " + " ".join("%.3f" % q for q in np.sqrt(np.diag(Cv)))); O = table(t, ft); show(t, O); R[lab + "|" + ft] = O
    json.dump(R, open(os.path.join(HERE, "wog1_forecast.json"), "w"), indent=1); say(END); open(os.path.join(HERE, "wog1_forecast.out"), "w").write("\n".join(LG) + "\n")
