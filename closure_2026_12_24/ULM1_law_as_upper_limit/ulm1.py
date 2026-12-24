"""ULM1: is the galaxy law an upper limit? Two models of the discs' misses, six free numbers each (the sixth scales the listed errors):
  EVEN  : level + slope with mass + slope with gas share, even scatter that may grow with gas share
  LIMIT : a top edge (level + slope with mass) and a one-sided loss below it, exponential, whose mean grows with gas share, plus even scatter
python3 -W ignore -B ulm1.py store | plan seed M | rules | run      plan: made-up discs only (of the real misses it uses ONE number per sample, the total scatter); run needs FROZEN_CRITERIA.md committed
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, subprocess; sys.dont_write_bytecode = True
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_22", "GSH1_gas_share_of_equal_discs")); import numpy as np, gsh1 as A, gsh1_edge as E
from scipy.optimize import minimize
from scipy.special import log_ndtr
P_, L10, A0 = A.P, np.log10, A.P.A0; OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
SM, SG = dict(S=.10, F=.15), dict(S=.05, F=.05)      # star and gas mass errors, dex, as in GSH1's edge lane
def load():
    """discs above 10^9 with rings inside, SPARC (S) and fresh Apertif + WALLABY (F)"""
    M = P_.meta(); S = [dict(g, inc=M[g["n"]]["inc"], ei=max(M[g["n"]]["einc"], 2.), eD=max(M[g["n"]]["eD"] / M[g["n"]]["D"], .03)) for g in E.prep(E.sparc())]
    L = E.atlas(); F = [dict(g, inc=60., ei=3. if g["src"] == "Apertif" else 0.01, eD=.16) for g in E.prep(E.apertif(L) + E.wallaby(L))]; return dict(S=S, F=F)
def table(G, kind, a0, seen=True):
    """per disc: gas share, masses, the law's answers to each error at the edge and inside, speed errors; and, if seen, the misses"""
    law = lambda g, s=0., h=0., d=0.: L10(P_.law(np.maximum(g["st"] * 10 ** (s + d) + g["gs"] * 10 ** (h + d), 1.), g["r"] * 10 ** d, a0)); T = dict(x=[], ms=[], mg=[], inc=[], ei=[], eD=[], ye=[], yi=[], ve=[], vi=[], **{q + w: [] for q in "shd" for w in "ei"})
    for g in G:
        i = g["i"]; b = law(g); two = lambda v: (v[-1], np.median(v[i])); y = L10(g["V"]) - b if seen else b * 0; e = np.minimum(g["eV"], .15 * g["V"]) / g["V"] / math.log(10)
        for q, u in (("s", law(g, s=.05)), ("h", law(g, h=.05)), ("d", law(g, d=.05))): a, c = two((u - b) / .05); T[q + "e"].append(a); T[q + "i"].append(c)
        a, c = two(y); T["ye"].append(a); T["yi"].append(c); T["ve"].append(e[-1]); T["vi"].append(np.median(e[i]) * 1.25 / math.sqrt(i.sum())); T["x"].append(g["x"]); T["ms"].append(L10(g["Ms"])); T["mg"].append(L10(g["Mg"])); T["inc"].append(g["inc"]); T["ei"].append(g["ei"]); T["eD"].append(g["eD"])
    T = {k: np.array(v, float) for k, v in T.items()}; T["mb"] = L10(10 ** T["ms"] + 10 ** T["mg"]); T["kind"] = kind; return T
def noise(T, view):
    """known error of one miss in dex, to first order; view: edge, inside, diff"""
    t = np.radians(T["ei"]) / np.tan(np.radians(T["inc"])) / math.log(10); d = T["eD"] / math.log(10); k = T["kind"]; f = {"edge": lambda q: T[q + "e"], "inside": lambda q: T[q + "i"], "diff": lambda q: T[q + "e"] - T[q + "i"]}[view]
    v = {"edge": T["ve"] ** 2 + t ** 2, "inside": T["vi"] ** 2 + t ** 2, "diff": T["ve"] ** 2 + T["vi"] ** 2}[view]; return np.sqrt(v + (f("s") * SM[k]) ** 2 + (f("h") * SG[k]) ** 2 + (f("d") * d) ** 2)
seenof = lambda T, view: {"edge": T["ye"], "inside": T["yi"], "diff": T["ye"] - T["yi"]}[view]
def fake(T, truth, view, s, rng, q_=1., m0=.028, k=2., c=-.055):
    """made-up misses with every error put in exactly (tilt and distance not to first order), true scatter s; star and gas errors also move the gas share"""
    n = len(T["x"]); K = T["kind"]; N = lambda size: q_ * rng.normal(size=size); es, eg = N(size=n) * SM[K], N(size=n) * SG[K]; dd = L10(np.clip(1 + T["eD"] * N(size=n), .5, 2)); im = np.clip(T["inc"] + T["ei"] * N(size=n), 30, 88); tilt = L10(np.sin(np.radians(T["inc"])) / np.sin(np.radians(im)))
    f = {"edge": lambda q: T[q + "e"], "inside": lambda q: T[q + "i"], "diff": lambda q: T[q + "e"] - T[q + "i"]}[view]; v = {"edge": T["ve"], "inside": T["vi"], "diff": np.hypot(T["ve"], T["vi"])}[view]
    loss = rng.exponential(size=n) * m0 * np.exp(k * T["x"]) if truth == "LIMIT" else rng.gamma(4., .25, n) * m0 * np.exp(k * T["x"]) if truth == "TIGHT" else -c * T["x"] if truth in ("EVEN", "TAILS") else 0 * es
    own = s * (rng.standard_t(4, n) / 2 ** .5 if truth == "TAILS" else rng.normal(size=n)); y = -loss + own + v * N(size=n) + (0 if view == "diff" else tilt) - f("s") * es - f("h") * eg - f("d") * dd; ms, mg = T["ms"] + es, T["mg"] + eg; mb = L10(10 ** ms + 10 ** mg); return y, mg - ms - A.mid(np.clip(mb, 8.5, 11.5)), mb
W, WS = .03, .2      # share and width of stray discs, the same in both models
def lnl(p, y, x, m, e, mod):
    """minus ln likelihood and its slope in the six numbers"""
    u = m - 10.3; q = p[5]; e2 = (q * e) ** 2; mu = p[0] + p[1] * u; v2 = WS ** 2 + e2; c2 = .5 * np.log(2 * np.pi)
    if mod == "EVEN":
        r = y - mu - p[2] * x; h = np.exp(2 * (p[3] + p[4] * x)); v = e2 + h; l1 = -.5 * r * r / v - .5 * np.log(v) - c2; d1m, d1v = r / v, .5 * (r * r / v - 1) / v
    else:
        a = p[2] + p[3] * x; t = np.exp(np.clip(a, -9, 0)); h = math.exp(2 * p[4]); v = e2 + h; sd = np.sqrt(v); z = mu - y; w = z / sd - sd / t; lc = log_ndtr(w); l1 = -np.log(t) + v / (2 * t * t) - z / t + lc; k = np.exp(-.5 * w * w - c2 - lc); d1m = -1 / t + k / sd; d1t = -1 / t - v / t ** 3 + z / t ** 2 + k * sd / t ** 2; d1v = .5 / t ** 2 - k * .5 * (z / sd ** 3 + 1 / (sd * t)); r = y - mu + t
    l2 = -.5 * r * r / v2 - .5 * np.log(v2) - c2; l1 = l1 + np.log(1 - W); l2 = l2 + np.log(W); L = np.logaddexp(l1, l2); w1, w2 = np.exp(l1 - L), np.exp(l2 - L); d2m, d2v = r / v2, .5 * (r * r / v2 - 1) / v2; dm = w1 * d1m + w2 * d2m; dq = 2 * q * e * e * (w1 * d1v + w2 * d2v)
    if mod == "EVEN": g = [dm, dm * u, dm * x, w1 * d1v * 2 * h, w1 * d1v * 2 * h * x, dq]
    else: dt = (w1 * d1t - w2 * d2m) * t * ((a > -9) & (a < 0)); g = [dm, dm * u, dt, dt * x, w1 * d1v * 2 * h, dq]
    return -L.sum(), -np.array([k_.sum() for k_ in g])
def fit(y, x, m, e, mod):
    lo = [(-.4, .4), (-.3, .3), (-.5, .5), (-7, -1.5), (-4, 4), (.4, 1.3)] if mod == "EVEN" else [(-.4, .4), (-.3, .3), (-7, -1), (-5, 5), (-7, -1.5), (.4, 1.3)]; best = None
    for s in ([(0, 0, -.05, -3.5, 0), (0, 0, -.05, -3., 1.)] if mod == "EVEN" else [(.03, 0, -3.5, 1.5, -3.5), (.0, 0, -5., .5, -3.), (.06, 0, -2.8, 1., -4.)]):
        s = np.array(s + (.9,), float); s[0] += np.median(y); r = minimize(lnl, s, args=(y, x, m, e, mod), jac=True, method="L-BFGS-B", bounds=lo)
        if best is None or r.fun < best.fun: best = r
    return best.x, -best.fun
def read(y, x, m, e):
    """gain of LIMIT over EVEN in ln likelihood, growth of even scatter with gas share, plain skewness of the misses over their errors"""
    pe, le = fit(y, x, m, e, "EVEN"); pl, ll = fit(y, x, m, e, "LIMIT"); r = (y - pe[0] - pe[1] * (m - 10.3) - pe[2] * x) / np.sqrt((pe[5] * e) ** 2 + np.exp(2 * pe[3])); r = np.clip(r - np.median(r), -3.5, 3.5); return dict(gain=ll - le, grow=pe[4], skew=float(np.mean((r - r.mean()) ** 3) / r.std() ** 3), even=pe.tolist(), limit=pl.tolist())
def spread(T, view):
    """the ONE number the plan takes from the real misses: robust scatter about GSH1's slope"""
    y, x, m = seenof(T, view), T["x"], T["mb"]; j = np.c_[np.ones(len(y)), x, m - 10.3]; w = np.ones(len(y))
    for _ in range(30): p = np.linalg.lstsq(j * w[:, None], y * w, rcond=None)[0]; r = y - j @ p; s = 1.4826 * np.median(abs(r)); w = np.sqrt(np.minimum(1, 1.5 * s / np.maximum(abs(r), 1e-9)))
    return s
def hidden(T, view, truth, m0=.028, k=2.):
    """what makes a made-up sample as wide as the real one: listed errors shrunk by q if they are too wide already, else even scatter s added"""
    tot, known = spread(T, view), np.sqrt(np.mean(np.minimum(noise(T, view), .15) ** 2)); known = np.median(noise(T, view)); m2 = np.mean((m0 * np.exp(k * T["x"])) ** 2); left = tot ** 2 - dict(LIMIT=m2, TIGHT=m2 / 4).get(truth, 0.); left = max(left, .02 ** 2)
    return (tot, known, 1., math.sqrt(left - known ** 2)) if left > known ** 2 else (tot, known, math.sqrt(left) / known, .005)
STORE = os.path.join(A.B.REPO, "_external_data", "ulm1_tables.npz")
def store():
    G = load(); D = {}
    for K in "SF":
        for ft in A0: D.update({f"{K}|{ft}|{q}": v for q, v in table(G[K], K, A0[ft]).items() if q != "kind"})
        cut = [dict(g, **{q: g[q][:-1] for q in ("r", "V", "eV", "st", "gs")}) for g in G[K] if len(g["r"]) > 3]; cut = [dict(h, inc=g["inc"], ei=g["ei"], eD=g["eD"]) for g in cut for h in E.prep([g])]; D.update({f"{K}|lastbutone|{q}": v for q, v in table(cut, K, A0["canonical"]).items() if q != "kind"})
        D[f"{K}|src"] = np.array([g["src"] for g in G[K]])
    np.savez(STORE, **D); print("stored", {K: len(G[K]) for K in "SF"})
def get(K, ft="canonical", cut=None):
    Z = np.load(STORE); T = {q.split("|")[2]: Z[q] for q in Z.files if q.startswith(f"{K}|{ft}|")}; T = {q: v[cut(T)] for q, v in T.items()} if cut else T; T["kind"] = K; return T
VIEWS = ("edge", "diff", "inside")
JOBS = [(K, v, t) for K in "SF" for v in ("diff", "edge") for t in ("EVEN", "LIMIT", "TIGHT", "TAILS")] + [(K, "inside", t) for K in "SF" for t in ("EVEN", "NONE")]
def plan(seed, M):
    R = {}; rng = np.random.default_rng(seed)
    for K, view, truth in JOBS: T = get(K); e = noise(T, view); tot, known, q, s = hidden(T, view, truth); o = [read(*fake(T, truth, view, s, rng, q), e) for _ in range(M)]; R[f"{K}|{view}|{truth}"] = dict(n=len(e), tot=tot, known=known, q=q, s=s, **{z: [u[z] for u in o] for z in ("gain", "grow", "skew")})
    json.dump(R, open(os.path.join(HERE, f"ulm1_plan_{seed}.json"), "w"), default=float)
def pooled():
    import glob; R = {}
    for f in sorted(glob.glob(os.path.join(HERE, "ulm1_plan_*.json"))):
        for k, v in json.load(open(f)).items():
            if k in R: [R[k][z].extend(v[z]) for z in ("gain", "grow", "skew")]
            else: R[k] = v
    return R
def rules():
    """the lines, from made-up discs only"""
    R = pooled(); q = lambda v: "/".join(f"{a:+.2f}" for a in np.percentile(v, (2.5, 16, 50, 84, 97.5)))
    for k, v in R.items(): P(f"{k:16s} n {v['n']}, {len(v['gain'])} skies: scatter seen {v['tot']:.3f}, listed {v['known']:.3f}, times {v['q']:.2f}, even part {v['s']:.3f} | gain {q(v['gain'])} | growth {q(v['grow'])} | skew {q(v['skew'])}")
    for view in ("diff", "edge"):
        g = {t: np.add(R[f"S|{view}|{t}"]["gain"], R[f"F|{view}|{t}"]["gain"]) for t in ("EVEN", "LIMIT", "TIGHT", "TAILS")}; hi, lo = np.percentile(g["EVEN"], 97.5), np.percentile(g["LIMIT"], 2.5); P(f"both samples, {view}: " + "; ".join(f"{t} {q(v)}" for t, v in g.items())); P(f"   top line of EVEN {hi:+.2f}, bottom line of LIMIT {lo:+.2f}; above the first: LIMIT {np.mean(g['LIMIT'] > hi):.0%}, TIGHT {np.mean(g['TIGHT'] > hi):.0%}, TAILS {np.mean(g['TAILS'] > hi):.0%}; below the second: EVEN {np.mean(g['EVEN'] < lo):.0%}, TIGHT {np.mean(g['TIGHT'] < lo):.0%}, TAILS {np.mean(g['TAILS'] < lo):.0%}")
        w = {t: np.mean([R[f"{K}|{view}|{t}"]["grow"] for K in "SF"], 0) for t in ("EVEN", "LIMIT", "TIGHT", "TAILS")}; P(f"   growth of scatter, mean of both: " + "; ".join(f"{t} {q(v)}" for t, v in w.items()))
    open(os.path.join(HERE, "ulm1_rules.out"), "w").write("\n".join(OUT) + "\n")
if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "store": store()
    if a[0] == "plan": plan(int(a[1]), int(a[2]))
    if a[0] == "rules": rules()
ROWS = dict(lastbutone=("last ring but one as the edge", {}), nostray=("no stray discs allowed", dict(W=1e-9)), stray6=("twice the stray discs", dict(W=.06)), heavy=("above 10^9.5 only", dict(cut=lambda T: T["mb"] > 9.5)), tilt=("SPARC tilt 45 to 80", dict(cut=lambda T: (T["inc"] >= 45) & (T["inc"] <= 80))), near=("SPARC distance error under 15 per cent", dict(cut=lambda T: (T["eD"] < .15) | (T["eD"] == .16))))
def word(D, Ed, L): return "CANNOT TELL" if L["even_top"] < D < L["limit_low"] else ("LIMIT FITS" if Ed > L["edge_even_top"] else "CANNOT TELL") if D >= L["limit_low"] else ("CANNOT TELL" if Ed >= L["edge_limit_low"] else "EVEN, WIDE LOSSES FAIL" + (", TIGHT ONES TOO" if D < L["tight_low"] else ""))
def lines(KS):
    R = pooled(); g = lambda v, t: np.sum([R[f"{K}|{v}|{t}"]["gain"] for K in KS], 0); return dict(even_top=np.percentile(g("diff", "EVEN"), 97.5), limit_low=np.percentile(g("diff", "LIMIT"), 2.5), tight_low=np.percentile(g("diff", "TIGHT"), 2.5), edge_even_top=np.percentile(g("edge", "EVEN"), 97.5), edge_limit_low=np.percentile(g("edge", "LIMIT"), 2.5), grow_top=np.percentile(np.mean([R[f"{K}|diff|EVEN"]["grow"] for K in KS], 0), 97.5))
def run():
    global W
    q = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip(); assert q("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md") and not q("status", "--porcelain", "--", "FROZEN_CRITERIA.md", "ulm1.py"), "rules or program not committed: nothing is read"
    R = {}; L2 = lines("SF"); L1 = {K: lines(K) for K in "SF"}; P("lines: " + ", ".join(f"{k} {v:+.2f}" for k, v in L2.items()))
    def one(ft, cut=None):
        o = {}
        for K in "SF":
            T = get(K, ft, cut)
            for v in VIEWS: o[K + v] = dict(read(seenof(T, v), T["x"], T["mb"], noise(T, v)), n=len(T["x"]))
        return o
    for ft in A0:
        o = one(ft); R[ft] = o; D, Ed = (sum(o[K + v]["gain"] for K in "SF") for v in ("diff", "edge")); w = word(D, Ed, L2); gr = np.mean([o[K + "diff"]["grow"] for K in "SF"]); P(f"== {ft}: gain, edge less inside {D:+.2f} (SPARC {o['Sdiff']['gain']:+.2f}, fresh {o['Fdiff']['gain']:+.2f}); edge {Ed:+.2f} ({o['Sedge']['gain']:+.2f}, {o['Fedge']['gain']:+.2f}); inside {o['Sinside']['gain'] + o['Finside']['gain']:+.2f}  ->  {w}")
        P(f"   scatter grows with gas share by {gr:+.2f} (line {L2['grow_top']:+.2f}): {'YES' if gr > L2['grow_top'] else 'NO'}; skew SPARC / fresh: edge less inside {o['Sdiff']['skew']:+.2f} / {o['Fdiff']['skew']:+.2f}, edge {o['Sedge']['skew']:+.2f} / {o['Fedge']['skew']:+.2f}, inside {o['Sinside']['skew']:+.2f} / {o['Finside']['skew']:+.2f}")
        for K in "SF":
            for v in VIEWS: a, b = o[K + v]["even"], o[K + v]["limit"]; P(f"   {K} {v:6s} n {o[K + v]['n']}: EVEN level {a[0]:+.3f}, slope on gas share {a[2]:+.3f}, even part {math.exp(a[3]):.3f}, errors x {a[5]:.2f} | LIMIT top edge {b[0]:+.3f}, mean loss {math.exp(b[2]):.3f}, growth {b[3]:+.2f}, even part {math.exp(b[4]):.3f}, errors x {b[5]:.2f}")
        if ft == "canonical":
            bad = []
            for K in "SF": u = word(o[K + "diff"]["gain"], o[K + "edge"]["gain"], L1[K]); P(f"   row {'SPARC' if K == 'S' else 'fresh'} alone: {o[K + 'diff']['gain']:+.2f}, {o[K + 'edge']['gain']:+.2f} -> {u}"); bad += [K] * (u[:4] != w[:4])
            for k, (lab, kw) in ROWS.items():
                W = kw.get("W", .03); r = one("lastbutone" if k == "lastbutone" else ft, kw.get("cut")); W = .03; d, e = (sum(r[K + v]["gain"] for K in "SF") for v in ("diff", "edge")); u = word(d, e, L2); P(f"   row {lab} (n {r['Sdiff']['n']} + {r['Fdiff']['n']}): {d:+.2f}, {e:+.2f} -> {u}"); R["row|" + k] = r; bad += [k] * (u[:4] != w[:4])
        R["word|" + ft] = w
    bad += ["alt"] * (R["word|alt"][:4] != R["word|canonical"][:4]); P(f"WORD canonical {R['word|canonical']}, alt {R['word|alt']}{'; FRAGILE (' + ', '.join(bad) + ')' if bad else '; no row changes it'}"); R["fragile"] = bad
    json.dump(R, open(os.path.join(HERE, "ulm1.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "ulm1.out"), "w").write("\n".join(OUT) + "\nInformation only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n")
if __name__ == "__main__" and sys.argv[1] == "run": run()
