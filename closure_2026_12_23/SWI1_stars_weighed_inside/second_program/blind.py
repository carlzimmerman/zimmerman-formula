#!/usr/bin/env python3
"""SWI1, blind second program. Choices: PLAN.md. Usage: python3 -B blind.py controls | main | mutate | rows FOOTING
Information only. Adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled."""
import sys, os, json, math
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "closure_2026_12_22", "GSH1_gas_share_of_equal_discs"))
import numpy as np
U = np.linspace(-0.8, 0.8, 41); FG = np.array([-1, -0.5, 0, 0.5, 1, 1.5, 2.0]); ONE = 4; NW = 40; LN = math.log(10); L10 = np.log10
OUT = []
def say(s=""): print(s, flush=True); OUT.append(s)

# ---------- galaxies ----------
def load():
    import gsh1_edge as E
    E.S.__class__.__call__ = lambda self, s="": None
    T = E.atlas(); return E, {"SPARC": pad(E.prep(E.sparc())), "fresh": pad(E.prep(E.apertif(T) + E.wallaby(T)))}
def pad(G):
    n, m = len(G), max(len(g["r"]) for g in G); S = {k: np.zeros((n, m)) for k in ("r", "V", "eV", "st", "gs")}; S["ok"] = np.zeros((n, m), bool); S["i"] = np.zeros((n, m), bool)
    for a, g in enumerate(G):
        k = len(g["r"]); S["ok"][a, :k] = True; S["i"][a, :k] = g["i"]
        for q in ("r", "V", "eV", "st", "gs"): S[q][a, :k] = g[q]
    S["r"] = np.where(S["ok"], S["r"], 1.0); S["V"] = np.where(S["ok"], S["V"], 1.0)
    for q in ("Ms", "Mg", "Rd", "x", "mb"): S[q] = np.array([float(g[q]) for g in G])
    S["n"] = np.array([str(g["n"]) for g in G]); S["src"] = np.array([g["src"] for g in G]); S["last"] = S["ok"].sum(1) - 1; S["sparc"] = G[0]["src"] == "SPARC"; return S
PER = ("r", "V", "eV", "st", "gs", "ok", "i", "Ms", "Mg", "Rd", "x", "mb", "n", "src", "last")
def sub(S, k): return dict(S, **{q: S[q][k] for q in PER})

# ---------- the law, the weighing, the forecast ----------
def law2(b, r, a0): b = np.maximum(b, 1.0); return 0.5 * (b + np.sqrt(b * b + 4 * a0 * r * b))
def speed2(st, gs, r, a0, f): return np.maximum(law2(st + f * gs, r, a0) + (1 - f) * gs, 1.0)
class Cal:
    """forecasts of one sample for all star factors, for one choice of rings, a0 and f; then edge misses for any set of speeds"""
    def __init__(s, S, W, e, a0, f, prior=None, ring=0.03, dedge=0.0):
        n = len(S["Ms"]); k = W.sum(1).max(); s.ix = np.argsort(~W, 1, kind="stable")[:, :k]; s.use = np.take_along_axis(W, s.ix, 1); s.e = e; s.a = np.arange(n); s.ring = ring; g = lambda q: np.take_along_axis(S[q], s.ix, 1)[:, :, None]; u = 10 ** U
        s.p = 0.5 * L10(speed2(g("st") * u, g("gs"), g("r"), a0, f)); h = lambda q: S[q][s.a, e][:, None]; s.pe = 0.5 * L10(speed2(h("st") * u * 10 ** dedge, h("gs"), h("r"), a0, f)); s.lp = np.zeros(len(U)) if prior is None else -0.5 * (U / prior) ** 2; s.eV = S["eV"]
    def miss(s, V):
        """V: worlds x galaxies x rings. Gives edge miss, mean star factor, its width, best chi squared"""
        V = V[None] if V.ndim == 2 else V; Vi = np.take_along_axis(V, s.ix[None], 2); ev = np.take_along_axis(s.eV, s.ix, 1)[None]; d = L10(Vi); w = s.use / ((ev / Vi / LN) ** 2 + s.ring ** 2)
        c = (w * d * d).sum(2)[:, :, None] - 2 * np.einsum("tnk,nku->tnu", w * d, s.p) + np.einsum("tnk,nku->tnu", w, s.p ** 2); m = c.min(2, keepdims=True); q = np.exp(-0.5 * (c - m) + s.lp); q /= q.sum(2, keepdims=True); y = L10(V[:, s.a, s.e]) - (q * s.pe).sum(2); ub = (q * U).sum(2); return y, ub, np.sqrt(np.maximum((q * U * U).sum(2) - ub ** 2, 0)), m[:, :, 0]
    def light(s, V): V = V[None] if V.ndim == 2 else V; return L10(V[:, s.a, s.e]) - s.pe[:, len(U) // 2]

# ---------- the slope ----------
def steps(mb, step, need=5):
    j = np.floor((mb - 9) / step + 1e-9).astype(int); j -= j.min()
    while True:
        n = np.bincount(j); full = np.where(n > 0)[0]; bad = [a for a in full if n[a] < need]
        if not bad or len(full) == 1: return np.unique(j, return_inverse=True)[1]
        a = bad[0]; mid = np.average(full, weights=n[full]); side = [b for b in full if (b > a if a < mid else b < a)] or [b for b in full if b != a]; j[j == a] = min(side, key=lambda b: abs(b - a))
def design(x, mb, step=0.5, cov=None, J=12):
    j = steps(mb, step); D = np.zeros((len(x), J)); D[np.arange(len(x)), j] = 1; c = [x, mb - 10] + ([] if cov is None else list(cov)); return np.concatenate([np.stack(c, 1), D], 1)
def huber(X, Y, rounds=30):
    """X: (worlds x) galaxies x columns, Y: worlds x galaxies; robust fit for every world at once"""
    X = np.broadcast_to(X, (len(Y),) + X.shape) if X.ndim == 2 else X; w = np.ones(Y.shape); p = X.shape[2]; eye = 1e-7 * np.eye(p)
    for _ in range(rounds): XW = X * w[:, :, None]; M = np.matmul(XW.transpose(0, 2, 1), X) + eye; b = np.linalg.solve(M, np.matmul(XW.transpose(0, 2, 1), Y[:, :, None])); r = Y - np.matmul(X, b)[:, :, 0]; s = 1.4826 * np.median(abs(r), 1, keepdims=True); w = np.minimum(1, 1.5 * s / np.maximum(abs(r), 1e-9))
    return b[:, :, 0]

# ---------- made-up samples ----------
ERR = {True: (0.12, 0.05, 0.0, 0.05), False: (0.15, 0.05, 0.08, 0.07)}   # star mass, gas, star size, distance; SPARC first
def draws(S, seed, T=NW, err=None):
    """the truth behind the listed values, drawn looking at star mass, gas mass and disc length together"""
    rng = np.random.default_rng(seed); n, m = S["r"].shape; sg = np.array(err or ERR[S["sparc"]]); A = np.array([[1, 0, 0, 2], [0, 1, 0, 2], [0, 0, 1, 1.0]]); L = np.stack([L10(S["Ms"]), L10(S["Mg"]), L10(S["Rd"])], 1); C = np.cov(L.T); Q = np.diag(sg ** 2); K = Q @ A.T @ np.linalg.inv(C); mu = (L - L.mean(0)) @ K.T; co = Q - K @ A @ Q; w, v = np.linalg.eigh(co); R = v * np.sqrt(np.maximum(w, 0))
    return dict(e=mu + rng.normal(size=(T, n, 4)) @ R.T, ring=rng.normal(size=(T, n, m)), own=rng.normal(size=(T, n, m)), tilt=rng.normal(size=(T, n)), slow=rng.normal(size=(T, n)), h=rng.normal(size=(T, n, 2)))
def worlds(E, S, d, a0, f=1.0, halo=None, lean=0.0, size=0.0, ring=0.03, smear=None):
    es, eg, ez, D = (d["e"][:, :, k, None] for k in range(4)); x = S["x"][None, :, None]; r = S["r"][None] * 10 ** -D; Ms = S["Ms"][None, :, None] * 10 ** (-es - 2 * D + lean * x); gs = S["gs"][None] * 10 ** (-eg - D)
    if S["sparc"]: st = (S["st"] if not size else stretch(S, 10 ** (size * S["x"])))[None] * 10 ** (-es - D + lean * x)
    else: st = E.P.exp_v2(r, Ms, S["Rd"][None, :, None] * 10 ** (-ez - D + size * x))
    if halo: b = st + gs; g = b > 1; lv = E.D.fore(dict(r=r, Ms=np.broadcast_to(Ms, r.shape), Mg=np.broadcast_to(S["Mg"][None, :, None] * 10 ** (-eg - 2 * D), r.shape), st=np.where(g, st, 1.0), gs=np.where(g, gs, 0.0)), halo, a0, dm=0.15 * d["h"][:, :, :1], dc=0.11 * d["h"][:, :, 1:]); v = 10 ** lv
    else: v = np.sqrt(speed2(st, gs, r, a0, f))
    if smear is not None: v = v * smear
    t = np.clip((S["r"] / S["r"][np.arange(len(S["Ms"])), S["last"]][:, None] - 0.25) / 0.75, 0, 1)[None]; v = v * 10 ** (ring * d["ring"] + 0.03 * d["tilt"][:, :, None] + 0.03 * d["slow"][:, :, None] * t); return np.maximum(v + d["own"] * np.minimum(S["eV"][None], 0.2 * v), 5.0)
def stretch(S, k):
    """SPARC's star curve if the stars were k times as wide"""
    o = S["st"].copy()
    for a, c in enumerate(k): n = S["last"][a] + 1; r, s = S["r"][a, :n], S["st"][a, :n]; q = r / c; o[a, :n] = np.where(q <= r[-1], np.interp(q, r, s), s[-1] * r[-1] / np.maximum(q, 1e-9)) / c
    return o

# ---------- rows ----------
def rings(S, how="main", last=None):
    last = S["last"] if last is None else last; R = S["r"][np.arange(len(last)), last][:, None]; r, Rd = S["r"], S["Rd"][:, None]; ok = S["ok"] & (np.arange(r.shape[1])[None] < last[:, None])
    lo = r > 0 if how == "all" else r >= Rd; hi = r <= (np.minimum(3 * Rd, R / 1.5) if how == "1to3" else 0.5 * R); return ok & lo & hi
def row(S, name, ub=None):
    """gives sample, weighing rings, edge ring, options"""
    W, e, o = rings(S), S["last"], dict(step=0.5, prior=None, own=False)
    if name == "s1": W = rings(S, "all")
    if name == "s2": W = rings(S, "1to3")
    if name == "s3": W = W & (np.cumsum(W, 1) > 1)
    if name == "s4": e = S["last"] - 1; W = rings(S, "main", e)
    if name == "s5": o["prior"] = 0.2
    if name == "s8": o["step"] = 0.25
    if name == "s9": o["own"] = True
    k = W.any(1)
    if name == "s6": k &= S["mb"] >= 10.25
    if name == "s7": k &= S["mb"] < 10.25
    if name == "s10": k &= W.sum(1) >= 3
    if name == "s11": k &= abs(ub) <= 0.5
    return k, sub(S, k), W[k], e[k], o
ROWS = dict(main="main", s1="all rings up to half", s2="one to three disc lengths", s3="without first weighing ring", s4="last ring but one as edge", s5="star factor held, 0.2 dex", s6="above 10^10.25", s7="below 10^10.25", s8="mass steps 0.25", s9="mass and share from weighed stars", s10="three weighing rings or more", s11="star factor within 0.5 dex")

# ---------- one sample, one footing, one row ----------
def X_of(E, S, o, ub, size, cov=None):
    c = list(cov or []) + ([L10(S["Rd"])] if size else [])
    if not o["own"]: return design(S["x"], S["mb"], o["step"], c)
    Z = []
    for u in np.atleast_2d(ub): Ms = S["Ms"] * 10 ** u; mb = L10(Ms + S["Mg"]); Z.append(design(L10(S["Mg"] / Ms) - E.A.mid(np.clip(mb, 8.5, 11.5)), mb, o["step"], c))
    return np.array(Z) if len(Z) > 1 else Z[0]
def cross(B):
    """f where the slope is zero, for curves B (worlds x FG)"""
    B = np.atleast_2d(B); o = np.empty(len(B))
    for a, b in enumerate(B): k = np.where(b[:-1] * b[1:] <= 0)[0]; c = [FG[j] + (FG[j + 1] - FG[j]) * b[j] / (b[j] - b[j + 1] + 1e-15) for j in k]; o[a] = min(c, key=lambda z: abs(z - 0.5)) if c else FG[0] if abs(b[0]) < abs(b[-1]) else FG[-1]
    return o
class Lab:
    """made-up worlds of one sample and footing, kept for all rows"""
    def __init__(s, E, S, ft, seed=1000):
        s.E, s.S, s.ft, s.a0 = E, S, ft, E.P.A0[ft]; d = draws(S, seed); mk = lambda **k: worlds(E, S, d, s.a0, **k)
        s.true = [mk(f=f) for f in FG]; s.size = [mk(f=f, size=0.10) for f in FG]; s.loud = [mk(f=f, ring=0.05) for f in FG]; s.halo = {h: mk(halo=h) for h in ("moster", "lensing", "count")}
    def slopes(s, k, S, W, e, o, V, f, size=False, ring=0.03, dedge=0.0, cov=None): y, ub, *_ = Cal(S, W, e, s.a0, f, o["prior"], ring, dedge).miss(V); return huber(X_of(s.E, S, o, ub, size, cov), y)[:, 0]
    def false(s, r, size=False, src="true", ring=0.03, fs=range(len(FG)), cov=None): k, S, W, e, o = r; return np.array([s.slopes(k, S, W, e, o, getattr(s, src)[j][:, k], FG[j], size, ring, cov=cov).mean() for j in fs])
def shifted(E, S, what):
    if what == "gas": return dict(S, gs=S["gs"] * 10 ** 0.04)
    if what == "length": return dict(S, st=E.P.exp_v2(S["r"], S["Ms"][:, None], S["Rd"][:, None] * 10 ** 0.05))
    if what == "distance": z = 10 ** 0.03; return dict(S, r=S["r"] * z, st=S["st"] * z, gs=S["gs"] * z)
    return S
def grade(L, name, V=None, ub=None, seed=77, redraw=300):
    """everything the words need; V: speeds to grade (real ones if None)"""
    S0 = L.S; r = row(S0, name, ub); k, S, W, e, o = r; V = S["V"] if V is None else V[k]; E = L.E; n = len(S["Ms"]); idx = np.random.default_rng(seed).integers(0, n, (redraw, n)); R = dict(n=n); all_, one = range(len(FG)), [ONE]
    def curve(Sx, fs, size=False, ring=0.03, dedge=0.0): return np.array([L.slopes(k, Sx, W, e, o, V, FG[j], size, ring, dedge)[0] for j in fs])
    def chance(f, size): y, u, *_ = Cal(S, W, e, L.a0, f, o["prior"]).miss(V); X = X_of(E, S, o, u, size); return huber(X[idx], y[0][idx])[:, 0]
    for tag, size, fs in (("b", False, all_), ("bs", True, one)):
        ft = L.false(r, size, fs=fs); c = curve(S, fs, size) - ft; sh = {}; at = list(fs).index(ONE)
        for w in ("gas", "length", "distance"):
            if w == "length" and S["sparc"]: continue
            sh[w] = curve(shifted(E, S, w), fs, size) - ft - c
        sh["ring"] = curve(S, fs, size, ring=0.05) - L.false(r, size, "loud", 0.05, fs) - c; sh["edge stars"] = curve(S, fs, size, dedge=-0.10) - ft - c; sh["false trend, sizes"] = -(L.false(r, size, "size", fs=fs) - ft); B = np.array([chance(FG[j], size) for j in fs]).T; B = B - ft
        R[tag] = dict(v=c[at], chance=float(B[:, at].std()), sh={a: float(q[at]) for a, q in sh.items()}, false=float(ft[at])); R[tag]["halo"] = {h: float(L.slopes(k, S, W, e, o, L.halo[h][:, k], 1.0, size).mean() - ft[at]) for h in L.halo}
        if not size: f0 = cross(c)[0]; R["f"] = dict(v=f0, chance=float(cross(B).std()), sh={a: float(cross(c + q)[0] - f0) for a, q in sh.items()}); R["curve"] = c.tolist(); R["byf"] = dict(chance=B.std(0), sh=sh)   # for attack.py only
    for q in ("b", "bs", "f"): R[q]["err"] = math.sqrt(R[q]["chance"] ** 2 + sum(a * a for a in R[q]["sh"].values()))
    y, u, w, c2 = Cal(S, W, e, L.a0, 1.0, o["prior"]).miss(V); R["y"], R["ub"], R["width"], R["chi"], R["nin"] = y[0], u[0], w[0], c2[0], W.sum(1); return R
def join(Rs, q):
    w = np.array([1 / R[q]["err"] ** 2 for R in Rs]); w /= w.sum(); names = set().union(*(R[q]["sh"] for R in Rs)); v = sum(a * R[q]["v"] for a, R in zip(w, Rs)); ch = math.sqrt(sum((a * R[q]["chance"]) ** 2 for a, R in zip(w, Rs))); sh = {k: sum(a * R[q]["sh"].get(k, 0.0) for a, R in zip(w, Rs)) for k in names}; o = dict(v=v, chance=ch, sh=sh, err=math.sqrt(ch ** 2 + sum(a * a for a in sh.values())), plain=sum(1 / R[q]["err"] ** 2 for R in Rs) ** -0.5, w=w.tolist())
    if "halo" in Rs[0][q]: o["halo"] = {h: sum(a * R[q]["halo"][h] for a, R in zip(w, Rs)) for h in Rs[0][q]["halo"]}
    return o
def first(b, bs, singles=()):
    hm = 0.5 * (b["halo"]["moster"] + b["halo"]["lensing"])
    if b["v"] <= -3 * b["err"] and bs["v"] <= -2 * bs["err"] and all(s["v"] <= -1.5 * s["err"] for s in singles): return "DO NOT SAVE"
    return "COULD SAVE" if abs(b["v"]) <= 2 * b["err"] and b["v"] - hm > 2 * b["err"] else "CANNOT TELL"
def second(f): z, o = abs(f["v"]) <= 2 * f["err"], abs(f["v"] - 1) <= 2 * f["err"]; return "CANNOT TELL" if z and o else "DOES NOT COUNT THE GAS" if z else "COUNTS ALL OF IT" if o else "COUNTS PART OF IT"
def tell(lab, n, b, bs, f, singles=()):
    z = lambda q: f"{q['v']:+.3f} +- {q['err']:.3f} ({q['v'] / q['err']:+.1f})"; w = first(b, bs, singles), second(f); say(f"  {lab:46s} n {n:3d} | b {z(b)} | with size {z(bs)} | halos {b['halo']['moster']:+.3f} {b['halo']['lensing']:+.3f} | f {f['v']:+.2f} +- {f['err']:.2f} | {w[0]}; {w[1]}"); return w
def parts(q): return f"chance {q['chance']:.3f}; " + ", ".join(f"{a} {v:+.3f}" for a, v in q["sh"].items()) + (f"; false trend taken off {q['false']:+.3f}" if "false" in q else "")
def save(name): open(os.path.join(HERE, name + ".out"), "w").write("\n".join(OUT) + "\nInformation only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt never pooled.\n")

# ---------- controls, made-up speeds only ----------
def controls():
    E, SS = load(); ok = {}
    for lab, S in SS.items():
        L = Lab(E, S, "canonical"); r = row(S, "main"); k, Q, W, e, o = r; a0 = L.a0; ft, fts = L.false(r), L.false(r, True, fs=[ONE])[0]; d = draws(S, 5000 + S["sparc"]); mk = lambda **q: worlds(E, S, d, a0, **q); g = lambda V, f=1.0, size=False: L.slopes(k, Q, W, e, o, V, f, size); say(f"{lab}, {len(S['Ms'])} galaxies, mass steps hold {np.bincount(steps(S['mb'], 0.5)).tolist()}; same rings as GSH1's: {bool((W == S['i']).all())}")
        say("  false trend at f = " + ", ".join(f"{a:g}: {b:+.3f}" for a, b in zip(FG, ft)) + f"; f = 1 with size {fts:+.3f}"); c = Cal(Q, W, e, a0, 1.0); wd = c.miss(L.true[ONE])[2].mean(0); th = np.digitize(S["x"], np.percentile(S["x"], (33.3, 66.7))); say("  width left to the star factor (even odds would be 0.47): gas-poor, middle, gas-rich third " + ", ".join(f"{np.median(wd[th == a]):.2f}" for a in range(3)))
        a = g(mk()) - ft[ONE]; p1 = abs(a.mean()) < 0.010; say(f"  1 law true: {a.mean():+.4f}, one sample scatters {a.std():.3f}: {'passed' if p1 else 'FAILED'}")
        V = mk(lean=-0.35); y0 = huber(design(S["x"], S["mb"]), c.light(V))[:, 0].mean(); yt = huber(design(S["x"], S["mb"]), c.light(L.true[ONE]))[:, 0].mean(); a = g(V) - ft[ONE]; p2 = y0 <= -0.04 and abs(a.mean()) < 0.015; say(f"  2 star masses wrong by 0.35 per factor ten: listed stars, edge {y0:+.3f} (less the false one {y0 - yt:+.3f}); weighed inside {a.mean():+.4f}: {'passed' if p2 else 'FAILED'}; with size {g(V, size=True).mean() - fts:+.4f}")
        V = mk(f=0.0); B = np.array([g(V, f) for f in FG]).T - ft; a = B[:, ONE]; f3 = cross(B.mean(0))[0]; p3 = a.mean() <= -0.045 and abs(f3) <= 0.15; say(f"  3 gas without extra pull: {a.mean():+.4f}, scatter {a.std():.3f}; f {f3:+.3f} (single samples {np.median(cross(B)):+.2f}, scatter {cross(B).std():.2f}): {'passed' if p3 else 'FAILED'}; with size {g(V, size=True).mean() - fts:+.4f}")
        for h in L.halo: V = mk(halo=h); B = np.array([g(V, f) for f in FG]).T - ft; say(f"  halos, {h}: slope {B[:, ONE].mean():+.3f}, with size {g(V, size=True).mean() - fts:+.3f}, f of the mean curve {cross(B.mean(0))[0]:+.2f}, single samples {np.median(cross(B)):+.2f} +- {cross(B).std():.2f}")
        ok[lab] = [bool(p1), bool(p2), bool(p3)]
    json.dump(ok, open(os.path.join(HERE, "controls.json"), "w")); save("controls")

# ---------- real speeds ----------
def main(names=("main",), foots=("canonical", "alt"), out="main"):
    E, SS = load(); C = json.load(open(os.path.join(HERE, "controls.json"))); keep = {}
    for ft in foots:
        say(f"[{ft}]"); Ls = {a: Lab(E, S, ft) for a, S in SS.items()}; ub = {}
        for nm in dict.fromkeys(("main",) + tuple(names)):
            Rs = {a: grade(L, nm, ub=ub.get(a)) for a, L in Ls.items()}
            if nm == "main": ub = {a: R["ub"] for a, R in Rs.items()}
            for a, R in Rs.items():
                if nm == "main" or out == "rows": w = tell(f"{nm} {a}", R["n"], R["b"], R["bs"], R["f"])
                if nm == "main" and not all(C[a]): say(f"    a control failed in {a}: its word is CANNOT TELL")
            q = list(Rs.values()); J = {k: join(q, k) for k in ("b", "bs", "f")}; w = tell(f"{nm} JOINED ({ROWS[nm]})", sum(R["n"] for R in q), J["b"], J["bs"], J["f"], [R["b"] for R in q]); keep[f"{ft}|{nm}"] = dict(b=(J["b"]["v"], J["b"]["err"]), bs=(J["bs"]["v"], J["bs"]["err"]), f=(J["f"]["v"], J["f"]["err"]), word=w, singles={a: dict(b=(R["b"]["v"], R["b"]["err"]), bs=(R["bs"]["v"], R["bs"]["err"]), f=(R["f"]["v"], R["f"]["err"]), word=(first(R["b"], R["bs"]), second(R["f"]))) for a, R in Rs.items()})
            if nm == "main":
                base = w; cur = sum(a * np.array(R["curve"]) for a, R in zip(J["b"]["w"], q)); say(f"    checks: errors if the samples were independent, b {J['b']['plain']:.3f}, f {J['f']['plain']:.2f}; zero of the joined curve f {cross(cur)[0]:+.2f}; joined slope at f = 0 {cur[2]:+.3f}")
                for a, R in Rs.items():
                    say(f"    {a} b: {parts(R['b'])}"); say(f"    {a} with size: {parts(R['bs'])}"); say(f"    {a} f: {parts(R['f'])}"); L = Ls[a]; k, S, W, e, o = row(L.S, "main"); m = Cal(S, W, e, L.a0, 1.0).miss(L.true[ONE]); q_ = lambda v: "/".join(f"{z:+.3f}" for z in np.percentile(v, (16, 50, 84))); say(f"    {a} edge miss 16/50/84: real {q_(R['y'])}, made-up with the law true {q_(m[0])}; mean star factor real {q_(R['ub'])}, made-up {q_(m[1])}; beyond 0.5 dex {np.mean(abs(R['ub']) > 0.5):.2f} (made-up {np.mean(abs(m[1]) > 0.5):.2f}); chi squared inside over rings {R['chi'].sum() / R['nin'].sum():.2f} (made-up {m[3].sum() / m[3].shape[0] / R['nin'].sum():.2f})"); u = huber(design(S["x"], S["mb"]), R["ub"][None])[0, 0]; say(f"    {a} star factor asked for against gas share: {u:+.2f} dex per factor ten; width left {np.median(R['width']):.2f}")
            elif w != base: say(f"    ^ {nm} gives another word")
        if out == "rows": say(f"  [{ft}] rows with another first word: {[a for a in names if keep[ft + '|' + a]['word'][0] != base[0]]}; another second word: {[a for a in names if keep[ft + '|' + a]['word'][1] != base[1]]}")
    json.dump(keep, open(os.path.join(HERE, out + ("_" + foots[0] if len(foots) == 1 else "") + ".json"), "w"), indent=1, default=float); save(out + ("_" + foots[0] if len(foots) == 1 else ""))
def mutate():
    E, SS = load(); good = True
    for ft in ("canonical", "alt"):
        for lab, S in SS.items():
            k, Q, W, e, o = row(S, "main"); y = Cal(Q, W, e, E.P.A0[ft], 1.0).miss(Q["V"])[0][0]; j = steps(Q["mb"], 0.5); rng = np.random.default_rng(909); X = []
            for _ in range(201): x = Q["x"].copy(); [x.__setitem__(np.where(j == a)[0], x[rng.permutation(np.where(j == a)[0])]) for a in np.unique(j)]; X.append(design(x, Q["mb"]))
            b = huber(np.array(X), np.tile(y, (201, 1)))[:, 0]; n = len(y); ix = rng.integers(0, n, (300, n)); er = huber(X[0][ix], y[ix])[:, 0].std(); good &= abs(b[0]) <= 3 * er; say(f"[{ft}] {lab}: shuffled gas shares, slope {b[0]:+.3f} +- {er:.3f} ({b[0] / er:+.1f}); 200 more: mean {b[1:].mean():+.4f}, scatter {b[1:].std():.3f}, beyond 3 errors {np.mean(abs(b[1:]) > 3 * er):.3f}; unshuffled, nothing taken off {huber(design(Q['x'], Q['mb']), y[None])[0, 0]:+.3f}")
    say("mutate: " + ("the trend goes away when gas shares are shuffled, passed" if good else "FAILED, the lane gives no word")); save("mutate"); sys.exit(1)
if __name__ == "__main__":
    m = sys.argv[1]
    if m == "controls": controls()
    if m == "main": main()
    if m == "mutate": mutate()
    if m == "rows": main(tuple(sys.argv[3].split(",")) if len(sys.argv) > 3 else tuple(a for a in ROWS if a != "main"), (sys.argv[2],), "rows")
