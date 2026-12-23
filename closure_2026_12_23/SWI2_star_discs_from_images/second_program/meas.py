#!/usr/bin/env python3
"""SWI2, blind second program: weighing, slope, errors, words. Choices: PLAN.md. Weighing, slope and made-up samples follow SWI1's blind program, checked again in `check`.
python3 -B meas.py check | controls | main | mutate | rows FOOTING [names]
Information only. Adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled."""
import sys, os, json, math
sys.dont_write_bytecode = True
import numpy as np
import discs as DI
from discs import HERE, L10, say, save
U = np.linspace(-0.8, 0.8, 41); LN = math.log(10); NW = 40; SAM = ("SPARC", "fresh")
ERR = dict(SPARC=(0.12, 0.05, 0.03, 0.05), fresh=(0.15, 0.05, 0.10, 0.07))   # star mass, gas, star disc size, distance

# ---------- the law, the weighing ----------
def law2(b, r, a0): b = np.maximum(b, 1.0); return 0.5 * (b + np.sqrt(b * b + 4 * a0 * r * b))
class Cal:
    """edge misses of one sample for any set of speeds; dedge: stars' V^2 at the edge ring changed by so many dex"""
    def __init__(s, S, W, e, a0, ring=0.03, dedge=0.0, gasin=1.0):
        n = len(S["Ms"]); k = W.sum(1).max(); s.ix = np.argsort(~W, 1, kind="stable")[:, :k]; s.use = np.take_along_axis(W, s.ix, 1); s.e = e; s.a = np.arange(n); s.ring = ring; s.eV = S["eV"]; u = 10 ** U
        g = lambda q: np.take_along_axis(S[q], s.ix, 1)[:, :, None]; h = lambda q: S[q][s.a, e][:, None]
        s.p = 0.5 * L10(law2(g("st") * u + g("gs"), g("r"), a0)); s.pe = 0.5 * L10(law2(h("st") * u * 10 ** dedge + h("gs"), h("r"), a0))
    def miss(s, V):
        V = V[None] if V.ndim == 2 else V; Vi = np.take_along_axis(V, s.ix[None], 2); ev = np.take_along_axis(s.eV, s.ix, 1)[None]; d = L10(Vi); w = s.use / ((ev / Vi / LN) ** 2 + s.ring ** 2)
        c = (w * d * d).sum(2)[:, :, None] - 2 * np.einsum("tnk,nku->tnu", w * d, s.p) + np.einsum("tnk,nku->tnu", w, s.p ** 2); m = c.min(2, keepdims=True); q = np.exp(-0.5 * (c - m)); q /= q.sum(2, keepdims=True); y = L10(V[:, s.a, s.e]) - (q * s.pe).sum(2); ub = (q * U).sum(2); return y, ub, np.sqrt(np.maximum((q * U * U).sum(2) - ub ** 2, 0)), m[:, :, 0]
    def light(s, V): return L10(V[:, s.a, s.e]) - s.pe[:, len(U) // 2]

# ---------- the slope ----------
def steps(mb, step, need=5):
    j = np.floor((mb - 9) / step + 1e-9).astype(int); j -= j.min()
    while True:
        n = np.bincount(j); full = np.where(n > 0)[0]; bad = [a for a in full if n[a] < need]
        if not bad or len(full) == 1: return np.unique(j, return_inverse=True)[1]
        a = bad[0]; mid = np.average(full, weights=n[full]); side = [b for b in full if (b > a if a < mid else b < a)] or [b for b in full if b != a]; j[j == a] = min(side, key=lambda b: abs(b - a))
def design(x, mb, step=0.5, cov=None, J=14):
    j = steps(mb, step); D = np.zeros((len(x), J)); D[np.arange(len(x)), j] = 1; return np.concatenate([np.stack([x, mb - 10] + list(cov or []), 1), D], 1)
def huber(X, Y, rounds=30):
    X = np.broadcast_to(X, (len(Y),) + X.shape) if X.ndim == 2 else X; w = np.ones(Y.shape); eye = 1e-7 * np.eye(X.shape[2])
    for _ in range(rounds): XW = X * w[:, :, None]; M = np.matmul(XW.transpose(0, 2, 1), X) + eye; b = np.linalg.solve(M, np.matmul(XW.transpose(0, 2, 1), Y[:, :, None])); r = Y - np.matmul(X, b)[:, :, 0]; s = 1.4826 * np.median(abs(r), 1, keepdims=True); w = np.minimum(1, 1.5 * s / np.maximum(abs(r), 1e-9))
    return b[:, :, 0]

# ---------- samples ----------
PER = ("r", "V", "eV", "st", "gs", "ok", "i", "Ms", "Mg", "Rd", "x", "mb", "n", "src", "last", "size", "sizesky", "img", "zok", "dm", "rg", "grid", "fst", "fsky", "imst", "imfst", "imfsky", "D", "st0", "ba")
def sub(S, k): return dict(S, **{q: S[q][k] for q in PER})
def load(disc="main"):
    """both samples with their star discs; disc: main, t1, zlight, light, old (SWI1's)"""
    G, K = dict(np.load(os.path.join(HERE, "galaxies.npz"))), dict(np.load(os.path.join(HERE, "discs.npz"))); v = {str(a): j for j, a in enumerate(K["var"])}; o = {}
    for lab in SAM:
        k = (G["src"] == "SPARC") if lab == "SPARC" else (G["src"] != "SPARC") & K["img"]; S = {q: G[q][k] for q in ("r", "V", "eV", "gs", "ok", "i", "Ms", "Mg", "Rd", "x", "mb", "n", "src", "last", "D")}; S["st0"] = G["st"][k]; use = "main" if disc == "old" or (disc == "zlight" and lab == "SPARC") else disc
        S["st"] = G["st"][k] if disc == "old" else K["st"][v[use]][k]; S["grid"], S["rg"] = K["grid"][v[use]][k], K["rg"][k]; m = np.where(S["ok"], K["st"][0][k], 1.0); S["fst"] = np.where(S["ok"], K["st"][v["steep"]][k], 1.0) / m; S["fsky"] = np.where(S["ok"], K["st"][v["sky"]][k], 1.0) / m
        S["size"] = S["Rd"].copy() if lab == "SPARC" or disc == "old" else K["size"][k]; S["sizesky"] = S["size"] if lab == "SPARC" or disc == "old" else K["sizesky"][k]; S["imst"] = K["im_main"][k]; i_ = np.where(S["ok"] & K["img"][k][:, None], K["im_main"][k], 1.0); S["imfst"], S["imfsky"] = (np.where(S["ok"] & K["img"][k][:, None], K["im_" + z][k], 1.0) / i_ for z in ("steep", "sky")); S["img"], S["zok"], S["dm"], S["ba"] = K["img"][k], K["zok"][k], K["dm"][k], K["info"][k, 3]; S["lab"] = lab; S["curve"] = lab == "fresh" and disc != "old"; o[lab] = S
    return o

# ---------- made-up samples ----------
def draws(S, seed, T=NW, err=None):
    """the truth behind the listed values, drawn looking at star mass, gas mass and size together; e = listed less true"""
    rng = np.random.default_rng(seed); n, m = S["r"].shape; sg = np.array(err or ERR[S["lab"]]); A = np.array([[1, 0, 0, 2], [0, 1, 0, 2], [0, 0, 1, 1.0]]); L = np.stack([L10(S["Ms"]), L10(S["Mg"]), L10(S["size"])], 1); C = np.cov(L.T); Q = np.diag(sg ** 2); K = Q @ A.T @ np.linalg.inv(C); mu = (L - L.mean(0)) @ K.T; w, v = np.linalg.eigh(Q - K @ A @ Q); R = v * np.sqrt(np.maximum(w, 0))
    return dict(e=mu + rng.normal(size=(T, n, 4)) @ R.T, ring=rng.normal(size=(T, n, m)), own=rng.normal(size=(T, n, m)), tilt=rng.normal(size=(T, n)), slow=rng.normal(size=(T, n)), h=rng.normal(size=(T, n, 2)))
def stretch(S, k):
    """the stars' V^2 at the rings if the disc were k (worlds x galaxies) times as wide at the same mass"""
    k = np.atleast_2d(k); o = np.zeros(k.shape + (S["r"].shape[1],))
    for a in range(k.shape[1]):
        n = S["last"][a] + 1; r = S["r"][a, :n]; R, s = (S["rg"][a], S["grid"][a]) if S["curve"] else (r, S["st"][a, :n]); q = r[None] / k[:, a, None]; o[:, a, :n] = np.where(q <= R[-1], np.interp(L10(q), L10(R), s), s[-1] * R[-1] / q) / k[:, a, None]
    return o
def worlds(E, S, d, a0, gas=1.0, halo=None, lean=0.0, ring=0.03, sizes=0.0, inner=0.0):
    es, eg, ez, D = (d["e"][:, :, k, None] for k in range(4)); x = S["x"][None, :, None]; r = S["r"][None] * 10 ** -D; gs = S["gs"][None] * 10 ** (-eg - D); st = stretch(S, 10 ** (-ez[:, :, 0] + sizes * S["x"])) * 10 ** (-es - D + lean * x)
    if halo: Ms = np.broadcast_to(S["Ms"][None, :, None] * 10 ** (-es - 2 * D + lean * x), r.shape); Mg = np.broadcast_to(S["Mg"][None, :, None] * 10 ** (-eg - 2 * D), r.shape); g = st + gs > 1; v = 10 ** E.D.fore(dict(r=r, Ms=Ms, Mg=Mg, st=np.where(g, st, 1.0), gs=np.where(g, gs, 0.0)), halo, a0, dm=0.15 * d["h"][:, :, :1], dc=0.11 * d["h"][:, :, 1:])
    else: v = np.sqrt(np.maximum(law2(st + gas * gs, r, a0) + (1 - gas) * gs, 1.0))
    R = S["r"][np.arange(len(S["Ms"])), S["last"]][:, None]; t = np.clip((S["r"] / R - 0.25) / 0.75, 0, 1)[None]; v = v * 10 ** (ring * d["ring"] + 0.03 * d["tilt"][:, :, None] + 0.03 * d["slow"][:, :, None] * t); return np.maximum(v + d["own"] * np.minimum(S["eV"][None], 0.2 * v), 5.0)

# ---------- rows ----------
ROWS = dict(main="main", t1="colour slope 1.5 (0.4)", t2="fresh discs from sound z light", t3="light alone", t4="all rings up to half", t5="last ring but one as edge", t6="above 10^10.25", t7="below 10^10.25", t8="mass steps 0.25", t9="mass and share from weighed stars", t10="three weighing rings or more", t11="SPARC from images, 68", t12="star factor within 0.5 dex", t13="fresh: Apertif alone", t14="total light within 0.2 mag")
DISC = dict(t1="t1", t2="zlight", t3="light")
def rings(S, last, inner=True): R = S["r"][np.arange(len(last)), last][:, None]; return S["ok"] & (np.arange(S["r"].shape[1])[None] < last[:, None]) & (S["r"] <= 0.5 * R) & ((S["r"] >= S["Rd"][:, None]) | (not inner))
def pick(S, name, ub=None):
    """galaxies, weighing rings, edge ring, options of a row"""
    W, e, o = S["i"].copy(), S["last"], dict(step=0.5, own=False); fr = S["lab"] == "fresh"
    if name == "t4": W = rings(S, e, False)
    if name == "t5": e = e - 1; W = rings(S, e)
    if name == "t8": o["step"] = 0.25
    if name == "t9": o["own"] = True
    k = W.any(1) & (e > 0)
    if name == "t2" and fr: k &= S["zok"]
    if name == "t6": k &= S["mb"] >= 10.25
    if name == "t7": k &= S["mb"] < 10.25
    if name == "t10": k &= W.sum(1) >= 3
    if name == "t11" and not fr: k &= S["img"]
    if name == "t12": k &= abs(ub) <= 0.5
    if name == "t13" and fr: k &= S["src"] == "Apertif"
    if name == "t14": k &= ~(abs(S["dm"]) > 0.2)
    return k, W, e, o

# ---------- one sample, one footing, one row ----------
class Lab:
    def __init__(s, E, S, ft, seed=2000, halos=("moster", "lensing")):
        s.E, s.S, s.ft, s.a0 = E, S, ft, E.P.A0[ft]; d = draws(S, seed); s.true = worlds(E, S, d, s.a0); s.loud = worlds(E, S, d, s.a0, ring=0.05); s.halo = {h: worlds(E, S, d, s.a0, halo=h) for h in halos}
def X_of(E, S, o, ub, size, sz=None):
    c = [L10(S["size"] if sz is None else sz)] if size else []
    if not o["own"]: return design(S["x"], S["mb"], o["step"], c)
    Z = [design(L10(S["Mg"] / (S["Ms"] * 10 ** u)) - E.A.mid(np.clip(L10(S["Ms"] * 10 ** u + S["Mg"]), 8.5, 11.5)), L10(S["Ms"] * 10 ** u + S["Mg"]), o["step"], c) for u in np.atleast_2d(ub)]; return np.array(Z) if len(Z) > 1 else Z[0]
def sl(E, Q, W, e, o, V, a0, size=False, ring=0.03, dedge=0.0, sz=None): y, u, *_ = Cal(Q, W, e, a0, ring, dedge).miss(V); return huber(X_of(E, Q, o, u, size, sz), y)[:, 0]
def grade(L, name="main", ub=None, V=None, swap=None, seed=77, redraw=300, false=None):
    E, a0 = L.E, L.a0; k, W, e, o = pick(L.S, name, ub); Q, W, e = sub(L.S, k), W[k], e[k]; V = Q["V"] if V is None else V[k]; n = len(Q["Ms"]); ix = np.random.default_rng(seed).integers(0, n, (redraw, n)); R = dict(n=n, k=k)
    for tag, size in (("b", False), ("bs", True)):
        f = lambda S=Q, V=V, **q: sl(E, S, W, e, o, V, a0, size, **q); ft = f(V=L.true[:, k]).mean(); b = f()[0]; z = 10 ** 0.03; sh = {"colour": f(dict(Q, st=Q["st"] * Q["fst"]))[0] - b, "sky": f(dict(Q, st=Q["st"] * Q["fsky"]), sz=Q["sizesky"])[0] - b, "edge stars": f(dedge=-0.03)[0] - b, "gas": f(dict(Q, gs=Q["gs"] * 10 ** 0.04))[0] - b, "distance": f(dict(Q, r=Q["r"] * z, st=Q["st"] * z, gs=Q["gs"] * z))[0] - b, "ring error": (f(ring=0.05)[0] - f(V=L.loud[:, k], ring=0.05).mean()) - (b - ft)}
        y, u, *_ = Cal(Q, W, e, a0).miss(V); X = X_of(E, Q, o, u, size); ch = huber(X[ix], y[0][ix])[:, 0].std(); own = swap[tag] if swap and L.S["lab"] == "fresh" else 0.0
        R[tag] = dict(v=b - ft, chance=float(ch), own=own, sh={a: float(q) for a, q in sh.items()}, false=float(ft), halo={h: float(f(V=v[:, k]).mean() - ft) for h, v in L.halo.items()}); R[tag]["err"] = math.sqrt(ch ** 2 + own ** 2 + sum(q * q for q in sh.values()))
    y, u, w, c = Cal(Q, W, e, a0).miss(V); R["y"], R["u"], R["width"], R["chi"], R["nin"] = y[0], u[0], w[0], c[0], W.sum(1); full = np.full(len(k), np.nan); full[k] = u[0]; R["ub"] = np.nan_to_num(full, nan=9.0); return R
def swapped(E, S, a0, V=None, redraw=300):
    """fresh-only entry: on SPARC galaxies with an image, slope with image discs less slope with infrared discs; its redraw error"""
    k, W, e, o = pick(S, "t11"); Q, W, e = sub(S, k), W[k], e[k]; V = Q["V"] if V is None else V[k]; n = len(e); ix = np.random.default_rng(78).integers(0, n, (redraw, n)); r = {}
    for tag, size in (("b", False), ("bs", True)): X = X_of(E, Q, o, None, size); ys = [Cal(dict(Q, st=s), W, e, a0).miss(V)[0] for s in (Q["st"], Q["imst"])]; d = [huber(X, y)[0, 0] for y in ys]; er = (huber(X[ix], ys[1][0][ix]) - huber(X[ix], ys[0][0][ix]))[:, 0].std(); r[tag + "_parts"] = (float(d[1] - d[0]), float(er)); r[tag] = float(max(abs(d[1] - d[0]), er))
    return r
def join(Rs, q):
    w = np.array([1 / R[q]["err"] ** 2 for R in Rs]); w /= w.sum(); v = sum(a * R[q]["v"] for a, R in zip(w, Rs)); ch = math.sqrt(sum(a * a * (R[q]["chance"] ** 2 + R[q]["own"] ** 2) for a, R in zip(w, Rs))); sh = {k: sum(a * R[q]["sh"][k] for a, R in zip(w, Rs)) for k in Rs[0][q]["sh"]}; halo = {h: sum(a * R[q]["halo"][h] for a, R in zip(w, Rs)) for h in Rs[0][q]["halo"]}
    return dict(v=float(v), chance=ch, sh=sh, err=math.sqrt(ch ** 2 + sum(a * a for a in sh.values())), plain=sum(1 / R[q]["err"] ** 2 for R in Rs) ** -0.5, w=w.tolist(), halo=halo, h=float(np.mean(list(halo.values()))))
def word(b, bs, singles):
    if b["v"] <= -3 * b["err"] and bs["v"] <= -2 * bs["err"] and all(s < 0 for s in singles): return "BREAKS"
    if b["v"] <= -2 * b["err"]: return "STRAINED"
    return "HOLDS" if abs(b["v"]) <= 2 * b["err"] and b["v"] - b["h"] > 2 * b["err"] else "CANNOT TELL"
def fmt(q): return f"{q['v']:+.3f} +- {q['err']:.3f} ({q['v'] / q['err']:+.1f})"
def parts(q): return f"chance {q['chance']:.3f}" + (f", image swap {q['own']:.3f}" if q.get("own") else "") + "; " + ", ".join(f"{a} {v:+.4f}" for a, v in q["sh"].items()) + (f"; false trend taken off {q['false']:+.3f}" if "false" in q else "")

# ---------- checks and controls, made-up speeds only ----------
def check():
    E = DI.gsh(); SS = load(); a0 = E.P.A0["canonical"]
    for lab, S in SS.items():
        V = worlds(E, S, draws(S, 5, 1), a0)[0]; y = Cal(S, S["i"], S["last"], a0).miss(V)[0][0]; worst = 0
        for a in range(0, len(y), 7):   # one galaxy at a time, plain loops
            l = S["last"][a]; lo = []
            for u in U:
                lv = lambda j: 0.5 * math.log10(0.5 * ((b := max(10 ** u * S["st"][a, j] + S["gs"][a, j], 1.0)) + math.sqrt(b * b + 4 * a0 * S["r"][a, j] * b)))
                lo.append((sum((math.log10(V[a, j]) - lv(j)) ** 2 / ((S["eV"][a, j] / V[a, j] / LN) ** 2 + 0.0009) for j in range(l) if S["r"][a, j] >= S["Rd"][a] and S["r"][a, j] <= 0.5 * S["r"][a, l]), math.log10(V[a, l]) - lv(l)))
            m = min(c for c, _ in lo); worst = max(worst, abs(sum(math.exp(-0.5 * (c - m)) * q for c, q in lo) / sum(math.exp(-0.5 * (c - m)) for c, _ in lo) - y[a]))
        X = design(S["x"], S["mb"]); say(f"{lab}, {len(y)} galaxies, made-up speeds: plain loops against the program {worst:.1e} dex; slope {huber(X, y[None])[0, 0]:+.4f}, GSH1's own fit {E.A.beta(y, S['x'], S['mb'], None, 0.5, 5):+.4f}; no stretch gives the disc back to {abs(stretch(S, np.ones(len(y)))[0] / np.where(S['ok'], S['st'], 1) - 1)[S['ok']].max():.1e}")
    save("meas_check")
def controls():
    E = DI.gsh(); ok = {}
    for lab, S in load().items():
        a0 = E.P.A0["canonical"]; k, W, e, o = pick(S, "main"); d0 = worlds(E, S, draws(S, 2000), a0); ft = {z: sl(E, S, W, e, o, d0, a0, z).mean() for z in (False, True)}; c = Cal(S, W, e, a0); X = design(S["x"], S["mb"]); d = draws(S, 6000 + len(k)); g = lambda V, z=False: sl(E, S, W, e, o, V, a0, z) - ft[z]; say(f"{lab}, {len(k)} galaxies, mass steps hold {np.bincount(steps(S['mb'], 0.5)).tolist()}; false trend {ft[False]:+.4f}, with size {ft[True]:+.4f}; width left to the star factor {np.median(c.miss(d0)[2]):.2f} (even odds 0.47)")
        a = g(worlds(E, S, d, a0)); p1 = abs(a.mean()) < 0.010; say(f"  1 law true: {a.mean():+.4f}, one sample scatters {a.std():.3f}: {'passed' if p1 else 'FAILED'}")
        V = worlds(E, S, d, a0, lean=-0.35); y0 = huber(X, c.light(V))[:, 0].mean(); a = g(V); p2 = y0 <= -0.04 and abs(a.mean()) < 0.015; say(f"  2 star masses wrong by 0.35 per factor ten: listed stars {y0:+.3f}, weighed inside {a.mean():+.4f}, with size {g(V, True).mean():+.4f}: {'passed' if p2 else 'FAILED'}")
        V = worlds(E, S, d, a0, gas=0.0); a = g(V); p3 = a.mean() <= -0.045; say(f"  3 gas without extra pull: {a.mean():+.4f}, with size {g(V, True).mean():+.4f}: {'passed' if p3 else 'FAILED'}")
        for h in ("moster", "lensing"): V = worlds(E, S, d, a0, halo=h); say(f"  halos tied to star mass, {h}: {g(V).mean():+.3f}, with size {g(V, True).mean():+.3f}")
        for z in (0.1, -0.1): say(f"  star discs truly wider by 10^({z:+.1f} x gas share) than measured: {g(worlds(E, S, d, a0, sizes=z)).mean():+.3f}")
        ok[lab] = [bool(p1), bool(p2), bool(p3)]
    json.dump(ok, open(os.path.join(HERE, "controls.json"), "w")); save("controls")

# ---------- real speeds ----------
def run(foots, names, out):
    E = DI.gsh(); C = json.load(open(os.path.join(HERE, "controls.json"))); keep = {}
    for ft in foots:
        say(f"[{ft}]"); ub = None; labs = {}
        for nm in dict.fromkeys(("main",) + tuple(names)):
            disc = DISC.get(nm, "main")
            if disc not in labs: labs = {q: v for q, v in labs.items() if q == "main"}; labs[disc] = {a: Lab(E, S, ft) for a, S in load(disc).items()}
            Ls = dict(labs[disc])
            if nm == "main": swap = swapped(E, Ls["SPARC"].S, E.P.A0[ft])
            if nm == "t11": S = Ls["SPARC"].S; Ls["SPARC"] = Lab(E, dict(S, st=np.where(S["img"][:, None], S["imst"], S["st"]), fst=S["imfst"], fsky=S["imfsky"]), ft)
            Rs = {a: grade(L, nm, ub and ub[a], swap=swap) for a, L in Ls.items()}; q = list(Rs.values()); b, bs = join(q, "b"), join(q, "bs"); w = word(b, bs, [R["b"]["v"] for R in q])
            if not all(all(c) for c in C.values()): w = "CANNOT TELL (a control failed)"
            say(f"  {nm:4s} {ROWS[nm]:36s} n {q[0]['n']:3d} + {q[1]['n']:3d} | b {fmt(b)}, with size {fmt(bs)}, halos {b['h']:+.3f} | SPARC {fmt(q[0]['b'])}, fresh {fmt(q[1]['b'])} | {w}"); keep[f"{ft}|{nm}"] = dict(word=w, b=(b["v"], b["err"]), bs=(bs["v"], bs["err"]), h=b["h"], n=[R["n"] for R in q], SPARC=(q[0]["b"]["v"], q[0]["b"]["err"], q[0]["bs"]["v"], q[0]["bs"]["err"]), fresh=(q[1]["b"]["v"], q[1]["b"]["err"], q[1]["bs"]["v"], q[1]["bs"]["err"]))
            if nm == "main":
                base = w; ub = {a: R["ub"] for a, R in Rs.items()}; say(f"    joined b: {parts(b)}; if the samples were independent {b['plain']:.3f}; weights {b['w'][0]:.2f} {b['w'][1]:.2f}"); say(f"    joined with size: {parts(bs)}; halos {bs['h']:+.3f}"); say(f"    images for infrared discs on {int(Ls['SPARC'].S['img'].sum())} SPARC galaxies: slope moves by {swap['b_parts'][0]:+.4f} +- {swap['b_parts'][1]:.4f}, with size {swap['bs_parts'][0]:+.4f} +- {swap['bs_parts'][1]:.4f}")
                for a, R in Rs.items():
                    L = Ls[a]; S = L.S; k, W, e, o = pick(S, "main"); m = Cal(S, W, e, L.a0).miss(L.true); z = lambda v: "/".join(f"{x:+.3f}" for x in np.percentile(v, (16, 50, 84))); say(f"    {a} b {fmt(R['b'])}: {parts(R['b'])}; halos Moster {R['b']['halo']['moster']:+.3f}, lensing {R['b']['halo']['lensing']:+.3f}"); say(f"    {a} with size {fmt(R['bs'])}: {parts(R['bs'])}"); say(f"    {a} edge miss 16/50/84 real {z(R['y'])}, made-up {z(m[0])}; star factor real {z(R['u'])}, made-up {z(m[1])}; beyond 0.5 dex {np.mean(abs(R['u']) > 0.5):.2f} ({np.mean(abs(m[1]) > 0.5):.2f}); chi squared over rings {R['chi'].sum() / R['nin'].sum():.2f} ({m[3].sum() / len(m[3]) / R['nin'].sum():.2f}); star factor against gas share {huber(design(S['x'], S['mb']), R['u'][None])[0, 0]:+.2f}")
        if len(names) > 1: say(f"  [{ft}] rows with another word than {base}: " + (", ".join(f"{a} {keep[ft + '|' + a]['word']}" for a in names if keep[ft + '|' + a]["word"] != base) or "none"))
    tag = out + ("_" + foots[0] if len(foots) == 1 else ""); json.dump(keep, open(os.path.join(HERE, tag + ".json"), "w"), indent=1, default=float); save(tag)
def mutate():
    E = DI.gsh(); good = True
    for ft in ("canonical", "alt"):
        for lab, Q in load().items():
            y = Cal(Q, Q["i"], Q["last"], E.P.A0[ft]).miss(Q["V"])[0][0]; j = steps(Q["mb"], 0.5); rng = np.random.default_rng(911); X = []
            for _ in range(201): x = Q["x"].copy(); [x.__setitem__(np.where(j == a)[0], x[rng.permutation(np.where(j == a)[0])]) for a in np.unique(j)]; X.append(design(x, Q["mb"]))
            b = huber(np.array(X), np.tile(y, (201, 1)))[:, 0]; n = len(y); ix = rng.integers(0, n, (300, n)); er = huber(X[0][ix], y[ix])[:, 0].std(); good &= abs(b[0]) <= 3 * er; say(f"[{ft}] {lab}: shuffled gas shares, slope {b[0]:+.3f} +- {er:.3f} ({b[0] / er:+.1f}); 200 more: mean {b[1:].mean():+.4f}, scatter {b[1:].std():.3f}, beyond 3 errors {np.mean(abs(b[1:]) > 3 * er):.3f}")
    say("mutate: " + ("the trend goes away when gas shares are shuffled, passed" if good else "FAILED, no word")); save("mutate"); sys.exit(1)
if __name__ == "__main__":
    m = sys.argv[1]
    if m == "check": check()
    if m == "controls": controls()
    if m == "main": run(("canonical", "alt"), (), "main")
    if m == "mutate": mutate()
    if m == "rows": run((sys.argv[2],), tuple(sys.argv[3].split(",")) if len(sys.argv) > 3 else tuple(a for a in ROWS if a != "main"), "rows")
