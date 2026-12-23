#!/usr/bin/env python3
"""SWI1: every galaxy weighs its own stars by its inner rotation; then the law has to forecast the edge of the same galaxy.
  python3 -B swi1.py plan [sparc|fresh]    made-up speeds only
  python3 -B swi1.py run | rows            real speeds; refuses unless FROZEN_CRITERIA.md is committed
gas weight f: V^2 = law(stars + f gas) + (1 - f) gas. f = 1 is the law on all ordinary matter; f = 0: gas brings its own weight and no extra pull.
Information only. Adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, math, subprocess; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_22", "GSH1_gas_share_of_equal_discs"))
import gsh1_edge as E, numpy as np
A, P, D, L10, A0 = E.A, E.P, E.D, np.log10, E.P.A0
U = np.round(np.arange(-0.80, 0.801, 0.04), 2); F = np.array([-0.5, -0.25, 0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5])
def pack(G):
    """galaxies with rings side by side; i = rings that weigh the stars, the last ring is the edge"""
    n, m = len(G), max(len(g["r"]) for g in G); o = {k: np.zeros((n, m)) for k in ("r", "V", "eV", "st", "gs")}; o["i"] = np.zeros((n, m), bool); o["on"] = o["i"].copy()
    for a, g in enumerate(G):
        k = len(g["r"]); o["on"][a, :k] = True
        for c in ("r", "V", "eV", "st", "gs", "i"): o[c][a, :k] = g[c]
    o["last"] = o["on"].sum(1) - 1; o.update({k: np.array([g[k] for g in G], float) for k in ("Ms", "Mg", "Rd", "mb", "x")}); o["sp"] = np.array([g["src"] == "SPARC" for g in G]); return o
def speed(st, gs, r, a0, f):
    b = np.maximum(st + f * gs, 1.0); return 0.5 * L10(np.maximum(0.5 * (b + np.sqrt(b * b + 4 * a0 * r * b)) + (1 - f) * gs, 25.0))
def edge(o, a0, f=1.0, own=0.03, prior=None, weigh=True):
    """log edge speed less the forecast, with the star mass left free (even odds from 1/6 to 6 times the listed one) and weighed by the inside rings; also that star factor"""
    a, l = np.arange(len(o["last"])), o["last"]; y = np.zeros(len(a)); u = np.zeros(len(a)); lv = L10(np.maximum(o["V"], 1)); s2 = (o["eV"] / np.maximum(o["V"], 1) / math.log(10)) ** 2 + own ** 2; e = lv[a, l] - speed(o["st"][a, l] * 10 ** U[:, None], o["gs"][a, l], o["r"][a, l], a0, f)
    if not weigh: return e[len(U) // 2], u
    c = np.stack([(np.where(o["i"], (lv - speed(o["st"] * 10 ** v, o["gs"], o["r"], a0, f)) ** 2 / s2, 0)).sum(1) for v in U]) + (0 if prior is None else (U[:, None] / prior) ** 2); w = np.exp(-0.5 * (c - c.min(0))); w /= w.sum(0); return (w * e).sum(0), (w * U[:, None]).sum(0)
def slope(y, o, w=None, cols=(), step=0.5, need=5):
    """robust slope(s) with an own level per mass step and one slope with mass"""
    X = [o["x"], *cols]; mb = o["mb"]; j = np.floor((mb - 9) / step).astype(int); j -= j.min(); k = np.bincount(j)[j] >= need; j = j[k]; Y = y[k]; X = np.stack([c[k] for c in X] + [mb[k]], 1); w0 = np.ones(len(Y)) if w is None else w[k]; q = w0.copy(); p = 0
    for _ in range(30):
        c = np.maximum(np.bincount(j, q), 1e-12); d = lambda v: v - (np.bincount(j, q * v) / c)[j]; B = np.stack([d(v) for v in X.T], 1); yy = d(Y); new = np.linalg.solve((B.T * q) @ B, (B.T * q) @ yy); r = yy - B @ new; s = 1.4826 * np.median(abs(r)); q = w0 * np.minimum(1, 1.5 * s / np.maximum(abs(r), 1e-9))
        if np.abs(new - p).max() < 1e-6: break
        p = new
    return new[:-1]
def weight(Y, o, w=None):
    """the gas weight f at which the edge no longer goes with gas share"""
    b = np.array([slope(y, o, w)[0] for y in Y]); k = np.where(np.diff(np.sign(b)) != 0)[0]
    if not len(k): return F[-1] if b[-1] > 0 else F[0]
    k = k[np.argmin(abs(F[k] - 0.5))]; return F[k] + (F[k + 1] - F[k]) * b[k] / (b[k] - b[k + 1])
def draws(n, rng, M): return [np.bincount(rng.integers(0, n, n), minlength=n).astype(float) for _ in range(M)]
def fake(G, rng, a0, truth="law", lean=0.0, size=0.0, warp=0.03):
    """made-up galaxies on the real rings. The true star mass is the listed one times (gas share)^-lean. Then errors as in what is seen: star mass 0.15 (SPARC 0.10), gas 0.05, distance 0.07 (0.05), star size 0.08 (0), tilt 0.03, each ring 0.03 and its own error, a slow drift from inside to edge"""
    o = []
    for g in G:
        sp = g["src"] == "SPARC"; es, eg, d, er, ti, wa = rng.normal(size=6) * ((0.10, 0.05, 0.05, 0.0, 0.03, warp) if sp else (0.15, 0.05, 0.07, 0.08, 0.03, warp)); er += size * g["x"]; r = g["r"]; Ms = g["Ms"] * 10 ** (-lean * g["x"]); st = g["st"] * 10 ** (-lean * g["x"])
        if er and not sp: st = P.exp_v2(r, Ms, g["Rd"] * 10 ** er)
        if truth in ("law", "gas0"): v = speed(st, g["gs"], r, a0, 1.0 if truth == "law" else 0.0)
        else: b = st + g["gs"]; v = D.fore(dict(r=r, Ms=np.full(len(r), Ms), Mg=np.full(len(r), g["Mg"]), st=np.where(b > 1, st, 1.0), gs=np.where(b > 1, g["gs"], 0.0)), truth, a0)
        t = np.clip((r / r[-1] - 0.25) / 0.75, 0, 1); V = 10 ** (v + ti + wa * t + np.hypot(0.03, 0.434 * g["eV"] / g["V"]) * rng.normal(size=len(r))); Ml, Mg = g["Ms"] * 10 ** (es + 2 * d), g["Mg"] * 10 ** (eg + 2 * d); mb = L10(Ml + Mg)
        o.append(dict(g, r=r * 10 ** d, V=V, eV=g["eV"] * V / g["V"], st=g["st"] * 10 ** (es + d), gs=g["gs"] * 10 ** (eg + d), Ms=Ml, Mg=Mg, mb=mb, x=L10(Mg / Ml) - A.mid(np.clip(mb, 8.5, 11.5))))
    return o
def sample(which): return E.prep(E.sparc()) if which == "sparc" else E.prep((lambda T: E.apertif(T) + E.wallaby(T))(E.atlas()))
TRUTH = dict(law=("law", {}), stars_wrong=("law", dict(lean=0.35)), sizes_wrong=("law", dict(size=0.10)), moster=("moster", {}), lensing=("lensing", {}), gas0=("gas0", {}))
def measure(q, a0, f=1.0, w=None, how=None):
    """slope of the edge miss, the same beside star size"""
    how = how or {}; y, u = edge(q, a0, f, own=how.get("own", 0.03), prior=how.get("prior")); return y, u
def rows_of(G, k):
    """the galaxies and settings of each row"""
    far = lambda g: np.arange(len(g["r"])); S_ = {}
    if k == 1: G = [dict(g, i=(g["r"] <= 0.5 * g["r"][-1])) for g in G]
    if k == 2: G = [dict(g, i=E.pick(g["r"], g["Rd"], "1to3")) for g in G]
    if k == 3: G = [dict(g, i=g["i"] & (far(g) > np.argmax(g["i"]))) for g in G]
    if k == 4: G = [dict(g, **{c: g[c][:-1] for c in ("r", "V", "eV", "st", "gs", "i")}) for g in G if len(g["r"]) > 3]
    if k == 5: S_["prior"] = 0.2
    if k in (6, 7): G = [g for g in G if (g["mb"] >= 10.25) == (k == 6)]
    if k == 8: S_["step"] = 0.25
    if k == 9: S_["own_x"] = True
    if k == 10: G = [g for g in G if g["i"].sum() >= 3]
    if k == 11: S_["cut_u"] = 0.5
    return [g for g in G if g["i"].any()], S_
def go(o, a0, S_, f=1.0):
    """edge miss, star factor, the table that goes into the fit, and which galaxies stay"""
    y, u = edge(o, a0, f, prior=S_.get("prior"), own=S_.get("own", 0.03)); keep = np.ones(len(y), bool)
    if "cut_u" in S_: keep = abs(edge(o, a0, 1.0)[1]) < S_["cut_u"]
    if "own_x" in S_: ms = L10(o["Ms"]) + edge(o, a0, 1.0)[1]; mb = L10(10 ** ms + o["Mg"]); o = dict(o, mb=mb, x=L10(o["Mg"]) - ms - A.mid(np.clip(mb, 8.5, 11.5))); keep &= mb >= 9
    return y[keep], u[keep], {k: (v[keep] if isinstance(v, np.ndarray) else v) for k, v in o.items()}
def fit(o, a0, S_, w=None, y=None, q=None):
    if y is None: y, u, q = go(o, a0, S_)
    t = S_.get("step", 0.5); return slope(y, q, w, step=t)[0], slope(y, q, w, (L10(q["Rd"]),), step=t)[0]
def shifted(G, s):
    if s == "gas": return [dict(g, Mg=g["Mg"] * 10 ** 0.04, gs=g["gs"] * 10 ** 0.04) for g in G]
    if s == "size": return [g if g["src"] == "SPARC" else dict(g, st=P.exp_v2(g["r"], g["Ms"], g["Rd"] * 10 ** 0.05)) for g in G]
    if s == "distance": return [dict(g, r=g["r"] * 10 ** 0.03, st=g["st"] * 10 ** 0.03, gs=g["gs"] * 10 ** 0.03) for g in G]
    if s == "gradient": return [dict(g, st=np.r_[g["st"][:-1], g["st"][-1] * 10 ** -0.10]) for g in G]
    return G
def result(G, ft, S_, rng, M=40, B=300):
    a0 = A0[ft]; o = pack(G); y, u, q = go(o, a0, S_); Y = [go(o, a0, S_, f)[0] for f in F]; b = np.array(fit(o, a0, S_, None, y, q)); W = draws(len(y), rng, B); wk = lambda w: weight(Y, q, w); R = np.array([(*fit(o, a0, S_, w, y, q), wk(w)) for w in W]); sd = R.std(0); f = wk(None)
    mock = lambda **k: np.mean([fit(pack(fake(G, rng, a0, "law", **k)), a0, S_) for _ in range(M)], 0); m0 = mock(); sh = {"false trend, sizes wrong": mock(size=0.10) - m0}; fs = {}
    for s in ("gas", "size", "distance", "gradient", "ring error"):
        T = dict(S_, own=0.05) if s == "ring error" else S_; p = pack(shifted(G, s)); yy, _, qq = go(p, a0, T); sh[s] = np.array(fit(p, a0, T, None, yy, qq)) - b; fs[s] = weight([go(p, a0, T, v)[0] for v in F], qq) - f
    e = np.sqrt(sd[:2] ** 2 + sum(np.asarray(v) ** 2 for v in sh.values())); ef = math.sqrt(sd[2] ** 2 + sum(v * v for v in fs.values()))
    return dict(n=len(y), b=b[0] - m0[0], e=e[0], chance=sd[0], bs=b[1] - m0[1], es=e[1], false=m0.tolist(), f=float(f), ef=ef, f_chance=sd[2], shifts={k: float(v[0]) for k, v in sh.items()}, fshifts={k: float(v) for k, v in fs.items()}, level=float(np.median(y)), spread=float(1.4826 * np.median(abs(y - np.median(y)))), star=np.percentile(u, (16, 50, 84)).tolist(), star_slope=float(slope(u, q)[0]))
def join(a, b):
    o = {}
    for v, e in (("b", "e"), ("bs", "es"), ("f", "ef")): w = np.array([a[e] ** -2, b[e] ** -2]); o[v] = float((w @ [a[v], b[v]]) / w.sum()); o[e] = float(w.sum() ** -0.5)
    return o
def halo(which): return json.load(open(os.path.join(HERE, "swi1_halo.json")))[which]
def word1(o, h): return "STAR MASSES DO NOT SAVE THE LAW" if o["b"] <= -3 * o["e"] and o["bs"] <= -2 * o["es"] else "STAR MASSES COULD SAVE THE LAW" if abs(o["b"]) <= 2 * o["e"] and o["b"] - h > 2 * o["e"] else "CANNOT TELL"
def word2(o): z, u = abs(o["f"]) <= 2 * o["ef"], abs(1 - o["f"]) <= 2 * o["ef"]; return "CANNOT TELL" if z and u else "THE EXTRA PULL DOES NOT COUNT THE GAS" if z else "COUNTS ALL OF IT" if u else "COUNTS PART OF IT"
def lane(R, ok=True):
    """words of both samples and joined"""
    j = join(R["sparc"], R["fresh"]); h = {k: halo(k) for k in ("sparc", "fresh")}; hj = np.mean(list(h.values())); w = word1(j, hj)
    if w.startswith("STAR MASSES DO NOT") and any(R[k]["b"] > -1.5 * R[k]["e"] for k in h): w = "CANNOT TELL"
    return j, (w if ok else "CANNOT TELL"), word2(j), {k: (word1(R[k], h[k]), word2(R[k])) for k in h}
def show(k, r): return f"{k:6s} n {r['n']:3d}: b {r['b']:+.3f} +- {r['e']:.3f} (chance {r['chance']:.3f}; {r['b'] / r['e']:+.1f}), beside size {r['bs']:+.3f} +- {r['es']:.3f} ({r['bs'] / r['es']:+.1f}), false trend taken off {r['false'][0]:+.3f} | f {r['f']:+.2f} +- {r['ef']:.2f} | level {r['level']:+.3f}, spread {r['spread']:.3f}; star factor {r['star'][1]:+.2f} ({r['star'][0]:+.2f} to {r['star'][2]:+.2f}), slope with gas share {r['star_slope']:+.2f}"
def frozen():
    q = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip(); assert q("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md") and not q("status", "--porcelain", "--", "FROZEN_CRITERIA.md"), "the criteria are not committed: nothing is run"
TAIL = "Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."
if __name__ == "__main__" and sys.argv[1:2] == ["check"]:
    w = sys.argv[2]; G = sample(w); rng = np.random.default_rng(4401 + len(w)); a0 = A0["canonical"]; ok = {}; base = np.mean([fit(pack(fake(G, rng, a0)), a0, {})[0] for _ in range(40)]); Hs = []
    for lab in TRUTH:
        t, k = TRUTH[lab]; R = []
        for _ in range(40): q = pack(fake(G, rng, a0, t, **k)); y, u = edge(q, a0); R.append((slope(edge(q, a0, weigh=False)[0], q)[0], slope(y, q)[0] - base, weight([edge(q, a0, f)[0] for f in F], q)))
        m, s = np.mean(R, 0), np.std(R, 0); g = {"law": abs(m[1]) < 0.010, "stars_wrong": m[0] <= -0.04 and abs(m[1]) < 0.015, "gas0": m[1] <= -0.045 and abs(m[2]) <= 0.15}.get(lab); ok[lab] = g; Hs += [m[1]] if lab in ("moster", "lensing") else []
        print(f"control [{w}] truth {lab:12s}: listed stars {m[0]:+.3f}, weighed inside {m[1]:+.3f} (one sample scatters by {s[1]:.3f}), f {m[2]:+.2f} +- {s[2]:.2f} {'' if g is None else 'PASSED' if g else 'FAILED'}", flush=True)
    json.dump(dict(ok={k: bool(v) for k, v in ok.items() if v is not None}, halo=float(np.mean(Hs))), open(os.path.join(HERE, f"swi1_check_{w}.json"), "w")); print(TAIL)
if __name__ == "__main__" and sys.argv[1:2] in (["run"], ["row"]):
    frozen(); w = sys.argv[2]; G0 = sample(w); C = json.load(open(os.path.join(HERE, f"swi1_check_{w}.json"))); print(f"[{w}] controls {C['ok']}")
    for k in ([0] if sys.argv[1] == "run" else [int(v) for v in sys.argv[3].split(",")]):
        G, S_ = rows_of(G0, k); R = {}
        for i, ft in enumerate(A0): R[ft] = result(G, ft, S_, np.random.default_rng(7000 + 10 * k + i)); print(f"[{ft:9s}] s{k} " + show(w, R[ft]), flush=True)
        if k == 0:
            for ft in A0: print(f"   [{ft}] shifts of b: " + ", ".join(f"{a} {b:+.3f}" for a, b in R[ft]["shifts"].items()) + " | of f: " + ", ".join(f"{a} {b:+.2f}" for a, b in R[ft]["fshifts"].items()))
        json.dump(R, open(os.path.join(HERE, f"swi1_{w}_s{k}.json"), "w"), default=float)
    print(TAIL)
if __name__ == "__main__" and sys.argv[1:2] == ["word"]:
    ld = lambda f: json.load(open(os.path.join(HERE, f))); C = {w: ld(f"swi1_check_{w}.json") for w in ("sparc", "fresh")}; json.dump({w: C[w]["halo"] for w in C}, open(os.path.join(HERE, "swi1_halo.json"), "w")); ok = all(all(c["ok"].values()) for c in C.values()); print("controls passed:", {w: C[w]["ok"] for w in C}, "| halos tied to star mass expect", {w: round(C[w]["halo"], 3) for w in C})
    for ft in A0:
        r = {k: lane({w: ld(f"swi1_{w}_s{k}.json")[ft] for w in C}, ok) for k in range(12)}; j, a, b, each = r[0]; d1, d2 = [f"s{k}" for k in r if r[k][1] != a], [f"s{k}" for k in r if r[k][2] != b]
        print(f"LANE WORD [{ft}]: {a}{', FRAGILE (' + ', '.join(d1) + ')' if d1 else ''} | {b}{', FRAGILE (' + ', '.join(d2) + ')' if d2 else ''}\n   joined b {j['b']:+.3f} +- {j['e']:.3f} ({j['b'] / j['e']:+.1f}), beside size {j['bs']:+.3f} +- {j['es']:.3f} ({j['bs'] / j['es']:+.1f}), f {j['f']:+.2f} +- {j['ef']:.2f}; alone: {each}")
        for k in range(1, 12): q = r[k][0]; print(f"   s{k:<2d} b {q['b']:+.3f} +- {q['e']:.3f} ({q['b'] / q['e']:+.1f}), beside size {q['bs']:+.3f} ({q['bs'] / q['es']:+.1f}), f {q['f']:+.2f} +- {q['ef']:.2f} | {r[k][1]} | {r[k][2]}")
    print(TAIL)
if __name__ == "__main__" and sys.argv[1:2] == ["mutate"]:
    frozen(); bad = 0
    for w in ("sparc", "fresh"):
        G = sample(w); o = pack(G); a0 = A0["canonical"]; y, u = edge(o, a0); rng = np.random.default_rng(66); k = np.argsort(o["mb"]); m0 = np.mean([fit(pack(fake(G, rng, a0)), a0, {})[0] for _ in range(20)]); real = slope(y, o)[0]; Z = []
        for _ in range(40):
            x = o["x"][k].copy()
            for a in range(0, len(k), 12): x[a:a + 12] = rng.permutation(x[a:a + 12])
            z = np.empty(len(k)); z[k] = x; Z.append(slope(y, dict(o, x=z))[0])
        s = np.std(Z); print(f"MUTATE [{w}]: slope {real - m0:+.3f} with its own gas shares; shuffled {np.mean(Z):+.3f} on the mean, one shuffle scatters by {s:.3f}; within 3 of zero in {np.mean(np.abs(Z) < 3 * s):.0%}"); bad |= abs(np.mean(Z)) > 3 * s
    print("the effect is gone with shuffled gas shares: exit 1 as intended" if not bad else "SHUFFLED SHARES STILL LEAN"); print(TAIL); sys.exit(2 if bad else 1)
if __name__ == "__main__" and sys.argv[1:2] == ["plan"]:
    w = sys.argv[2]; G = sample(w); rng = np.random.default_rng(91); a0 = A0["canonical"]; o = pack(G); M = 40
    print(f"[{w}] n {len(G)}, rings that weigh the stars {np.percentile(o['i'].sum(1), (16, 50, 84))}, stars' share of the ordinary pull there {np.round(np.percentile([np.median((g['st'] / np.maximum(g['st'] + g['gs'], 1))[g['i']]) for g in G], (16, 50, 84)), 2)}, at the edge {np.round(np.percentile([(g['st'] / max(g['st'][-1] + g['gs'][-1], 1))[-1] for g in G], (16, 50, 84)), 2)}; spread of gas share {o['x'].std():.2f}")
    for lab, (t, k) in TRUTH.items():
        R = []
        for _ in range(M):
            q = pack(fake(G, rng, a0, t, **k)); Y = [edge(q, a0, f)[0] for f in F]; y, u = edge(q, a0); size = L10(q["Rd"]); R.append((slope(edge(q, a0, weigh=False)[0], q)[0], slope(y, q)[0], slope(y, q, cols=(size,))[0], weight(Y, q), slope(u, q)[0], np.std(u), np.std(y)))
        m, s = np.mean(R, 0), np.std(R, 0); print(f"  truth {lab:12s}: edge with listed stars {m[0]:+.3f} +- {s[0]:.3f} | STARS WEIGHED INSIDE {m[1]:+.3f} +- {s[1]:.3f}, beside size {m[2]:+.3f} +- {s[2]:.3f} | gas weight f {m[3]:+.2f} +- {s[3]:.2f} | star factor's slope {m[4]:+.2f}, spread {m[5]:.2f}; spread of edge miss {m[6]:.3f}", flush=True)
