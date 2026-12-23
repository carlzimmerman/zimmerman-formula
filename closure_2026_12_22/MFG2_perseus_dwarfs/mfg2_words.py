#!/usr/bin/env python3
"""MFG2: the words of FROZEN_CRITERIA.md.
  python3 -B mfg2_words.py power [NSIM]           made-up samples from the real orbits: how often two worlds are told apart (errors: stand-in before opening, the table's with ERR=table after it)
  python3 -B mfg2_words.py plant WORLD [seed]     the whole chain on ONE made-up sample of a known world (L, E, H or S)
  python3 -B mfg2_words.py words                  the chain on mfg2_data.json (made by mfg2_open.py)
  MUTATE=1: the forecasts of dense and thin galaxies are exchanged in the analysis (not in the made-up data): the test must then lose its power. Outputs must go to files of their own.
Needs mfg2_radii.npz. kappa = 1/2 FITTED; footings never pooled. Adopts nothing."""
import json, os, sys
import numpy as np
import mfg2_fast
HERE = os.path.dirname(os.path.abspath(__file__)); Z = dict(np.load(os.environ.get("RADII", os.path.join(HERE, "mfg2_radii.npz")))); DATA = os.environ.get("DATA", os.path.join(HERE, "mfg2_data.json")); W, FT = "LEHS", tuple(os.environ.get("FOOT", "canonical alt").split()); MUT = "MUTATE" in os.environ
ALL = {g["id"]: g for g in json.load(open(os.path.join(HERE, "mfg2_sample_blind.json")))["galaxies"]}; S = [ALL[str(i)] for i in Z["ids"]]; n = len(S); ls = np.log(Z["SS"]); A = lambda k: np.array([g[k] for g in S], float)
lR, lM, N = np.log(A("Re") / 1.9), A("logM") * np.log(10), A("NGC"); light = A("logM") < 8; stand = 1.4 / np.sqrt(2 * np.maximum(0.42 * N, 3))
NQ = 181; QG = np.linspace(np.log(0.35), np.log(9), NQ); TAU = (0.1, 0.2, 0.3, 0.45, 0.65, 0.9); K = [np.exp(-0.5 * ((QG[:, None] - QG[None]) / x) ** 2) for x in TAU]; K = [k / k.sum(0) for k in K]
LO, HI = np.array([QG[0], -2, -1, -1]), np.array([QG[-1], 1.5, 1, 1]); lin = np.linspace; TH = np.array([(x, p, q, k) for x in lin(QG[0], QG[-1], 24) for p in lin(-2, 1.5, 8) for q in lin(-1, 1, 9) for k in lin(-1, 1, 7)])
dense = np.argsort(np.argsort(lM - 2 * lR)); swap = np.argsort(lM - 2 * lR)[::-1][dense]                                 # MUTATE: the densest galaxy gets the forecast of the thinnest, and so on
def forecast(w, foot, var, analysis=True):
    """ln(radius / effective radius) on the fine list of start sizes, [galaxy, start]"""
    k = f"{w}_{foot}_{var}"; Y = Z[k if k in Z else f"{w}_{foot}_base"]; Y = Y[swap] if MUT and analysis else Y; return np.array([np.interp(QG, ls[np.isfinite(y)], y[np.isfinite(y)]) for y in Y])                # a start so wide that no cluster is left keeps the last radius that exists
class Fit:
    """one selection of galaxies, one break of the start rule, one or two scatters"""
    def __init__(s, y, err, sel=None, brk=8.0, two=False):
        s.sel = np.arange(n) if sel is None else np.asarray(sel); s.y, s.err = y[s.sel], err[s.sel]; s.n = len(s.sel); m = lM[s.sel]; s.X = np.stack([np.ones(s.n), lR[s.sel], m - np.log(3e8), np.minimum(m - brk * np.log(10), 0)]); s.off = np.arange(s.n) * NQ; s.two = two; s.lt = light[s.sel]; s.flat = s.at(TH)
        l, h = lR[s.sel], m - m.mean(); s.Q = np.stack([np.ones(s.n), l, h, l * l, h * h, l * h], 1)
    def at(s, Th): return np.rint((np.clip(Th @ s.X, QG[0], QG[-1]) - QG[0]) / (QG[1] - QG[0])).astype(np.int32) + s.off
    def terms(s, P, y=None): E = np.exp(-0.5 * (((s.y if y is None else y)[:, None] - P[s.sel]) / s.err[:, None]) ** 2) / s.err[:, None] + 1e-12; return np.stack([-2 * np.log(E @ k) for k in K])
    def val(s, T, flat):
        """best over the scatter(s) for every rule: value, index of the scatter (of the light ones too)"""
        if not s.two: v = np.stack([t.ravel()[flat].sum(1) for t in T]); k = v.argmin(0); return v[k, np.arange(len(flat))], k, k
        a, b = (np.stack([t.ravel()[flat[:, q]].sum(1) for t in T]) for q in (s.lt, ~s.lt)); i, j = a.argmin(0), b.argmin(0); r = np.arange(len(flat)); return a[i, r] + b[j, r], j, i
    def best(s, T):
        """whole grid, then the five best places refined by halving steps: value, rule, scatter (in C, mfg2_fast.c; PYFIT=1: the same in Python)"""
        if "PYFIT" not in os.environ: return mfg2_fast.fit(T, s.X, TH, s.lt, s.two, QG[0], QG[1] - QG[0], LO, HI)
        m, k, kl = s.val(T, s.flat); o = np.argsort(m)[:40]; keep = [o[0]]; top = (m[o[0]], TH[o[0]], k[o[0]], kl[o[0]])
        for q in o[1:]:
            if len(keep) < 5 and all(abs(TH[q] - TH[z]).max() > 0.3 for z in keep): keep.append(q)
        for q in keep:
            th, w, st, kk, kj = TH[q].copy(), m[q], np.array([0.08, 0.25, 0.12, 0.15]), k[q], kl[q]
            for _ in range(24):
                C = np.clip(np.array([th + u * st * (np.arange(4) == z) for z in range(4) for u in (-1, 1)] + [th + u * st * np.array([1, 0, v, 0]) for u in (-1, 1) for v in (-1, 1)] + [th + u * st * np.array([0, 0, v, 1]) for u in (-1, 1) for v in (-1, 1)]), LO, HI); v, a, b = s.val(T, s.at(C)); g = int(v.argmin())
                if v[g] < w - 1e-3: th, w, kk, kj = C[g], v[g], a[g], b[g]
                else: st = st / 2
                if st[0] < 0.01: break
            if w < top[0]: top = (w, th, kk, kj)
        return top
    def surface(s, y=None):
        """smooth surface without physics: quadratic in ln mass and ln size, 6 numbers and a scatter"""
        y = s.y if y is None else y; b = 1e9
        for x in np.linspace(0, 1.2, 25): v = s.err ** 2 + x * x; q = s.Q / np.sqrt(v)[:, None]; c = np.linalg.lstsq(q, y / np.sqrt(v), rcond=None)[0]; b = min(b, float(((y - s.Q @ c) ** 2 / v + np.log(v)).sum()))
        return b
    def made(s, P, top, rng): t = np.where(s.lt, TAU[top[3]], TAU[top[2]]); q = np.clip(top[1] @ s.X + t * rng.normal(size=s.n), QG[0], QG[-1]); return np.array([np.interp(a, QG, p) for a, p in zip(q, P[s.sel])]) + s.err * rng.normal(size=s.n)
    def redraw(s, Ts, tops, nr, rng):
        """best values of every world in nr redraws of whole galaxies, over the grid and a cloud round each world's best place"""
        C = rng.multinomial(s.n, np.ones(s.n) / s.n, size=nr).T.astype(np.float32); out = []
        for T, top in zip(Ts, tops):
            Th = np.clip(np.concatenate([top[1][None], top[1] + rng.normal(size=(2500, 4)) * np.array([0.12, 0.35, 0.2, 0.25])]), LO, HI); f = np.concatenate([s.flat, s.at(Th)]); b = np.full(nr, 1e9)
            if s.two:
                H = [np.stack([t.ravel()[f[:, q]] for t in T]).astype(np.float32) for q in (s.lt, ~s.lt)]; b = np.concatenate([((H[0] @ C[s.lt][:, i:i + 100]).min(0) + (H[1] @ C[~s.lt][:, i:i + 100]).min(0)).min(0) for i in range(0, nr, 100)])
            else:
                for t in T: M = t.ravel()[f].astype(np.float32); b = np.minimum(b, np.concatenate([(M @ C[:, i:i + 250]).min(0) for i in range(0, nr, 250)]))
            out.append(b)
        return np.array(out)
PAIRS = [("L", "H"), ("L", "S"), ("E", "H"), ("E", "S")]
def pair_word(D, same): return "CANNOT TELL" if abs(D) < 6 else ("PREFERRED" if same >= 0.95 else "LEANS")
def words(y, err, foot, var="base", ns=300, nr=1000, seed=5, only=None, on=W, **kw):
    F = Fit(y, err, **kw); P = [forecast(w, foot, var if w in on else "base") for w in W]; Ts = [F.terms(p) for p in P]; B = [F.best(t) for t in Ts]; sf = F.surface(); R = F.redraw(Ts, B, nr, np.random.default_rng([seed, 1])); out = dict(world={}, pair={}, B=B, Ts=Ts, F=F)
    if only is None:
        for a, w in enumerate(W):
            rng = np.random.default_rng([seed, 2, a]); f0 = B[a][0] - sf; f = []
            for _ in range(ns): q = F.made(P[a], B[a], rng); f.append(F.best(F.terms(P[a], q))[0] - F.surface(q))
            p = (1 + sum(x >= f0 for x in f)) / (1 + ns); st = np.exp(np.median((B[a][1] @ F.X)[F.lt])) if F.lt.any() else np.nan; out["world"][w] = ("HOLDS" if p >= 0.05 else "STRAINED" if p >= 0.0027 else "FAILS") + (" NEEDS FAR STARTS" if st > 4 else ""), p, st, f0
    for a, b in (PAIRS if only is None else [only]):
        i, j = W.index(a), W.index(b); D = B[j][0] - B[i][0]; d = R[j] - R[i]; same = float(np.mean(d * np.sign(D) > 0)); w = pair_word(D, same); out["pair"][a + b] = ((a if D > 0 else b) + " " + w if w != "CANNOT TELL" else w), D, same
    out["all"] = {a + b: B[j][0] - B[i][0] for i, a in enumerate(W) for j, b in enumerate(W) if i < j}; return out
INFO = "(apart in all four)"                                                                                             # printed only: the criteria name L and E; the first run after the opening had all four (DEPARTURES.md D12)
def show(o): return " | ".join(f"{w}: {v[0]} (p {v[1]:.3f})" for w, v in o["world"].items()) + (" || " if o["world"] else "") + " | ".join(f"{k[0]} against {k[1]}: {v[0]} ({v[1]:+.1f}, {v[2]:.2f})" for k, v in o["pair"].items())
def chain(y, err, foot, quick=False):
    base = words(y, err, foot, ns=200 if quick else 1000); print(f"\n== {foot} ==\nMAIN  " + show(base)); print("      all six differences D (first world ahead if positive):", {k: round(v, 1) for k, v in base["all"].items()})
    for w, b in zip(W, base["B"]): print(f"      {w}: best start {np.exp(b[1][0]):.2f} R_e at 1.9 kpc and 3e8 Msun, powers: radius {b[1][1]:+.2f}, mass {b[1][2]:+.2f}, extra below 1e8 {b[1][3]:+.2f}, scatter {TAU[b[2]]}; median start of the light galaxies {base['world'][w][2]:.2f} R_e; misfit against a smooth surface {base['world'][w][3]:+.1f}")
    b = base["B"][0]; q = np.clip(b[1] @ base["F"].X, QG[0], QG[-1]); sh = np.array([np.interp(a, QG, p) for a, p in zip(q, forecast("L", foot, "base"))]) - q; X = np.stack([np.ones(n), lR, lM, sh], 1); wt = 1 / np.sqrt(err ** 2 + 0.3 ** 2); c, *_ = np.linalg.lstsq(X * wt[:, None], y * wt, rcond=None); r = (y - X @ c) * wt; Cv = np.linalg.inv((X * wt[:, None]).T @ (X * wt[:, None])) * (r @ r) / (n - 4); print(f"      information: slope of ln(R_GC/R_e) on L's shrinking at fixed mass and size {c[3]:+.2f} +- {np.sqrt(Cv[3, 3]):.2f} (1 = as L says, 0 = nothing sinks)")
    if quick: return base, set()
    m = 2 * np.log10(2); V = [(v, dict(var=v)) for v in ("fr0.67", "fr1.5", "age8", "bright", "faint")] + [("apart in L and E", dict(var="apart", on="LE")), (INFO, dict(var="apart"))] + [(v, dict(var=v)) for v in ("pair", "cut", "tide", "half")] + [("m2", dict(var="m2", brk=8 - np.log10(2))), ("m0.5", dict(var="m0.5", brk=8 + np.log10(2))), ("break at 6e7", dict(brk=np.log10(6e7))), ("break at 2e8", dict(brk=np.log10(2e8))), ("own scatter of the light", dict(two=True)), ("N 15 or more", dict(sel=np.where(N >= 15)[0])), ("flag 0", dict(sel=np.where(A("flag") == 0)[0])), ("without the two named", dict(sel=[i for i, g in enumerate(S) if g["id"] not in ("EDwC-0403", "EDwC-0791")]))]
    ch = {}; key = lambda o: {**{w: v[0] for w, v in o["world"].items()}, **{k: v[0] for k, v in o["pair"].items()}}; k0 = key(base)
    for nm, kw in V:
        if "var" in kw and not any(f"{w}_{foot}_{kw['var']}" in Z for w in W): print(f"  {nm:26s}NOT YET COMPUTED: no row, not counted for FRAGILE"); continue
        o = words(y, err, foot, **kw); print(f"  {nm:26s}" + show(o), flush=True)
        for k, v in key(o).items():
            if v != k0[k] and nm != INFO: ch.setdefault(k, []).append(nm)
    for a, b in PAIRS:                                                                                                   # without the five galaxies that weigh most in D
        i, j = W.index(a), W.index(b); F = base["F"]; one = lambda t, B: t[B[2]].ravel()[F.at(B[1][None])[0]]; d = one(base["Ts"][j], base["B"][j]) - one(base["Ts"][i], base["B"][i]); s = np.sign(base["pair"][a + b][1]); drop = np.argsort(-d * s)[:5]; o = words(y, err, foot, only=(a, b), sel=[q for q in range(n) if q not in drop]); print(f"  without {', '.join(S[q]['id'][5:] for q in drop)}: " + show(o), flush=True)
        if o["pair"][a + b][0] != k0[a + b]: ch.setdefault(a + b, []).append("without the five heaviest")
    print("WORDS", foot, " | ".join(f"{k if len(k) == 1 else k[0] + ' against ' + k[1]}: {v}" + (f" [FRAGILE: {', '.join(ch[k])}]" if k in ch else "") for k, v in k0.items())); return base, ch
def errors():
    if os.environ.get("ERR") != "table": return np.sqrt(stand ** 2 + 0.15 ** 2)
    d = json.load(open(DATA)); return np.array([np.hypot(0.5 * (d["R"][g["id"]][1] + d["R"][g["id"]][2]) / d["R"][g["id"]][0], 0.15) for g in S])
lB = np.minimum(lM - 8 * np.log(10), 0); RULES = [("1.6 effective radii in every galaxy", np.log(1.6) + 0 * lR), ("3 kpc in every galaxy", np.log(3.0 / 1.9) - lR), ("1.6 effective radii, falling as the root of the mass below 1e8 Msun", np.log(1.6) + 0.5 * lB)]
def sample(w, foot, q0, err, rng, own=0.3): P = forecast(w, foot, "base", False); q = np.clip(q0 + own * rng.normal(size=n), QG[0], QG[-1]); return np.array([np.interp(a, QG, p) for a, p in zip(q, P)]) + err * rng.normal(size=n)
def counts():
    """selection check: clusters inside 1.5 R_e (Marleau et al.) against all (Saifollahi et al.), 105 galaxies with or without a radius"""
    d = json.load(open(DATA))["counts"]; ids = [str(i) for i in Z["ids105"]]; g = [ALL[i] for i in ids]; a = lambda k: np.array([q[k] for q in g], float); lr, lm = np.log(a("Re") / 1.9), a("logM") * np.log(10); X = np.stack([np.ones(len(g)), lr, lm - np.log(3e8), np.minimum(lm - 8 * np.log(10), 0)]); y = np.array([d[i][0] for i in ids], float); e = np.maximum(np.array([d[i][1] for i in ids], float), 1); Nt, eN = a("NGC"), a("eNGC"); r = np.arange(len(g))
    for foot in FT:
        b = []
        for w in W:
            P = np.array([np.interp(QG, ls, q) for q in Z[f"{w}_{foot}_share"]]); u0 = P[r, np.rint((np.clip(TH @ X, QG[0], QG[-1]) - QG[0]) / (QG[1] - QG[0])).astype(int)]; m = 1e9
            for c in np.geomspace(0.4, 1.6, 15): u = c * u0 * Nt; v = e ** 2 + (c * u0 * eN) ** 2 + (0.25 * u) ** 2; m = min(m, float(((y - u) ** 2 / v + np.log(v)).sum(1).min()))
            b.append(m)
        print(f"selection check, {foot}, {len(g)} galaxies: D", {p + q: round(b[W.index(q)] - b[W.index(p)], 1) for p, q in PAIRS}, "| median ratio inside 1.5 R_e over all: with a radius %.2f, without %.2f" % (np.median((y / Nt)[a("radius") == 1]), np.median((y / Nt)[a("radius") == 0])))
if __name__ == "__main__":
    m = sys.argv[1]; print("MFG2", m, "| MUTATED: forecasts of dense and thin galaxies exchanged" if MUT else "", "| settings", {w: json.loads(str(Z[f"{w}_canonical_base_settings"])).get("C") for w in W if f"{w}_canonical_base_settings" in Z})
    if m == "power":
        ns = int(sys.argv[2]) if len(sys.argv) > 2 else 60; err = errors(); print(f"{n} galaxies, median error {np.median(err):.2f} ({os.environ.get('ERR', 'stand-in')}), {ns} made-up samples a row, start sizes scatter by 0.3"); F = Fit(np.zeros(n), err)
        for b, foot in enumerate(FT):
            for r, (nm, q0) in enumerate(RULES):
                print(f"\n{foot}, true start: {nm}"); P = [forecast(w, foot, "base") for w in W]
                for a, w in enumerate(W):
                    D = np.array([[F.best(F.terms(p, y))[0] for p in P] for y in (sample(w, foot, q0, err, np.random.default_rng([31, b, r, a, t])) for t in range(ns))]); print(f"  truth {w}: ", " | ".join(f"over {W[c]} {np.median(D[:, c] - D[:, a]):+6.1f}, told apart {np.mean(D[:, c] - D[:, a] >= 6):.2f}, wrong {np.mean(D[:, c] - D[:, a] <= -6):.2f}" for c in range(4) if c != a), flush=True)
    elif m == "plant":
        err = errors()
        for foot in FT: chain(sample(sys.argv[2], foot, RULES[1][1], err, np.random.default_rng([77, int(sys.argv[3]) if len(sys.argv) > 3 else 0])), err, foot, quick=True)
    else:
        d = json.load(open(DATA)); y = np.array([np.log(d["R"][g["id"]][0] / g["Re"]) for g in S]); os.environ["ERR"] = "table"; err = errors(); print(f"{n} galaxies, median R_GC / R_e {np.exp(np.median(y)):.2f}, light ones {np.exp(np.median(y[light])):.2f}, others {np.exp(np.median(y[~light])):.2f}; median error {np.median(err):.2f}, light ones {np.median(err[light]):.2f}")
        for foot in FT: chain(y, err, foot)
        counts()
