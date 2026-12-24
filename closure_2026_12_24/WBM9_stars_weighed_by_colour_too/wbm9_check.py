#!/usr/bin/env python3
"""WBM9, checks on made-up pairs (rules: FROZEN_CRITERIA.md section 6). No real speed is read.
  nice -n 10 python3 -B wbm9_check.py plant 48     engine skies with a planted mass error  -> _external_data/wbm9/plant.npz
  nice -n 10 python3 -B wbm9_check.py run          C1 to C5                                -> wbm9_check.json"""
import sys; sys.dont_write_bytecode = True
import json, os, time
import numpy as np
from wbm9_lib import Lane, FOOTS, SAM, OUT, HERE, W, share, word, A0, CUT
PLANT = (1.0, .4)


def engine(L, name, n, deltas, gravs, samples="UR", k0=0):
    """deltas[g][s]: ln(true mass / reported mass); g a label such as 'N' or 'N_alt'; the engine of WBM2 with WBM3's orbit sizes, WBM5's settings."""
    import wbm5_sky as E5
    X = E5.X; X.setup(os.path.join(OUT, "..", "wbm_shared"), samples); X.GL["J"] = json.load(open(os.path.join(HERE, "..", "..", "closure_2026_12_23", "WBM2_every_repair_at_once", "wbm2_shapes.json"))); D = {}; t = time.time(); base = {s: dict(X.GL[s]["c"]) for s in samples}
    for g in gravs:
        for s in samples:
            c = dict(base[s]); q = np.exp(deltas[g][s]); c["M1_msun"], c["M2_msun"] = c["M1_msun"] * q, c["M2_msun"] * q; X.GL[s]["c"] = c; V = []; left = 0
            for k in range(n):
                X.CASES["_"] = {}; at, v = X.corners("_", s, k0 + k, X.GL["J"]); o = X.made(s, k0 + k, X.alpha_of(c["sep_kAU"], v, at), "N" if g[0] == "N" else g, size="measured"); assert np.isfinite(o["vt"]).all(); V.append(o["vt"].astype(np.float16)); left = max(left, o["left"])
            D[s + "|" + g] = np.array(V); X.GL[s]["c"] = base[s]; print(name, s, g, n, "skies, never passed", left, "%.0f s" % (time.time() - t), flush=True)
    np.savez(os.path.join(OUT, name + ".npz"), **D)


# ------------------------------------------------------------------ planted hidden companions
def library(L, seed=3, n=2_000_000):
    """mock photometry: main-sequence stars on the middle line with colour scatter, a share with a companion (mass ratio even in 0.02 to 1). Returns, for given (MG, x), a draw of (companion?, ln mass excess)."""
    rng = np.random.default_rng(seed); P = L.P; mg = np.concatenate([P[s][k] for s in "UR" for k in ("MGb", "MGf")]); xs = np.concatenate([P[s][k] for s in "UR" for k in ("xb", "xf")]); g = rng.choice(mg, n) + rng.normal(0, .1, n); tm, tc = L.track; sl = np.polyfit(tm[-40:], tc[-40:], 1)[0]; col = lambda m: np.interp(m, tm, tc) + np.maximum(m - tm[-1], 0) * max(sl, 0)
    bp = lambda c: .32 * c + .08 * c * c; has = rng.random(n) < .5; q = rng.uniform(.02, 1, n); m1 = W.wbp.mass_of_MG(g); xg = np.linspace(-3.2, .99, 5000); gg = 4.887 - 5.693 * xg + .4164 * xg ** 2 + .9611 * xg ** 3; lo = xg < -1.46; gg[lo] = gg[~lo][0] + (xg[~lo][0] - xg[lo]) * 5.0; g2 = np.interp(np.log(q * m1), xg, gg)
    wid = 1.4826 * np.median(abs(xs - np.median(xs))); c1 = col(g) + rng.normal(0, .8 * wid, n); c2 = col(g2); f = lambda m1_, m2_: -2.5 * np.log10(10 ** (-.4 * m1_) + 10 ** (-.4 * m2_))
    G = np.where(has, f(g, g2), g); B = np.where(has, f(g + bp(c1), g2 + bp(c2)), g + bp(c1)); R = np.where(has, f(g + bp(c1) - c1, g2 + bp(c2) - c2), g + bp(c1) - c1); x = B - R - np.interp(G, tm, tc); ex = np.where(has, np.log(m1 * (1 + q) / W.wbp.mass_of_MG(G)), 0)
    ge, xe = np.arange(1, 11.6, .5), np.r_[-9, np.arange(-.1, .31, .025), 9]; cell = np.digitize(G, ge) * 100 + np.digitize(x, xe); o = np.argsort(cell); cs = cell[o]
    return dict(cell=lambda G_, x_: np.digitize(G_, ge) * 100 + np.digitize(x_, xe), cs=cs, o=o, has=has, ex=ex)


def companions(L, lib, s, rng, total=.179):
    """for every pair: does a star hide a companion, and the pair's ln mass excess. The library's prior (0.5) is weighed down so that `total` of all pairs hide one."""
    p = L.P[s]; n = len(p["M"]); PR, EX = [], []
    for k in "bf":
        c = lib["cell"](p["MG" + k], p["x" + k]); i0, i1 = np.searchsorted(lib["cs"], c, "left"), np.searchsorted(lib["cs"], c, "right"); bad = i1 <= i0; j = lib["o"][np.where(bad, 0, i0 + (rng.random(n) * np.maximum(i1 - i0, 1)).astype(int))]; pr = np.array(cellshare(lib, c)); PR.append(np.where(bad, .5, pr)); EX.append(j)
    lo, hi = 1e-4, 50.0
    f = lambda a: [x * a / (x * a + 1 - x) for x in PR]
    for _ in range(60):
        a = np.sqrt(lo * hi); q = f(a); t = np.mean(1 - (1 - q[0]) * (1 - q[1])); lo, hi = (a, hi) if t < total else (lo, a)
    q = f(a); u = rng.random(n); hb = u < q[0]; hf = ~hb & (rng.random(n) < q[1] / np.maximum(1 - q[0] * 0, 1e-9)); d = np.zeros(n)
    for h, k, w in ((hb, "b", "wb"), (hf, "f", "wf")):
        c = lib["cell"](p["MG" + k], p["x" + k]); i = np.flatnonzero(h); e = np.array([draw_ex(lib, c[r], rng) for r in i]); d[i] = np.log(1 + p[w][i] * np.expm1(e))
    return hb | hf, d


_cs = {}


def cellshare(lib, c):
    if not _cs:
        u, i, m = np.unique(lib["cs"], return_index=True, return_counts=True); h = np.add.reduceat(lib["has"][lib["o"]].astype(float), i) / m; _cs.update(zip(u.tolist(), h.tolist()))
    return [_cs.get(int(x), .5) for x in c]


def draw_ex(lib, c, rng):
    """a companion's mass excess for a star of this cell (tries until a library star with a companion comes up)."""
    a, b = np.searchsorted(lib["cs"], [c, c + 1])
    for _ in range(200):
        if b <= a:
            break
        j = lib["o"][rng.integers(a, b)]
        if lib["has"][j]:
            return lib["ex"][j]
    return .3


TAUS = (.2, .35, .5, .65, .8, .9)


def pattern(L, D, v):
    """slope of the colour term at six deciles, with the brightness part left out (one number each)."""
    X = np.delete(D["X"], 1, 1); r = np.log(np.concatenate([v[s][D["ix"][s]] for s in D["s"]])) - D["m"]; return np.array([L.solve(X, r, t)[0] for t in TAUS])


def kind(y, T, C):
    """best scale of each pattern and its chi2; positive difference = mass is better."""
    I = np.linalg.inv(C); q = {}
    for k, t in T.items():
        a = (t @ I @ y) / (t @ I @ t); d = y - a * t; q[k] = (float(d @ I @ d), float(a))
    d = q["COMPANION"][0] - q["MASS"][0]; return ("MASS" if d >= 4 else "COMPANION" if d <= -4 else "CANNOT TELL"), d, q


def companion_skies(L, lib, n, seed=9):
    """companions planted by colour: speeds from WBM5's skies with a hidden star in all pairs and in none, times the root of the mass excess."""
    out = {g: {s: [] for s in "UR"} for g in ("N", "B_canonical", "B_alt")}; H = {}
    for s in "UR":
        for k in range(n):
            h, d = companions(L, lib, s, np.random.default_rng([seed, k, len(s) + ord(s)])); H.setdefault(s, []).append(h.mean())
            for g in out:
                out[g][s].append(np.where(h, L.sky("hidden1", s, g)[k] * np.exp(d / 2), L.sky("nohidden", s, g)[k]))
    return out, {s: float(np.mean(v)) for s, v in H.items()}


def templates(L, D, C3, n):
    base = np.array([pattern(L, D, {s: L.sky("main", s, "N")[k] for s in "UR"}) for k in range(128)]); m = base.mean(0); mass = np.array([pattern(L, D, {s: L.sky("main", s, "N")[k] * np.exp(L.delta(s, (1.0, 0)) / 2) for s in "UR"}) for k in range(48)]).mean(0) - base[:48].mean(0)
    comp = np.array([pattern(L, D, {s: C3["N"][s][k] for s in "UR"}) for k in range(n)]); return m, np.cov(base.T), dict(MASS=mass, COMPANION=comp.mean(0) - m), comp


class Read:
    """the two readings of one set of speeds under one way of correcting."""
    def __init__(self, L, f, **kw):
        self.L, self.f = L, f; self.D = L.design(f, **{k: v for k, v in kw.items() if k in ("lim", "third", "xlim", "samples", "pick")}); self.xlim = kw.get("xlim"); self.S = {s: L.sets(s, f, xlim=self.xlim, way=kw.get("way", "near3")) for s in "UR"}; self.b0 = 0; self.nocor = kw.get("nocor"); self.cross = kw.get("cross"); self.dofit = kw.get("fit", True)
        self.Dc = {s: L.design(f, samples=s) for s in "UR"} if self.cross else None
        self.b0 = np.mean([self.raw({s: L.sky("main", s, "N")[k] for s in SAM}) for k in range(96)], 0)

    def raw(self, v, w=None):
        if self.nocor:
            return np.zeros(2)
        if self.cross:
            q = {s: self.L.beta(self.Dc[s], v, w=w) for s in "UR"}; return np.stack([q["R"], q["U"]])
        return self.L.beta(self.D, v, w=w)

    def __call__(self, v, w=None, fit=True):
        L = self.L; b = self.raw(v, w) - self.b0; out = {"beta": b}
        for i, s in enumerate("UR"):
            d = L.delta(s, b[i] if self.cross else b); out["match", s] = L.ratio(v[s], d, self.S[s], None if w is None else w[s])
            if fit and self.dofit:
                p = L.P[s]; keep = None if not self.xlim else (abs(p["xb"]) < self.xlim) & (abs(p["xf"]) < self.xlim); g, sc = L.fit(s, v[s], d, self.f, keep=keep); out["fit", s], out["scale", s] = float(g), float(sc)
        return out

    def skies(self, get, n):
        r = [self(get(k)) for k in range(n)]; return {q: np.array([x[q] for x in r]) for q in r[0]}


def main(step, n):
    t = time.time(); L = Lane(); print("ready %.0f s" % (time.time() - t), flush=True)
    if step == "plant":
        d = {s: L.delta(s, PLANT) for s in "UR"}; g = ("N", "B_canonical", "B_alt"); return engine(L, "plant", n, {k: d for k in g}, g, k0=7000)
    J = {"C1": {}, "C2": {}, "C3": {}, "C4": {}, "C5": {}, "ok": {}}; C1 = C2 = C4 = C5 = True; NC = 48; lib = library(L); C, h = companion_skies(L, lib, NC); J["C3"]["share of pairs with a planted companion"] = h; print("companions %.0f s" % (time.time() - t), h, flush=True)
    for f in FOOTS:
        R = Read(L, f); J["C4"][f] = {s: R.S[s]["info"] for s in "UR"}; C4 &= all(x["worst_mean"] < .05 and x["worst_tail"] < .01 and x["effective"] >= 300 for x in J["C4"][f].values())
        cut = {s: slice(None) for s in "UR"}; skN = R.skies(lambda k: {s: L.sky("main", s, "N")[k] for s in "UR"}, 128); skB = R.skies(lambda k: {s: L.sky("main", s, "B_" + f)[k] for s in "UR"}, 128); b = skN["beta"]; print(f, "main skies %.0f s" % (time.time() - t), flush=True)
        J["C2"][f] = dict(scatter=b.std(0, ddof=1).round(3).tolist(), law=skB["beta"].mean(0).round(3).tolist()); q = {}
        for nm, case, n_, plant in (("C1", "@plant", None, PLANT), ("C2", "known", 64, (0, 0))):
            for g, truth in (("N", 0), ("B_" + f, 1)):
                n_ = n_ or len(L.sky(case, "U", g)); r = R.skies(lambda k: {s: L.sky(case, s, g)[k] for s in "UR"}, n_); m, e = r["beta"].mean(0), r["beta"].std(0, ddof=1) / n_ ** .5; e = np.hypot(e, b.std(0, ddof=1) / 96 ** .5); o = dict(n=n_, beta=m.round(3).tolist(), error=e.round(3).tolist(), scatter=r["beta"].std(0, ddof=1).round(3).tolist(), beta_ok=bool(np.all((abs(m - plant) < 2 * e) | (abs(m - plant) < .1))))
                for k in ("fit", "match"):
                    z = [share(f, {s: r[k, s][i] for s in "UR"}, {s: skN[k, s] for s in "UR"}, {s: skB[k, s] for s in "UR"}, k)["all"] for i in range(n_)]; A = np.mean([x["A"] for x in z]); o[k] = dict(A=round(float(A), 3), errors_off=round(float((A - truth) / np.mean([x["err"] for x in z])), 2)); o[k]["ok"] = abs(o[k]["errors_off"]) < .5
                J[nm]["%s %s" % (f, g)] = o; ok = o["beta_ok"] and o["fit"]["ok"] and o["match"]["ok"]; print(nm, f, g, o, "%.0f s" % (time.time() - t), flush=True)
                if nm == "C1":
                    C1 &= ok
                else:
                    C2 &= ok
        for k in ("fit", "match"):
            z = share(f, {s: skN[k, s].mean() for s in "UR"}, {s: skN[k, s] for s in "UR"}, {s: skB[k, s] for s in "UR"}, k); J["C5"]["%s %s" % (f, k)] = {q: z[q]["apart"] for q in z}; C5 &= z["all"]["apart"] >= 2
        m, cv, T, comp = templates(L, R.D, C, NC); half = NC // 2; T2 = dict(T, COMPANION=comp[:half].mean(0) - m)
        fake = {"companion planted": [kind(y - m, T2, cv)[0] for y in comp[half:]] + [kind(y - m, dict(T, COMPANION=comp[half:].mean(0) - m), cv)[0] for y in comp[:half]], "mass planted (0.7)": [kind(pattern(L, R.D, {s: L.sky("known", s, "N")[k] * np.exp(L.delta(s, (.7, 0)) / 2) for s in "UR"}) - m, T, cv)[0] for k in range(48)]}
        o = dict(patterns={k: v.round(3).tolist() for k, v in T.items()}, scatter=np.sqrt(np.diag(cv)).round(3).tolist(), words={k: {w: v.count(w) for w in ("MASS", "COMPANION", "CANNOT TELL")} for k, v in fake.items()})
        for g in ("N", "B_" + f):
            r = R.skies(lambda k: {s: C[g][s][k] for s in "UR"}, NC); raw = Read(L, f, nocor=True); r0 = raw.skies(lambda k: {s: C[g][s][k] for s in "UR"}, NC); n0 = raw.skies(lambda k: {s: L.sky("main", s, "N")[k] for s in "UR"}, 96); n1 = raw.skies(lambda k: {s: L.sky("main", s, "B_" + f)[k] for s in "UR"}, 96); o[g] = dict(false_beta=r["beta"].mean(0).round(3).tolist())
            for k in ("fit", "match"):
                o[g][k + ": share corrected, uncorrected"] = [share(f, {s: a[k, s].mean() for s in "UR"}, {s: x[k, s] for s in "UR"}, {s: y[k, s] for s in "UR"}, k)["all"]["A"] for a, x, y in ((r, skN, skB), (r0, n0, n1))]
        o["blind to companions"] = o["words"]["companion planted"]["MASS"] > NC / 4; J["C3"][f] = o; print("C3", f, o, "%.0f s" % (time.time() - t), flush=True)
    J["ok"] = dict(C1=bool(C1), C2=bool(C2), C4=bool(C4), C5=bool(C5)); json.dump(J, open(os.path.join(HERE, "wbm9_check.json"), "w"), indent=1); print("C4", json.dumps(J["C4"]), "\nC5", J["C5"], "\nok", J["ok"])


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 0)
