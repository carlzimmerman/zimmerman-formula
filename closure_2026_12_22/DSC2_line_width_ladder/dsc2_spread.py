#!/usr/bin/env python3
"""DSC2 addendum A1: line and spread of 3,638 discs together, the error of star masses free. Rules: ADDENDUM_A1.md
  python3 -B dsc2_spread.py check                 made-up speeds only
  python3 -B dsc2_spread.py run                   (refuses unless the addendum is committed)
  python3 -B dsc2_spread.py variants 1-4|5-9      w9 is not in the rules (exact width of the true masses behind a measured one)
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, math, subprocess; sys.dont_write_bytecode = True
import dsc2 as X, numpy as np
D, P, FAIR = X.D, X.P, X.FAIR; ES = np.arange(0.04, 0.201, 0.02); K = 12; LN = math.log(10); STD = dict(half=False, csc=0.11, tilt=2.0, serr=1.0, exact=False)
def widths(rel, sc):
    """halo mass at given star mass: how far it lies from its mean log, as quantiles"""
    lm, n = D.counts(); ln = np.interp(D.LG, lm, np.log(np.maximum(n, 1e-300))); x = np.linspace(5.5, 12.2, 135); W = np.exp(ln[None, :] - 0.5 * ((x[:, None] - rel[None, :]) / sc) ** 2); W /= W.sum(1)[:, None]; c = np.cumsum(W, 1); u = (np.arange(200) + 0.5) / 200; q = np.stack([np.interp(u, a, D.LG) for a in c]); return x, q - (W @ D.LG)[:, None]
WD = {(m, h): widths(D.Q.SH[m], s * (0.5 if h else 1)) for m, s in (("moster", .15), ("behroozi", .218)) for h in (False, True)}
def errors(t):
    """listed errors of width and distance for the discs of a table"""
    T = X.T0; i = dict(((round(float(a), 5), round(float(b), 5)), j) for j, (a, b) in enumerate(zip(T["mhi"] + math.log10(1.33), np.log10(np.maximum(T["W"], 1))))); L = t["mg"], t["w"]; j = np.array([i[(round(float(a), 5), round(float(b), 5))] for a, b in zip(*L)]); return np.clip(T["eW"][j] / T["W"][j], 0, 0.2) / LN, np.clip(T["eD"][j] / T["D"][j], 0, 0.3) / LN
def ready(**k): t = X.table(**k); t["w"] = t["x"] + np.log10(2 * np.sin(np.radians(t["inc"])) * 150); t["sw"], t["sd"] = errors(t); return t
def draw(t, model, a0, e, rng, o, rr=1.0, p1=None):
    """one made-up log speed per disc: true star mass, halo, distance, width and tilt drawn; the model true"""
    n = len(t["ms"]); g = X.crowd(t["ms"]); w = e
    if o["exact"]: h = 0.05; g2 = (X_slope(t, h) - X_slope(t, -h)) / (2 * h); w = e * np.sqrt(np.clip(1 + e * e * g2, 0.1, 1.5))
    d = t["sd"] * rng.normal(size=n); ms = 10 ** (t["ms"] + e * e * g + w * rng.normal(size=n) - 2 * d); mg = 10 ** (t["mg"] - 2 * d); r = t["r"] * rr * 10 ** -d; T = dict(r=r, Ms=ms, Mg=mg, st=1.12 * P.G * ms / r, gs=1.28 * P.G * mg / r); k = {}
    if model != "law": x, q = WD["behroozi" if model == "behroozi" else "moster", o["half"]]; i = np.clip(np.rint((np.log10(ms) - x[0]) / (x[1] - x[0])).astype(int), 0, len(x) - 1); k = dict(dm=q[i, rng.integers(0, 200, n)], dc=o["csc"] * rng.normal(size=n))
    return D.fore(T, model, a0, **k) + X.W0["p1"] * (t["sw"] * rng.normal(size=n) + np.radians(o["tilt"]) / np.tan(np.radians(t["inc"])) / LN * rng.normal(size=n))
def X_slope(t, h): return CR(np.clip(t["ms"] + h, *CRL))
def curve(ms): global CR, CRL; h, e = np.histogram(ms, np.arange(6.5, 12.3, 0.2)); c = 0.5 * (e[1:] + e[:-1]); k = h > 3; q = np.polyfit(c[k], np.log(h[k]), 5, w=np.sqrt(h[k])); CRL = (c[k][0], c[k][-1]); CR = np.poly1d(np.polyder(q))
class Both:
    """line and smallest allowed spread of one model, for every star-mass error on the grid"""
    def __init__(s, t, model, a0, o, rr=1.0, seed=5):
        s.t, s.model, s.a0, s.o, s.rr = t, model, a0, o, rr; s.F, s.S = [], []; keep = X.EMS; curve(t["ms"])
        for e in ES:
            X.EMS = e; F = X.Fit(t, model, a0, rr=rr); rng = np.random.default_rng(seed); y = np.stack([draw(t, model, a0, e, rng, o, rr) - F.f for _ in range(K)]); s.F.append(F); s.S.append([1.4826 * np.median(abs(y[:, j] - np.median(y[:, j]))) for j in F.idx])
        X.EMS = keep; s.S = np.array(s.S); s.n = np.array([len(j) for j in s.F[0].idx]); s.mb = s.F[0].mb
    def __call__(s, v):
        R = [F(v) for F in s.F]; pen = []
        for r, a in zip(R, s.S): er = s.o["serr"] * np.hypot(1.17 * r["sd"] / np.sqrt(s.n), 0.003); pen.append(float((np.maximum(0, (a - r["sd"]) / er) ** 2).sum()))
        c = np.array([r["c2"] for r in R]) + pen; i = int(np.argmin(c)); return dict(C=float(c[i]), i=i, e=float(ES[i]), line=R[i]["c2"], pen=pen[i], all=c.round(1).tolist(), sd=R[i]["sd"])
    def fake(s, rng, i, sd):
        F = s.F[i]; mb = np.log10(10 ** s.t["ms"] + 10 ** s.t["mg"]); ex = np.sqrt(np.maximum(np.interp(mb, s.mb, sd) ** 2 - np.interp(mb, s.mb, s.S[i]) ** 2, 0)); return draw(s.t, s.model, s.a0, ES[i], rng, s.o, s.rr) + F.gal @ rng.normal(size=F.gal.shape[1]) + ex * rng.normal(size=len(mb)) + np.interp(mb, s.mb, rng.normal(size=len(s.mb)) * X.FLOOR)
def grade(t, H, ft, o, rng, say=print, rr=1.0, M=40, v=None):
    B = dict(law=Both(t, "law", P.A0[ft], o, rr), **H); v = t["v"] if v is None else v; R = {m: b(v) for m, b in B.items()}; out = dict(n=len(v)); fl = [B["law"].fake(rng, R["law"]["i"], R["law"]["sd"]) for _ in range(M)]; cl = [B["law"](x)["C"] for x in fl]; say(f"  [{ft}] measured spread     " + " ".join(f"{a:.3f}" for a in R["law"]["sd"]))
    for m, r in R.items(): out[m] = dict(r, smin=B[m].S[r["i"]]); say(f"  [{ft}] {m:9s} smallest " + " ".join(f"{a:.3f}" for a in B[m].S[r["i"]]) + f" | best star-mass error {r['e']:.2f}; line {r['line']:.1f} + spread {r['pen']:.1f} = {r['C']:.1f}; over e " + " ".join(f"{a:.0f}" for a in r["all"]))
    for m in FAIR:
        G = R[m]["C"] - R["law"]["C"]; gl = np.percentile([B[m](x)["C"] - c for x, c in zip(fl, cl)], [2.5, 97.5]); gh = np.percentile([B[m](x)["C"] - B["law"](x)["C"] for x in (B[m].fake(rng, R[m]["i"], R[m]["sd"]) for _ in range(M))], [2.5, 97.5]); w = "LAW NEARER" if G > 10 and G > gh[1] else "HALO NEARER" if G < -10 and G < gl[0] else "CANNOT TELL"; out[m].update(G=G, if_law=gl.tolist(), if_halo=gh.tolist(), word=w); say(f"  [{ft}] law ahead of {m:9s} by {G:+7.1f} (law true {gl[0]:+.0f} to {gl[1]:+.0f}, these halos true {gh[0]:+.0f} to {gh[1]:+.0f}): {w}")
    out["law"].update(limit=float(np.percentile(cl, 97.5))); ws = [out[m]["word"] for m in FAIR]; out["word"] = "FAVOUR THE LAW" if all(w == "LAW NEARER" for w in ws) else "FAVOUR HALOS" if "HALO NEARER" in ws else "STILL CANNOT TELL"; say(f"  [{ft}] law alone: {R['law']['C']:.1f}, made-up samples below {out['law']['limit']:.1f}; WORD: {out['word']}"); return out
V = {1: ("halo scatter halved", {}, dict(half=True), 1.0), 2: ("no concentration scatter", {}, dict(csc=0.0), 1.0), 3: ("tilt error 0", {}, dict(tilt=0.0), 1.0), 4: ("tilt error 4 deg", {}, dict(tilt=4.0), 1.0), 5: ("above 10^9.5 only", dict(mmin=9.5), {}, 1.0), 6: ("SDSS star masses (McGaugh)", dict(mass="msM"), {}, 1.0), 7: ("ring at 0.7 of the radius", {}, {}, 0.7), 8: ("error of the spread doubled", {}, dict(serr=2.0), 1.0), 9: ("exact width of the true masses (not in the rules)", {}, dict(exact=True), 1.0)}
def ok(): q = lambda *a: subprocess.run(["git", "-C", X.HERE, *a], capture_output=True, text=True).stdout.strip(); return bool(q("log", "-1", "--format=%h", "--", "ADDENDUM_A1.md")) and not q("status", "--porcelain", "--", "ADDENDUM_A1.md")
halos = lambda t, o, rr=1.0: {m: Both(t, m, None, o, rr) for m in FAIR}
if __name__ == "__main__":
    say = P.Out(); c = sys.argv[1]; R = {}; t = None
    if c == "check":
        t = ready(); H = halos(t, STD); B = dict(law=Both(t, "law", P.A0["canonical"], STD), **H); rng = np.random.default_rng(9); say("made-up speeds only; the measured spreads are not compared with any forecast here"); flat = np.full(len(B["law"].mb), 0.0)
        for tr in ("law", "moster", "behroozi", "lensing"):
            for i in (2, 5):
                q = [{m: b(x) for m, b in B.items()} for x in (B[tr].fake(rng, i, flat) for _ in range(6))]; say(f"  truth {tr:8s} with star-mass error {ES[i]:.2f}: its own best error " + " ".join(f"{a[tr]['e']:.2f}" for a in q) + " | law ahead of " + "; ".join(f"{m} " + " ".join(f"{a[m]['C'] - a['law']['C']:+.0f}" for a in q) for m in FAIR))
        X.save(R, say, "dsc2_spread_check")
    elif not ok(): print("the addendum is not committed: nothing is run")
    elif c == "run":
        t = ready(); H = halos(t, STD)
        for ft in P.A0: R[ft] = grade(t, H, ft, STD, np.random.default_rng(2401), say)
        X.save(R, say, "dsc2_spread")
    elif c == "variants":
        lo, hi = map(int, sys.argv[2].split("-"))
        for j in range(lo, hi + 1):
            lab, kt, ko, rr = V[j]; t = ready(**kt); o = dict(STD, **ko); H = halos(t, o, rr)
            for ft in P.A0: q = R[f"w{j}|{ft}"] = grade(t, H, ft, o, np.random.default_rng(2500 + j), lambda *_: None, rr); say(f"  [{ft:9s}] w{j} {lab:50s} {q['n']}: {q['word']:18s} " + "; ".join(f"{m} {q[m]['G']:+.0f} {q[m]['word'][:4]} e {q[m]['e']:.2f}" for m in FAIR) + f" | law {q['law']['C']:.0f}/{q['law']['limit']:.0f} e {q['law']['e']:.2f}")
        X.save(R, say, "dsc2_spread_variants_" + sys.argv[2])
