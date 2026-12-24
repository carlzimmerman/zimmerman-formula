"""SWJ1, after the reading, no votes: attacks on the word, and what the weighed stars do to the two trends. python3 -W ignore -B swj1_after.py -> swj1_after.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import swj1 as W1; from swj1 import *
import swj1_needs as Nn; Q = Nn.Q
T["nsa"] = 10 ** (T["nsa"] + 2 * math.log10(.7)) - 2 * math.log10(.7)          # the table holds it as a logarithm already (per h^2); mended here, it enters no word
rng = np.random.default_rng(5); t = pick(); mg = t["mhi"] + HE; L = t["msS"]
def raw(t, a0, L=None, w=None, xm=None, **kw):
    L = t["msS"] if L is None else L; Wt = weigh(t, a0, **kw); mg = t["mhi"] + HE; d = L - Wt; g = np.isfinite(d); g &= abs(d - np.median(d[g])) < .9
    if xm is None: return two(L[g], Wt[g], mg[g])
    g &= np.isfinite(xm) & (xm > 7); m = xm + np.median((L - xm)[g]); return beta(d[g], share(m, mg)[g], L10(10 ** m + 10 ** mg)[g])[0]
def boot(f, t, n=150): N = len(t["z"]); o = [f({a: b[i] for a, b in t.items()}) for i in (rng.integers(0, N, N) for _ in range(n))]; return np.std(o, 0)
P("SWJ1 after the reading. No votes.")
for ft, a0 in A0.items():
    P(f"== {ft}"); x0 = share(L, mg)
    for k in (0., .2, .41):
        a, b, s = raw(t, a0, L + k * x0); P(f"  real galaxies with k = {k:.2f} added to the listed masses: listed x reads {a:+.3f}, weighed x {b:+.3f}")
    f = lambda q: raw(q, a0, xm=q["nsa"]); P(f"  x from a second listed mass (NASA-Sloan atlas, own photometry; shares colour): {f(t):+.3f} +- {boot(f, t):.3f}")
    f = lambda q: raw(q, a0, xm=(q["msS"] + weigh(q, a0) + np.nanmedian(q["msS"] - weigh(q, a0))) / 2); P(f"  x from the mean of listed and weighed mass: {f(t):+.3f} +- {boot(f, t):.3f} (right if both err alike)")
    for lab, c in (("rounder half b/a", t["ba"] > np.median(t["ba"])), ("flatter half", t["ba"] <= np.median(t["ba"])), ("lighter half", L < np.median(L)), ("heavier half", L >= np.median(L)), ("small on the sky", t["re"] < np.median(t["re"])), ("large on the sky", t["re"] >= np.median(t["re"]))): a, b, s = raw({u: v[c] for u, v in t.items()}, a0); P(f"  {lab:20s} n {int(c.sum())}: {a:+.3f} to {b:+.3f}")
    W = weigh(t, a0); d = L - W; X = {"tilt used by JAM": t["inc4"], "log size": np.log10(t["r4"]), "colour g - r": t["gr"], "Sersic n": t["n"]}
    for lab, v in X.items(): g = np.isfinite(d) & np.isfinite(v) & (abs(d - np.nanmedian(d)) < .9); a, _ = beta(d[g], x0[g], L10(10 ** L + 10 ** mg)[g], extra=(v - np.nanmean(v))[g]); q, _ = beta(v[g], x0[g], L10(10 ** L + 10 ** mg)[g]); P(f"  with {lab} in the fit, listed x reads {a:+.3f}; {lab} against x {q:+.3f}")
    g = np.isfinite(d); lv = float(np.median(d[g])); mb = L10(10 ** L + 10 ** mg); P("  listed less weighed by ordinary mass: " + ", ".join(f"{u}: {np.median(d[g & (mb >= u) & (mb < u + .5)]):+.3f}" for u in (9.5, 10., 10.5, 11.)))
    t0 = Q.sample(); y0 = np.log10(np.array([1.]))
    for lab, sh, k in (("as listed", 0, 0), ("k -0.08 alone", 0, -.08), ("k at the pushed-up reading", 0, raw(t, a0)[1]), ("level alone", -lv, 0), ("level and k -0.08", -lv, -.08), ("level and k pushed up", -lv, raw(t, a0)[1])):
        u = {a: b for a, b in t0.items() if a != "sl"}; u["ms"] = t0["ms"] + sh - k * t0["x"]; u["mb"] = Q.L10(10 ** u["ms"] + 10 ** u["mg"]); u["x"] = u["mg"] - u["ms"] - Q.mid(np.clip(u["mb"], 8.5, 11.5)); u["v"] = t0["v"] + Q.J["lean"] * (u["x"] - t0["x"]); y = u["v"] - Q.fore(u, "law", a0)
        M = 10 ** u["ms"] + 10 ** u["mg"]; M0 = 10 ** t0["ms"] + 10 ** t0["mg"]; c = beta(np.log10(M / M0) / 4, t0["x"], t0["mb"], need=20)[0]; P(f"  discs, {lab:28s}: the law's slope {beta(y, u['x'], u['mb'], need=20)[0]:+.3f} (on the listed x and mass {beta(y, t0['x'], t0['mb'], need=20)[0]:+.3f}), middle miss {np.median(y):+.3f} dex; far out the law's own speed would move with listed x by {c:+.3f}")
P("SWJ1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."); open(os.path.join(HERE, "swj1_after.out"), "w").write("\n".join(OUT) + "\n")
