"""LTG1 sizing, pen and paper on real discs, no measured speed: if the calm charge has not yet answered to ordinary mass that came within the last T billion years, how large must T be to make the known trend with gas share, and what else must then be seen?
pull = plain pull of all ordinary mass now + calm charge's pull for the OLD ordinary mass only (ideas 151, 152, 155, 191 to 193).
Birth history of stars: rate as t exp(k t) since 12.5 billion years ago, k from the disc's own rate over star mass, which comes from its whole-disc colour (rule from the 1,082 discs with fitted rates). Gas in the past: (steady) as much as now; (with the stars) in step with the birth rate, as a disc that turns gas into stars at a steady pace has it; (all late) every bit of gas came within T.
python3 -W ignore -B ltg1_size.py      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "DSP1_does_the_miss_follow_spin")); import numpy as np, dsp1 as S
L10, EXT, A0 = np.log10, S.EXT, S.A0; OUT = []; T0 = 12.5; BACK = .43      # BACK: share of new stars given back as gas within T
def P(s=""): print(s, flush=True); OUT.append(s)
def rule():
    """log(rate / listed star mass) from colour and listed star mass; robust; rows with fitted rates"""
    W = np.load(os.path.join(EXT, "ltg1_widths.npz")); k = np.isfinite(W["ls"]); y = (W["ls"] - W["ms"])[k]; X = np.c_[np.ones(k.sum()), W["gr"][k] - .5, W["ms"][k] - 10]; p, r, s = S.robust(X, y); return p, s
_t = np.linspace(0, T0, 501)[1:]
KS = np.linspace(-1.6, 1.6, 641); _E = _t * np.exp(KS[:, None] * (_t - T0)); _C = np.cumsum(_E, 1) * (_t[1] - _t[0]); SNOW = L10(_E[:, -1] / _C[:, -1])     # log rate over stars formed, per Gyr
def history(ss):
    """k for log(rate / star mass, per year); returned: function giving stars then / stars now and rate then / rate now, T Gyr ago"""
    k = np.interp(ss + 9 + L10(1 - BACK), SNOW, np.arange(len(KS))); a = np.clip(np.round(k).astype(int), 0, len(KS) - 1)
    def f(T): j = np.searchsorted(_t, T0 - T) if T < T0 else 0; return _C[a, j] / _C[a, -1], _E[a, j] / _E[a, -1]
    return f
GAS = ("steady", "with the stars", "all late")
def old(ms, mg, ss, T, gas):
    """share of today's stars and of today's gas that the charge knows of"""
    s, q = history(ss)(T); return s, (np.ones(len(s)) if gas == "steady" else np.zeros(len(s)) if gas == "all late" else q)
def charge(gN, a0): return -gN / 2 + np.sqrt(gN ** 2 / 4 + a0 * gN)
def dv(st, gs, r, a0, so, go):
    """change of log speed when the charge answers to the old mass only"""
    gN = np.maximum(st + gs, 1.) / r; o = np.maximum(st * so + gs * go, .01) / r; return .5 * L10((gN + charge(o, a0)) / (gN + charge(gN, a0)))
def slopes(m, x, c, y, src):
    k = np.isfinite(y + c); X = S.design(m[k], x[k], c[k], src[k], False); a = S.robust(X, y[k])[0][-1]; b = S.robust(np.c_[X, c[k]], y[k])[0][-2:]; return a, b[0], b[1]
if __name__ == "__main__":
    p, sc = rule(); P("log(rate / star mass) = %.2f %+.2f (g-r - 0.5) %+.2f (log star mass - 10), scatter %.2f" % (*p, sc)); D = S.get(); C = np.load(os.path.join(EXT, "ltg1_curves.npz")); k = S.sets(D)["ALL"] & np.isfinite(C["gr"]); G = S.sub(D, k); gr = C["gr"][k]; n = len(gr); ss = p[0] + p[1] * (gr - .5) + p[2] * (G["ms"] - 10)
    m = L10(10 ** G["ms"] + 10 ** G["mg"]); x = G["mg"] - G["ms"] - S.A.mid(np.clip(m, 8.5, 11.5)); c = np.searchsorted(G["id"], np.arange(n + 1)); e = c[1:] - 1; ii = np.array([np.argmin(abs(G["r"][a:b] / G["last"][j] - .35)) + a for j, (a, b) in enumerate(zip(c[:-1], c[1:]))]); lo, hi = x < np.percentile(x, 33), x > np.percentile(x, 67)
    P(f"{n} discs with measured curves and a colour ({[int((G['src'] == q).sum()) for q in range(3)]} SPARC, Apertif, WALLABY); log(rate / star mass) 16/50/84 per cent {np.percentile(ss, [16, 50, 84]).round(2)}; colour against gas share beside mass {slopes(m, x, x * 0 + gr, gr, G['src'])[0]:+.3f} mag per factor ten")
    P("Mold: share of today's ordinary mass the charge knows of, gas-poor and gas-rich third. Slopes in dex of speed: gas share per factor ten, colour per mag (redder faster = above 0). Known before: gas share alone -0.055 at the edge")
    P("%-9s %-15s %4s | %-10s | %-28s | %-30s | %-22s | %s" % ("footing", "gas in the past", "T", "Mold", "EDGE: gas alone, middle miss", "beside each other: gas, colour", "0.35 out: gas, colour", "100 kpc: gas alone; gas, colour"))
    for ft, a0 in A0.items():
        for gas in GAS:
            for T in (1, 2, 3, 5, 7, 9, 11):
                so, go = old(G["ms"], G["mg"], ss, T, gas); M = (10 ** G["ms"] * so + 10 ** G["mg"] * go) / (10 ** G["ms"] + 10 ** G["mg"]); f = lambda q: dv(G["st"][q], G["gs"][q], G["r"][q], a0, so, go); E, I = f(e), f(ii); q = 4.30091e-6; F = dv(q * 10 ** G["ms"] / 100, q * 10 ** G["mg"] / 100, 100., a0, so, go)
                a, b, d = slopes(m, x, gr, E, G["src"]); _, b2, d2 = slopes(m, x, gr, I, G["src"]); a3, b3, d3 = slopes(m, x, gr, F, G["src"]); P(f"{ft:9s} {gas:15s} {T:4d} | {np.median(M[lo]):.2f} {np.median(M[hi]):.2f}  | {a:+.3f}  {np.median(E):+.3f}               | {b:+.3f}  {d:+.3f}                 | {b2:+.3f}  {d2:+.3f}         | {a3:+.3f}; {b3:+.3f} {d3:+.3f}")
    P("Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(HERE, "ltg1_size.out"), "w").write("\n".join(OUT) + "\n")
