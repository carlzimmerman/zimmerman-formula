"""OSW1 on paper: if stars far out in a disc weigh more for their light than the tables say, what does that do to the law's forecast at the edge and inside, disc by disc? No measured speed is read here.
python3 -W ignore -B osw1_size.py      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "DSP1_does_the_miss_follow_spin"))
import dsp1 as S, numpy as np; P_, L10, A0, EXT = S.P_, S.L10, S.A0, S.EXT; OUT = []
SHAPES = ("RISE", "STEP2", "STEP3", "LATE")      # RISE: k dex per disc length from one disc length on, level beyond 5; STEP2, STEP3: k dex from 2 or 3 disc lengths on; LATE: k dex per disc length from 3 to 8 (0.43 = as many suns per area at 8 lengths as at 3, what the planetary nebulae of 0910.0266 would mean if heavier stars were their cause)
def P(s=""): print(s, flush=True); OUT.append(s)
def excess(t, k, x): return k * np.clip(x - 1, 0, 4) if t == "RISE" else k * np.clip(x - 3, 0, 5) if t == "LATE" else k / (1 + np.exp(-(x - float(t[-1])) / .15))
_X = np.r_[0, np.geomspace(.03, 30, 260)]; _E = np.r_[np.linspace(0, 8, 321), np.linspace(8.1, 16, 80)]; _A = .5 * (_E[1:] + _E[:-1]); _DA = np.diff(_E); _K = None
def kernel():
    global _K
    if _K is None: _K = np.vstack([np.zeros(len(_A))] + [ring(R) for R in _X[1:]])
    return _K
_t = (np.arange(720) + .5) * math.pi / 720; _c = np.cos(_t)
def ring(R): a = _A[:, None]; e = np.maximum(.02, 1.2 * _DA)[:, None]; return P_.G * (R * (R - a * _c) / (R * R + a * a - 2 * R * a * _c + e * e) ** 1.5).mean(1)
_F = {}
def table(t, k):
    """extra pull v^2 Rd / M of a star disc whose outer stars are heavier, over the plain exponential disc of the same light, on _X; and the extra mass share"""
    q = (t, round(float(k), 4))
    if q not in _F: m = _A * np.exp(-_A) * _DA; m = m / m.sum(); d = m * (10 ** excess(t, k, _A) - 1); _F[q] = (kernel() @ d, float(d.sum()))
    return _F[q]
def heavier(D, t, k):
    """the store with outer stars heavier: star pull and star mass; only the disc's light, not a bulge's"""
    f, dm = table(t, k); i = D["id"]; Md = 10 ** D["ms"] * (1 - D["fb"]); return dict(D, st=np.maximum(D["st"] + Md[i] / D["Rd"][i] * np.interp(D["r"] / D["Rd"][i], _X, f), 1e-3), ms=L10(10 ** D["ms"] + Md * dm))
def ends(D):
    """per disc: last ring, and the rings between one disc length and half the last radius"""
    c = np.searchsorted(D["id"], np.arange(len(D["ms"]) + 1)); r = D["r"]; return c[1:] - 1, [np.flatnonzero((r[a:b] >= D["Rd"][j]) & (r[a:b] <= .5 * r[b - 1])) + a for j, (a, b) in enumerate(zip(c[:-1], c[1:]))]
def mx(D): m = L10(10 ** D["ms"] + 10 ** D["mg"]); return m, D["mg"] - D["ms"] - S.A.mid(np.clip(m, 8.5, 11.5))
FG = np.linspace(-.8, .8, 81)
def forecast(D, a0, V, shift=None):
    """the disc weighs its own stars by its inner rings, the law true: star factor (dex, prior 0 +- 0.25), then edge less forecast; and the middle ring place 0.7. V = log speeds"""
    e, I = ends(D); s = 0. if shift is None else shift; o = np.full((len(e), 2), np.nan); r, st, gs = D["r"], D["st"], D["gs"]; lawf = lambda q: S.law(np.maximum(st[q][:, None] * 10 ** FG + gs[q][:, None], 1.), r[q][:, None], a0) + (s if np.ndim(s) == 0 else s[q][:, None])
    for j in range(len(e)):
        if len(I[j]) < 1: continue
        w = np.exp(-.5 * (((V[I[j]][:, None] - lawf(I[j])) / D["re"][I[j]][:, None]) ** 2).sum(0) / max(1, len(I[j]) / 3) - .5 * (FG / .25) ** 2); w /= w.sum(); o[j] = V[e[j]] - lawf(e[j:j + 1])[0] @ w, FG @ w
    return o
def main():
    D = S.get(); D = S.sub(D, S.sets(D)["ALL"]); m, x = mx(D); V = D.pop("V"); D["re"] = np.hypot(np.minimum(D.pop("eV") / np.maximum(V, 1) / math.log(10), .1), .03); del V; reach = D["last"] / D["Rd"]; e, I = ends(D); src = D["src"]
    P(f"{len(m)} discs; last ring in disc lengths 16/50/84 per cent: {np.round(np.percentile(reach, (16, 50, 84)), 1)}; extra star mass (dex of the whole star disc) and pull:")
    for t, ks in (("RISE", (.05, .1, .15, .2)), ("STEP2", (.2, .4, .6)), ("STEP3", (.2, .4, .6, .8)), ("LATE", (.1, .2, .3, .43))): P(f"  {t:6s} " + "; ".join(f"k {k}: mass {L10(1 + table(t, k)[1]):+.2f}, pull at 1 / 2 / 3 / 5 lengths " + " ".join("%+.2f" % L10(1 + np.interp(q, _X, table(t, k)[0]) / P_.exp_v2(np.array([q]), 1., 1.)[0]) for q in (1, 2, 3, 5)) for k in ks))
    third = np.percentile(x, (33.3, 66.7)); lo, hi = x < third[0], x > third[1]
    for ft, a0 in A0.items():
        b = np.maximum(D["st"] + D["gs"], 1.); L0 = S.law(b, D["r"], a0); P(f"\n{ft}: the law with heavier outer stars true, read with listed masses, no errors. Slope on gas share at the edge (seen -0.051 / -0.053 on 288 discs, -0.054 / -0.056 on 354) and inside (seen about +0.01), then the miss (dex) in the gas-poor and gas-rich third, edge and inside; then with stars weighed inside: slope and miss at the edge")
        for t, ks in (("RISE", (.05, .1, .15, .2, .25)), ("STEP2", (.2, .3, .4, .6)), ("STEP3", (.2, .4, .6, .8, 1.)), ("LATE", (.1, .2, .3, .43))):
            for k in ks:
                H = heavier(D, t, k); Vt = S.law(np.maximum(H["st"] + H["gs"], 1.), D["r"], a0); y = Vt - L0; E = y[e]; In = np.array([np.median(y[q]) if len(q) else np.nan for q in I]); g = np.isfinite(In); s = lambda y, g: S.robust(S.design(m[g], x[g], x[g], src[g], False), y[g])[0][-1]; W = forecast(D, a0, Vt)[:, 0]; gw = np.isfinite(W); al = np.ones(len(E), bool); q = lambda z, c: np.nanmedian(z[c])
                P(f"  {t:6s} k {k:<4}: edge {s(E, al):+.3f}, inside {s(In, g):+.3f} | edge {q(E, lo):+.3f} {q(E, hi):+.3f}, inside {q(In, lo):+.3f} {q(In, hi):+.3f} | weighed: {s(W, gw):+.3f}, {q(W, lo):+.3f} {q(W, hi):+.3f}")
    P("OSW1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(HERE, "osw1_size.out"), "w").write("\n".join(OUT) + "\n")
if __name__ == "__main__": main()
