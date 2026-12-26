"""STW1, after the words, no vote: WHICH discs? The radio half asks for less a0 the farther a disc is, at one star mass and gas mass. Is that the survey picking narrow lines?
A line of a given flux is found the more easily the narrower it is (signal to noise goes as flux / width^0.5). Near the limit the slow discs get in and the fast ones do not.
The cut used here never looks at the measured width: a disc is 'safe' if its flux would still give a signal to noise of 8 with a line 0.2 dex broader than usual for its star mass, hydrogen mass and tilt.
    nice -n 5 python3 -B -W ignore stw1_after.py mock      a made-up survey with this limit: does the cut give the true a0 back?
    nice -n 5 python3 -B -W ignore stw1_after.py wide      the radio half: all, safe discs, a0 against distance
    nice -n 5 python3 -B -W ignore stw1_after.py same      the page's three numbers with safe look-alikes, and with look-alikes at like distance
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import math, os, sys; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd, stw1 as T
say = T.say
def usual(W, k=None):
    """usual log speed for a star mass and a hydrogen mass: a smooth surface through the middle of the discs"""
    X = lambda m, h: np.stack([np.ones(len(m)), m - 9.8, h - 9.5, (m - 9.8) ** 2, (h - 9.5) ** 2, (m - 9.8) * (h - 9.5)], 1); A = X(W["ms"], W["hi"]); y = W["lv"]; w = np.ones(len(y)) if k is None else k.astype(float); w0 = w.copy()
    for _ in range(30): p = np.linalg.lstsq(A * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)[0]; w = w0 / np.maximum(abs(y - A @ p), .01)
    return A @ p
def safe(W, line, up=.2, limit=8.):
    """signal to noise the disc would have with a line `up` dex broader than usual at its tilt; needs only its flux"""
    broad = 2 * 10 ** (usual(W) + up) * np.sin(np.radians(W["tilt"])); return W["snr"] * np.sqrt(line / broad) >= limit
def a0of(W, k): return T.a0((2 * W["lv"] - np.log10(W["r"]))[k], (W["own"] / W["r"])[k])
def with_error(W, k, g, n=200): i = np.flatnonzero(k); return a0of(W, i), np.std([a0of(W, g.choice(i, len(i))) for _ in range(n)], ddof=1)
def residual(W, la):
    """miss of each disc turned into log a0: how far its own a0 lies from la, pulled in at 1.5 dex"""
    y, gn = 2 * W["lv"] - np.log10(W["r"]), W["own"] / W["r"]; e = .01; s = (T.law(gn, la + e) - T.law(gn, la - e)) / (2 * e); return np.clip((y - T.law(gn, la)) / s, -1.5, 1.5)
def trend(W, k, g, x, others=("ms", "hi"), n=200):
    """slope of a disc's own log a0 on x at one star mass and hydrogen mass; least absolute misses, errors from redraws"""
    r = residual(W, a0of(W, k)); i = np.flatnonzero(k); A = np.stack([np.ones(len(r)), x] + [W[o] - np.median(W[o][k]) for o in others], 1)
    def fit(i):
        w = np.ones(len(i))
        for _ in range(25): p = np.linalg.lstsq(A[i] * np.sqrt(w)[:, None], r[i] * np.sqrt(w), rcond=None)[0]; w = 1 / np.maximum(abs(r[i] - A[i] @ p), .03)
        return p[1]
    return fit(i), np.std([fit(g.choice(i, len(i))) for _ in range(n)], ddof=1)
def lines():
    S = pd.read_pickle(os.path.join(T.EXT, "lsp1", "spinners.pkl")); return S[S.kind == "radio"].W.values.astype(float)

def mock():
    W = T.wide(); g = np.random.default_rng(11); real = lines(); a = math.log10(.8e-10); say("STW1 after, a made-up survey. Every disc turns by the law with 0.80e-10; masses, tilts and distances of the radio half; scatter 0.08 dex in speed. Each disc's flux to noise is the real one, and discs a little below the limit exist too"); ok = True
    for sc in (.06, .08, .10):
        R = []
        for s in range(4):
            j = g.integers(0, len(W["ms"]), 12000); M = {q: W[q][j] for q in ("ms", "hi", "r", "own", "tilt", "D")}; power = W["snr"][j] * np.sqrt(real[j]) * 10 ** g.uniform(-.35, .1, len(j)); M["lv"] = .5 * (T.law(M["own"] / M["r"], a) + np.log10(M["r"])) + g.normal(0, sc, len(j)); L = 2 * 10 ** M["lv"] * np.sin(np.radians(M["tilt"])); M["snr"] = power / np.sqrt(L); k = M["snr"] >= 8; M = {q: v[k] for q, v in M.items()}; L = L[k]; sf = safe(M, L); lo, hi = M["snr"] < 13, M["snr"] >= 20; R.append([a0of(M, np.ones(len(L), bool)), a0of(M, sf), a0of(M, lo), a0of(M, hi), sf.mean()])
        m = np.mean(R, 0); good = abs(m[1] - a) < .03; ok &= good; say(f"   {'PASS' if good else 'FAIL'} scatter {sc:.2f}: all found discs {10 ** (m[0] + 10):.3f} ({m[0] - a:+.3f} dex), safe ones {10 ** (m[1] + 10):.3f} ({m[1] - a:+.3f}), signal to noise 8 to 13 {m[2] - a:+.3f}, above 20 {m[3] - a:+.3f}; safe share {m[4]:.2f}")
    say("MADE-UP SURVEY: " + ("PASS" if ok else "FAIL")); T.save("after_mock")
def wide():
    W = T.wide(); L = lines(); g = np.random.default_rng(12); al = np.ones(len(L), bool); sf = safe(W, L); say(f"STW1 after, the radio half, {len(L)} discs, {sf.sum()} safe ones. a0 in 1e-10 (error in dex)")
    for t, k in (("all", al), ("safe discs", sf), ("not safe", ~sf), ("safe, limit 10", safe(W, L, limit=10.)), ("safe, 0.3 dex broader", safe(W, L, up=.3)), ("signal to noise 8 to 13", W["snr"] < 13), ("signal to noise above 20", W["snr"] > 20), ("above 20 and safe", (W["snr"] > 20) & sf)): m, e = with_error(W, k, g); say(f"   {t:28s} {k.sum():5d} discs: {10 ** (m + 10):.3f} ({e:.3f})")
    say("slope of log a0 per factor ten in distance, at one star mass and hydrogen mass:"); ld = np.log10(W["D"] / 100)
    for t, k in (("all", al), ("safe discs", sf), ("not safe", ~sf)): p, e = trend(W, k, g, ld); say(f"   {t:28s} {p:+.3f} +- {e:.3f}")
    say("a0 by distance:"); E = [30, 60, 90, 130, 180, 400]
    for lo, hi in zip(E[:-1], E[1:]):
        o = []
        for k in (al, sf): q = k & (W["D"] >= lo) & (W["D"] < hi); o.append("%4d discs %.3f (%.3f)" % ((q.sum(),) + (lambda m, e: (10 ** (m + 10), e))(*with_error(W, q, g))) if q.sum() > 15 else f"{q.sum()} discs")
        say(f"   {lo:3d} to {hi:3d} Mpc: all {o[0]}; safe {o[1]}")
    T.save("after_wide")
def same():
    O, Q, *_ = T.discs(); W = T.wide(); L = lines(); sf = safe(W, L); say("STW1 after: the page's three numbers with other look-alikes"); C, A, N, K = T.table(Q, W); say(f"distance of the discs with curves, middle {np.median([q['D'] for q in K]):.0f} Mpc, of their look-alikes {np.median(W['D'][N]):.0f}; signal to noise {np.median([q['snr'] for q in K]):.0f} and {np.median(W['snr'][N]):.0f}; colour {np.median([q['gr'] for q in K]):.2f} and {np.median(W['gr'][N]):.2f}")
    for t, k, n in (("as on the page", None, 60), ("safe look-alikes, 60", sf, 60), ("safe look-alikes, 30", sf, 30), ("safe and nearer than 100 Mpc, 30", sf & (W["D"] < 100), 30), ("safe and nearer than 80 Mpc, 20", sf & (W["D"] < 80), 20), ("signal to noise 20 up, 60", W["snr"] >= 20, 60)): T.line(t, *T.table(Q, W, n=n, ok=k)[:3], W)
    T.save("after_same")
if __name__ == "__main__": dict(mock=mock, wide=wide, same=same)[sys.argv[1]]()
