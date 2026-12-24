#!/usr/bin/env python3
"""FSA1, AFTER THE FACT, no vote: attacks on the reading.
  python3 -B fsa1_after.py curves   measured curves with a spectrum: does the edge, the inside, and edge minus inside follow the boost?
  python3 -B fsa1_after.py discs    the reading by mass, on W20, with stars that are heavier by age, and beside colour
  python3 -B fsa1_after.py light    what sealing does to the light of lone galaxies (arithmetic on CIG2's numbers)
Information only; adopts nothing; no gate word moves; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import numpy as np, fsa1 as M, fsa1_clock as C, gsp2 as Q, gsh1_edge as E
S, L10, A0, say = Q.S, np.log10, M.A0, M.say

def curves():
    old = E.mk; E.mk = lambda n, D_, a, *r: dict(old(n, D_, a, *r), at=(a["ra"], a["dec"], a["z"] * Q.C_ if a["z"] > 0 else np.nan)); L = E.atlas(); G = E.prep(E.apertif(L) + E.wallaby(L)); P = np.array([g["at"] for g in G]); f = Q.spectra(); m = Q.fibres(P[:, 0], P[:, 1], P[:, 2], f); G = [g for g, i in zip(G, m) if i >= 0]; d = f[m[m >= 0], 4]; n = len(G); le = C.log_e(d); le = le - np.median(le)
    x, mb = np.array([g["x"] for g in G]), np.array([g["mb"] for g in G]); s = L10([g["Rd"] for g in G]); e = E.misses(G, "law", A0); p = np.array([np.ravel(np.array(E.misses([g], "law", A0)) - np.array(E.misses([g], "law", A0 * 10 ** l))) for g, l in zip(G, le)]).T
    rng = np.random.default_rng(71); W = np.stack([np.bincount(rng.integers(0, n, n), minlength=n) for _ in range(300)]).astype(float); say(f"measured curves with a spectrum: {n}; boost spread at the edge {M.rob(p[0]):.3f}, inside {M.rob(p[1]):.3f} dex")
    for lab, y in (("edge", e[0]), ("inside", e[1]), ("edge minus inside", e[0] - e[1])):
        a = Q.fit(y, [x, s, p[0]], mb, step=0.5, need=5)[0]; q = Q.fit(y, [x, s, p[0]], mb, W, step=0.5, need=5).std(0); want = Q.fit(p[0] if lab == "edge" else p[1] if lab == "inside" else p[0] - p[1], [x, s, p[0]], mb, step=0.5, need=5)[0]
        say(f"  {lab:18s}: slope on the edge's boost {a[2]:+.2f} +- {q[2]:.2f} (chance only; sealed a0 asks {want[2]:+.2f}), gas share beside it {a[0]:+.3f} +- {q[0]:.3f}")

def discs():
    t, q, _ = Q.load("fashi"); le = C.log_e(q["d"]); rng = np.random.default_rng(72); f0 = lambda t, q, le: M.four(t["v"] - M.F(t), t["x"], q["s"], M.boost(t, le), t["mb"]) - M.world(t, q, le, False, rng, 6).mean(0)
    show = lambda lab, n, b: say(f"  {lab:46s} n {n:5d}: " + "; ".join(f"{a} {c:+.3f}" for a, c in zip(M.NAMES, b)))
    show("as read", len(le), f0(t, q, le))
    for lab, k in (("below 10^10.25", t["mb"] < 10.25), ("above 10^10.25", t["mb"] >= 10.25)): u, w = Q.cut(t, q, k); show(lab, int(k.sum()), f0(u, w, C.log_e(w["d"])))
    for v in (0.05, 0.10):
        X = np.column_stack([np.ones(len(le)), t["mb"], t["mb"] ** 2, q["c"], q["c"] ** 2]); r = q["d"] - X @ np.linalg.lstsq(X, q["d"], rcond=None)[0]; h = Q.heavier(t, v * r / r.std()); h["sl"] = S.slopes(h["ms"], h["mg"]); show(f"older discs' stars heavier by {v} dex per step", len(le), M.four(h["v"] - M.F(h), h["x"], q["s"], M.boost(h, le), h["mb"]) - M.world(t, q, le, False, rng, 6).mean(0))
    p = M.boost(t, le); y = t["v"] - M.F(t); j = np.argsort(p); say("  middle miss of the law in five steps of the boost (mass not held): " + ", ".join(f"boost {np.median(p[i]):+.3f} miss {np.median(y[i]):+.3f}" for i in np.array_split(j, 5)))

def light():
    d = M.lenses(); mid = 0.153
    for m, nm in ((4, "sun's metals"), (5, "metals +0.2")):
        r, b = (float(C.log_e(d[k][1], m=m)) for k in ("red", "blue"))
        for lab, sr, sb, er, eb in (("frozen row", -0.090, -0.098, 0.032, 0.053), ("row 7, only the inner half heavy", L10(0.93), L10(0.93), 0.032, 0.053)):
            for k, z in (("kappa refit", mid), ("kappa held", 0.0)): say(f"  {nm}, {lab}, {k}: red light over law {sr - 0.35 * (r - z):+.3f} +- {er} ({(sr - 0.35 * (r - z)) / er:+.1f} errors), blue {sb - 0.35 * (b - z):+.3f} +- {eb} ({(sb - 0.35 * (b - z)) / eb:+.1f}); red less blue asked {0.35 * (r - b):+.3f}, seen +0.008 +- 0.056")
    say("  zero-error check: how much higher may red galaxies' a0 be before 3 errors? frozen row", round((3 * 0.032 - 0.090) / 0.35, 3), "dex; row 7", round((3 * 0.032 + L10(0.93)) / 0.35, 3), "dex; sealing asks", round(float(C.log_e(d["red"][1])) - mid, 3))

if __name__ == "__main__":
    c = sys.argv[1]; globals()[c](); open(M.os.path.join(M.HERE, f"fsa1_after_{c}.out"), "w").write("\n".join(M.OUT) + "\n")
