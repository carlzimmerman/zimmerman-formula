#!/usr/bin/env python3
"""FSA1, AFTER THE FACT, no vote. 1: could star masses wrong by age do the same on measured curves (edge against inside)? 2: how a0 would climb with mass (Tully-Fisher). 3: ages shuffled among discs of one mass must kill B. 4: the level.
Information only; adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import numpy as np, fsa1 as M, fsa1_clock as C, gsp2 as Q, gsh1_edge as E
S, L10, A0, say = Q.S, np.log10, M.A0, M.say
old = E.mk; E.mk = lambda n, D_, a, *r: dict(old(n, D_, a, *r), at=(a["ra"], a["dec"], a["z"] * Q.C_ if a["z"] > 0 else np.nan)); L = E.atlas(); G = E.prep(E.apertif(L) + E.wallaby(L)); P = np.array([g["at"] for g in G]); f = Q.spectra(); m = Q.fibres(P[:, 0], P[:, 1], P[:, 2], f); G = [g for g, i in zip(G, m) if i >= 0]; le = C.log_e(f[m[m >= 0], 4]); le = le - np.median(le)
x, mb = np.array([g["x"] for g in G]), np.array([g["mb"] for g in G]); s = L10([g["Rd"] for g in G]); n = len(G); fit = lambda y, W=None: Q.fit(y, [x, s, le], mb, W, step=0.5, need=5)[:, 2]; W = np.stack([np.bincount(i, minlength=n) for i in np.random.default_rng(73).integers(0, n, (300, n))]).astype(float)
e = np.array(E.misses(G, "law", A0)); a = np.array([np.ravel(np.array(E.misses([g], "law", A0)) - np.array(E.misses([g], "law", A0 * 10 ** l))) for g, l in zip(G, le)]).T; st = np.array([np.ravel(np.array(E.misses([g], "law", A0)) - np.array(E.misses([dict(g, Ms=g["Ms"] * 10 ** l, st=g["st"] * 10 ** l)], "law", A0))) for g, l in zip(G, le)]).T
se = [fit(e[0])[0], fit(e[1])[0], fit(e[0] - e[1])[0]]; er = [fit(y, W).std() for y in (e[0], e[1], e[0] - e[1])]; wa = [fit(y)[0] for y in (a[0], a[1], a[0] - a[1])]; ws = [fit(y)[0] for y in (st[0], st[1], st[0] - st[1])]; k = se[0] / ws[0]
say(f"1. {n} measured curves, slope of speed on log H/H0 at settling, beside gas share and size (chance errors): edge {se[0]:+.3f} +- {er[0]:.3f}, inside {se[1]:+.3f} +- {er[1]:.3f}, edge minus inside {se[2]:+.3f} +- {er[2]:.3f}"); say(f"   sealed a0 asks {wa[0]:+.3f}, {wa[1]:+.3f}, {wa[2]:+.3f}; star masses wrong by age, scaled to give the same edge (x {k:.2f}), ask {k * ws[0]:+.3f}, {k * ws[1]:+.3f}, {k * ws[2]:+.3f}")
t, q, _ = Q.load("fashi"); l = C.log_e(q["d"]); T = S.sample(); lg = C.log_e_gas(T["mg"] - T["ms"])
for lab, u, v in (("break clock", t["mb"], l), ("gas clock, all discs", T["mb"], lg)):
    b = np.polyfit(u, v, 1)[0]; say(f"2. {lab}: log a0 climbs by {b:+.3f} per dex of ordinary mass; mass goes as speed to the {4 / (1 + b):.2f} where one a0 gives 4")
rng = np.random.default_rng(74); y = t["v"] - M.F(t); j = np.floor((t["mb"] - 9) / 0.25); o = []
for _ in range(12):
    z = l.copy()
    for i in np.unique(j): h = np.flatnonzero(j == i); z[h] = z[rng.permutation(h)]
    o.append(M.four(y, t["x"], q["s"], M.boost(t, z), t["mb"])[3])
say(f"3. ages shuffled among discs of one mass: boost beside both {np.mean(o):+.3f} +- {np.std(o):.3f} (with their own ages +1.33 before false trends are taken off)")
r = np.median(y) / np.median((M.F(t, A0 * 1.1) - M.F(t)) / L10(1.1)); say(f"4. level: line widths of these discs ask the middle disc's log a0 to be {r:+.2f} against alt's; 0.1 dex of star mass moves that by {np.median(M.F(t, s=0.1) - M.F(t)) / np.median((M.F(t, A0 * 1.1) - M.F(t)) / L10(1.1)):.2f}")
red = float(C.log_e(M.lenses()["red"][1])) - 0.153
for lab, z in (("frozen row", -0.090), ("row 7", L10(0.93))): say(f"   if kappa took that level too, red light over law {z - 0.35 * (red + r):+.3f} +- 0.032 ({(z - 0.35 * (red + r)) / 0.032:+.1f} errors), {lab}")
open(M.os.path.join(M.HERE, "fsa1_after2.out"), "w").write("\n".join(M.OUT) + "\n")
