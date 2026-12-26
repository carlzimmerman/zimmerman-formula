"""PLG1 after the reading (no vote): python3 -B -W ignore plg1_after.py curves | why
curves: SPARC's whole curves with the halos of the four universes. why: which halo numbers set a0, and why it hardly moves from galaxy to galaxy
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; mode = sys.argv[1]; sys.dont_write_bytecode = True; import plg1 as p; from plg1 import *
if mode == "curves":
    p.UM = ums(); al = np.sort(np.log10(p.UM["obs_sm"].astype(float)))[::-1]; x, r = Q.x.values + UMOFF, Q.r.values; R = {}; h = weigh(STD); names, idx = np.unique(Q.n.values, return_inverse=True); rng = np.random.default_rng(3); P(f"SPARC, {len(names)} galaxies, {len(Q)} points; measured: best a0 {10 ** BEST[0]:.2e}, spread {BEST[1]:.3f} dex in log pull")
    g = np.mean([np.log10(10 ** QB + halo(h["A"] + h["B"] * (Q.x.values - 10.4), r, Q.vb.values, 0., s) / r) for s in (False, True)], 0); b = best(g); P(f"  {'halos weighed by light':24s} a0 {10 ** b[0]:.2e} ({b[0] - BEST[0]:+.2f} dex), spread {b[1]:.3f}; measured about it {math.sqrt(np.mean((QG - g) ** 2)):.3f} (mean {np.mean(QG - g):+.3f})")
    for n in ("UniverseMachine", "Simba", "TNG100", "TNG300"):
        U = universe(n, al); md, _, _ = carry(U, x, r); g = np.log10(10 ** QB + G * 10 ** md / r ** 2); b = best(g); o = np.argsort(U["lm"]); j = np.clip(np.searchsorted(U["lm"][o], x) - 50, 0, len(o) - 100); pick = o[j + rng.integers(0, 100, len(names))[idx]]; m1 = U["M"][pick] * m_(U["c"][pick] * r / U["R"][pick]) / m_(U["c"][pick]); g1 = np.log10(10 ** QB + G * m1 / r ** 2); b1 = best(g1)
        R[n] = dict(a=10 ** b[0], d=b[0] - BEST[0], spread=b[1], spread_drawn=b1[1], direct=math.sqrt(np.mean((QG - g) ** 2)), mean=float(np.mean(QG - g))); P(f"  {n:24s} a0 {10 ** b[0]:.2e} ({b[0] - BEST[0]:+.2f} dex), spread {b[1]:.3f} (one halo drawn per galaxy {b1[1]:.3f}); measured about it {R[n]['direct']:.3f} (mean {R[n]['mean']:+.3f})")
    save("plg1_after_curves", R)
if mode == "why":
    h = weigh(STD); lM = lambda s: h["A"] + h["B"] * (s - 10.4); HK = .07; CL_ = 299792.458; cap = lambda l, dc=0.: 5 * HK * (10 * G * HK * 10 ** l) ** (1 / 3) * cmr(l, dc) ** 2 / m_(cmr(l, dc)) / AU
    P("the pull at the heart of an ordinary halo is capped at 5 H V200 c^2/m(c): no galaxy enters. In m/s^2, and as kappa = cap / (c_light sqrt(G rho)) with canonical a0 = 1/2:")
    P("log star mass | halo from light (log M200) | V200 km/s | concentration | cap 1e-10 | as kappa (canonical, alt)")
    for s in (9.6, 10., 10.4, 10.8, 11.2): l = lM(s); P(f"  {s:4.1f} | {l:.2f} | {(10 * G * HK * 10 ** l) ** (1 / 3):.0f} | {cmr(l):.1f} | {cap(l) / 1e-10:.2f} | {.5 * cap(l) / A0['canonical']:.2f}, {.5 * cap(l) / A0['alt']:.2f}")
    a = np.linspace(11, 13, 21); s = np.polyfit(a, np.log10([cap(q) for q in a]), 1)[0]; P(f"the cap grows only as halo mass to the {s:.2f}: over the light's whole range of star mass, 1.6 dex, by {10 ** (s * h['B'] * 1.6):.2f} times (with a slope of 1.2 instead of {h['B']:.2f}: {10 ** (s * 1.2 * 1.6):.2f})")
    vb = own(); u = (LMD >= 9.6) & (LMD < 11.2); k = (RAD, ~RAD); m = [read(.5 * np.log10(vb + halo(lM(LMD), B, vb, 0., q)), vb, u, k) for q in (False, True)]; sp = read(LV, vb, u, k); P(f"only discs inside the light's own range of star mass ({u.sum()}): light {10 ** np.mean(m):.2e} (bare {10 ** m[0]:.2e}, squeezed {10 ** m[1]:.2e}), spin {10 ** sp:.2e}, d {np.mean(m) - sp:+.3f}")
    q = [read(.5 * np.log10(vb + halo(lM(LMD) - .04, B, vb, 0., z)), vb, ALL, k) for z in (False, True)]; q0 = [read(.5 * np.log10(vb + halo(lM(LMD), B, vb, 0., z)), vb, ALL, k) for z in (False, True)]; P(f"light weighs the mean halo, the middle disc sits in one about 0.04 dex lighter: a0 {np.mean(q) - np.mean(q0):+.3f} dex"); f = np.log10(vb / 10 ** (2 * LV)); P(f"share of the ordinary matter in the measured pull at the rings: middle {10 ** np.median(f[RAD]):.2f} radio, {10 ** np.median(f[~RAD]):.2f} DESI"); 
    d = [read(.5 * np.log10(vb + 10 ** (e_ + np.log10(halo(lM(LMD), B, vb, 0., False)))), vb, ALL, k) for e_ in (-.1, .1)]; P(f"a halo 0.1 dex heavier at the ring raises a0 by {(d[1] - d[0]) / 2:.3f} dex"); save("plg1_after_why", {})
if mode == "robust":
    p.UM = ums(); al = np.sort(np.log10(p.UM["obs_sm"].astype(float)))[::-1]; x, r = Q.x.values + UMOFF, Q.r.values; names, idx = np.unique(Q.n.values, return_inverse=True); gb = 10 ** QB; lw = lambda la: np.log10((gb + np.sqrt(gb * gb + 4 * 10 ** la * AU * gb)) / 2); L_ = r >= pd.Series(r).groupby(idx).transform("max").values * .999; M = {}
    for n in ("UniverseMachine", "Simba", "TNG100", "TNG300"): U = universe(n, al); M[n] = np.log10(gb + G * 10 ** carry(U, x, r)[0] / r ** 2)
    h = weigh(STD); M["halos weighed by light"] = np.mean([np.log10(gb + halo(h["A"] + h["B"] * (Q.x.values - 10.4), r, Q.vb.values, 0., s) / r) for s in (False, True)], 0); M["law, canonical a0"], M["law, alt a0"] = lw(math.log10(A0["canonical"])), lw(math.log10(A0["alt"])); M["law, a0 fitted here"] = lw(BEST[0]); bg = best(QG, QW)[0]; M["law, a0 fitted, galaxies alike"] = lw(bg); b1 = best(np.where(L_, QG, lw(BEST[0])), np.where(L_, 1., 1e-9))[0]; M["law, a0 fitted, last points"] = lw(b1); M["ordinary matter alone"] = QB
    P(f"SPARC, {len(names)} galaxies, {len(Q)} points. Root mean square miss in log pull, nothing adjusted: all points alike | galaxies alike | last point of each galaxy | inner half, outer half of each curve (mean miss: measured less forecast)"); half = r >= pd.Series(r).groupby(idx).transform("median").values; rm = lambda d, w=None: math.sqrt(np.average(d * d, weights=w)); T = {}
    for n, g in M.items(): d = QG - g; T[n] = dict(points=rm(d), galaxies=rm(d, QW), last=rm(d[L_]), inner=rm(d[~half]), outer=rm(d[half]), mean=float(d.mean()), mlast=float(d[L_].mean())); P(f"  {n:32s} {rm(d):.3f} | {rm(d, QW):.3f} | {rm(d[L_]):.3f} | {rm(d[~half]):.3f}, {rm(d[half]):.3f} ({d.mean():+.3f}; last points {d[L_].mean():+.3f})")
    rng = np.random.default_rng(11); W = [np.bincount(rng.integers(0, len(names), len(names)), minlength=len(names))[idx].astype(float) for _ in range(300)]; P("galaxies drawn again 300 times: miss less that of the law with a0 fitted to the same draw (below zero: the halos are nearer)")
    base = [best(QG, w)[1] for w in W]
    for n in ("UniverseMachine", "Simba", "TNG100", "TNG300", "halos weighed by light"): v = np.array([rm(QG - M[n], w) for w in W]) - base; T[n]["against the law"] = [float(v.mean()), float(v.std()), float((v < 0).mean())]; P(f"  {n:32s} {v.mean():+.3f} +- {v.std():.3f}, nearer than the law in {(v < 0).mean() * 100:.0f} of 100 draws")
    save("plg1_after_robust", T)
if mode == "climb":
    p.UM = ums(); al = np.sort(np.log10(p.UM["obs_sm"].astype(float)))[::-1]; vb = own(); K = (RAD, ~RAD); k0 = CL >= 0; T = {}; rng = np.random.default_rng(5)
    def per(v, kinds=K): return np.array([read(v, vb, CL == i, kinds) for i in range(6)])
    def half(a): return 10 ** a / 1e-10
    P("a0 class by class (1e-10 m/s^2), the climb of log a0 per factor ten in ordinary mass, and what it means from the lightest to the heaviest class. The law: no climb"); P("  log ordinary mass            " + " ".join(f"{x:5.2f}" for x in XC))
    bt = []
    for _ in range(60):
        i = rng.integers(0, len(S), len(S)); y = []
        for c in range(6):
            q = i[CL[i] == c]; f = lambda la: np.mean([np.median((LV[q] - lawv(vb[q], la, B[q]))[z[q]]) for z in K]); lo, hi = -11.5, -9.
            for _ in range(18): m = (lo + hi) / 2; lo, hi = (m, hi) if f(m) > 0 else (lo, m)
            y.append(lo)
        bt.append(climb(np.array(y)))
    s = per(LV); w = XC[-1] - XC[0]; P("  measured, both kinds         " + " ".join(f"{half(x):5.2f}" for x in s) + f" | {climb(s):+.2f} +- {np.std(bt):.2f} by chance"); T["spin"] = s.tolist()
    for n, kd in (("radio", (RAD,)), ("DESI", (~RAD,))): r = per(LV, kd); P(f"  measured, {n:5s}              " + " ".join(f"{half(x):5.2f}" for x in r) + f" | {climb(r):+.2f}")
    for e, l in ((.1, "stars 0.1 dex heavier"), (-.1, "stars 0.1 dex lighter")): v2 = own(e); r = np.array([read(LV, v2, CL == i, K) for i in range(6)]); P(f"  measured, {l:18s} " + " ".join(f"{half(x):5.2f}" for x in r) + f" | {climb(r):+.2f}")
    v2 = own(0., True); r = np.array([read(LV, v2, CL == i, K) for i in range(6)]); P("  measured, DESI's lighter stars" + " ".join(f"{half(x):5.2f}" for x in r) + f" | {climb(r):+.2f}")
    h = weigh(STD); r = np.mean([per(.5 * np.log10(vb + halo(h["A"] + h["B"] * (LMD - 10.4), B, vb, 0., q))) for q in (False, True)], 0); P("  halos weighed by light       " + " ".join(f"{half(x):5.2f}" for x in r) + f" | {climb(r):+.2f}, {10 ** (climb(r) * w):.2f} times"); T["light"] = r.tolist()
    for n in ("UniverseMachine", "Simba", "TNG100", "TNG300"):
        U = universe(n, al); v = np.full(len(S), np.nan); v[k0] = .5 * np.log10(vb[k0] + G * 10 ** carry(U, LMD[k0] + UMOFF, B[k0])[0] / B[k0]); r = per(v); P(f"  {n:28s} " + " ".join(f"{half(x):5.2f}" for x in r) + f" | {climb(r):+.2f}, {10 ** (climb(r) * w):.2f} times"); T[n] = r.tolist()
    lb = [np.log10(np.mean([np.median(10 ** S.mb.values[(CL == i) & q]) for q in K])) for i in range(6)]; P("SPARC's whole curves by ordinary mass (three equal groups of galaxies): best a0 (1e-10), measured and with the halos of each"); gn = Q.groupby("n").x.first(); cut = np.quantile(gn.values, [1 / 3, 2 / 3]); g3 = np.digitize(Q.x.values, cut); r = Q.r.values; gb = 10 ** QB
    M = {"measured": QG, "halos weighed by light": np.mean([np.log10(gb + halo(h["A"] + h["B"] * (Q.x.values - 10.4), r, Q.vb.values, 0., s_) / r) for s_ in (False, True)], 0)}
    for n in ("UniverseMachine", "Simba", "TNG100", "TNG300"): M[n] = np.log10(gb + G * 10 ** carry(universe(n, al), Q.x.values + UMOFF, r)[0] / r ** 2)
    for n, g in M.items(): a = [best(g, (g3 == i) + 1e-9)[0] for i in range(3)]; P(f"  {n:24s} " + " ".join(f"{half(x):5.2f}" for x in a)); T["SPARC " + n] = a
    save("plg1_after_climb", T)
