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
if mode == "scatter":
    # the second writer's doubt: simulated star masses are exact, real ones are not. Errors are put on them before they are counted. UniverseMachine's have theirs already
    p.UM = ums(); al = np.sort(np.log10(p.UM["obs_sm"].astype(float)))[::-1]; vb = own(); K = (RAD, ~RAD); k0 = CL >= 0; o_ = p.ranked; T = {}; n = sys.argv[2]; w = XC[-1] - XC[0]
    for s in (0., .15, .2, .3):
        cs, ys = [], []
        for seed in range(1 if s == 0 else 3):
            rng = np.random.default_rng(100 + seed); p.ranked = lambda ms, V, al: o_(ms * 10 ** rng.normal(0, s, len(ms)) if s else ms, V, al); U = p.universe(n, al); v = np.full(len(S), np.nan); v[k0] = .5 * np.log10(vb[k0] + G * 10 ** carry(U, LMD[k0] + UMOFF, B[k0])[0] / B[k0]); r = np.array([read(v, vb, CL == i, K) for i in range(6)]); cs.append(climb(r)); ys.append(r)
        r = np.mean(ys, 0); T[str(s)] = dict(climb=float(np.mean(cs)), a=r.tolist()); P(f"{n:8s} star masses with an error of {s:.2f} dex: a0 by class (1e-10) " + " ".join(f"{10 ** x / 1e-10:5.2f}" for x in r) + f" | climb {np.mean(cs):+.2f}")
    save("plg1_after_scatter_" + n, T)
if mode == "share":
    # the second writer's point 4: light weighs the whole halo; only its dark share, 5.41/6.41, acts beside the disc's own stars and gas
    h = weigh(STD); s = math.log10(FB / (1 + FB)); T = {}
    for n, k in (("the whole halo, as frozen", 0.), ("its dark share", s), ("dark share, and the middle halo in the place of the mean one (0.04 dex)", s - .04)): h2 = dict(h); h2["A"] = h["A"] + k; h2["lm"] = h["lm"] + k; r = one(h2, STD, four=False)["a"].mean(); d = r - np.log10(6.125e-11); T[n] = dict(a=10 ** r, d=d); P(f"  {n:75s} a0 {10 ** r:.3e}, d {d:+.3f}, kappa {.5 * 10 ** r / A0['canonical']:.3f} / {.5 * 10 ** r / A0['alt']:.3f}")
    save("plg1_after_share", T)
if mode in ("gap", "edge"):
    # DESI's star mass at one own star mass: the middle of the wide samples' two kinds (mode scale); PLG1_SHIFT=1 takes the frozen page's 0.284 dex off instead
    _k = LMS > 9.3; _l = np.mean([np.polyfit(LMS[_k & q] - 10.4, LMD[_k & q], 1) for q in (RAD, ~RAD)], 0); desi = (lambda x: x - .284) if os.environ.get("PLG1_SHIFT") else (lambda x: np.polyval(_l, x - 10.4)); TAG = "_shift" if os.environ.get("PLG1_SHIFT") else ""
    # why SPARC asks for 1.16e-10 and the wide samples' discs for 0.61e-10 by the same law: the place in the disc, how the ordinary matter is added up, how distances are known, and what other measured curves say
    D_ = os.path.join(TOP, "real_research", "data"); M = {}; GA = np.arange(-11.3, -9.2, .01); T = {}; rng = np.random.default_rng(7)
    law1 = lambda gb, la: np.log10((gb + np.sqrt(gb * gb + 4 * 10 ** la * AU * gb)) / 2)
    def med(lg, gb): f = np.array([np.median(lg - law1(gb, a)) for a in GA]); return np.interp(0, -f, GA)
    def ls(lg, gb, w): f = np.array([np.average((lg - law1(gb, a)) ** 2, weights=w) for a in GA]); j = int(np.clip(f.argmin(), 1, len(GA) - 2)); c = np.polyfit(GA[j - 1:j + 2] - GA[j], f[j - 1:j + 2], 2); return GA[j] - c[1] / 2 / c[0]
    for l in open(os.path.join(D_, "SPARC_Lelli2016c.mrt")):
        q = l.split()
        if len(q) >= 18 and q[0] not in M:
            try: M[q[0]] = dict(fd=int(q[4]), inc=float(q[5]), L=float(q[7]) * 1e9, mhi=float(q[13]) * 1e9, Q=int(q[17]))
            except ValueError: pass
    R = []
    for n, m in M.items():
        f = os.path.join(D_, "sparc_data", n + "_rotmod.dat"); ms = .5 * m["L"]
        if not os.path.exists(f) or m["Q"] > 2 or m["inc"] < 30: continue
        d = np.loadtxt(f, ndmin=2); r, V, e = d[:, 0], d[:, 1], d[:, 2]; vb = d[:, 3] * abs(d[:, 3]) + .5 * d[:, 4] * abs(d[:, 4]) + .7 * d[:, 5] * abs(d[:, 5]); k = (r > 0) & (V > 0) & (e < .1 * V) & (vb > 0)
        if k.sum() >= 3: R.append(dict(x=np.log10(ms), fd=m["fd"], r=r[k], V=V[k], vb=vb[k], b=1.10 * 10 ** (.506 * np.log10(m["mhi"]) - 3.293) / 2, sum=1.12 * ms + 1.28 * 1.33 * m["mhi"], mbar=ms + 1.33 * m["mhi"]))
    z = dict(np.load(os.path.join(E_, "eqp1_rings.npz"))); i = z["id"].astype(int); F = []      # the 164 discs of APF1 and WALLABY with their own measured curves, as GSH1 A2, ULM1 and EQP1 read them
    KEEP = {int(l.split(",")[0]) for l in open(os.path.join(H, "plg1_after_tilts.csv")).read().split("\n")[1:] if l and float(l.split(",")[7]) >= 40} if os.environ.get("PLG1_TILT") else None; TAG += "_tilt" if KEEP else ""      # PLG1_TILT=1: only discs whose image shows a tilt of 40 degrees or more; below that the catalogue's own authors find their tilts too high and speeds too low (APF1)
    for j in np.flatnonzero(z["kind"] == 1):
        k = (i == j) & (z["V"] > 0) & (z["st"] + z["gs"] > 1)
        if k.sum() >= 3 and (KEEP is None or int(j) in KEEP): F.append(dict(nm=int(j), x=z["ms"][j], fd=0, r=z["r"][k], V=z["V"][k], vb=(z["st"] + z["gs"])[k], b=1.10 * 10 ** (.506 * (z["mg"][j] - math.log10(1.33)) - 3.293) / 2, sum=1.12 * 10 ** z["ms"][j] + 1.28 * 10 ** z["mg"][j], mbar=10 ** z["ms"][j] + 10 ** z["mg"][j]))
    if os.environ.get("PLG1_H0"):      # PLG1_H0=1: every distance that rests on a Hubble constant (SPARC's Hubble flow 73, Apertif 75, WALLABY 70) moved to 67.4, as both footings have it
        W_ = {int(l.split(",")[0]): l.split(",")[2] for l in open(os.path.join(H, "plg1_after_tilts.csv")).read().split("\n")[1:] if l}; assert len(W_) > 150; TAG += "_h0"
        for t in R + F:
            f = (73 if t["fd"] == 1 else 67.4 if "nm" not in t else 75 if W_[t["nm"]] == "Apertif" else 70) / 67.4; t["x"] = t["x"] + 2 * math.log10(f)
            for k_, e_ in (("r", 1), ("vb", 1), ("b", 1), ("sum", 2), ("mbar", 2)): t[k_] = t[k_] * f ** e_
    for t in R + F: t["lg"], t["gb"], t["j"] = np.log10(t["V"] ** 2 / t["r"]), t["vb"] / t["r"], int(np.argmin(abs(np.log(t["r"] / t["b"])))); t["near"] = abs(math.log(t["r"][t["j"]] / t["b"])) < .36
    big = lambda t: [q for q in t if EF[0] + .284 <= q["x"] <= EF[-1] + .284]
    if mode == "edge":
        # is a0 the same in small and large discs when measured curves are read at their last point, with no line width in it? python3 plg1_after.py edge light | UniverseMachine | Simba | TNG100 | TNG300
        who = sys.argv[2]; sets = (("SPARC", big(R)), ("others", big(F)), ("both", big(R) + big(F))); mb = lambda q: math.log10(q["sum0"])
        for q in R + F: q["sum0"] = q["mbar"]
        if who == "light": h = weigh(STD); go = lambda q, r, v: np.mean([.5 * np.log10(v + halo(h["A"] + h["B"] * (desi(q["x"]) - 10.4), r, v, 0., s_)) for s_ in (False, True)], 0)
        else:
            p.UM = ums(); al = np.sort(np.log10(p.UM["obs_sm"].astype(float)))[::-1]; U = universe(who, al); t = big(R) + big(F); lr = np.array([q["r"][-1] for q in t]); mm = carry(U, desi(np.array([q["x"] for q in t])) + UMOFF, lr)[0]
            for q, m in zip(t, mm): q["hm"] = m
            go = lambda q, r, v: .5 * np.log10(v + G * 10 ** q["hm"] / r)
        for n, t in sets:
            x = np.array([mb(q) for q in t]); gb = np.array([q["gb"][-1] for q in t]); r = np.array([q["r"][-1] for q in t]); y = np.array([q["lg"][-1] for q in t]); f = np.array([2 * go(q, q["r"][-1:], q["vb"][-1:])[0] for q in t]) - np.log10(r); k = 4 if len(t) > 100 else 3; cut = np.quantile(x, np.arange(1, k) / k)
            def sl(i, z): c = np.digitize(x[i], cut); a = [med(z[i][c == j], gb[i][c == j]) for j in range(k)]; m = [np.median(x[i][c == j]) for j in range(k)]; return np.polyfit(m, a, 1)[0], a, m
            i0 = np.arange(len(t)); s0, a0_, m0 = sl(i0, y); s1, a1_, _ = sl(i0, f); D = np.array([(sl(i, y)[0], sl(i, f)[0]) for i in (rng.integers(0, len(t), len(t)) for _ in range(200))]); ey, ef, ed = D[:, 0].std(), D[:, 1].std(), (D[:, 1] - D[:, 0]).std()
            T[n] = dict(n=len(t), mb=m0, measured=(10 ** np.array(a0_)).tolist(), forecast=(10 ** np.array(a1_)).tolist(), slope=[s0, ey], slope_forecast=[s1, ef], apart=[s1 - s0, ed])
            P(f"{who:16s} {n:7s} {len(t):4d} discs, log ordinary mass " + " ".join(f"{v:5.2f}" for v in m0) + " | a0 (1e-10) measured " + " ".join(f"{10 ** v / 1e-10:.2f}" for v in a0_) + f", climb {s0:+.2f} +- {ey:.2f} | forecast " + " ".join(f"{10 ** v / 1e-10:.2f}" for v in a1_) + f", climb {s1:+.2f} +- {ef:.2f} | apart {s1 - s0:+.2f} +- {ed:.2f} by chance")
        save("plg1_after_edge_" + who + TAG, T); sys.exit()
    def five(t):
        lg, gb, w = (np.concatenate(v) for v in ([q["lg"] for q in t], [q["gb"] for q in t], [np.full(len(q["r"]), 1 / len(q["r"])) for q in t])); n = [q for q in t if q["near"]]; at = lambda f: np.array([f(q) for q in n])
        return np.array([ls(lg, gb, np.ones(len(lg))), ls(lg, gb, w), med(np.array([q["lg"][-1] for q in t]), np.array([q["gb"][-1] for q in t]))] + ([med(at(lambda q: q["lg"][q["j"]]), at(lambda q: q["gb"][q["j"]])), med(at(lambda q: 2 * math.log10(q["V"][q["j"]]) - math.log10(q["b"])), at(lambda q: G * q["sum"] / q["b"] ** 2))] if len(n) >= 8 else [np.nan] * 2)), len(n)
    P("a0 in 1e-10 m/s^2 by the law, in brackets the error in dex from drawing galaxies again. Stars at half a sun per sun of light (bulges 0.7); the ring of the wide samples is 1.1 hydrogen radii"); P("                                      number (at the ring) | all points alike | galaxies alike | last point | at that ring | there, ordinary matter added up as in the wide samples")
    for n, t in (("SPARC, star mass as in the light", big(R)), ("  distance by Hubble flow", [q for q in big(R) if q["fd"] == 1]), ("  distance any other way", [q for q in big(R) if q["fd"] != 1]), ("SPARC, all", R), ("other measured curves, same masses", big(F)), ("other measured curves, all", F)):
        a, k = five(t); e = np.nanstd([five([t[q] for q in rng.integers(0, len(t), len(t))])[0] for _ in range(40)], 0); T[n] = dict(n=len(t), ring=k, a=(10 ** a).tolist(), err=e.tolist()); P(f"  {n:36s} {len(t):4d} ({k:3d}) | " + " | ".join(f"{10 ** x / 1e-10:.2f} ({y:.3f})" for x, y in zip(a, e)))
    h = weigh(STD); P("the same places with halos weighed by light, no speed used (bare and squeezed halved), and in brackets log a0 of light less measured")
    for n, t in (("SPARC, star mass as in the light", big(R)), ("other measured curves, same masses", big(F)), ("both together", big(R) + big(F))):
        a = five(t)[0]; u = []
        for sq in (False, True): u.append(five([dict(q, lg=np.log10((q["vb"] + halo(h["A"] + h["B"] * (desi(q["x"]) - 10.4), q["r"], q["vb"], 0., sq)) / q["r"]), V=np.sqrt(np.maximum(q["vb"] + halo(h["A"] + h["B"] * (desi(q["x"]) - 10.4), q["r"], q["vb"], 0., sq), 1e-9))) for q in t])[0])
        u = np.mean(u, 0); T[n + ", light"] = dict(a=(10 ** u).tolist(), d=(u - a).tolist()); P(f"  {n:36s} {len(t):4d}       | " + " | ".join(f"{10 ** x / 1e-10:.2f} ({x - y:+.2f})" for x, y in zip(u, a)))
    vb = own(); K = (RAD, ~RAD); w = lambda v, b2, k: 10 ** read(v, b2, ALL, k) / 1e-10; T["wide"] = dict(both=w(LV, vb, K), widths=w(LV, vb, (RAD,)), desi=w(LV, vb, (~RAD,))); P(f"the wide samples' {len(S)} discs: {T['wide']['both']:.2f}; line widths {T['wide']['widths']:.2f}, DESI's speeds {T['wide']['desi']:.2f}")
    P("  what moves it: stars 0.1 dex lighter, heavier " + ", ".join(f"{w(LV, own(q), K):.2f}" for q in (-.1, .1)) + "; speeds 0.02 dex slower, faster " + ", ".join(f"{w(LV + q, vb, K):.2f}" for q in (-.02, .02)) + "; distances 0.02 dex nearer, farther " + ", ".join(f"{10 ** GA[int(np.argmin([abs(middle(LV - lawv(vb * 10 ** q, a, B * 10 ** q), ALL, K)) for a in GA]))] / 1e-10:.2f}" for q in (-.02, .02)))
    save("plg1_after_gap" + TAG, T)
if mode == "kinds":
    # the climb of a0 with mass for each kind of disc alone: line widths read at 1.1 hydrogen radii, DESI's speeds read further in. python3 plg1_after.py kinds light | UniverseMachine | Simba | TNG100 | TNG300
    who = sys.argv[2]; vb = own(); k0 = CL >= 0; T = {}; rng = np.random.default_rng(5); XK = {n: np.array([np.median(MBD[(CL == i) & k]) for i in range(6)]) for n, k in (("line widths", RAD), ("DESI", ~RAD))}
    if who == "light": h = weigh(STD); F_ = [.5 * np.log10(vb + halo(h["A"] + h["B"] * (LMD - 10.4), B, vb, 0., q)) for q in (False, True)]
    else: p.UM = ums(); al = np.sort(np.log10(p.UM["obs_sm"].astype(float)))[::-1]; U = universe(who, al); v = np.full(len(S), np.nan); v[k0] = .5 * np.log10(vb[k0] + G * 10 ** carry(U, LMD[k0] + UMOFF, B[k0])[0] / B[k0]); F_ = [v]
    GA = np.arange(-12.5, -8.9, .02)
    def med(lv, i): f = np.array([np.median(lv[i] - lawv(vb[i], a, B[i])) for a in GA]); return np.interp(0, -f, GA)
    for n, k in (("line widths", RAD), ("DESI", ~RAD)):
        I = [np.flatnonzero((CL == c) & k) for c in range(6)]; sl = lambda a: np.polyfit(XK[n] - XK[n].mean(), a, 1)[0]; m = np.array([med(LV, i) for i in I]); f = np.mean([[med(v, i) for i in I] for v in F_], 0); b = np.array([[sl([med(LV, j) for j in J]), sl(np.mean([[med(v, j) for j in J] for v in F_], 0))] for J in ([rng.choice(i, len(i)) for i in I] for _ in range(24))]); share = [np.median(vb[i] / 10 ** (2 * LV[i])) for i in I]
        T[n] = dict(n=[len(i) for i in I], x=XK[n].tolist(), ring=[float(np.median(B[i])) for i in I], share=np.array(share).tolist(), measured=(10 ** m).tolist(), forecast=(10 ** f).tolist(), climb=[sl(m), b[:, 0].std()], climb_forecast=[sl(f), b[:, 1].std()], apart=[sl(f) - sl(m), (b[:, 1] - b[:, 0]).std()])
        P(f"{who:16s} {n:12s} {sum(len(i) for i in I):5d} discs, ring (kpc) " + " ".join(f"{np.median(B[i]):.0f}" for i in I) + ", ordinary share there " + " ".join(f"{q:.2f}" for q in share) + " | a0 (1e-10) measured " + " ".join(f"{10 ** x / 1e-10:.2f}" for x in m) + f", climb {sl(m):+.2f} +- {b[:, 0].std():.2f} | forecast " + " ".join(f"{10 ** x / 1e-10:.2f}" for x in f) + f", climb {sl(f):+.2f} | apart {sl(f) - sl(m):+.2f} +- {(b[:, 1] - b[:, 0]).std():.2f} by chance")
    save("plg1_after_kinds_" + who, T)
if mode == "scale":
    # SPARC's star masses on DESI's scale. The frozen page takes 0.284 dex off all of them; in the wide samples the step between the two scales runs from +0.5 dex in small discs to -0.1 in the largest. Here SPARC's galaxies get the middle DESI mass of discs with their own star mass
    # python3 plg1_after.py scale light | UniverseMachine | Simba | TNG100 | TNG300
    who = sys.argv[2]; k = LMS > 9.3; L_ = {n: np.polyfit(LMS[k & q] - 10.4, LMD[k & q], 1) for n, q in (("radio", RAD), ("DESI", ~RAD))}; XS = Q.x.values + .284; maps = {"as frozen, 0.284 off": Q.x.values, "the middle of both kinds": np.mean([np.polyval(v, XS - 10.4) for v in L_.values()], 0), "radio discs' line": np.polyval(L_["radio"], XS - 10.4), "DESI discs' line": np.polyval(L_["DESI"], XS - 10.4)}
    r = Q.r.values; names, idx = np.unique(Q.n.values, return_inverse=True); gb = 10 ** QB; rng = np.random.default_rng(11); W = [np.bincount(rng.integers(0, len(names), len(names)), minlength=len(names))[idx].astype(float) for _ in range(150)]; base = [best(QG, w)[1] for w in W]; rm = lambda d, w=None: math.sqrt(np.average(d * d, weights=w)); gn = Q.groupby("n").x.first(); g3 = np.digitize(Q.x.values, np.quantile(gn.values, [1 / 3, 2 / 3])); last = r >= pd.Series(r).groupby(idx).transform("max").values * .999; T = {}
    if who == "light": h = weigh(STD); go = lambda x: np.mean([np.log10(gb + halo(h["A"] + h["B"] * (x - 10.4), r, Q.vb.values, 0., s) / r) for s in (False, True)], 0)
    else: p.UM = ums(); al = np.sort(np.log10(p.UM["obs_sm"].astype(float)))[::-1]; U = universe(who, al); go = lambda x: np.log10(gb + G * 10 ** carry(U, x + UMOFF, r)[0] / r ** 2)
    OUT.clear(); P(f"{who}: SPARC, {len(names)} galaxies, {len(Q)} points. DESI's star mass at one own star mass: " + "; ".join(f"{n} {v[1]:.2f} + {v[0]:.2f} (log own - 10.4)" for n, v in L_.items()) + f". Measured best a0 {10 ** BEST[0] / 1e-10:.2f}, by three groups of mass " + " ".join(f"{10 ** best(QG, (g3 == i) + 1e-9)[0] / 1e-10:.2f}" for i in range(3)))
    for n, x in maps.items():
        g = go(x); b = best(g); v = np.array([rm(QG - g, w) for w in W]) - base; a3 = [10 ** best(g, (g3 == i) + 1e-9)[0] / 1e-10 for i in range(3)]; T[n] = dict(a=10 ** b[0], spread=b[1], miss=rm(QG - g), mean=float(np.mean(QG - g)), last=float((QG - g)[last].mean()), less=[float(v.mean()), float(v.std())], three=a3); P(f"  {n:26s} own best a0 {10 ** b[0] / 1e-10:.2f}, spread {b[1]:.3f} | miss {rm(QG - g):.3f}, less the fitted law {v.mean():+.3f} +- {v.std():.3f} | mean {np.mean(QG - g):+.3f}, last points {(QG - g)[last].mean():+.3f} | a0 by mass " + " ".join(f"{a:.2f}" for a in a3))
    save("plg1_after_scale_" + who, T)
if mode == "sorted":
    # the climb in the wide samples when discs are sorted by ordinary mass (as the measured curves are), not by DESI's star mass. python3 plg1_after.py sorted light | UniverseMachine | Simba | TNG100 | TNG300
    who = sys.argv[2]; vb = own(); k0 = CL >= 0; T = {}; rng = np.random.default_rng(5); K = (RAD, ~RAD); GA = np.arange(-12.5, -8.9, .02)
    if who == "light": h = weigh(STD); F_ = [.5 * np.log10(vb + halo(h["A"] + h["B"] * (LMD - 10.4), B, vb, 0., q)) for q in (False, True)]
    else: p.UM = ums(); al = np.sort(np.log10(p.UM["obs_sm"].astype(float)))[::-1]; U = universe(who, al); v = np.full(len(S), np.nan); v[k0] = .5 * np.log10(vb[k0] + G * 10 ** carry(U, LMD[k0] + UMOFF, B[k0])[0] / B[k0]); F_ = [v]
    def med(lv, I): f = np.array([np.mean([np.median(lv[i] - lawv(vb[i], a, B[i])) for i in I]) for a in GA]); return np.interp(0, -f, GA)
    for n, y in (("DESI's star mass, as frozen", LMD), ("own star mass", LMS), ("ordinary mass", MBD)):
        cut = EF if n[0] == "D" else np.quantile(y[k0], np.linspace(0, 1, 7)); c = np.clip(np.digitize(y, cut) - 1, 0, 5); I = [[np.flatnonzero(k0 & (c == j) & k) for k in K] for j in range(6)]; x = np.array([np.mean([np.median(MBD[i]) for i in q]) for q in I]); sl = lambda a: np.polyfit(x - x.mean(), a, 1)[0]
        m = np.array([med(LV, q) for q in I]); f = np.mean([[med(v, q) for q in I] for v in F_], 0); b = np.array([[sl([med(LV, q) for q in J]), sl(np.mean([[med(v, q) for q in J] for v in F_], 0))] for J in ([[rng.choice(i, len(i)) for i in q] for q in I] for _ in range(16))])
        T[n] = dict(x=x.tolist(), measured=(10 ** m).tolist(), forecast=(10 ** f).tolist(), climb=[sl(m), b[:, 0].std()], climb_forecast=[sl(f), b[:, 1].std()], apart=[sl(f) - sl(m), (b[:, 1] - b[:, 0]).std()]); P(f"{who:16s} sorted by {n:28s} log ordinary mass " + " ".join(f"{q:.2f}" for q in x) + " | measured " + " ".join(f"{10 ** q / 1e-10:.2f}" for q in m) + f", climb {sl(m):+.2f} +- {b[:, 0].std():.2f} | forecast " + " ".join(f"{10 ** q / 1e-10:.2f}" for q in f) + f", climb {sl(f):+.2f} | apart {sl(f) - sl(m):+.2f} +- {(b[:, 1] - b[:, 0]).std():.2f} by chance")
    save("plg1_after_sorted_" + who, T)
