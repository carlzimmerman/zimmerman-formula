#!/usr/bin/env python3
"""KMP3, AFTER THE FACT: attempts to break the slope with ordinary causes. python3 -B -W ignore kmp3_after.py masses|place|who|turn   (canonical; alt moves with it within 0.002)
None of this votes. Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
from kmp3_lib import *
part = sys.argv[1]; a0 = A0["canonical"]; log = Log(f"kmp3_after_{part}.out"); big = L.Big(); T = discs(); R = {}; log("AFTER THE FACT, canonical:", part)
mk = lambda f=lambda d: d, **k: [Tab(f(T[t]), a0, big, **k) for t in NAMES]
def put(tag, r): R[tag] = r; log(f"{tag:52s} " + line(r)); return r
M = mk(); put("main", joint(M))
def relight(d, lms): d = d.copy(); d["lms"] = lms; d["mb"], d["x"] = L.mbx(d.lms, d.lmhi); return d[np.isfinite(d.lms) & (d.mb >= 9) & (d.mb <= 11.5)]
if part == "masses":
    def other(d, c):
        v = np.where(d.w1 > 0, np.log10(np.maximum(d.w1.astype(float), 1e-9) * d.D ** 2), np.nan) if c == "w1" else np.where((d.z_mag > 5) & (d.z_mag < 25), -.4 * (d.z_mag - 1.211 * d.ebv) + 2 * np.log10(d.D), np.nan); k = np.isfinite(v); b = np.polyfit(v[k], d.lms.values[k], 1); m = np.where(k, np.polyval(b, np.where(k, v, 0)), np.nan); return np.where(np.abs(m - d.lms) < .5, m, np.nan)
    for c, n in (("z", "star mass from z light alone"), ("w1", "star mass from WISE 3.4 micron light alone")): put(n, joint(mk(lambda d: relight(d, other(d, c)))))
    for c1 in (0., 1.5): put(f"colour slope of star mass {c1} (used: 0.75)", joint(mk(lambda d: relight(d, d.lms.values + (c1 - NUM["star_light"]["c1"]) * (d.gr.values - .6)))))
    put("colour taken out too", joint(mk(extra=("gr",)))); put("colour, size, line shape, Sersic taken out", joint(mk(extra=("gr", "size", "shape", "sersic"))))
    log("what goes with y at like mass, gas share, tilt and distance (per unit of y):")
    for lab, f in (("colour g-r", lambda d: d.gr.values), ("log disc size", lambda d: d["size"].values), ("log W20/W50", lambda d: d["shape"].values), ("log gas share", lambda d: d.x.values), ("log signal to noise", lambda d: np.log10(d.snr.values)), ("WISE less colour star mass", lambda d: other(d, "w1") - d.lms.values), ("z less colour star mass", lambda d: other(d, "z") - d.lms.values)):
        o = []
        for p in M:
            v = f(p.d); k = np.isfinite(v); X = p.X
            if lab == "log gas share": X = X[:, [i for i in range(X.shape[1]) if abs(np.corrcoef(X[:, i], p.d.x)[0, 1]) < .6]]
            Z = np.c_[p.y, X, dummies(p.g)][k]; q = np.linalg.lstsq(Z, v[k], rcond=None)[0]; r = v[k] - Z @ q; yr = p.y[k] - Z[:, 1:] @ np.linalg.lstsq(Z[:, 1:], p.y[k], rcond=None)[0]; o.append((q[0], r.std() / np.sqrt((yr ** 2).sum())) if r.std() > 1e-9 else (0, 1e9))
        w = np.array([1 / e ** 2 for _, e in o]); log(f"   {lab:28s} " + "; ".join(f"{n} {a:+.3f} +- {e:.3f}" for n, (a, e) in zip(NAMES, o) if e < 1e8) + f" | {w @ [a for a, _ in o] / w.sum():+.3f} +- {w.sum() ** -.5:.3f}")
    dm = .05; S = []
    for p in M: q = p.d.copy(); q["lms"] += dm * p.y; q["mb"], q["x"] = L.mbx(q.lms, q.lmhi); S.append((q[(q.mb >= 9) & (q.mb <= 11.5)]))
    r = joint([Tab(d, a0, big) for d in S]); g = r[-1]["q"] - R["main"][-1]["q"]; log(f"star masses raised by 0.05 dex per unit of y move the slope by {g:+.4f}: to make all of it, colour masses would have to be too high by {R['main'][-1]['q'] / g * .05:.2f} dex per unit of y")
elif part == "place":
    for r in (4., 16.): put(f"big galaxies within {r:.0f} Mpc", joint(M, None, [np.log10(1 + L.overmean(big.count(unit(p.d.ra, p.d.dec), p.D, p.own, r), p.D, p.use)[0]) for p in M]))
    for mk_, hi in ((-23.5, 110), (-24.5, 120)): b = L.Big(mk_); P = [Tab(T[t], a0, b) for t in NAMES]; put(f"big galaxies above M_K {mk_}, to {hi} Mpc", joint(P, [p.D <= hi for p in P]))
    def far(dD, real):
        U, S_ = [], []
        for p in M: D = p.D + dD; u = (D >= 10) & (D <= 132); N = np.zeros(len(D)); N[u] = big.count(unit(p.d.ra, p.d.dec)[u], D[u], [o for o, k in zip(p.own, u) if k]); U.append(u); S_.append(np.log10(1 + L.overmean(N, p.D, u)[0]))
        n = np.cumsum([0] + [len(p.d) for p in M]); dr = cubes(np.concatenate([p.pos for p in M])); return L.result([L.Slope(p.u_[u], y[u], p.S[u], p.s[u], np.c_[p.X, p.S * p.y][u] if real else p.X[u], p.g[u], p.pos[u], draws=[(c[n[i]:n[i + 1]][u], C) for c, C in dr]) for i, (p, u, y) in enumerate(zip(M, U, S_))])
    for dD in (-45, -35, -25, -15, 15, 25, 35, 45): put(f"crowding read {abs(dD)} Mpc {'nearer' if dD < 0 else 'farther'}", far(dD, False)); put("   with the disc's own crowding in the fit", far(dD, True))
    def recmb(d): D = np.maximum((d.cz.values + 369.8 * (unit(d.ra, d.dec) @ unit(np.array([167.942]), np.array([-6.944]))[0])) / 70, 1); d = d.copy(); f = 2 * np.log10(D / d.D.values); d["D"] = D; d["lmhi"] += f; d["size"] += f / 2; d = relight(d, d.lms.values + f); return d[(d.D >= 20) & (d.D <= 120)]
    for t in NAMES: d = T[t]; D = (d.cz.values + 369.8 * (unit(d.ra, d.dec) @ unit(np.array([167.942]), np.array([-6.944]))[0])) / 70; log(f"   {t}: listed distance less cz/70: middle {np.median(d.D - D):+.1f}, spread {np.std(d.D - D):.1f} Mpc")
    put("distance = cz (microwave background) / 70 for all", joint(mk(recmb)))
    cl = lambda p, ra, de, D, r: np.linalg.norm(p.pos - unit(np.array([ra]), np.array([de])) * D, axis=1) > r
    put("Coma, 20 Mpc round it, out", joint(M, [cl(p, 194.95, 27.98, 102., 20) for p in M])); put("Virgo, 25 Mpc round it, out", joint(M, [cl(p, 187.7, 12.4, 16.5, 25) for p in M])); put("Perseus-Pisces, 25 Mpc round it, out", joint(M, [cl(p, 30., 36., 72., 25) & cl(p, 49.9, 41.5, 74., 25) for p in M]))
    for lo, hi in ((0, 90), (90, 180), (180, 270), (270, 360)):
        try: put(f"right ascension {lo} to {hi}", joint(M, [((p.d.ra >= lo) & (p.d.ra < hi)).values for p in M]))
        except Exception as e: log(f"right ascension {lo} to {hi}: not done ({type(e).__name__})")
elif part == "who":
    md = np.median(np.concatenate([p.d.mb for p in M])); put(f"lighter half (log ordinary mass below {md:.2f})", joint(M, [p.d.mb.values < md for p in M])); put("heavier half", joint(M, [p.d.mb.values >= md for p in M])); put("gas-poor half for the mass", joint(M, [p.d.x.values < np.median(p.d.x) for p in M])); put("gas-rich half", joint(M, [p.d.x.values >= np.median(p.d.x) for p in M]))
    put("bluer half", joint(M, [p.d.gr.values < np.median(p.d.gr) for p in M])); put("redder half", joint(M, [p.d.gr.values >= np.median(p.d.gr) for p in M])); sh = [p.d["shape"].values for p in M[:2]]; 
    for lab, f in (("sharp-edged lines, half", lambda p: p.d["shape"].values < np.median(p.d["shape"])), ("soft-edged lines, half", lambda p: p.d["shape"].values >= np.median(p.d["shape"]))): r = joint(M[:2], [f(p) for p in M[:2]]); R[lab] = r; log(f"{lab:52s} " + line(r, ("T1", "T2")))
    for lo, hi in ((20, 60), (60, 90), (90, 120)): put(f"{lo} to {hi} Mpc", joint(M, [(p.D >= lo) & (p.D <= hi) for p in M]))
    def inter(p):
        z = lambda v: (v - v.mean()) / v.std(); m, x, t, l = [z(np.asarray(v, float)) for v in (p.d.mb, p.d.x, p.d.inc, np.log10(p.D))]; f = z(p.d.lmhi.values - 2 * np.log10(p.D)); p.X = np.c_[p.X, m * x, m * t, m * l, x * t, x * l, t * l, x ** 3, f * f, f ** 3]; p.clean(p.e); return p
    put("products of the terms and hydrogen flux out too", joint([inter(p) for p in mk()]))
    log("selection: a disc's line is lost if it is broad for its flux. Discs kept only if they would still pass with a line 1.3 / 1.6 times as broad")
    for f in (1.3, 1.6): put(f"   signal to noise above {10 * f ** .5:.1f}, all", joint(mk(lambda d: d[d.snr >= 10 * f ** .5])))
    log("mean reading (dex of kappa) in six steps of n, weighted; error = one spread over root number"); r = np.concatenate([(p.u_ * p.s / p.S) for p in M]); w = np.concatenate([(p.S / p.s) ** 2 for p in M]); n = np.concatenate([p.n for p in M]); r = r - np.average(r, weights=w); ed = np.quantile(n, np.arange(1, 6) / 6); R["steps"] = []
    for i in range(6): c = np.digitize(n, ed) == i; q = [float(np.median(n[c])), int(c.sum()), float(np.average(r[c], weights=w[c])), float(w[c].sum() ** -.5)]; R["steps"].append(q); log("   middle n %.2f, %d discs: %+.4f +- %.4f; in speed %+.2f per cent" % (*q, 100 * (10 ** (.22 * q[2]) - 1)))
elif part == "turn":
    rng = np.random.default_rng(3077); w = np.array([1 / o["err"] ** 2 for o in R["main"][:-1]]); w /= w.sum(); O = []
    for a in rng.uniform(15, 345, 300):
        t = np.radians(a); m = np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]]); O.append(sum(wi * p.slope(y=np.log10(1 + L.overmean(big.count(unit(p.d.ra, p.d.dec) @ m, p.D, None), p.D, p.use)[0]), boot=False).q() for wi, p in zip(w, M)))
    O = np.array(O); q = R["main"][-1]["q"]; log(f"the real galaxy sky turned about the poles by 300 random angles: mean {O.mean():+.4f}, scatter {O.std():.4f}; the real slope lies {(q - O.mean()) / O.std():+.2f} scatters away; as low or lower: {(O <= q).sum()} of 300; lowest {O.min():+.3f}"); R["turn"] = [O.mean(), O.std()]
log.close(); json.dump(R, open(os.path.join(HERE, f"kmp3_after_{part}.json"), "w"), indent=1, default=float)
