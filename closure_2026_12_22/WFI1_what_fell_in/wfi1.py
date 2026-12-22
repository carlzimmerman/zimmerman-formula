"""WFI1 runner. python3 wfi1.py checks   -> checks 1 and 2, simulation only
             python3 wfi1.py real     -> main comparison, checks 3 and 4, needs, stress rows (first look at real speeds)
See FROZEN_CRITERIA.md. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, time, pickle, tempfile, warnings
import numpy as np
warnings.filterwarnings("ignore")
import wfi1_lib as L
from concurrent.futures import ProcessPoolExecutor
KB = ((1, 1), (2, 2), (3, 99)); SM = ("near", "far"); SIX = [(s, k) for s in SM for k in KB]; FT = ("canonical", "alt")
WORLDS = [("IN", "canonical", 0.)] + [("KIND", f, N) for f in FT for N in (2., 1.15)]; NG = np.array([.25, .5, .75, 1., 1.5, 2., 3., 4., 6., 9., 13., 19., 28.])
CACHE = os.path.join(os.environ.get("WFI_CACHE", tempfile.gettempdir()), "wfi1_mock.pkl"); CD = CACHE.replace("mock", "data"); W8 = 6
ROWS = {"main": {}, "colour .4": dict(strength=.4), "colour .6": dict(strength=.6), "margin 0": dict(iso=0.), "margin .3": dict(iso=.3), "pairs to 200": dict(rs=200.), "pairs to 500": dict(rs=500.), "window 1000": dict(W=1000.), "by brightness": dict(by="light"), "purer colours": dict(pure=True), "blue stars +.15": dict(shift=.15), "blue stars -.15": dict(shift=-.15), "no red companion": dict(clean=True), "flag 0 only": dict(flag0=True), "sim cut +.1": dict(dlc=.1), "sim cut -.1": dict(dlc=-.1)}
def load(p): return pickle.load(open(p, "rb"))
def sel(T, smp, kb, o, info): return L.select(T, smp, dict(o, kmin=kb[0], kmax=kb[1]), share=info["share"], colour=None if o["strength"] is None or T["kind"] == "data" else L.label(T, o["strength"]))
def info_of(D, smp, kb, o):
    A = L.select(D, smp, dict(o, kmin=0, kmax=99)); n = np.array([(A["ok"] & A["blue"]).sum(), (A["ok"] & ~A["blue"]).sum()], float); B = L.select(D, smp, dict(o, pure=False, kmin=0, kmax=99))["ok"].sum(); S = L.select(D, smp, dict(o, kmin=kb[0], kmax=kb[1])); sh = n / B
    return dict(share=(sh[0], sh[1] if o["pure"] else 1 - sh[0]), t=L.target(S), nb=int((S["big"] & S["blue"]).sum()), nr=int((S["big"] & ~S["blue"]).sum()), pairs=len(S["q"]))
def simjob(a):
    """lines, their errors, and (main row only) twins and needs for one of the six"""
    smp, kb, row, info, nb, extra, seed = a; o = dict(L.BASE, **ROWS[row]); MK = load(CACHE); t, W = info["t"], o["W"]; SS = [sel(T, smp, kb, o, info) for T in MK]; n = len(MK[0]["lm"]); rng = np.random.default_rng(seed)
    f = lambda mult=None: (lambda y: np.array([np.log(y[0][0] / y[0][1])] + [np.log(q[0] / y[0][1]) for q in y[1:]]))([L.mockwidths(MK, SS, t, W, *w, mult=mult) for w in WORLDS])
    ln = f(); B = np.array([f([np.bincount(rng.integers(0, n, n), minlength=n).astype(float)] * 3) for _ in range(nb)]); out = dict(ln=ln, se=B.std(0), wid=L.mockwidths(MK, SS, t, W)[:2], ns=[int((S["big"] & S["blue"]).sum()) for S in SS])
    if extra:
        out["twin"] = {}
        for iw, w in enumerate(WORLDS[:2]):
            q = []
            for it in range(60):
                T, S = MK[it % 3], SS[it % 3]; b, r = np.flatnonzero(S["big"] & S["blue"]), np.flatnonzero(S["big"] & ~S["blue"]); m = np.bincount(np.r_[rng.choice(b, info["nb"]), rng.choice(r, info["nr"])], minlength=n).astype(float); y = L.width(T, S, t, W, dv=L.world(T, S, *w), mult=m); q.append(np.log(y[0] / y[1]))
            out["twin"][w[0]] = np.array(q)
        out["law"] = {ft: np.array([L.mockwidths(MK, SS, t, W, "LAW", ft, N)[:2] for N in NG]) for ft in FT}
    return out
def datjob(a):
    smp, kb, row, info, nb, shuf, seed = a; o = dict(L.BASE, **ROWS[row]); D = load(CD); S = sel(D, smp, kb, o, info); rng = np.random.default_rng(seed); t, W = info["t"], o["W"]; y = L.width(D, S, t, W); B = np.array([L.width(D, S, t, W, mult=L.bootm(S, rng)) for _ in range(nb)]); out = dict(y=y, B=B[:, :2])
    if shuf:
        r = []; ce = L.cells(S); big = np.flatnonzero(S["big"]); od = big[np.argsort(ce[big], kind="stable")]; g = ce[od]
        for _ in range(shuf): p = od[np.lexsort((rng.random(len(od)), g))]; lab = S["blue"].copy(); lab[od] = S["blue"][p]; z = L.width(D, dict(S, blue=lab), t, W); r.append(np.log(z[0] / z[1]))
        out["shuf"] = np.array(r); q = np.flatnonzero(S["big"][D["I"]] & (np.abs(D["dv"]) > 1500) & (np.abs(D["dv"]) < 3000) & (D["R"] > 30) & (D["R"] < o["rs"]) & (D["lmj"] > L.SAMPLES[smp]["lc"])); w = L.hostw(S, t); q1 = S["q"]
        out["floor"] = [(float(w[D["I"][q]][S["blue"][D["I"][q]] == c].sum()), float(w[D["I"][q1]][S["blue"][D["I"][q1]] == c].sum() * (1 - y[2 if c else 3]))) for c in (True, False)]
    return out
def xfit(r, e, ln, se, iz):
    """x: 0 on the KIND line number iz, 1 on the IN line"""
    d = ln[:, 0] - ln[:, iz]; v = e ** 2 + (.5 * (se[:, 0] + se[:, iz])) ** 2; s2 = 1 / (d ** 2 / v).sum(); x = ((r - ln[:, iz]) * d / v).sum() * s2; return x, s2 ** .5, ((r - ln[:, iz] - x * d) ** 2 / v).sum()
def word(x, e, xs, es):
    if x - 2 * e > 1: return "MORE THAN WHAT FELL IN"
    if xs + 2 * es < 0: return "LESS THAN THE LAW"
    lo, hi = x - 2 * e, x + 2 * e
    if lo > 0: return "FOLLOWS WHAT FELL IN" if hi > 1 else "BETWEEN THE TWO"
    return "FOLLOWS THE KIND" if hi < 1 else "CANNOT TELL"
def words(r, e, ln, se):
    o = {}
    for i, ft in enumerate(FT): a, b = xfit(r, e, ln, se, 1 + 2 * i), xfit(r, e, ln, se, 2 + 2 * i); o[ft] = (word(a[0], a[1], b[0], b[1]), a, b)
    return o
def need(wd, law): return float(np.exp(np.interp(np.log(wd), np.log(law), np.log(NG), left=np.log(NG[0]), right=np.log(NG[-1]))))
if __name__ == "__main__":
    stage = sys.argv[1]; t0 = time.time(); say = lambda *a: print(*a, flush=True)
    if not os.path.exists(CACHE): pickle.dump(L.mock(), open(CACHE, "wb"))
    if not os.path.exists(CD): pickle.dump(L.data(), open(CD, "wb"))
    D = load(CD); inf = {(row, s, k): info_of(D, s, k, dict(L.BASE, **p)) for row, p in ROWS.items() for s, k in SIX}; del D
    if stage == "checks":
        rng = np.random.default_rng(1); ok = True; say("check 1: planted widths on a 15 per cent floor, real pair numbers")
        for s in (120., 200., 350.):
            d = []
            for (sm, k) in SIX:
                n = inf[("main", sm, k)]["pairs"]
                for _ in range(20): g = rng.normal(0, s, 2 * n); g = g[np.abs(g) < 1500][:int(.85 * n)]; v = np.r_[g, rng.uniform(-1500, 1500, n - int(.85 * n))]; d.append(L.fit(v, np.ones(len(v)), 1500.)[0] / s)
            ok &= abs(np.mean(d) - 1) < .03; say(f"  {s:.0f} km/s: back {np.mean(d):.3f} times, scatter {np.std(d):.3f}")
        with ProcessPoolExecutor(W8) as ex: R = list(ex.map(simjob, [(s, k, "main", inf[("main", s, k)], 60, True, 10 + i) for i, (s, k) in enumerate(SIX)]))
        ln, se = np.array([r["ln"] for r in R]), np.array([r["se"] for r in R]); say("\nlines (blue over red width) for the six: IN, KIND canonical 2.0 1.15, alt 2.0 1.15; error of the IN line; simulated widths blue red; blue hosts per line of sight")
        for (s, k), r in zip(SIX, R): say(f"  {s:4s} K {k[0]}-{k[1]:2d}: " + " ".join(f"{np.exp(v):.3f}" for v in r["ln"]) + f" | {r['se'][0]:.3f} | {r['wid'][0]:.0f} {r['wid'][1]:.0f} | {r['ns']}")
        say("\ncheck 2: twins of the real size"); e = np.array([[r["twin"][w].std() for r in R] for w in ("IN", "KIND")]); good = dict(IN="FOLLOWS WHAT FELL IN", KIND="FOLLOWS THE KIND"); zero = 0 * se
        for j, w in enumerate(("IN", "KIND")):
            c = {f: {} for f in FT}; xs = []
            for it in range(60):
                q = words(np.array([r["twin"][w][it] for r in R]), e[j], ln, zero)
                for f in FT: c[f][q[f][0]] = c[f].get(q[f][0], 0) + 1
                xs.append([q[f][1][0] for f in FT])
            say(f"  twin {w}: x {np.mean(xs, 0)[0]:.2f} +- {np.std(xs, 0)[0]:.2f} canonical, {np.mean(xs, 0)[1]:.2f} +- {np.std(xs, 0)[1]:.2f} alt; words {c}")
            tw = c["canonical"]; ok &= tw.get(good[w], 0) >= 48 and tw.get(good["KIND" if w == "IN" else "IN"], 0) <= 3
        json.dump(dict(passed=bool(ok)), open("wfi1_checks.json", "w")); say("\nchecks 1 and 2:", "PASS" if ok else "FAIL", f"({time.time() - t0:.0f} s)")
    if stage == "real":
        assert json.load(open("wfi1_checks.json"))["passed"]; res = {}
        with ProcessPoolExecutor(W8) as ex:
            fs = {(row, i): ex.submit(simjob, (s, k, row, inf[(row, s, k)], 60 if row == "main" else 16, False, 10 + i)) for row in ROWS for i, (s, k) in enumerate(SIX)}; fl = [ex.submit(simjob, (s, k, "main", inf[("main", s, k)], 2, True, 10 + i)) for i, (s, k) in enumerate(SIX)]
            fd = {(row, i): ex.submit(datjob, (s, k, row, inf[(row, s, k)], 300 if row == "main" else 100, 100 if row == "main" else 0, 50 + i)) for row in ROWS for i, (s, k) in enumerate(SIX)}
            sim = {k: v.result() for k, v in fs.items()}; dat = {k: v.result() for k, v in fd.items()}; law = [f.result() for f in fl]
        tab = {}
        for row in ROWS:
            r = np.array([np.log(dat[(row, i)]["y"][0] / dat[(row, i)]["y"][1]) for i in range(6)]); e = np.array([np.log(dat[(row, i)]["B"][:, 0] / dat[(row, i)]["B"][:, 1]).std() for i in range(6)]); tab[row] = (r, e, np.array([sim[(row, i)]["ln"] for i in range(6)]), np.array([sim[(row, i)]["se"] for i in range(6)]))
        r, e, ln, se = tab["main"]; W0 = words(r, e, ln, se); say("MAIN: widths blue and red (km/s), ratio with error, lines IN | KIND canonical 2.0 1.15 | alt 2.0 1.15 | simulated widths")
        for i, (s, k) in enumerate(SIX): y = dat[("main", i)]["y"]; b = dat[("main", i)]["B"].std(0); q = inf[("main", s, k)]; say(f"  {s:4s} K {k[0]}-{k[1]:2d}: blue {y[0]:.0f} +- {b[0]:.0f}, red {y[1]:.0f} +- {b[1]:.0f} | {np.exp(r[i]):.3f} +- {np.exp(r[i]) * e[i]:.3f} | {np.exp(ln[i, 0]):.3f} | {np.exp(ln[i, 1]):.3f} {np.exp(ln[i, 2]):.3f} | {np.exp(ln[i, 3]):.3f} {np.exp(ln[i, 4]):.3f} | {sim[('main', i)]['wid'][0]:.0f} {sim[('main', i)]['wid'][1]:.0f} | hosts {q['nb']} {q['nr']} pairs {q['pairs']}")
        from scipy.stats import chi2
        for f in FT: w, a, b = W0[f]; p = chi2.sf(a[2], 5); say(f"  {f}: x {a[0]:.2f} +- {a[1]:.2f} (0 law with N 2.0, 1 what fell in), x' {b[0]:.2f} +- {b[1]:.2f} (0 law with N 1.15); chi-square {a[2]:.1f} for 5, chance {p:.2f} -> {w}" + (" LINES DO NOT FIT" if p < .01 else "")); res[f] = dict(word=w, x=a[0], err=a[1], xs=b[0], errs=b[1], chi2=a[2], p=float(p))
        z = [dat[("main", i)]["shuf"] for i in range(6)]; m = np.array([q.mean() / (q.std() / 10) for q in z]); say("\ncheck 3, labels shuffled: mean ln ratio " + " ".join(f"{q.mean():+.3f}" for q in z) + "; in errors of the mean " + " ".join(f"{v:+.1f}" for v in m)); wt = 1 / np.array([q.std() for q in z]) ** 2; al = (np.array(z) * wt[:, None]).sum(0) / wt.sum(); c3 = abs(al.mean()) < 3 * al.std() / 10; say(f"  all six: {al.mean():+.4f} +- {al.std() / 10:.4f} -> {'PASS' if c3 else 'FAIL'}")
        say("check 4, pairs per matched host at 1500 to 3000 km/s against the fitted floor at 0 to 1500: " + "; ".join(f"{s} {k[0]}-{k[1]} blue {dat[('main', i)]['floor'][0][0] / max(dat[('main', i)]['floor'][0][1], 1e-9):.2f} red {dat[('main', i)]['floor'][1][0] / max(dat[('main', i)]['floor'][1][1], 1e-9):.2f}" for i, (s, k) in enumerate(SIX)))
        say("\nNEED in star masses at each company (width put on the law); brackets 16 to 84 per cent; last pair: the same reading of the simulated IN world"); nd = {}
        for f in FT:
            for i, (s, k) in enumerate(SIX):
                y, B, lw, wi = dat[("main", i)]["y"], dat[("main", i)]["B"], law[i]["law"][f], sim[("main", i)]["wid"]; o = [(need(y[c], lw[:, c]), *np.percentile([need(v, lw[:, c]) for v in B[:, c]], [16, 84])) for c in (0, 1)]; fc = [need(wi[c], lw[:, c]) for c in (0, 1)]; nd[f"{f} {s} {k[0]}"] = dict(blue=o[0], red=o[1], sim=fc)
                say(f"  {f:9s} {s:4s} K {k[0]}-{k[1]:2d}: blue {o[0][0]:.2f} [{o[0][1]:.2f}, {o[0][2]:.2f}]  red {o[1][0]:.2f} [{o[1][1]:.2f}, {o[1][2]:.2f}]  | simulated blue {fc[0]:.2f} red {fc[1]:.2f}")
        say("\nROWS: x and x' canonical, word | alt"); opp = {"FOLLOWS WHAT FELL IN": "FOLLOWS THE KIND", "FOLLOWS THE KIND": "FOLLOWS WHAT FELL IN"}; frag = {f: [] for f in FT}; weak = {f: [] for f in FT}; rows = {}
        for s, ix in (("near alone", slice(0, 3)), ("far alone", slice(3, 6))): tab[s] = tuple(v[ix] for v in tab["main"])
        for row, (r1, e1, l1, s1) in tab.items():
            q = words(r1, e1, l1, s1); rows[row] = {f: (q[f][0], *q[f][1], *q[f][2]) for f in FT}; say(f"  {row:17s}: " + " | ".join(f"{q[f][1][0]:.2f} +- {q[f][1][1]:.2f}, {q[f][2][0]:.2f} +- {q[f][2][1]:.2f} {q[f][0]}" for f in FT))
            for f in FT:
                if q[f][0] == opp.get(W0[f][0]): frag[f].append(row)
                elif q[f][0] != W0[f][0]: weak[f].append(row)
        for f in FT: res[f].update(fragile=frag[f], weaker=weak[f]); say(f"\n{f}: {W0[f][0]}" + (" [FRAGILE: " + ", ".join(frag[f]) + "]" if frag[f] else "") + ("" if c3 else " NOT EVALUABLE (check 3)") + "; other words in: " + (", ".join(weak[f]) or "none"))
        json.dump(dict(words=res, need=nd, rows=rows, check3=bool(c3), main=dict(r=r.tolist(), e=e.tolist(), lines=ln.tolist(), se=se.tolist())), open("wfi1.json", "w"), indent=1, default=float); say(f"({time.time() - t0:.0f} s)")
