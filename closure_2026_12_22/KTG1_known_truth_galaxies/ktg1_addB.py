"""KTG1 addendum B: the way of Bovy & Rix 2013, simplified to the vertical motion, on galaxies with known pulls.   python3 -B ktg1_addB.py DATA bk1|P|h277|m12i|agama   then   ... DATA words        kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing."""
import json, math, os, sys, warnings
import numpy as np
from scipy.optimize import minimize
import ktg1_core as C
warnings.simplefilter("ignore"); D, MODE = sys.argv[1:3]; ZE = np.arange(.3, 3.001, .1); ZC = .5 * (ZE[1:] + ZE[:-1]); VE = np.arange(0, 301., 10); VC = .5 * (VE[1:] + VE[:-1]); TH = range(0, 360, 30); H, NB = .4, 12; out = lambda n, o, l: (json.dump(o, open(f"ktg1_addB_{n}.json", "w"), indent=1), open(f"ktg1_addB_{n}.out", "w").write("\n".join(l) + "\n"), print("\n".join(l), flush=True))
def model(p, n, so):
    """share of stars per cell: n populations in one potential, plus outliers. p = ln disc, ln dark, n ln spreads, n - 1 log weights, logit outlier share."""
    S, r = np.exp(p[0]), np.exp(p[1]); phi = C.G2PI * 1e6 * (S * (np.sqrt(ZC ** 2 + H * H) - H) + 1e3 * r * ZC ** 2); w = np.exp(np.append(0, p[2 + n:1 + 2 * n])); w /= w.sum(); po = 1 / (1 + np.exp(-p[-1])); g = lambda s: (lambda x: x / x.sum())(np.exp(-.5 * (VC / s) ** 2)); m = 0
    for i in range(n): s = np.exp(p[2 + i]); d = np.exp(-phi / s ** 2); m = m + w[i] * np.outer(d / d.sum(), g(s))
    return (1 - po) * m + po * np.outer(np.ones(len(ZC)) / len(ZC), g(so))
K = lambda p: np.exp(p[0]) * C.HK / math.hypot(C.HK, H) + 2e3 * np.exp(p[1]) * C.HK
def fit(h, n, so, p0=None):
    N = h.sum(); f = lambda p: -np.sum(h * np.log(model(p, n, so) + 1e-300)) / N; s0 = math.sqrt(np.sum(h.sum(0) * VC ** 2) / N); st = [p0] if p0 is not None else [np.concatenate([[math.log(a), math.log(b)], [math.log(s0 * .8)] if n == 1 else np.log(s0 * np.array([.55, .9, 1.5])), np.zeros(n - 1), [-3.]]) for a, b in ((50, .008), (35, .015))]
    bd = [(math.log(3), math.log(250)), (math.log(1e-4), math.log(.05))] + [(math.log(5), math.log(150))] * n + [(-8, 8)] * (n - 1) + [(-9, 0)]; r = min((minimize(f, x, method="L-BFGS-B", bounds=bd, options=dict(maxiter=400, ftol=1e-10)) for x in st), key=lambda r: r.fun); return r.x
def grid(z, vz): k = np.abs(z) < 1; z = z - np.median(z[k]); vz = vz - np.mean(vz[(np.abs(z) > .3) & (np.abs(z) < 3) & (np.abs(vz) < 300)]); return np.histogram2d(np.abs(z), np.abs(vz), (ZE, VE))[0], z
def noise(hs, so, n, ps, w, seed):
    g = np.random.default_rng(seed); return np.std([np.average([K(fit(g.poisson(h).astype(float), n, s, p)) for h, s, p in zip(hs, so, ps)], weights=w) for _ in range(NB)], ddof=1)
def ring(b, dr=1.): k = np.abs(b["R"] - 8.2) < dr; return {a: v[k] for a, v in b.items()}
if MODE == "bk1":
    g = np.random.default_rng(3); p = np.log([48., .0071, 25.]); p = np.append(p, -3.5); t = K(p); m = model(p, 1, 100.); r = [K(fit(g.multinomial(3000, m.ravel()).reshape(m.shape).astype(float), 1, 100.)) for _ in TH]; ok = abs(np.mean(r) / t - 1) < .03; out("bk1", dict(true=t, read=r, ok=bool(ok)), [f"BK1 twelve draws of 3000 from the model, pull {t:.1f}: mean {np.mean(r):.1f} ({np.mean(r) / t - 1:+.1%}), scatter {np.std(r) / t:.1%}: {'PASS' if ok else 'FAIL'}"])
elif MODE == "P":
    Q = np.load(D + "/h277_snapshot/stars.npz"); s = C.cyl(Q["x"].T.astype(float), Q["v"].T.astype(float), {}); s["age"] = Q["age"]; s["met"] = Q["met"]; b = ring({a: s[a] for a in ("R", "z", "vz", "th", "age", "met")}); res, e, rows = [], [], []
    for t in TH:
        c = {a: v[C.near(b, t, 15)] for a, v in b.items()}; z = c["z"] - np.median(c["z"][np.abs(c["z"]) < 1]); hs, so, w, ps = [], [], [], []
        for a0, a1 in ((1, 3), (3, 5), (5, 7), (7, 9), (9, 14)):
            k = (c["age"] >= a0) & (c["age"] < a1); md = np.median(c["met"][k])
            for q in (k & (c["met"] <= md), k & (c["met"] > md)):
                i = q & (np.abs(z) > .3) & (np.abs(z) < 3); v = c["vz"] - np.mean(c["vz"][i]); hs.append(np.histogram2d(np.abs(z[i]), np.abs(v[i]), (ZE, VE))[0]); so.append(200. if np.mean(np.abs(z[i])) > .9 else 100.); w.append(hs[-1].sum())
        ps = [fit(h, 1, x) for h, x in zip(hs, so)]; k_ = [float(K(p)) for p in ps]; res.append(float(np.average(k_, weights=w))); e.append(float(noise(hs, so, 1, ps, w, int(t)))); rows.append(dict(pulls=k_, n=w, outliers=[float(1 / (1 + np.exp(-p[-1]))) for p in ps]))
    A = np.array([r["pulls"] for r in rows]); T = json.load(open("ktg1_truth.json"))["K"]; out("P", dict(true=T, places=res, e=e, rows=rows), [f"P, h277's own stars in ten populations: places " + " ".join(f"{x:.0f}" for x in res) + f" against {T:.1f}; mean {np.mean(res):.1f} ({np.mean(res) / T - 1:+.1%}), noise {np.sqrt(np.mean(np.square(e))) / T:.1%}", "   by population (ages 1-3, 3-5, 5-7, 7-9, 9-14; metal-poor, metal-rich half), mean over the places: " + " ".join(f"{x:.0f}" for x in A.mean(0)) + "; share of outliers " + " ".join(f"{x:.0%}" for x in np.mean([r["outliers"] for r in rows], 0)), f"   stars per population and place {np.min([r['n'] for r in rows]):.0f} to {np.max([r['n'] for r in rows]):.0f}"])
elif MODE in ("h277", "m12i", "agama"):
    S = C.load(D, MODE); b = ring({a: S[a][S["old"]] for a in ("R", "z", "vz", "th")}); T = dict(h277=json.load(open("ktg1_truth.json"))["K"], m12i=float(C.Pull(D + "/m12i_pull").kz(8.2)[0]) if MODE == "m12i" else 0, agama=C.kz(ring({a: S[a][S["red"] | S["old"]] for a in ("R", "z", "vR", "vp", "vz", "th")}), 0) if MODE == "agama" else 0)[MODE]; res, e, oo = [], [], []
    for t in TH: c = {a: v[C.near(b, t, 15)] for a, v in b.items()}; h, _ = grid(c["z"], c["vz"]); p = fit(h, 3, 100.); res.append(float(K(p))); oo.append(float(1 / (1 + np.exp(-p[-1])))); e.append(float(noise([h], [100.], 3, [p], [1], int(t))))
    out(f"M_{MODE}", dict(true=float(T), places=res, e=e, outliers=oo), [f"M, {MODE} star files, three populations and outliers: places " + " ".join(f"{x:.0f}" for x in res) + f" against {T:.1f}; mean {np.mean(res):.1f} ({np.mean(res) / T - 1:+.1%}), scatter {np.std(res) / T:.1%}, noise {np.sqrt(np.mean(np.square(e))) / T:.1%}; outliers {np.mean(oo):.1%}"])
elif MODE == "words":
    J = lambda n: json.load(open(f"ktg1_addB_{n}.json")); L, O = [], {}; s_of = lambda j: float(C.spread(np.array(j["places"]) / j["true"] - 1, np.array(j["e"]) / j["true"])); P, a = J("P"), J("M_agama"); m = np.mean(P["places"]) / P["true"] - 1; bk2 = abs(np.mean(a["places"]) / 96.9 - 1) < .05 and s_of(dict(a, true=96.9, places=(np.array(a["places"]) * 96.9 / np.mean(a["places"])).tolist())) < .04
    O["B1"] = "THE PAPER'S WAY READS TRUE" if abs(m) < .05 else ("THE PAPER'S WAY READS HIGH" if m > 0 else "THE PAPER'S WAY READS LOW"); L += ["KTG1 addendum B. Information only; adopts nothing; no gate word moves.", f"BK1 {'PASS' if J('bk1')['ok'] else 'FAIL'}; BK2 {'PASS' if bk2 else 'FAIL: no word from M'}", f"WORD B1: {O['B1']} (mean {m:+.1%})"]; s = s_of(P); use = {"h277 by P": s}; O["s"] = s; bar = math.hypot(2.2, 66.4 * s); L.append(f"error of one place, h277 by P, noise off: {s:.1%}; bar on 66.4: {bar:.1f}"); X = {"SYN18's action": (80.8, 86.4), "BLW's plain windows": (85.1, 91.4), "form B, exact field": (70.8, 75.0)}; O["bar"] = bar; O["B2"] = {}
    for n, x in X.items():
        for i, f in enumerate(("canonical", "alt")): o, d = (x[i] - 66.4) / 2.2, (x[i] - 66.4) / bar; w = "DID NOT FAIL BEFORE" if o < 3 else ("STILL FAILS" if d >= 3 else "NO LONGER FAILS"); O["B2"][f"{n} {f}"] = [o, d, w]; L.append(f"  WORD B2 {n:<20} [{f}] {x[i]}: {o:.1f} errors before, now {d:.1f}: {w}")
    L.append("beside it, no word:"); sm, sh = s_of(J("M_m12i")), s_of(J("M_h277"))
    for lab, q in (("h277 by P and the paper's own range (+- 3)", math.hypot(bar, 3)), (f"h277 by M ({sh:.1%})", math.hypot(2.2, 66.4 * sh)), (f"m12i by M ({sm:.1%})", math.hypot(2.2, 66.4 * sm))): L.append(f"  {lab}: bar {q:.1f}; distances canonical / alt: " + "; ".join(f"{n} {(x[0] - 66.4) / q:.1f} / {(x[1] - 66.4) / q:.1f}" for n, x in X.items())); O[lab] = q
    Q = np.load(D + "/h277_snapshot/stars.npz"); b = ring({k: v for k, v in C.cyl(Q["x"].T.astype(float), Q["v"].T.astype(float), {}).items() if k in ("R", "z", "vz", "th")}); h, _ = grid(b["z"], b["vz"]); r = float(K(fit(h, 1, 200.))); r3 = float(K(fit(h, 3, 200.))); O["lumped"] = [r, r3]; L.append(f"  the fault put back, all of h277's own stars read as ONE population: {r:.0f} against {P['true']:.1f} ({r / P['true'] - 1:+.0%}); as three: {r3:.0f}"); out("words", O, L)
