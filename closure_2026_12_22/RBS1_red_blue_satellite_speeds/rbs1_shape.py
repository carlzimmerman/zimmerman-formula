#!/usr/bin/env python3
"""RBS1 addendum A1: fall of the speeds with distance, law against halo at equal freedom. nice -n 10 python3 -W ignore -B rbs1_shape.py -> rbs1_shape.out, .json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json; from rbs1_core import *; from scipy.optimize import minimize; from scipy.stats import chi2; from multiprocessing import Pool
ED = np.array([30., 50, 75, 100, 130, 165, 205, 250, 300, 370, 450]); LR = np.linspace(np.log(3.), np.log(3e4), 700); RR = np.exp(LR); DL = LR[1] - LR[0]; T_ = np.linspace(0, 6.5, 260); SX = np.exp(np.linspace(np.log(28.), np.log(470.), 22)); OUT = []; P = lambda s="": (print(s, flush=True), OUT.append(s))
def nprof(n, ed, single=False):
    """(a1, a2, b) from ring counts by multinomial likelihood with projected profile"""
    Rm = np.exp(np.linspace(np.log(ed[0]), np.log(ed[-1]), 80)); t = np.cosh(T_)[None] * Rm[:, None]
    def cnt(q):
        a1, a2, b = q; y = (t / b) ** -a1 * (1 + t / b) ** (a1 - a2) * t; S = y.sum(1); c = np.r_[0, np.cumsum(.5 * ((S * Rm ** 2)[1:] + (S * Rm ** 2)[:-1]) * np.diff(np.log(Rm)))]; f = np.interp(np.log(ed), np.log(Rm), c); return np.diff(f) / f[-1]
    if single: g = np.linspace(1.5, 3, 61); L = [n @ np.log(cnt((x, x, 100.))) for x in g]; return (float(g[int(np.argmax(L))]),) * 2 + (100.,)
    best = min((minimize(lambda q: -(n @ np.log(np.maximum(cnt((q[0], q[0] + abs(q[1]), np.exp(q[2]))), 1e-12))) + 1e3 * max(0, .5 - q[0]) ** 2 + 1e3 * max(0, q[0] + abs(q[1]) - 4) ** 2 + 1e3 * max(0, q[2] - np.log(600)) ** 2 + 1e3 * max(0, np.log(40) - q[2]) ** 2, x0, method="Nelder-Mead", options=dict(maxiter=600)) for x0 in ((1.7, .8, 5.), (1.9, 1.5, 5.8))), key=lambda o: o.fun).x; return float(best[0]), float(best[0] + abs(best[1])), float(np.exp(best[2]))
def slos(acc, np_, beta):
    """sigma_los (km/s) at SX for acceleration acc(RR) in m/s^2"""
    a1, a2, b = np_; n = (RR / b) ** -a1 * (1 + RR / b) ** (a1 - a2); y = n * RR ** (2 * beta) * acc * RR * KPC; I = np.r_[np.cumsum((.5 * (y[1:] + y[:-1]) * DL)[::-1])[::-1], 0]; sr = I / (n * RR ** (2 * beta)); rr = np.minimum(np.cosh(T_)[None] * SX[:, None], RR[-1]); nn = (rr / b) ** -a1 * (1 + rr / b) ** (a1 - a2) * rr; nn = np.where(np.cosh(T_)[None] * SX[:, None] > RR[-1], 0, nn); return np.sqrt((nn * np.interp(np.log(rr), LR, sr) * (1 - beta * (SX[:, None] / rr) ** 2)).sum(1) / nn.sum(1)) / 1e3
def lawf(b, a0): return b / 2 + np.sqrt(b * b / 4 + a0 * b)
def a_law(M, e, a0): b = G * M * MS / (RR * KPC) ** 2; be = 0. if e == 0 else (e * a0) ** 2 / (a0 + e * a0); return lawf(b + be, a0) - (lawf(be, a0) if e else 0)
def a_halo(Ms, M200, cf): h = .7; c = 10 ** (.905 - .101 * np.log10(M200 * h / 1e12)) * cf; r200 = (3 * M200 * MS / (4 * np.pi * 200 * 3 * (70 / 3.0857e19) ** 2 / (8 * np.pi * G))) ** (1 / 3) / KPC; x = RR * c / r200; m = (np.log(1 + x) - x / (1 + x)) / (np.log(1 + c) - c / (1 + c)); return G * MS * (Ms + M200 * m) / (RR * KPC) ** 2
LMs = np.array([10.92, 11.02, 11.12, 11.25]); NN = np.exp(np.linspace(np.log(.3), np.log(12), 26)); EE = np.array([0., .004, .008, .012, .016, .02, .025, .03]); MM = np.exp(np.linspace(np.log(2e11), np.log(6e13), 30)); CF = np.array([.6, .7, .8, .9, 1., 1.15, 1.3, 1.45, 1.6]); BB = np.array([-.5, -.25, 0., .25, .5])
def tab(a):
    """predicted ln s in the rings on the model's grid: (n1, n2, rings)"""
    kind, foot, npf, beta, R, lm, w, rk, nk = a; A = A0[foot or "canonical"]; g1, g2 = (NN, EE) if kind == "law" else (MM, CF); o = np.zeros((len(g1), len(g2), nk)); il = np.clip(np.searchsorted(.5 * (LMs[1:] + LMs[:-1]), lm), 0, 3)
    for i, x in enumerate(g1):
        for j, y in enumerate(g2):
            s = np.zeros(len(R))
            for t in range(4): q = il == t; m = 10 ** LMs[t]; s[q] = np.interp(np.log(R[q]), np.log(SX), slos(a_law(x * m, y, A) if kind == "law" else a_halo(m, x * (m / 1e11) ** 1.4, y), npf, beta)) / Vh(LMs[t], "canonical")
            o[i, j] = [.5 * np.log(np.average(s[rk == k] ** 2, weights=w[rk == k])) for k in range(nk)]
    return o
def best(Tb, y, Ci, one=None):
    """chi-square minimum over the grid, refined by a parabola in the first number. y: (m, rings)"""
    Tt = Tb if one is None else Tb[:, one:one + 1]; d = y[:, None, None] - Tt[None]; X = np.einsum("...i,ij,...j->...", d, Ci, d); k = np.clip(X.argmin(1), 1, X.shape[1] - 2); m, e = np.ogrid[:len(X), :X.shape[2]]; a, b, c = X[m, k - 1, e], X[m, k, e], X[m, k + 1, e]; den = np.maximum(a - 2 * b + c, 1e-9); t = np.clip(.5 * (a - c) / den, -1, 1); v = b - .25 * (a - c) * t; j = v.argmin(1); r = np.arange(len(X)); return v[r, j], k[r, j] + t[r, j], j
def rings(c, p, ed, floor=False, seed=1):
    S = sample(c, p, R=(ed[0], ed[-1])); S["rg"] = ed; fl = None
    if floor: k = S["ok"][p["i"]] & (p["R"] > 500) & (p["R"] < 1000) & (p["dm"] >= 1) & (np.abs(p["dv"]) < 2000); b = np.linspace(0, 2000, 21); fl = {}; [fl.__setitem__(nm, (lambda v, x=.5 * (b[1:] + b[:-1]), y=np.maximum(h, 1) / h.sum() / 200.: np.interp(v, x, y))) for nm, h in ((nm, np.histogram(np.abs(p["dv"][k & (S["red"][p["i"]] == r)]), b)[0].astype(float)) for nm, r in (("red", True), ("blue", False)))]
    rng = np.random.default_rng(seed); M = draws(S, 400, rng); CW = np.array([cellw(S, m) for m in M]); nh = np.bincount(S["i"], minlength=len(S["ok"])); nk = len(ed) - 1; rk = np.clip(np.searchsorted(ed, S["R"], side="right") - 1, 0, nk - 1); o = {}
    for nm, sel in (("red", S["red"][S["i"]]), ("blue", ~S["red"][S["i"]])):
        i, R, dv, r = S["i"][sel], S["R"][sel], S["dv"][sel], rk[sel]; w = CW[:, i] / nh[i]; lm = S["lm"][i]; V = Vh(lm, "canonical"); s = np.zeros((len(w), nk)); n = np.zeros(nk)
        for k in range(nk): q = r == k; ss, f = fit(dv[q] / V[q], V[q], 2000., w[:, q], np.zeros(q.sum(), int), 1, None if fl is None else fl[nm](np.abs(dv[q]))); s[:, k] = np.log(ss); n[k] = w[0, q].sum() * (1 - f[0, 0])
        o[nm] = dict(y=s[0], C=np.cov(s[1:].T), n=n, R=R, lm=lm, w=w[0], rk=r, nk=nk, pairs=np.bincount(r, minlength=nk).tolist())
    return o
if __name__ == "__main__":
    c, p = load(), table(); FEET = ("canonical", "alt"); RES = {}; pool = Pool(6); P("RBS1 addendum A1: speeds against distance, law or halo, two free numbers each. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. D = chi-square(law) - chi-square(halo); above 9 HALO SHAPE, below -9 LAW SHAPE")
    VAR = [("main", ED, False, False), ("single power law for n(r)", ED, True, False), ("rings to 300 kpc", ED[:9], False, False), ("floor shape from 500 to 1000 kpc", ED, False, True)]; WD = lambda d: "HALO SHAPE" if d > 9 else "LAW SHAPE" if d < -9 else "CANNOT TELL"
    for nm, ed, single, fl in VAR:
        D = rings(c, p, ed, fl); jobs, key = [], []
        for q in ("red", "blue"):
            x = D[q]; npf = nprof(x["n"], ed, single); x["np"] = npf; ne = x["nk"]; x["Ci"] = np.linalg.inv(x["C"]) * (400 - ne - 2) / 399
            for b in (BB if nm == "main" else [0.]):
                for kd, f in (("law", "canonical"), ("law", "alt"), ("halo", "")): jobs.append((kd, f, npf, b, x["R"], x["lm"], x["w"], x["rk"], x["nk"])); key.append((q, kd, f, b))
        TB = dict(zip(key, pool.map(tab, jobs, chunksize=1)))
        if nm == "main":
            for q in ("red", "blue"): x = D[q]; P(f"{q}: pairs per ring {x['pairs']}; n(r) slopes {x['np'][0]:.2f} to {x['np'][1]:.2f}, turning at {x['np'][2]:.0f} kpc\n   s in rings {np.exp(x['y']).round(3).tolist()}\n   +-         {(np.exp(x['y']) * np.sqrt(np.diag(x['C']))).round(3).tolist()}")
        for f in FEET:
            tot = {}
            for q in ("red", "blue"):
                x = D[q]; y = x["y"][None]; L, H = TB[(q, "law", f, 0.)], TB[(q, "halo", "", 0.)]; l2, li, lj = best(L, y, x["Ci"]); h2, hi, hj = best(H, y, x["Ci"]); r = dict(law=float(l2[0]), halo=float(h2[0]), D=float(l2[0] - h2[0]), N=float(np.exp(np.interp(li[0], np.arange(len(NN)), np.log(NN)))), e=float(EE[lj[0]]), M200=float(np.exp(np.interp(hi[0], np.arange(len(MM)), np.log(MM)))), cf=float(CF[hj[0]]), p=[float(chi2.sf(v, x["nk"] - 2)) for v in (l2[0], h2[0])])
                r["one"] = float(best(L, y, x["Ci"], 0)[0][0] - best(H, y, x["Ci"], 4)[0][0])
                if nm == "main":
                    fb = {k: min((float(best(TB[(q, k, f if k == "law" else "", b)], y, x["Ci"])[0][0]), b) for b in BB) for k in ("law", "halo")}; r["freebeta"] = fb["law"][0] - fb["halo"][0]; r["betas"] = [fb["law"][1], fb["halo"][1]]; k = int(round(float(li[0]))); k2 = int(round(float(hi[0]))); r["yl"], r["yh"] = np.exp(L[k, lj[0]]).round(3).tolist(), np.exp(H[k2, hj[0]]).round(3).tolist(); rng = np.random.default_rng(9)
                    for tw, y0 in (("law", L[k, lj[0]]), ("halo", H[k2, hj[0]])): Y = rng.multivariate_normal(y0, x["C"], 40); d = best(L, Y, x["Ci"])[0] - best(H, Y, x["Ci"])[0]; r["twin_" + tw] = [float(d.mean()), float(np.mean(d < -9) if tw == "law" else np.mean(d > 9))]
                RES[f"{nm}|{f}|{q}"] = r; tot[q] = r
                P(f"[{f}] {nm}, {q}: chi-square law {r['law']:.1f} (N {r['N']:.2f}, e {r['e']:.3f} a0, p {r['p'][0]:.3f}{', BAD FIT' if r['p'][0] < .01 else ''}), halo {r['halo']:.1f} (M200 {r['M200']:.2e}, concentration x {r['cf']:.2f}, p {r['p'][1]:.3f}{', BAD FIT' if r['p'][1] < .01 else ''}); D {r['D']:+.1f} {WD(r['D'])}; one number each {r['one']:+.1f}" + (f"; beta free {r['freebeta']:+.1f} (beta {r['betas'][0]}, {r['betas'][1]})\n      law's rings {r['yl']}\n      halo's rings {r['yh']}\n      twins: law mocks mean D {r['twin_law'][0]:+.1f}, read LAW {r['twin_law'][1]:.2f}; halo mocks {r['twin_halo'][0]:+.1f}, read HALO {r['twin_halo'][1]:.2f}" if nm == "main" else ""))
            d = tot["red"]["D"] + tot["blue"]["D"]; RES[f"{nm}|{f}|both"] = d; P(f"[{f}] {nm}, both colours: D {d:+.1f} {WD(d)}; one number each {tot['red']['one'] + tot['blue']['one']:+.1f}" + (f"; beta free {tot['red']['freebeta'] + tot['blue']['freebeta']:+.1f}" if nm == "main" else ""))
    P("")
    for f in FEET:
        for q in ("red", "blue", "both"):
            g = lambda n: RES[f"{n}|{f}|{q}"] if q == "both" else RES[f"{n}|{f}|{q}"]["D"]; m = g("main"); o = [g(v[0]) for v in VAR[1:]] + ([RES[f"main|{f}|red"][k] + RES[f"main|{f}|blue"][k] for k in ("one", "freebeta")] if q == "both" else [RES[f"main|{f}|{q}"][k] for k in ("one", "freebeta")]); ch = sorted({WD(v) for v in o} - {WD(m)}); P(f"[{f}] WORD {q}: {WD(m)} (D {m:+.1f}; variants {min(o):+.1f} to {max(o):+.1f}){' [FRAGILE: also ' + ', '.join(ch) + ']' if ch else ''}")
    open(os.path.join(HERE, "rbs1_shape.out"), "w").write("\n".join(OUT) + "\n"); json.dump(RES, open(os.path.join(HERE, "rbs1_shape.json"), "w"), indent=0)
