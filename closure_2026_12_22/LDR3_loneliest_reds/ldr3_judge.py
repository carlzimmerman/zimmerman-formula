#!/usr/bin/env python3
"""LDR3 the judge of the one-line fit: b = 0 with one level (the law on what a galaxy holds) against the line of simulated halos. python3 -B ldr3_judge.py -> forecast from invented skies, ldr3_forecast.out, tmp/ka.json. No real speed is read here. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import glob, json, os; import numpy as np; from scipy.stats import chi2; H3 = os.path.dirname(os.path.abspath(__file__)); T3 = os.path.join(H3, "tmp"); FT = ("canonical", "alt")
LO, HI, SB, SA = np.log(.65), np.log(1.05), .20, .15      # the law's level: stars alone to stars and 0.9 of gas; common error of any slope (weights, gas, star masses); level of the halos known to 15 per cent
def simline(nm, f, no="0", ar="2650", cut="-11", tag=""): q = np.array(json.load(open(os.path.join(T3, f"line_sim_{nm}_{no}_{ar}_{cut}{tag}.json")))[f]); return q[0], np.cov(q[1:].T)
def judge(y, C, f, no=("0", "0.1"), **k):
    """y: sample -> (a, b); C: sample -> 2x2 errors"""
    nm = sorted(y); v = np.concatenate([y[n] for n in nm]); N = len(v); K = np.zeros((N, N))
    for i, n in enumerate(nm): K[2 * i:2 * i + 2, 2 * i:2 * i + 2] = C[n]
    ub, ua = np.tile([0., 1.], len(nm)), np.tile([1., 0.], len(nm)); Kl = np.linalg.inv(K + SB ** 2 * np.outer(ub, ub)); L = np.linspace(LO, HI, 97); cl = [float((v - l * ua) @ Kl @ (v - l * ua)) for l in L]; a = min(cl); lev = float(np.exp(L[int(np.argmin(cl))])); best = None
    for n_ in no:
        m, Q = np.zeros(N), K + SB ** 2 * np.outer(ub, ub) + SA ** 2 * np.outer(ua, ua)
        for i, n in enumerate(nm): h, c = simline(n, f, n_, **k); m[2 * i:2 * i + 2] = h; Q[2 * i:2 * i + 2, 2 * i:2 * i + 2] += c
        b = float((v - m) @ np.linalg.solve(Q, v - m)); best = (b, n_) if best is None or b < best[0] else best
    d = best[0] - a; pl, ph = float(chi2.sf(a, N - 1)), float(chi2.sf(best[0], N)); w = "NEITHER" if pl < .01 and ph < .01 else "ONE CURVE OF THE LAW" if d >= 9 and pl > .01 else "ORDINARY HALOS' LINE" if d <= -9 and ph > .01 else "CANNOT TELL"; W = [1 / C[n][1, 1] for n in nm]; return dict(word=w, D=d, law=a, halo=best[0], noise=best[1], level=lev, pl=pl, ph=ph, b=float(np.dot(W, [y[n][1] for n in nm]) / sum(W)), eb=float(sum(W) ** -.5))
def mocks(nm, tr, no="0"): return np.array([x[:2] for g in sorted(glob.glob(os.path.join(T3, f"lm_{nm}_{tr}_{no}_*.json"))) for x in json.load(open(g))])
def mockcov(nm): return (np.cov(mocks(nm, "law").T) + np.cov(mocks(nm, "halo").T)) / 2
if __name__ == "__main__":
    O = []; P = lambda s: (print(s), O.append(s)); P(__doc__.split("python3")[0]); C = {n: mockcov(n) for n in "BC"}; json.dump({n: C[n].tolist() for n in C}, open(os.path.join(T3, "ka.json"), "w"))
    for n in "BC":
        q = mocks(n, "law"); P(f"sample {n}: planted level 0.76 and slope 0 in {len(q)} skies: back {np.exp(q[:, 0].mean()):.3f} and {q[:, 1].mean():+.2f} +- {q[:, 1].std() / len(q) ** .5:.2f}; scatter of one sky {q[:, 0].std():.2f} in ln level, {q[:, 1].std():.2f} in slope"); q = mocks(n, "halo"); h, _ = simline(n, "canonical"); P(f"   skies drawn from simulated halos: {np.exp(q[:, 0].mean()):.3f} and {q[:, 1].mean():+.2f}, the whole simulated sample {np.exp(h[0]):.3f} and {h[1]:+.2f}; scatter {q[:, 1].std():.2f}")
    rng = np.random.default_rng(6); P("share of 4,000 invented skies (B and C together, canonical) that get each word; every sky also gets the common errors of slope (0.20) and, for halos, level (0.15)")
    for tr, no in (("law", "0"), ("halo", "0"), ("halo", "0.1"), ("halo", "0.2")):
        M = {n: mocks(n, tr, no) for n in "BC"}; w, D = {}, []
        for _ in range(4000): u = rng.normal(0, [SA if tr == "halo" else .05, SB]); r = judge({n: M[n][rng.integers(len(M[n]))] + u for n in "BC"}, C, "canonical"); w[r["word"]] = w.get(r["word"], 0) + 1; D.append(r["D"])
        P(f"   truth {tr + (', ' + no + ' dex more noise' if tr == 'halo' else ', one level 0.76'):28s} D {np.median(D):+6.1f} [{np.percentile(D, 16):+.1f}, {np.percentile(D, 84):+.1f}]  " + ", ".join(f"{k} {v / 40:.1f} %" for k, v in sorted(w.items(), key=lambda x: -x[1])))
    open(os.path.join(H3, "ldr3_forecast.out"), "w").write("\n".join(O) + "\n")
