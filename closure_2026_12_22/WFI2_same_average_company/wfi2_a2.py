"""WFI2 addendum A2 (post hoc): blue = late-forming halo (low concentration at fixed halo mass) on top of light halo; and the N the law needs. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
import json, os, sys, time, pickle, multiprocessing as mp
import wfi2_lib as L
NS = (1.15, 2., 3., 4., 6.); L.WORLDS = [("IN", "canonical", 0.)] + [("LAW", f, N) for f in L.FT for N in NS]
import numpy as np, wfi2 as M
from scipy.stats import chi2 as CH
AG = (0., .3, .6, .8); SM = L.SM
def init():
    np.seterr(all="ignore"); T = L.cached("data", L.data); M.SKY = {s: L.prep(T, s, L.BASE) for s in SM}; M.SH = {s: M.share(M.SKY[s]) for s in SM}; M.MOCK = L.cached("mock", L.mock); M.SIM = {s: M.simprep(s, L.BASE) for s in SM}; MK = M.MOCK[0]
    for s in SM:
        for P, m in zip(M.SIM[s], MK): v = m["Vm"] / np.sqrt(L.A.G * m["Mv"] / m["Rv"]); x, y = np.log10(m["Mv"]), np.log(v); c = m["cen"]; r = y - np.polyval(np.polyfit(x[c], y[c], 2), x); P["age"] = (r / r[c].std())[P["host"]]
    M.MOCK = None
def colours(P, m, a, seed, sh):
    g = np.random.default_rng(seed).standard_normal(P["N"]); v = np.where(P["cen"], -m * P["res"] - a * P["age"] + np.sqrt(max(1 - m * m - a * a, 0)) * g, np.where(P["ss"] > -11, 9., -9.) + 1e-3 * g); b = np.zeros(P["N"], bool)
    for i in range(L.NR): k = np.flatnonzero(P["ir"] == i); b[k[v[k] > np.quantile(v[k], 1 - sh[i])]] = True
    return b
def job(z):
    s, a, m, d = z; PS = M.SIM[s]; r = L.table(PS, [colours(P, m, a, 100 * d + k, M.SH[s]) for k, P in enumerate(PS)], M.ones(PS), list(range(len(L.WORLDS)) if a == 0 else range(1 + len(NS) * 2))); return dict(y=r["y"], q=r["q"])
if __name__ == "__main__":
    t0 = time.time(); os.chdir(L.HERE); out = []; say = lambda t: (print(t, flush=True), out.append(t)); R = json.load(open("wfi2.json")); y = np.concatenate(R["y"]); q = [np.array(v) for v in R["q"]]; J = [(s, a, m, d) for a in AG for s in SM for m in np.linspace(0, np.sqrt(1 - a * a) - .02, 6) for d in range(4)]
    with mp.get_context("spawn").Pool(5, init) as p: Q = dict(zip(J, p.map(job, J, 2)))
    best = {}; res = {}
    for a in AG:
        l = [M.lines([Q[j] for j in J if j[1] == a and j[0] == s]) for s in SM]; E = np.concatenate([M.ev(l[k], q[k]) for k in range(3)], 1); C = np.array(R["canonical"]["cov"]); r = y - E[0]; c = float(r @ np.linalg.solve(C, r)); best[a] = c; qq = np.concatenate([[min(Q[j]["q"][i] for j in J if j[1] == a and j[0] == s) for i in range(3)] for s in SM])
        say(f"late-halo link {a}: IN lines " + " ".join(f"{v:+.3f}" for v in E[0]) + f"; chi-square of IN {c:.1f} for 9 (chance {CH.sf(c, 9):.1e}); weighted mean IN minus sky {float(np.ones(9) @ np.linalg.solve(C, -r) / np.linalg.solve(C, np.ones(9)).sum()):+.3f}"); res[a] = dict(IN=E[0].tolist(), chi2=c)
        for f in L.FT:
            k = 1 + len(NS) * L.FT.index(f) + 1; d = E[0] - E[k]; Ci = np.linalg.inv(np.array(R[f]["cov"])); e = (d @ Ci @ d) ** -.5; x = d @ Ci @ (y - E[k]) * e * e; say(f"    {f}: x {x:+.2f} +- {e:.2f} (N 2.0)")
        if a == 0: E0 = E
    say("sky offsets " + " ".join(f"{v:+.3f}" for v in y)); w = "LATE HALOS EXPLAIN IT" if any(CH.sf(c, 9) >= .05 for c in best.values()) else "LATE HALOS HELP BUT FALL SHORT" if best[0.] - min(best.values()) > 9 else "LATE HALOS DO NOT HELP"; say("word: " + w)
    for f in L.FT:
        k = 1 + len(NS) * L.FT.index(f); C = np.array(R[f]["cov"]); Ci = np.linalg.inv(C); g = np.linspace(np.log(.6), np.log(10), 400); P = np.array([[np.polyval(np.polyfit(np.log(NS), E0[k:k + len(NS), c], 3), v) for c in range(9)] for v in g]); ch = np.array([(y - p) @ Ci @ (y - p) for p in P]); i = ch.argmin(); ok = g[ch < ch[i] + 1]; say(f"{f}: one N for all nine: {np.exp(g[i]):.2f} [{np.exp(ok[0]):.2f}, {np.exp(ok[-1]):.2f}], chi-square {ch[i]:.1f} for 8; by class " + " ".join(f"{np.exp(np.interp(y[c], P[:, c], g)):.2f} [{np.exp(np.interp(y[c] - C[c, c] ** .5, P[:, c], g)):.2f}, {np.exp(np.interp(y[c] + C[c, c] ** .5, P[:, c], g)):.2f}]" for c in range(9))); res[f] = dict(N=float(np.exp(g[i])), lo=float(np.exp(ok[0])), hi=float(np.exp(ok[-1])), chi2=float(ch[i]))
    say(f"{time.time() - t0:.0f} s"); json.dump(dict(word=w, **{str(k): v for k, v in res.items()}), open("wfi2_a2.json", "w"), indent=0); open("wfi2_a2.out", "w").write("\n".join(out) + "\n")
