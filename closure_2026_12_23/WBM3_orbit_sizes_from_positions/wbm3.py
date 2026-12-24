#!/usr/bin/env python3
"""WBM3: orbit sizes from positions (rules: FROZEN_CRITERIA.md, f2f6632118).
  python3 -B wbm3.py count OUT          pairs per bin of separation with chance pairs taken away; K2            -> wbm3_counts.json
  python3 -B wbm3.py fit                K1, then the law from the counts                                        -> wbm3_fit.json
  python3 -B wbm3.py sky OUT NPROC      WBM2's skies again with that law; word by WBM2's reading                -> wbm3_sky.json
OUT is WBM2's scratch folder (pairs.npz). Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
import multiprocessing as mp
import numpy as np
from scipy.optimize import least_squares
HERE = os.path.dirname(os.path.abspath(__file__)); W2 = os.path.join(HERE, "..", "WBM2_every_repair_at_once"); sys.path.insert(0, W2)
EDGE = np.r_[np.exp(np.linspace(np.log(2), np.log(30), 12)), 30 * 2 ** .5, 60]; NB = 13; BREAK = (5.0, 15.0); ROWS = ("main", "G<15", "|b|>30", "R<0.3")
LA = np.linspace(0, np.log(200), 400)


# ------------------------------------------------------------------ counts
def count():
    import wbm2_data as D
    wbp = D.wbp; J = {}
    for s in "UR":
        S = np.load(os.path.join(D.W.EXT[s], "stage_A.npz"))
        F = np.load(os.path.join(D.ROOT, json.load(open(os.path.join(D.REL, "G8_primary_build.json")))["stage_F_dir"] if s == "U" else os.path.join(D.SH, "stage_F"), "stage_F.npz")); a, b, th, R = F["a"], F["b"], F["th"], F["R"]
        g = lambda f: (lambda v: (v[a].astype(float), v[b].astype(float)))(S[f])
        p, ep, G, ru, ipd = g("parallax"), g("parallax_error"), g("phot_g_mean_mag"), g("ruwe"), g("ipd_frac_multi_peak"); lat = np.abs(S["b"][a]); d1, d2 = 1000 / p[0], 1000 / p[1]; d = (d1 + d2) / 2
        sd = np.hypot(1000 * ep[0] / p[0] ** 2, 1000 * ep[1] / p[1] ** 2); sep = d1 * th / 1000; M = sum(wbp.mass_of_MG(G[i] - 5 * np.log10(d / 10)) for i in (0, 1)); lo, hi = (0, 250) if s == "U" else (250, 500)
        ok = (lat > 15) & (d >= lo) & (d < hi) & (np.abs(d1 - d2) < np.minimum(4 * sd, 8)) & (M > .464) & (M < 4.31)
        for i in (0, 1):
            ok &= (G[i] < 17) & (p[i] / ep[i] >= 40) & (ru[i] < 1.4) & (ipd[i] <= 2)
        r = np.clip(np.nan_to_num(R, nan=0, posinf=1), 0, 1)                    # no R beyond 30 kAU (DEPARTURES 1)
        w = 1 - r; b_ = np.digitize(sep, EDGE) - 1; x = np.abs(p[0] - p[1]) / np.hypot(*ep); z = ok & (sd < 8 / 3)
        pick = {"main": ok, "G<15": ok & (G[0] < 15) & (G[1] < 15), "|b|>30": ok & (lat > 30), "R<0.3": ok & (r < .3)}
        J[s] = {k: [[int((m & (b_ == j)).sum()), float(w[m & (b_ == j)].sum()), float(r[m & (b_ == j)].sum())] for j in range(NB)] for k, m in pick.items()}
        z0 = z & (sep >= 2) & (sep < 3); f0 = (x[z0] > 1.5).mean(); J[s]["K2"] = []
        for j in range(NB):
            m = z & (b_ == j); n = int(m.sum()); f = (x[m] > 1.5).mean(); f_c = (f - f0) / (.5 - f0); e = np.sqrt(max(f, .01) * (1 - f) / n + f0 * (1 - f0) / z0.sum()) / (.5 - f0); J[s]["K2"].append([n, float(f_c), float(e), float(r[m].mean())])
        print(s, "pairs 2 to 60 kAU:", int((ok & (sep > 2) & (sep < 60)).sum()), " beyond 1.5 sigma at 2 to 3 kAU: %.3f" % f0)
        for j in range(NB):
            n, w_, r_ = J[s]["main"][j]; k = J[s]["K2"][j]; print("  %5.1f to %5.1f kAU  pairs %5d  true %7.1f  chance by R %.3f  by parallax %+.3f +- %.3f  %s" % (EDGE[j], EDGE[j + 1], n, w_, k[3], k[1], k[2], "" if  abs(k[1] - k[3]) < 2 * k[2] else "K2 FAILS HERE"))
    json.dump(J, open(os.path.join(HERE, "wbm3_counts.json"), "w"), indent=1)


# ------------------------------------------------------------------ law
def projection(alpha, n=400_000, seed=3):
    """share of time and directions in which an orbit of size a shows in each bin of separation: matrix (size, bin)."""
    rng = np.random.default_rng(seed); e = rng.random(n) ** (1 / (1 + alpha)); m = rng.uniform(0, 2 * np.pi, n); E = m.copy()
    for _ in range(60):
        E = m + e * np.sin(E) if _ < 5 else E - (E - e * np.sin(E) - m) / (1 - e * np.cos(E) + 1e-9)
    u = np.sort(np.log((1 - e * np.cos(E)) * np.sqrt(1 - rng.uniform(-1, 1, n) ** 2) + 1e-12)); c = np.searchsorted(u, np.log(EDGE)[None, :] - LA[:, None]) / n
    return np.diff(c, axis=1)


def shape(la, x):
    """ln of dN/da for the law with slopes x, no jump."""
    b1, b2 = np.log(BREAK); return -x[0] * np.minimum(la, b1) - x[1] * np.clip(la - b1, 0, b2 - b1) - x[2] * np.maximum(la - b2, 0)


def expect(x, P):
    n = (np.exp(shape(LA, x) + LA)[:, None] * P).sum(0); return n / n.sum()


def fit(Q, P):
    """Q: list of (counts, covariance, bins used). Free: x1, x2, x3 and one total per sample."""
    L = [np.linalg.inv(np.linalg.cholesky(C)) for _, C, _ in Q]; t0 = [n.sum() for n, _, _ in Q]

    def res(v):
        out = []
        for i, (n, C, use) in enumerate(Q):
            m = expect(v[:3], P)[use]; out.append(L[i] @ (n - v[3 + i] * t0[i] * m / m.sum()))
        return np.concatenate(out)
    z = least_squares(res, np.r_[1.6, 1.6, 1.6, np.ones(len(Q))]); C = np.linalg.inv(z.jac.T @ z.jac); return z.x[:3], C[:3, :3], float(2 * z.cost), sum(len(n) for n, _, _ in Q) - 3 - len(Q)


def pack(c, use):
    c = np.array(c)[use]; n, w, r = c.T; return w, np.diag(n + (.03 * w) ** 2) + np.outer(r / 2, r / 2), use


def fits():
    J = json.load(open(os.path.join(HERE, "wbm3_counts.json"))); S = json.load(open(os.path.join(W2, "wbm2_shapes.json"))); al = float(np.interp(np.log(5), np.log([.6, 2.5, 8, 20]), S["all"]["corners"])); P = projection(al); out = {"alpha": al}
    use = {s: np.array([j for j in range(NB - 2) if abs(J[s]["K2"][j][1] - J[s]["K2"][j][3]) < 2 * J[s]["K2"][j][2]]) for s in "UR"}; print("bins used:", {s: use[s].tolist() for s in use})
    rng = np.random.default_rng(5); out["K1"] = []
    for x in ((1.6, 1.6, 1.6), (1.4, 1.8, 2.4)):
        V = []
        for _ in range(50):
            Q = []
            for s in "UR":
                w, C, u = pack(J[s]["main"], use[s]); m = expect(x, P)[u]; Q.append((rng.multivariate_normal(m / m.sum() * w.sum(), C), C, u))
            V.append(fit(Q, P)[0])
        V = np.array(V); m, e = V.mean(0), V.std(0, ddof=1) / 50 ** .5; ok = bool(np.all(np.abs(m - x) < 2 * e)); out["K1"].append(dict(planted=x, mean=m.round(3).tolist(), error=e.round(3).tolist(), ok=ok)); print("K1", out["K1"][-1])
    for nm, ss, row in (("main", "UR", "main"), ("near", "U", "main"), ("far", "R", "main"), ("G<15", "UR", "G<15"), ("|b|>30", "UR", "|b|>30"), ("R<0.3", "UR", "R<0.3")):
        x, C, c2, dof = fit([pack(J[s][row], use[s]) for s in ss], P); out[nm] = dict(x=x.tolist(), cov=C.tolist(), chi2=c2, dof=dof); print("%-7s x %s +- %s   chi2 %.1f for %d" % (nm, x.round(2), np.sqrt(np.diag(C)).round(2), c2, dof))
    Q = []
    for s in "UR":                                                       # to 60 kAU, the last two bins by parallax
        w, C, u = pack(J[s]["main"], use[s]); k = np.array(J[s]["K2"])[NB - 2:]; t = k[:, 0] * 0 + np.array(J[s]["main"])[NB - 2:, 0]; f = np.clip(k[:, 1], 0, 1); D = np.zeros((len(w) + 2,) * 2); D[:-2, :-2] = C; D[-2:, -2:] = np.diag(t + (.03 * t) ** 2 + (t * k[:, 2]) ** 2); Q.append((np.r_[w, t * (1 - f)], D, np.r_[u, NB - 2, NB - 1]))
    x, C, c2, dof = fit(Q, P); out["to 60 kAU"] = dict(x=x.tolist(), cov=C.tolist(), chi2=c2, dof=dof); print("%-7s x %s +- %s   chi2 %.1f for %d" % ("to 60", x.round(2), np.sqrt(np.diag(C)).round(2), c2, dof))
    x, C, c2, dof = fit([pack([[n, n, 0] for n, w, r in J[s]["main"]], use[s]) for s in "UR"], P); print("chance pairs left in: x", x.round(2)); json.dump(out, open(os.path.join(HERE, "wbm3_fit.json"), "w"), indent=1)


# ------------------------------------------------------------------ WBM2's skies with this law
def install():
    import wbm2 as X, read_wbm2 as V
    F = json.load(open(os.path.join(HERE, "wbm3_fit.json")))["main"]; x = np.array(F["x"]); e = np.sqrt(np.diag(F["cov"])); LAW = {"measured": x, "steeper": x + e * np.array([0, 1, 1])}; old = X.draw_sized

    def sized(pool, s, alpha, rng, lo, size):
        if size not in LAW:
            return old(pool, s, alpha, rng, lo, size)
        la = np.linspace(0, np.log(60), 300); f = lambda q: shape(q, LAW[size]) + 1.6 * q; o = X.draw(pool, s, alpha, rng, lo); todo = np.arange(len(s))
        top = np.maximum.accumulate(f(la)[::-1])[::-1]                   # greatest weight among the sizes a pair at s can have (a > s / 2)
        for _ in range(400):
            a = np.log(s[todo] / pool["u"][o[todo]]); keep = np.exp(f(a) - np.interp(np.log(np.maximum(s[todo] / 2, 1)), la, top)); todo = todo[rng.random(len(todo)) > keep]
            if not len(todo):
                break
            o[todo] = X.draw(pool, s[todo], alpha[todo], rng, lo)
        return o
    X.draw_sized = sized; return X, V, LAW


def sky(out, nproc):
    X, V, LAW = install()
    NEW = {"a: measured law, measured shapes": dict(size="measured"), "b: one error steeper, measured shapes": dict(size="steeper"), "a: measured law, published shapes": dict(size="measured", shape="published"), "b: one error steeper, published shapes": dict(size="steeper", shape="published")}
    X.CASES.update(NEW); Z = X.setup(out, ("U", "R")); X.GL["J"] = json.load(open(os.path.join(W2, "wbm2_shapes.json"))); G, J = {}, {"law": {k: v.tolist() for k, v in LAW.items()}}
    for s in "UR":
        G[s] = X.gammas(*X.W.arr({k: Z["%s_main|%s" % (s, k)] for k in X.W.COLS}), 32)
    with mp.get_context("fork").Pool(nproc) as P:
        for case in NEW:
            jobs = [(case, s, k, g) for k in range(X.NSKY) for g in X.GRAV for s in "RU"]; r = P.map(X.sjob, jobs, chunksize=1); S, z = {}, {}
            for (_, s, k, g), y in zip(jobs, r):
                for f in y["g"]:
                    S.setdefault((s, g[0], f), []).append(y["g"][f][0])
            for f in X.FOOTS:
                g = {s: G[s][f][0] for s in "UR"}; q = [V.joint(g, {s: np.array(S[s, h, f]) for s in "UR"}, f, "UR") for h in "NB"]; z[f] = dict(zN=round(q[0][0] / q[0][1], 2), zB=round(q[1][0] / q[1][1], 2), rN=round(q[0][0], 4), eN=round(q[0][1], 4), rB=round(q[1][0], 4), eB=round(q[1][1], 4))
            J[case] = dict(word=V.word(z), skies={"%s %s %s" % k: round(float(np.mean(v)), 4) for k, v in S.items()}, **z); print("%-40s %-18s" % (case, J[case]["word"]), "   ".join("%s zN %+.2f zB %+.2f" % (f, z[f]["zN"], z[f]["zB"]) for f in X.FOOTS), flush=True)
    json.dump(J, open(os.path.join(HERE, "wbm3_sky.json"), "w"), indent=1)


if __name__ == "__main__":
    {"count": lambda: count(), "fit": lambda: fits(), "sky": lambda: sky(sys.argv[2], int(sys.argv[3]))}[sys.argv[1]]()
