"""WFI2 addendum A7, part 2 (post hoc, information only): red and blue galaxies on the sky, each against the simulated red curve at its own company. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing."""
import os, multiprocessing as mp
import numpy as np, wfi2_lib as L, wfi2_a4 as A, wfi2_a4_law as W
from scipy.stats import chi2 as CH
NB, NR, nb, SM = L.NB, L.NR, A.nb, L.SM; NS = (1.15, 1.6, 2., 2.5, 3., 4., 5.5, 7.)
def raw(PS, bl, mu, wt=True):
    """ln speed and ln net company of the red and blue classes, pairs per red class"""
    Hr, Hb = np.zeros((NR, nb)), np.zeros((NB, nb)); kr, kb = np.zeros((2, NR)), np.zeros((2, NB))
    for P, b, m in zip(PS, bl, mu):
        r, u = ~b, P["ib"] >= 0; I = P["I"]; w = (P["w"] if wt else 1.) * m[I]; kr += [np.bincount(P["ir"][r], (m * P["Ka"])[r], NR), np.bincount(P["ir"][r], m[r], NR)]; s = u & b; kb += [np.bincount(P["ib"][s], (m * P["Ka"])[s], NB), np.bincount(P["ib"][s], m[s], NB)]
        k = r[I]; Hr += np.bincount(P["ir"][I[k]] * nb + P["b"][k], w[k], NR * nb).reshape(NR, nb); k = s[I]; Hb += np.bincount(P["ib"][I[k]] * nb + P["b"][k], w[k], NB * nb).reshape(NB, nb)
    f = lambda H: np.log([L.fith(h, A.W0)[0] if h.sum() > 5 else np.nan for h in H]); return f(Hr), np.log(np.maximum(kr[0] / kr[1], 1e-3)), f(Hb), np.log(np.maximum(kb[0] / kb[1], 1e-3)), Hr.sum(1)
def poly(r): s, k, _, _, n = r; g = (k > np.log(.02)) & np.isfinite(s); return np.polyfit(k[g], s[g], 2, w=np.sqrt(n[g])), g
def job(z):
    s, wt, a, ii = z; sky = A.SKY[("main", s)] if wt else NOW[s]; PS = A.SIM[("main", s)]; q0 = None; o = []
    for i in ii:
        m = np.ones(sky["N"]) if i < 0 else np.random.default_rng([91, i]).poisson(1., sky["N"]).astype(float); o.append(raw([sky], [sky["blue"]], [m]))
    return o
def red(z):
    """simulated red curve for a late link a, colours at the halo-mass strength nearest to the sky's company ratio"""
    s, a, q = z; PS = A.SIM[("main", s)]; best = None
    for m in A.ms_(a, 0.):
        for d in range(2):
            bl = [A.colours(P, m, a, 0., 1000 * d + i, A.SH[("main", s)]) for i, P in enumerate(PS)]; v = A.meas(PS, bl, [np.ones(P["N"]) for P in PS], A.KS[("main", s)]); e = ((v[1] - q) ** 2).sum()
            if best is None or e < best[0]: best = (e, raw(PS, bl, [np.ones(P["N"]) for P in PS]))
    return best[1]
def init():
    global NOW
    A.init(["main"]); T = L.cached("data", L.data); NOW = {s: A.prep(T, s, dict(wt=False), None, None) for s in SM}
if __name__ == "__main__":
    os.chdir(L.HERE); out = []; say = lambda t: (print(t, flush=True), out.append(t)); SC = np.load(os.path.join(L.CACHE, "wfi2_a4_sc.npy")); ND = 200
    with mp.get_context("spawn").Pool(4, init) as p:
        J = [(s, w, 0, list(range(i, i + 25))) for s in SM for w in (True, False) for i in range(0, ND, 25)] + [(s, w, 0, [-1]) for s in SM for w in (True, False)]; X = dict(zip([(j[0], j[1], j[3][0]) for j in J], p.map(job, J, 1))); O = p.map(A.j_sky, [(("main", s), [-1]) for s in SM], 1); Q = {s: O[i][0][1] for i, s in enumerate(SM)}
        R = {(s, a): r for (s, a), r in zip([(s, a) for s in SM for a in (0., .3)], p.map(red, [(s, a, Q[s]) for s in SM for a in (0., .3)], 1))}; JL = [(s, f, N, a) for a in (0., .3) for f in L.FT for N in NS for s in SM]; F = dict(zip(JL, p.map(W.job, JL, 1))); H = dict(zip([(s, a) for s in SM for a in (0., .3)], p.map(A.j_fam, [(("main", s), a, 0., -1) for s in SM for a in (0., .3)], 1)))
    for a in (0., .3):
        for w in (True, False):
            yb, Cb, yr, er, line = [], np.zeros((9, 9)), [], [], []
            for i, s in enumerate(SM):
                c, g = poly(R[(s, a)]); d = [x for k in range(0, ND, 25) for x in X[(s, w, k)]]; t = X[(s, w, -1)][0]; f = lambda x: x[2] - np.polyval(c, x[3]); y = f(t); D = np.array([f(x) for x in d]); yb.append(y); Cb[3 * i:3 * i + 3, 3 * i:3 * i + 3] = np.cov(D.T) + SC[0 if a < .2 else 1][3 * i:3 * i + 3, 3 * i:3 * i + 3]
                h = lambda x: x[0] - np.polyval(c, x[1]); k = (t[1] > np.log(.02)) & np.isfinite(t[0]); E = np.nanstd([h(x) for x in d], 0); W_ = 1 / E[k] ** 2; yr.append((h(t)[k] * W_).sum() / W_.sum()); er.append(np.std([(h(x)[k] * W_).sum() / W_.sum() for x in d if np.isfinite(h(x)[k]).all()])); line.append(A.ev(H[(s, a)], Q[s])[:3])
            yb, line, yr, er = np.concatenate(yb), np.concatenate(line), np.array(yr), np.array(er); Ci = np.linalg.inv(Cb); one = np.ones(9); m = lambda v: float(one @ Ci @ v / (one @ Ci @ one)); e = float(one @ Ci @ one) ** -.5
            say(f"late link {a}, {'weights for missed neighbours' if w else 'as observed'}: red galaxies' pull f " + ", ".join(f"{s} {np.exp(2 * x):.2f} +- {2 * np.exp(2 * x) * z:.2f}" for s, x, z in zip(SM, yr, er)) + f"; blue galaxies' offsets from the simulated red curve " + " ".join(f"{x:+.3f}" for x in yb) + f"; blue pull f {np.exp(2 * m(yb - line)):.2f} +- {2 * np.exp(2 * m(yb - line)) * e:.2f}, chi-square of blue halos with f 1 {float((yb - line) @ Ci @ (yb - line)):.1f} for 9, with f free {float((yb - line - m(yb - line)) @ Ci @ (yb - line - m(yb - line))):.1f} for 8")
            for ft in L.FT:
                c = np.array([(lambda r: float(r @ Ci @ r))(yb - np.concatenate([A.ev(F[(s, ft, N, a)], Q[s])[:3] for s in SM])) for N in NS]); n = np.linspace(np.log(NS[0]), np.log(NS[-1]), 400); cc = np.interp(n, np.log(NS), c); b = cc.argmin(); ok = np.exp(n[cc < cc[b] + 1]); say(f"    law on {ft}, blue alone, N " + " ".join(map(str, NS)) + ": " + " ".join(f"{x:.1f}" for x in c) + f" for 9; best N {np.exp(n[b]):.2f} [{ok[0]:.2f}, {ok[-1]:.2f}], chance {CH.sf(cc[b], 8):.3f}")
    open("wfi2_a7_alone.out", "w").write("\n".join(out) + "\n")
