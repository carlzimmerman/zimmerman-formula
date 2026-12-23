"""WFI18 part C: which pattern does the light deficit follow, ring by ring? python3 -W ignore -B wfi18_ring.py templates | mock | mutate | real (the first three read weights, counts and the cross shear only)
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing."""
import sys; A_ = sys.argv[1:]; sys.argv = [sys.argv[0], "x", "x"]
from wfi18_lib import *; SG = (0., .1, .2, .3); OUT = []; SKN = ("kids", "new"); PT = ("S", "D", "G", "E", "C", "N"); LAB = dict(S="one factor", D="lighter halos", G="gas pushed out", E="halo ends early", C="core", N="star-mass noise"); f2 = lambda x, d=2: " ".join(f"{v:.{d}f}" for v in np.atleast_1d(x)); TP = os.path.join(ST18, "templates.pkl"); GX = dict(GRID, S=np.array([.2, 1.5]), D=K, N=np.array(SG))
def P_(s=""): print(s, flush=True); OUT.append(s)
def templates():
    """[pattern][sky][number, class, ring] of simulated signals, and the cross-shear errors"""
    o = {k: {} for k in PT}; o["T"], o["v"] = {}, {}; tab = tables(); S_ = {n: Sky(n) for n in SKN}
    for sg in SG:
        sim = Sim("2720" + (f"_{sg}" if sg else ""))
        for n, s in S_.items():
            T = np.zeros((NC, NR)); t = {k: np.zeros((len(GX[k]), NC, NR)) for k in "DGEC"}; vv = np.zeros((NC, NR))
            for i in range(NC):
                k = np.flatnonzero(s.kl == i); W = s.W[k]; v = sim.weights(i, s.lm[k], W); T[i] = sim.halo(i, v); vv[i] = s.var(k)
                if sg: continue
                x, _ = tiltx(sim.C[i])
                for q, kk in enumerate(K): t["D"][q, i] = sim.halo(i, sim.weights(i, s.lm[k], W, np.exp(-kk * x)))
                for kd in "GEC":
                    for q, xx in enumerate(GX[kd]): t[kd][q, i] = changed(sim, i, v, kd, xx, tab)[0]
            if not sg: o["T"][n] = T; o["v"][n] = vv; o["S"][n] = GX["S"][:, None, None] * T[None]; [o[k].update({n: t[k]}) for k in "DGEC"]
            o["N"].setdefault(n, []).append(T)
    for n in SKN: o["N"][n] = np.array(o["N"][n])
    pickle.dump(o, open(TP, "wb"), 4)
class Pat:
    """one free number per pattern against 66 rings"""
    def __init__(s, o, C, sel=None):
        s.o = o; s.sel = np.ones(66, bool) if sel is None else sel; s.T = np.concatenate([o["T"][n].ravel() for n in SKN]); cl = np.tile(np.repeat(np.arange(NC), NR), 2); s.C = C + np.outer(s.T, s.T) * (.05 ** 2 * (cl[:, None] == cl) + .04 ** 2); s.Ci = np.linalg.inv(s.C[np.ix_(s.sel, s.sel)]); s.M = {}; s.g = {}
        for k in PT: A = np.concatenate([o[k][n].reshape(len(GX[k]), -1) for n in SKN], 1); u = np.linspace(0, len(A) - 1, 161); a = np.clip(u.astype(int), 0, len(A) - 2); f = (u - a)[:, None]; s.M[k] = (1 - f) * A[a] + f * A[a + 1]; s.g[k] = np.interp(u, np.arange(len(A)), GX[k])
    def chi(s, Y):
        """[pattern] -> chi-square [sky, number]"""
        Y = np.atleast_2d(Y)[:, s.sel]; o = {}; y2 = np.einsum("ij,jk,ik->i", Y, s.Ci, Y)
        for k in PT: M = s.M[k][:, s.sel]; o[k] = y2[:, None] - 2 * Y @ s.Ci @ M.T + np.einsum("ij,jk,ik->i", M, s.Ci, M)[None]
        return o
    def level(s, m):
        """mean over classes and skies of the amplitude at 60 to 300 kpc"""
        v = np.concatenate([s.o["v"][n].ravel() for n in SKN]); w = (np.tile(np.arange(NR), 6) < IN) / v; b = np.repeat(np.arange(6), NR); return np.array([(np.bincount(b, w * x * s.T) / np.bincount(b, w * s.T ** 2)).mean() for x in np.atleast_2d(m)])
def readable(P, g):
    """share of skies in which the wrong pattern (column) is worse by 9 than the planted one (row)"""
    L = np.linalg.cholesky(P.C); F = np.zeros((6, 6)); md = np.zeros((6, 6)); pl = {}
    for a, k in enumerate(PT):
        lv = P.level(P.M[k]); j = np.abs(lv - .655).argmin(); pl[k] = (P.g[k][j], lv[j]); Y = P.M[k][j] + g.standard_normal((400, len(P.C))) @ L.T; c = {q: x.min(1) for q, x in P.chi(Y).items()}
        for b, q in enumerate(PT): d = c[q] - c[k]; F[a, b], md[a, b] = np.mean(d >= 9), np.median(d)
    return F, md, pl
def sky_cov(n, s, comp=0, seed=77):
    Y, C = np.zeros(NC * NR), np.zeros((NC * NR,) * 2)
    for i in range(NC): k = np.flatnonzero(s.kl == i); y = s.y(k, redraws(s, k, seed + i), comp); q = slice(i * NR, (i + 1) * NR); Y[q] = y[0]; C[q, q] = np.cov(y[NP + 1:].T) * (NBT - 1) / (NBT - NR - 2)
    return Y, C
def speeds_io(nm):
    """ln of the pull inside 150 kpc over outside, sky less box, mean of the classes; jackknife error of the sky, and of the box (27 rooms, its error for the whole range scaled to halves of 60 and 40 per cent of the pairs)"""
    S, B = np.load(os.path.join(ST, f"sky_{nm}.npz")), boxes(nm, 0., (1, 2)); k = list(K).index(0.); d = lambda y: 2 * (y["y_inner"] - y["y_outer"]); b = lambda q: 2 * (B["Y"][2, k, q] - B["Y"][3, k, q]); j = 2 * (S["j_inner"] - S["j_outer"]); vb = 4 * jv(B["j"]) * (1 / .6 + 1 / .4); v = jv(j) + vb; w = 1 / v.reshape(3, 3); w /= w.sum(0); m = lambda x: (x.reshape(-1, 3, 3) * w).sum(1); eb = (w ** 2 * vb.reshape(3, 3)).sum(0); return m(d(S))[0], np.sqrt(jv(m(j)) + eb), math.sqrt(float(jv(m(j).mean(1)[:, None])[0]) + eb.sum() / 9), {q: m(b(i))[0] for i, q in ((0, 0.), (2, .5), (4, 1.))}
if __name__ == "__main__":
    np.seterr(all="ignore"); mode = A_[0]
    if mode == "templates": templates(); sys.exit()
    o = pickle.load(open(TP, "rb")); g = np.random.default_rng(18); rm = np.sqrt((ED[1:] ** 2 + ED[:-1] ** 2) / 2)
    P0 = Pat(o, np.diag(np.concatenate([o["v"][n].ravel() for n in SKN])))
    if mode == "mock":
        F, md, pl = readable(P0, g); P_("planted number and the light it gives at 60 to 300 kpc: " + "; ".join(f"{k} {LAB[k]} {pl[k][0]:.2f} -> {pl[k][1]:.3f}" for k in PT)); P_("predicted signal over the untouched simulation, mean of the skies, rings at " + f2(rm, 0) + " kpc")
        for k in PT:
            j = np.abs(P0.g[k] - pl[k][0]).argmin(); r = (P0.M[k][j] / P0.T).reshape(2, NC, NR).mean(0); P_(f"  {k} {LAB[k]:16s} " + " | ".join(f2(x) for x in r))
        P_("share of 400 skies in which the wrong pattern (column) is worse by 9; in brackets the middle difference. Rows: planted"); P_("     " + " ".join(f"{k:>12s}" for k in PT)); [P_(f"  {k}  " + " ".join(f"{F[a, b]:5.2f} ({md[a, b]:4.0f})" if a != b else "      -     " for b in range(6))) for a, k in enumerate(PT)]
        rd = {(PT[a], PT[b]): bool(F[a, b] >= .5 and F[b, a] >= .5) for a in range(6) for b in range(a)}; P_("READABLE PAIRS: " + (", ".join(f"{a}-{b}" for (a, b), x in rd.items() if x) or "none")); P_("not readable, final CANNOT TELL: " + (", ".join(f"{a}-{b}" for (a, b), x in rd.items() if not x) or "none")); json.dump([[a, b] for (a, b), x in rd.items() if x], open(os.path.join(HERE, "wfi18_pairs.json"), "w"))
        u = {n: speeds_io(n)[1:3] for n in ("desi", "fresh")}; P_("speeds, ln of (pull inside 150 kpc over outside), error of the mean: " + ", ".join(f"{n} {x[1]:.3f}" for n, x in u.items()))
    if mode in ("mutate", "real"):
        rd = {frozenset(x) for x in json.load(open(os.path.join(HERE, "wfi18_pairs.json")))}; Ys, Cs = [], np.zeros((66, 66)); Z = {n: Sky(n) for n in SKN}
        if mode == "mutate":
            for s in Z.values(): s.O, s.R = s.Rh[0].copy(), s.Rh[1] * 2
        for a, n in enumerate(SKN): y, c = sky_cov(n, Z[n]); Ys.append(y); q = slice(a * 33, a * 33 + 33); Cs[q, q] = c
        Y = np.concatenate(Ys); P = Pat(o, Cs)
        def grade(P, Y, lab):
            c = {k: x[0] for k, x in P.chi(Y).items()}; b = {k: (x.min(), P.g[k][x.argmin()]) for k, x in c.items()}; nd = int(P.sel.sum()) - 1; c0 = float((Y - P.T)[P.sel] @ P.Ci @ (Y - P.T)[P.sel]); w = {}
            for k in PT: riv = [q for q in PT if frozenset((k, q)) in rd]; w[k] = "RULED OUT" if chi2.sf(b[k][0], nd) < 1e-3 or any(b[k][0] - b[q][0] >= 9 for q in riv) else ""
            for k in PT: riv = [q for q in PT if frozenset((k, q)) in rd]; w[k] = w[k] or ("FAVOURED" if riv and len(riv) == 5 and all(w[q] == "RULED OUT" for q in riv) else "CANNOT TELL")
            P_(f"[{lab}] simulation as it is {c0:.1f} for {nd + 1}; " + "; ".join(f"{k} {LAB[k]} {b[k][0]:.1f} at {b[k][1]:.2f} (chance {chi2.sf(b[k][0], nd):.2g}) {w[k]}" for k in PT)); return w, b
        w, b = grade(P, Y, "all rings, both skies")
        if mode == "mutate": P_(("PASS" if not any(x == "FAVOURED" for x in w.values()) and float(Y @ np.linalg.inv(Cs) @ Y) < 110 else "FAIL") + f" random points for lenses: signal against nothing {float(Y @ np.linalg.inv(Cs) @ Y):.1f} for 66; no pattern may be favoured")
        else:
            r = Run(Z["kids"], Sim()); a = [r.c[i, "all"]["A"][0] for i in range(NC)]; P_(("PASS" if max(abs(np.array(a) - (.62, .74, .60))) < .01 else "FAIL") + f" WFI7's class amplitudes on KiDS {f2(a, 3)}")
            W = 1 / np.diag(Cs).reshape(2, NC, NR); y, t = Y.reshape(2, NC, NR), P.T.reshape(2, NC, NR); P_("rings at, kpc            " + " ".join(f"{x:9.0f}" for x in rm))
            for i in range(NC): R = (W * t * y)[:, i].sum(0) / (W * t * t)[:, i].sum(0); e = (W * t * t)[:, i].sum(0) ** -.5; P_(f"sky over simulated {NAMES[i]:6s}" + " ".join(f"{x:5.2f}+-{z:.2f}"[:10].rjust(9) for x, z in zip(R, e)))
            R = (W * t * y).sum((0, 1)) / (W * t * t).sum((0, 1)); e = (W * t * t).sum((0, 1)) ** -.5; P_("all classes              " + " ".join(f"{x:5.2f}+-{z:.2f}"[:10].rjust(9) for x, z in zip(R, e)))
            for k in PT: j = P.M[k][np.abs(P.g[k] - b[k][1]).argmin()].reshape(2, NC, NR); P_(f"  best {k} {LAB[k]:16s}" + " ".join(f"{x:9.2f}" for x in (W * t * j).sum((0, 1)) / (W * t * t).sum((0, 1))))
            ix = np.arange(66); ri, sk, cl = ix % NR, ix // 33, (ix % 33) // NR
            for lab, sel in (("KiDS", sk == 0), ("DECADE", sk == 1), ("without 60 to 95 kpc", ri > 1), ("to 550 kpc", ri < 9), ("light class", cl == 0), ("middle class", cl == 1), ("heavy class", cl == 2)): grade(Pat(o, Cs, sel), Y, lab)
            for n in ("desi", "fresh"): d, e3, e1, bx = speeds_io(n); z = {q: float(np.mean(d - v)) for q, v in bx.items()}; P_(f"[{n}] speeds: ln(pull inside 150 kpc over outside), sky less box, by class {f2(d - bx[.5])} +- {f2(e3)}; mean {z[.5]:+.3f} +- {e1:.3f} with half the orphans ({z[0.]:+.3f} with none, {z[1.]:+.3f} with all): " + ("SAME AS SIMULATED" if abs(z[.5]) < 3 * e1 else "LOWER INSIDE" if z[.5] < 0 else "LOWER OUTSIDE"))
    open(os.path.join(HERE, f"wfi18_ring_{mode}.out"), "w").write("\n".join(OUT) + "\n")
