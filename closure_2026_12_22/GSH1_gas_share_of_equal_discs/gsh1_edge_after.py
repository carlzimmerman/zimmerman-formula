#!/usr/bin/env python3
"""GSH1 addendum A2, attacks after the fact on "edge minus inside goes with gas share". Changes no word.
python3 -B gsh1_edge_after.py field | shape | control      field: the law's field equation solved in each fresh disc, instead of the formula at each point
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, math; sys.dont_write_bytecode = True
import gsh1_edge as E, numpy as np
A, P, D, HERE, L10, S = E.A, E.P, E.D, E.HERE, E.L10, E.S
G_ = P.G; ft0 = "canonical"
class Field:
    """axisymmetric grid in units of the last radius; one factorisation for all galaxies. Newton, then QUMOND's or AQUAL's equation with the law's own function"""
    def __init__(s, out=25.0):
        import scipy.sparse as sp, scipy.sparse.linalg as la
        def grow(d, n, q, top):
            e = list(np.arange(n + 1) * d)
            while e[-1] < top: d *= q; e.append(e[-1] + d)
            return np.array(e)
        s.re, s.ze = grow(0.02, 75, 1.07, out), grow(0.008, 8, 1.09, out); s.r, s.z = 0.5 * (s.re[1:] + s.re[:-1]), 0.5 * (s.ze[1:] + s.ze[:-1]); s.nr, s.nz = len(s.r), len(s.z); s.dr, s.dz = np.diff(s.re), np.diff(s.ze); R, Z = np.meshgrid(s.r, s.z, indexing="ij"); s.R, s.Z = R, Z; s.vol = (s.r * s.dr)[:, None] * s.dz
        s.ar = s.re[1:, None] * s.dz / np.r_[np.diff(s.r), s.re[-1] - s.r[-1]][:, None]; s.az = (s.r * s.dr)[:, None] / np.r_[np.diff(s.z), s.ze[-1] - s.z[-1]]; k = np.arange(s.nr * s.nz).reshape(s.nr, s.nz); d = np.zeros((s.nr, s.nz)); I, Jj, V = [], [], []
        for a, b, w in ((k[:-1], k[1:], s.ar[:-1]), (k[:, :-1], k[:, 1:], s.az[:, :-1])): I += [a.ravel(), b.ravel()]; Jj += [b.ravel(), a.ravel()]; V += [w.ravel(), w.ravel()]; d.ravel()[a.ravel()] -= w.ravel(); d.ravel()[b.ravel()] -= w.ravel()
        d[-1] -= s.ar[-1]; d[:, -1] -= s.az[:, -1]; s.lu = la.splu(sp.csc_matrix((np.r_[np.concatenate(V), d.ravel()], (np.r_[np.concatenate(I), k.ravel()], np.r_[np.concatenate(Jj), k.ravel()])))); s.bR = np.hypot(s.re[-1], s.z), np.hypot(s.r, s.ze[-1])
    def poisson(s, src, pot):
        """src = integral of the source per cell; pot(R) = potential on the outer edge"""
        q = src.copy(); s.b = pot(s.bR[0]), pot(s.bR[1]); q[-1] -= s.ar[-1] * s.b[0]; q[:, -1] -= s.az[:, -1] * s.b[1]; return s.lu.solve(q.ravel()).reshape(s.nr, s.nz)
    def grad(s, f):
        """outward slopes on the outer r faces and upper z faces, each with the full strength there"""
        gr = np.vstack([np.diff(f, axis=0) / np.diff(s.r)[:, None], ((s.b[0] - f[-1]) / (s.re[-1] - s.r[-1]))[None]]); gz = np.hstack([np.diff(f, axis=1) / np.diff(s.z), ((s.b[1] - f[:, -1]) / (s.ze[-1] - s.z[-1]))[:, None]]); cr = 0.5 * (gr + np.vstack([np.zeros((1, s.nz)), gr[:-1]])); cz = 0.5 * (gz + np.hstack([np.zeros((s.nr, 1)), gz[:, :-1]])); up = lambda a, ax: 0.5 * (a + np.concatenate([np.take(a, range(1, a.shape[ax]), ax), np.take(a, [-1], ax)], ax)); return gr, gz, np.hypot(gr, up(cz, 0)), np.hypot(gz, up(cr, 1)), cr
    def div(s, fr, fz): a = s.re[1:, None] * s.dz * fr; b = (s.r * s.dr)[:, None] * fz; return a - np.vstack([np.zeros((1, s.nz)), a[:-1]]) + b - np.hstack([np.zeros((s.nr, 1)), b[:, :-1]])
    def solve(s, sig, a0, h=0.03, aq=0):
        """sig(r) in units with G = 1 and last radius 1; returns midplane pull: Newton, formula, field"""
        rho = sig(s.r)[:, None] * np.exp(-0.5 * (s.z / h) ** 2); rho *= (sig(s.r) * 0.5 / np.maximum((rho * s.dz).sum(1), 1e-300))[:, None]; src = 4 * math.pi * rho * s.vol; M = 4 * math.pi * float((rho * s.vol).sum()); f = s.poisson(src, lambda R: -M / R); gr, gz, nr_, nz_, cr = s.grad(f); nu = lambda g: 0.5 + np.sqrt(0.25 + a0 / np.maximum(g, 1e-300)); t = np.geomspace(0.5, 40 * s.re[-1], 4000); gm = M / t ** 2; gm = gm * nu(gm); c = np.r_[0, np.cumsum(0.5 * (gm[1:] + gm[:-1]) * np.diff(t))]; pot = lambda R: np.interp(R, t, c - c[-1]); F = s.poisson(s.div(nu(nr_) * gr, nu(nz_) * gz), pot); gN = cr[:, 0]
        for _ in range(aq): q = s.grad(F); mu = lambda g: g / (a0 + g); F = s.poisson(src + s.div((1 - mu(q[2])) * q[0], (1 - mu(q[3])) * q[1]), pot)
        return gN, gN * nu(gN), s.grad(F)[4][:, 0]
def fresh(how="half"): L = E.atlas(); return E.prep(E.apertif(L) + E.wallaby(L), how)
def keep(G):
    """hydrogen profiles are needed again: taken where mk() is called"""
KEEP = {}; old = E.mk
def mk(n, D_, a, r, V, eV, hr, hs, MHI, src): KEEP[n] = (np.array(hr) * D_ * 1e3 / 206264.8, np.array(hs) * 1.33e6); return old(n, D_, a, r, V, eV, hr, hs, MHI, src)
E.mk = mk
def corr(F, g, a0, aq=0):
    """log10 V(field) - log10 V(formula) at the galaxy's rings"""
    rl = g["r"][-1]; hr, hs = KEEP[g["n"]]; e = hr[-1] + 0.5 * (hr[-1] - hr[-2]); sg = lambda x: (g["Ms"] / (2 * math.pi * g["Rd"] ** 2) * np.exp(-x * rl / g["Rd"]) + np.where(x * rl <= e, np.interp(x * rl, hr, hs), 0)); u = G_ / rl; k = 1e4   # speeds in km/s: pull V^2/r in units of 1/last radius
    gN, gA, gF = F.solve(lambda x: sg(x) * rl ** 2 * G_ / rl / 1e4, a0 * rl / 1e4, aq=aq); return np.interp(g["r"] / rl, F.r, 0.5 * L10(np.maximum(gF, 1e-9) / np.maximum(gA, 1e-9)))
def fit(d, G, cov=None, step=0.5):
    """robust slope of d on x with own level per mass step and, if given, further columns"""
    x, mb = np.array([g["x"] for g in G]), np.array([g["mb"] for g in G]); j = np.floor((mb - 9) / step).astype(int); n = np.bincount(j); k = n[j] >= 5; C = np.stack([x, mb] + (list(cov) if cov is not None else []), 1)[k]; y, j = d[k], j[k]; q = lambda a, w: a - (np.bincount(j, w * a) / np.maximum(np.bincount(j, w), 1e-12))[j]
    def go(w0):
        w = w0.copy()
        for _ in range(25): X = np.stack([q(c, w) for c in C.T], 1); p = np.linalg.lstsq((X.T * w) @ X, (X.T * w) @ q(y, w), rcond=None)[0]; r = q(y, w) - X @ p; s = 1.4826 * np.median(abs(r)); w = w0 * np.minimum(1, 1.5 * s / np.maximum(abs(r), 1e-9))
        return p
    p = go(np.ones(len(y))); rng = np.random.default_rng(5); B = np.array([go(np.bincount(rng.integers(0, len(y), len(y)), minlength=len(y)).astype(float)) for _ in range(200)]); return p, B.std(0)
fit_one = lambda d, G: float(A.beta(d, np.array([g["x"] for g in G]), np.array([g["mb"] for g in G]), None, 0.5, 5))
sh = lambda p, e, i=0: f"{p[i]:+.3f} +- {e[i]:.3f}"
if __name__ == "__main__":
    mode = sys.argv[1]; G = fresh(); S.L.clear()
    if mode == "field":
        F = Field(); S(f"grid {F.nr} x {F.nz}"); a0 = P.A0[ft0]
        for ft in P.A0:
            a0 = P.A0[ft]; C = [corr(F, g, a0) for g in G]; ce, ci = np.array([c[-1] for c in C]), np.array([np.median(c[g["i"]]) for c, g in zip(C, G)]); e, i = E.misses(G, "law", a0); S(f"[{ft}] field over formula, dex of speed: edge middle {np.median(ce):+.4f} (16 to 84: {np.percentile(ce, 16):+.4f} {np.percentile(ce, 84):+.4f}), inside {np.median(ci):+.4f} ({np.percentile(ci, 16):+.4f} {np.percentile(ci, 84):+.4f}); its own lean on gas share: edge {sh(*fit(ce, G))}, inside {sh(*fit(ci, G))}, edge minus inside {sh(*fit(ce - ci, G))}")
            S(f"[{ft}] law by the formula: edge {sh(*fit(e, G))}, inside {sh(*fit(i, G))}, edge minus inside {sh(*fit(e - i, G))}"); S(f"[{ft}] law by its field equation: edge {sh(*fit(e - ce, G))}, inside {sh(*fit(i - ci, G))}, edge minus inside {sh(*fit(e - i - ce + ci, G))}")
        k = np.random.default_rng(1).choice(len(G), 8, replace=False); a0 = P.A0[ft0]; S("AQUAL against QUMOND, eight galaxies, edge / inside: " + ", ".join(f"{q[-1]:+.4f} {w[-1]:+.4f} / {np.median(q[g['i']]):+.4f} {np.median(w[g['i']]):+.4f}" for g in (G[a] for a in k) for q, w in [(corr(F, g, a0, 300), corr(F, g, a0))]))
    if mode == "shape":
        # any law that turns the ordinary matter's own pull into the whole pull, point by point: free curve, fitted to these very galaxies
        for lab, H in (("fresh", G), ("SPARC", E.prep(E.sparc())), ("fresh and SPARC", G + E.prep(E.sparc()))):
            y = [np.array([(L10(g["V"][a] ** 2 / g["r"][a]), L10(max(g["st"][a] + g["gs"][a], 1.0) / g["r"][a])) for a in range(len(g["r"]))]) for g in H]; ed = np.array([q[-1] for q in y]); ins = [q[g["i"]] for q, g in zip(y, H)]
            for deg in (1, 2, 4):
                X, Y, W = (np.concatenate(v) for v in ([q[:, 1] for q in ins] + [ed[:, 1]], [q[:, 0] for q in ins] + [ed[:, 0]], [np.full(len(q), 1 / len(q)) for q in ins] + [np.ones(len(H))])); w = W.copy()
                for _ in range(30): p = np.polyfit(X + 11, Y, deg, w=np.sqrt(w)); r = Y - np.polyval(p, X + 11); s_ = 1.4826 * np.median(abs(r)); w = W * np.minimum(1, 1.5 * s_ / np.maximum(abs(r), 1e-9))
                m = lambda q: 0.5 * (q[..., 0] - np.polyval(p, q[..., 1] + 11)); e, i = m(ed), np.array([np.median(m(q)) for q in ins]); S(f"  {lab:16s} n {len(H):3d}, free curve of degree {deg}: edge {sh(*fit(e, H))}, inside {sh(*fit(i, H))}, edge minus inside {sh(*fit(e - i, H))}")
            nu = lambda g_, a0: g_ / (1 - np.exp(-np.sqrt(g_ / a0))); a0 = 1.2e-10 * P.UNIT; m = lambda q: 0.5 * (q[..., 0] - L10(nu(10 ** q[..., 1], a0))); e, i = m(ed), np.array([np.median(m(q)) for q in ins]); S(f"  {lab:16s} n {len(H):3d}, the usual exponential function, a0 1.2e-10: edge {sh(*fit(e, H))}, inside {sh(*fit(i, H))}, edge minus inside {sh(*fit(e - i, H))}")
    if mode == "control":
        e, i = E.misses(G, "law", P.A0[ft0]); d = e - i; em, im = E.misses(G, "moster", P.A0[ft0]); inc = {n: q for n, q in zip(*(lambda T: (T["n"], T["inc"]))(P.fresh(say=lambda s: 0)))}; p, er = fit(d, G); S(f"as graded {sh(p, er)}; Moster {sh(*fit(em - im, G))}"); step = np.array([np.median(np.diff(g["r"])) if len(g["r"]) > 1 else np.nan for g in G]); ri = np.array([np.median(g["r"][g["i"]]) for g in G]); re = np.array([g["r"][-1] for g in G]); Rd = np.array([g["Rd"] for g in G]); Ms = np.array([g["Ms"] for g in G]); gb = np.array([(g["st"] + g["gs"])[-1] / g["r"][-1] for g in G]); gi = np.array([np.median(((g["st"] + g["gs"]) / g["r"])[g["i"]]) for g in G]); ex = np.array([g["r"][-1] / KEEP[g["n"]][0][-1] for g in G])
        cv = {"edge radius over disc length": L10(re / Rd), "edge over inside radius": L10(re / ri), "ring step over inside radius (smearing)": L10(step / ri), "ring step over disc length (smearing)": L10(step / Rd), "stars per area": L10(Ms / Rd ** 2), "disc length": L10(Rd), "ordinary pull inside": L10(gi), "ordinary pull at the edge": L10(gb), "number of rings": np.array([float(len(g["r"])) for g in G]), "survey": np.array([float(g["src"] == "WALLABY") for g in G]), "last ring over last hydrogen ring": L10(ex)}
        x = np.array([g["x"] for g in G])
        for k, c in cv.items(): q, r = fit(d, G, [c]); q2, r2 = fit(em - im, G, [c]); S(f"  with {k:42s}: law {sh(q, r)}, its own slope {sh(q, r, 2)}; Moster {sh(q2, r2)}, own {sh(q2, r2, 2)}; goes with gas share {np.corrcoef(x, c)[0, 1]:+.2f}")
        q, r = fit(d, G, [cv["edge radius over disc length"], cv["ring step over inside radius (smearing)"], cv["disc length"]]); S(f"  with three at once (edge radius, smearing, disc length): law {sh(q, r)}")
        o = np.array([fit_one(np.delete(d, a), G[:a] + G[a + 1:]) for a in range(len(G))]); j = np.argsort(-abs(o - p[0]))[:6]; S(f"  one galaxy left out: {o.min():+.3f} to {o.max():+.3f}; most weight: " + "; ".join(f"{G[a]['n']} x {x[a]:+.2f} d {d[a]:+.3f} -> {o[a]:+.3f}" for a in j)); k = abs(x) < 0.6; S(f"  gas share within 0.6 dex of the usual, n {k.sum()}: {sh(*fit(d[k], [g for g, a in zip(G, k) if a]))}")
        for lab, k in (("gas-poor third", x <= np.percentile(x, 33.3)), ("middle third", (x > np.percentile(x, 33.3)) & (x <= np.percentile(x, 66.7))), ("gas-rich third", x > np.percentile(x, 66.7))): f = lambda v: f"{np.median(v[k]):+.3f} +- {1.253 * np.std(v[k]) / math.sqrt(k.sum()):.3f}"; S(f"  {lab:15s} n {k.sum():3d}: law edge {f(e)}, inside {f(i)}, edge minus inside {f(d)}; Moster edge minus inside {f(em - im)}")
        q = [k for k in ((("mass below 10^10.2", np.array([g["mb"] for g in G]) < 10.2)), ("mass above 10^10.2", np.array([g["mb"] for g in G]) >= 10.2), ("near half (distance)", re / step < 1e9))][:2]
        for lab, k in q: S(f"  {lab}: n {k.sum()}, law {sh(*fit(d[k], [g for g, a in zip(G, k) if a]))}")
    open(os.path.join(HERE, f"gsh1_edge_after_{mode}.out"), "w").write("\n".join(S.L) + "\nAfter the fact. Adopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
