"""OSW1 after the word, no votes: what carries it, what could undo it, and what these discs say about the weight of outer stars.
python3 -W ignore -B osw1_after.py canonical | alt      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.environ.get("OSW1", HERE)); import osw1 as O; Z, S, L10 = O.Z, O.S, O.L10; import numpy as np; OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
def best(N, z, C, tol, ix, free):
    """best misfit and misfit of the best place with outer stars where the edge trend is gone, on the numbers ix only"""
    Ci = np.linalg.inv(C[np.ix_(ix, ix)]); c0 = m0 = 1e9; at = None
    for t in N:
        d = O.fine(N[t], t) - z; d = d if free else d[:, O.S0:O.S0 + 1]; q = ((d[..., ix] @ Ci) * d[..., ix]).sum(-1); c0 = min(c0, q.min()); m = np.where((d[..., 1] >= -tol) & (np.arange(len(O.KG)) > 0)[:, None], q, 1e9)
        if m.min() < m0: a = np.unravel_index(np.argmin(m), m.shape); m0, at = m.min(), f"{t} k {O.KG[a[0]] * O.KN[t][-1]:.2f}" + (f" s {O.SG[a[1]]:+.2f}" if free else "")
    return c0, m0, at
def main(ft):
    a0 = O.A0[ft]; W, D = O.skies(), O.get(); bt = O.boot(D, a0, ft, False); z, Ci, e = O.zero(W, ft, "ALL", bt); C = np.linalg.inv(Ci); z0, Ci0, e0 = O.zero(W, ft, "ALL"); C0 = np.linalg.inv(Ci0); N = O.nodes(D, a0, ft); d0 = N["RISE"][0, O.J0] - z; m, x = Z.mx(D); fr = O.frame(D); no = np.zeros(len(D["r"])); T = np.percentile(x, (33.3, 66.7)); th = [x < T[0], (x >= T[0]) & (x <= T[1]), x > T[1]]; med = lambda o: [np.nanmedian(o[k, 0]) for k in th]
    P(f"== {ft}. 1. Edge less forecast (dex of speed), gas-poor / middle / gas-rich third, stars weighed inside"); rng = np.random.default_rng(5); L = np.array([med(O.forecast(F, a0, no, O.frame(F))) for F in [O.fake(D, "LAW", rng, a0, ft) for _ in range(40)]])
    f3 = lambda v: " / ".join(f"{q:+.3f}" for q in v); B = np.array([med(O.forecast(D, a0, no, fr) + 0)]); r_ = np.random.default_rng(6); o = O.forecast(D, a0, no, fr); bs = np.std([[np.nanmedian(o[np.flatnonzero(k)[r_.integers(0, k.sum(), k.sum())], 0]) for k in th] for _ in range(300)], 0)
    P(f"   seen {f3(B[0])} (+- {' / '.join('%.3f' % q for q in bs)} by drawing again); a true law gives {f3(L.mean(0))} (+- {' / '.join('%.3f' % q for q in L.std(0))}, shared errors in)")
    for t in ("OUT_RISE", "OUT_STEP2", "OUT_STEP3"): q = O.TRUE[t]; y = np.array([med(O.forecast(F, a0, no, O.frame(F))) for F in [O.fake(D, t, rng, a0, ft) for _ in range(20)]]); P(f"   if outer stars made the trend ({q[0]} k {q[1]}): {f3(y.mean(0))}")
    P("2. Which numbers carry the word (all: M with the line 97.5 per cent of skies with outer stars stay under)"); sets = {"all ten": list(range(10)), "slopes only": [1, 2, 3, 5, 6, 8, 9], "edge only": [0, 1, 2, 3], "without the edge and 0.7 levels": [1, 2, 3, 5, 6, 7, 8, 9], "without reach": [0, 1, 2, 4, 5, 6, 7, 8, 9]}
    for lab, free in (("strength as on record", False), ("strength free", True)):
        for n, ix in sets.items(): c, M, at = best(N, z, C, e[1], ix, free); hi = max(np.percentile([best(v, z0, C0, e0[1], ix, free)[1] for v in W[f"{ft}|{t}|ALL"]], 97.5) for t in O.YES["free" if free else "fixed"]); P(f"   {lab}, {n}: best {c:.0f}, M {M:.0f} ({at}), line {hi:.0f}{'  refused' if M > hi and M - c > 9 else '  not refused'}")
    P("3. An error shared by all edges (added to the edge level; half of it to the 0.7 ring's), strength as on record: how large to be let off?")
    for u in (0, .02, .04, .06, .08, .1, .12): v = np.zeros(10); v[0], v[4] = u, u / 2; c, M, at = best({t: q + v for t, q in N.items()}, z, C, e[1], list(range(10)), False); P(f"   edges faster by {u:.2f} dex: M {M:.0f} ({at}), best {c:.0f}")
    P("4. The way out left open: outer stars heavier in star-rich discs only (k falls straight from the 10th to the 90th percentile of gas share)"); X = np.percentile(x, (10, 90)); w = np.clip((X[1] - x) / (X[1] - X[0]), 0, 1); lev = np.round(w * 20).astype(int)
    for t in ("RISE", "STEP2", "STEP3"):
        rows = []
        for f in (.2, .4, .6, .8, 1.):
            K = f * O.KN[t][-1]; H = dict(D, st=D["st"].copy(), ms=D["ms"].copy())
            for l in range(1, 21): k = lev == l; h = Z.heavier(D, t, K * l / 20); q = k[D["id"]]; H["st"][q], H["ms"][k] = h["st"][q], h["ms"][k]
            rows.append([O.features(D, O.forecast(H, a0 * 10 ** s, no, fr)[None])[0] - z for s in (-.6, -.45, -.3, -.15, 0.)])
        R = np.array(rows); q = ((R @ Ci) * R).sum(-1); g = R[..., 1] >= -e[1]
        for lab, cut in (("as on record", slice(4, 5)), ("free", slice(0, 5))): m_ = np.where(g[:, cut], q[:, cut], 1e9); a = np.unravel_index(np.argmin(m_), m_.shape); P(f"   {t}, strength {lab}: " + (f"trend gone at k {(a[0] + 1) * .2 * O.KN[t][-1]:.2f} in the star-richest, s {(-.6, -.45, -.3, -.15, 0.)[cut][a[1]]:+.2f}, misfit {m_.min():.0f}, edge level {R[:, cut][a[0], a[1], 0]:+.3f}" if m_.min() < 1e8 else "trend never gone"))
    P("5. How heavy may outer stars be? The law as it stands, a loss by gas share of free size beside it (so that the trend is not asked of the stars); errors stretched so that the best fit is fair"); g = np.array([v["RISE"][0, O.J0] for v in W[f"{ft}|GAS|ALL"]]).mean(0) - z0
    for t in Z.SHAPES:
        kk = np.linspace(-.3, 1, 53) if t != "LATE" else np.linspace(0, 1, 41); F = np.einsum("ai,if->af", O.lagr(kk * O.KN[t][-1], O.KN[t]), N[t][:, O.J0]) - z; A = (F @ Ci @ g) / (g @ Ci @ g); u = F - A[:, None] * g; c = ((u @ Ci) * u).sum(1); i = c.argmin(); s2 = max(c[i] / 8, 1); ok = kk[c <= c[i] + 4 * s2] * O.KN[t][-1]; P(f"   {t}: k = {kk[i] * O.KN[t][-1]:+.3f}, 95 per cent {ok.min():+.3f} to {ok.max():+.3f} (misfit {c[i]:.0f} on 8, loss size {A[i]:.2f}); needed for the trend about {dict(RISE=.3, STEP2=.55, STEP3=1.).get(t, float('nan')):.2f}")
    I, J = O.forecast(D, a0, no, fr), []
    for j in np.flatnonzero(np.isfinite(I[:, 0])): w = np.ones(len(m)); w[j] = 0; J.append(O.features(D, I[None], w)[0][:2])
    J = np.array(J) - z[:2]; P(f"6. Any one disc left out: edge level {J[:, 0].min():+.3f} to {J[:, 0].max():+.3f}, edge gas {J[:, 1].min():+.3f} to {J[:, 1].max():+.3f}")
    P(O.END); open(os.path.join(HERE, f"osw1_after_{ft}.out"), "w").write("\n".join(OUT) + "\n")
if __name__ == "__main__": main(sys.argv[1])
