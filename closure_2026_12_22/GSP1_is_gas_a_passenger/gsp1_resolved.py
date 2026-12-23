"""Measured rotation curves (Apertif, WALLABY), speed at the last ring, no line width anywhere. After the fact, one program."""
import sys, os; sys.dont_write_bytecode = True
UP = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for d in ("GSH1_gas_share_of_equal_discs", "DSC2_line_width_ladder", "DSC1_disc_ladder_fair_halos", "APF1_apertif_fresh_outer_speeds"): sys.path.insert(0, os.path.join(UP, d))
import gsh1_edge as E, numpy as np
P, A = E.P, E.A; rng = np.random.default_rng(7); old = E.mk
def mk(n, D_, a, *r): return dict(old(n, D_, a, *r), gr=a["gr"])
E.mk = mk; L = E.atlas(); G = [g for g in E.prep(E.apertif(L) + E.wallaby(L)) if -.3 < g["gr"] < 1.6]; n = len(G); print("galaxies", n, flush=True)
x, mb, gr = (np.array([g[k] for g in G]) for k in ("x", "mb", "gr")); lR = np.log10([g["Rd"] for g in G])
def fit(y, cols, w0=None):
    b = np.floor((mb - 9) / .5).astype(int); w0 = np.ones(n) if w0 is None else w0; w = w0.copy()
    for _ in range(25):
        c = np.maximum(np.bincount(b, w), 1e-12); q = lambda a: a - (np.bincount(b, w * a) / c)[b]
        M = np.stack([q(z) for z in (*cols, mb)], 1); yy = q(y); p = np.linalg.lstsq((M.T * w) @ M, (M.T * w) @ yy, rcond=None)[0]
        e = yy - M @ p; sc = 1.4826 * np.median(abs(e)); w = w0 * np.minimum(1, 1.5 * sc / np.maximum(abs(e), 1e-9))
    return p[:len(cols)]
C = {"gas share alone": (x,), "+ star size": (x, lR), "+ colour": (x, gr), "+ star size + colour": (x, lR, gr)}
boot = [np.bincount(rng.integers(0, n, n), minlength=n).astype(float) for _ in range(150)]
print("ties: gas share-colour %.2f, gas share-size %.2f" % tuple(np.corrcoef(x, z)[0, 1] for z in (gr, lR)))
F = {ft: [E.misses(E.fake(G, rng, P.A0[ft]), "law", P.A0[ft]) for _ in range(20)] for ft in P.A0}
for nm, m, ft in (("LAW canonical", "law", "canonical"), ("LAW alt", "law", "alt"), ("MOSTER (false trend not taken off)", "moster", None)):
    e, i = E.misses(G, m, P.A0[ft or "canonical"]); print("---", nm)
    for lab, y, pick in (("edge", e, lambda q: q[0]), ("edge minus inside", e - i, lambda q: q[0] - q[1])):
        for c in C:
            nul = np.mean([fit(pick(q), C[c]) for q in F[ft]], 0) if ft else 0; p = fit(y, C[c]) - nul; er = np.std([fit(y, C[c], w) for w in boot], 0)
            print(f"  {lab:18s} {c:22s} gas share {p[0]:+.3f} +- {er[0]:.3f}  others " + " ".join(f"{u:+.3f}({v:.3f})" for u, v in zip(p[1:], er[1:])), flush=True)
