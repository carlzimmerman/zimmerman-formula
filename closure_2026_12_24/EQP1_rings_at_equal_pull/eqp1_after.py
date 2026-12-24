"""EQP1 after the word, no votes. python3 -W ignore -B eqp1_after.py retune seed M | terms | bins | widths
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import eqp1 as Q; from eqp1 import *
D, sg, a0 = get(), sig(), A0["canonical"]; NAME = sys.argv[1]
def both(Z, Vi=None):
    """gas share x fall of pull and gas share x place, fitted together on one free curve; mass gets the same two"""
    X = np.concatenate([(Z["x"][:, None] * Z["t"] * Z["mk"])[..., None], ((Z["m"][:, None] - 10.3) * Z["t"] * Z["mk"])[..., None], design(Z)], -1); return gls(Z, X, sg, Vi)
def none(Z, Vi): return gls(Z, design(Z)[..., 1:], sg, Vi)
def redo(res, idx, n=600, seed=3):
    b, Ai, bi, w, c = res; rng = np.random.default_rng(seed); N = len(w); return np.array([(lambda i: np.linalg.solve(np.tensordot(w[i], Ai[i], 1), w[i] @ bi[i])[idx])(rng.integers(0, N, N)) for _ in range(n)])
def retune():
    """the frozen lines came from skies tuned to a usual reading of -0.097; the real one is -0.060. Same skies, tuned to -0.060"""
    a = amps(D, sg, -.060); rng = np.random.default_rng(100 + int(sys.argv[2])); R = {}
    for t in TR:
        for _ in range(int(sys.argv[3])): Z = table(D, a0, **fake(D, t, rng, sg, a)); u = reads(Z, sg); b = both(Z)[0]; Vi = np.linalg.inv(cov(Z, sg)); u.update(jp=float(b[0]), jq=float(b[2]), gain=none(Z, Vi)[4] - gls(Z, design(Z, w="place"), sg, Vi)[4]); R.setdefault(t, []).append(u)
    json.dump(dict(R=R, a=a), open(os.path.join(HERE, f"eqp1_retune_{sys.argv[2]}.json"), "w"))
def terms():
    for F in ("canonical", "alt"):
        Z = table(D, A0[F]); Vi = np.linalg.inv(cov(Z, sg)); n0 = none(Z, Vi); pu = gls(Z, design(Z), sg, Vi); pl = gls(Z, design(Z, w="place"), sg, Vi); bo = both(Z, Vi); P(f"== {F}, one free curve in every row; misfit gained over no gas term at all")
        P(f"   gas x fall of pull {pu[0][0]:+.3f} +- {redo(pu, 0).std():.3f}, gained {n0[4] - pu[4]:.1f}"); P(f"   gas x place        {pl[0][0]:+.3f} +- {redo(pl, 0).std():.3f}, gained {n0[4] - pl[4]:.1f}"); r = redo(bo, [0, 2]); P(f"   both together: place {bo[0][0]:+.3f} +- {r[:, 0].std():.3f}, pull {bo[0][2]:+.3f} +- {r[:, 1].std():.3f}, gained {n0[4] - bo[4]:.1f} (two more numbers for mass too)")
        P(f"   mass x fall of pull (a law of pull alone wants 0): {n0[0][0]:+.3f} +- {redo(n0, 0).std():.3f} per factor ten of mass")
        g = np.array([-1.6, -1.4, -1.2, -1., -.8, -.6, -.4, -.2, 0.]); B = BSpline.design_matrix(g, KN, 3).toarray()[:, 1:]; B = B - B[-1]; f = B @ n0[0][1:]; e = (redo(n0, slice(1, None)) @ B.T).std(0); P("   the curve the rings ask for, log speed over the law's, set to 0 at pull = a0: " + ", ".join(f"{q:+.1f}: {u:+.3f} +- {v:.3f}" for q, u, v in zip(g, f, e)))
def bins():
    """no free level: at one ordinary pull, are rings of gas-rich discs slower? own small fit in each step of pull"""
    rng = np.random.default_rng(5); Z = table(D, a0); out = np.zeros(Z["mk"].shape, bool); out[np.arange(len(out)), np.where(Z["mk"], Z["p"], 9.).argmin(1)] = True
    def slope(c, w=None):
        i, j = np.nonzero(c & Z["mk"]); y, x, m, p = Z["y"][i, j], Z["x"][i], Z["m"][i] - 10.3, Z["p"][i, j]; ids = np.unique(i)
        def fit(q): X = np.stack([x[q], np.ones(len(q)), m[q], p[q] - p.mean()], 1); W = np.ones(len(q)); return [W := np.minimum(1, .09 / np.maximum(abs(y[q] - X @ (b := np.linalg.solve((X.T * W) @ X, (X.T * W) @ y[q]))), 1e-9)) for _ in range(8)] and b[0]
        h = {k: np.flatnonzero(i == k) for k in ids}; e = np.std([fit(np.concatenate([h[k] for k in rng.choice(ids, len(ids))])) for _ in range(200)]); return fit(np.arange(len(i))), e, len(ids), np.corrcoef(x, p)[0, 1]
    P("gas-share slope of the miss at one ordinary pull, no free level (log speed per factor ten of gas share); canonical")
    for lo, hi in ((-1.8, -1.4), (-1.4, -1.2), (-1.2, -1.), (-1., -.8), (-.8, -.6), (-.6, -.3), (-.3, .0), (.0, .6)):
        c = (Z["p"] >= lo) & (Z["p"] < hi); s = []
        for lab, k in (("all", c), ("disc's outermost step", c & out), ("further in", c & ~out)):
            i = np.nonzero(k & Z["mk"])[0]; s.append(f"{lab} " + ("{:+.3f} +- {:.3f} ({} discs)".format(*slope(k)[:3]) if len(np.unique(i)) >= 25 else f"too few ({len(np.unique(i))})"))
        P(f"   pull {lo:+.1f} to {hi:+.1f}: " + "; ".join(s))
    for lab, k in (("all steps", Z["mk"]), ("outermost step", out), ("further in", ~out)): P("   every pull at once, " + lab + ": {:+.3f} +- {:.3f} ({} discs)".format(*slope(k)[:3]))
def widths():
    """does the curve the rings ask for also mend the 8,523 discs with line widths only?"""
    G = Q.U.A; t = G.sample(); y = t["v"] - G.fore(t, "law", a0); b0 = G.beta(y, t["x"], t["mb"]); p = L10((1.12 * 10 ** t["ms"] + 1.28 * 10 ** t["mg"]) * G.P.G / t["r"] ** 2 / a0); rng = np.random.default_rng(4); P(f"{len(y)} discs with line widths: gas-share slope against the law {b0:+.3f}; their edges' pull goes with gas share at one mass by {G.beta(p, t['x'], t['mb']):+.2f} dex per factor ten")
    Z = table(D, a0); n0 = none(Z, np.linalg.inv(cov(Z, sg))); f = lambda q: BSpline.design_matrix(np.clip(p, LO + 1e-6, HI - 1e-6), KN, 3).toarray()[:, 1:] @ q; b1 = G.beta(y - f(n0[0][1:]), t["x"], t["mb"]); e = np.std([G.beta(y - f(q), t["x"], t["mb"]) for q in redo(n0, slice(1, None), 40)]); P(f"   with the rings' own curve in place of the law's: {b1:+.3f} +- {e:.3f} (error of the curve only): the curve takes {1 - b1 / b0:.0%}"); P(f"   middle miss: law {np.median(y):+.3f}")
if __name__ == "__main__":
    {"retune": retune, "terms": terms, "bins": bins, "widths": widths}[NAME]()
    if NAME != "retune": P(END); open(os.path.join(HERE, f"eqp1_after_{NAME}.out"), "w").write("\n".join(Q.OUT) + "\n")
