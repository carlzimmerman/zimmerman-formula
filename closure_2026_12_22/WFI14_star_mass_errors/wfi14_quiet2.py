"""WFI14, worked out after the reading (post hoc, no word): does a quieter star mass bring the missing company of heavy lone galaxies back? Company per lone host, sky over box, for classes picked by DESI's mass and by the joined mass (own error about half), at equal number; and the slope of company with mass under each. python3 -W ignore -B wfi14_quiet2.py -> wfi14_quiet2.out
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
import wfi14_quiet as Q; from wfi14_quiet import *; HERE = os.path.dirname(os.path.abspath(__file__)); np.seterr(all="ignore"); w0 = float(predicted()[0].mean()); CE = (10.6, 10.9, 11.2, 11.7); NMC = ("light", "middle", "heavy")
def skyhosts(col="B", cut=True):
    o = dict(np.load(os.path.join(S14, "masses.npz"))); u = np.flatnonzero(np.isfinite(o[col])); M, (d,) = diffs(o["A"][u], [o[col][u]], o["z"][u], o["red"][u] == 1); Bp = np.full(len(o["A"]), np.nan); Bp[u] = o["A"][u] - d; op = OS["desi"]; T, _ = skypairs("desi", op); S = skycat("desi", op); zt = max(z[1] for z in ZR.values()); H = np.flatnonzero((S["z"] > .02) & (S["z"] < zt) & (S["lm"] >= MC[0]) & (S["lm"] < MC[-1])); e, i = cKDTree(U(o["ra"], o["de"])).query(U(S["ra"][H], S["dec"][H])); b = np.where((e * 206265 < .1) & (np.abs(o["A"][i] - T["lm"]) < 1e-6), Bp[i], np.nan); full = T["z"] < zlim(T["lm"]) if cut else np.ones(T["n"], bool); X = []
    for si, s in enumerate(SM): p = prep(T, s, op); m = p["ok"] & np.isfinite(b) & full; X.append(np.c_[p["K"][m], T["lm"][m], b[m], T["red"][m], np.full(m.sum(), si), T["blk"][m]])
    return np.concatenate(X)
def requal(X):
    """the joined mass, given the ranks of A inside each shell"""
    A, B, s = X[:, 1], X[:, 2], X[:, 4].astype(int); J = A + w0 * (B - A); q = np.empty(len(A))
    for t in range(3): k = np.flatnonzero(s == t); q[k[np.argsort(J[k])]] = np.sort(A[k])
    return q
def table(X, nblk, c=None):
    """mean company [pick, shell, class] and the same with each block left out"""
    q = requal(X); s, b = X[:, 4].astype(int), X[:, 5].astype(int); u = np.ones(len(X), bool) if c is None else (X[:, 3] > 0) == c; r = []
    for M in (X[:, 1], q): k = np.clip(np.searchsorted(CE, M, "right") - 1, 0, 2); i = ((b * 3 + s) * 3 + k)[u]; r.append((np.bincount(i, X[u, 0], nblk * 9).reshape(nblk, 3, 3), np.bincount(i, minlength=nblk * 9).reshape(nblk, 3, 3)))
    K, N = (np.array([x[t] for x in r]) for t in (0, 1)); full = K.sum(1) / N.sum(1); jk = np.array([(K.sum(1) - K[:, t]) / (N.sum(1) - N[:, t]) for t in range(nblk)]); return full, jk
def slope(X, w, nblk):
    K, A, B, red, s, b = X[:, :6].T; g = s.astype(int) * 2 + (red > 0); M = A + w * (B - A) - 11; V = np.array([np.var(K[g == q]) if (g == q).any() else 1. for q in range(6)])
    def go(u): F = lambda p: (lambda e: -(np.bincount(g[u], K[u] * e, 6) ** 2 / np.maximum(np.bincount(g[u], e * e, 6), 1e-9) / V).sum())(np.exp(np.clip(p[0] * M[u], -8, 8))); return mini(F, [3.], method="Nelder-Mead", options=dict(xatol=2e-3, fatol=1e-3)).x[0]
    p = go(np.ones(len(K), bool)); j = np.array([go(b != t) for t in range(nblk)]); return p, np.sqrt((nblk - 1) / nblk * ((j - j.mean()) ** 2).sum())
if __name__ == "__main__":
    Y = skyhosts(); BX = [boxhosts(d) for d in (1, 2)]; P_(f"joined mass = DESI's with share {w0:.2f} of Wisconsin's; own error left {np.sqrt(np.mean([1 / (1 / a ** 2 + 1 / b ** 2) for a, b in ((.115, .076), (.099, .060), (.099, .057))])):.3f} dex for red galaxies, against DESI's {np.mean((.115, .099, .099)):.3f}")
    for nm, c in (("all", None), ("red", True), ("blue", False)):
        f, j = table(Y, 40, c); bt_ = [table(x[:, :6], 27, c) for x in BX]; bf = np.mean([t[0] for t in bt_], 0); y, yj = np.log(f / bf), np.log(np.maximum(j, 1e-4) / bf); v = 39 / 40 * ((yj - yj.mean(0)) ** 2).sum(0); W = np.where(np.isfinite(v[0]) & np.isfinite(y).all(0) & (f > .02).all(0), 1 / v[0], 0); W = np.nan_to_num(W); W /= np.maximum(W.sum(0), 1e-9); m, mj = np.nansum(np.nan_to_num(y) * W, 1), np.nansum(np.nan_to_num(yj) * W, 2); e = np.sqrt(39 / 40 * ((mj - mj.mean(0)) ** 2).sum(0)); dj = mj[:, 1] - mj[:, 0]; ed = np.sqrt(39 / 40 * ((dj - dj.mean(0)) ** 2).sum(0))
        P_(f"{nm}: company per lone host, sky over box with LOW's errors: " + "; ".join(f"{NMC[i]} picked by DESI's mass {np.exp(m[0, i]):.2f} +- {np.exp(m[0, i]) * e[0, i]:.2f}, by the joined mass {np.exp(m[1, i]):.2f} +- {np.exp(m[1, i]) * e[1, i]:.2f} (ratio {np.exp(m[1, i] - m[0, i]):.3f} +- {ed[i]:.3f})" for i in range(3)))
    for t, X, n in (("sky", Y, 40), ("box", BX[0][:, :6], 27)): P_(f"{t}: slope of ln company with log star mass: DESI's mass " + "{:.2f} +- {:.2f}".format(*slope(X, 0., n)) + f", joined mass " + "{:.2f} +- {:.2f}".format(*slope(X, w0, n)) + ", Wisconsin's mass " + "{:.2f} +- {:.2f}".format(*slope(X, 1., n)))
    for si, s in enumerate(SM):
        for c in (True, False):
            u = (Y[:, 4] == si) & ((Y[:, 3] > 0) == c)
            if u.sum() > 800: p, e, _ = share(Y[u, 0], np.ones(u.sum()), Y[u, 1], Y[u, 2], np.zeros(u.sum(), int), Y[u, 5].astype(int), 40); P_(f"sky, w by shell, {s}, {'red' if c else 'blue'}: {u.sum():,} hosts, {p[1]:.2f} +- {e[1]:.2f}")
    G = skyhosts("C", False); rg = np.random.default_rng(4)
    for nm, u in (("all", np.ones(len(G), bool)), ("red", G[:, 3] > 0), ("blue", G[:, 3] == 0)):
        x = G[u]; g = np.unique(x[:, 4] * 2 + (x[:, 3] if nm == "all" else 0), return_inverse=True)[1]; go = lambda i: share(x[i, 0], np.ones(len(i)), x[i, 1], x[i, 2], g[i], np.zeros(len(i), int), 1)[0][1] if len(np.unique(g[i])) == g.max() + 1 else np.nan
        bs = np.array([go(rg.integers(0, len(x), len(x))) for _ in range(60)]); P_(f"sky, GAMA's mass in place of Wisconsin's, {nm}: {len(x):,} hosts in one field, w {go(np.arange(len(x))):.2f} +- {np.nanstd(bs):.2f} (hosts redrawn)")
    open(os.path.join(HERE, "wfi14_quiet2.out"), "w").write("\n".join(OUT) + "\n")
