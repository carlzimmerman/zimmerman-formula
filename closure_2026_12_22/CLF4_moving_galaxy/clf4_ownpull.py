"""CLF4 ADDENDUM A3 step 1: the outside push on each disc, sorted by each neighbour's own growth time T = sqrt(d/(2a)). python3 -B clf4_ownpull.py <part> <parts> | join <parts>. Reads no measured warp.
CLF2's pull program, its own lines (list, seeds, draws, halos to R_3); new are only the sums over T nodes. Row 0: a = G(M_1 + M_2)/d^2, ordinary and held mass; row 1: a after the momentum law."""
import os, sys, numpy as np; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); C2 = os.path.join(os.path.dirname(HERE), "CLF2_how_stiff_is_the_clock"); SC4 = os.environ["CLF4_SCRATCH"]; TN = np.array([1000.0, 8, 4, 2, 1, 0.5, 0.25, 0.125]); MUS = np.array([0, 2, 3.5, 6.3])
if sys.argv[1] == "join":
    Z = [np.load(f"{SC4}/own_{k}.npz") for k in range(int(sys.argv[2]))]; o = np.argsort(np.concatenate([z["idx"] for z in Z])); D = {k: np.concatenate([z[k] for z in Z])[o] for k in ("idx", "out", "nc", "tq")}; assert (D["idx"] == np.arange(len(o))).all(); T = np.load(os.environ["CLF2_SCRATCH"] + "/tail.npz"); L = []; bad = 0
    for row in (0, 1):
        for i, m in ((0, 0), (1, 2)):
            a = D["out"][:, :, row, :, i].sum(2); b = T["tail"][:, :, 0, int(np.argmin(np.abs(T["MU"] - m)))]; e = float(np.abs(a - b).max() / np.abs(b).max()); ok = e < 1e-4; bad += not ok; L.append(f"{'PASS' if ok else 'FAIL'} row {row}, mu_K {m}: the sum over the T nodes returns CLF2's tail, largest difference {e:.1e}")
    ok = (D["nc"] == T["nc"][:, :, 0]).all(); bad += not ok; L.append(f"{'PASS' if ok else 'FAIL'} draws with a covering neighbour are CLF2's ({(D['nc'] > 0).mean():.3f} of all)")
    for row, nm in ((0, "as light says"), (1, "momentum law, mu_K 0")): L.append(f"growth times, {nm}: T weighted by the push, 10, 25, 50, 75, 90 per cent (canonical, median over discs) {np.round(np.nanmedian(D['tq'][:, row], 0), 2).tolist()} Gyr")
    np.savez(SC4 + "/ownpull.npz", out=D["out"].astype(np.float32), nc=D["nc"], TN=TN, MU=MUS); L.append("ALL PASS" if not bad else f"{bad} FAIL"); print("\n".join(L)); open(HERE + "/clf4_ownpull.out", "w").write("\n".join(L) + "\n"); sys.exit(bad > 0)
def nodes(x):
    """hat weights in x = 1/T^2 [Gyr^-2]: (node, ...)"""
    xn = 1 / TN ** 2; xn[0] = 0; x = np.minimum(x, xn[-1]); j = np.clip(np.searchsorted(xn, x, side="right") - 1, 0, len(xn) - 2); f = (x - xn[j]) / (xn[j + 1] - xn[j]); W = np.zeros((len(xn),) + x.shape); np.put_along_axis(W, j[None], (1 - f)[None], 0); np.put_along_axis(W, j[None] + 1, f[None], 0); return W
def sums(X, r, Y, Mt, M, Mt0, M0, G):
    """X [n,3] Mpc, Y [mu,n]; Mt [foot,n] held, M [n] ordinary; own Mt0 [foot], M0. Returns [row, node, mu, foot, xyz] and the T quantiles (canonical, mu 0)"""
    o = np.zeros((2, len(TN), Y.shape[0], 2, 3)); tq = np.full((2, 5), np.nan); gy2 = (3.15576e16) ** 2 / 3.0856776e22
    for f in range(2):
        S0 = M0 + Mt0[f]; S1 = M + Mt[f]; a0 = G * (S0 + S1) / r ** 2; h = Y * r ** 3
        for row in (0, 1):
            a = np.tile(a0, (Y.shape[0], 1)) if row == 0 else G / r ** 2 * (S1 - h * Mt[f] * Mt0[f] / S0 + S0 - h * Mt0[f] * Mt[f] / S1); x = 2 * a / r * gy2; W = nodes(x); w = Mt[f] * Y; o[row, :, :, f] = G * np.einsum("kmn,mn,nx->kmx", W, w, X)
            if f == 0 and len(r): t = x[0] ** -0.5; p = w[0] * r; s = np.argsort(t); c = np.cumsum(p[s]); tq[row] = np.interp([.1, .25, .5, .75, .9], c / c[-1], t[s])
    return o, tq
src = open(C2 + "/clf2_pull.py").read(); SW = [('KV = np.array([1, 1.5]); MU = np.array([0, 1, 2, 4, 6.3, 10, 16, 25, 40.0])', 'KV = np.array([1]); MU = MUS'), ('out = np.zeros((len(idx), NU, len(KV), len(MU), 2, 3), np.float32)', 'out = np.zeros((len(idx), NU, 2, len(TN), len(MU), 2, 3), np.float32); tqs = np.full((len(idx), NU, 2, 5), np.nan)'),
 ('out[a, d, w_] = GMPC * np.einsum("fn,mn,nx->mfx", MT[w_][:, t], Y[:, t], X_[t])', 'out[a, d], tqs[a, d] = sums(X_[t], r[t], Y[:, t], MT[w_][:, t], mass[t], np.array([mtau(Mb[me], R3(Mb[me]), f) for f in FT]), Mb[me], GMPC)'), ('np.savez(f"{SC}/t_{k_}.npz", idx=idx, tail=out, nc=nc, near=near)', 'np.savez(f"{SC4}/own_{k_}.npz", idx=idx, out=out, nc=nc[:, :, 0], tq=np.nanmedian(tqs, 1))')]
for a, b in SW: assert src.count(a) == 1, a[:50]; src = src.replace(a, b)
exec(compile(src, "clf2_pull", "exec"), {"__name__": "x", "__file__": C2 + "/clf2_pull.py", "MUS": MUS, "TN": TN, "sums": sums, "SC4": SC4})
