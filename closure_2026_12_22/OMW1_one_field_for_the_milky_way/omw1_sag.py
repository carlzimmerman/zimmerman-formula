"""The Sagittarius row of OMW1: lowest chi^2 of SGT1's stream over the dwarf, the Cloud and the distance scale, for a table of free curves (TF), then a smooth map of it in ln V at 20, 45 and 100 kpc.
  python3 -B omw1_sag.py part K N   one of N parts of the table;   python3 -B omw1_sag.py join"""
import os, sys, json, glob, math, time; sys.dont_write_bytecode = True
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); SG = os.path.join(os.path.dirname(HERE), "SGT1_sagittarius_turning_points"); TMP = os.path.join(HERE, "runs"); NODES = 192
def lnv(p, r): return math.log(p[0]) + 0.5 * p[2] * (math.log(10) * p[1] - 0.5 * np.log(10 ** (2 * p[1]) + np.asarray(r, float) ** 2)) * 1.0
def design():
    from scipy.stats import qmc
    u = qmc.Sobol(3, seed=31).random(4096); lo, hi = np.array([140.0, math.log10(2.0), 0.0]), np.array([320.0, 2.0, 1.0]); P = lo + u * (hi - lo); V = np.exp(np.array([lnv(p, [20.0, 45.0, 100.0]) for p in P])); k = (V[:, 0] > 160) & (V[:, 0] < 245) & (V[:, 1] > 145) & (V[:, 1] < 235) & (V[:, 2] > 105) & (V[:, 2] < 230); return P[k][:NODES], np.log(V[k][:NODES])
def part(k, n):
    sys.path.insert(0, SG); import sgt1 as S
    t0 = time.time(); m, kn, names, lo, hi = S.spec("TF"); X, Y = S.sets("TF"); gp = S.Map(X, Y, lo, hi); P, U = design(); ch = S.Chi(names, lo, hi, "main"); ix = [names.index(a) for a in ("v0", "lrs", "al")]; old = ch.clean; cur = [None]
    def clean(X): X = old(X); X[:, ix] = cur[0]; return X
    ch.clean = clean; out = []
    for i in range(k, len(P), n): cur[0] = P[i]; q = S.search(gp, ch, seeds=2, rounds=30, n=700)[0]; out.append((i, q[0], q[1].tolist()))
    os.makedirs(TMP, exist_ok=True); json.dump(dict(rows=out, streams=gp.n, cv=gp.cv), open(os.path.join(TMP, f"sag_{k}.json"), "w")); print(f"part {k}: {len(out)} curves, {gp.n} streams [{time.time() - t0:.0f} s]", flush=True)
def join():
    from sklearn.gaussian_process import GaussianProcessRegressor as GPR
    from sklearn.gaussian_process.kernels import RBF, WhiteKernel, ConstantKernel as CK
    import warnings; warnings.simplefilter("ignore")
    P, U = design(); c = np.full(len(P), np.nan); W = {}
    for fn in sorted(glob.glob(os.path.join(TMP, "sag_*.json"))):
        q = json.load(open(fn))
        for i, v, x in q["rows"]: c[i] = v; W[i] = x
    ok = np.isfinite(c); c = c[ok]; U = U[ok]; y = np.log(np.minimum(c, 60.0) + 1.0)   # the map is made in ln(chi^2 + 1), the smoothest of four forms tried on left-out curves
    g = GPR(CK(float(y.var()), (1e-2, 1e5)) * RBF([0.2, 0.2, 0.2], (0.02, 5.0)) + WhiteKernel(0.05, (1e-4, 20.0)), normalize_y=False, n_restarts_optimizer=2, random_state=1).fit(U, y - y.mean()); th = g.kernel_; a = float(th.k1.k1.constant_value); l = np.atleast_1d(th.k1.k2.length_scale).tolist(); w = float(th.k2.noise_level)
    A = U / np.array(l); K = a * np.exp(-0.5 * ((A[:, None] - A[None]) ** 2).sum(-1)) + w * np.eye(len(U)); iK = np.linalg.inv(K); al = iK @ (y - y.mean()); loo = al / np.diag(iK); low = c < 6; ps = np.maximum(np.exp(y - loo) - 1, 0); e = float(np.sqrt(np.mean((ps[low] - c[low]) ** 2)))
    json.dump(dict(U=U.tolist(), chi2=c.tolist(), P=P[ok].tolist(), best=[W[i] for i in np.where(ok)[0]], gp=[a, l, w], alpha=al.tolist(), mean=float(y.mean()), lo=U.min(0).tolist(), hi=U.max(0).tolist(), loo=e), open(os.path.join(HERE, "omw1_sag.json"), "w")); y = c
    s = f"OMW1 Sagittarius row: {ok.sum()} curves, chi^2 from {y.min():.2f} to {y.max():.0f}; {low.sum()} below 6; left-out error of the smooth map there {e:.2f} (middle value {np.median(np.abs(ps[low] - c[low])):.2f}); scales in ln V {np.round(l, 3)}, noise {w:.2f}\n"
    o = np.argsort(y)[:12]; s += "  best curves, V at 20 / 45 / 100 kpc and chi^2: " + "; ".join(f"{'/'.join(f'{v:.0f}' for v in np.exp(U[i]))} {y[i]:.1f}" for i in o) + "\n"; print(s); open(os.path.join(HERE, "omw1_sag.out"), "w").write(s)
if __name__ == "__main__":
    if sys.argv[1] == "part": part(int(sys.argv[2]), int(sys.argv[3]))
    else: join()
