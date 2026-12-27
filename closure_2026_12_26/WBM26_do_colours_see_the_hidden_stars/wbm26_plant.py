"""WBM26, afterwards: can the colours tell the laws of weights apart? Made-up colours of the pairs of one list with a known law, known phi and known share of companions too close to disturb; then the joint fit of wbm26_after.py for all three laws.
argv: LIST TRUTHLAW PHI TIGHT SEED      No real speed is loaded.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; A_ = sys.argv[1:]; sys.argv[1:] = ["none"]
from wbm26 import *
from scipy.interpolate import CubicSpline
z, truth, phi, tight, sd = A_[0], A_[1], float(A_[2]), float(A_[3]), int(A_[4]); TI = (.02, .06, .10, .14, .18); t0 = time.time()
D, ok = lists(z); C = {l: np.load(O26 / ("s_%s_%s_can.npz" % (z, l))) for l in LAWS}; C = {l: {a: v[a] for a in v.files} for l, v in C.items()}; r = C["old"]["r"] < 1.1; S, P_ = C[truth]["S"], C[truth]["P"]
CM, q = model("1"); tr = CM.track(); ST = np.load(os.path.join(CM.EXT, "wbm11/stars.npz")); o = CM.stars(z, ST, tr); x0, M, BP = (o[a][ok] for a in ("x", "M", "BP")); n = len(x0); nq = P_.shape[2]; g = np.random.default_rng([2626, sd, LAWS.index(truth)]); pk = np.diff(CM.QE) / .9; pk = np.where(CM.QC > .9, pk * 1.5, pk); pk /= pk.sum()
cum = np.cumsum(q.pt); t = CM.TG[np.searchsorted(cum, g.random(n) * cum[-1]).clip(0, len(CM.TG) - 1)]; c = np.cumsum(np.where(D["swap"][:, None, None], P_[:, ::-1], P_).reshape(n, -1), 1); pick = (c < (g.random(n) * c[:, -1])[:, None]).sum(1).clip(0, 2 * nq - 1); has = g.random(n) < share(phi, S); x = np.full(x0.shape, np.nan)
for j in (0, 1): H = CM.hat(M[:, j]); re = q.red(H)[:, 1:]; e = H @ q.eps; hid = has & (pick // nq == j); ti = ~hid & (g.random(n) < tight); kt = g.choice(nq, n, p=pk); v = H @ q.m + (H @ q.g) * t + g.normal(size=n) * q.sig(H, BP[:, j]) + np.where(hid, re[np.arange(n), pick % nq], 0) + np.where(ti, re[np.arange(n), kt], 0); x[:, j] = np.where(g.random(n) < e, g.uniform(-.5, 1.17, n), v)
x = np.where(np.isfinite(x0), x, np.nan); good = np.isfinite(x).all(1); A = {l: np.zeros((len(TI), len(GRID))) for l in LAWS}
for i, ti in enumerate(TI):
    w = np.ones((n, 2, nq), np.float32); l0 = np.zeros(n)
    for a in range(0, n, 2000):
        k = np.arange(a, min(a + 2000, n)); k = k[good[k]]; (a0, ak), (b0, bk) = (densities(CM, q, x[k, j], M[k, j], BP[k, j], ti) for j in (0, 1)); L0 = (a0 * b0 * q.pt).sum(1); w[k, 0] = np.einsum("nit,nt,t->ni", ak, b0, q.pt) / L0[:, None]; w[k, 1] = np.einsum("nit,nt,t->ni", bk, a0, q.pt) / L0[:, None]; l0[k] = np.log(L0)
    w = np.where(D["swap"][:, None, None], w[:, ::-1], w)
    for l in LAWS: A[l][i] = l0[r].sum() + curve(C[l]["S"][r], (w * C[l]["P"]).sum((1, 2))[r])
fine = np.linspace(TI[0], TI[-1], 161); F = {l: CubicSpline(TI, A[l])(fine) for l in LAWS}; top = max(f.max() for f in F.values()); out = []
for l in LAWS: i, j = np.unravel_index(F[l].argmax(), F[l].shape); out.append("%s: behind by %.1f, tight %.3f, phi %.2f" % (l, top - F[l].max(), fine[i], GRID[j]))
print("list %s truth %s phi %.2f tight %.2f seed %d |" % (z, truth, phi, tight, sd), " | ".join(out), "| %.0f s" % (time.time() - t0), flush=True)
