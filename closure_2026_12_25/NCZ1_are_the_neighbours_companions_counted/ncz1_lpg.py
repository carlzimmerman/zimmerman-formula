"""NCZ1, second question: LPG1's hosts with a big galaxy 300 to 1,000 kpc away gave a slope of -0.261 +- 0.039, more than any model. Do the zones take it away? python3 -W ignore -B ncz1_lpg.py [count]
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from ncz1 import *; sys.path.insert(0, os.path.join(os.path.dirname(CG_ := os.path.dirname(os.path.abspath(CG.__file__))), "LPG1_loneliest_discs_predicted_gas")); import lpg1 as LP
r = LP.Read(near=True); k = r.k; hs, ih = np.unique(k.Q["i"], return_inverse=True); B = bigs(k.H, hs); X = places(k.H, k.Q); m = {(q, s): zones(ih, X, k.dv, B, q, side=s)[r.u] for q in (1.5, 2., 2.5) for s in (1, -1)}
P("hosts %d, companions %d; in zones / turned zones: %s" % (len(r.h), len(r.i), "; ".join("%.1f radii %.3f / %.3f" % (q, m[q, 1].mean(), m[q, -1].mean()) for q in (1.5, 2., 2.5))))
if len(sys.argv) > 1: sys.exit()
assert ok(); H = k.H; p = xyz(H["ra"], H["dec"])[r.h] * (H["cz"][r.h] / 70)[:, None]; cu = np.unique(np.floor(p / 40).astype(int), axis=0, return_inverse=True)[1].ravel()
def b(q, w=None): X_ = r.X[q]; X_ = X_[:, X_.any(0)]; return CG.fitx(r.dv[q], r.s0[q], X_, r.ce[q], r.W, None if w is None else w[q])[-1] + LP.ols(np.log10(r.s0[q]), X_)
al = np.ones(len(r.i), bool); S = [("all", al)] + [("outside %szones of %.1f" % ("" if s > 0 else "turned ", q), ~m[q, s]) for q in (2., 1.5, 2.5) for s in (1, -1)]; b0 = np.array([b(q) for _, q in S]); rg = np.random.default_rng(1); D = [np.array([[b(q, np.bincount(rg.integers(0, n, n), minlength=n)[g][r.inv] + 1e-9) for _, q in S] for _ in range(40)]) for g, n in ((np.arange(len(r.h)), len(r.h)), (cu, cu.max() + 1))]; e = np.max([d.std(0) for d in D], 0); es = np.max([(d - d[:, :1]).std(0) for d in D], 0)
for (n, q), v, a, s in zip(S, b0, e, es): P("   %-34s companions %5d  slope %+.3f +- %.3f; step %+.3f +- %.3f" % (n, q.sum(), v, a, v - b0[0], s))
z = (b0[1] + .02) / math.hypot(e[1], .012); P("against halos by star mass (-0.020 +- 0.012, LPG1) outside the zones: %+.1f errors: %s" % (z, "THE EXCESS GOES AWAY" if abs(z) <= 2 else "THE EXCESS STAYS" if z < -2.5 else "CANNOT TELL")); save("ncz1_lpg")
