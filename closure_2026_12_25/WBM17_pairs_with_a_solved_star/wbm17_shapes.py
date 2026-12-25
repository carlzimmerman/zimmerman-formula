"""WBM17 addendum A: orbit shapes fitted to the directions of these pairs.  table SIZE(main|size16) F IALPHA -> made-up mean of cos 2 psi per pair;  fit"""
import json, sys
from wbm17_read import *
from scipy.optimize import least_squares
SZ = {"main": SIZE, "size16": (1.6, 1.6, 1.6)}; NR = 8; BINS = [3, 4.5, 7, 11]
if sys.argv[1] == "table":
    nm, f, j = sys.argv[2], float(sys.argv[3]), int(sys.argv[4]); D, _ = setup("main"); T = np.zeros(len(D["s"])); m = np.zeros(len(T))
    for r in range(NR): q = W.q_of(D, made(D, np.full(len(T), W.AGRID[j]), 7 * 10 ** 8 + 1000 * j + r, f=f, size=SZ[nm])); ok = np.isfinite(q); T[ok] += q[ok]; m += ok
    np.save(OUT / ("q_%s_%g_%d.npy" % (nm, f, j)), T / np.maximum(m, 1))
else:
    D, _ = setup("main"); Z = np.load(OUT / "locked_motion.npz"); q = W.q_of(D, Z["dv"][D["row"]]); b = np.digitize(D["s"], BINS); dat = np.array([[q[b == k].mean(), q[b == k].std() / np.sqrt((b == k).sum())] for k in range(5)]); out = {}
    print("bins of separation 2, 3, 4.5, 7, 11, 30 thousand au; pairs", np.bincount(b), "\nmean cos 2 psi", dat[:, 0].round(3), "+-", dat[:, 1].round(3), "| against no preferred direction: chi2 %.1f for 5" % ((dat[:, 0] / dat[:, 1]) ** 2).sum())
    for nm, f in (("main", .18), ("size16", .18), ("main", .09)):
        T = np.array([np.load(OUT / ("q_%s_%g_%d.npy" % (nm, f, j))) for j in range(len(W.AGRID))]); cf = np.linalg.pinv(np.vander(W.AGRID, 6, increasing=True)) @ T
        def model(c): al = np.clip(W.alpha_of(D["s"], np.r_[c[0], c]), W.AGRID[0], W.AGRID[-1]); p = sum(cf[k] * al ** k for k in range(6)); return np.bincount(b, p, 5) / np.bincount(b, minlength=5)
        r = least_squares(lambda c: (model(c) - dat[:, 0]) / dat[:, 1], [1., 1., 1.], bounds=(-.8, 4), diff_step=.05); V = np.linalg.inv(r.jac.T @ r.jac); print("sizes %-6s hidden %.2f: alpha at 2.5, 8, 20 thousand au %s +- %s, chi2 %.1f for 2, chance %.3f; model %s | WBM8's shapes would give %s" % (nm, f, r.x.round(2), np.sqrt(np.diag(V)).round(2), 2 * r.cost, chi2.sf(2 * r.cost, 2), model(r.x).round(3), model(np.array(FIT8["c"])[1:]).round(3)))
        if f == .18: out[nm] = dict(c=r.x.tolist(), V=V.tolist(), chi=2 * r.cost)
    (OUT / "own_shapes.json").write_text(json.dumps(out))
