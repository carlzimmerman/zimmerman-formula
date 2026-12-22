#!/usr/bin/env python3
"""GOC2, AMENDMENT_A1 point 2: are the quoted errors honest? Empty sky and planted signals only; no cluster is read.
    python3 goc2_weights.py -> goc2_weights.out (about 10 s; needs goc2.py models, empty and turned first)"""
import sys; sys.argv = [sys.argv[0], "none"]
from goc2 import *
if __name__ == "__main__":
    i, X, H, M0, z0 = base(); c5 = c500(M0, z0); e, t = np.load(os.path.join(WORK, "empty.npz")), np.load(os.path.join(WORK, "turned.npz")); pos = {int(a): k for k, a in enumerate(e["i"])}; ix = [pos[int(a)] for a in i]; E, R = e["r"][ix], t["r"][ix]; A, th = C["A"][i], C["th"][i]; B = design(X); dm = np.diff(nfwm(np.array([0, .3, 1, 2, 4.]), c5)); rs = np.random.default_rng(1); si = lambda q: (q[..., :2] * dm[:2]).sum(-1)
    raw = [(E[:, k, :NB], E[:, k, 4 * NB]) for k in range(KE)] + [(R[:, k, :NB], R[:, k, NB]) for k in range(10)]; ok = np.array([np.isfinite(b) for _, b in raw]); T = np.array([np.where(o[:, None], U * a / A[:, None], 0) for (a, _), o in zip(raw, ok)]); W = np.array([np.where(o, (A * th / np.where(o, b, 1)) ** 2, 0) for (_, b), o in zip(raw, ok)])
    P("18 sets of empty places, read as if they were the clusters. z = scatter of the 18 sets over the quoted error (1 if honest, chance +- 0.2)")
    for n_, m, a in (("graded", C["M5"][i] <= GR[1], GUESS[True]), ("heavy", C["M5"][i] > GR[1], GUESS[False])):
        for sig in (0, 1):
            o = {"from the resamplings (GOC1's way)": [], "from empty places (adopted)": []}
            for s in range(18):
                for _ in range(3 if sig else 1):
                    g = m & (W[s] > 0); w = W[s][g]; x = B[g]; y = T[s][g] + (np.einsum("irk,ik->ir", x, np.c_[np.array(a) * np.exp(rs.normal(-.08, .4, (g.sum(), 4))), np.full(g.sum(), .0024)]) if sig else 0); v = (w / w.sum()) ** 2; oth = [q for q in range(18) if q != s]; Cn = sum(np.einsum("i,ij,ik->jk", v, T[q][g], T[q][g]) for q in oth) / ok[oth][:, g].mean() / 17 + sum((.4 * a[q]) ** 2 * np.einsum("i,ij,ik->jk", v, x[:, :, q], x[:, :, q]) for q in range(4))
                    K = rs.integers(len(w), size=(300, len(w))); Q = np.array([np.bincount(k, minlength=len(w)) for k in K]) * w; Q /= Q.sum(1)[:, None]; w1 = w / w.sum(); d, db, Xm, Xb = w1 @ y, Q @ y, np.tensordot(w1, x, 1), np.tensordot(Q, x, 1)
                    for k, S in zip(o, (np.cov(db.T), Cn)): Ci = np.linalg.inv(S); p, pb = solve2(d, Ci, Xm), solve2(db, Ci, Xb); o[k].append((si(p), si(pb).std(), p[2], pb[:, 2].std(), (d - Xm @ p) @ Ci @ (d - Xm @ p)))
            for k, q in o.items(): q = np.array(q); tr = a[2] if sig else 0; P(f"  {n_:6s} {'planted, s_out ' + format(tr, '.2f') if sig else 'nothing planted     '} weights {k:34s} s_out {q[:, 2].mean():+.3f}, scatter {q[:, 2].std(ddof=1):.3f}, quoted {q[:, 3].mean():.3f}, z {((q[:, 2] - tr) / q[:, 3]).std(ddof=1):.2f}; s_in {q[:, 0].mean():+.3f}; chi2 {q[:, 4].mean():.1f}/10")
    P("Clusters that share sky: what pairs closer than their two apertures add, over the 10 turned patterns (same separations as the clusters)"); V = spread(i, X); ra = (C["ra"][i] + 180) % 360 - 180; de = C["de"][i]
    for n_, m in (("graded", C["M5"][i] <= GR[1]), ("heavy", C["M5"][i] > GR[1])):
        w = (A[m] * th[m] / np.nanmedian(np.c_[E[m][:, :, 4 * NB], R[m][:, :, NB]], 1)) ** 2; w1 = w / w.sum(); Ci = weigh(V[m], w); Xm = np.tensordot(w1, B[m], 1); row_ = np.linalg.solve(Xm.T @ Ci @ Xm, Xm.T @ Ci)[2]; di = nr = 0
        for k in range(10): u = w1 * (T[8 + k][m] @ row_); r = (ra[m] + 56 + 10 * k) % 102 - 51; cd = np.cos(np.radians(de[m])); sep = 60 * np.hypot((r[:, None] - r[None, :]) * np.sqrt(cd[:, None] * cd[None, :]), de[m][:, None] - de[m][None, :]); uu = np.outer(u, u); di += np.trace(uu); nr += uu[(sep > 0) & (sep < 8 * (th[m][:, None] + th[m][None, :]))].sum()
        P(f"  {n_:6s} noise error of s_out from separate places {(di / 10) ** .5:.3f}, times {(1 + nr / di) ** .5:.2f} with the pairs")
    open(os.path.join(HERE, "goc2_weights.out"), "w").write("\n".join(OUT) + "\n")
