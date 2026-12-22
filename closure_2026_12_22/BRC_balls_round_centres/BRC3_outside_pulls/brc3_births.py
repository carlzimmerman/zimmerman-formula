"""BRC3 side check: peaks that are born, not followed. Lane BRC1 found that a peak can appear on a bridge between two others; the engine follows only peaks that start in a body. nice -n 10 python3 -W ignore -B brc3_births.py -> brc3_births.out
80 of SYN14's discs with their real neighbours (draw 0): at r = 60, 150, 400, 1000, 2500 kpc all peaks within 1.5 r of the disc, found from a cloud of starts, against the ones followed. Weight of a peak that is missed = its D times its open bracket, over the sum for all peaks there. Information only; footings never pooled."""
from brc3_pull import *
OUT = []; pick = np.random.default_rng(55).permutation(n); rng = np.random.default_rng(6)
def P(*a): print(*a, flush=True); OUT.append(" ".join(str(q) for q in a))
def value(p, r, x, mu, va, ty, t, a0):
    """D times V at a peak"""
    k = (ty == 0) | (t == 2); w = r * r / 3 + va[k]; y = p - x[k]; e = mu[k] * (2 * np.pi * w) ** -1.5 * np.exp(-(y ** 2).sum(1) / w / 2); S = e.sum(); H = np.einsum("a,ai,aj->ij", e / w ** 2, y, y) - np.eye(3) * (e / w).sum(); X_, rho = (100., B.RHOB) if t == 1 else (1., B.RHOM); D = math.sqrt(max(np.linalg.det(-(r * r / 3) * H), 0)) * S ** 0 / (S + X_ * rho) ** 1.5; d = np.sqrt(((p - x) ** 2).sum(1)); M = mu[(d < r) & (ty == 0)].sum(); C = mu[(d < r) & (ty == 1)].sum()
    m = np.linspace(0, 1, 60)[1:] * (M if t == 1 else M + C); u = B.GK * m / r ** 2 / a0; h = np.interp(np.log(u), B.LY, B.HT if t == 1 else B.KT) * a0; br = np.maximum(h - (B.GK * C / r ** 2 if t == 1 else 0), 0) if t == 1 else np.maximum(h, 0); return D * br.sum() * (m[1] - m[0])
tot = {}; done = 0
for i in pick:
    X, J = neighbours(i)
    if len(J) == 0: continue
    w = np.linalg.norm(X[:, 0], axis=1) < RMAX
    if w.sum() < 2: continue
    x, mu, va, ty, mo, xb = bodies(i, X[w, 0] * 1e3, J[w]); done += 1
    for t in (1, 2):
        lf = B.balls(x, mu, va, ty, np.full(len(mu), -1), xb, t, X_=(1.,), feet=("canonical",), h=.03, eps=.03, rmin=5., rmax=6000., every=True, life=True)[1]
        for r in (60., 150., 400., 1000., 2500.):
            al = xb[lf > r]; fol = B.peaks(x, mu, va, ty, t, r, al) if len(al) else np.zeros((0, 3)); st = np.concatenate([xb, rng.normal(0, 1, (150, 3)) * r * .8, .5 * (xb + xb[rng.permutation(len(xb))])]); p = B.peaks(x, mu, va, ty, t, r, st); p = p[np.isfinite(p[:, 0])]; u = []
            for q in p:
                k = (ty == 0) | (t == 2); wv = r * r / 3 + va[k]; y = q - x[k]; e = mu[k] * (2 * np.pi * wv) ** -1.5 * np.exp(-(y ** 2).sum(1) / wv / 2); H = np.einsum("a,ai,aj->ij", e / wv ** 2, y, y) - np.eye(3) * (e / wv).sum(); gr = -((e / wv)[:, None] * y).sum(0)
                if e.sum() <= 0 or np.linalg.norm(gr) * r / e.sum() > 1e-4 or np.linalg.eigvalsh(H).max() > 0: continue
                if np.linalg.norm(q) < 1.5 * r and all(np.linalg.norm(q - z) > 1e-3 * r for z in u): u.append(q)
            v = np.array([value(q, r, x, mu, va, ty, t, B.A0["canonical"]) for q in u]); ms = np.array([len(fol) == 0 or np.nanmin(np.linalg.norm(fol - q, axis=1)) > 1e-2 * r for q in u], bool) if u else np.zeros(0, bool); a = tot.setdefault((t, r), [0, 0, 0., 0.]); a[0] += len(u); a[1] += int(ms.sum()); a[2] += float(v.sum()); a[3] += float(v[ms].sum()) if len(v) else 0.
    if done == 80: break
P("BRC3 births: peaks near 80 real discs, canonical. Information only; kappa = 1/2, 5.41 and L* FITTED")
for (t, r), a in sorted(tot.items()): P(f"   T{t}, r = {r:5.0f} kpc: {a[0]:4d} peaks within 1.5 r of the discs, {a[1]:2d} not followed; their share of D times V: {a[3]/max(a[2],1e-300):.1e}")
open(os.path.join(B.HERE, "brc3_births.out"), "w").write("\n".join(OUT) + "\n")
