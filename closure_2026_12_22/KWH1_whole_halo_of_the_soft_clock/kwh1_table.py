"""KWH1 step 1: the whole halo for every m = mu r_M and every share X, and its projection. python3 -B kwh1_table.py THETA PART NPARTS -> _external_data/kwh1/w_THETA_i.npz; one file per m, a file that exists is not made again.
Row per X: X, R (end of all charge), core radius, shell start (-1: none), W0, least pull over the law's between core and end, X found."""
from kwh1_lib import *; sys.path.insert(0, os.path.join(UP, "CLF5_lone_galaxies_weigh_the_clock"))
MT = np.geomspace(.0035, 1.7, 100); XT = np.unique(np.round(np.r_[np.geomspace(.3, 3, 17), np.geomspace(3, 150, 80), 59.5], 6)); QT = np.unique(np.r_[np.geomspace(2e-3, .3, 40), np.linspace(.3, .9, 91), 1 - .1 * np.linspace(1, 0, 41) ** 2]); lawM = lambda r: .5 + np.sqrt(.25 + r * r)      # mass whose pull is the law's
_s = np.linspace(0, 1, 801)
def project(lr, M, R, q=QT):
    """mass in the cylinder less pi p^2 surface density, unit M_b; everything ends at R; below the first row the mass is 1 (CLF5's formula, on this lane's rows)"""
    dM = np.gradient(M, lr) / np.exp(lr); end = np.interp(np.log(R), lr, M); y = np.minimum(q, 1 - 1e-12) * R; Tm = np.arccosh(R / y); t = Tm[:, None] * _s; x = y[:, None] * np.cosh(t); v = np.interp(np.log(x), lr, dM); w = lambda f: np.trapz(f, _s, axis=1) * Tm
    return np.where(q < 1, np.interp(np.log(y), lr, M) + w(v * (1 - np.tanh(t)) * y[:, None] * np.sinh(t)) - .5 * y * w(v / np.cosh(t)), end)
def family(m, th, h=H, fr=1., n=NMAX, X=XT):
    """for every asked X: the halo; returns rows and projections"""
    W = 1 / 3e-2 + np.geomspace(.004, 400, 280); a = []
    for w in W:
        e = ends(w, m, th, fr, h, n); a += [(w, *x[:4]) for x in e[-1:]]
        if a and a[-1][1] > 400: break
    a = np.array(a); out = np.full((len(X), 7), np.nan); G = np.full((len(X), len(QT)), np.nan)
    for i, x in enumerate(X):
        k = np.flatnonzero((a[:-1, 1] - x) * (a[1:, 1] - x) <= 0)
        if not len(k): continue
        k = k[np.argmax(a[k, 3])]; lo, hi = a[k], a[k + 1]; best = min((lo, hi), key=lambda z: abs(np.log(z[1] / x)))
        for it in range(14):                                       # secant on ln X, kept inside the bracket
            if abs(best[1] / x - 1) < 2e-3: break
            t = np.log(x / lo[1]) / np.log(hi[1] / lo[1]); t = min(max(t, .1), .9) if it % 3 else .5; w = lo[0] + t * (hi[0] - lo[0]); e = ends(w, m, th, fr, h, n)
            if not len(e): hi = (w, 9e9, *hi[2:]); continue
            z = np.array((w, *e[-1][:4])); best = min((best, z), key=lambda q: abs(np.log(q[1] / x)))
            if (z[1] - x) * (hi[1] - x) > 0: hi = z
            else: lo = z
        o, f = halo(best[0], m, th, fr, h, n); r, M = o[:, 0], o[:, 1]; R = best[2]; j = r < R * np.exp(1.5 * h); s = (r > best[3]) & (r < R); dip = (M[s] / lawM(r[s])).min() if s.any() else 1.
        out[i] = x, R, best[3], best[4], best[0], dip, best[1]; G[i] = project(np.log(r[j]), M[j], R)
    return out, G
if __name__ == "__main__":
    th, k, n = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    for i in range(k, int((MT < 1).sum()), n):   # m above 1 is not needed
        f = f"{STORE}/w_{th:g}_{i:03d}.npz"
        if os.path.exists(f): continue
        o, G = family(MT[i], th); np.savez(f + ".tmp.npz", o=o, G=G); os.replace(f + ".tmp.npz", f); print(f"theta {th:g} m {MT[i]:.4f}: {np.isfinite(o[:, 1]).sum()} of {len(XT)} shares; worst X {np.nanmax(abs(o[:, 6] / o[:, 0] - 1)):.3f}", flush=True)
