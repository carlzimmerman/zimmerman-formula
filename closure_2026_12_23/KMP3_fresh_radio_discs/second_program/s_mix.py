"""Shift against share. Misses in units of the spread, not pulled in:
 main body (Student shape) moved as a whole by a * S y / spread, plus a slow group (mean -d, own width) whose share is logistic in y.
 a is in units of q; 'share' is the growth of the slow group's share per unit of y (y spans about 0 to 0.8).
Run by itself, this file only tests the method on shuffled misses with made-up effects."""
from s_lib import *
from scipy.optimize import minimize
from scipy.stats import t as Tdist, norm
def parts(o, y, i):
    c, N, g = o.design(y, i); t = c - N @ solve(N, c); return t, t/(o.S/o.sp)[i], demean(np.clip(o.z, -12, 12)[i], g)
def nll(p, z, t, yr, each=False):
    m, ls, ldf, c0, c1, dd, lw, a = p; s = np.exp(ls); mu = m + a*t
    q = 1/(1 + np.exp(-(c0 + c1*yr)))
    l = -np.log((1-q)*Tdist.pdf((z-mu)/s, np.exp(ldf))/s + q*norm.pdf(z, mu-dd, np.exp(lw)) + 1e-300)
    return l if each else l.sum()
B = [(-2, 2), (-1.5, 1), (.7, 4), (-6, 0), (-12, 12), (2, 9), (-.7, 1.4), (-3, 3)]
def fit(z, t, yr, cube=None):
    best = min((minimize(nll, [0.1, -.1, 2.3, c, 0, dd, .3, 0], (z, t, yr), method="L-BFGS-B", bounds=B) for c, dd in ((-3, 3.5), (-2, 2.5))), key=lambda r: r.fun)
    p = best.x; q = 1/(1+np.exp(-p[3])); out = dict(a=p[7], share=q*(1-q)*p[4], mean_share=q, off=p[5], p=p)
    if cube is not None:   # errors from scores summed over cubes, on parameters away from their bounds
        fr = [j for j in range(8) if B[j][0]+1e-3 < p[j] < B[j][1]-1e-3]; h = 1e-3
        def sc(p0): return np.column_stack([(nll(p0+h*np.eye(8)[j], z, t, yr, True)-nll(p0-h*np.eye(8)[j], z, t, yr, True))/(2*h) for j in fr])
        s0 = sc(p); H = np.column_stack([(sc(p+h*np.eye(8)[j]).sum(0)-sc(p-h*np.eye(8)[j]).sum(0))/(2*h) for j in fr]); H = (H+H.T)/2
        k = np.unique(cube, return_inverse=True)[1]; Sg = np.column_stack([np.bincount(k, c) for c in s0.T]); Hi = np.linalg.pinv(H)
        V = np.maximum(Hi @ (Sg.T @ Sg) @ Hi, 0) ; Vh = np.linalg.pinv(H); e = np.zeros(8)
        e[fr] = np.sqrt(np.maximum(np.diag(V), np.diag(Vh))); out.update(ea=e[7], eshare=q*(1-q)*e[4])
    return out
def join(R, k, ek):
    # a set whose slow group runs to a bound (no usable error) gets no vote on the share
    v = np.array([r[k] for r in R]); er = np.array([r[ek] for r in R]); w = np.where(er > 1e-6, 1/np.maximum(er, 1e-6)**2, 0); return (v*w).sum()/w.sum(), w.sum()**-.5
if __name__ == "__main__":
    d, zc = load(); Y = split(d, zc["y"]); C = split(d, zc["cube"]); O = build(d, "canonical"); rng = np.random.default_rng(11)
    base = {s: (O[s].fit.copy(), O[s].sp.copy(), O[s].z.copy()) for s in SETS}; ALL = {"none": [], "shift -0.10": [], "share +0.10 per y, 3.5 spreads slow": []}
    for _ in range(8):
        sh = {s: (rng.permutation(len(Y[s])), rng.random(len(Y[s]))) for s in SETS}
        for nm in ALL:
            R = []
            for s in SETS:
                f, sp, z = base[s]; v = z[sh[s][0]].copy(); y = Y[s]
                if "share" in nm: v = v - 3.5*(sh[s][1] < .10*y)
                O[s].reclean(f + sp*v + (-.1*O[s].S*y if "shift" in nm else 0)); i = np.ones(len(y), bool)
                r = fit(*[parts(O[s], y, i)[j] for j in (2, 0, 1)], C[s]); r["q"] = O[s].slope(y); R.append(r)
            ALL[nm].append([*join(R, "a", "ea"), *join(R, "share", "eshare"), np.mean([r["q"] for r in R])])
    for nm in ALL:
        a = np.array(ALL[nm]); m, sd = np.nanmean(a, 0), np.nanstd(a, 0)
        print(f"{nm:38s} shift comes back {m[0]:+.3f} (scatter {sd[0]:.3f}, claimed {m[1]:.3f}); share {m[2]:+.3f} (scatter {sd[2]:.3f}, claimed {m[3]:.3f}); plain mean q of the three {m[4]:+.3f}")
