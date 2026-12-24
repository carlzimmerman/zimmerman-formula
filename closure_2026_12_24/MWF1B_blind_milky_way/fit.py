"""MWF1B: fits and words."""
from field import *
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
from scipy.stats import chi2 as C2
D = np.load(os.path.join(HERE, "table.npz")); RDS = D["RDS"]; ND = CubicSpline(RDS, D["N"][:-2]); NB, NG = D["N"][-2], D["N"][-1]
RS = np.sqrt(RK ** 2 + ZK ** 2); VOBS = np.array([234.6, 211.3, 182.8]); VERR = np.array([1.7, 3.9, 13.7])
CEN = np.array([2.6, 33.1, 1.3e10, 1.0]); SIG = np.array([.5, 3.0, .4e10, .15]); FOOT = ["canonical", "alt"]
def pr(*a): print(*a, flush=True)
def newt(p): return ND(p[0]) * p[1] + NB * p[2] / 1e10 + NG * p[3]
def cold_ball(vn, a0, eps):
    """round reading: returns v2 at the 3 radii, pulls at the rows"""
    gN = vn[:3] / RV; v2 = g_law(gN, a0, eps) * RV
    gS = vn[46:] / RS; gc = g_law(gS, a0, eps) - gS
    return v2, vn[3:46] + gc * ZK / RS
def feats(X):
    y = np.atleast_2d(X); x = np.c_[(y[:, 0] - 2.6), (y[:, 1] - 33) / 10, (y[:, 2] / 1e10 - 1.3), (y[:, 3] - 1) * 2]
    from itertools import combinations_with_replacement as cw
    c = [np.ones(len(x))]
    for d in (1, 2, 3): c += [np.prod(x[:, list(k)], axis=1) for k in cw(range(4), d)]
    c += [x[:, 0] ** 4, x[:, 0] ** 5, x[:, 0] ** 3 * x[:, 1], x[:, 0] ** 3 * x[:, 2], x[:, 0] ** 3 * x[:, 3]]
    return np.array(c).T
COEF = {}; Xd = D["X"]
for i, f in enumerate(FOOT):
    for j, e in enumerate((EPS, 0.)):
        base = np.array([np.r_[cold_ball(newt(x), A0[f], e)] for x in Xd]); y = np.log(D["E"][:, 2 * i + j] / base)
        A = feats(Xd); c = np.linalg.lstsq(A[:100], y[:100], rcond=None)[0]; r = np.abs(A[100:] @ c - y[100:])
        COEF[f, e] = np.linalg.lstsq(A, y, rcond=None)[0]
        if __name__ == "__main__": pr("table", f, "eps", e, "held out, worst: speed %.5f pull %.5f" % (r[:, :3].max() / 2, r[:, 3:].max()))
RHOC = 3 * (67.4 / 1e3) ** 2 / (8 * math.pi * G); h = .674
def cbar(lm): return .905 - .101 * (lm + math.log10(h) - 12)
def nfw_M(lm, lc, r):
    M = 10 ** lm; c = 10 ** lc; r2 = (3 * M / (800 * math.pi * RHOC)) ** (1 / 3); m = lambda x: np.log1p(x) - x / (1 + x)
    return M * m(c * r / r2) / m(c)
def predict(model, p, f=None, eps=EPS, w=1.0):
    vn = newt(p)
    if model == "bare": v2, k = vn[:3], vn[3:46]
    elif model == "halo": v2 = vn[:3] + G * nfw_M(p[4], p[5], RV) / RV; k = vn[3:46] + G * nfw_M(p[4], p[5], RS) * ZK / RS ** 3
    else:
        v2, k = cold_ball(vn, A0[f], eps)
        if model != "round":
            q = np.exp(feats(p[:4])[0] @ COEF[f, eps]); v2, k = v2 * (1 + w * (q[:3] - 1)), k * (1 + w * (q[3:] - 1))
    return np.sqrt(v2), k / KU
def fit(model, f=None, eps=EPS, w=1., cen=CEN, sig=SIG, kerr=KERR, vo=VOBS, ve=VERR, ko=KOBS, starts=None):
    n = 6 if model == "halo" else 4; sc = np.r_[1, 10, 1e10, .3, 1, .1][:n]
    def parts(q):
        p = q * sc; v, k = predict(model, p, f, eps, w)
        o = [(v - vo) / ve, (k - ko) / kerr, (p[:4] - cen) / sig]
        if n == 6: o[2] = np.r_[o[2], (p[5] - cbar(p[4])) / .11]
        return o
    lo = np.r_[1.3, 18, .2e10, .4, 10, .2][:n] / sc; hi = np.r_[4.3, 48, 2.7e10, 1.6, 13.5, 2.][:n] / sc; best = None
    for s in starts or [(2.6, 33, 1.3e10, 1.), (2.0, 36, .9e10, 1.1), (3.2, 30, 1.6e10, .9)]:
        s = np.clip(np.r_[s, 12., .9][:n] / sc, lo + 1e-6, hi - 1e-6)
        r = least_squares(lambda q: np.concatenate(parts(q)), s, bounds=(lo, hi), xtol=1e-11, ftol=1e-11)
        if best is None or r.cost < best.cost: best = r
    o = parts(best.x); p = best.x * sc; v, k = predict(model, p, f, eps, w); c = [float((x ** 2).sum()) for x in o]
    tot = sum(c); dof = 45 if n == 6 else 46; pv = C2.sf(tot, dof); mx = max(np.abs(o[0]).max(), np.abs(o[2]).max())
    word = "ONE MILKY WAY DOES IT" if pv >= .01 and mx <= 2 else "STRAINED" if pv >= .0027 and mx <= 3 else "FAILS"
    return dict(tot=tot, c=c, p=p, v=v, k=k, pv=pv, word=word, ds=o[0], dp=o[2], res=o)
def show(name, r, H=None):
    p = r["p"]
    s = f"{name:26s} {r['word']:22s} chi2 {r['tot']:6.1f} = speeds {r['c'][0]:5.1f} + pulls {r['c'][1]:5.1f} + priors {r['c'][2]:5.1f}; p {r['pv']:.2g}; Rd {p[0]:.2f} col {p[1]:.1f} bulge {p[2]/1e10:.2f} gas {p[3]:.2f}"
    if len(p) == 6: s += f" lgM200 {p[4]:.2f} c {10**p[5]:.1f}"
    s += f"; V {r['v'].round(1)}; off: V {r['ds'].round(1)} priors {r['dp'].round(1)}"
    if H is not None:
        d = r["tot"] - H["tot"] - 2 * math.log(46); lv = lambda d: ("LEVEL" if abs(d) < 6 else ("FAR " if abs(d) >= 12 else "") + ("halo AHEAD" if d > 0 else "calm form AHEAD"))
        s += f"; minus halo raw {r['tot']-H['tot']:+.1f}, after 2 x 3.8 {d:+.1f} {lv(d)}"
    pr(s); return s
