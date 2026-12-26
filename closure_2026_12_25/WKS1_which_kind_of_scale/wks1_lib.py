"""WKS1 library: gas counts with weight w in the law's extra pull, and w runs with ONE quantity of the place: a length, a time, a density, a speed, the ordinary pull (no new scale), or the whole mass. What does each say in 36 cells of mass and radius?
v^2 = (stars + gas) + [law(stars + w gas) - (stars + w gas)]: Newton's pull is never touched.
Cells: FASHI and ALFALFA line widths (6 mass steps each, WOG1's), measured curves (4 mass steps x 5 places, DSP1's), companions (2 mass steps x 2 rings, inside and outside 150 kpc, CGS1's).
python3 -W ignore -B wks1_lib.py FOOT FORM KIND     FORM: extra (main) | whole (WOG1's: w on all the gas's pull) | wide (w from -1 to 3)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math; ARGV = sys.argv[:]; sys.argv = ["x", "none"]; HERE_ = os.path.dirname(os.path.abspath(__file__)); C24 = os.path.join(HERE_, "..", "..", "closure_2026_12_24"); sys.path[:0] = [os.path.join(C24, d) for d in ("WOG1_does_gas_count", "DSP1_does_the_miss_follow_spin")]
import wog1 as W; import dsp1 as S1; import cgs1 as C1, cgs1_lib as CL; import numpy as np; sys.argv = ARGV; HERE = HERE_; OUT = os.environ.get("WKS1_OUT", HERE); EXT = os.path.join(HERE, "..", "..", "_external_data", "wks1"); os.makedirs(EXT, exist_ok=True)
L10 = np.log10; G = W.P.G; A0 = W.P.A0; END = "WKS1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
KINDS = ("length", "time", "density", "speed", "pull", "mass"); MC = np.array([8., 9., 9.7, 10.3, 11.6]); MK = np.array([9.7, 10.5, 11.31]); WE = np.array([-24., -12, -6, -3, -1.6, -.8, -.4, -.2, 0, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1, 1.2, 1.4, 1.8, 2.6, 4, 7, 13, 25])
def v2law(b, r, a0): return .5 * (b + np.sqrt(b * b + 4 * a0 * r * b))
def kind(k, b, r, M, a0):
    """log of the quantity, from the ordinary pull b = G M(inside)/r in (km/s)^2, r in kpc and the LAW's own speed; never a measured speed"""
    if k == "length": return L10(r)
    if k[0] == "q": return L10(b * r / G) if k == "qinf" else L10(r) - float(k[1:]) * L10(b * r / G)      # lines r ~ M(inside)^q: 0 length, 1/4 time far out, 1/3 density, 1/2 pull, inf speed far out
    if k == "pull": return L10(b / r / a0)
    if k == "density": return L10(b / r ** 2)
    if k == "mass": return M + 0 * b
    v = .5 * L10(v2law(b, r, a0)); return v if k == "speed" else L10(r) - v
def heavy(b, gs, w, r, a0, form):
    """V^2 with the gas counted w times: in the extra pull only, or in all of it"""
    c = np.maximum(b - (1 - w) * gs, 1e-6 * b); return v2law(c, r, a0) + (0 if form == "whole" else b - c)
def lsqcell(cols, x): 
    """row that turns numbers into their slope on x beside the columns"""
    X = np.c_[cols, x]; return np.linalg.pinv(X)[-1]
def onehot(j): return np.eye(j.max() + 1)[j][:, np.bincount(j) > 0]
class Widths:
    def __init__(s, alf):
        t = s.t = W.widths(alf); s.K = W.steps(t); s.r, s.M, s.x = t["r"], t["mb"], t["x"]; s.st, s.gs = 1.12 * G * 10 ** t["ms"] / s.r, 1.28 * G * 10 ** t["mg"] / s.r; s.b = s.st + s.gs; s.P = []
        for k in s.K: i = np.flatnonzero(k); j = np.floor((s.M[i] - 9) / .25).astype(int); s.P.append((i, lsqcell(np.c_[onehot(j - j.min()), s.M[i]], s.x[i])))
    def slopes(s, y): return np.array([p @ y[i] for i, p in s.P])
    def pred(s, wf, a0, form): return s.slopes(.5 * L10(heavy(s.b, s.gs, wf(s.b, s.r, s.M), s.r, a0, form) / v2law(s.b, s.r, a0)))
class Curves:
    def __init__(s, only=None):
        D = S1.get(); m = L10(10 ** D["ms"] + 10 ** D["mg"]); ok = (D["inc"] >= 30) & (D["inter"] == 0) & (m >= 8); ok &= (D["src"] == 0) if only == "SPARC" else True; D = s.D = S1.sub(D, ok); s.m = L10(10 ** D["ms"] + 10 ** D["mg"]); s.x = D["mg"] - D["ms"] - S1.A.mid(np.clip(s.m, 8.5, 11.5)); s.src = D["src"]; i = D["id"]; s.b = np.maximum(D["st"] + D["gs"], 1.); s.gs = np.clip(D["gs"], 0, s.b); s.r = D["r"]; s.M = s.m[i]; s.j = np.digitize(s.m, MC) - 1; s.cells = [(a, u) for a in range(len(MC) - 1) for u in range(5)]; s.T = s.places(np.eye(1)); s.reset()
    def places(s, _):
        """(disc, place) -> two rings and their shares, DSP1's reading"""
        i, r, D = s.D["id"], s.r, s.D; c = np.searchsorted(i, np.arange(len(s.m) + 1)); a = np.zeros((len(s.m), 5, 2), int); f = np.full((len(s.m), 5), np.nan)
        for j in range(len(s.m)):
            R = r[c[j]:c[j + 1]]; u = np.array(S1.US) * R[-1]; k = np.clip(np.searchsorted(R, u), 1, max(len(R) - 1, 1)); lo, hi = c[j] + k - 1, c[j] + np.minimum(k, len(R) - 1); d = np.maximum(r[hi] - r[lo], 1e-9); a[j, :, 0], a[j, :, 1] = lo, hi; g = np.clip((u - r[lo]) / d, 0, 1); g[(u < .9 * R[0]) | (u < .8 * D["Rd"][j])] = np.nan; f[j] = g
        return a, f
    def at(s, y): a, f = s.T; return (1 - f) * y[a[..., 0]] + f * y[a[..., 1]]
    def reset(s):
        ok = np.isfinite(s.T[1]); s.P = []
        for a, u in s.cells: k = np.flatnonzero((s.j == a) & ok[:, u]); s.P.append((k, u, np.c_[np.stack([1. * (s.src[k] == q) for q in range(3) if (s.src[k] == q).sum() >= 4], 1), s.m[k]]))
        s.L = [lsqcell(X, s.x[k]) for k, u, X in s.P]
    def slopes(s, y, m=None, x=None, w=None):
        """robust slope in each cell (far discs count less); y is one number per ring"""
        Y = s.at(y); o = []; m = s.m if m is None else m; x = s.x if x is None else x
        for k, u, X in s.P: q = Y[k, u]; g = np.isfinite(q) & (abs(q) < .6); o.append(S1.robust(np.c_[X[:, :-1], m[k], x[k]][g], q[g], None if w is None else w[k][g])[0][-1])
        return np.array(o)
    def pred(s, wf, a0, form): Y = s.at(.5 * L10(heavy(s.b, s.gs, wf(s.b, s.r, s.M), s.r, a0, form) / v2law(s.b, s.r, a0))); return np.array([p @ Y[k, u] for p, (k, u, X) in zip(s.L, s.P)])
class Comps:
    def __init__(s, iso=500.):
        s.s = q = C1.Sky(**({} if iso == 500. else dict(iso=iso))); H = q.H; s.h = q.u; s.inv = q.inv; s.ms, s.mg, s.M, s.x = H["ms"][s.h], H["mg"][s.h], H["mb"][s.h], q.x; s.RR = CL.RR[None]; s.b = G * 10 ** s.M[:, None] / s.RR; s.gs = G * 10 ** s.mg[:, None] / s.RR; s.cells = [(q.mb >= a) & (q.mb < b) & ((q.R >= 150) == z) for a, b in zip(MK[:-1], MK[1:]) for z in (False, True)]; s.L = []
        for k in s.cells: i = np.flatnonzero(k); _, m = np.unique(np.digitize(q.mb[i], CL.MB), return_inverse=True); s.L.append((i, lsqcell(np.c_[np.eye(m.max() + 1)[m], q.mb[i]], q.x[i])))
    def ls(s, V2): return L10(CL.sigma(V2, s.inv, s.s.R, s.s.K))
    def slopes(s, y): return np.array([p @ y[i] for i, p in s.L])
    def pred(s, wf, a0, form):
        if not hasattr(s, "base") or s.base[0] != a0: s.base = (a0, s.ls(v2law(s.b, s.RR, a0)))
        return s.slopes(s.ls(heavy(s.b, s.gs, wf(s.b, s.RR, s.M[:, None]), s.RR, a0, form)) - s.base[1])
def everyone(): return [Widths(False), Widths(True), Curves(), Curves("SPARC"), Comps(), Comps(1000.)]
NAMES = ("F", "A", "C", "CS", "K", "K1"); SIZE = (6, 6, 20, 20, 4, 4); COL = {n: slice(sum(SIZE[:i]), sum(SIZE[:i + 1])) for i, n in enumerate(NAMES)}
def span(E, k, a0): u = np.concatenate([kind(k, e.b, e.r, e.M, a0) if not isinstance(e, Comps) else kind(k, e.b, e.RR, e.M[:, None], a0)[:, (CL.RR > 30) & (CL.RR < 350)].ravel()[::20] for e in E]); return np.percentile(u, (1, 99))
def ramp(k, a0, lo, hi, w0, w1, form):
    a, b = (-1., 3.) if form == "wide" else (0., 1.); return lambda B, r, M: np.clip(w0 + (w1 - w0) * (kind(k, B, r, M, a0) - lo) / (hi - lo), a, b)
if __name__ == "__main__":
    ft, form, k = ARGV[1:4]; a0 = A0[ft]; E = everyone(); lo, hi = span([E[0], E[2], E[4]], k, a0); R, Q = [], []
    for w0 in WE:
        for w1 in WE:
            if (w0 == w1 and k != "length") or (w0 < 0 and w1 <= 0) or (w0 >= 1 and w1 > 1 and form != "wide"): continue
            R.append(np.concatenate([e.pred(ramp(k, a0, lo, hi, w0, w1, form), a0, form) for e in E])); Q.append((w0, w1))
    np.savez(os.path.join(EXT, f"lib_{ft}_{form}_{k}.npz"), P=np.array(R), Q=np.array(Q), span=(lo, hi)); print(ft, form, k, len(R), "ramps; quantity from %.2f to %.2f" % (lo, hi)); print(END)
