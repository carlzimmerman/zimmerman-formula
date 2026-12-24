"""Second program: my own matching, the frozen fit, shares and gaps. No real speed is read here; the callers hand speeds in."""
from base import *
from scipy.spatial import cKDTree
UNIT = dict(U=30., R=50., N=50.); GAM = {"canonical": 1.1614, "alt": 1.1917}; SYS = {"U": dict(canonical=.0412, alt=.0300), "R": dict(canonical=.0200, alt=.0279)}; SYS["N"] = SYS["U"]             # never-used list: WBM7 gives it the near list's
_H = {}


def frozen():
    if not _H:
        sys.path.insert(0, os.path.join(D24, "WBM9_stars_weighed_by_colour_too")); import wbm9_lib as L; L.W.H.models(); _H["H"] = L.W.H
    return _H["H"]


class List:
    def __init__(self, l):
        import wbm11_lib
        p = pairs(l); self.l, self.p = l, p; b = np.argmin(p["MG"], 0); at = np.arange(len(b)); C = p["C"]; assert np.isfinite(C).all()
        self.X = np.stack([p["MG"][b, at] / .3, p["MG"][1 - b, at] / .3, C[b, at] / .1, C[1 - b, at] / .1, p["d"] / UNIT[l], np.log(p["err"]) / .15, p["R"].max(0) / .1], 1); self.y = {f: p["gN"] / A0[f] for f in FOOTS}; self.sep = p["sep"]

    def match(self, f, keep, k=3, far=3.):
        """weak pairs and their three most alike strong pairs; a partner more than three units away is not used"""
        a, b = np.flatnonzero(keep & (self.y[f] < 1)), np.flatnonzero(keep & (self.y[f] > 4)); d, j = cKDTree(self.X[b]).query(self.X[a], k=k); ok = d < far; h = ok.any(1); w = ok[h] / ok[h].sum(1)[:, None]; q = np.zeros(len(keep)); np.add.at(q, b[j[h]].ravel(), w.ravel()); s = np.flatnonzero(q > 0); return a[h], s, q[s]


def wmed(v, w):
    o = np.argsort(v, axis=-1); v = np.take_along_axis(v, o, -1); c = np.cumsum(w[o], -1); t = c - w[o] / 2; return np.array([np.interp(c_[-1] / 2, t_, v_) for c_, t_, v_ in zip(np.atleast_2d(c), np.atleast_2d(t), np.atleast_2d(v))])


def matched(V, m): V = np.log(np.atleast_2d(V)); return np.median(V[:, m[0]], 1) - wmed(V[:, m[1]], m[2])


def fitted(V, L, f, keep, seeds=1):
    H = frozen(); g = L.p["gN"][keep].astype(float); return np.array([np.mean([H.gamma_fit(g, v[keep].astype(float), f, np.random.default_rng([31, s]))[0] for s in range(seeds)]) for v in np.atleast_2d(V)])


def combine(T, f, real=None):
    """T[l] = dict(fN, fB, mN, mB): both readings over the skies of the two laws, list by list; real[l] = (fit, matched).
    One weight per list for both readings, so that no gap comes from unlike weights."""
    ls = list(T); A, st, sy = {}, {}, {}
    for l in ls:
        t = T[l]; D = {r: t[r + "B"].mean() - t[r + "N"].mean() for r in "fm"}; A[l] = {r: {h: (t[r + h] - t[r + "N"].mean()) / D[r] for h in "NB"} for r in "fm"}; st[l] = np.mean([max(A[l][r][h].std(ddof=1) for h in "NB") for r in "fm"]); sy[l] = SYS[l][f] / (GAM[f] - 1)
        if real: A[l]["real"] = {r: (real[l][i] - t[r + "N"].mean()) / D[r] for i, r in enumerate("fm")}
    w = {l: 1 / (st[l] ** 2 + sy[l] ** 2) for l in ls}; s = sum(w.values()); w = {l: x / s for l, x in w.items()}; J = {r: {h: sum(w[l] * A[l][r][h] for l in ls) for h in "NB"} for r in "fm"}; S = sum(w[l] * sy[l] for l in ls); o = dict(w=w, sys=S)
    for r in "fm": o["st" + r] = max(J[r][h].std(ddof=1) for h in "NB"); o["er" + r] = float(np.hypot(o["st" + r], S))
    o["gs"] = {h: J["m"][h] - J["f"][h] for h in "NB"}; o["gaperr"] = max((J["m"][h] - J["f"][h]).std(ddof=1) for h in "NB")
    if real: o["f"], o["m"] = (float(sum(w[l] * A[l]["real"][r] for l in ls)) for r in "fm"); o["gap"] = o["m"] - o["f"]; o["each"] = {l: (float(A[l]["real"]["f"]), float(A[l]["real"]["m"]), max((A[l]["m"][h] - A[l]["f"][h]).std(ddof=1) for h in "NB")) for l in ls}
    return o


def word_gap(g, e):
    z = [abs(a) / b for a, b in zip(g, e)]; return "IT IS THERE" if all(a / b >= 2.5 for a, b in zip(g, e)) else "IT IS NOT THERE" if max(z) < 1 else "CANNOT TELL"


def word_share(a, e):
    N, B = [abs(x) / y for x, y in zip(a, e)], [abs(x - 1) / y for x, y in zip(a, e)]
    for near, far, n in ((N, B, "NEWTON"), (B, N, "THE BOOST")):
        if max(near) < 2 and min(far) >= 2: return ("FAVOURS " if min(far) >= 3 else "LEANS ") + n
    return "CANNOT TELL"
