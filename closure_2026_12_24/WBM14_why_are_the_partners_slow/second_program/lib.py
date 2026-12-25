"""Second program of WBM14: pairs, own matching, contrasts of kinds. Real speeds come only through real(list) of base.py, which tests never call.
Matching: each of the seven properties is turned into a normal score by its rank in the list, then all seven are whitened together (so colour counts at given brightness). 3 nearest, no limit on the distance.
Balanced pool: weights on the pool that give it the strong pairs' means, squares and products of the seven scores (entropy balancing).
(First tried: the 3 most alike in the pool to each strong pair. That gave a planted slowness of oddness back at 0.3 to 0.5 only, because nearest partners lack odd pairs on BOTH sides: testA_first_balance.out. Row 'balance by partners'.) Information only; kappa = 1/2 FITTED; footings never pooled."""
from base import *
sys.path.append(os.path.join(D24, "WBM13_without_the_double_looking_stars", "second_program"))
import readings as RD
from readings import wmed
from scipy.spatial import cKDTree
from scipy.special import ndtri
CL = dict(U="cU", R="cR", N="cN"); NS = 64; SG = np.load(os.path.join(OLD, "sign.npz")); _P, _V = {}, {}


def get(l):
    if l not in _P:
        L = RD.List(l) if l in WIDE else pairs(l); p = L.p if l in WIDE else L; p["L"] = L if l in WIDE else None
        b = np.argmin(p["MG"], 0); at = np.arange(len(b)); C = p["C"]; q = SG[l + "|p"]; p["dbl"] = 1 - (1 - q[0]) * (1 - q[1]); p["b"] = b; p["ang"] = p["sep"] * 1e3 / p["d"]
        p["seven"] = np.stack([p["MG"][b, at], p["MG"][1 - b, at], C[b, at], C[1 - b, at], np.log(p["d"]), np.log(p["err"]), p["R"].max(0)], 1); p["ok"] = np.isfinite(p["seven"]).all(1) & (p["ang"] >= (4 if l[0] == "c" else 0)); _P[l] = p
    return _P[l]


def keep(l, row="main"):
    p = get(l); k = p["ok"] & ((p["dbl"] <= .2) | (row == "doubles in"))
    if row == "ruwe": k = k & (p["R"] < 1.05).all(0)
    if row == "mg4": k = k & (p["MG"] > 4).all(0)
    return k


def sky(l, g="N", case="main"):
    if (l, g, case) not in _V:
        f = os.path.join(TMP, "sky_%s_%s_%s.npy" % (case, l, g))
        if not os.path.exists(f): f = os.path.join(OLD, "sky_%s_%s_%s.npy" % (case, l, g))
        _V[l, g, case] = np.log(np.load(f, mmap_mode="r")[:NS]).astype(np.float32)
    return _V[l, g, case]


def space(l, how="whitened"):
    """coordinates for matching: of the wide list and of its close list, on one scale"""
    a, b = get(l), get(CL[l]); X = np.r_[a["seven"], b["seven"]]; k = np.r_[keep(l), keep(CL[l])]; n = len(a["ok"])
    if how == "units": Y = X / np.array([.3, .3, .1, .1, 1, .15, .1]); Y[:, 4] = np.exp(X[:, 4]) / RD.UNIT[l]
    else:
        Y = np.zeros_like(X)
        for j in range(7): s = np.sort(X[k, j]); Y[:, j] = ndtri(np.clip((np.searchsorted(s, X[:, j], "left") + np.searchsorted(s, X[:, j], "right")) / 2 / len(s), .5 / len(s), 1 - .5 / len(s)))
        if how == "whitened": w, U = np.linalg.eigh(np.cov(Y[k].T)); Y = Y @ U / np.sqrt(w)
    return np.where(np.isfinite(Y), Y, 0)[:n], np.where(np.isfinite(Y), Y, 0)[n:]


def near(X, a, Y, b, k):
    """indices (into b's list) of the k nearest of Y[b] for each of X[a]"""
    j = cKDTree(Y[b]).query(X[a], k=k)[1]; return b[j.reshape(len(a), k)]


def balance(X, Y):
    """weights on the rows of Y that give them the means, squares and products of X"""
    i, j = np.triu_indices(7); q = lambda Z: np.c_[Z, Z[:, i] * Z[:, j]]; A, B = q(X), q(Y); m = A.mean(0); sd = A.std(0); B = (B - m) / sd; b = np.zeros(B.shape[1])
    f = lambda b: (lambda e: np.log(np.exp(e - e.max()).sum()) + e.max())(B @ b) + .5e-4 * b @ b
    for _ in range(60):
        e = B @ b; w = np.exp(e - e.max()); w /= w.sum(); g = w @ B + 1e-4 * b; H = (B.T * w) @ B - np.outer(w @ B, w @ B) + np.eye(len(b)) * 1e-4; st = np.linalg.solve(H, g); t = 1.
        while f(b - t * st) > f(b) and t > 1e-6: t /= 2
        b = b - t * st
        if abs(g).max() < 1e-6: break
    return w, abs(w @ B).max(), 1 / (w ** 2).sum()


class Kind:
    """who is compared with whom in one list, one footing, one row"""
    def __init__(s, l, f, row="main", how="whitened", k=3, bal="weights"):
        W, C = get(l), get(CL[l]); X, Y = space(l, how); y, yc = W["gN"] / A0[f], C["gN"] / A0[f]; K, Kc = keep(l, row), keep(CL[l], row); s.l, s.f = l, f; s.weak = np.flatnonzero(K & (y < 1)); s.strong = np.flatnonzero(K & (y > 4)); s.mid = np.flatnonzero(K & (y >= 1) & (y <= 4)); s.close = np.flatnonzero(Kc & (C["sep"] >= .3) & (C["sep"] <= 2)); s.n = dict(strong=len(y), mid=len(y), close=len(yc))
        s.A = dict(strong=near(X, s.weak, X, s.strong, k), mid=near(X, s.weak, X, s.mid, k), close=near(X, s.weak, Y, s.close, k)); s.B = dict(strong=s.strong[:, None], mid=near(X, s.strong, X, s.mid, k), close=near(X, s.strong, Y, s.close, k)); s.w = {q: (np.bincount(s.A[q].ravel(), minlength=s.n[q]).astype(float), np.bincount(s.B[q].ravel(), minlength=s.n[q]).astype(float)) for q in s.A}; s.info = {}
        if bal == "weights":
            for q, Z, i in (("mid", X, s.mid), ("close", Y, s.close)): w, off, neff = balance(X[s.strong], Z[i]); z = np.zeros(s.n[q]); z[i] = w * len(i); s.w[q] = (s.w[q][0], z); s.info[q] = (round(float(off), 3), int(neff))

    def con(s, q, V, boot=None):
        """middle ln speed of the kind minus that of the balanced pool. boot: how often each pair is drawn"""
        o = []
        for w in s.w[q]: w = w if boot is None else w * boot; i = np.flatnonzero(w > 0); o.append(wmed(np.atleast_2d(V)[:, i], w[i]))
        return o[0] - o[1]

    def base(s, q, g="N", case="main"): return s.con(q, sky(s.l if q != "close" else CL[s.l], g if q != "close" else "N", case))


def boots(s, q, v, n=200, seed=7):
    g = np.random.default_rng([seed, WIDE.index(s.l), "strong mid close".split().index(q)]); N = s.n[q]; return np.array([s.con(q, v, np.bincount(g.integers(0, N, N), minlength=N))[0] for _ in range(n)])


def join(c, e, w=None):
    """lists joined; e: list -> error. returns value, weights"""
    if w is None: w = {l: 1 / e[l] ** 2 for l in e}
    t = sum(w.values()); return sum(w[l] * c[l] for l in c) / t, {l: w[l] / t for l in w}


def word_A(T, eT, I, eI):
    d = (T - I) / np.hypot(eT, eI)                                           # how far T lies below I, in errors
    if I <= -3 * eI: return "IN PART" if -d >= 2.5 else "KIND"
    return "LUCK" if abs(I) < 2 * eI and abs(d) >= 2.5 else "CANNOT TELL"
