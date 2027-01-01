"""OWH17: the push's energy W(D_0, ..., D_n) of FROZEN_CRITERIA.md section 2, one text for all programs of the lane.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import mpmath as mp, numpy as np
EPS, D0, BG = .003, .08 / 1.08, .0752; E0 = .08; FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
END = "Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."


# ---- arrays
def E(D):
    """U' : 0 up to D0, the steep step filled in, then the root of D = E/(1+E) + eps E"""
    D = np.asarray(D, float); b = 1 + EPS - D; r = np.sqrt(b * b + 4 * EPS * D); hi = np.where(b > 0, 2 * D / (b + r), (r - b) / (2 * EPS)); return np.where(D <= D0, 0., np.where(hi > E0, hi, (D - D0) / EPS))
def dE(D): D = np.asarray(D, float); e = E(D); return np.where(D <= D0, 0., np.where(e > E0, 1 / (1 / (1 + e) ** 2 + EPS), 1 / EPS))
def U(D): D = np.asarray(D, float); e = E(D); m = np.maximum(e, E0); return np.where(D <= D0, 0., e * D - (D0 * np.minimum(e, E0) + (m - E0) - np.log((1 + m) / (1 + E0)) + EPS * e * e / 2))
def S(D): t = np.clip(2 * np.asarray(D, float) / D0 - 1, 0, 1); return t * t * (3 - 2 * t)
def dS(D): t = np.clip(2 * np.asarray(D, float) / D0 - 1, 0, 1); return 12 * t * (1 - t) / D0
def ddS(D): t = 2 * np.asarray(D, float) / D0 - 1; return np.where((t > 0) & (t < 1), 24 * (1 - 2 * t) / D0 ** 2, 0.)


# ---- one number, many digits: value, slope, second slope
def mU(D):
    D = mp.mpf(D)
    if D <= D0: return mp.mpf(0), mp.mpf(0), mp.mpf(0)
    b = 1 + mp.mpf(EPS) - D; e = (-b + mp.sqrt(b * b + 4 * mp.mpf(EPS) * D)) / (2 * mp.mpf(EPS)); j = 1 / (1 / (1 + e) ** 2 + EPS)
    if e <= E0: e = (D - D0) / EPS; j = 1 / mp.mpf(EPS)
    m = max(e, mp.mpf(E0)); return e * D - (D0 * min(e, mp.mpf(E0)) + (m - E0) - mp.log((1 + m) / (1 + mp.mpf(E0))) + EPS * e * e / 2), e, j
def mS(D):
    t = 2 * mp.mpf(D) / D0 - 1
    if t <= 0: return mp.mpf(0), mp.mpf(0), mp.mpf(0)
    if t >= 1: return mp.mpf(1), mp.mpf(0), mp.mpf(0)
    return t * t * (3 - 2 * t), 12 * t * (1 - t) / D0, 24 * (1 - 2 * t) / mp.mpf(D0) ** 2


def terms(n, b=BG, law="F"):
    """W as a sum of c_t f_t(|v_t|), v_t = Sum_i c_ti D_i; kinds 0 (loose), 1..n. law 'F': the page's; 'own': OWH12's, every kind (0 too) for itself; 'one': loose bits with halo 1 only"""
    e = lambda *q: tuple(1 if i in q else 0 for i in range(n + 1)); T = []
    if law == "own": T = [(1, e(i), mU) for i in range(n + 1)] + [(-b, e(i), mS) for i in range(1, n + 1)]
    elif law == "one": T = [(1, e(0, 1), mU)] + [(1, e(k), mU) for k in range(2, n + 1)] + [(-b, e(k), mS) for k in range(1, n + 1)]
    else:
        T = [(1 - n, e(0), mU)] + [(1, e(0, k), mU) for k in range(1, n + 1)] + [(-b, e(k), mS) for k in range(1, n + 1)]
    return [t for t in T if t[0] != 0]
def pairs(m): return [(i, j) for i in range(m) for j in range(i, m)]


def gram(D, T):
    """value, first and second slopes of w = Sum c f(|v|) with the numbers d_ij = D_i.D_j, i <= j"""
    m = len(D); A = pairs(m); dot = lambda a, b: sum(x * y for x, y in zip(a, b)); w = mp.mpf(0); w1 = {a: mp.mpf(0) for a in A}; w2 = {(a, c): mp.mpf(0) for a in A for c in A}
    for c, q, fun in T:
        v = [sum(q[i] * D[i][s] for i in range(m)) for s in range(3)]; n = mp.sqrt(dot(v, v)); f, e, j = fun(n); w += c * f
        if e == 0 and j == 0: continue
        g = {(i, l): (1 if i == l else 2) * q[i] * q[l] for i, l in A}; p, r = e / (2 * n), (j - e / n) / (4 * n * n)
        for a in A:
            if g[a] == 0: continue
            w1[a] += c * p * g[a]
            for h in A:
                if g[h]: w2[a, h] += c * r * g[a] * g[h]
    return w, w1, w2


# ---- fields on a grid: D has the shape (kinds, parts of a vector, ...)
def field(D, b=BG, law="F"):
    """w and its slopes dw/dD_i, same shape as D. law as in terms()"""
    D = np.asarray(D); n = len(D) - 1; ab = lambda v: np.sqrt((v ** 2).sum(0)) + 1e-300; G = np.zeros_like(D); w = np.zeros(D.shape[2:])
    def put(c, q, f, df):
        nonlocal w
        v = sum(D[i] for i in q); a = ab(v); w = w + c * f(a); g = c * v * (df(a) / a)
        for i in q: G[i] += g
    if law == "own":
        for i in range(n + 1): put(1, (i,), U, E)
    elif law == "one":
        put(1, (0, 1), U, E); [put(1, (k,), U, E) for k in range(2, n + 1)]
    else:
        if n != 1: put(1 - n, (0,), U, E)
        for k in range(1, n + 1): put(1, (0, k), U, E)
    for k in range(1, n + 1): put(-b, (k,), S, dS)
    return w, G
