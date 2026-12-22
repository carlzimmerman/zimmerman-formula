#!/usr/bin/env python3
"""NWT29 library: one cold profile on both KiDS stacks. KRR is a plain quadratic; RAW11 fits one level per lens bin first, so the joint problem is convex
only at fixed levels. Floors: branch and bound over boxes of the four levels, each box floored by a tangent plane whose least value over class x box sits
at a corner of each. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
import math, heapq, itertools, warnings
import numpy as np
from scipy.optimize import nnls, minimize
warnings.filterwarnings("ignore", message=".*encountered in matmul")
HERE = os.path.dirname(os.path.abspath(__file__)); FEET = ("canonical", "alt"); X = 5.41; LK, LR = 73.68, 68.71; NODES = np.arange(9.0, 12.01, 0.5); NB = {0.30: 4, 0.15: 8}
Z = np.load(os.path.join(HERE, "cache", "response.npz")); KD = np.load(os.path.join(HERE, "cache", "kids.npz")); RG = Z["RG"]; LGA = Z["lga"]; MB = 10 ** LGA; IX = Z["IX"]; RR = Z["RR"]; h48 = float(KD["hart"])
law = lambda M, r, qu: 0.5 * M + np.sqrt(0.25 * M ** 2 + M * qu * r ** 2)
hats = lambda lg: np.array([np.interp(lg, NODES, np.eye(7)[g]) for g in range(7)]).T                      # (masses, 7)
edges = lambda dex: 10 ** (-dex * np.arange(NB[dex], -1, -1.0))
def cumshape(dex, rta): e = np.log(edges(dex) * rta); l = np.log(RG); return np.clip((l[None] - e[:-1, None]) / np.diff(e)[:, None], 0, 1)   # (bins, radii) enclosed fraction of each step
def blocks(v): return [np.arange(60) // 15 == b for b in range(4)]
BIN = IX // 15; INN = [np.isin(IX, KD["INNER"][b]) for b in range(4)]
class Foot:
    """model on 60 points = m0 + B th; th = (7 mass nodes x radius bins) in units of M_b"""
    def __init__(s, q, dK=None, dR=None):
        s.q = q; s.qu = float(Z["QU"][q]); s.rta = Z["rta"][q]; na = len(LGA); R = np.zeros((na, 60, len(RG))); ia = lambda v: int(np.argmin(abs(LGA - round(float(v), 4))))
        for k, lg in enumerate(Z["lgl"]): R[ia(lg)] += np.concatenate([w * Z["L15"] for w in Z["WL"][k]])
        for k, lg in enumerate(Z["lgn"]): R[ia(lg)] += Z["NBA"][q, k].reshape(60, -1)
        for b in range(4): R[ia(Z["HM"][b]), 15 * b:15 * b + 15] += Z["HOST"][b]
        s.R = R; s.m0 = Z["PTA"][q].reshape(60) + sum(R[a] @ np.diff(law(MB[a], RG, s.qu), prepend=0.0) for a in range(na)); H = hats(LGA); s.B = {}
        for dex in NB: G = np.array([R[a] @ np.diff(cumshape(dex, s.rta[a]), prepend=0.0, axis=1).T * MB[a] for a in range(na)]); s.B[dex] = np.einsum("ag,aij->igj", H, G).reshape(60, -1)
        s.data(KD["dK"] if dK is None else dK, KD["dR"] if dR is None else dR)
    def data(s, dK, dR):
        s.dK, s.dR = dK, dR; ii = np.ix_(IX, IX); s.PK = np.linalg.inv(KD["CK"][ii]); s.PR = np.linalg.inv(KD["CR"][ii]) * h48; s.PI = np.zeros((4, 48, 48))
        for b in range(4): r = np.where(INN[b])[0]; s.PI[b][np.ix_(r, r)] = np.linalg.inv(KD["CR"][np.ix_(IX[r], IX[r])])
    def levels(s, m): u = m[IX]; return np.array([(u @ P @ s.dR[IX]) / (u @ P @ u) for P in s.PI])
    def excess(s, m):
        r = s.dK[IX] - m[IX]; L = s.levels(m); t = s.dR[IX] - L[BIN] * m[IX]; return float(r @ s.PK @ r) - LK, float(t @ s.PR @ t) - LR, L
class Joint:
    def __init__(s, F, dex, share=X):
        s.F, s.dex, s.U = F, dex, share; s.nb = NB[dex]; s.n = 7 * s.nb; s.B = F.B[dex][IX]; s.m = F.m0[IX]; s.dk = F.dK[IX]; s.dr = F.dR[IX]; s.PI = F.PI
    def least(s, c):                                                           # least value of c.th over the class, and where; exact
        c = c.reshape(7, s.nb); j = c.argmin(1); v = np.minimum(c[np.arange(7), j], 0); t = np.zeros((7, s.nb)); t[np.arange(7), j] = np.where(v < 0, s.U, 0); return s.U * v.sum(), t.ravel()
    def lsq(s, R, y):                                                          # min |R th - y|^2 over the class: capped sums through slacks held by a heavy row, then made exact
        k = 100 * max(1.0, np.abs(R).max() * s.U); N = s.n + 7; M = np.zeros((len(y) + 7 + s.n, N)); M[:len(y), :s.n] = R * s.U
        for g in range(7): M[len(y) + g, g * s.nb:(g + 1) * s.nb] = k; M[len(y) + g, s.n + g] = k
        for e in (1e-5, 1e-3, 1e-2):                                           # small ridge against cycling; any point is a valid tangent point, so floors stay true
            M[len(y) + 7 + np.arange(s.n), np.arange(s.n)] = e * np.abs(R).max() * s.U
            try: t = nnls(M, np.r_[y, k * np.ones(7), np.zeros(s.n)], maxiter=30 * N)[0][:s.n].reshape(7, s.nb); break
            except RuntimeError: t = np.zeros((7, s.nb))
        return (t / np.maximum(t.sum(1, keepdims=True), 1.0) * s.U).ravel()
    def lag(s, tau, mu):                                                       # tau e1 + (1 - tau) e2 + sum mu_b (level condition of bin b) as a quadratic in m (KRR) and u = L m (RAW11)
        H = (1 - tau) * s.F.PR + sum(a * P for a, P in zip(mu, s.PI)); g = (1 - tau) * s.F.PR @ s.dr + 0.5 * sum(a * P @ s.dr for a, P in zip(mu, s.PI)); return H, g, tau * (s.dk @ s.F.PK @ s.dk - LK) + (1 - tau) * (s.dr @ s.F.PR @ s.dr - LR)
    def box(s, lo, hi, tau, mu, corners=True):
        """floor of the Lagrangian over the class x the box of levels: tangent plane at the solution for the box's centre"""
        H, g, c0 = s.lag(tau, mu); L = 0.5 * (lo + hi); l = L[BIN]; PK = tau * s.F.PK
        try: C = np.linalg.cholesky(H).T
        except np.linalg.LinAlgError: return -np.inf, None, None
        CK = np.linalg.cholesky(PK + 1e-14 * np.trace(s.F.PK) * np.eye(48)).T; R = np.vstack([CK @ s.B, C @ (l[:, None] * s.B)]); y = np.r_[CK @ (s.dk - s.m), np.linalg.solve(C.T, g) - C @ (l * s.m)]; th = s.lsq(R, y)
        m = s.m + s.B @ th; u = l * m; a = 2 * PK @ (m - s.dk); b = 2 * (H @ u - g); q = m @ PK @ m - 2 * m @ PK @ s.dk + u @ H @ u - 2 * u @ g + c0; k = q - a @ m - b @ u  # value + gradient: q(m', u') >= k + a.m' + b.u'
        fl = np.inf
        for co in itertools.product((0, 1), repeat=4) if corners else [None]: L2 = L if co is None else np.where(co, hi, lo); w = a + b * L2[BIN]; fl = min(fl, k + w @ s.m + s.least(w @ s.B)[0])
        return fl, th, None
    def range(s):
        """certified box holding the levels of every member of the class"""
        lo, hi = np.zeros(4), np.zeros(4)
        for b in range(4):
            P = s.PI[b]; p = P @ s.dr; pm = p @ s.m + s.least(p @ s.B)[0]; pM = p @ s.m - s.least(-p @ s.B)[0]; C = np.linalg.cholesky(P + 1e-13 * np.trace(P) * np.eye(48)).T; th = s.lsq(C @ s.B, -C @ s.m); m = s.m + s.B @ th; a = 2 * P @ m
            n2 = -m @ P @ m + a @ s.m + s.least(a @ s.B)[0]; N = math.sqrt(s.m @ P @ s.m) + s.U * sum(max(math.sqrt(max(v @ P @ v, 0)) for v in s.B[:, g * s.nb:(g + 1) * s.nb].T) for g in range(7))
            hi[b] = min(math.sqrt(s.dr @ p / n2), max(pM, 0) / n2); lo[b] = pm / (N * N if pm > 0 else n2)
        return lo, hi
    def tune(s, L, tau, mu, it=60):
        """raise the Lagrangian floor near levels L: coordinate search on tau and the four multipliers (any values give a true floor)"""
        lo = hi = L; v = s.box(lo, hi, tau, mu, False)[0]; st = np.r_[0.15, np.full(4, 0.05)]
        for _ in range(it):
            up = False
            for i in range(5):
                for sg in (1, -1):
                    t2, m2 = (float(np.clip(tau + sg * st[0], 1e-3, 1 - 1e-3)), mu) if i == 0 else (tau, mu + sg * st[i] * np.eye(4)[i - 1]); w = s.box(lo, hi, t2, m2, False)[0]
                    if w > v + 1e-7: v, tau, mu, up = w, t2, m2, True; break
            if not up: st = st / 2
            if st.max() < 1e-4: break
        return v, tau, mu
    def floor(s, tau, mu, target=np.inf, gap=0.02, nmax=6000, upper=np.inf):
        """best-first branch and bound; stops when the least floor beats target or comes within gap of upper. Returns floor, boxes, list of (lo, hi, tau, mu, th = tangent point; its levels are the box centre)"""
        lo, hi = s.range(); taus = sorted({tau, min(0.999, tau + 0.5 * (1 - tau)), max(1e-3, 0.5 * tau), 0.999, 1e-3})
        def bound(lo, hi):
            best = (-np.inf,)
            for i, (t, mm) in enumerate([(tau, mu), (tau, 0 * mu)] + [(t, 0 * mu) for t in taus if t != tau]):
                f, th, c = s.box(lo, hi, t, mm)
                if f > best[0]: best = (f, t, mm, th)
                if best[0] > min(target, upper): break
            return best
        f = bound(lo, hi); Q = [(f[0], 0, lo, hi, f)]; c = 1
        while c < nmax and Q[0][0] <= min(target, upper - gap):
            f0, _, lo, hi, fb = heapq.heappop(Q); k = int(np.argmax((hi - lo) / (np.abs(hi + lo) + 0.05))); md = 0.5 * (lo[k] + hi[k])
            for side in (0, 1):
                l2, h2 = lo.copy(), hi.copy(); (h2 if side == 0 else l2)[k] = md; f = bound(l2, h2)
                if f[0] < fb[0]: f = fb                                          # a parent's floor stays true for its part
                heapq.heappush(Q, (f[0], c, l2, h2, f)); c += 1
        return Q[0][0], c, [(l, h, f[1], f[2], f[3]) for _, _, l, h, f in Q]
    def descend(s, th0, only=None):
        """local descent on the true max(e1, e2) (or one of them), levels fitted as the grader does"""
        def val(th):
            m = s.m + s.B @ th; r = m - s.dk; e1 = r @ s.F.PK @ r - LK; g1 = 2 * (s.F.PK @ r) @ s.B; L = np.zeros(4); dL = np.zeros((4, 48))
            for b, P in enumerate(s.PI): Pm = P @ m; Pd = P @ s.dr; w = m @ Pm; L[b] = m @ Pd / w; dL[b] = (Pd - 2 * L[b] * Pm) / w
            t = L[BIN] * m - s.dr; y = 2 * s.F.PR @ t; e2 = 0.5 * t @ y - LR; gm = y * L[BIN] + sum((y * m)[BIN == b].sum() * dL[b] for b in range(4)); return e1, g1, e2, gm @ s.B
        x0 = np.r_[th0 / s.U, 0.0]; v = val(th0); x0[-1] = max(v[0], v[2]) / 10; cap = np.zeros((7, s.n + 1))
        for g in range(7): cap[g, g * s.nb:(g + 1) * s.nb] = -1
        cons = [dict(type="ineq", fun=lambda x: 1 + cap @ x, jac=lambda x: cap)]
        if only != 2: cons.append(dict(type="ineq", fun=lambda x: x[-1] - val(x[:-1] * s.U)[0] / 10, jac=lambda x: np.r_[-val(x[:-1] * s.U)[1] * s.U / 10, 1.0]))
        if only != 1: cons.append(dict(type="ineq", fun=lambda x: x[-1] - val(x[:-1] * s.U)[2] / 10, jac=lambda x: np.r_[-val(x[:-1] * s.U)[3] * s.U / 10, 1.0]))
        o = minimize(lambda x: x[-1], x0, jac=lambda x: np.eye(s.n + 1)[-1], bounds=[(0, 1)] * s.n + [(None, None)], constraints=cons, method="SLSQP", options=dict(maxiter=400, ftol=1e-9))
        th = np.maximum(o.x[:-1], 0).reshape(7, s.nb); th = (th / np.maximum(th.sum(1, keepdims=True), 1.0) * s.U).ravel(); v = val(th); return (v[0] if only == 1 else v[2] if only == 2 else max(v[0], v[2])), th, (v[0], v[2])
    def best(s, starts=(), nrand=10, seed=1, only=None):
        rng = np.random.default_rng(seed); st = [np.asarray(t) for t in starts] + [np.zeros(s.n)] + [(rng.dirichlet(np.full(s.nb, 0.5), 7) * s.U * rng.uniform(0.2, 1, (7, 1))).ravel() for _ in range(nrand)]; o = [s.descend(t, only) for t in st]; i = int(np.argmin([a[0] for a in o])); return *o[i], sorted(round(a[0], 3) for a in o)
class Li:
    def __init__(s, q):
        L = np.load(os.path.join(HERE, "cache", "li.npz")); s.L = L; s.q = q; qu = float(Z["QU"][q]); ii = L["ALL"]; s.ii = ii; s.G = L["G1M"]; s.d = L["D1"]; s.C = L["C1"]; m1, m2 = 10 ** L["u1"], 3 * 10 ** L["u2"]
        s.b1 = np.array([L["TL"] @ np.diff(law(m, RG, qu), prepend=0.0) for m in m1]); s.b2 = np.array([T @ np.diff(law(m, RG, qu), prepend=0.0) for T, m in zip(L["TH"], m2)]); s.c1, s.c2 = {}, {}; h1, h2 = hats(np.log10(m1)), hats(np.log10(m2))
        for dex in NB:
            s.c1[dex] = np.array([np.einsum("g,ij->igj", h, L["TL"] @ np.diff(cumshape(dex, r), prepend=0.0, axis=1).T * m).reshape(len(s.d), -1) for m, r, h in zip(m1, L["rta1"][q], h1)]); s.c2[dex] = np.array([np.einsum("g,ij->igj", h, T @ np.diff(cumshape(dex, r), prepend=0.0, axis=1).T * m).reshape(len(s.d), -1) for T, m, r, h in zip(L["TH"], m2, L["rta2"][q], h2)])
        s.PL = np.linalg.inv(s.C[np.ix_(ii, ii)]) * (64 - len(ii) - 2) / 63
    def lin(s, dex, case="A"): w1, w2 = s.L["W1_" + case], s.L["W2_" + case]; return w1 @ s.b1 + 0.013 * w2 @ s.b2, np.einsum("a,aij->ij", w1, s.c1[dex]) + 0.013 * np.einsum("a,aij->ij", w2, s.c2[dex])
    def grade(s, dex, th, case="A"):
        from scipy.stats import chi2 as CH
        a, B = s.lin(dex, case); m = a + B @ th; g = s.G; Ci = np.linalg.inv(s.C[np.ix_(g, g)]); w = m[g] @ Ci @ m[g]; A = float(m[g] @ Ci @ s.d[g] / w); sg = float(w ** -0.5); r = (s.d - m)[s.ii]; c = float(r @ s.PL @ r); p = float(CH.sf(c, len(s.ii))); return dict(ratio=A, sigma=sg, chi2=c, p=p, ok=bool(p >= 0.01 and abs(A - 1) <= 2 * sg))
