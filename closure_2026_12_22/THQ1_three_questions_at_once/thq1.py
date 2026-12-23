#!/usr/bin/env python3
"""THQ1: level, spread and gas share asked of the same discs at once, one set of unknowns. Rules: FROZEN_CRITERIA.md; open choices: DEPARTURES.md
  python3 -B thq1.py check            controls 1 and 2 of section 9, made-up speeds only
  python3 -B thq1.py mutate fake|real control 4; exits 1
  python3 -B thq1.py known            control 3: GSH1's slope and DSC2 A2's misfits again
  python3 -B thq1.py run              the real count (refuses unless rules and controls are committed)
  python3 -B thq1.py row t1 t3 ...    rows
  python3 -B thq1.py info             the law with a0 free; halo recipes (no word)
Information only. Adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED; not theory closed. Footings never pooled."""
import sys, os, json, math, subprocess, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "GSH1_gas_share_of_equal_discs"))
import gsh1 as A, numpy as np
from scipy.ndimage import gaussian_filter
from scipy.interpolate import RegularGridInterpolator as RG, CubicSpline
from scipy.stats import chi2

K, Z, X, D, P, B2, J, L10 = A.K, A.K.Z, A.X, A.D, A.P, A.B2, A.J, np.log10
LN = P.LN
CACHE = os.path.join(HERE, "cache")
os.makedirs(CACHE, exist_ok=True)
# section 6: middle and error of every unknown
UN = dict(s=(0, .10), sm=(0, .03), k=(.2, .2), h=(.10, .07), g=(0, .06), D=(0, .02), w0=(0, .01), w1=(0, .016),
          w2=(0, .008), ring=(0, .05), rlean=(0, .03), glean=(0, .025), slean=(0, .01))
HALO = dict(dm=(0, .10), dc=(0, .05))
EG = np.arange(0.04, 0.2001, 0.02)      # star-mass errors with draws
EF = np.arange(0.04, 0.2001, 0.005)     # and between them, by a smooth curve
ND = 48                                 # draws a point
NB = 400                                # redraws of the discs
FLOOR = np.array([.008, .008, .010])
OWNGAS = 0.05
Q3 = ("level", "spread", "gas share")
STD = dict(tilt=3.0, fix={}, floor=1.0, elean=.008)
FT = dict(np.load(A.B.OUT))


# ---------------------------------------------------------------- discs
def density(t, wide):
    """slopes of the log density of the listed masses in both masses, and the slopes of these, from the wider sample (no edge at the ends of the mass range)"""
    h = .05
    ex, ey = np.arange(5.5, 13, h), np.arange(6.5, 12.5, h)
    H = gaussian_filter(np.histogram2d(wide["ms"], wide["mg"], (ex, ey))[0], 3)
    G = np.log(H + 1e-3)
    a, b = np.gradient(G, h)
    aa, bb = np.gradient(a, h)[0], np.gradient(b, h)[1]
    c = (ex[1:] - h / 2, ey[1:] - h / 2)
    q = np.stack([t["ms"], t["mg"]], 1)
    for n, z, m in (("a", a, 10), ("b", b, 10), ("aa", aa, 40), ("bb", bb, 40)):
        t[n] = np.clip(RG(c, z, bounds_error=False, fill_value=0)(q), -m, m)


def discs(src="fashi", mmin=9.5, mmax=11.5, lo=45, snr=15, zlight=False, blue=False, lean=J["lean"], ring=1.0, wide=True):
    """the frozen discs of GSH1 or DSC2 with what the draws need on top: errors of width and distance, tilt, colour"""
    def one(mn, mx):
        if src == "fashi":
            T = FT
            i = B2.tilt(T["sba"])
            ms = np.load(A.ZC) + 2 * L10(T["D"]) if zlight else T["msS"]
            k = (~T["seen"] & np.isfinite(ms) & ~np.isin(T["n"], J["used"]) & (T["D"] > 15) & (T["mhi"] > 7) & (T["snr"] >= snr)
                 & (T["eW"] < .1 * T["W"]) & (i >= lo) & (i <= 80) & (T["ebv"] < .15) & (T["comp"] == 0) & np.isfinite(T["mhi"]))
            if blue:
                k &= T["gr"] < .65
            mb = L10(10 ** ms + 10 ** (T["mhi"] + A.HE))
            k &= (mb >= mn) & (mb < mx)
            t = A.sample(lo=lo, snr=snr, zlight=zlight, blue=blue, mmin=mn, mmax=mx, lean=False)
            assert len(t["ms"]) == k.sum() and np.allclose(t["ms"], ms[k])
            p1 = np.full(k.sum(), t.pop("p1"))
            t.pop("D")
            t.update(p1=p1, inc=i[k], gr=T["gr"][k], sw=np.clip(T["eW"][k] / T["W"][k], 0, .2) / LN,
                     sd=np.clip(T["eD"][k] / T["D"][k], 0, .3) / LN)
        else:
            z = Z.ready(mmin=9.0, mmax=11.5)
            t = A.sample(alfalfa=True, mmin=9.0, mmax=11.5, lean=False)
            assert np.allclose(z["ms"], t["ms"])
            T = X.T0
            at = {(round(float(a), 5), round(float(b), 5)): j
                  for j, (a, b) in enumerate(zip(T["mhi"] + math.log10(1.33), L10(np.maximum(T["W"], 1))))}
            j = np.array([at[(round(float(a), 5), round(float(b), 5))] for a, b in zip(z["mg"], z["w"])])
            t = {a: t[a] for a in ("ms", "mg", "xw", "r", "mb", "x", "v")}
            t.update(p1=np.full(len(j), X.W0["p1"]), inc=z["inc"], gr=T["gi"][j] / 1.35, sw=z["sw"], sd=z["sd"])
            q = (t["mb"] >= mn) & (t["mb"] < mx)
            t = {a: b[q] for a, b in t.items()}
        t.pop("eg", None)
        t["gr"] = np.where(np.isfinite(t["gr"]), t["gr"], np.nanmedian(t["gr"]))
        return t
    t = one(mmin, mmax)
    far = (8.5, 12.5) if src == "fashi" else (9.0, 11.5)
    density(t, one(*far) if wide else t)
    t["v"] = t["v"] + lean * t["x"]
    t["r"] = t["r"] * ring
    return t


def join(a, b):
    return {k: np.concatenate([a[k], b[k]]) for k in a}


# ---------------------------------------------------------------- three numbers a step
class Steps:
    def __init__(s, t, need=60, seed=11):
        j = np.floor((t["mb"] - 9.0 + 1e-9) / .25).astype(int)
        s.idx = [np.flatnonzero(j == i) for i in range(j.max() + 1) if (j == i).sum() >= need]
        s.mb = np.array([np.median(t["mb"][i]) for i in s.idx])
        s.n = np.array([len(i) for i in s.idx])
        rng = np.random.default_rng(seed)
        s.X, s.XX, s.C, s.cum, s.mr = [], [], [], [], []
        for i in s.idx:
            n = len(i)
            x, m = t["x"][i], t["mb"][i]
            M = np.stack([np.ones(n), x - x.mean(), (m - m.mean()) * 5], 1)
            s.X.append(M)
            s.XX.append(np.stack([M[:, a] * M[:, b] for a in range(3) for b in range(3)], 1))
            # redraws are kept as counts of the ranks of the sorted discs, so that they serve every sample
            r = np.sort(rng.integers(0, n, (NB, n)), 1)
            c = np.zeros((NB, n), np.float32)
            np.add.at(c, (np.repeat(np.arange(NB), n), r.ravel()), 1)
            s.C.append(c)
            s.cum.append(np.concatenate([np.zeros((NB, 1)), np.cumsum(c, 1)], 1))
            s.mr.append((r[:, (n - 1) // 2], r[:, n // 2]))

    def slope(s, y, q, full=False):
        """robust slope with x inside one step, with a slope in mass beside it (GSH1's weights); y: draws by discs"""
        M, XX = s.X[q], s.XX[q]
        w = np.ones_like(y)
        p = np.zeros((len(y), 3))
        for _ in range(14):
            N = (w @ XX).reshape(-1, 3, 3)
            new = np.linalg.solve(N, ((w * y) @ M)[..., None])[..., 0]
            r = y - new @ M.T
            sc = 1.4826 * np.median(abs(r), 1)[:, None]
            w = np.minimum(1, 1.5 * sc / np.maximum(abs(r), 1e-9))
            done = np.max(abs(new - p)[:, 1]) < 1e-6
            p = new
            if done:
                break
        if not full:
            return p[:, 1]
        inn = (abs(r[0]) < 1.5 * sc[0]).astype(float)
        H = (inn @ XX).reshape(3, 3)
        return p[0, 1], (np.clip(r[0], -1.5 * sc[0], 1.5 * sc[0])[:, None] * M) @ np.linalg.inv(H)[:, 1]

    def three(s, y):
        """median, robust spread, slope: draws by steps by 3"""
        y = np.atleast_2d(y)
        o = np.empty((len(y), len(s.idx), 3))
        for q, i in enumerate(s.idx):
            u = y[:, i]
            m = np.median(u, 1)
            o[:, q, 0] = m
            o[:, q, 1] = 1.4826 * np.median(abs(u - m[:, None]), 1)
            o[:, q, 2] = s.slope(u, q)
        return o

    def data(s, y):
        """the same three and their joint errors from 400 redraws of the discs"""
        T = s.three(y)[0]
        V = np.empty((len(s.idx), 3, 3))
        R = np.arange(NB)
        for q, i in enumerate(s.idx):
            u = y[i]
            o = np.argsort(u)
            us = u[o]
            f = s.slope(u[None], q, True)[1]
            b = np.empty((NB, 3))
            b[:, 2] = s.C[q] @ f[o]
            a, c = s.mr[q]
            m = .5 * (us[a] + us[c])
            b[:, 0] = m
            lo, hi = np.zeros(NB), np.full(NB, us[-1] - us[0])
            for _ in range(22):
                h = .5 * (lo + hi)
                k = s.cum[q][R, np.searchsorted(us, m + h, "right")] - s.cum[q][R, np.searchsorted(us, m - h, "left")] >= len(i) / 2
                hi = np.where(k, h, hi)
                lo = np.where(k, lo, h)
            b[:, 1] = 1.4826 * hi
            V[q] = np.cov(b.T)
        return T, V


# ---------------------------------------------------------------- one model
def recipe_res(name, ms, rng):
    x, q = Z.WD["behroozi" if name == "behroozi" else "moster", False]
    i = np.clip(np.rint((ms - x[0]) / (x[1] - x[0])).astype(int), 0, len(x) - 1)
    return np.stack([q[i, rng.integers(0, 200, ms.shape)], .11 * rng.normal(size=ms.shape)], -1)


class Model:
    def __init__(s, t, st, name, a0, o, key=None, nd=ND, es=EG, build=True):
        s.t, s.st, s.name, s.a0, s.o = t, st, name, a0, o
        s.un = dict(UN, **({} if name == "law" else HALO))
        s.un["w2"] = (0, o["elean"])
        s.un.update({k: v for k, v in o.get("un", {}).items() if k in s.un})
        s.un.update({k: (v, 0) for k, v in o["fix"].items() if k in s.un})
        s.c = {k: v[0] for k, v in s.un.items()}
        s.keys = [k for k, v in s.un.items() if v[1] > 0]
        s.sg = np.array([s.un[k][1] for k in s.keys])
        s.f0 = s.speed(t["ms"], t["mg"], s.c, 0.0, None)      # the forecast that is taken off, for measured and for made-up speeds alike
        if not build:
            return
        f = os.path.join(CACHE, key + "_" + name + ".npz") if key else None
        if f and os.path.exists(f):
            q = np.load(f)
            s.S0, s.J, s.Q = q["S0"], q["J"], q["Q"]
        else:
            n = len(t["ms"])
            S0, JJ, QQ = [], [], []
            for e in es:
                N = np.random.default_rng(77).normal(size=(5, nd, n))
                base, res = s.draw(s.c, e, N, np.random.default_rng(78))
                go = lambda c: st.three(s.draw(c, e, N, None, res)[0] - s.f0).mean(0)
                b = st.three(base - s.f0).mean(0)
                S0.append(b)
                jj, qq = [], []
                for k, sg in zip(s.keys, s.sg):
                    ld = min(sg, s.c["h"]) if k == "h" else sg
                    up, dn = go(dict(s.c, **{k: s.c[k] + ld})), go(dict(s.c, **{k: s.c[k] - ld}))
                    u = ld / sg
                    jj.append((up - dn) / 2 / u)
                    qq.append((up + dn - 2 * b) / 2 / u ** 2)
                JJ.append(np.array(jj).reshape(len(s.keys), len(st.idx), 3))
                QQ.append(np.array(qq).reshape(len(s.keys), len(st.idx), 3))
            s.S0, s.J, s.Q = np.array(S0), np.array(JJ), np.array(QQ)
            if f:
                np.savez(f + ".part.npz", S0=s.S0, J=s.J, Q=s.Q)
                os.replace(f + ".part.npz", f)
        if len(es) > 1:
            s.eg = EF
            s.S0f, s.Jf, s.Qf = (CubicSpline(es, y, axis=0)(EF) for y in (s.S0, s.J, s.Q))
        else:
            s.eg = es
            s.S0f, s.Jf, s.Qf = s.S0, s.J, s.Q

    def stars(s, ms, c):
        t = s.t
        return ms + c["s"] + c["sm"] * (t["ms"] - 10.5) + c["k"] * (t["gr"] - .5) + 2 * c["D"]

    def speed(s, ms, mg, c, d, res):
        """log speed of the model for true star and gas masses; molecular gas pulls with the stars but does not choose the halo"""
        t = s.t
        r = t["r"] * 10 ** (c["D"] + c["ring"] + c["rlean"] * t["x"] - d)
        Ms = 10 ** s.stars(ms, c)
        Mg = 10 ** (mg + c["g"] + 2 * c["D"])
        s1 = 1.12 * 10 ** (c["slean"] * t["x"]) * P.G * Ms * (1 + max(c["h"], 0)) / r
        g1 = 1.28 * 10 ** (c["glean"] * t["x"]) * P.G * Mg / r
        if s.name == "law":
            return L10(P.law(s1 + g1, r, s.a0))
        T = dict(r=np.broadcast_to(r, Ms.shape), Ms=Ms, Mg=Mg, st=s1, gs=g1)
        if s.name in K.SKY:
            T = {a: np.ravel(b) for a, b in T.items()}
            return K.SKY[s.name].logv(T, c["dm"], c["dc"], 0.0 if res is None else res.reshape(-1, 2)).reshape(Ms.shape)
        return D.fore(T, s.name, s.a0, dm=c["dm"] + (0 if res is None else res[..., 0]), dc=c["dc"] + (0 if res is None else res[..., 1]))

    def draw(s, c, e, N, rng, res=None):
        """made-up measured log speeds: true masses and distance behind the listed ones, a halo like those of like galaxies, errors of width and tilt, shared errors of the width rule"""
        t = s.t
        d = -2 * t["sd"] ** 2 * (t["a"] + t["b"]) + t["sd"] * N[0]
        ms = t["ms"] + e * e * t["a"] + e * np.sqrt(np.clip(1 + e * e * t["aa"], .2, 1.5)) * N[1] - 2 * d
        mg = t["mg"] + OWNGAS ** 2 * t["b"] + OWNGAS * np.sqrt(np.clip(1 + OWNGAS ** 2 * t["bb"], .2, 1.5)) * N[2] - 2 * d
        if s.name != "law" and res is None:
            a, b = s.stars(ms, c), mg + c["g"] + 2 * c["D"] - A.HE
            res = K.SKY[s.name].some(a.ravel(), b.ravel(), rng).reshape(a.shape + (2,)) if s.name in K.SKY else recipe_res(s.name, a, rng)
        v = s.speed(ms, mg, c, d, res)
        v = v + t["p1"] * (t["sw"] * N[3] + np.radians(s.o["tilt"]) / np.tan(np.radians(t["inc"])) / LN * N[4])
        return v - (c["w0"] + c["w1"] * t["xw"] + c["w2"] * t["x"]), res

    def fake(s, rng, c=None, e=None):
        """one made-up sample with this model true, unknowns drawn from section 6, and the errors for what is not modelled"""
        if c is None:
            c = {k: v[0] + v[1] * rng.normal() for k, v in s.un.items()}
            while c["h"] < 0:
                c["h"] = s.un["h"][0] + s.un["h"][1] * rng.normal()
        e = rng.uniform(.04, .20) if e is None else e
        v = s.draw(c, e, rng.normal(size=(5, 1, len(s.t["ms"]))), rng)[0][0]
        return v, rng.normal(size=(len(s.st.idx), 3)) * FLOOR * s.o["floor"]

    def white(s, V, use):
        u = list(use)
        return np.array([np.linalg.inv(np.linalg.cholesky(v[np.ix_(u, u)] * (1 + 1 / ND) + np.diag((FLOOR[u] * s.o["floor"]) ** 2))) for v in V])

    def fit(s, T, V, use=(0, 1, 2)):
        """least chi-square over the unknowns and the star-mass error, penalties included once"""
        u = list(use)
        W = s.white(V, use)
        w = lambda a: np.einsum("qij,...qj->...qi", W, a[..., u]).reshape(a.shape[:-2] + (-1,))
        lo = np.array([-s.c[k] / g if k == "h" else -9e9 for k, g in zip(s.keys, s.sg)])
        S0, JJ, QQ, y = w(s.S0f), w(s.Jf), w(s.Qf), w(T)
        n = len(s.keys)
        z = np.zeros((len(S0), n))
        left = lambda z: y - S0 - np.einsum("ek,ekj->ej", z, JJ) - np.einsum("ek,ekj->ej", z * z, QQ)
        for it in range(14):
            G = JJ + 2 * z[..., None] * QQ
            rr = left(z) + np.einsum("ek,ekj->ej", z, G)
            H = np.einsum("eaj,ebj->eab", G, G) + np.eye(n)
            g = np.einsum("eaj,ej->ea", G, rr)
            new = np.linalg.solve(H, g[..., None])[..., 0]
            for i in np.flatnonzero((new < lo).any(1)):
                f = ~(new[i] < lo)
                zf = np.where(f, 0, lo)
                zf[f] = np.linalg.solve(H[i][np.ix_(f, f)], g[i][f] - H[i][np.ix_(f, ~f)] @ zf[~f])
                new[i] = zf
            step = abs(new - z).max()
            z = new if it < 3 else .5 * (new + z)
            if step < 1e-3:
                break
        C = (left(z) ** 2).sum(1) + (z * z).sum(1)
        i = int(np.argmin(C))
        r = T - s.S0f[i] - np.einsum("k,kqj->qj", z[i], s.Jf[i]) - np.einsum("k,kqj->qj", z[i] ** 2, s.Qf[i])
        return dict(C=float(C[i]), e=float(s.eg[i]), z=z[i], pen=float((z[i] ** 2).sum()), r=r, byE=C)

    def values(s, z):
        return {k: s.c[k] + g * a for k, g, a in zip(s.keys, s.sg, z)}

    def exact(s, T, V, q):
        """the answer checked: 96 new draws at the best place, nothing expanded"""
        c = dict(s.c, **s.values(q["z"]))
        y = []
        for i in range(3):
            N = np.random.default_rng(991 + i).normal(size=(5, 32, len(s.t["ms"])))
            y.append(s.st.three(s.draw(c, q["e"], N, np.random.default_rng(995 + i))[0] - s.f0))
        r = np.einsum("qij,qj->qi", s.white(V, (0, 1, 2)), T - np.concatenate(y).mean(0))
        return float((r * r).sum() + q["pen"])


# ---------------------------------------------------------------- count
FTS = ("canonical", "alt")
MS = ("law|canonical", "law|alt", "simba", "um")


def skies():
    K.FREE[0] = 1.0
    K.SKY.update(simba=K.Sky("simba"), um=K.Sky("um"))


def models(t, o, key, names=MS):
    st = Steps(t)
    B = {}
    for m in names:
        p = m.split("|")
        B[m] = Model(t, st, p[0], P.A0[p[1]] if len(p) > 1 else None, o, key and key + "_" + p[-1])
    return st, B


def seen(M, v, eps=0.0):
    T, V = M.st.data(v - M.f0)
    return T + eps, V


def fakes(B, n, seed, tick=None):
    """C of every model that is asked, for made-up samples of every truth"""
    R = {}
    for a, tr in enumerate(B):
        rows = []
        for i in range(n):
            v, eps = B[tr].fake(np.random.default_rng([seed, a, i]))
            rows.append({m: B[m].fit(*seen(B[m], v, eps))["C"] for m in B if not (tr[:3] == "law" and m[:3] == "law" and m != tr)})
        R[tr] = rows
        if tick:
            tick(f"    {tr}: {n} made-up samples, own C mean {np.mean([r[tr] for r in rows]):.1f}, spread {np.std([r[tr] for r in rows]):.1f}")
    return R


def limits(F):
    o = {}
    for m in F:
        c = [r[m] for r in F[m]]
        k = float(np.mean(c))
        o[m] = dict(dof=k, var_ratio=float(np.var(c, ddof=1) / 2 / k), p99=float(chi2.ppf(.99, k)), p999=float(chi2.ppf(.999, k)), largest=max(c))
    return o


def words(C, F, Lm, ft):
    l = "law|" + ft
    o = {}
    for m in ("simba", "um"):
        G = C[m] - C[l]
        a, b = [r[m] - r[l] for r in F[l]], [r[m] - r[l] for r in F[m]]
        lt, sk = np.percentile(a, [2.5, 50, 97.5]).tolist(), np.percentile(b, [2.5, 50, 97.5]).tolist()
        o[m] = dict(G=G, law_true=lt, sky_true=sk, word="HALO NEARER" if G < -10 and G < lt[0] else "LAW NEARER" if G > 10 and G > sk[2] else "CANNOT TELL")
    w = [o[m]["word"] for m in ("simba", "um")]
    if w[0] == "HALO NEARER":
        k = "THE LAW BREAKS, HALOS HOLD" if C[l] > Lm[l]["p999"] and C["simba"] < Lm["simba"]["p99"] else "HALOS NEARER"
    elif w == ["LAW NEARER"] * 2 and C[l] < Lm[l]["p99"]:
        k = "THE LAW HOLDS, HALOS BREAK"
    elif all(C[m] > Lm[m]["p999"] for m in (l, "simba", "um")) and w == ["CANNOT TELL"] * 2:
        k = "NEITHER FITS"
    else:
        k = "CANNOT TELL"
    o["word"] = k
    return o


def count(B, v, F, say, deep=False):
    Lm = limits(F)
    O = dict(limits=Lm, models={})
    C = {}
    for m, b in B.items():
        T, V = seen(b, v)
        q = b.fit(T, V)
        C[m] = q["C"]
        adds = {n: q["C"] - b.fit(T, V, [j for j in range(3) if j != i])["C"] for i, n in enumerate(Q3)}
        alone = {n: b.fit(T, V, [i])["C"] for i, n in enumerate(Q3)}
        r = O["models"][m] = dict(C=q["C"], e=q["e"], pen=q["pen"], adds=adds, alone=alone, pulls=dict(zip(b.keys, q["z"].round(2).tolist())),
                                  values={k: round(float(x), 4) for k, x in b.values(q["z"]).items()}, left=q["r"].round(4).tolist(), seen=T.round(4).tolist(),
                                  err=np.sqrt(np.einsum("qii->qi", V)).round(4).tolist(), byE=dict(zip([f"{x:.3f}" for x in b.eg], q["byE"].round(1).tolist())))
        if deep:
            r["C_checked"] = b.exact(T, V, q)
        say(f"  {m:14s} C {q['C']:7.1f} (99 per cent below {Lm[m]['p99']:.1f}, 99.9 below {Lm[m]['p999']:.1f}; mean of made-up {Lm[m]['dof']:.1f}, largest {Lm[m]['largest']:.1f})"
            + (f"; without expansion {r['C_checked']:.1f}" if deep else "") + f" | star-mass error {q['e']:.3f}, penalties {q['pen']:.1f} | adds: "
            + ", ".join(f"{n} {x:.1f}" for n, x in adds.items()) + " | alone: " + ", ".join(f"{n} {x:.1f}" for n, x in alone.items()))
        if deep:
            say("      unknowns, in their errors: " + " ".join(f"{k} {x:+.1f}" for k, x in r["pulls"].items()))
            for i, n in enumerate(Q3):
                say(f"      {n:9s} seen " + " ".join(f"{x:+.3f}" for x in T[:, i]) + " | left " + " ".join(f"{x:+.3f}" for x in q["r"][:, i]))
    for ft in FTS:
        w = O[ft] = words(C, F, Lm, ft)
        for m in ("simba", "um"):
            a, b = O["models"][m]["adds"], O["models"]["law|" + ft]["adds"]
            say(f"  [{ft}] G({m}) = {w[m]['G']:+.1f} (law true {w[m]['law_true'][0]:+.0f} to {w[m]['law_true'][2]:+.0f}; this sky true {w[m]['sky_true'][0]:+.0f} to {w[m]['sky_true'][2]:+.0f}): "
                + w[m]["word"] + "; its parts " + ", ".join(f"{n} {a[n] - b[n]:+.1f}" for n in Q3))
        say(f"  [{ft}] WORD: {w['word']}   (Simba carries the halo side and was chosen as main rival after the fact, as the only sky known to tie in level and spread)")
    return O


ROWS = dict(main=("as frozen", {}, {}), t1=("lean of the width rule not applied", dict(lean=0.0), {}), t2=("lean as WALLABY gives it", dict(lean="W"), {}),
            t3=("colour slope and molecular gas left out", {}, dict(fix=dict(k=0.0, h=0.0))), t4=("both at the top of what is published", {}, dict(fix=dict(k=.4, h=.2))),
            t5=("tilt 60 to 80 deg", dict(lo=60), {}), t6=("signal to noise at least 30", dict(snr=30), {}), t7=("above 10^10", dict(mmin=10.0), {}),
            t8=("ring 0.7 times", dict(ring=.7), {}), t9=("ring 1.4 times", dict(ring=1.4), {}), t10=("star masses from z light", dict(zlight=True), {}),
            t11=("no halo freedom", {}, dict(fix=dict(dm=0.0, dc=0.0))), t12=("error for what is not modelled doubled", {}, dict(floor=2.0)),
            t13=("red ones out (g - r below 0.65)", dict(blue=True), {}), t14=("ALFALFA alone", dict(src="alfalfa"), {}), t15=("both samples", dict(src="both"), {}))


def git(where, *a):
    return subprocess.run(["git", "-C", where, *a], capture_output=True, text=True).stdout.strip()


def committed(*f, where=HERE):
    return all(git(where, "log", "-1", "--format=%h", "--", x) and not git(where, "status", "--porcelain", "--", x) for x in f)


def wallaby():
    if not committed("gsh1_lean.json", where=A.HERE):
        return None
    R = json.load(open(os.path.join(A.HERE, "gsh1_lean.json")))
    return next(v for k, v in R.items() if k.startswith("W: "))


def setup(row, names=MS):
    lab, kt, ko = ROWS[row]
    kt, o = dict(kt), dict(STD, **ko)
    if kt.get("lean") == "W":
        w = wallaby()
        kt["lean"], o["elean"] = w["lean"], w["err"]
    t = join(discs(), discs("alfalfa")) if kt.get("src") == "both" else discs(**kt)
    st, B = models(t, o, row, names)
    return lab, t, st, B


def save(R, say, name):
    json.dump(R, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=lambda v: v.tolist() if hasattr(v, "tolist") else str(v))
    open(os.path.join(HERE, name + ".out"), "w").write("\n".join(say.L) + "\nAdopts nothing. kappa = 1/2, 5.41 and L* FITTED; not theory closed.\n")


# ---------------------------------------------------------------- controls
def shuffle(t, rng):
    """star mass, gas mass, colour and ring change places among discs of like ordinary mass (0.05 dex); line width, tilt and speed stay"""
    j = np.floor(t["mb"] / .05 + 1e-9).astype(int)
    p = np.arange(len(j))
    for i in np.unique(j):
        k = np.flatnonzero(j == i)
        p[k] = rng.permutation(k)
    u = dict(t)
    u.update({a: t[a][p] for a in ("ms", "mg", "mb", "x", "r", "gr", "a", "b", "aa", "bb")})
    return u


def planted(say):
    """control 2: listed masses are taken as true, errors are added to them, and slope, level and spread are planted in the speeds"""
    R = {}
    for name in ("law", "simba"):
        t0 = discs(mmin=8.5, mmax=12.5)
        got = {}
        n = len(t0["ms"])
        for i in range(6):
            rng = np.random.default_rng([31, i])
            e = .10
            g = lambda: rng.normal(size=n)
            M0 = Model(t0, None, name, P.A0["canonical"], STD, build=False)
            res = None if name == "law" else K.SKY[name].some(M0.stars(t0["ms"], M0.c), t0["mg"] - A.HE, rng)
            v = M0.speed(t0["ms"], t0["mg"], M0.c, 0.0, res) + t0["p1"] * (t0["sw"] * g() + np.radians(3) / np.tan(np.radians(t0["inc"])) / LN * g())
            d = t0["sd"] * g()
            u = dict(t0, ms=t0["ms"] + e * g() + 2 * d, mg=t0["mg"] + OWNGAS * g() + 2 * d, r=t0["r"] * 10 ** d)
            u["mb"] = L10(10 ** u["ms"] + 10 ** u["mg"])
            u["x"] = u["mg"] - u["ms"] - A.mid(np.clip(u["mb"], 8.5, 11.5))
            k = (u["mb"] >= 9.5) & (u["mb"] < 11.5)
            w, u = u, {a: b[k] for a, b in u.items()}
            density(u, w)
            st = Steps(u)
            M = Model(u, st, name, P.A0["canonical"], dict(STD, fix={**{q: UN[q][0] for q in UN}, "dm": 0.0, "dc": 0.0}), nd=24, es=[e])
            y = v[k] - M.f0
            z = rng.normal(size=len(y))
            for lab, yy in (("nothing", y), ("slope", y - .05 * u["x"]), ("level", y + .03), ("spread", y + .05 * z)):
                T, V = st.data(yy)
                W = 1 / np.einsum("qii->qi", V)
                S = M.S0[0]
                a = (W * (T - S)).sum(0) / W.sum(0)
                q = np.sqrt(max(0, (W[:, 1] * (T[:, 1] ** 2 - S[:, 1] ** 2)).sum() / W[:, 1].sum()))
                got.setdefault(lab, []).append([a[0], a[1], a[2], q])
        m = {a: np.mean(b, 0) for a, b in got.items()}
        R[name] = {a: b.tolist() for a, b in m.items()}
        for a, b in m.items():
            say(f"  {name:6s} planted {a:8s}: level {b[0]:+.4f}, spread seen minus forecast {b[1]:+.4f} (added in squares {b[3]:.4f}), slope {b[2]:+.4f}")
        ok = R[name]["ok"] = bool(abs(m["slope"][2] + .05) < .01 and abs(m["level"][0] - .03) < .01 and abs(m["spread"][3] - .05) < .005)
        say(f"  {name}: " + ("comes back" if ok else "DOES NOT COME BACK"))
    return R


def known(say):
    """control 3"""
    t = discs(mmin=9.0, wide=False)
    st = Steps(t)
    o = dict(STD, fix={k: 0.0 for k in list(UN) + ["dm", "dc"]})
    sl = {}
    G1 = json.load(open(os.path.join(A.HERE, "gsh1.json")))
    for m, ft in (("law", "canonical"), ("law", "alt"), ("simba", "canonical"), ("um", "canonical")):
        M = Model(t, st, m, P.A0[ft], o, es=[.12])
        T, V = seen(M, t["v"])
        w = 1 / V[:, 2, 2]
        b, g = float((w * (T - M.S0[0])[:, 2]).sum() / w.sum()), G1[ft]["models"][m]["beta"]
        sl[m + "|" + ft] = [b, g]
        say(f"  GSH1's measure, {len(t['v'])} discs, {m} {ft}: slope {b:+.4f}, there {g:+.4f}: {'ok' if abs(b - g) < .01 else 'OFF'}")
    t = discs("alfalfa", lean=0.0)
    st = Steps(t)
    un = dict(g=(0, .04), w0=(0, X.W0["cov"][0][0] ** .5), w1=(0, X.W0["cov"][1][1] ** .5))
    o = dict(STD, tilt=2.0, fix={k: 0.0 for k in ("k", "h", "w2", "ring", "rlean", "glean", "slean")}, un=un)
    CC = {}
    for m, ft in (("law", "canonical"), ("law", "alt"), ("simba", None), ("um", None)):
        M = Model(t, st, m, P.A0[ft] if ft else None, o, "known_" + str(ft))
        T, V = seen(M, t["v"])
        W = 1 / np.sqrt(V[:, 0, 0] + .008 ** 2)
        er = np.hypot(1.17 * T[:, 1] / np.sqrt(st.n), .003)
        best = []
        for i, e in enumerate(M.eg):
            y, G = (T - M.S0f[i])[:, 0] * W, M.Jf[i][:, :, 0] * W
            z = np.linalg.solve(G @ G.T + np.eye(len(G)), G @ y)
            r = y - z @ G
            best.append((float((r * r).sum() + z @ z + (np.maximum(0, (M.S0f[i][:, 1] - T[:, 1]) / er) ** 2).sum()), float(e)))
        CC[m + "|" + str(ft)] = min(best)
    g = json.load(open(os.path.join(X.HERE, "dsc2_skies.json")))
    for ft in FTS:
        for m in ("simba", "um"):
            G = CC[m + "|None"][0] - CC["law|" + ft][0]
            say(f"  DSC2 A2's measure, {len(t['ms'])} discs, [{ft}] law ahead of {m}: {G:+.1f}, there {g[ft][m]['G']:+.1f}: {'ok' if abs(G - g[ft][m]['G']) < 4 else 'OFF'}"
                f" (misfits {CC['law|' + ft][0]:.1f} and {CC[m + '|None'][0]:.1f}; there {g[ft]['law']['C']:.1f} and {g[ft][m]['C']:.1f})")
    return dict(slope=sl, misfit=CC)


if __name__ == "__main__":
    say, c, R, T0 = P.Out(), sys.argv[1], {}, time.time()
    skies()
    tick = lambda s: print(s, f"[{time.time() - T0:.0f} s]", flush=True)
    if c == "check":
        say("THQ1 controls on made-up speeds; no measured speed is used")
        lab, t, st, B = setup("main")
        t.pop("v")
        tick("models ready")
        say(f"  {len(t['ms'])} discs; steps at log ordinary mass " + " ".join(f"{a:.2f}" for a in st.mb) + "; discs " + " ".join(map(str, st.n)))
        F, F2 = fakes(B, 40, 501, tick), fakes(B, 40, 502, tick)
        L = R["limits"] = limits(F)
        for m in B:
            n = R["inside|" + m] = sum(r[m] < L[m]["p99"] for r in F2[m])
            say(f"  control 1, {m:14s} true: inside its own 99 per cent limit ({L[m]['p99']:.1f}; 99.9: {L[m]['p999']:.1f}; mean {L[m]['dof']:.1f}, variance over that of the chi-square {L[m]['var_ratio']:.2f}) in {n} of 40 new samples: {'ok' if n >= 38 else 'FAILS'}")
        for ft in FTS:
            for m in ("simba", "um"):
                a, b = ([r[m] - r["law|" + ft] for r in F[x] + F2[x]] for x in ("law|" + ft, m))
                say(f"  [{ft}] G({m}): law true {np.percentile(a, 2.5):+.0f} to {np.percentile(a, 97.5):+.0f}, middle {np.median(a):+.0f}; {m} true {np.percentile(b, 2.5):+.0f} to {np.percentile(b, 97.5):+.0f}, middle {np.median(b):+.0f}")
        v, eps = B["simba"].fake(np.random.default_rng(9))
        for m in ("law|canonical", "simba"):
            T, V = seen(B[m], v, eps)
            q = B[m].fit(T, V)
            say(f"  the expansion checked on one made-up sample, {m}: C {q['C']:.1f}, by new draws at that place {B[m].exact(T, V, q):.1f}")
        say("  control 2")
        R["planted"] = planted(say)
        R["fakes"] = F
        save(R, say, "thq1_check")
    elif c == "mutate":
        real = sys.argv[2] == "real"
        if real and not committed("FROZEN_CRITERIA.md", "thq1_main.json"):
            print("the real count is not committed: nothing is run")
            sys.exit(2)
        two = ("law|canonical", "simba")
        lab, t, st, B = setup("main", two)
        def part(B, v):
            d = {}
            for m, b in B.items():
                T, V = seen(b, v)
                d[m] = b.fit(T, V)["C"] - b.fit(T, V, (0, 1))["C"]
            return d["simba"] - d["law|canonical"]
        v = [t["v"]] if real else [B["simba"].fake(np.random.default_rng([61, i]), dict(B["simba"].c), .08)[0] for i in range(4)]
        u = shuffle(t, np.random.default_rng(62))
        B1 = models(u, STD, "mutate", two)[1]
        a, b = np.mean([part(B, x) for x in v]), np.mean([part(B1, x + J["lean"] * (u["x"] - t["x"])) for x in v])
        ok = bool(a < 0 and b > a / 4)
        say(f"MUTATE, {'measured speeds' if real else 'made-up speeds, Simba true'}, canonical: gas-share part of G(Simba) {a:+.1f}; with gas shares shuffled among discs of like ordinary mass {b:+.1f}: "
            + ("falls below a quarter, as it must" if ok else "DOES NOT FALL, or there was none"))
        save(dict(before=a, after=b, ok=ok), say, "thq1_mutate_" + sys.argv[2])
        sys.exit(1)
    elif c == "known":
        R = known(say)
        save(R, say, "thq1_known")
    elif c in ("run", "row"):
        if not committed("FROZEN_CRITERIA.md", "thq1_check.json", "thq1.py"):
            print("rules, program and controls are not committed: nothing is run")
            sys.exit(2)
        for r in (["main"] if c == "run" else sys.argv[2:]):
            say.L = []
            if r == "t2" and wallaby() is None:
                print("t2: GSH1's addendum A1 has no committed result: not in")
                continue
            lab, t, st, B = setup(r)
            tick("models ready")
            say(f"THQ1 {r}: {lab}; {len(t['v'])} discs; steps at " + " ".join(f"{a:.2f}" for a in st.mb) + "; discs " + " ".join(map(str, st.n)))
            f = os.path.join(CACHE, "fakes_" + r + ".json")
            if os.path.exists(f):
                F = json.load(open(f))
            else:
                F = fakes(B, 40, 700 if r == "main" else 700 + int(r[1:]), tick)
                json.dump(F, open(f, "w"))
            O = count(B, t["v"], F, say, r == "main")
            O.update(n=len(t["v"]), label=lab, fakes=F)
            save(O, say, "thq1_main" if r == "main" else "thq1_row_" + r)
    elif c == "info":
        t = discs()
        st = Steps(t)
        say("no word: the law with a0 free, and the halo recipes, on the frozen discs")
        for f in (.3, .45, .6, .8, 1.0, 1.21):
            M = Model(t, st, "law", P.A0["canonical"] * f, STD, f"a0_{f}")
            q = M.fit(*seen(M, t["v"]))
            R[f"a0 {f}"] = q["C"]
            say(f"  law with a0 = {9.36 * f:5.2f}e-11 m/s^2: C {q['C']:.1f}, star-mass error {q['e']:.3f}, penalties {q['pen']:.1f}")
        for m in ("moster", "behroozi", "lensing", "count"):
            M = Model(t, st, m, None, STD, "recipe")
            T, V = seen(M, t["v"])
            q = M.fit(T, V)
            R[m] = q["C"]
            say(f"  {m:9s} C {q['C']:.1f}, star-mass error {q['e']:.3f}, penalties {q['pen']:.1f}; adds "
                + ", ".join(f"{n} {q['C'] - M.fit(T, V, [j for j in range(3) if j != i])['C']:.1f}" for i, n in enumerate(Q3)))
        save(R, say, "thq1_info")
