"""WBM11, second program: likelihood of the angle of a motion against the error ellipse, given its length."""
import numpy as np
from base2 import *

NA = 72
TH = (np.arange(NA) + .5) * 2 * np.pi / NA
K2 = np.array([-3, -2, -1, -.5, 0, .5, 1, 1.5, 2, 2.5, 3, 4, 5, 6.5, 8.])
VG = np.concatenate([np.arange(0, 1.6, .05), np.arange(1.6, 3.6, .1)])
SG = np.array([0, .01, .02, .04, .06, .08, .1, .13, .16, .2, .25, .3, .36, .43, .5, .6, .75])
QG = np.array([.1, .25, .4, .5, .6, .7, .8, .9, 1.])


def fit_speed_law(v, deg=7, vmax=3.2):
    """p(v) ~ v exp(poly(v)), by maximum likelihood."""
    from scipy.optimize import minimize
    x = np.linspace(0, vmax, 1601)[1:]
    ch = lambda t: np.polynomial.chebyshev.chebvander(2 * t / vmax - 1, deg)[:, 1:]
    B, m = ch(x), ch(v).mean(0)

    def f(c):
        e = np.log(x) + B @ c
        t = e.max()
        w = np.exp(e - t)
        return t + np.log(w.sum()) - m @ c + 1e-5 * (c ** 2).sum(), (w[:, None] * B).sum(0) / w.sum() - m + 2e-5 * c
    c = minimize(f, np.zeros(deg), jac=True, method='BFGS').x
    lg = lambda t: ch(np.clip(np.ravel(t), 0, vmax)).dot(c).reshape(np.shape(t)) - 30 * np.maximum(t - vmax, 0)
    return lg


class Table:
    """ln density over angle: coefficients of cos 2m phi, m = 1..3, on (length, long axis, axis ratio)."""
    def __init__(self, lg):
        xh, wh = np.polynomial.hermite_e.hermegauss(14)
        wh = wh / wh.sum()
        X, Y = np.meshgrid(xh, xh)
        W = np.outer(wh, wh).ravel()
        X, Y = X.ravel(), Y.ravel()
        ph = (np.arange(16) + .5) * np.pi / 2 / 16
        self.A = np.zeros((3, len(VG), len(SG), len(QG)))
        gx = np.linspace(0, 8, 8001)
        gg = np.exp(lg(gx))
        cs = np.stack([np.cos(2 * m * ph) for m in (1, 2, 3)])
        for i, v in enumerate(VG):
            vx, vy = v * np.cos(ph)[:, None], v * np.sin(ph)[:, None]
            for j, a in enumerate(SG):
                for k, q in enumerate(QG):
                    r = np.hypot(vx - a * X, vy - a * q * Y)
                    F = np.interp(r, gx, gg) @ W
                    self.A[:, i, j, k] = 2 * (cs * np.log(F)).mean(1)

    def coef(self, v, a, q):
        def loc(g, x):
            x = np.clip(x, g[0], g[-1] - 1e-9)
            i = np.searchsorted(g, x, 'right') - 1
            return i, (x - g[i]) / (g[i + 1] - g[i])
        i, u = loc(VG, v)
        j, w = loc(SG, a)
        # quadratic in the size between nodes: interpolate in a^2
        w = (np.clip(a, 0, SG[-1]) ** 2 - SG[j] ** 2) / (SG[j + 1] ** 2 - SG[j] ** 2)
        k, z = loc(QG, q)
        o = 0
        for di, fu in ((0, 1 - u), (1, u)):
            for dj, fw in ((0, 1 - w), (1, w)):
                for dk, fz in ((0, 1 - z), (1, z)):
                    o = o + self.A[:, i + di, j + dj, k + dk] * fu * fw * fz
        return o


def align(psi_v, edges=(0, .2, .4, .6, .8, 1.0, 1.3, 9)):
    """c(v) of 1 + c cos 2 psi from sharp pairs: (psi, v)."""
    psi, v = psi_v
    mid, c = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        g = (v >= a) & (v < b)
        mid.append(np.median(v[g]))
        c.append(2 * np.cos(2 * psi[g]).mean())
    mid, c = np.array(mid), np.array(c)
    return lambda x: np.interp(x, mid, c)


def curve(P, ex, ny, off, tab, cfun, turn=0., corr=False, usecut=True, usec=True):
    """lnL of each pair on the K2 grid. ex, ny: corrected motion, mas/yr; off: (east, north) taken off by perspective."""
    D = np.hypot(ex, ny)
    v = D * P['kd'] / P['vc']
    th = np.arctan2(ny, ex)
    ax = P['ax'] + turn
    q = np.clip(P['sb'] / P['sa'], .1, 1)
    base = np.ones((len(v), NA), np.float32)
    if usec:
        base = 1 + cfun(v)[:, None] * np.cos(2 * (TH[None, :] - P['pa_en'][:, None]))
    if usecut:
        ux = D[:, None] * np.cos(TH) + off[0][:, None]
        uy = D[:, None] * np.sin(TH) + off[1][:, None]
        T = np.hypot(ux, uy)
        w = np.where(T < finder_limit(P, ux / T, uy / T, corr), base, 0)
        none = w.sum(1) <= 0                # a hair over the cut everywhere (2 pairs of cN): cut left off for them
        base = np.where(none[:, None], base, w)
    base = base.astype(np.float32)
    base /= np.maximum(base.sum(1), 1e-9)[:, None]
    ph = th - ax
    pg = (TH[None, :] - ax[:, None]).astype(np.float32)
    C = [np.cos(2 * m * pg) for m in (1, 2, 3)]
    out = np.zeros((len(v), len(K2)))
    for n, k2 in enumerate(K2):
        if k2 == 0:
            continue
        A = np.sign(k2) * tab.coef(v, np.sqrt(abs(k2)) * P['sa'], q)
        A[:, v < .01] = 0
        top = sum(A[m] * np.cos(2 * (m + 1) * ph) for m in range(3))
        e = sum(A[m][:, None].astype(np.float32) * C[m] for m in range(3))
        out[:, n] = top - np.log((base * np.exp(e)).sum(1))
    return out


def best(L):
    """top of the summed curve and its own error."""
    from scipy.interpolate import CubicSpline
    s = CubicSpline(K2, L)
    x = np.linspace(K2[0], K2[-1], 4401)
    y = s(x)
    i = int(np.argmax(y))
    h = -s(x[i], 2)
    return x[i], (1 / np.sqrt(h) if h > 0 else np.nan)


def boot(LL, n=200, rng=None):
    rng = rng or np.random.default_rng(5)
    N = len(LL)
    return np.std([best(rng.multinomial(N, np.ones(N) / N) @ LL)[0] for _ in range(n)])


def made_up(P, draw, cfun, off, rng, k2=1., iso=0., extra=None):
    """one made-up set: true motion of the speed law, lined up with the pair as c(v), error ellipse times k, finder's cut.
    iso: extra variance alike in all directions, in units of s^2. draw(n, idx) gives true lengths."""
    n = len(P['s'])
    ex, ny = np.zeros(n), np.zeros(n)
    todo = np.arange(n)
    f = P['vc'] / P['kd']
    h = P['ax']
    for _ in range(60):
        m = len(todo)
        v = draw(m, todo)
        c = np.clip(cfun(v), -.95, .95)
        t = rng.uniform(0, 2 * np.pi, m)
        bad = rng.random(m) * (1 + np.abs(c)) > 1 + c * np.cos(2 * t)
        while bad.any():
            j = np.flatnonzero(bad)
            t[j] = rng.uniform(0, 2 * np.pi, len(j))
            bad[j] = rng.random(len(j)) * (1 + np.abs(c[j])) > 1 + c[j] * np.cos(2 * t[j])
        t = t + P['pa_en'][todo]
        x, y = v * np.cos(t), v * np.sin(t)
        a = np.sqrt(k2) * P['sa'][todo] * rng.normal(size=m)
        b = np.sqrt(k2) * P['sb'][todo] * rng.normal(size=m)
        g = np.sqrt(iso) * P['s'][todo]
        x = x + a * np.cos(h[todo]) - b * np.sin(h[todo]) + g * rng.normal(size=m)
        y = y + a * np.sin(h[todo]) + b * np.cos(h[todo]) + g * rng.normal(size=m)
        if extra is not None:
            q = extra(m, todo)
            x, y = x + q[0], y + q[1]
        x, y = x * f[todo], y * f[todo]
        px, py = x + off[0][todo], y + off[1][todo]
        T = np.hypot(px, py)
        S = {k: P[k][todo] for k in ('Caa', 'Cdd', 'Cad', 'plx', 'theta')}
        ok = T < finder_limit(S, px / T, py / T)
        ex[todo], ny[todo] = x, y
        todo = todo[~ok]
        if len(todo) == 0:
            break
    return ex, ny


def setup():
    """speed law and lining up from the old strong sharp pairs. Uses motions against the pair's own line, not the ellipse."""
    v, ps, vp = [], [], []
    for L in ('U', 'R', 'cU', 'cR'):
        P = load(L)
        P = cut(P, P['strong'] & (P['s'] < .01))
        e, n, _, _ = relmotion(P)
        v.append(P['vt'])
        ps.append(np.arctan2(n, e) - P['pa_en'])
    v, ps = np.concatenate(v), np.concatenate(ps)
    return v, ps


def newton_speeds():
    """noise-free Newton scaled speeds, wide and close, from the sharp strong pairs of the skies without hidden stars."""
    z = np.load(os.path.join(EXT, 'wbm5/sky_nohidden.npz'))
    out = {}
    for nm, LL in (('wide', ('U', 'R')), ('close', ('cU', 'cR'))):
        o = []
        for L in LL:
            P = load(L)
            o.append(z[L + '|N'][:, P['strong'] & (P['s'] < .01)].astype(float).ravel())
        o = np.concatenate(o)
        out[nm] = o[np.isfinite(o)]
    return out
