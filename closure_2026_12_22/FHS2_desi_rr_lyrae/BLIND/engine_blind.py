"""FHS2 blind repeat, part 2: the balance equation, the likelihood and the fit. Own code, written from the frozen criteria.

One star's velocity in the Galactic frame: mean = U + v_r0 (outward) + v_phi (round z); spread = f^2 s^2(r) [(1 - beta) 1 + beta r^ r^T], with
s^2(r) = r^(alpha - 2 beta) Integral_r^inf s^(2 beta - alpha) g(s) ds. f = 1 means: as fast as the model's pull requires.
"""
import json
import os
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize, brentq

KPC_M = 3.0856775814913673e19
TO_KMS2_PER_KPC = KPC_M * 1e-6           # m/s^2 to (km/s)^2 / kpc
LN2PI = np.log(2 * np.pi)
BETA_LO, BETA_HI = -4.0, 0.95
EPS_HI = 0.15
FAST = 400.0                              # spread of the fast contaminants, km/s


# ---------------------------------------------------------------- the pull
class Field:
    """a pull tabulated on a log grid, taken as a power law between neighbouring nodes and beyond the last one"""

    def __init__(self, r, g):
        self.r = np.asarray(r, float)
        self.g = np.asarray(g, float) * TO_KMS2_PER_KPC
        self.lr, self.lg = np.log(self.r), np.log(self.g)

    def pull(self, x):
        return np.exp(np.interp(np.log(x), self.lr, self.lg))

    def vc(self, x):
        return np.sqrt(self.pull(x) * x)


def load_field(path, name):
    d = json.load(open(path))
    return Field(d['r_kpc'], d['g'][name])


def _seg(g0, r0, r1, e):
    """Integral of g0 (s/r0)^p s^k ds written as g0 r0^(k+1) [(r1/r0)^e - 1] / e with e = p + k + 1"""
    x = np.log(r1 / r0)
    y = e * x
    return np.where(np.abs(y) < 1e-8, x * (1 + 0.5 * y), np.expm1(y) / np.where(e == 0, 1.0, e))


def spread2(field, rad, beta, alpha, steep=None):
    """radial velocity variance (km/s)^2 that the pull requires at the radii rad; steep = (r_break, slope beyond) for a broken count law.
    beta is one number; rad any shape"""
    rad = np.atleast_1d(np.asarray(rad, float))
    shp = rad.shape
    rad = rad.ravel()
    lo = rad.min()
    j0 = max(np.searchsorted(field.r, lo, side='right') - 1, 0)
    nodes = field.r[j0:]
    ln_n = _lncount(nodes, alpha, steep)
    p = np.diff(field.lg[j0:]) / np.diff(field.lr[j0:])
    al = _slope(np.sqrt(nodes[:-1] * nodes[1:]), alpha, steep)
    # weight w(s) = n(s) s^(2 beta), power law inside each interval (a break inside an interval is put on by splitting below)
    if steep is not None and not np.any(np.isclose(nodes, steep[0])):
        nodes = np.sort(np.append(nodes, steep[0]))
        lg = np.interp(np.log(nodes), field.lr, field.lg)
        p = np.diff(lg) / np.diff(np.log(nodes))
        al = _slope(np.sqrt(nodes[:-1] * nodes[1:]), alpha, steep)
        ln_n = _lncount(nodes, alpha, steep)
    else:
        lg = np.interp(np.log(nodes), field.lr, field.lg)
    e = p + 2 * beta - al + 1
    amp = np.exp(lg[:-1] + ln_n[:-1] + (2 * beta + 1) * np.log(nodes[:-1]))
    seg = amp * _seg(1.0, nodes[:-1], nodes[1:], e)
    pl = p[-1]
    e_last = pl + 2 * beta - al[-1] + 1
    tail = np.exp(lg[-1] + ln_n[-1] + (2 * beta + 1) * np.log(nodes[-1])) / (-e_last)
    cum = np.append(np.cumsum(seg[::-1])[::-1], 0.0) + tail            # integral from each node outward
    i = np.clip(np.searchsorted(nodes, rad, side='right') - 1, 0, len(nodes) - 2)
    gr = np.exp(lg[i] + p[i] * np.log(rad / nodes[i]))
    lnr = _lncount(rad, alpha, steep)
    part = np.exp(np.log(gr) + lnr + (2 * beta + 1) * np.log(rad)) * _seg(1.0, rad, nodes[i + 1], e[i])
    tot = part + cum[i + 1]
    return (tot * np.exp(-lnr - 2 * beta * np.log(rad))).reshape(shp)


def _slope(x, alpha, steep):
    a = np.full(np.shape(x), float(alpha))
    if steep is not None:
        a = np.where(x > steep[0], steep[1], a)
    return a


def _lncount(x, alpha, steep):
    y = -alpha * np.log(x)
    if steep is not None:
        y = np.where(x > steep[0], -steep[1] * np.log(x) + (steep[1] - alpha) * np.log(steep[0]), y)
    return y


class SpreadTable:
    """ln s^2 of every star as a smooth function of beta"""

    def __init__(self, field, rad, alpha, steep=None):
        self.b = np.arange(-4.2, 0.9601, 0.04)
        self.b[-1] = 0.96
        y = np.array([np.log(spread2(field, rad, b, alpha, steep)) for b in self.b])
        self.cs = CubicSpline(self.b, y, axis=0)
        self.dc = self.cs.derivative()

    def __call__(self, beta):
        s = np.exp(self.cs(beta))
        return s, s * self.dc(beta)


# ---------------------------------------------------------------- one group of stars with the same measured components
def inv_small(c):
    """inverse and ln determinant of symmetric 1x1, 2x2, 3x3 matrices, by hand"""
    k = c.shape[-1]
    if k == 1:
        return 1.0 / c, np.log(c[:, 0, 0])
    if k == 2:
        a, b, d = c[:, 0, 0], c[:, 0, 1], c[:, 1, 1]
        det = a * d - b * b
        w = np.empty_like(c)
        w[:, 0, 0], w[:, 1, 1] = d / det, a / det
        w[:, 0, 1] = w[:, 1, 0] = -b / det
        return w, np.log(det)
    a, b, cc, d, e, f = c[:, 0, 0], c[:, 0, 1], c[:, 0, 2], c[:, 1, 1], c[:, 1, 2], c[:, 2, 2]
    m00, m01, m02 = d * f - e * e, cc * e - b * f, b * e - cc * d
    det = a * m00 + b * m01 + cc * m02
    w = np.empty_like(c)
    w[:, 0, 0] = m00 / det
    w[:, 0, 1] = w[:, 1, 0] = m01 / det
    w[:, 0, 2] = w[:, 2, 0] = m02 / det
    w[:, 1, 1] = (a * f - cc * cc) / det
    w[:, 1, 2] = w[:, 2, 1] = (b * cc - a * e) / det
    w[:, 2, 2] = (a * d - b * b) / det
    return w, np.log(det)


class Group:
    """stars with the same set of measured components. y: velocity (Galactic frame); A: design of the mean; q: the outward direction in the
    measured axes; M: proper-motion covariance (km/s)^2 before the scale chi^2; K: the rest of the error covariance; mix: contaminants on"""

    def __init__(self, y, A, q, M, K, spread, mix=False, yhel=None, tag=None):
        self.y, self.A, self.q, self.M, self.K, self.spread = y, A, q, M, K, spread
        self.n, self.k = y.shape
        self.qq = q[:, :, None] * q[:, None, :]
        self.I = np.eye(self.k)
        self.mix = mix
        self.yhel = yhel
        self.tag = tag

    def _gauss(self, d, C):
        w, ld = inv_small(C)
        wd = np.einsum('nij,nj->ni', w, d)
        return -0.5 * (np.einsum('ni,ni->n', d, wd) + ld + self.k * LN2PI), w, wd

    def lnl(self, th, want_each=False):
        """th = f, beta, 5 mean parameters, chi, eps_q, eps_b. Returns ln L (sum) and its slopes"""
        f, beta, chi = th[0], th[1], th[7]
        s, ds = self.spread(beta)
        B = (1 - beta) * self.I + beta * self.qq
        S = f * f * s[:, None, None] * B
        C = S + chi * chi * self.M + self.K
        d = self.y - np.einsum('nij,j->ni', self.A, th[2:7])
        l1, w, wd = self._gauss(d, C)
        # slopes of the main part
        def cov_slope(dC):
            return 0.5 * (np.einsum('ni,nij,nj->n', wd, dC, wd) - np.einsum('nij,nji->n', w, dC))
        g = np.zeros((self.n, 10))
        g[:, 0] = cov_slope(2.0 / f * S)
        g[:, 1] = cov_slope(f * f * (ds[:, None, None] * B + s[:, None, None] * (self.qq - self.I)))
        g[:, 2:7] = np.einsum('nij,ni->nj', self.A, wd)
        if self.k > 1:
            g[:, 7] = cov_slope(2 * chi * self.M)
        if not self.mix:
            return (l1, g) if want_each else (l1.sum(), g.sum(0))
        eq, eb = th[8], th[9]
        l2, w2, wd2 = self._gauss(self.yhel, chi * chi * self.M)
        l3, w3, wd3 = self._gauss(self.y, FAST ** 2 * self.I + chi * chi * self.M + self.K)
        dM = 2 * chi * self.M
        g2 = 0.5 * (np.einsum('ni,nij,nj->n', wd2, dM, wd2) - np.einsum('nij,nji->n', w2, dM))
        g3 = 0.5 * (np.einsum('ni,nij,nj->n', wd3, dM, wd3) - np.einsum('nij,nji->n', w3, dM))
        top = np.maximum(np.maximum(l1, l2), l3)
        e1, e2, e3 = np.exp(l1 - top), np.exp(l2 - top), np.exp(l3 - top)
        tot = (1 - eq - eb) * e1 + eq * e2 + eb * e3
        p1, p2, p3 = (1 - eq - eb) * e1 / tot, eq * e2 / tot, eb * e3 / tot
        out = g * p1[:, None]
        out[:, 7] += p2 * g2 + p3 * g3
        out[:, 8] = (e2 - e1) / tot
        out[:, 9] = (e3 - e1) / tot
        l = top + np.log(tot)
        self.last_p = (p1, p2, p3)
        return (l, out) if want_each else (l.sum(), out.sum(0))


# ---------------------------------------------------------------- the fit
SCALE = np.array([0.1, 0.3, 30.0, 30.0, 30.0, 20.0, 20.0, 0.05, 0.02, 0.02])
BOUNDS = [(0.05, 4.0), (BETA_LO, BETA_HI), (-600, 600), (-600, 600), (-600, 600), (-600, 600), (-600, 600), (0.5, 2.5), (0.0, EPS_HI), (0.0, EPS_HI)]
START = np.array([0.9, 0.2, 0.0, -10.0, -15.0, 0.0, 0.0, 1.05, 0.01, 0.01])


class Fit:
    def __init__(self, groups, chi_prior, hold=None, beta_max=BETA_HI):
        """hold: dict index -> value of parameters that are not free"""
        self.groups = [g for g in groups if g.n > 0]
        self.c0, self.cs = chi_prior
        self.hold = dict(hold or {})
        self.extra = None                                  # (spread table of one radius, measured sigma_r, its error)
        if not any(g.mix for g in self.groups):
            self.hold.setdefault(8, 0.0)
            self.hold.setdefault(9, 0.0)
        self.ncall = 0

    def lnl(self, th):
        self.ncall += 1
        tot, g = 0.0, np.zeros(10)
        for q in self.groups:
            a, b = q.lnl(th)
            tot += a
            g += b
        if self.extra is not None:
            s, ds = self.extra[0](th[1])
            sr = th[0] * np.sqrt(s[0])
            u = (sr - self.extra[1]) / self.extra[2]
            tot += -0.5 * u * u
            g[0] += -u / self.extra[2] * np.sqrt(s[0])
            g[1] += -u / self.extra[2] * th[0] * 0.5 * ds[0] / np.sqrt(s[0])
        tot += -0.5 * ((th[7] - self.c0) / self.cs) ** 2
        g[7] += -(th[7] - self.c0) / self.cs ** 2
        return tot, g

    def _run(self, start, hold):
        free = [i for i in range(10) if i not in hold]
        base = np.array(start, float)
        for i, v in hold.items():
            base[i] = v

        def fun(x):
            th = base.copy()
            th[free] = x * SCALE[free]
            l, g = self.lnl(th)
            if not np.isfinite(l):
                return 1e12, np.zeros(len(free))
            return -l, -g[free] * SCALE[free]
        bnds = [(BOUNDS[i][0] / SCALE[i], BOUNDS[i][1] / SCALE[i]) for i in free]
        x0 = np.clip(base[free] / SCALE[free], [b[0] for b in bnds], [b[1] for b in bnds])
        r = minimize(fun, x0, jac=True, method='L-BFGS-B', bounds=bnds, options=dict(maxiter=500, maxfun=2000, ftol=1e-12, gtol=1e-6, maxcor=20))
        th = base.copy()
        th[free] = r.x * SCALE[free]
        return th, -r.fun

    def best(self, starts=None):
        starts = starts if starts is not None else [START, np.where(np.arange(10) == 1, -1.0, START), np.where(np.arange(10) == 1, 0.7, START),
                                                    np.where(np.arange(10) == 0, 0.6, START)]
        got = [self._run(s, self.hold) for s in starts]
        i = int(np.argmax([g[1] for g in got]))
        self.th, self.top = got[i]
        self.tries = [(float(t[0]), float(l)) for t, l in got]
        return self.th, self.top

    def at(self, f, start=None):
        """largest ln L with f held"""
        h = dict(self.hold)
        h[0] = f
        a = self._run(self.th if start is None else start, h)
        return a

    def error(self, drop=0.5):
        """half the width of the interval where the profile ln L falls by drop"""
        if 0 in self.hold:
            return np.nan, np.nan, np.nan
        out = []
        for sgn in (-1, 1):
            step = 0.06
            a, ta = self.th[0], self.th
            b = a + sgn * step
            for _ in range(40):
                b = max(b, 0.051)
                tb, lb = self.at(b, ta)
                if lb > self.top + 1e-4:                    # a better maximum was found on the way: start again from it
                    self.th, self.top = self._run(tb, self.hold)
                    return self.error(drop)
                if self.top - lb >= drop:
                    break
                a, ta = b, tb
                b = b + sgn * step
                if b <= 0.051 or b >= 3.99:
                    break
            if self.top - self.at(b, ta)[1] < drop:
                out.append(b)
                continue
            lo, hi = (a, b)
            out.append(brentq(lambda x: self.top - self.at(x, ta)[1] - drop, lo, hi, xtol=2e-4))
        self.lo, self.hi = out
        return 0.5 * (out[1] - out[0]), out[0], out[1]
