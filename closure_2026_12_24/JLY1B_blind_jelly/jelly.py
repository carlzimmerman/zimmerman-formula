"""JLY1B: own solver for the calm charge that holds its shape, first order round the ball.
Unknowns per even Legendre order l: sideways displacement u_theta = r v(r) dP_l/dtheta, gravity phi, push potential chi (push field = -grad chi).
4 pi G times the energy, angle done, t = ln r, L = l(l+1), psi = chi - phi, R = 4 pi G rho_c, Wh = 4 pi G W:
 F = int dt r^3 { a Wh L(L-2) v^2/2 - R (L v psi - v_t psi_t) - (R psi_t)^2/(2 a Wh L)
                  - (kr chi_t^2 + kt L chi^2)/(2 r^2) + (phi_t^2 + L phi^2)/(2 r^2) + S phi }
The radial displacement U has no derivative in the energy and is removed point by point:
 bend s = U/r + r v' = R psi_t/(a Wh L).  kr = dD/dE, kt = D/E; S = 4 pi G times the ordinary density of order l.
Stationary point of F by quadratic finite elements, one banded solve per order."""
import os, sys, math
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "MWF1B_blind_milky_way"))
import warnings; warnings.filterwarnings("ignore")
import numpy as np
import fit as F
from field import A0, G, EPS, KU, RV, RK, ZK, R0, P, S as SH, g_law
from scipy.linalg import solve_banded
from numpy.polynomial.legendre import leggauss
np.seterr(all="ignore")
FPG = 4 * math.pi * G

def leg(lmax, mu):
    """P_l, P_l', P_l'' for l = 0..lmax (last axis: mu)"""
    mu = np.atleast_1d(np.asarray(mu, float)); p, d, e = (np.zeros((lmax + 1,) + mu.shape) for _ in range(3)); p[0] = 1; p[1] = mu; d[1] = 1
    for l in range(1, lmax):
        p[l + 1] = ((2 * l + 1) * mu * p[l] - l * p[l - 1]) / (l + 1); d[l + 1] = d[l - 1] + (2 * l + 1) * p[l]; e[l + 1] = e[l - 1] + (2 * l + 1) * d[l]
    return p, d, e

class Jelly:
    def __init__(s, lmax=60, n=(60, 400, 60), rr=(.01, 1.5, 70., 1000.)):
        t = np.log(rr); s.te = np.concatenate([np.linspace(t[i], t[i + 1], n[i] + 1)[(i > 0):] for i in range(3)])
        s.h = np.diff(s.te); s.ne = len(s.h); s.ls = np.arange(2, lmax + 1, 2); s.lmax = lmax
        x, w = leggauss(4); s.w = w[None] * s.h[:, None] / 2; s.tq = s.te[:-1, None] + s.h[:, None] * (1 + x) / 2; s.r = np.exp(s.tq)
        s.N = np.array([x * (x - 1) / 2, 1 - x * x, x * (x + 1) / 2]); s.dN = np.array([x - .5, -2 * x, x + .5])
        ed = np.array([0, .001, .003, .01, .03, .08, .16, .3, .5, .75, 1.]); gx, gw = leggauss(16)
        s.mu = (ed[:-1, None] + np.diff(ed)[:, None] * (1 + gx) / 2).ravel(); s.PW = (leg(lmax, s.mu)[0] * (gw * np.diff(ed)[:, None] / 2).ravel())[::2] * (4 * np.arange(0, lmax // 2 + 1) + 1)[:, None]
        s.RR = s.r.ravel()[:, None] * np.sqrt(1 - s.mu ** 2); s.ZZ = s.r.ravel()[:, None] * s.mu
        s.gas = s.proj(P.rho_gas); s.bul = s.proj(SH.make_comp("E", 0., 1e10, 2.6)); s.disc = {}
        dof = (2 * np.arange(s.ne)[:, None] + np.arange(3))[:, :, None] * 3 + np.arange(3); s.dof = dof.transpose(0, 2, 1).reshape(s.ne, 9); s.nd = 3 * (2 * s.ne + 1)
        s.I = np.repeat(s.dof, 9, 1).ravel(); s.J = np.tile(s.dof, 9).ravel(); s.flat = (8 + s.I - s.J) * s.nd + s.J
    def proj(s, rho): return FPG * (np.nan_to_num(rho(s.RR, s.ZZ)) @ s.PW.T).T.reshape(-1, *s.r.shape)
    def source(s, p):
        k = float(p[0])
        if k not in s.disc:
            if len(s.disc) > 40: s.disc.clear()
            s.disc[k] = s.proj(SH.make_comp("E", 1., 0., k))
        return s.disc[k] * p[1] + s.bul * p[2] / 1e10 + s.gas * p[3]
    def el(s, c, A, B): return np.einsum("eq,iq,jq->eij", c * s.w, A, B)
    def ball(s, S0, a0, eps):
        """round state from the ordinary mass inside r"""
        r = s.r; q = (S0 * r ** 3 * s.w); c = np.concatenate([[0], np.cumsum(q.sum(1))]) + S0[0, 0] * r[0, 0] ** 3 / 3
        x, _ = leggauss(4); V = np.vander(x, 4, increasing=True); C = np.linalg.inv(V).T   # antiderivative inside each element, cubic
        an = np.array([[(xi ** (k + 1) - (-1) ** (k + 1)) / (k + 1) for k in range(4)] for xi in x])
        co = np.einsum("eq,kq->ek", S0 * r ** 3, np.linalg.inv(V)); inner = co @ an.T * s.h[:, None] / 2
        m = c[:-1, None] + inner; gN = m / r ** 2; g = g_law(gN, a0, eps); x_ = g / a0
        kr = 1 / (1 + x_) ** 2 + eps; kt = 1 / (1 + x_) + eps
        dg = (S0 - 2 * gN / r) / (1 - kr); R = dg + 2 * g / r - S0; W = a0 ** 2 * (np.log1p(x_) - x_ / (1 + x_) + eps * x_ ** 2 / 2)
        s.m_e = c; return gN, g, kr, kt, R, W
    def solve(s, p, a0, eps=EPS, alpha=1.):
        s.Sl = Sl = s.source(p); s.a0, s.eps, s.al = a0, eps, alpha; s.bg = gN, g, kr, kt, R, W = s.ball(Sl[0], a0, eps); r = s.r; N, D = s.N, s.dN / 1.
        dn = lambda c: s.el(c * (2 / s.h[:, None]) ** 2, D, D); nn = lambda c: s.el(c, N, N)
        if alpha is None: s.y = None; return s
        aW, b1, b0, C = nn(W * r ** 3) * alpha, dn(R * r ** 3), nn(R * r ** 3), dn(R ** 2 * r ** 3 / W) / alpha
        x1, x0, f1, f0 = dn(kr * r), nn(kt * r), dn(r), nn(r); s.y = np.zeros((len(s.ls), 2 * s.ne + 1, 3)); s.yN = np.zeros((len(s.ls), 2 * s.ne + 1))
        ra, rb = r[0, 0], math.exp(s.te[-1]); ra = math.exp(s.te[0]); K = np.empty((s.ne, 9, 9))
        for i, l in enumerate(s.ls):
            L = l * (l + 1.); vp = b1 - L * b0; c = C / L; ph = f1 + L * f0
            K[:, :3, :3] = L * (L - 2) * aW; K[:, :3, 3:6] = K[:, 3:6, :3] = -vp; K[:, :3, 6:] = K[:, 6:, :3] = vp
            K[:, 3:6, 3:6] = ph - c; K[:, 6:, 6:] = -(x1 + L * x0) - c; K[:, 3:6, 6:] = K[:, 6:, 3:6] = c
            ab = np.bincount(s.flat, K.ravel(), 17 * s.nd).reshape(17, s.nd)
            ab[8, 1] += l * ra; ab[8, 2] -= l * ra * kt[0, 0]; ab[8, -2] += (l + 1) * rb; ab[8, -1] -= (l + 1) * rb * kt[-1, -1]
            fe = -np.einsum("eq,iq->ei", Sl[i + 1] * r ** 3 * s.w, N); b = np.bincount(s.dof[:, 3:6].ravel(), fe.ravel(), s.nd)
            s.y[i] = solve_banded((8, 8), ab, b, check_finite=False).reshape(-1, 3)
            n = 2 * s.ne + 1; ii = np.repeat(s.dof[:, 3:6] // 3, 3, 1).ravel(); jj = np.tile(s.dof[:, 3:6] // 3, 3).ravel()
            aN = np.bincount((2 + ii - jj) * n + jj, ph.ravel(), 5 * n).reshape(5, n); aN[2, 0] += l * ra; aN[2, -1] += (l + 1) * rb
            s.yN[i] = solve_banded((2, 2), aN, b[1::3], check_finite=False)
        return s
    def at(s, Y, r):
        """field Y[l, node] and its r-derivative at radii r"""
        t = np.log(r); e = np.clip(np.searchsorted(s.te, t) - 1, 0, s.ne - 1); x = 2 * (t - s.te[e]) / s.h[e] - 1
        f = [Y[:, 2 * e + k] for k in range(3)]; n = [x * (x - 1) / 2, 1 - x * x, x * (x + 1) / 2]; d = [x - .5, -2 * x, x + .5]
        return sum(a * b for a, b in zip(f, n)), sum(a * b for a, b in zip(f, d)) * 2 / s.h[e] / r
    def cold(s, R, z):
        """inward and downward pull of the cold part, (km/s)^2/kpc"""
        R = np.asarray(R, float); r = np.hypot(R, z); mu = z / r; m = np.interp(np.log(r), s.te, s.m_e)
        # mass inside r: cubic Hermite on the element, slope S0 r^3
        from scipy.interpolate import CubicSpline
        m = CubicSpline(s.te, s.m_e)(np.log(r)); gN = m / r ** 2; gc = g_law(gN, s.a0, s.eps) - gN; gR, gz = gc * R / r, gc * mu
        if s.y is not None:
            f, d = s.at(s.y[:, :, 1] - s.yN, r); p, q, _ = leg(s.lmax, mu); p, q = p[s.ls], q[s.ls]
            gR = gR + (R / r * d * p - f * q * mu * R / r ** 2).sum(0); gz = gz + (mu * d * p + f * q * (1 - mu ** 2) / r).sum(0)
        return gR, gz
    def squeeze(s, r, mu, lmax=None):
        """e_11 - e_22 and e_n1 on r x mu"""
        k = s.ls <= (lmax or s.lmax); v = s.at(s.y[:, :, 0], r)[0]; dpsi = s.at(s.y[:, :, 2] - s.y[:, :, 1], r)[1]; _, q, e = leg(s.lmax, mu); L = s.ls * (s.ls + 1.)
        Rr = np.exp(np.interp(np.log(r), s.tq.ravel(), np.log(s.bg[4].ravel()))); W = np.interp(np.log(r), s.tq.ravel(), s.bg[5].ravel())
        b = Rr * r * dpsi / (s.al * W * L[:, None])
        return (v[k].T @ (e[s.ls][k] * (1 - mu ** 2))), -.5 * b[k].T @ (q[s.ls][k] * np.sqrt(1 - mu ** 2))
_J = {}
def predict(model, p, f=None, eps=EPS, w=1.0, J=None):
    """stands in for fit.predict; model: ('jelly', alpha), alpha None = no movement; other names go to MWF1B's own"""
    if not isinstance(model, tuple): return OLD(model, p, f, eps, w)
    J = J or _J.setdefault(0, None) or _J.__setitem__(0, Jelly()) or _J[0]
    J.solve(p, A0[f], eps, model[1]); vn = F.newt(p)
    return np.sqrt(vn[:3] + J.cold(RV, 0.)[0] * RV), (vn[3:46] + J.cold(RK, ZK)[1]) / KU
OLD = F.predict; F.predict = predict
