"""LSB1 core: the lone Sun's static weak spherical field under the adopted Pi^6 blend (b = rho_DE), as the gradient of a
convex discrete energy. Constants, footings and the blend are SSG1's (ssg1_common.py, imported read-only; the blend is
AC21 iter_6 form.json). The W term is the action's isotropic one, Wp(Y) = Y/(1 - |Y|) (PAPER70 Eq. (A), W(K|P|)).
Criteria FROZEN_CRITERIA.md (a61670c4bb). kappa = 1/2 and 5.41 FITTED; footings never pooled; not theory closed.
Adopts nothing. Cold dark energy is a gravitating field component, never a particle."""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__))
SSG1 = os.path.join(os.path.dirname(HERE), "SSG1_screened_star_superposition")
sys.path.insert(0, SSG1)
from ssg1_common import (G_SI, C_SI, MSUN, PC, AU, KPC, KAPPA, FOOT, rho_DE, Zb_of, lawS_y, G_law,   # noqa: E402
                         BLEND_SH, A6)
import numpy as np                                                                                  # noqa: E402
from scipy.linalg import solve_banded                                                               # noqa: E402

R_SUN = 6.957e8


# ------------------------------------------------------------------ the stiffness: f, f', f'' of the blend (exact pieces)
def fb(q, which):
    """which 0 -> f'', 1 -> f', 2 -> f. f = 0 for q <= 0, q^2/2 for q >= 1, AC21 iter_6 pieces between."""
    q = np.asarray(q, float)
    out = np.zeros_like(q)
    hi1 = q >= 1.0
    out[hi1] = (1.0, 1.0, 0.0)[which] if which == 0 else (q[hi1] if which == 1 else q[hi1] ** 2 / 2)
    for lo, hi, cs in BLEND_SH:
        sel = (q > lo) & (q <= hi) & ~hi1
        if sel.any():
            out[sel] = np.polyval(cs[which], q[sel] - lo)
    return out


class Stiff:
    """F(Z) in Z units. kind 'blend' with Zb_eff = theta Z_b (theta = 0 -> raw max(Z, 0)), 'concave' = -blend (MT2)."""
    def __init__(self, Zb, theta=1.0, kind="blend"):
        self.Zb, self.theta, self.kind = Zb, theta, kind
        self.Ze = theta * Zb
        self.sg = -1.0 if kind == "concave" else 1.0

    def d(self, Z, which):
        Z = np.asarray(Z, float)
        if self.Ze == 0.0:                                   # raw
            if which == 0: v = (Z > 0).astype(float)
            elif which == 1: v = np.maximum(Z, 0.0)
            else: v = 0.5 * np.maximum(Z, 0.0) ** 2
        else:
            q = Z / self.Ze
            v = fb(q, which) * (1.0, self.Ze, self.Ze ** 2)[which]
        return self.sg * v


# ------------------------------------------------------------------ the W term, cancellation-free
def wmY(Y, odd=True):
    """Wp(Y) - Y. odd (action): Y|Y|/(1 - |Y|). non-odd (QX17C/SSG1 code, MT3): Y^2/(1 - Y)."""
    return Y * np.abs(Y) / (1 - np.abs(Y)) if odd else Y ** 2 / (1 - Y)


def dwm(Y, odd=True):
    """d/dY [Wp(Y) - Y] = 1/(1 - |Y|)^2 - 1 = |Y|(2 - |Y|)/(1 - |Y|)^2 (odd); non-odd: Y(2 - Y)/(1 - Y)^2."""
    a = np.abs(Y) if odd else Y
    return a * (2 - a) / (1 - a) ** 2


def Vpot(Y, gN, odd=True):
    """V(Y) = U(|Y|) - Y^2/2 - gN Y, U(p) = -p - ln(1 - p); U - p^2/2 = sum_{k>=3} p^k/k (series, no cancellation)."""
    p = np.abs(Y) if odd else Y
    small = np.abs(p) < 0.1
    out = np.empty_like(p)
    ps = p[small]
    acc = np.zeros_like(ps); term = ps ** 2
    for k in range(3, 40):
        term = term * ps; acc += term / k
    out[small] = acc
    pl = p[~small]
    out[~small] = -pl - pl ** 2 / 2 - np.log1p(-pl)
    return out - gN * Y


# ------------------------------------------------------------------ grid (QX17C's) and the body
def grid(Sh, s_out, npd):
    s1 = min(1e-3 * Sh, 1e-3)
    g = np.geomspace(s1, s_out, int(npd * np.log10(s_out / s1)) + 1)
    w = 2e-3 * Sh; lo, hi = Sh - 15 * w, Sh + 15 * w
    cl = np.linspace(lo, hi, int(npd * 1.2))
    g = g[(g < lo - (cl[1] - cl[0])) | (g > hi + (cl[1] - cl[0]))]
    return np.concatenate([[0.0], np.sort(np.concatenate([g, cl]))])


class LoneSun:
    def __init__(self, foot, npd=500, s_out_pc=1e5, M=MSUN, R=R_SUN, odd=True):
        a0, Lpc = FOOT[foot]
        self.foot, self.a0, self.Lpc, self.L, self.odd = foot, a0, Lpc, Lpc * PC, odd
        self.Zb = Zb_of(a0, Lpc)
        self.ystar = G_SI * M / (self.L ** 2 * a0); self.Sh = R / self.L
        s = grid(self.Sh, s_out_pc / Lpc, npd); self.s = s
        self.h = np.diff(s); self.sm2 = (s[:-1] ** 2 + s[:-1] * s[1:] + s[1:] ** 2) / 3
        self.smid = (s[:-1] + s[1:]) / 2; self.Hn = (s[2:] - s[:-2]) / 2
        Hf = lambda x: 0.5 * (1 - np.tanh((x - self.Sh) / (2e-3 * self.Sh)))
        dMb = self.sm2 * self.h * Hf(self.smid)
        Mb = np.concatenate([[0.0], np.cumsum(dMb)]); Mb /= Mb[-1]
        sp_ = np.where(s > 0, s, 1.0)
        self.gN = np.where(s > 0, self.ystar * Mb / sp_ ** 2, 0.0)
        self.YS = lawS_y(np.maximum(self.gN, 0.0))
        self.st = None

    # Z on half cells
    def Zm(self, Y):
        return np.diff(self.s ** 2 * Y) / (self.h * self.sm2)

    def bc_dirichlet(self, st):
        """Dirichlet Y_N = Y_S when the stiffness is soft at the edge (F''(Z_S) < 0.5), else QX17C's Bessel Robin row."""
        ZS = self.Zm(self.YS)[-1]
        return float(st.d(np.array([ZS]), 0)[0]) < 0.5 if st.kind == "blend" else False

    def residual(self, Y, st, strict=False):
        Zm = self.Zm(Y)
        Fm = st.d(Zm, 1)
        gN = self.gN[1:-1]
        lhs = (Fm[1:] - Fm[:-1]) / self.Hn
        wm = wmY(Y[1:-1], self.odd)
        R = lhs - 2 * (wm - gN)
        if strict:     # cancellation-free scale: the sizes of the terms that actually enter
            sc = (np.abs(Fm[1:]) + np.abs(Fm[:-1])) / self.Hn + 2 * (np.abs(wm) + gN) + 1e-300
        else:          # SSG1 / QX17C scale (frozen C1)
            Wp = wm + Y[1:-1]; G = gN + Y[1:-1]
            sc = (np.abs(Fm[1:]) + np.abs(Fm[:-1])) / self.Hn + 2 * np.abs(Wp) + 2 * np.abs(G) + 1e-300
        YS1, YSN = self.YS[-2], self.YS[-1]
        if self.bc_dirichlet(st):
            Rb = Y[-1] - YSN; sb = abs(Y[-1]) + abs(YSN) + 1e-300; kap = None; hN = self.h[-1]
        else:
            k = np.sqrt(2 * dwm(np.array([(YS1 + YSN) / 2]))[0]); x = k * self.smid[-1]
            kap = k * (-1 - (x + 2) / (x * (x + 1))); hN = self.h[-1]
            dN, d1 = Y[-1] - YSN, Y[-2] - YS1
            Rb = (dN - d1) / hN - kap * (dN + d1) / 2
            ab_ = abs(Y[-1]) + abs(YSN) + abs(Y[-2]) + abs(YS1); sb = ab_ / hN + abs(kap) * ab_ / 2 + 1e-300
        return np.concatenate([R, [Rb]]), np.concatenate([sc, [sb]]), (kap, hN, Zm)

    def jac(self, Y, st, kap, hN, Zm):
        s, h, sm2, Hn = self.s, self.h, self.sm2, self.Hn
        n = s.size - 1
        up = np.zeros(n); dg = np.zeros(n); lo = np.zeros(n)
        i = np.arange(1, s.size - 1)
        Fq = st.d(Zm, 0)
        fp_, fm_ = Fq[i], Fq[i - 1]
        cp = fp_ * s[i] ** 2 / (h[i] * sm2[i]) / Hn
        cm = fm_ * s[i] ** 2 / (h[i - 1] * sm2[i - 1]) / Hn
        dg[:-1] = -cp - cm - 2 * dwm(Y[i], self.odd)
        up[:-1] = fp_ * s[i + 1] ** 2 / (h[i] * sm2[i]) / Hn
        lo[:-1] = fm_ * s[i - 1] ** 2 / (h[i - 1] * sm2[i - 1]) / Hn
        if kap is None: dg[-1] = 1.0; lo[-1] = 0.0
        else: dg[-1] = 1 / hN - kap / 2; lo[-1] = -1 / hN - kap / 2
        ab = np.zeros((3, n)); ab[0, 1:] = up[:-1]; ab[1] = dg; ab[2, :-1] = lo[1:]
        return ab

    def energy(self, Y, st):
        """discrete E (interior nodes; boundary node held): its gradient is -(H s^2/2) x residual row."""
        Zm = self.Zm(Y)
        return 0.5 * np.sum(self.h * self.sm2 * st.d(Zm, 2)) + np.sum(self.Hn * self.s[1:-1] ** 2 *
                                                                       Vpot(Y[1:-1], self.gN[1:-1], self.odd))

    def guess(self):
        s = self.s
        Yh = self.ystar * np.minimum(s / self.Sh, 1.0)
        Y = 1 / (1 / np.maximum(self.YS, 1e-300) + 1 / np.maximum(Yh, 1e-300)); Y[0] = 0.0
        return np.minimum(Y, 0.999)

    def solve(self, st, Y=None, maxit=400, tol=1e-10):
        Y = self.guess() if Y is None else Y.copy()
        hist = []
        def merit(Yv):
            R, sc, _ = self.residual(Yv, st)
            return float(np.sqrt(np.mean((R / sc) ** 2))), float(np.max(np.abs(R) / sc))
        for it in range(maxit):
            R, sc, (kap, hN, Zm) = self.residual(Y, st)
            err = float(np.max(np.abs(R) / sc))
            hist.append(err)
            if err <= tol: break
            d = solve_banded((1, 1), self.jac(Y, st, kap, hN, Zm), -R)
            m0 = merit(Y)[0]; E0 = self.energy(Y, st)
            lam = 1.0; ok = False
            for _ in range(60):
                Yn = Y.copy(); Yn[1:] += lam * d
                if np.all(np.abs(Yn[1:]) < 1) and np.all(np.isfinite(Yn)):
                    mn = merit(Yn)[0]; En = self.energy(Yn, st)
                    if np.isfinite(mn) and (mn < m0 or (En < E0 and np.isfinite(En))):
                        ok = True; break
                lam /= 2
            if not ok:
                break
            Y = Yn
        R, sc, (_, _, Zm) = self.residual(Y, st)
        Rs, scs, _ = self.residual(Y, st, strict=True)
        self.err = float(np.max(np.abs(R) / sc)); self.err_strict = float(np.max(np.abs(Rs) / scs))
        self.iters = it; self.Y = Y; self.Zmv = Zm; self.hist = hist
        return Y

    def Yat(self, sq):
        return np.exp(np.interp(np.log(sq), np.log(self.s[1:]), np.log(np.maximum(self.Y[1:], 1e-300))))

    def ratio(self, sq, Y=None):
        sq = np.asarray(sq, float)
        Yv = self.Yat(sq) if Y is None else Y
        gN = self.ystar / sq ** 2
        return (gN + Yv) / (gN + lawS_y(gN))


def solve_lm(S, st, Y=None, maxit=3000, tol=1e-10):
    """Levenberg-Marquardt-damped Newton (Hessian + mu |diag|): a globalised Newton for the convex problem, used for
    the direct start M1' and the twins. Step accepted when the RMS scaled residual drops; mu adapts."""
    Y = S.guess() if Y is None else Y.copy()
    mu = 1.0
    def merit(Yv):
        R, sc, aux = S.residual(Yv, st)
        return float(np.sqrt(np.mean((R / sc) ** 2))), R, sc, aux
    m, R, sc, (kap, hN, Zm) = merit(Y)
    for it in range(maxit):
        err = float(np.max(np.abs(R) / sc))
        if err <= tol: break
        ab = S.jac(Y, st, kap, hN, Zm)
        ab2 = ab.copy()
        ab2[1] = ab[1] + mu * np.abs(ab[1]) * np.sign(ab[1])
        d = solve_banded((1, 1), ab2, -R)
        Yn = Y.copy(); Yn[1:] += d
        if np.all(np.abs(Yn[1:]) < 1) and np.all(np.isfinite(Yn)):
            mn, Rn, scn, auxn = merit(Yn)
            if np.isfinite(mn) and mn < m:
                Y, m, R, sc, (kap, hN, Zm) = Yn, mn, Rn, scn, auxn
                mu = max(mu * 0.3, 1e-12); continue
        mu = min(mu * 10, 1e12)
        if mu >= 1e12: break
    R, sc, (_, _, Zm) = S.residual(Y, st)
    Rs, scs, _ = S.residual(Y, st, strict=True)
    S.err = float(np.max(np.abs(R) / sc)); S.err_strict = float(np.max(np.abs(Rs) / scs))
    S.iters = it; S.Y = Y; S.Zmv = Zm
    return Y
