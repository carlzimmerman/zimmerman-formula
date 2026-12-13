"""QW4_FORMATION core kernels: split functional, BVP solver, witness arithmetic,
charge-label evolution engine. Lane qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION.
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Equations frozen in FROZEN_CRITERIA.md section 2 (sources: astra_63_push/THEORY.md,
astra_63_push/MOVING_CRITERIA.md premise H3, closure_2026_12_10/DJN1_dynamic_join/RESULT.md).
Phantom counted ONCE: W once in F, W' once in the shell acceleration.
"""
from __future__ import annotations

import math
import numpy as np
from scipy.linalg import solve_banded
from scipy.special import roots_legendre
from scipy.interpolate import make_interp_spline

STOP_ORDER = ["SHELL_CROSSING", "CENTRAL_FOCUSING", "SATURATION",
              "LOSS_OF_POSITIVITY", "ADMISSIBILITY_LOST", "NUMERIC_BREAKDOWN"]


# ---------------------------------------------------------------- basics
def W(p):
    """W(p) = -|p| - log(1-|p|), vectorized."""
    a = np.abs(np.asarray(p, dtype=float))
    return -a - np.log1p(-a)


def Wp(p):
    """W'(p) = p/(1-|p|)."""
    p = np.asarray(p, dtype=float)
    return p / (1.0 - np.abs(p))


def Wpp(p):
    """W''(p) = 1/(1-|p|)^2."""
    p = np.asarray(p, dtype=float)
    d = 1.0 - np.abs(p)
    return 1.0 / (d * d)


def lagrange_deriv_weights(xs, target_index):
    """Weights w with sum_j w_j f(x_j) ~= f'(x_{target_index}), exact for polys of
    degree <= len(xs)-1. Small-n generic implementation (n <= 4 used here)."""
    xs = np.asarray(xs, dtype=float)
    n = len(xs)
    t = xs[target_index]
    w = np.zeros(n)
    for i in range(n):
        wi = 0.0
        for k in range(n):
            if k == i:
                continue
            pr_num = 1.0
            for j in range(n):
                if j != i and j != k:
                    pr_num *= (t - xs[j])
            pr_den = 1.0
            for j in range(n):
                if j != i:
                    pr_den *= (xs[i] - xs[j])
            wi += pr_num / pr_den
        w[i] = wi
    return w


def geo_grid(x1, x2, n):
    """Bi-geometric grid: dense at both edges (boundary layers ~ 1/eta), joined at
    the geometric middle. Ascending. Replaces the sinh clustering named in
    FROZEN_CRITERIA section 5 (see DEPARTURES.md D4); clustering intent kept."""
    x1 = float(x1)
    x2 = float(x2)
    if x2 <= x1:
        raise ValueError("empty grid interval")
    xm = math.sqrt(x1 * x2)
    lo = math.log(xm / x1)
    tot = math.log(x2 / x1)
    nlo = int(round(n * lo / tot))
    nlo = max(8, min(n - 8, nlo))
    lo_pts = np.geomspace(x1, xm, nlo)
    hi_pts = np.geomspace(xm, x2, n - nlo + 1)[1:]
    return np.concatenate([lo_pts, hi_pts])


class GridFD:
    """Cached nonuniform second-order FD weights on a fixed grid.
    Interior first derivative (Lagrange, exact for quadratics):
        C'(x_i) = -hr/(hl(hl+hr)) C_{i-1} + (hr-hl)/(hl hr) C_i + hl/(hr(hl+hr)) C_{i+1}
    Interior second derivative:
        C''(x_i) = 2[hr C_{i-1} - (hl+hr) C_i + hl C_{i+1}] / (hl hr (hl+hr))
    Edge derivatives: 3-point one-sided Lagrange weights (2nd order)."""

    def __init__(self, x):
        self.x = np.asarray(x, dtype=float)
        N = len(self.x)
        if N < 8:
            raise ValueError("grid too small")
        hl = self.x[1:-1] - self.x[:-2]
        hr = self.x[2:] - self.x[1:-1]
        den = hl * hr * (hl + hr)
        # first derivative, Lagrange-exact for quadratics (verified uniform limit):
        #   C'(x_i) = -hr/(hl(hl+hr)) C_{i-1} + (hr-hl)/(hl hr) C_i + hl/(hr(hl+hr)) C_{i+1}
        self.c1_m = -hr / (hl * (hl + hr))
        self.c1_0 = (hr - hl) / (hl * hr)
        self.c1_p = hl / (hr * (hl + hr))
        # second derivative:
        #   C''(x_i) = 2[hr C_{i-1} - (hl+hr) C_i + hl C_{i+1}] / (hl hr (hl+hr))
        self.c2_m = 2.0 * hr / den
        self.c2_0 = -2.0 * (hl + hr) / den
        self.c2_p = 2.0 * hl / den
        self.xin = self.x[1:-1]
        self.w_first = lagrange_deriv_weights(self.x[:3], 0)
        self.w_last = lagrange_deriv_weights(self.x[-3:], 2)

    def d1(self, C):
        return (self.c1_m * C[:-2] + self.c1_0 * C[1:-1] + self.c1_p * C[2:])

    def d2(self, C):
        return (self.c2_m * C[:-2] + self.c2_0 * C[1:-1] + self.c2_p * C[2:])

    def d1_full(self, C):
        """First derivative at every node (edges one-sided)."""
        out = np.empty_like(np.asarray(C, dtype=float))
        out[1:-1] = self.d1(C)
        out[0] = self.w_first @ C[:3]
        out[-1] = self.w_last @ C[-3:]
        return out


# ---------------------------------------------------------------- split BVP
class SplitSolver:
    """Solve C_xx - 2 C_x/x = -eta^2 (Q-C)/(1-|p|), p=(Q-C)/x^2 on a grid with
    Dirichlet C(x_first)=0 (BC1, regular center) and Neumann C_x(x_last)=0 (BC2,
    no carrier flux through the outermost shell). Damped Newton plus homotopy
    continuation gamma: 0 -> 1 in ten steps from C = 0 (the unique solution of the
    gamma=0 linear problem under these BCs). Frozen in FROZEN_CRITERIA sections 5, 8."""

    def __init__(self, p_floor=1.0 - 1e-12, tol_rel=1e-9, it_cap=400):
        self.p_floor = p_floor
        self.tol_rel = tol_rel
        self.it_cap = it_cap

    def _pieces(self, C, Q, fd, eta2g):
        N = len(fd.x)
        u = Q - C
        p = u / fd.x ** 2
        denom = 1.0 - np.abs(p)
        if np.any(denom <= 0.0):
            return None
        R = np.empty(N)
        d1 = fd.d1(C)
        d2 = fd.d2(C)
        R[1:-1] = d2 - 2.0 * d1 / fd.xin + eta2g * u[1:-1] / denom[1:-1]
        R[0] = C[0]
        R[-1] = fd.w_last @ C[-3:]
        return R, p, denom

    def _jacobian_bands(self, C, Q, fd, eta2g):
        """Banded (l=u=2) Jacobian in solve_banded storage: A[i,j] -> ab[2+i-j, j]."""
        x = fd.x
        N = len(x)
        u = Q - C
        p = u / x ** 2
        denom = 1.0 - np.abs(p)
        src = -eta2g / (denom * denom)          # d/dC of eta2g*u/(1-|p|) at fixed Q
        dia = np.empty(N)
        lo = np.zeros(N - 1)                    # lo[j] = A[j+1, j]
        up = np.zeros(N - 1)                    # up[j] = A[j, j+1]
        dia[1:-1] = (fd.c2_0 - 2.0 * fd.c1_0 / fd.xin + src[1:-1])
        lo_int = fd.c2_m - 2.0 * fd.c1_m / fd.xin     # A[i, i-1], i = 1..N-2
        lo[:N - 2] = lo_int
        up[1:] = (fd.c2_p - 2.0 * fd.c1_p / fd.xin)   # A[i, i+1], i = 1..N-2
        up[0] = 0.0                                    # row 0 is pure Dirichlet
        lo[N - 2] = fd.w_last[1]                       # Neumann row contribution
        dia[0] = 1.0
        dia[-1] = fd.w_last[2]
        ab = np.zeros((5, N))
        ab[2, :] = dia
        ab[3, :N - 1] = lo
        ab[1, 1:] = up
        ab[4, N - 3] = fd.w_last[0]             # Neumann row reaches col N-3
        return ab

    def solve(self, x, Q, eta, C0=None, homotopy=True):
        """Returns dict(C, p, resid_inf, ok, iters, gamma_used, reason)."""
        x = np.asarray(x, dtype=float)
        Q = np.asarray(Q, dtype=float)
        fd = GridFD(x)
        eta2 = eta * eta
        scale = max(1.0, eta2 * float(np.max(np.abs(Q))))
        tol = self.tol_rel * scale
        C = np.zeros(len(x)) if C0 is None else np.asarray(C0, dtype=float).copy()
        gammas = [k / 10.0 for k in range(1, 11)] if homotopy else [1.0]
        per_gamma = max(4, self.it_cap // len(gammas))
        iters = 0
        n_g = len(gammas)
        for gi in range(n_g):
            g = gammas[gi]
            final = (gi == n_g - 1)
            eta2g = g * eta2
            converged = False
            for _ in range(per_gamma):
                iters += 1
                out = self._pieces(C, Q, fd, eta2g)
                if out is None:
                    return dict(C=C, p=None, resid_inf=np.inf, ok=False, iters=iters,
                                gamma_used=g, reason="denominator<=0")
                R, p, _ = out
                rnorm = float(np.max(np.abs(R)))
                if rnorm <= tol:
                    converged = True
                    if final:
                        return dict(C=C, p=p, resid_inf=rnorm, ok=True, iters=iters,
                                    gamma_used=g, reason="")
                    break  # intermediate gamma converged: advance the continuation
                ab = self._jacobian_bands(C, Q, fd, eta2g)
                try:
                    dC = solve_banded((2, 2), ab, -R)
                except Exception:
                    return dict(C=C, p=p, resid_inf=rnorm, ok=False, iters=iters,
                                gamma_used=g, reason="singular jacobian")
                if not np.all(np.isfinite(dC)):
                    return dict(C=C, p=p, resid_inf=rnorm, ok=False, iters=iters,
                                gamma_used=g, reason="nonfinite newton step")
                alpha = 1.0
                accepted = False
                for _ls in range(40):
                    Ct = C + alpha * dC
                    ut = Q - Ct
                    pt = ut / x ** 2
                    if np.all(np.abs(pt) < self.p_floor):
                        rt = self._pieces(Ct, Q, fd, eta2g)
                        if rt is not None and float(np.max(np.abs(rt[0]))) < rnorm:
                            C = Ct
                            accepted = True
                            break
                    alpha *= 0.5
                if not accepted:
                    return dict(C=C, p=p, resid_inf=rnorm, ok=False, iters=iters,
                                gamma_used=g, reason="line search stalled")
            if not converged and not final:
                return dict(C=C, p=p if out is not None else None, resid_inf=rnorm,
                            ok=False, iters=iters, gamma_used=g,
                            reason="continuation stalled at gamma=%s" % g)
        out = self._pieces(C, Q, fd, eta2)
        if out is None:
            return dict(C=C, p=None, resid_inf=np.inf, ok=False, iters=iters,
                        gamma_used=1.0, reason="denominator<=0 final")
        R, p, _ = out
        rn = float(np.max(np.abs(R)))
        return dict(C=C, p=p, resid_inf=rn, ok=(rn <= tol), iters=iters,
                    gamma_used=1.0, reason="cap")


# ---------------------------------------------------------------- manufactured solution (C1)
def manufactured_case(x1, x2, eta, npts):
    """C_e = 1 - cos(2 pi (x-x1)/Lx); Q_e constructed pointwise from the Euler
    equation: p = -h (1-|p|)/(eta^2 x^2) with h = C_e'' - 2 C_e'/x, fixed point to
    1e-16. BC-compatible: C_e(x1)=0 (Dirichlet), C_e'(x2)=0 (Neumann)."""
    Lx = x2 - x1
    c = 2.0 * math.pi / Lx
    x = np.linspace(x1, x2, npts)
    th = c * (x - x1)
    Ce = 1.0 - np.cos(th)
    Cep = c * np.sin(th)
    Cep2 = c * c * np.cos(th)
    h = Cep2 - 2.0 * Cep / x
    p = np.zeros_like(x)
    for _ in range(300):
        pn = -h * (1.0 - np.abs(p)) / (eta * eta * x * x)
        done = np.max(np.abs(pn - p)) < 1e-16
        p = pn
        if done:
            break
    assert np.all(np.abs(p) < 0.5), "manufactured p escaped the contractive regime"
    Qe = Ce + x * x * p
    return x, Ce, Qe


# ---------------------------------------------------------------- exact witness (C3)
def witness_exact_check():
    """Exact rational verification of the astra explicit witness
    (qwen_4_push/instructions_from_astra/02_EXPLICIT_WITNESS.md) against the record
    radial equation in s-form (MOVING_CRITERIA H3) and its stated identities.
    Polynomials in u = 1 - s with Fraction coefficients; residuals demanded ZERO.
    Returns list of (name, ok, detail)."""
    from fractions import Fraction as F
    res = []

    def padd(a, b):
        n = max(len(a), len(b))
        return [(a[i] if i < len(a) else F(0)) + (b[i] if i < len(b) else F(0))
                for i in range(n)]

    def pmul(a, s):
        return [ai * s for ai in a]

    def pu(a):                       # multiply by u
        return [F(0)] + list(a)

    def pder(a):                     # d/du
        return [a[i] * F(i) for i in range(1, len(a))]

    def is_zero(a):
        return all(ai == 0 for ai in a)

    b = F(200)
    xw = F(112)
    T = F(120)
    p = F(1, int(b * b) * int(xw * xw) + 1)          # 1/(b^2 x^2 + 1)
    q = T - 1 - F(3, 4) - xw * xw * p
    z = [F(0), F(0), F(-1), F(1, 4)]                 # z = -u^2 + u^3/4
    uz = pu(z)
    Cpoly = padd([q], pmul(uz, F(-1)))               # C = q - u z
    u2p = pmul([F(0), F(0), F(1)], xw * xw * p)      # x^2 u^2 p
    Qpoly = padd(Cpoly, u2p)                         # Q = C + x^2 u^2 p
    Cs = pmul(pder(Cpoly), F(-1))                    # C_s = -dC/du  (d/ds = -d/du)
    Css = pder(pder(Cpoly))                          # C_ss = d2C/du2
    div_ok = len(Cs) >= 2 and Cs[0] == 0
    Cs_over_u = Cs[1:] if div_ok else []
    term1 = padd(Css, pmul(Cs_over_u, F(2)))         # C_ss + 2 C_s / u
    coef = b * b * xw * xw * p / (1 - p)
    rhs = pmul([F(0), F(0), F(1)], coef)             # b^2 (Q-C)/(1-|p|) = b^2 x^2 u^2 p/(1-p)
    resid = padd(term1, rhs)
    res.append(("H3 radial equation identically zero (exact rationals)",
                div_ok and is_zero(resid),
                f"residual coeffs={[str(c) for c in resid]}; C_s/u divisible={div_ok}"))
    h_poly = [F(3), F(-1)]                           # h = 3 - u
    S_poly = pmul(h_poly, F(-1) / (b * b))           # S = -h/b^2
    res.append(("h + b^2 S = 0 identically",
                is_zero(padd(h_poly, pmul(S_poly, b * b))), "exact by construction, verified"))
    lhs = p / (1 - p)
    res.append(("p/(1-p) = 1/(b^2 x^2) exactly",
                lhs == F(1, int(b * b) * int(xw * xw)),
                f"lhs={float(lhs):.17e}, rhs={float(F(1, int(b*b)*int(xw*xw))):.17e}"))
    res.append(("|p| < 1", abs(p) < 1, f"p={float(p):.3e}"))
    res.append(("h >= 2 on the interval", (F(3) - F(1)) >= 2, "h(u=1)=2 minimum"))
    u0 = F(24, 25)
    z0 = -u0 * u0 + u0 ** 3 / 4
    C0 = q - u0 * z0
    res.append(("C > 0 at inner face u=24/25", C0 > 0, f"C={float(C0):.6f}"))
    z1 = -1 + F(1, 4)
    C1 = q - z1
    Q1 = C1 + xw * xw * p
    res.append(("Q(u=1) = T - 1 exactly", Q1 == T - 1, f"Q(1)={Q1}, T-1={T - 1}"))
    return res


# ---------------------------------------------------------------- second variation (C5)
def second_variation_matrices(x, pgrid, eta, quad_order=3):
    """Assemble (A, B) with the kinetic part int (k')^2/(eta^2 x^2) dx exact per
    cell and the mass part int W''(p) k^2 / x^2 dx by Gauss-Legendre per cell
    (order configurable; higher order avoids quadrature aliasing that can make a
    consistent mass matrix indefinite -- the continuum form is positive definite
    pointwise since W'' > 0). Dirichlet ends for k are removed by the caller."""
    x = np.asarray(x, dtype=float)
    N = len(x)
    A = np.zeros((N, N))
    B = np.zeros((N, N))
    xgl, wgl = roots_legendre(quad_order)   # scipy returns (nodes, weights)
    for i in range(N - 1):
        hl = x[i + 1] - x[i]
        coef = (1.0 / x[i] - 1.0 / x[i + 1]) / (eta * eta * hl * hl)
        A[i, i] += coef
        A[i + 1, i + 1] += coef
        A[i, i + 1] -= coef
        A[i + 1, i] -= coef
        for wgt, xi in zip(wgl, xgl):
            xc = x[i] + 0.5 * hl * (xi + 1.0)
            t = 0.5 * (xi + 1.0)
            ph0 = 1.0 - t
            ph1 = t
            pc = float(np.interp(xc, x, pgrid))
            wm = float(Wpp(np.array([pc]))[0]) / (xc * xc) * wgt * hl
            B[i, i] += wm * ph0 * ph0
            B[i, i + 1] += wm * ph0 * ph1
            B[i + 1, i] += wm * ph0 * ph1
            B[i + 1, i + 1] += wm * ph1 * ph1
    return A, B


def quad_form(k, A, B):
    return float(k @ A @ k + k @ B @ k)


# ---------------------------------------------------------------- evolution engine
class Engine:
    """Charge-label reduction engine (FROZEN_CRITERIA sections 5-7).

    Labels lambda_i carried by shells X_i with velocities V_i;
    accel = -(1+lambda)/X^2 + W'(p(X)) with p from the instantaneous split solve.
    Monitors (frozen order): SHELL_CROSSING, CENTRAL_FOCUSING, SATURATION,
    LOSS_OF_POSITIVITY, ADMISSIBILITY_LOST, NUMERIC_BREAKDOWN. Wall cap reported
    as a cap, never as admissibility loss. Experiment flags (cross_monitor,
    pos_gate_relaxed, plants) exist ONLY for the twin/control experiments; they
    never alter the unflagged acceleration path."""

    def __init__(self, lam_max, R0_x, family, eta0, footing, n_lambda=240, n_x=481,
                 muvar=False, wall_cap=600.0, step_cap=200000,
                 cross_monitor=True, pos_tol_rel=1e-10, pos_gate_relaxed=False,
                 plant_cross_step=None, plant_neg_step=None, seed=0):
        self.lam_max = float(lam_max)
        self.R0 = float(R0_x)
        self.family = family
        self.eta0 = float(eta0)
        self.footing = footing
        self.NL = int(n_lambda)
        self.NX = int(n_x)
        self.muvar = muvar
        self.tau_c = math.sqrt(self.R0 ** 3 / (1.0 + self.lam_max))
        self.dt_max = 0.05 * self.tau_c
        self.wall_cap = wall_cap
        self.step_cap = step_cap
        self.cross_monitor = cross_monitor
        self.pos_tol_rel = pos_tol_rel
        self.pos_gate_relaxed = pos_gate_relaxed
        self.plant_cross_step = plant_cross_step
        self.plant_neg_step = plant_neg_step
        self.rng = np.random.default_rng(seed)
        self.solver = SplitSolver()
        self.reset()

    def reset(self):
        NL, R0, lm = self.NL, self.R0, self.lam_max
        a = R0 / 2.0
        lam = lm * np.arange(1, NL + 1) / NL
        self.lam = lam
        self.dlam = lm / NL
        self.X = (a ** 3 + (R0 ** 3 - a ** 3) * lam / lm) ** (1.0 / 3.0)
        if self.family == "E1":
            lambdabar = lm / 2.0
            H = 0.9 * math.sqrt(2.0 * (1.0 + lambdabar) / R0 ** 3)
            self.V = H * self.X
        elif self.family == "E2":
            self.V = np.zeros(NL)
        else:
            raise ValueError(self.family)
        self.tau = 0.0
        self.dt = 0.002 * self.tau_c
        self.a_prev = None
        self.field = None
        self.C_warm = None
        self.x_grid_warm = None
        self.history = []
        self.snapshots = {}
        self.X_hist = []          # every step: (tau, X.copy()) when audit_every set
        self.X_out_hist = []
        self.V_out_hist = []
        self.stop = None
        self.steps = 0
        self.audit_every = 0
        self.wall0 = None
        self._accel_state()
        if self.stop is None:
            self.a_prev = self.a_next

    def eta_now(self):
        if not self.muvar:
            return self.eta0
        return self.eta0 * (1.0 + 0.3 * math.sin(0.5 * self.tau / self.tau_c))

    def mudot_now(self):
        if not self.muvar:
            return 0.0
        return self.eta0 * 0.3 * (0.5 / self.tau_c) * math.cos(0.5 * self.tau / self.tau_c)

    def _build_grid_Q(self):
        X = self.X
        order = np.argsort(X)
        Xs = X[order]
        lams = self.lam[order]
        x1, x2 = float(Xs[0]), float(Xs[-1])
        xg = geo_grid(max(x1, 1e-8), x2, self.NX)
        Q = np.interp(xg, Xs, lams)
        return xg, Q

    def _solve_split(self, xg, Q, eta):
        C0 = None
        if self.C_warm is not None and len(self.x_grid_warm) >= 3 and len(xg) >= 3:
            C0 = np.interp(xg, self.x_grid_warm, self.C_warm)
        out = self.solver.solve(xg, Q, eta, C0=C0, homotopy=(C0 is None))
        if not out["ok"] and C0 is not None:
            out = self.solver.solve(xg, Q, eta, C0=None, homotopy=True)
        return out

    def _stop(self, fired, chosen=None):
        cond = chosen if chosen is not None else min((c for c in STOP_ORDER if c in fired),
                                                     key=STOP_ORDER.index)
        self.stop = dict(condition=cond, tau=self.tau, step=self.steps, details=fired,
                         X_min=float(np.min(self.X)),
                         pmax=(self.field["pmax"] if self.field else None))

    def _accel_state(self):
        """Field computation + monitors at the current positions. Sets self.a_next
        and self.field, or self.stop."""
        X, V, lam = self.X, self.V, self.lam
        fired = {}
        if not np.all(np.isfinite(X)) or not np.all(np.isfinite(V)):
            fired["NUMERIC_BREAKDOWN"] = "nonfinite state"
            self._stop(fired)
            return
        diffs = np.diff(X)
        if self.cross_monitor and np.any(diffs <= 0.0):
            k = int(np.argmin(diffs))
            fired["SHELL_CROSSING"] = (f"pair {k},{k+1}: dX={diffs[k]:.6e} <= 0 "
                                       f"at X={X[k]:.6f}")
        xmin = float(np.min(X))
        if xmin < 0.05:
            fired["CENTRAL_FOCUSING"] = f"X_min={xmin:.6f} < 0.05"
        if fired:
            self._stop(fired)
            return
        # plant: manual adjacent inversion (V2 control/twin experiment)
        if self.plant_cross_step is not None and self.steps == self.plant_cross_step:
            k = 0
            self.X[k], self.X[k + 1] = self.X[k + 1], self.X[k]
            X = self.X
            dk = float(X[k + 1] - X[k])
            if self.cross_monitor:
                fired["SHELL_CROSSING"] = (f"PLANTED inversion pair {k},{k+1}: "
                                           f"dX={dk:.6e} at step {self.steps}")
                self._stop(fired)
                return
        xg, Q = self._build_grid_Q()
        eta = self.eta_now()
        sol = self._solve_split(xg, Q, eta)
        if sol["p"] is None or not sol["ok"]:
            fired["ADMISSIBILITY_LOST"] = (f"solver reason={sol.get('reason', '')}, "
                                           f"resid={sol['resid_inf']:.3e}, "
                                           f"gamma={sol.get('gamma_used')}")
            self._stop(fired)
            return
        C, p = sol["C"], sol["p"]
        if self.plant_neg_step is not None and self.steps == self.plant_neg_step:
            # Plant a negative carrier slope DECISIVELY beyond the frozen tolerance
            # while keeping |p| safely under the saturation gate: subtract
            # dC_k = Amp * seg_k * x_k^2 so that dp_k = +Amp * seg_k exactly.
            # Amp chosen from the current pmax margin (0.95 ceiling < 0.995 gate).
            n = len(C)
            i0, i1 = int(0.3 * n), int(0.7 * n)
            seg = np.linspace(0.0, 1.0, i1 - i0)
            pmax_pre = float(np.max(np.abs(p)))
            amp = 0.5 * max(0.0, 0.95 - pmax_pre)
            C = C.copy()
            C[i0:i1] -= amp * seg * xg[i0:i1] ** 2
            p = (Q - C) / xg ** 2          # self-consistent planted state
        pmax = float(np.max(np.abs(p)))
        if pmax >= 0.995:
            fired["SATURATION"] = f"max|p|={pmax:.8f} >= 0.995"
        dC = np.diff(C)
        cslope_min = float(np.min(dC))
        tol_pos = self.pos_tol_rel * max(1.0, float(np.max(np.abs(C))))
        planted_neg = (self.plant_neg_step is not None
                       and self.steps == self.plant_neg_step)
        if cslope_min < -tol_pos and not self.pos_gate_relaxed:
            fired["LOSS_OF_POSITIVITY"] = (
                f"min dC={cslope_min:.6e} < -{tol_pos:.3e}"
                + (" [PLANTED]" if planted_neg else ""))
        if not np.all(np.isfinite(C)) or not np.all(np.isfinite(p)):
            fired["NUMERIC_BREAKDOWN"] = "nonfinite split output"
        if fired:
            self._stop(fired)
            return
        fd = GridFD(xg)
        Cx_nodes = fd.d1_full(C)
        # ---- energy bookkeeping IN THE LABEL FRAME (fixed material discretization;
        # nodes ride the shells, so no quadrature jitter from regenerating the
        # solver grid each step). Phantom counted once: W once, W' once.
        # C, Cx mapped to shells by cubic splines (instrument upgrade D5); p kept
        # linear (|p| has a kink at p=0). F uses trapezoid weights on (L Xl) dl.
        def _cubic_or_linear(f_nodes, xs_target):
            if len(xg) >= 4:
                try:
                    sp = make_interp_spline(xg, f_nodes, k=3)
                    return sp(xs_target)
                except Exception:
                    pass
            return np.interp(xs_target, xg, f_nodes)

        C_shell = _cubic_or_linear(C, X)
        Cx_shell = _cubic_or_linear(Cx_nodes, X)
        p_shell = np.interp(X, xg, p)
        acc = -(1.0 + lam) / X ** 2 + Wp(p_shell)
        dlam = self.dlam
        Xl = np.empty_like(X)                      # dX/dlambda, 2nd order
        Xl[1:-1] = (X[2:] - X[:-2]) / (2.0 * dlam)
        Xl[0] = (-3.0 * X[0] + 4.0 * X[1] - X[2]) / (2.0 * dlam)
        Xl[-1] = (3.0 * X[-1] - 4.0 * X[-2] + X[-3]) / (2.0 * dlam)
        kin_dens = Cx_shell * Cx_shell / (2.0 * eta * eta * X * X)
        pot_dens = X * X * W(p_shell)
        wgt = np.full(len(X), dlam)
        wgt[0] *= 0.5
        wgt[-1] *= 0.5                             # trapezoid on the label grid
        cellw = Xl * wgt                           # dx carried by each label cell
        kin = float(np.sum(kin_dens * cellw))
        pot = float(np.sum(pot_dens * cellw))
        dmfd = float(-np.sum(Cx_shell * Cx_shell / (eta ** 3 * X * X) * cellw))
        # boundary Lagrangian DENSITIES at the material edges (no cell weight);
        # eshell/wrate are NOT computed here -- they need the post-kick velocities
        # and are booked at one consistent state level in step_once.
        L1 = Cx_shell[0] ** 2 / (2.0 * eta * eta * X[0] ** 2) + X[0] ** 2 * W(p_shell[0])
        L2 = Cx_shell[-1] ** 2 / (2.0 * eta * eta * X[-1] ** 2) + X[-1] ** 2 * W(p_shell[-1])
        self.field = dict(xg=xg, Q=Q, C=C, p=p, kin=kin, pot=pot,
                          dmfd=dmfd, mudot=self.mudot_now(), eta=eta, L1=L1, L2=L2,
                          psh=p_shell.copy(), Vsh=V.copy(),
                          cslope_min=cslope_min, pmax=pmax, resid=sol["resid_inf"],
                          iters=sol["iters"])
        self.C_warm = C
        self.x_grid_warm = xg
        self.a_next = acc

    def step_once(self):
        import time as _t
        if self.stop is not None:
            return self.stop
        if self.wall0 is None:
            self.wall0 = _t.monotonic()
        el = _t.monotonic() - self.wall0
        if el > self.wall_cap:
            self.stop = dict(condition="WALLCAP", tau=self.tau, step=self.steps,
                             details={"wall_s": el}, X_min=float(np.min(self.X)),
                             pmax=None)
            return self.stop
        if self.steps >= self.step_cap:
            self.stop = dict(condition="STEPCAP", tau=self.tau, step=self.steps,
                             details={}, X_min=float(np.min(self.X)), pmax=None)
            return self.stop
        dt = self.dt
        self.X = self.X + self.V * dt + 0.5 * self.a_prev * dt * dt
        self._accel_state()
        if self.stop is not None:
            return self.stop
        an = self.a_next
        self.V = self.V + 0.5 * (self.a_prev + an) * dt
        self.a_prev = an
        self.tau += dt
        self.steps += 1
        # ---- energy bookkeeping at ONE consistent state level: (X_{n+1}, V_{n+1}),
        # fields solved at X_{n+1}. Phantom counted once.
        f = self.field
        V, X, lam = self.V, self.X, self.lam
        eshell = float(np.sum(0.5 * V * V - (1.0 + lam) / X)) * self.dlam
        wrate = f["L2"] * float(V[-1]) - f["L1"] * float(V[0])
        self.history.append(dict(
            tau=self.tau, kin=f["kin"], pot=f["pot"], eshell=eshell,
            wrate=wrate, dmfd=f["dmfd"], mudot=f["mudot"], eta=f["eta"],
            X_min=float(np.min(X)), pmax=f["pmax"], cslope_min=f["cslope_min"],
            resid=f["resid"], iters=f["iters"],
            psh=f["psh"].copy(), Vsh=f["Vsh"].copy()))
        io = int(np.argmax(self.X))
        self.X_out_hist.append(float(self.X[io]))
        self.V_out_hist.append(float(self.V[io]))
        if self.audit_every and self.steps % self.audit_every == 0:
            self.X_hist.append((self.tau, self.X.copy()))
        # dt adaptation (frozen rules)
        dV = np.abs(np.diff(self.V))
        sp = np.diff(self.X)
        health_sp = float(np.min(sp / (dV + 0.1))) if len(sp) else np.inf
        health_X = float(np.min(self.X / (np.abs(self.V) + 0.1)))
        if health_sp > 20.0 * dt and health_X > 20.0 * dt:
            self.dt = min(dt * 1.3, self.dt_max)
        else:
            self.dt = max(dt * 0.5, 1e-8)
        return None

    def run(self, tau_end=None, snapshot_taus=()):
        import time as _t
        if self.wall0 is None:
            self.wall0 = _t.monotonic()
        snap_keys = sorted(float(t) for t in snapshot_taus)
        si = 0
        while self.stop is None:
            if tau_end is not None and self.tau >= tau_end:
                break
            self.step_once()
            while si < len(snap_keys) and self.tau >= snap_keys[si]:
                self.snapshots[snap_keys[si]] = (self.X.copy(), self.V.copy())
                si += 1
        while si < len(snap_keys):
            # snapshots are recorded ONLY when the run actually reaches the target
            # tau; an early stop must not fabricate later states (C6 honesty gate)
            break
        self.wall_s = _t.monotonic() - self.wall0
        return self.stop

    def turn_info(self):
        """Outer-shell turnaround analog: first sign change of V_out from + to -."""
        Vo = np.asarray(self.V_out_hist)
        Xo = np.asarray(self.X_out_hist)
        if len(Vo) < 3:
            return None
        for i in range(1, len(Vo)):
            if Vo[i - 1] > 0.0 >= Vo[i]:
                return dict(tau=self.history[i - 1]["tau"], X_turn=float(Xo[i - 1]))
        return None


# ---------------------------------------------------------------- offline energy recomputation
def energy_series(history, phantom_double=False, work_off=False, mu_work_off=False):
    """Recompute E_total(tau) = F + E_shell - W_work from stored per-step scalars.
    Variants exist ONLY for the twin/control experiments (K-E3, K-E2nec); the
    default is the frozen identity with the phantom counted once. The engine's
    acceleration path ignores all variants, so variant runs share the trajectory."""
    if not history:
        return np.array([]), np.array([])
    tau = np.array([h["tau"] for h in history])
    kin = np.array([h["kin"] for h in history])
    pot = np.array([h["pot"] for h in history])
    if phantom_double:
        pot = 2.0 * pot
    F = kin + pot
    esh = np.array([h["eshell"] for h in history])
    wr = np.array([h["wrate"] for h in history])
    mu_term = np.array([h["dmfd"] * h["mudot"] for h in history])
    work = wr + mu_term
    if work_off:
        work = np.zeros_like(work)
    elif mu_work_off:
        work = wr.copy()
    Wacc = np.zeros_like(tau)
    if len(tau) > 1:
        dts = np.diff(tau)
        Wacc[1:] = np.cumsum(0.5 * (work[1:] + work[:-1]) * dts)
    return tau, F + esh - Wacc

# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.
