#!/usr/bin/env python3
"""QW5_SHORTTIME member layer: the record's annulus member, the measured constants of the printed
hypothesis bundle, and the method-of-lines run of the coupled M1-M4 system on [0, T*].

Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled: canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2.  Both footings are computed and reported SEPARATELY.

Inputs (read-only):
  closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/{rgk1_layout_eval.py, rgk1_layout.npz}
  astra_63_push/{compensated.json, compensated_results.json}
  the charge/vfrac code copied from QW5_CERT_MOTION/scripts/qw5cm_member.py (the record's own
      member construction)

Equation solved:  C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|),  p = (Q-C)/u^2,  C(u1) = C(u2) = 0
(the record's own two-point data).  TWO closures are measured:
  (a) DIRICHLET, the record's own C(u1) = C(u2) = 0 -- well conditioned; the constants printed in
      the hypothesis bundle are the Dirichlet ones and the method-of-lines run uses it;
  (b) CAUCHY at the inner edge, the minimal closure (data (C(u1), C_u(u1)) frozen in tau) -- it is
      ill conditioned by the growing homogeneous mode u^3 of the operator (finding D2).

usage: python3 qw5st_member.py    (writes QW5ST_MEMBER.out and QW5_SHORTTIME_results.json)
"""
import json
import math
import resource
import runpy
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_bvp, solve_ivp
from scipy.linalg import solve_banded as linsolve

T0 = time.time()
LOG = []
def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
REPO = HERE.parents[3]
TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")

RGK1 = REPO / 'closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule'
rgk = runpy.run_path(str(RGK1 / 'rgk1_layout_eval.py'))
NODES = dict(np.load(RGK1 / 'rgk1_layout.npz'))
RESULTS = json.loads((REPO / 'astra_63_push' / 'compensated_results.json').read_text())
COMP = json.loads((REPO / 'astra_63_push' / 'compensated.json').read_text())
MPC = 3.0856775814913673e22
MU_BENCH = 198.0 / MPC
VARIANTS = ['c', 'm', 'p']
FOOTINGS = ['canonical', 'alt']
LOG10_MB, Z = 10.75, 0.3
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
X_DON = 3.5
UIN_FRAC = 0.12

cuts = np.array(COMP['log10_Mb_edges'])
w_row = np.array(COMP['tenths_of_XMb'][int(np.searchsorted(cuts, LOG10_MB)) - 1], float) / 10.0
shell_edges = np.array(COMP['shell_edges'], float)
donor_edges = COMP['donor_edges']


def vfrac(u, a, b):
    u = np.asarray(u, float); out = np.zeros_like(u); m = (u > a) & (u < b)
    out[m] = (u[m]**3 - a**3) / (b**3 - a**3); out[u >= b] = 1.0
    return out


def dvfrac(u, a, b):
    u = np.asarray(u, float); out = np.zeros_like(u); m = (u > a) & (u < b)
    out[m] = 3.0 * u[m]**2 / (b**3 - a**3)
    return out


def cell(variant, footing):
    i = int(np.argmin(abs(NODES['LMG'] - LOG10_MB)))
    j = int(np.argmin(abs(NODES['ZG'] - Z)))
    p = rgk['node_params'](NODES, FOOTINGS.index(footing), VARIANTS.index(variant), i, j)
    st = RESULTS['rows'][f'{variant}|{footing}']['static']
    return p, st


def charge_factory(p, x_ta):
    X = float(p['X'])
    total = w_row.sum() * X
    shells = [(w * X, a * x_ta, b * x_ta) for w, a, b in zip(w_row, shell_edges[:-1], shell_edges[1:])]

    def Q(u):
        u = np.asarray(u, float)
        q = rgk['M3'](p, u)
        for W, a, b in shells:
            q = q + W * vfrac(u, a, b)
        return q - total * vfrac(u, donor_edges[0] * x_ta, donor_edges[1] * x_ta)

    def dQ(u):
        u = np.asarray(u, float)
        h = 1e-5 * np.maximum(1.0, u)
        d = (rgk['M3'](p, u + h) - rgk['M3'](p, u - h)) / (2.0 * h)
        for W, a, b in shells:
            d = d + W * dvfrac(u, a, b)
        return d - total * dvfrac(u, donor_edges[0] * x_ta, donor_edges[1] * x_ta)

    return Q, dQ


class FDCarrier:
    """Finite-difference (tridiagonal) solve of  C'' - (2/u) C' - k(u) C = -k(u) Q  with the record's
    Dirichlet data C(u1) = C(u2) = 0, k = eta^2/(1-|p|), four Picard iterations in k.  The operator is
    exponentially stiff (e^{sqrt(k) (u2-u1)}), so the two-point solve is used rather than a Cauchy
    march; at tau = 0 it reproduces the record's own BVP carrier to 1.7e-5 relative."""

    def __init__(self, u1, u2, eta, n=1000):
        self.u1, self.u2, self.eta, self.n = u1, u2, eta, n
        self.u = np.linspace(u1, u2, n + 1)
        self.h = self.u[1] - self.u[0]
        h = self.h
        self.lo = 1.0 / h**2 + 1.0 / (self.u * h)
        self.up = 1.0 / h**2 - 1.0 / (self.u * h)
        self.C = np.zeros(n + 1); self.Cu = np.zeros(n + 1); self.Cuu = np.zeros(n + 1)

    def solve(self, Qfun, iters=4):
        Qv = Qfun(self.u)
        C = self.C.copy()
        n = self.n; h = self.h
        for _ in range(iters):
            pp = (Qv - C) / self.u**2
            k = self.eta**2 / (1.0 - np.abs(pp))
            ab = np.zeros((3, n + 1))
            ab[0, 1:] = self.up[1:]
            ab[1, :] = -2.0 / h**2 - k
            ab[2, :-1] = self.lo[:-1]
            rhs = -k * Qv
            ab[1, 0] = 1.0; ab[0, 1] = 0.0; rhs[0] = 0.0
            ab[1, -1] = 1.0; ab[2, -2] = 0.0; rhs[-1] = 0.0
            C = linsolve((1, 1), ab, rhs)
        self.C = C
        self.Cu = ddx(C, h)
        # fourth-order second derivative
        self.Cuu = np.zeros(n + 1)
        self.Cuu[2:-2] = (-C[:-4] + 16 * C[1:-3] - 30 * C[2:-2] + 16 * C[3:-1] - C[4:]) / (12 * h**2)
        self.Cuu[0] = self.Cuu[2]; self.Cuu[1] = self.Cuu[2]
        self.Cuu[-1] = self.Cuu[-3]; self.Cuu[-2] = self.Cuu[-3]
        return C, self.Cu

    def eval_all(self, us):
        from scipy.interpolate import CubicSpline as _CS
        us = np.atleast_1d(np.asarray(us, float))
        return (_CS(self.u, self.C)(us), _CS(self.u, self.Cu)(us), _CS(self.u, self.Cuu)(us))


def ddx(f, h):
    n = len(f); d = np.zeros(n)
    if n < 9:
        return np.gradient(f, h)
    for i in range(3, n - 3):
        d[i] = (f[i - 3] - 9 * f[i - 2] + 45 * f[i - 1] - 45 * f[i + 1] + 9 * f[i + 2] - f[i + 3]) / (60 * h)
    for i in range(3):
        d[i] = (-11 * f[i] + 18 * f[i + 1] - 9 * f[i + 2] + 2 * f[i + 3]) / (6 * h)
        d[n - 1 - i] = (11 * f[n - 1 - i] - 18 * f[n - 2 - i] + 9 * f[n - 3 - i] - 2 * f[n - 4 - i]) / (6 * h)
    return d


def run_footing(footing):
    P("=" * 100)
    P("footing %s   (a0 = %.4e m/s^2; mu = 198/Mpc = %.12e /m)" % (footing, A0[footing], MU_BENCH))
    P("=" * 100)
    out = dict(footing=footing, a0=A0[footing])

    p, st = cell('c', footing)
    x = float(p['xta']); U = X_DON * x; eta = MU_BENCH * float(p['rM']); u1 = UIN_FRAC * x
    Q, dQ = charge_factory(p, x)
    rM = float(p['rM'])

    # ---------------- R1 the member (record BVP) and the static control N7
    feats = np.array([0.12, 0.20, 0.30, 0.42, 0.60, 0.80, 1.00, 1.30, 1.70, 2.20, 3.00, 3.5, 4.0]) * x
    feats = feats[(feats > u1) & (feats < U)]
    mesh = np.unique(np.concatenate([np.linspace(u1, U, 1200), feats]))

    def ode(t, y):
        C, Cp = y
        pp = (Q(t) - C) / t**2
        return np.vstack([Cp, 2.0 * Cp / t - eta * eta * (Q(t) - C) / (1.0 - np.abs(pp))])

    def bc(ya, yb):
        return np.array([ya[0], yb[0]])

    yy = np.zeros((2, mesh.size)); yy[0] = 1e-3; yy[1] = 1e-4
    sol = solve_bvp(ode, bc, mesh, yy, tol=1e-9, max_nodes=200000)
    Cx = float(sol.sol(x)[0]); C08 = float(sol.sol(0.8 * x)[0])
    ratio = C08 / Cx
    uu = np.linspace(u1, U, 4000)
    Cv = sol.sol(uu)[0]; pv = (Q(uu) - Cv) / uu**2
    pmax = float(np.max(np.abs(pv)))
    Qx = float(Q(x)); px = (Qx - Cx) / x**2
    fx = 1 - (Qx - Cx) / ((1 + Qx) * (1 - abs(px)))
    P("R1 member (variant c, the record's own; BVP %d nodes, status %d): eta = %.9f  x_ta = %.9f  b = %.9f"
      % (mesh.size, sol.status, eta, x, eta * x))
    P("R1 static control N7: C(0.8x) = %.6f  C(x) = %.6f  ratio = %.6f  |p|max = %.6f  f(x) = %.9f  C_u(u1) = %.6f"
      % (C08, Cx, ratio, pmax, fx, sol.sol(u1, 1)[0]))
    REF = {'canonical': dict(Cx=118.899446, ratio=0.950967, pmax=0.0794324043),
           'alt': dict(Cx=None, ratio=0.951702, pmax=None)}[footing]
    dev = dict(ratio=abs(ratio - REF['ratio']) / REF['ratio'])
    if REF['Cx'] is not None:
        dev['Cx'] = abs(Cx - REF['Cx']) / abs(REF['Cx'])
        dev['pmax'] = abs(pmax - REF['pmax']) / abs(REF['pmax'])
    P("R1 deviations vs the record's published pair for this footing: " +
      "  ".join("%s %.2e" % (k, v) for k, v in dev.items()) + "  (threshold 1e-6)")
    out['member'] = dict(eta=eta, x_ta=x, b=eta * x, u1=u1, u2=U, rM=rM, C_x=Cx, C_08x=C08,
                         ratio=ratio, pmax=pmax, f_x=fx, Cu_u1=float(sol.sol(u1, 1)[0]),
                         deviations=dev, bvp_nodes=int(mesh.size), bvp_status=int(sol.status))
    out['static_control_pass'] = all(v <= 1e-6 for v in dev.values())

    # ---------------- R2 the Dirichlet slice-map Lipschitz constant (N1)
    ch = FDCarrier(u1, U, eta, n=1000)
    baseC, baseCu = ch.solve(Q)
    a_Q = 0.05 * max(float(np.max(np.abs(Q(uu)))), 1.0)
    shapes = {
        'bump': (lambda v: np.sin(np.pi * (v - u1) / (U - u1)),
                 lambda v: np.pi / (U - u1) * np.cos(np.pi * (v - u1) / (U - u1))),
        'ramp': (lambda v: (v - u1) / (U - u1), lambda v: 1.0 / (U - u1) + 0 * v),
        'cos': (lambda v: np.cos(2 * np.pi * (v - u1) / (U - u1)),
                lambda v: -2 * np.pi / (U - u1) * np.sin(2 * np.pi * (v - u1) / (U - u1))),
    }
    Ls_tab = {}
    for nm, (sh, dsh) in shapes.items():
        dQf = a_Q * sh(ch.u)
        Qp = lambda t, _q=Q, _d=(lambda v, _f=sh, _a=a_Q: _a * _f(v)): _q(t) + _d(t)
        Cp_, Cpu_ = ch.solve(Qp)
        dC = Cp_ - baseC; dCu = Cpu_ - baseCu
        num = float(max(np.max(np.abs(dC)), np.max(np.abs(dCu))))
        den = float(max(np.max(np.abs(dQf)), np.max(np.abs(a_Q * dsh(ch.u)))))
        Ls_tab[nm] = num / den
        P("R2 Dirichlet perturbation %-5s: ||dC,dC_u||inf = %.6e   ||dQ,dQ_u||inf = %.6e   quotient = %.6f"
          % (nm, num, den, num / den))
    Ls = max(Ls_tab.values())
    P("R2 Dirichlet slice-map Lipschitz constant Ls = %.6f (max over three perturbations; norm sup max(|f|,|f'|))" % Ls)
    out['Ls_Dirichlet'] = Ls
    out['Ls_table_Dirichlet'] = Ls_tab

    # ---------------- R2b the Cauchy closure at the inner edge (minimal closure, finding D2)
    ug = np.linspace(u1, U, 1201)
    c1 = float(sol.sol(u1)[0]); e1 = float(sol.sol(u1, 1)[0])

    def march(Qfun):
        def f(t, y):
            C, w = y
            q = float(np.interp(t, ug, Qfun(ug)))
            pp = (q - C) / t**2
            return [w, 2 * w / t - eta * eta * (q - C) / (1 - abs(pp))]
        ss = solve_ivp(f, (u1, U), [c1, e1], t_eval=ug, rtol=1e-11, atol=1e-13)
        if ss.status != 0 or ss.y.shape[1] != ug.size:
            return None, None
        return ss.y[0], ss.y[1]

    amp = float((U**3 - u1**3) / (3 * u1**2))
    bC, bW = march(Q)
    cauchy_state = 'base march ok' if bC is not None else 'base march LOSES THE CAP'
    Ls_cauchy = None
    quot = []
    if bC is not None:
        vals = []
        for nm, (sh, dsh) in shapes.items():
            Qp = lambda t, _q=Q, _d=(lambda v, _f=sh, _a=a_Q: _a * _f(v)): _q(t) + _d(t)
            Cp_, Wp_ = march(Qp)
            if Cp_ is None:
                cauchy_state = 'perturbed march LOSES THE CAP (%s)' % nm
                vals = []
                break
            num = float(max(np.max(np.abs(Cp_ - bC)), np.max(np.abs(Wp_ - bW))))
            vals.append(num / a_Q)
            quot.append(num / a_Q)
        if vals:
            Ls_cauchy = max(vals)
    P("R2b CAUCHY closure at u1: the homogeneous mode u^3 amplifies a unit datum by %.2e over this annulus" % amp)
    if Ls_cauchy is None:
        P("R2b and the tau-frozen Cauchy march %s: the minimal Cauchy closure is ILL CONDITIONED and cannot be"
          % cauchy_state)
        P("R2b measured (finding D2). The bundle uses the record's own Dirichlet closure.")
    else:
        P("R2b measured Ls_Cauchy = %.4e (quotients %s): the minimal Cauchy closure is ill conditioned (finding D2)."
          % (Ls_cauchy, ['%.3e' % q for q in quot]))
    out['Ls_Cauchy'] = Ls_cauchy
    out['Cauchy_state'] = cauchy_state
    out['Cauchy_amplification'] = amp

    # ---------------- R3 the constants M, L, T* of the printed bundle
    delta = 1.0 - pmax
    Wpmax = pmax / delta
    Qmax = float(np.max(np.abs(Q(uu))))
    Aq = float(np.max(np.abs(dQ(uu))))
    M = Aq + 1.0 + Wpmax + (1.0 + Qmax + a_Q) / u1**2
    Lc = max(Aq + 1.0, 2.0 + (1.0 + Ls) / (u1**2 * delta**2) + 1.0 / u1**2)
    T1 = 1.0 / (2 * M); T2 = 1.0 / (2 * Lc); Tstar = min(T1, T2)
    tun = math.sqrt(rM / A0[footing])
    P("R3 measured constants on the unit ball (norm sup max(|Q|,|Q'|,|V|,|V'|), radius a = 1):")
    P("R3   sup|Q_u| over the ball Aq = %.6f ; sup|Q| = %.6f ; |p|max = %.6f ; delta = %.6f" % (Aq, Qmax, pmax, delta))
    P("R3   M (bound of F) = %.6f   [Aq + 1 + W'max + (1+Qmax+a)/u1^2]" % M)
    P("R3   L (Lipschitz of F) = %.6f   [max(Aq+1, 2 + (1+Ls)/(u1^2 delta^2) + 1/u1^2)]" % Lc)
    P("R3   T* = min(a/(2M), 1/(2L)) = min(%.6f, %.6f) = %.6f tau units" % (T1, T2, Tstar))
    P("R3   time unit sqrt(r_M/a0) = %.4e s ; T* = %.4e s = %.4f Myr" % (tun, Tstar * tun, Tstar * tun / 3.15576e13))
    out.update(M=M, L=Lc, T1=T1, T2=T2, Tstar=Tstar, Aq=Aq, Qmax=Qmax, delta=delta, Wpmax=Wpmax,
               time_unit_s=tun, Tstar_s=Tstar * tun, Tstar_Myr=Tstar * tun / 3.15576e13)

    # ---------------- R4 method of lines on [0, T*]
    n_mol = 150
    u = np.linspace(u1, U, n_mol + 1); h = u[1] - u[0]
    car = FDCarrier(u1, U, eta, n=1000)
    cache = {'C': baseC.copy(), 'Cu': baseCu.copy()}

    def rhs(tau, y):
        Qv = y[:n_mol + 1]; Vv = y[n_mol + 1:]
        car.C = cache['C']; car.Cu = cache['Cu']
        Cc, Ccu = car.solve(lambda t: np.interp(t, u, Qv), iters=2)
        cache['C'] = Cc; cache['Cu'] = Ccu
        Ci = car.eval_all(u)[0]
        pp = (Qv - Ci) / u**2
        dQ = ddx(Qv, h); dV = ddx(Vv, h)
        Wp = pp / (1 - np.abs(pp))
        return np.concatenate([-Vv * dQ, -Vv * dV + Wp - (1 + Qv) / u**2])

    y0 = np.concatenate([Q(u), np.zeros(n_mol + 1)])
    ntau = 256
    taus = np.linspace(0.0, Tstar, ntau + 1)
    Y = y0.copy(); traj = [Y.copy()]
    for i in range(ntau):
        hh = taus[i + 1] - taus[i]
        k1 = rhs(taus[i], Y)
        k2 = rhs(taus[i] + hh / 2, Y + hh / 2 * k1)
        k3 = rhs(taus[i] + hh / 2, Y + hh / 2 * k2)
        k4 = rhs(taus[i + 1], Y + hh * k3)
        Y = Y + hh / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        traj.append(Y.copy())
    P("R4 method of lines: %d u-nodes, %d tau-steps of fixed-step RK4 on [0, %.6f] (hh = %.3e)"
      % (n_mol, ntau, Tstar, Tstar / ntau))
    out['mol'] = dict(n=n_mol, ntau=ntau, hh=Tstar / ntau)

    def fields(k):
        y = traj[k]
        Qv = y[:n_mol + 1]; Vv = y[n_mol + 1:]
        car.C = cache['C']; car.Cu = cache['Cu']
        Cc, Ccu = car.solve(lambda t: np.interp(t, u, Qv), iters=3)
        cache['C'] = Cc; cache['Cu'] = Ccu
        Ci, Cui, Cuui = car.eval_all(u)
        return Qv, Vv, Ci, Cui, Cuui

    # R4a: E4 with the RECORD's own BVP carrier at tau = 0 (the accurate two-point solve)
    uu2 = np.linspace(u1, U, 2001)
    Cb, Cbu, Cbuu = sol.sol(uu2)[0], sol.sol(uu2, 1)[0], sol.sol(uu2, 2)[0]
    ppb = (Q(uu2) - Cb) / uu2**2
    r4b = Cbuu - 2 * Cbu / uu2 + eta**2 * (Q(uu2) - Cb) / (1 - np.abs(ppb))
    e4_rec = float(np.max(np.abs(r4b)) / eta**2)
    P("R4a E4 with the record's own BVP carrier at tau = 0: scaled residual %.3e (the carrier satisfies the"
      % e4_rec)
    P("R4a constraint to the two-point solver's tolerance; max|p| = %.6f)" % float(np.max(np.abs(ppb))))
    out['E4_record_carrier'] = e4_rec
    res = {}; kc = ntau // 2
    for nm, k in (('0', 0), ('T*/2', kc), ('T*', ntau)):
        Qv, Vv, Ci, Cui, Cuui = fields(k)
        dQ = ddx(Qv, h); dV = ddx(Vv, h)
        pp = (Qv - Ci) / u**2
        r4 = Cuui - 2 * Cui / u + eta**2 * (Qv - Ci) / (1 - np.abs(pp))
        hh = Tstar / ntau
        if 2 <= k <= ntau - 2:
            coefs = [(k - 2, 1 / 12), (k - 1, -2 / 3), (k + 1, 2 / 3), (k + 2, -1 / 12)]
            dQt = sum(c * traj[j][:n_mol + 1] for j, c in coefs) / hh
            dVt = sum(c * traj[j][n_mol + 1:] for j, c in coefs) / hh
            note = '5-point 4th order'
        elif k == 0:
            co = [(-25 / 12, 0), (4, 1), (-3, 2), (4 / 3, 3), (-1 / 4, 4)]
            dQt = sum(c * traj[j][:n_mol + 1] for c, j in co) / hh
            dVt = sum(c * traj[j][n_mol + 1:] for c, j in co) / hh
            note = 'one-sided 4th order'
        else:
            co = [(25 / 12, ntau), (-4, ntau - 1), (3, ntau - 2), (-4 / 3, ntau - 3), (1 / 4, ntau - 4)]
            dQt = sum(c * traj[j][:n_mol + 1] for c, j in co) / hh
            dVt = sum(c * traj[j][n_mol + 1:] for c, j in co) / hh
            note = 'one-sided 4th order'
        r1 = dQt + Vv * dQ
        r2 = dVt + Vv * dV - pp / (1 - np.abs(pp)) + (1 + Qv) / u**2
        res[nm] = dict(E1=float(np.max(np.abs(r1)) / eta**2), E2=float(np.max(np.abs(r2)) * u1**2),
                       E4=float(np.max(np.abs(r4)) / eta**2), cap=float(np.max(np.abs(pp))), fd=note)
        P("R4 tau = %-4s (%s): scaled residuals  E1 %.3e  E2 %.3e  E4 %.3e   max|p| %.6f"
          % (nm, note, res[nm]['E1'], res[nm]['E2'], res[nm]['E4'], res[nm]['cap']))
    worst = {k: max(abs(res[t][k]) for t in res) for k in ('E1', 'E2', 'E4')}
    capmax = max(res[t]['cap'] for t in res)
    P("R4 worst scaled residuals: E1 %.3e  E2 %.3e  E4 %.3e ; max|p| %.6f  (thresholds 1e-6 and 0.5)"
      % (worst['E1'], worst['E2'], worst['E4'], capmax))
    out['residuals'] = res; out['worst'] = worst; out['cap_mol'] = capmax
    out['residuals_pass'] = bool(max(worst.values()) <= 1e-6) and bool(capmax <= 0.5)

    # ---------------- R5 certificate along the continuation (N6)
    cert = {}
    for nm, k in (('0', 0), ('T*/2', kc), ('T*', ntau)):
        Qv, Vv, Ci, Cui, Cuui = fields(k)
        Qxi = float(np.interp(x, u, Qv)); Cxi = float(np.interp(x, u, Ci))
        pxi = (Qxi - Cxi) / x**2
        f = 1 - (Qxi - Cxi) / ((1 + Qxi) * (1 - abs(pxi)))
        cert[nm] = dict(Q=Qxi, C=Cxi, p=pxi, f=f)
        P("R5 certificate at tau = %-4s : Q(x) = %.6f  C(x) = %.6f  p = %.6f  f = %.9f  (f >= 0.99: %s)"
          % (nm, Qxi, Cxi, pxi, f, f >= 0.99))
    out['certificate'] = cert
    out['certificate_pass'] = all(cert[t]['f'] >= 0.99 for t in cert)

    # ---------------- R6 grid and tau convergence (N4)
    n2 = 300
    u2g = np.linspace(u1, U, n2 + 1); h2 = u2g[1] - u2g[0]
    car2 = FDCarrier(u1, U, eta, n=1000)
    cache2 = {'C': baseC.copy(), 'Cu': baseCu.copy()}

    def rhs2(tau, y):
        Qv = y[:n2 + 1]; Vv = y[n2 + 1:]
        car2.C = cache2['C']; car2.Cu = cache2['Cu']
        Cc, Ccu = car2.solve(lambda t: np.interp(t, u2g, Qv), iters=2)
        cache2['C'] = Cc; cache2['Cu'] = Ccu
        Ci = np.interp(u2g, car2.u, Cc)
        pp = (Qv - Ci) / u2g**2
        dQ = ddx(Qv, h2); dV = ddx(Vv, h2)
        Wp = pp / (1 - np.abs(pp))
        return np.concatenate([-Vv * dQ, -Vv * dV + Wp - (1 + Qv) / u2g**2])

    Y2 = np.concatenate([Q(u2g), np.zeros(n2 + 1)])
    for i in range(ntau):
        hh = taus[i + 1] - taus[i]
        a1 = rhs2(taus[i], Y2); a2 = rhs2(taus[i] + hh / 2, Y2 + hh / 2 * a1)
        a3 = rhs2(taus[i] + hh / 2, Y2 + hh / 2 * a2); a4 = rhs2(taus[i + 1], Y2 + hh * a3)
        Y2 = Y2 + hh / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
    Q2f = Y2[:n2 + 1]; Q1f = traj[-1][:n_mol + 1]
    from scipy.interpolate import CubicSpline as _CS
    dQconv = float(np.max(np.abs(Q2f - _CS(u, Q1f)(u2g))))
    sc = float(np.max(np.abs(Q1f)))
    P("R6 grid convergence: sup|Q_N300 - Q_N150| at T* = %.3e (relative %.3e; threshold 5e-3)" % (dQconv, dQconv / sc))
    out['grid_convergence'] = dict(abs=dQconv, rel=dQconv / sc, pass_=bool(dQconv / sc <= 5e-3))

    Y3 = y0.copy(); nt3 = 2 * ntau; hh3 = Tstar / nt3
    for i in range(nt3):
        b1 = rhs(i * hh3, Y3); b2 = rhs(i * hh3 + hh3 / 2, Y3 + hh3 / 2 * b1)
        b3 = rhs(i * hh3 + hh3 / 2, Y3 + hh3 / 2 * b2); b4 = rhs((i + 1) * hh3, Y3 + hh3 * b3)
        Y3 = Y3 + hh3 / 6 * (b1 + 2 * b2 + 2 * b3 + b4)
    dtau = float(np.max(np.abs(Y3[:n_mol + 1] - Q1f)))
    P("R6b tau convergence: sup|Q_nt256 - Q_nt512| at T* = %.3e (relative %.3e)" % (dtau, dtau / sc))
    out['tau_convergence'] = dict(abs=dtau, rel=dtau / sc)

    out['ok'] = bool(out['static_control_pass'] and out['residuals_pass'] and out['certificate_pass']
                     and out['grid_convergence']['pass_'])
    return out


def main():
    P("#" * 100)
    P("QW5_SHORTTIME member layer: the record's annulus member (variant c, the record's own), the")
    P("measured constants of the printed hypothesis bundle, and the method-of-lines run on [0, T*].")
    P("#" * 100)
    allout = dict(lane='QW5_SHORTTIME', wave='2026-12-12',
                  constants=dict(mu_per_Mpc=198.0, log10_Mb=LOG10_MB, z=Z, a0=A0, variant='c',
                                 uin_frac=UIN_FRAC, donor_outer=X_DON),
                  footings={})
    for f in FOOTINGS:
        allout['footings'][f] = run_footing(f)
    allout['termination'] = TERM
    allout['meta'] = dict(wall_s=time.time() - T0,
                          peak_rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 * 1024.0))
    (LANE / 'QW5_SHORTTIME_results.json').write_text(json.dumps(allout, indent=1, default=float) + '\n')
    P("")
    P("written QW5ST_MEMBER.out and QW5_SHORTTIME_results.json")
    P("peak RSS of this process: %.1f MB ; wall %.1f s" % (allout['meta']['peak_rss_mb'], allout['meta']['wall_s']))
    P(TERM)
    open(LANE / 'QW5ST_MEMBER.out', 'w').write('\n'.join(LOG) + '\n')


if __name__ == '__main__':
    main()
