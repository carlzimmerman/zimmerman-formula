#!/usr/bin/env python3
# SHL1 numbers: shells of the conserved charge through a falling clock-time stiffness (FROZEN_CRITERIA.md, sections 1, 3, 4).
# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
# Cold dark energy; footings canonical / alt never pooled.  Usage: python3 shl1.py [--mutate] [--shells N]
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, json, math, time
import numpy as np
from scipy.linalg.lapack import dgtsv
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

T_WALL = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
REL = os.path.relpath(HERE, REPO)
MUTATE = "--mutate" in sys.argv
NSH = int(sys.argv[sys.argv.index("--shells") + 1]) if "--shells" in sys.argv else 400
OUT = []
FLOOR = [0.0, 0]   # field solves that stopped at the rounding floor above 1e-12 q_tot: largest residual, count
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

# ------------------------------------------------------------------ constants (criteria section 1)
G = 6.67430e-11; MSUN = 1.98847e30; KPC = 3.0856775814913673e19; MPC = 1e3 * KPC; GYR = 3.15576e16
K = 4 * math.pi * G
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
MU_I = 17.02; MU_F = {"canonical": 1.00, "alt": 0.765}
MASSES = [(1e9, 1.0), (6e10, 3.0), (2e11, 5.0)]
H0 = 65.0e3 / MPC; OM = (0.0215 + 0.11958) / 0.65 ** 2; OL = 1 - OM
def t_of_z(z): return 2 / (3 * H0 * math.sqrt(OL)) * math.asinh(math.sqrt(OL / OM) * (1 + z) ** -1.5)
def a_of_t(t): return (math.sinh(1.5 * H0 * math.sqrt(OL) * t) * math.sqrt(OM / OL)) ** (2 / 3)
def H_of_a(a): return H0 * math.sqrt(OM * a ** -3 + OL)
T2, TS, T0 = t_of_z(2.0), t_of_z(0.5), t_of_z(0.0)
RAD_RC = [5, 10, 20, 30]; RAD_LE = [50, 100, 200, 300]; RADS = RAD_RC + RAD_LE
def m_of(mu): return (mu / MPC) ** 2

# ------------------------------------------------------------------ galaxy and law
class Gal:
    def __init__(self, Mb, ah, foot, qfac=59.5, n=NSH, n_ext=None, Rmax=30 * MPC, linear=False):
        self.M = Mb * MSUN; self.ah = None if ah is None else ah * KPC; self.foot = foot; self.a0 = A0[foot]
        self.qtot = qfac * self.M; self.n = n; self.n_ext = n if n_ext is None else n_ext; self.Rmax = Rmax
        self.rmin = 1.0 * KPC; self.linear = linear
        self.q0 = self.qlaw(self.rmin)
    def Mb(self, r):
        r = np.asarray(r, float)
        return self.M * np.ones_like(r) if self.ah is None else self.M * r ** 2 / (r + self.ah) ** 2
    def dMb(self, r):
        r = np.asarray(r, float)
        return np.zeros_like(r) if self.ah is None else 2 * self.M * r * self.ah / (r + self.ah) ** 3
    def law(self, gN): return 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * self.a0))
    def qlaw(self, r):   # m = 0 rest layout: law on baryons alone
        r = np.asarray(r, float); g = self.law(G * self.Mb(r) / r ** 2); return r * r * g / G - self.Mb(r)
    def Tstiff(self, r):  # T4c period with g_N on baryons, g the law of g_N
        gN = G * self.Mb(r) / r ** 2; g = self.law(gN)
        return 2 * np.pi / np.sqrt((2 * gN / r) * (1 + g / self.a0))

# ------------------------------------------------------------------ field solve (finite volume in S, Newton, tridiagonal)
class Field:
    def __init__(self, gal, q, m):
        self.g = gal; self.q = np.asarray(q, float); self.m = m
        n, ne = gal.n, gal.n_ext; self.Nc = n + ne
        self.dQ = np.zeros(self.Nc); self.dQ[0] = self.q[0] - gal.q0; self.dQ[1:n] = np.diff(self.q)
        self.tol = 1e-12 * gal.qtot
    def geom(self, r):
        g = self.g; rl = r[-1]
        ext = rl * (g.Rmax / rl) ** (np.arange(1, g.n_ext + 1) / g.n_ext)
        E = np.concatenate([[g.rmin], r, ext])
        rc = np.sqrt(E[:-1] * E[1:]); V3 = (E[1:] ** 3 - E[:-1] ** 3) / 3
        d = np.empty(self.Nc); d[:-1] = rc[1:] - rc[:-1]; d[-1] = g.Rmax - rc[-1]
        A = g.a0 * E[1:] ** 2 / G
        return E, rc, V3, d, A
    def Yof(self, s, A):
        if self.g.linear: return A * s / self.g.a0                      # MUTATE (c): W' = K P
        return A * s / (self.g.a0 + np.abs(s))
    def dYof(self, s, A):
        if self.g.linear: return A / self.g.a0
        return A * self.g.a0 / (self.g.a0 + np.abs(s)) ** 2
    def resid(self, S, geo):
        E, rc, V3, d, A = geo
        s = (np.append(S[1:], 0.0) - S) / d
        Y = self.Yof(s, A)
        F = Y - np.concatenate([[self.g.q0], Y[:-1]]) - (self.m / G) * V3 * S - self.dQ
        return F, s
    def jac(self, S, s, geo):
        E, rc, V3, d, A = geo
        c = self.dYof(s, A) / d
        diag = -c - np.concatenate([[0.0], c[:-1]]) - (self.m / G) * V3
        off = c[:-1]
        return diag, off
    def guess(self, r, geo):
        E, rc, V3, d, A = geo; g = self.g
        qe = np.concatenate([self.q, np.full(g.n_ext, g.qtot)])     # charge enclosed at edges 1..Nc
        y = np.clip(qe / A, -0.9, 0.9)
        s = g.a0 * y / (1 - np.abs(y)) if not g.linear else g.a0 * qe / A
        S = np.empty(self.Nc); S[-1] = -s[-1] * d[-1]
        for j in range(self.Nc - 2, -1, -1): S[j] = S[j + 1] - s[j] * d[j]
        return S
    def solve(self, r, S=None, maxit=80):
        geo = self.geom(r)
        if S is None: S = self.guess(r, geo)
        F, s = self.resid(S, geo); err = np.max(np.abs(F)); it = 0
        while err > self.tol and it < maxit:
            it += 1
            dg, off = self.jac(S, s, geo)
            _, _, _, dS, info = dgtsv(off.copy(), dg.copy(), off.copy(), -F)
            if info != 0: raise RuntimeError("dgtsv info %d" % info)
            lam = 1.0
            while True:
                Sn = S + lam * dS; Fn, sn = self.resid(Sn, geo); en = np.max(np.abs(Fn))
                if en < err or lam < 1e-8: break
                lam *= 0.5
            if en >= err and err < 1e3 * self.tol: break   # rounding floor reached: no step lowers the residual
            S, F, s, err = Sn, Fn, sn, en
        if err > 1e2 * self.tol: raise RuntimeError("field solve: residual %.3e of q_tot after %d" % (err / self.g.qtot, it))
        if err > self.tol: FLOOR[0] = max(FLOOR[0], err / self.g.qtot); FLOOR[1] += 1
        return S, s, geo, it
    def acc(self, r, s):
        return s[:self.g.n] - G * (self.g.Mb(r) + self.q) / r ** 2

# ------------------------------------------------------------------ static states (Newton on ln r with the implicit Jacobian)
def static_solve(gal, q, m, r, S=None, tol=1e-10, maxit=60, verbose=False):
    fl = Field(gal, q, m); n = gal.n; x = np.log(r)
    S, s, geo, _ = fl.solve(r, S)
    def R_of(x, S):
        rr = np.exp(x); geo = fl.geom(rr); F, s = fl.resid(S, geo)
        gg = G * (gal.Mb(rr) + q) / rr ** 2
        return F, (s[:n] - gg) / gg, geo, gg
    for it in range(maxit):
        F0, R0, geo, gg = R_of(x, S); e0 = np.max(np.abs(R0))
        if e0 <= tol: break
        h = 1e-7; Fx = np.zeros((fl.Nc, n)); Rx = np.zeros((n, n))
        for col in range(6):
            idx = np.arange(col, n - 1, 6)
            if len(idx) == 0: continue
            xp = x.copy(); xp[idx] += h; F1, R1, _, _ = R_of(xp, S); dF = (F1 - F0) / h; dR = (R1 - R0) / h
            for i in idx:
                lo, hi = max(i - 1, 0), i + 3; Fx[lo:hi, i] = dF[lo:hi]
                lo, hi = max(i - 1, 0), min(i + 2, n); Rx[lo:hi, i] = dR[lo:hi]
        xp = x.copy(); xp[n - 1] += h; F1, R1, _, _ = R_of(xp, S)
        Fx[n - 3:, n - 1] = ((F1 - F0) / h)[n - 3:]; Rx[n - 3:, n - 1] = ((R1 - R0) / h)[n - 3:]
        s0 = fl.resid(S, geo)[1]; dg, off = fl.jac(S, s0, geo)
        _, _, _, Z, info = dgtsv(off.copy(), dg.copy(), off.copy(), Fx.copy())
        d = geo[3]
        RsZ = (Z[1:n + 1] - Z[:n]) / (d[:n] * gg)[:, None]
        J = Rx - RsZ
        dx = np.linalg.solve(J, -R0)
        big = np.max(np.abs(dx))
        if big > 0.1: dx *= 0.1 / big
        lam = 1.0; ok = False
        while lam > 1e-6:
            xn = x + lam * dx; rn = np.exp(xn)
            if np.all(np.diff(rn) > 0) and rn[0] > gal.rmin:
                try:
                    Sn = S - lam * (Z @ dx)
                    if not np.all(np.isfinite(Sn)): Sn = None
                    Sn, sn, gn, _ = fl.solve(rn, Sn)
                    _, Rn, _, _ = R_of(xn, Sn)
                    if np.all(np.isfinite(Rn)) and np.max(np.abs(Rn)) < e0: ok = True; break
                except RuntimeError:
                    pass
            lam *= 0.5
        if not ok: raise RuntimeError("static Newton stalled at %.3e" % e0)
        x, S = xn, Sn
        if verbose: P("    static it %d: max|a/g| %.3e -> %.3e (lam %.3g)" % (it, e0, np.max(np.abs(Rn)), lam))
    r = np.exp(x); S, s, geo, _ = fl.solve(r, S)
    a = fl.acc(r, s); gg = G * (gal.Mb(r) + q) / r ** 2
    return r, S, float(np.max(np.abs(a / gg)))

def law_state(gal, n=None):
    """Shells log-spaced from r_min to the law edge (m = 0) and their law charges."""
    n = gal.n if n is None else n
    re = brentq(lambda r: gal.qlaw(r) - gal.qtot, gal.rmin * 1.0001, 100 * MPC, xtol=1e-6, rtol=1e-15)
    r = gal.rmin * (re / gal.rmin) ** (np.arange(1, n + 1) / n); q = gal.qlaw(r); q[-1] = gal.qtot
    return r, q

def rest_radius_for_labels(gal, q):
    """m = 0 rest radius of each label (law on baryons alone)."""
    out = np.empty(len(q))
    for i, qi in enumerate(q):
        out[i] = brentq(lambda r: gal.qlaw(r) - qi, gal.rmin * 1.0000001, 100 * MPC, xtol=1e-9, rtol=1e-15)
    return out

def continuation(gal, q, r, S, mus, verbose=False):
    for mu in mus:
        r, S, e = static_solve(gal, q, m_of(mu), r, S)
        if verbose: P("    mu %.4g: max|a/g| %.2e, edge %.2f kpc" % (mu, e, r[-1] / KPC))
    return r, S, e

def start_state(gal, mu_i=MU_I, verbose=False):
    """Static state at mu_i with shells log-spaced in radius from r_min to the edge of the charge."""
    rl, ql = law_state(gal)
    mus = np.geomspace(1e-3, mu_i, 28)
    r1, S1, _ = continuation(gal, ql, rl, None, mus, verbose)
    # relabel: log-spaced at mu_i, charge from the stage-1 profile (monotone interpolation in ln r)
    re = r1[-1]; rn = gal.rmin * (re / gal.rmin) ** (np.arange(1, gal.n + 1) / gal.n)
    qn = np.interp(np.log(rn), np.log(np.concatenate([[gal.rmin], r1])), np.concatenate([[gal.q0], ql]))
    qn[-1] = gal.qtot
    S0 = Field(gal, qn, m_of(mu_i)).solve(rn, None)[0]
    r2, S2, e = static_solve(gal, qn, m_of(mu_i), rn, S0)
    return qn, r2, S2, e

def final_state(gal, q, mu_f):
    r0 = rest_radius_for_labels(gal, q)
    mus = np.geomspace(1e-3, mu_f, 14)
    return continuation(gal, q, r0, None, mus)

def static_check(gal, q, r, S, m):
    """Independent integration of the static ODEs (solve_ivp), rho(r_min) shot so that q = q_tot at the solver's edge."""
    a0 = gal.a0
    def rhs(rr, y):
        Mc, rho = y
        gN = max(G * (gal.Mb(rr) + Mc) / rr ** 2, 0.0); g = gal.law(gN)
        return [4 * math.pi * rr * rr * rho, -(m / K) * g]
    def qode(rho0, rr):
        sol = solve_ivp(rhs, (gal.rmin, rr[-1]), [0.0, rho0], t_eval=rr, rtol=1e-12, atol=[1e20, 1e-40], method="DOP853")
        if sol.status != 0: raise RuntimeError("static check: solve_ivp failed")
        Mc = sol.y[0]; gN = np.maximum(G * (gal.Mb(rr) + Mc) / rr ** 2, 0.0); g = gal.law(gN)
        return rr * rr * g / G - gal.Mb(rr), sol.y[1]
    rho_s = -(m / K) * S[0]
    f = lambda rho0: qode(rho0, np.array([r[-1]]))[0][-1] - gal.qtot
    lo, hi = rho_s * 0.5, rho_s * 2.0
    rho0 = brentq(f, lo, hi, xtol=1e-40, rtol=1e-14)
    qo, _ = qode(rho0, r)
    Mc_core = 4 * math.pi / 3 * gal.rmin ** 3 * rho_s
    return float(np.max(np.abs(qo / q - 1))), float(Mc_core / gal.Mb(gal.rmin))

# ------------------------------------------------------------------ energy
GLX, GLW = np.polynomial.legendre.leggauss(6)
def energy(gal, fl, r, v, S, s, geo):
    E, rc, V3, d, A = geo; n = gal.n; a0 = gal.a0
    # kinetic: each cell's charge moves with the mean of v^2 at its two edges (core edge at rest)
    vin = np.concatenate([[0.0], v[:-1]])
    KE = float(np.sum(fl.dQ[:n] * 0.5 * (vin ** 2 + v ** 2) / 2))
    # gravitational: -G int M dM / r minus the constant baryon self-energy; q linear in r between shells, q0 inside
    # r_min spread like the baryons (a constant), q_tot beyond the last shell; Gauss-Legendre per segment
    nodes = np.concatenate([[gal.rmin], r])
    lo, hi = nodes[:-1], nodes[1:]
    rr = 0.5 * (hi + lo)[:, None] + 0.5 * (hi - lo)[:, None] * GLX[None, :]
    w = 0.5 * (hi - lo)[:, None] * GLW[None, :]
    qv = np.concatenate([[gal.q0], fl.q]); slope = (np.diff(qv) / (hi - lo))[:, None]
    qq = qv[:-1, None] + slope * (rr - lo[:, None])
    Mb = gal.Mb(rr); dMb = gal.dMb(rr)
    EG = -G * float(np.sum(w * ((Mb + qq) * slope + qq * dMb) / rr))
    # beyond the last shell: q = q_tot, baryon tail (Hernquist) on a geometric grid; inside r_min: q0 Mb(r)/Mb(r_min)
    if gal.ah is not None:
        xe = np.geomspace(r[-1], 1e4 * r[-1], 400); lo2, hi2 = xe[:-1], xe[1:]
        rr2 = 0.5 * (hi2 + lo2)[:, None] + 0.5 * (hi2 - lo2)[:, None] * GLX[None, :]
        w2 = 0.5 * (hi2 - lo2)[:, None] * GLW[None, :]
        EG += -G * float(np.sum(w2 * gal.qtot * gal.dMb(rr2) / rr2))
    EC = float(np.sum((fl.m / (2 * K)) * S ** 2 * 4 * np.pi * V3))
    vol = 4 * np.pi * E[1:] ** 2 * d
    sa = np.abs(s)
    if gal.linear: Wd = s * s / (2 * K)   # W = K P^2 / 2 with K P = s
    else: Wd = (a0 ** 2 / K) * (np.log1p(sa / a0) - sa / (a0 + sa))
    EP = float(np.sum(Wd * vol))
    return dict(KE=KE, EG=EG, EC=EC, EP=EP, H=KE + EG + EC + EP, I2=float(np.sum(S ** 2 * 4 * np.pi * V3)))

# ------------------------------------------------------------------ dynamics (kick-drift-kick)
def g_at(gal, q, r, Rq):
    nodes = np.concatenate([[gal.rmin], r]); qv = np.concatenate([[gal.q0], q])
    qq = np.where(Rq >= r[-1], gal.qtot, np.interp(Rq, nodes, qv))
    return G * (gal.Mb(Rq) + qq) / Rq ** 2

def evolve(gal, q, r, v, S, segs, mufun, dmlnfun, frac=50.0, gf=None, rec_dt=2e-3 * GYR, e_every=None, tag="", mu_pre=None):
    """segs: list of (t_a, t_b, seg_id). mufun(t, seg_id) -> mu; dmlnfun(t, seg_id) -> d ln m / dt."""
    r = r.copy(); v = v.copy(); Rq = np.array(RADS) * KPC
    Tmin = float(np.min(gal.Tstiff(r))); dt0 = Tmin / frac
    rec_t, rec_D, rec_r = [], [], []
    led = []; pumped = 0.0; jumps = []; fold = None; nsteps = 0; nits = 0; nwall = 0; nsubmax = 1
    t = segs[0][0]
    if mu_pre is not None:   # a step at the start time (H3): H with the stiffness before it, same positions
        flp = Field(gal, q, m_of(mu_pre)); Sp_, sp_, gp_, _ = flp.solve(r, S); e_pre = energy(gal, flp, r, v, Sp_, sp_, gp_)["H"]
    m = m_of(mufun(t, segs[0][2])); fl = Field(gal, q, m)
    S, s, geo, _ = fl.solve(r, S); a = fl.acc(r, s)
    en = energy(gal, fl, r, v, S, s, geo); led.append((t, en["H"], pumped, en["KE"], en["EG"], en["EC"], en["EP"]))
    if mu_pre is not None: jumps.append(dict(t_Gyr=t / GYR, H_before=e_pre, H_after=en["H"]))
    prate = -(m * dmlnfun(t, segs[0][2]) / (2 * K)) * en["I2"]
    def record(t):
        gg = g_at(gal, q, r, Rq); rec_t.append(t); rec_D.append(np.log10(gg / gf) if gf is not None else gg); rec_r.append(r[[0, gal.n // 4, gal.n // 2, 3 * gal.n // 4, gal.n - 1]].copy())
    record(t); last_rec = t
    for si, (ta, tb, sid) in enumerate(segs):
        if si > 0:   # a step in m at a segment boundary: same positions, new m
            e_b = energy(gal, fl, r, v, S, s, geo)["H"]
            fl = Field(gal, q, m_of(mufun(ta, sid))); S, s, geo, _ = fl.solve(r, S); a = fl.acc(r, s)
            en = energy(gal, fl, r, v, S, s, geo); jumps.append(dict(t_Gyr=ta / GYR, H_before=e_b, H_after=en["H"]))
            led.append((ta, en["H"], pumped, en["KE"], en["EG"], en["EC"], en["EP"]))
            prate = -(fl.m * dmlnfun(ta, sid) / (2 * K)) * en["I2"]
        nst = max(1, int(math.ceil((tb - ta) / dt0))); dt = (tb - ta) / nst
        ne = e_every if e_every else max(1, nst // 400)
        Sprev = S.copy()
        for k in range(nst):
            # crossing-time limiter: split a step into equal substeps when neighbours could close a tenth of their gap
            gap = np.diff(np.concatenate([[gal.rmin], r])); dv = np.abs(np.diff(np.concatenate([[0.0], v]))); da = np.abs(np.diff(np.concatenate([[0.0], a])))
            with np.errstate(all="ignore"):
                tc = float(np.nanmin(2 * gap / (dv + np.sqrt(dv * dv + 2 * da * gap) + 1e-300)))
            nsub = max(1, int(math.ceil(dt / (0.1 * tc)))); nsubmax = max(nsubmax, nsub); h = dt / nsub
            for ks in range(nsub):
                v += 0.5 * h * a; r += h * v; t = ta + k * dt + (ks + 1) * h
                if r[0] <= gal.rmin:   # the held core is a wall for the charge: elastic reflection of the first shell
                    r[0] = 2 * gal.rmin - r[0]; v[0] = -v[0]; nwall += 1
                if np.any(np.diff(r) <= 0):
                    bad = np.where(np.diff(r) <= 0)[0][0]
                    fold = dict(t_Gyr=t / GYR, r_kpc=float(0.5 * (r[bad] + r[bad + 1]) / KPC), pair=int(bad)); break
                fl.m = m_of(mufun(t, sid))
                Sg = 2 * S - Sprev; Sprev = S
                S, s, geo, it = fl.solve(r, Sg); nits += it; a = fl.acc(r, s); nsteps += 1
                v += 0.5 * h * a
                dml = dmlnfun(t, sid)
                if dml != 0.0:
                    I2 = float(np.sum(S ** 2 * 4 * np.pi * geo[2])); pr = -(fl.m * dml / (2 * K)) * I2
                    pumped += 0.5 * (prate + pr) * h; prate = pr
            if fold: break
            if t - last_rec >= rec_dt * 0.999 or k == nst - 1:
                record(t); last_rec = t
            if (k + 1) % ne == 0 or k == nst - 1:
                en = energy(gal, fl, r, v, S, s, geo); led.append((t, en["H"], pumped, en["KE"], en["EG"], en["EC"], en["EP"]))
        if fold: break
    return dict(t=np.array(rec_t), D=np.array(rec_D), rs=np.array(rec_r), ledger=np.array(led), jumps=jumps, fold=fold,
                r=r, v=v, S=S, nsteps=nsteps, dt_Myr=dt0 / GYR * 1e3, mean_it=nits / max(nsteps, 1), nwall=nwall, nsubmax=nsubmax)

# ------------------------------------------------------------------ histories
LNA2, LNAS = math.log(1 / 3.0), math.log(1 / 1.5)
def hist(name, mu_f):
    li, lf = math.log(MU_I), math.log(mu_f)
    if name == "H1":
        def mu(t, sid):
            la = math.log(a_of_t(t)); w = min(max((la - LNA2) / (LNAS - LNA2), 0.0), 1.0); return math.exp(li + w * (lf - li))
        def dml(t, sid):
            if t >= TS: return 0.0
            a = a_of_t(t); return 2 * (lf - li) / (LNAS - LNA2) * H_of_a(a)
        return [(T2, TS, 0), (TS, T0, 0)], mu, dml
    if name == "H2":
        return [(T2, TS, 0), (TS, T0, 1)], (lambda t, sid: MU_I if sid == 0 else mu_f), (lambda t, sid: 0.0)
    if name == "H3":
        return [(T2, T0, 1)], (lambda t, sid: mu_f), (lambda t, sid: 0.0)
    if name == "CONST_I":
        return [(T2, T0, 0)], (lambda t, sid: MU_I), (lambda t, sid: 0.0)
    raise ValueError(name)

# ------------------------------------------------------------------ helpers for reporting
def summarize(res, gal, tend=T0):
    t = res["t"]; D = res["D"]; last = t >= tend - 2 * GYR - 1e-6 * GYR
    fd = res["fold"] is not None
    out = dict(D_t2=D[0].tolist(), D_t0=None if fd else D[-1].tolist(),
               Dmax_last2=None if (fd or not last.any()) else (np.max(np.abs(D[last]), axis=0)).tolist(),
               sign_change=None if (fd or not last.any()) else [bool(np.any(D[last, j] > 0) and np.any(D[last, j] < 0)) for j in range(len(RADS))],
               D_last_before_fold=D[-1].tolist() if fd else None, Dmax_before_fold=(np.max(np.abs(D), axis=0)).tolist() if fd else None,
               fold=res["fold"], t_end_Gyr=float(t[-1] / GYR), nwall=res["nwall"], nsubmax=res["nsubmax"])
    return out

def gate(summ, band):
    idx = [RADS.index(x) for x in (RAD_RC if band == "RC" else RAD_LE)]
    if summ["fold"] is not None: return False, "FOLD at %.3f Gyr (r %.1f kpc)" % (summ["fold"]["t_Gyr"], summ["fold"]["r_kpc"])
    worst = max(summ["Dmax_last2"][j] for j in idx)
    if worst <= 0.05: return True, "PASS (max |D| %.4f)" % worst
    rings = any(summ["sign_change"][j] for j in idx if summ["Dmax_last2"][j] > 0.05)
    return False, ("RINGS" if rings else "LAGS") + " (max |D| %.3f)" % worst

def half_ptp(res, t_lo, t_hi, j):
    sel = (res["t"] >= t_lo) & (res["t"] <= t_hi)
    if not sel.any(): return None
    x = res["D"][sel, j]; return float(0.5 * (x.max() - x.min()))

# ====================================================================================================== main
def main():
    RES = dict(lane="SHL1", criteria=os.path.join(REL, "FROZEN_CRITERIA.md"), shells=NSH, t2_Gyr=T2 / GYR, ts_Gyr=TS / GYR, t0_Gyr=T0 / GYR)
    P("SHL1 numbers. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
    P("t_2, t_s, t_0 = %.4f, %.4f, %.4f Gyr; shells %d, exterior cells %d, R_max 30 Mpc" % (T2 / GYR, TS / GYR, T0 / GYR, NSH, NSH))
    allpass = True; KA = {}

    # ---------------- period table (T4c)
    P("\nPERIOD TABLE (T4c, Hernquist baryons, g = law of g_N), Gyr at " + ", ".join("%d" % x for x in RADS) + " kpc")
    PT = {}
    for foot in A0:
        for Mb, ah in MASSES:
            gal = Gal(Mb, ah, foot); T = gal.Tstiff(np.array(RADS) * KPC) / GYR
            fT = lambda r, target: gal.Tstiff(np.array([r]))[0] - target
            rs = brentq(fT, 0.5 * KPC, 100 * MPC, args=((T0 - TS),)) / KPC; r2 = brentq(fT, 0.5 * KPC, 100 * MPC, args=((T0 - T2),)) / KPC
            PT["%s|%.0e" % (foot, Mb)] = dict(T_Gyr=T.tolist(), r_T_eq_t0_ts_kpc=rs, r_T_eq_t0_t2_kpc=r2)
            P("  %-9s %.0e: " % (foot, Mb) + " ".join("%.3g" % x for x in T) + " | T = t0-ts (%.2f Gyr) at %.1f kpc, T = t0-t2 (%.2f Gyr) at %.1f kpc" % ((T0 - TS) / GYR, rs, (T0 - T2) / GYR, r2))
    RES["period_table"] = PT

    # ---------------- KA3 and KA2: point mass 6e10, mu = 1e-4 per Mpc
    P("\nKA3 stiff rest radius (point mass 6e10 Msun, mu 1e-4 per Mpc, canonical)")
    galp = Gal(6e10, None, "canonical")
    rl, ql = law_state(galp); m4 = m_of(1e-4)
    rp, Sp, ep = static_solve(galp, ql, m4, rl)
    c = G * ql / galp.a0; rform = np.sqrt(c * (1 + ql / galp.M))
    d3 = float(np.max(np.abs(rp / rform - 1)))
    # TFD1's C_0(B, r) = [sqrt(B^2 + 4 B A) - B]/2 at the solver's radii
    A = galp.a0 * rp ** 2 / G; C0 = 0.5 * (np.sqrt(galp.M ** 2 + 4 * galp.M * A) - galp.M); dT = float(np.max(np.abs(C0 / ql - 1)))
    ok3 = d3 <= 1e-6; allpass &= ok3
    P("  max |r/r_formula - 1| = %.3e (line 1e-6) -> %s; static max|a/g| %.2e; TFD1 C_0 at those radii vs labels: %.3e" % (d3, "PASS" if ok3 else "FAIL", ep, dT))
    KA["KA3"] = dict(max_rel=d3, pass_=ok3, static_res=ep, tfd1_C0_max_rel=dT)

    P("\nKA2 stiff period (same setup, every shell displaced outward by 1 %)")
    targets = [10, 30, 100]; ii = [int(np.argmin(np.abs(rp / KPC - x))) for x in targets]
    Tf = galp.Tstiff(rp[ii])     # point mass: g_N = G M / r^2
    # run long enough for > 2 periods at 100 kpc; record the chosen shells every step-chunk
    res2 = ka2_run(galp, ql, rp, Sp, m4, ii, tmax=2.3 * Tf[-1])
    KA["KA2"] = dict(rows=[])
    for k, x in enumerate(targets):
        Tm = res2[k]; rel = Tm / Tf[k] - 1; ok = abs(rel) <= 0.01; allpass &= ok
        KA["KA2"]["rows"].append(dict(r_kpc=float(rp[ii[k]] / KPC), T_meas_Gyr=Tm / GYR, T_formula_Gyr=float(Tf[k] / GYR), rel=float(rel), pass_=bool(ok)))
        P("  shell at %.2f kpc: measured %.5f Gyr, T4c %.5f Gyr, rel %+.2e (line 1e-2) -> %s" % (rp[ii[k]] / KPC, Tm / GYR, Tf[k] / GYR, rel, "PASS" if ok else "FAIL"))

    # ---------------- static states for every mass and footing
    P("\nSTATIC STATES (start at mu_i = 17.02 and g_f at mu_f, same labels); independent solve_ivp check in q(<r)")
    ST = {}
    for qfac in (59.5, 20.0):
        for foot in A0:
            for Mb, ah in MASSES:
                key = "%s|%.0e|%g" % (foot, Mb, qfac); gal = Gal(Mb, ah, foot, qfac=qfac)
                q, r_i, S_i, e_i = start_state(gal)
                r_f, S_f, e_f = final_state(gal, q, MU_F[foot])
                ci, core_i = static_check(gal, q, r_i, S_i, m_of(MU_I)); cf, core_f = static_check(gal, q, r_f, S_f, m_of(MU_F[foot]))
                ok = e_i <= 1e-8 and e_f <= 1e-8 and ci <= 1e-4 and cf <= 1e-4 and core_i <= 0.01 and core_f <= 0.01
                allpass &= ok
                Rq = np.array(RADS) * KPC; gf = g_at(gal, q, r_f, Rq); glaw = gal.law(G * gal.Mb(Rq) / Rq ** 2)
                ST[key] = dict(gal=gal, q=q, r_i=r_i, S_i=S_i, r_f=r_f, S_f=S_f, gf=gf)
                RES.setdefault("static", {})[key] = dict(res_i=e_i, res_f=e_f, ivp_i=ci, ivp_f=cf, core_cold_frac_i=core_i, core_cold_frac_f=core_f,
                    edge_start_kpc=float(r_i[-1] / KPC), edge_gf_kpc=float(r_f[-1] / KPC), log_gf_over_glaw=np.log10(gf / glaw).tolist(),
                    D_t2=np.log10(g_at(gal, q, r_i, Rq) / gf).tolist(), pass_=bool(ok))
                P("  %-9s %.0e q %4.1f: max|a/g| %.1e / %.1e; ivp %.1e / %.1e; core cold/M_b(<1 kpc) %.1e / %.1e; edge %.1f -> %.1f kpc; log g_f/g_law "
                  % (foot, Mb, qfac, e_i, e_f, ci, cf, core_i, core_f, r_i[-1] / KPC, r_f[-1] / KPC) + " ".join("%+.3f" % x for x in np.log10(gf / glaw)) + (" PASS" if ok else " FAIL"))
    KA["static_family"] = all(v["pass_"] for v in RES["static"].values())

    # ---------------- KA1: constant mu_i, 5 Gyr, 6e10 canonical
    P("\nKA1 static stays static (6e10, canonical, mu_i for 5 Gyr)")
    st = ST["canonical|6e+10|59.5"]; gal = st["gal"]
    res = evolve(gal, st["q"], st["r_i"], np.zeros(gal.n), st["S_i"], [(T2, T2 + 5 * GYR, 0)], lambda t, s: MU_I, lambda t, s: 0.0, gf=st["gf"])
    dev = float(np.max(np.abs(res["rs"] / res["rs"][0] - 1))); devall = float(np.max(np.abs(res["r"] / st["r_i"] - 1)))
    ok1 = max(dev, devall) <= 1e-5 and res["fold"] is None; allpass &= ok1
    P("  max |r_i(t)/r_i(0) - 1| = %.3e (sampled shells, all times) / %.3e (all shells, end) (line 1e-5) -> %s; dt %.3f Myr, %d steps, mean Newton its %.2f"
      % (dev, devall, "PASS" if ok1 else "FAIL", res["dt_Myr"], res["nsteps"], res["mean_it"]))
    KA["KA1"] = dict(max_rel=max(dev, devall), pass_=ok1)

    # ---------------- KA4: constant mu_f, 5 % outward kick, 5 Gyr
    P("\nKA4 energy (6e10, canonical, static g_f state at mu_f, kicked outward, constant mu_f, 5 Gyr; a run ends at its first fold)")
    gf_r = st["r_f"]; KA["KA4"] = dict(kicks={}); ok4a = True
    for kname in ("uniform", "taper"):
        # uniform: v = 0.05 v_c(r) on every shell (primary reading); taper: v = 0.05 v_c(r) (1 - r_min/r), zero flux at the held core
        vk = 0.05 * np.sqrt(G * (gal.Mb(gf_r) + st["q"]) / gf_r) * (1.0 if kname == "uniform" else (1 - gal.rmin / gf_r))
        res4 = evolve(gal, st["q"], gf_r, vk, st["S_f"], [(T2, T2 + 5 * GYR, 1)], lambda t, s: MU_F["canonical"], lambda t, s: 0.0, gf=st["gf"], e_every=20)
        L = res4["ledger"]; KEk = L[0, 3]; dH = float(np.max(np.abs(L[:, 1] - L[0, 1])))
        okk = dH <= 1e-3 * KEk and res4["fold"] is None; ok4a &= okk
        tf = (res4["fold"]["t_Gyr"] - T2 / GYR) if res4["fold"] else None
        P("  %-7s kick KE %.4e J; max |H(t) - H(0)| up to the end of the run = %.3e of the kick KE (line 1e-3); run length %.4f Gyr of 5; fold %s; wall reflections %d -> %s"
          % (kname, KEk, dH / KEk, (res4["t"][-1] - T2) / GYR, ("%.4f Gyr after the kick at %.2f kpc (pair %d)" % (tf, res4["fold"]["r_kpc"], res4["fold"]["pair"])) if res4["fold"] else "none",
             res4["nwall"], "PASS" if okk else "FAIL"))
        KA["KA4"]["kicks"][kname] = dict(kick_KE=KEk, ratio=dH / KEk, fold_after_Gyr=tf, fold=res4["fold"], nwall=res4["nwall"], pass_=bool(okk))
    KA["KA4"]["pass_kick"] = bool(ok4a)

    # ---------------- primary runs + beside
    P("\nRUNS (D = log10 g/g_f at " + ", ".join(str(x) for x in RADS) + " kpc)")
    RUNS = {}
    for qfac in (59.5, 20.0):
        for foot in A0:
            for Mb, ah in MASSES:
                for hn in (("H1", "H2", "H3") if qfac == 59.5 else ("H1",)):
                    key = "%s|%.0e|%g" % (foot, Mb, qfac); st = ST[key]; gal = st["gal"]
                    segs, mu, dml = hist(hn, MU_F[foot])
                    tw = time.time()
                    res = evolve(gal, st["q"], st["r_i"], np.zeros(gal.n), st["S_i"], segs, mu, dml, gf=st["gf"], mu_pre=(MU_I if hn == "H3" else None))
                    sm = summarize(res, gal); rk = key + "|" + hn
                    L = res["ledger"]; led = dict(H_start=float(L[0, 1]), H_end=float(L[-1, 1]), pumped=float(L[-1, 2]))
                    if hn == "H1":
                        dHt = L[-1, 1] - L[0, 1]; led["closure_rel"] = float(abs(dHt - L[-1, 2]) / abs(L[-1, 2])) if L[-1, 2] != 0 else None
                    else:
                        j = res["jumps"][0] if res["jumps"] else None
                        if j: led.update(step_H_before=j["H_before"], step_H_after=j["H_after"])
                        tj = TS if hn == "H2" else T2
                        aft = L[L[:, 0] > tj + 1e-6 * GYR]; led["drift_after"] = float(np.max(np.abs(aft[:, 1] - j["H_after"]))) if len(aft) else 0.0
                        led["drift_after_rel_to_step"] = float(led["drift_after"] / abs(j["H_after"] - j["H_before"])) if j and j["H_after"] != j["H_before"] else None
                        led["kinetic_end"] = float(L[-1, 3])
                    # beside: largest |D| over the last 2 Gyr at radii with T(r) < time since the history ended
                    tsince = (T0 - TS) if hn in ("H1", "H2") else (T0 - T2)
                    Tr = gal.Tstiff(np.array(RADS) * KPC); okr = [j for j in range(len(RADS)) if Tr[j] < tsince]
                    bes = max([sm["Dmax_last2"][j] for j in okr]) if (okr and sm["Dmax_last2"]) else None
                    sm.update(ledger=led, beside_relaxed_radii_kpc=[RADS[j] for j in okr], beside_maxD=bes, dt_Myr=res["dt_Myr"], nsteps=res["nsteps"],
                              wall_s=time.time() - tw, mean_it=res["mean_it"])
                    if hn == "H3" and foot and Mb == 6e10 and qfac == 59.5:
                        j10 = RADS.index(10)
                        sm["A_early"] = half_ptp(res, T2 + 1 * GYR, T2 + 3 * GYR, j10); sm["A_late"] = half_ptp(res, T0 - 2 * GYR, T0, j10)
                    RUNS[rk] = sm; RES.setdefault("runs", {})[rk] = sm
                    P("  %-30s D(t2) " % rk + " ".join("%+.3f" % x for x in sm["D_t2"]))
                    if sm["fold"] is None: P("  %-30s D(t0) " % "" + " ".join("%+.3f" % x for x in sm["D_t0"]))
                    else: P("  %-30s FOLD at %.4f Gyr (%.4f Gyr after the switch began) at %.2f kpc; D before fold " % ("", sm["fold"]["t_Gyr"], sm["fold"]["t_Gyr"] - (TS if hn == "H2" else T2) / GYR, sm["fold"]["r_kpc"])
                            + " ".join("%+.3f" % x for x in sm["D_last_before_fold"]) + "; max|D| before fold " + " ".join("%.3f" % x for x in sm["Dmax_before_fold"]))
                    if sm["Dmax_last2"]: P("  %-30s maxL2 " % "" + " ".join("%.3f" % x for x in sm["Dmax_last2"]))
                    P("  %-30s ledger %s; beside (not a gate) radii %s max|D| %s; dt %.3f Myr, %d steps (largest split %d), wall reflections %d, %.0f s"
                      % ("", json.dumps({k: (round(v, 6) if isinstance(v, float) and abs(v) < 1e3 else (float("%.5e" % v) if isinstance(v, float) else v)) for k, v in led.items()}),
                         sm["beside_relaxed_radii_kpc"], ("%.3f" % bes) if bes is not None else "none", sm["dt_Myr"], sm["nsteps"], sm["nsubmax"], sm["nwall"], sm["wall_s"]))
                    if hn == "H1" and foot == "canonical" and Mb == 6e10 and qfac == 59.5:
                        ok4b = led.get("closure_rel") is not None and led["closure_rel"] <= 0.02
                        KA["KA4"].update(H1_closure_rel=led.get("closure_rel"), pass_H1=bool(ok4b))
    ok4 = KA["KA4"]["pass_kick"] and KA["KA4"].get("pass_H1", False); allpass &= ok4
    P("\nKA4 H1 identity (6e10 canonical H1): |dH - pumped| / |pumped| = %s (line 0.02) -> %s; KA4 overall %s"
      % (KA["KA4"].get("H1_closure_rel"), "PASS" if KA["KA4"].get("pass_H1") else "FAIL", "PASS" if ok4 else "FAIL"))
    KA["KA4"]["pass_"] = bool(ok4)

    # ---------------- KA5: slow switch over 200 Gyr
    P("\nKA5 slow switch (6e10, canonical, ln mu linear in time from 17.02 to 1.00 over 200 Gyr)")
    st = ST["canonical|6e+10|59.5"]; gal = st["gal"]; TL = 200 * GYR; li, lf = math.log(MU_I), math.log(MU_F["canonical"])
    res5 = evolve(gal, st["q"], st["r_i"], np.zeros(gal.n), st["S_i"], [(0.0, TL, 0)], lambda t, s: math.exp(li + (lf - li) * t / TL),
                  lambda t, s: 2 * (lf - li) / TL, gf=st["gf"], rec_dt=0.05 * GYR)
    D5 = res5["D"][-1]; w5 = float(max(abs(D5[RADS.index(x)]) for x in RAD_RC)); ok5 = w5 <= 0.01 and res5["fold"] is None; allpass &= ok5
    P("  D(end) " + " ".join("%+.4f" % x for x in D5) + "; max |D| at r <= 30 kpc = %.4f (line 0.01) -> %s; fold %s" % (w5, "PASS" if ok5 else "FAIL", res5["fold"]))
    KA["KA5"] = dict(D_end=D5.tolist(), max_rc=w5, pass_=ok5, fold=res5["fold"])

    # ---------------- KA6: convergence (half dt, twice the shells), one run per history, 6e10 canonical
    P("\nKA6 convergence (6e10, canonical): half the time step and twice the shells")
    gal2 = Gal(6e10, 3.0, "canonical", n=2 * NSH)
    q2, r2i, S2i, e2i = start_state(gal2); r2f, S2f, e2f = final_state(gal2, q2, MU_F["canonical"])
    gf2 = g_at(gal2, q2, r2f, np.array(RADS) * KPC)
    worst6 = 0.0; KA["KA6"] = dict(rows={})
    for hn in ("H1", "H2", "H3"):
        segs, mu, dml = hist(hn, MU_F["canonical"])
        res6 = evolve(gal2, q2, r2i, np.zeros(gal2.n), S2i, segs, mu, dml, frac=100.0, gf=gf2, mu_pre=(MU_I if hn == "H3" else None))
        s6 = summarize(res6, gal2); s1 = RUNS["canonical|6e+10|59.5|" + hn]
        keys = ["D_t2"] + (["D_t0", "Dmax_last2"] if (s6["fold"] is None and s1["fold"] is None) else [])
        dd = float(max(np.max(np.abs(np.array(s6[k]) - np.array(s1[k]))) for k in keys)); worst6 = max(worst6, dd)
        row = dict(max_shift=dd, compared=keys, fold_fine=s6["fold"], fold_base=s1["fold"], D_t0_fine=s6["D_t0"], Dmax_fine=s6["Dmax_last2"])
        if (s6["fold"] is None) != (s1["fold"] is None): worst6 = 1.0; row["fold_mismatch"] = True
        elif s6["fold"] is not None: row["fold_time_shift_Gyr"] = abs(s6["fold"]["t_Gyr"] - s1["fold"]["t_Gyr"]); row["fold_r_fine_base_kpc"] = [s6["fold"]["r_kpc"], s1["fold"]["r_kpc"]]
        KA["KA6"]["rows"][hn] = row
        P("  %s: largest change of a reported D (%s) = %.5f dex (line 0.005); fold fine %s / base %s%s"
          % (hn, ", ".join(keys), dd, ("%.4f Gyr at %.2f kpc" % (s6["fold"]["t_Gyr"], s6["fold"]["r_kpc"])) if s6["fold"] else "none",
             ("%.4f Gyr at %.2f kpc" % (s1["fold"]["t_Gyr"], s1["fold"]["r_kpc"])) if s1["fold"] else "none",
             ("; fold time shift %.4f Gyr" % row["fold_time_shift_Gyr"]) if "fold_time_shift_Gyr" in row else ""))
    ok6 = worst6 <= 0.005; allpass &= ok6; KA["KA6"].update(worst=worst6, pass_=ok6)
    P("  KA6 -> %s (worst %.5f)" % ("PASS" if ok6 else "FAIL", worst6))
    RES["known_answers"] = KA

    # ---------------- gates and words
    P("\nGATES (per footing)" + ("" if allpass else "  [information only: a known answer failed, so every numerical word is NOT EVALUABLE]"))
    WORDS = {}
    for foot in A0:
        for band in ("RC", "LENS"):
            passing = []; reasons = []
            for hn in ("H1", "H2", "H3"):
                okall = True
                for Mb, ah in MASSES:
                    sm = RUNS["%s|%.0e|59.5|%s" % (foot, Mb, hn)]; ok, why = gate(sm, "RC" if band == "RC" else "LENS")
                    P("  %s G-%s %s %.0e: %s" % (foot, band, hn, Mb, why)); okall &= ok
                    if not ok: reasons.append("%s %.0e %s" % (hn, Mb, why))
                if okall: passing.append(hn)
            if not allpass: w = "%s BAND: NOT EVALUABLE" % band
            elif passing: w = "%s BAND: LAYOUT REACHED (%s)" % (band, ", ".join(passing))
            else: w = "%s BAND: LAYOUT NOT REACHED (%s)" % (band, "; ".join(reasons))
            WORDS["%s|%s" % (foot, band)] = w
        sm = RUNS["%s|6e+10|59.5|H3" % foot]
        if not allpass: wd = "NOT EVALUABLE"
        elif sm["fold"] is not None: wd = "FOLD FIRST (%.3f Gyr)" % sm["fold"]["t_Gyr"]
        else: wd = ("DAMPS" if sm["A_late"] < 0.5 * sm["A_early"] else "NO DAMPING SEEN") + " (A_early %.4f, A_late %.4f dex)" % (sm["A_early"], sm["A_late"])
        WORDS["%s|DAMP" % foot] = wd
    P("")
    for k, w in WORDS.items(): P("WORD: %s %s: %s" % (k.split("|")[0], k.split("|")[1], w))
    P("Known answers all pass: %s" % allpass)
    P("Field solves stopped at the rounding floor above 1e-12 q_tot: %d, largest %.2e of q_tot (accepted up to 1e-10)" % (FLOOR[1], FLOOR[0]))
    RES["field_floor"] = dict(count=FLOOR[1], largest_rel=FLOOR[0])
    RES["words"] = WORDS; RES["all_known_answers_pass"] = bool(allpass)
    P("wall time %.1f s" % (time.time() - T_WALL))
    RES["wall_s"] = time.time() - T_WALL
    json.dump(RES, open(os.path.join(HERE, "shl1.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "shl1.out"), "w").write("\n".join(OUT) + "\n")
    return 0 if allpass else 1

def ka2_run(gal, q, rp, Sp, m, ii, tmax, disp=0.01, frac=50.0, Tform=None):
    """Displace every shell outward by disp at rest; measure the period of shells ii from upward crossings of r_rest."""
    fl = Field(gal, q, m); r = rp * (1 + disp); v = np.zeros(gal.n)
    S, s, geo, _ = fl.solve(r, Sp); a = fl.acc(r, s)
    dt = float(np.min(gal.Tstiff(rp))) / frac; nst = int(math.ceil(tmax / dt))
    prev = r[ii] - rp[ii]; cross = [[] for _ in ii]; Sprev = S.copy(); t = 0.0
    for k in range(nst):
        v += 0.5 * dt * a; r += dt * v; t += dt
        Sg = 2 * S - Sprev; Sprev = S; S, s, geo, _ = fl.solve(r, Sg); a = fl.acc(r, s); v += 0.5 * dt * a
        cur = r[ii] - rp[ii]
        for j in range(len(ii)):
            if prev[j] < 0 <= cur[j]:   # upward crossing, linear interpolation
                cross[j].append(t - dt + dt * (-prev[j]) / (cur[j] - prev[j]))
        prev = cur
    return [float(np.mean(np.diff(c))) if len(c) >= 2 else float("nan") for c in cross]

# ====================================================================================================== mutate
def mutate():
    P("SHL1 MUTATE. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
    RES = dict(lane="SHL1 MUTATE"); okall = True
    # (a) m held at mu_i throughout: |D(t0) - D(t2)| <= 1e-4 dex, every mass and footing
    P("\n(a) m held at mu_i from t_2 to t_0 (frozen: |D(t0) - D(t2)| <= 1e-4 dex)")
    RES["a"] = {}
    for foot in A0:
        for Mb, ah in MASSES:
            gal = Gal(Mb, ah, foot); q, r_i, S_i, e_i = start_state(gal); r_f, S_f, _ = final_state(gal, q, MU_F[foot])
            gf = g_at(gal, q, r_f, np.array(RADS) * KPC); segs, mu, dml = hist("CONST_I", MU_F[foot])
            res = evolve(gal, q, r_i, np.zeros(gal.n), S_i, segs, mu, dml, gf=gf)
            dd = float(np.max(np.abs(res["D"][-1] - res["D"][0]))); ok = dd <= 1e-4 and res["fold"] is None; okall &= ok
            RES["a"]["%s|%.0e" % (foot, Mb)] = dict(max_dD=dd, pass_=ok)
            P("  %-9s %.0e: max |D(t0) - D(t2)| = %.2e -> %s" % (foot, Mb, dd, "behaves as frozen" if ok else "DOES NOT"))
    # (b) dropping (1 + g/a0) from the period formula must fail KA2 at 10 kpc
    P("\n(b) period formula without the factor (1 + g/a0) must fail KA2 at 10 kpc")
    galp = Gal(6e10, None, "canonical"); rl, ql = law_state(galp); m4 = m_of(1e-4); rp, Sp, ep = static_solve(galp, ql, m4, rl)
    i10 = int(np.argmin(np.abs(rp / KPC - 10))); r10 = rp[i10]
    gN = G * galp.M / r10 ** 2; Tbad = 2 * np.pi / np.sqrt(2 * gN / r10); Tgood = galp.Tstiff(np.array([r10]))[0]
    Tm = ka2_run(galp, ql, rp, Sp, m4, [i10], tmax=6.3 * Tgood)[0]
    relb = Tm / Tbad - 1; okb = abs(relb) > 0.01; okall &= okb
    P("  shell at %.2f kpc: measured %.5f Gyr; mutated formula %.5f Gyr (rel %+.3e) -> %s; true formula rel %+.2e"
      % (r10 / KPC, Tm / GYR, Tbad / GYR, relb, "fails KA2 as frozen" if okb else "DOES NOT FAIL", Tm / Tgood - 1))
    RES["b"] = dict(T_meas_Gyr=Tm / GYR, T_mut_Gyr=Tbad / GYR, rel=relb, rel_true=Tm / Tgood - 1, pass_=okb)
    # (c) phantom force linear (W' = K P): the law's static state must not hold (KA1 fails)
    P("\n(c) linear phantom force W' = K P on the law's static state (KA1 must fail)")
    gal = Gal(6e10, 3.0, "canonical"); q, r_i, S_i, e_i = start_state(gal)
    galL = Gal(6e10, 3.0, "canonical", linear=True); galL.q0 = gal.q0
    res = evolve(galL, q, r_i, np.zeros(gal.n), None, [(T2, T2 + 5 * GYR, 0)], lambda t, s: MU_I, lambda t, s: 0.0, gf=None)
    if res["fold"] is not None:
        dev = float("inf"); P("  folds at %.3f Gyr" % res["fold"]["t_Gyr"])
    else:
        dev = float(np.max(np.abs(res["rs"] / res["rs"][0] - 1)))
    okc = dev > 1e-5; okall &= okc
    P("  max |r_i(t)/r_i(0) - 1| = %.3e (KA1 line 1e-5) -> %s; fold %s" % (dev, "KA1 fails as frozen" if okc else "DOES NOT FAIL", res["fold"]))
    RES["c"] = dict(max_rel=dev, fold=res["fold"], pass_=okc)
    P("Field solves stopped at the rounding floor above 1e-12 q_tot: %d, largest %.2e of q_tot (accepted up to 1e-10)" % (FLOOR[1], FLOOR[0]))
    P("\nMUTATE all behave as frozen: %s" % okall); P("wall time %.1f s" % (time.time() - T_WALL))
    RES["all_pass"] = bool(okall); RES["wall_s"] = time.time() - T_WALL
    json.dump(RES, open(os.path.join(HERE, "shl1_num_MUTATE.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "shl1_num_MUTATE.out"), "w").write("\n".join(OUT) + "\n")
    return 0 if okall else 1

if __name__ == "__main__":
    sys.exit(mutate() if MUTATE else main())
