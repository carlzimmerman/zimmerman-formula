#!/usr/bin/env python3
"""SHK1 exact Riemann solutions (KA1, KA2). Planar barotropic system, exact EOS pieces (no tables).
 - hull_solve: closure A (charge + momentum) by the convex-hull (Liu / Wendroff) construction on the Lagrangian
   p-system p(tau), tau = 1/Pi: 1-wave tau_L -> tau: lower convex envelope if tau > tau_L, upper concave if
   tau < tau_L; 2-wave mirror-wise; chords are shocks, graph contact is rarefaction; u jumps by int sqrt(-e') dtau.
 - lax_solve: closure A or B with Lax shocks and rarefactions only (valid where every wave is genuinely nonlinear);
   B's Hugoniot: [v]^2 = 2 [h][Pi] / (Pi_1 + Pi_2), A's: [v]^2 = [p][Pi] / (Pi_1 Pi_2).
 - sod_closed: isentropic gamma = 1.4 Sod by its closed form (rarefaction 2c/(gamma-1), A shock).
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

NG = 20001


def _lower_hull(x, y):
    H = []
    for i in range(len(x)):
        while len(H) >= 2:
            j, k = H[-2], H[-1]
            if (x[k] - x[j]) * (y[i] - y[j]) - (y[k] - y[j]) * (x[i] - x[j]) <= 0:
                H.pop()
            else:
                break
        H.append(i)
    return H


def envelope(E, tA, tB, kind):
    """vertices of the lower ('lo') / upper ('up') envelope of p(tau) on [min, max], traversed from tA to tB.
    returns list of (tau, p, index span)"""
    lo, hi = min(tA, tB), max(tA, tB)
    x = np.linspace(lo, hi, NG); y = E.p(1.0 / x)
    H = _lower_hull(x, y if kind == "lo" else -y)
    V = [(x[i], y[i], i) for i in H]
    return V if tB >= tA else V[::-1]


def wave(E, tA, uA, tB, fam):
    """state (tA, uA) on the left of a family-fam wave to tau tB on its right (fam 1); for fam 2 (tA left,
    tB right) too. Returns u on the right and the segment list [(S_euler, tau_after, u_after, span)]."""
    if fam == 1: kind = "lo" if tB > tA else "up"
    else: kind = "up" if tB > tA else "lo"
    if tA == tB: return uA, []
    V = envelope(E, tA, tB, kind)
    u = uA; segs = []
    for (t1, p1, i1), (t2, p2, i2) in zip(V[:-1], V[1:]):
        m = np.sqrt(max(-(p2 - p1) / (t2 - t1), 0.0))
        lam = -m if fam == 1 else m
        S = u + lam * t1
        du = m * (t2 - t1) if fam == 1 else -m * (t2 - t1)
        u = u + du
        segs.append((S, t2, u, abs(i2 - i1)))
    return u, segs


def hull_solve(E, PL, uL, PR, uR):
    tL, tR = 1.0 / PL, 1.0 / PR

    def f(ts):
        u1, _ = wave(E, tL, uL, ts, 1)
        # 2-wave from ts (left) to tR (right): u_R = u* + du  ->  u* = uR - du
        uu, _ = wave(E, ts, 0.0, tR, 2)
        return u1 - (uR - uu)
    a, b = 0.05 * min(tL, tR), 20.0 * max(tL, tR)
    for _ in range(70):
        m = 0.5 * (a + b)
        if f(m) > 0: b = m
        else: a = m
    ts = 0.5 * (a + b)
    u1, s1 = wave(E, tL, uL, ts, 1)
    uu, s2 = wave(E, ts, u1, tR, 2)
    # sample list: (speed, Pi, u) of the state to the right of each speed
    samp = [(S, 1.0 / t, u) for S, t, u, _ in s1] + []
    # for the 2-wave, segment k carries the state AFTER it; the state before the first 2-segment is the star
    samp2 = [(S, 1.0 / t, u) for S, t, u, _ in s2]
    info = dict(Pi_star=1.0 / ts, u_star=u1, u_check=uu - uR)
    comp = {}
    for nm, s in (("1", s1), ("2", s2)):
        span = sum(sp for *_, sp in s)
        sh = sum(sp for *_, sp in s if sp > 10); rar = sum(sp for *_, sp in s if sp <= 10)
        comp[nm] = dict(shock_frac=sh / max(span, 1), rar_frac=rar / max(span, 1),
                        composite=bool(sh > 0.01 * span and rar > 0.01 * span),
                        nshock=int(sum(1 for *_, sp in s if sp > 10)))
    info["waves"] = comp
    return (PL, uL), samp, (1.0 / ts, u1), samp2, (PR, uR), info


def sample_hull(sol, xi):
    (PL, uL), s1, (Ps, us), s2, (PR, uR), _ = sol
    sp = [S for S, _, _ in s1] + [S for S, _, _ in s2]
    st = [(P, u) for _, P, u in s1] + [(P, u) for _, P, u in s2]
    sp = np.array(sp)
    mono = bool(np.all(np.diff(sp) >= -1e-9))
    # state left of first speed = L; after k-th speed = st[k]
    k = np.searchsorted(sp, xi, side="right")
    Pall = np.array([PL] + [p for p, _ in st]); Uall = np.array([uL] + [u for _, u in st])
    return Pall[k], Uall[k], mono


def phi_diff(E, P1, P2):
    """int_{P1}^{P2} c / Pi dPi."""
    return quad(lambda P: float(E.c(np.array([P]))[0]) / P, P1, P2, limit=400, epsabs=1e-13, epsrel=1e-12)[0]


def lax_solve(E, closure, PL, uL, PR, uR):
    hL, hR = float(E.h(np.array([PL]))[0]), float(E.h(np.array([PR]))[0])
    pL, pR = float(E.p(np.array([PL]))[0]), float(E.p(np.array([PR]))[0])

    def jump(P, P0, h0, p0):
        h, p = float(E.h(np.array([P]))[0]), float(E.p(np.array([P]))[0])
        if closure == "A": return np.sqrt(max((p - p0) * (P - P0) / (P * P0), 0.0))
        return np.sqrt(max(2.0 * (h - h0) * (P - P0) / (P + P0), 0.0))

    def u1(P): return uL - jump(P, PL, hL, pL) if P > PL else uL + phi_diff(E, P, PL)
    def u2(P): return uR + jump(P, PR, hR, pR) if P > PR else uR - phi_diff(E, P, PR)
    Ps = brentq(lambda P: u1(P) - u2(P), 1e-8, 50.0, xtol=1e-14, rtol=1e-14)
    us = u1(Ps)
    c = lambda P: float(E.c(np.array([P]))[0])
    W = []
    lax_ok = True
    if Ps > PL:
        s = (Ps * us - PL * uL) / (Ps - PL); W.append(("shock", s, s)); lax_ok &= (uL - c(PL) > s > us - c(Ps))
    else:
        W.append(("rar", uL - c(PL), us - c(Ps)))
    if Ps > PR:
        s = (PR * uR - Ps * us) / (PR - Ps); W.append(("shock", s, s)); lax_ok &= (us + c(Ps) > s > uR + c(PR))
    else:
        W.append(("rar", us + c(Ps), uR + c(PR)))
    return dict(PL=PL, uL=uL, PR=PR, uR=uR, Ps=Ps, us=us, W=W, lax_ok=bool(lax_ok), closure=closure)


def _fan(E, P0, u0, P1, sgn):
    """fan from P0 (state u0) to P1: invariant v + sgn*phi const (sgn +1: 1-fan, -1: 2-fan); returns speed and
    state tables along the fan (speed v - c for 1, v + c for 2), sorted by speed."""
    Pg = np.linspace(P0, P1, 200001)
    g = E.c(Pg) / Pg
    ph = np.concatenate([[0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(Pg))])   # int_{P0}^{P} c/Pi
    v = u0 - sgn * ph
    sp = v - E.c(Pg) if sgn > 0 else v + E.c(Pg)
    o = np.argsort(sp)
    return sp[o], Pg[o], v[o]


def sample_lax(E, sol, xi):
    PL, uL, PR, uR, Ps, us = (sol[k] for k in ("PL", "uL", "PR", "uR", "Ps", "us"))
    (k1, a1, b1), (k2, a2, b2) = sol["W"]
    P = np.full_like(xi, PR); U = np.full_like(xi, uR)
    m = xi < a1; P[m], U[m] = PL, uL
    m = (xi >= b1) & (xi < a2); P[m], U[m] = Ps, us
    if k1 == "rar":
        m = (xi >= a1) & (xi < b1)
        sp, Pg, vg = _fan(E, PL, uL, Ps, +1); P[m] = np.interp(xi[m], sp, Pg); U[m] = np.interp(xi[m], sp, vg)
    if k2 == "rar":
        m = (xi >= a2) & (xi < b2)
        sp, Pg, vg = _fan(E, PR, uR, Ps, -1); P[m] = np.interp(xi[m], sp, Pg); U[m] = np.interp(xi[m], sp, vg)
    return P, U


def sod_closed(PL=1.0, PR=0.125, g=1.4, t=0.2, x=None):
    """isentropic p = Pi^g, A shock, closed-form rarefaction (2 c / (g - 1)). Returns star state and sampler."""
    c = lambda P: np.sqrt(g * P ** (g - 1))
    p = lambda P: P ** g
    f = lambda P: (2 / (g - 1)) * (c(PL) - c(P)) - np.sqrt((p(P) - p(PR)) * (P - PR) / (P * PR))
    Ps = brentq(f, PR * 1.0000001, PL, xtol=1e-15, rtol=1e-15)
    us = (2 / (g - 1)) * (c(PL) - c(Ps))
    s = Ps * us / (Ps - PR)
    if x is None: return Ps, us
    xi = x / t
    P = np.where(xi < -c(PL), PL, 0.0); U = np.zeros_like(xi)
    fan = (xi >= -c(PL)) & (xi < us - c(Ps))
    # in the fan: u - c = xi, u + 2c/(g-1) = 2 c_L/(g-1)  ->  c = (2 c_L/(g-1) - xi) / (1 + 2/(g-1))
    cf = (2 * c(PL) / (g - 1) - xi[fan]) / (1 + 2 / (g - 1))
    P[fan] = (cf ** 2 / g) ** (1 / (g - 1)); U[fan] = xi[fan] + cf
    mid = (xi >= us - c(Ps)) & (xi < s); P[mid] = Ps; U[mid] = us
    P[xi >= s] = PR
    return P, U
