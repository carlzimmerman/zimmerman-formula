"""
ECS3: the self-similar solution as tables in one chart (x = ln r, y), for the mesh programs and for case B.
V, Q, A and their derivatives in y;  Q^2 = 1 + A V;  flat ball: V = y^2 + 2y, A = 1, Q = -(y+1).
Region 1: both branches of the first stream (from ecs3_lib.region1).
Region 2, case A: the first stream alone, followed in y by the paper's equations (not by the closed form of ecs3_lib.StreamA).
Region 2, case B: both streams.
"""
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from ecs3_lib import *


# ------------------------------------------------------------------ case A, between p's past cone (Q = 1) and p's first light cone (Q = -1)
def rhs2A(y, Y, e=E0):
    """A, Q, ln h1 (H1 = h1 (1+Q)^2), x along the outgoing shell, t (swept angle) along it"""
    A, Q, L = Y[:3]
    V = (Q*Q-1)/A
    d = np.sqrt(e*e-V); z = e+d
    C = np.exp(L)*(1+Q)**2/d
    S = np.exp(L)/(2*d)*(z*z*A-(1+Q)**4/(z*z*A))          # C sinh 2 sig
    em = np.exp(L)*(1+Q)**3/(d*z*z*A)                     # C e^{-2 sig}/(1+Q)
    return [A*S, 1-2*A-C, 2/(d*z)-2*(em+S)]


def region2A(kap, e=E0, rtol=1e-13):
    N = 1-kap; Cc = N/e**2; lc = (1-Cc)/(2*(1+N))
    L0 = np.log(N/(4*e)) if N > 0 else -700.0
    ev = lambda y, Y: Y[1]+1.0
    ev.terminal = True
    c = 0.0
    sol = ode(rhs2A, c, c+200.0, [2*lc, 1.0, L0], events=ev, dense=True, rtol=rtol)
    yend = sol.t_events[0][0]
    # y is fixed up to a constant: put p's past cone where region 1 has it (flat: y = -2 and then y_inf = 0)
    return dict(sol=sol, width=yend, yinf=yend-2.0 if kap == 1.0 else None, lc=lc)


# ------------------------------------------------------------------ case B, both streams, from the mirror moment (Q = 0, y = 0 here) outwards
def mid_H(q, e=E0):
    """H of each stream at the mirror moment for q = -V/2 there, from the constraint"""
    d = np.sqrt(e*e+2*q)
    return d*(q-0.5)/(2*e*e+4*q)


def streams(A, Q, L1, L2, e=E0):
    """C and C sinh 2 sig of both streams, d, z;  e^{sig1} = z sqrt(A)/(1+Q),  e^{-sig2} = z sqrt(A)/(1-Q)"""
    V = (Q*Q-1)/A
    d = np.sqrt(e*e-V); z = e+d
    C1 = np.exp(L1)/d; C2 = np.exp(L2)/d
    a1 = z*z*A/(1+Q)**2; a2 = z*z*A/(1-Q)**2
    return V, d, z, C1, C2, a1, a2


def rhs2B(y, Y, e=E0):
    """A, Q, ln H1, ln H2, ln R"""
    A, Q, L1, L2, LR = Y
    V, d, z, C1, C2, a1, a2 = streams(A, Q, L1, L2, e)
    S = 0.5*C1*(a1-1/a1)-0.5*C2*(a2-1/a2)
    return [A*S, 1-2*A-C1-C2, 2*(1/(d*z)-A/(1+Q)), -2*(1/(d*z)-A/(1-Q)), -A/(1+Q)]


def region2B(q, e=E0, rtol=1e-12, wmax=None):
    """outwards from the mirror moment in w (dy = (1-Q^2)/(2A) dw); returns the solution and chi"""
    L = np.log(mid_H(q, e))
    def f(w, Y):
        A, Q = Y[0], Y[1]
        k = (1-Q*Q)/(2*A)
        return [k*u for u in rhs2B(Y[5], Y[:5], e)]+[k]
    e1 = lambda w, Y: 1+Y[1]-1e-13
    e2 = lambda w, Y: Y[0]-0.03
    e3 = lambda w, Y: Y[1]-0.02
    e1.terminal = True; e2.terminal = True; e3.terminal = True; e3.direction = 1
    sol = ode(f, 0.0, 1e5, [1/(2*q), 0.0, L, L, 0.0, 0.0], events=[e1, e2, e3], rtol=rtol, atol=1e-16, dense=True)
    if not len(sol.t_events[0]):
        return sol, np.nan
    A, Q, L1, L2 = sol.y[:4, -1]
    V, d, z, C1, C2, a1, a2 = streams(A, Q, L1, L2, e)
    k = -Q+0.25*((1+Q)**2*(C1*a1+C2/a2)/A-(1-Q)**2*(C1/a1+C2*a2)/A)
    return sol, k


def q_for(chi, e=E0):
    """mirror-moment q with shift chi on p's first light cone"""
    lo, hi = 0.5+1e-9, 1.2
    for _ in range(200):
        m = 0.5*(lo+hi); k = region2B(m, e)[1]
        if np.isnan(k) or k < chi:
            hi = m
            if not np.isnan(k): break
        else: lo = m
    return brentq(lambda q: region2B(q, e)[1]-chi, lo, hi, xtol=1e-15, rtol=1e-14)
