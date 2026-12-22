#!/usr/bin/env python3
"""Audit of OVL1 light: round static problem with the range term by Newton steps on the flux balance of a grid (boundary-value problem, corner smoothed and shrunk); the lane shoots from the centre.
   Only the halo masses, the mass profile and K(eta) come from the lane's class; prints only.   python3 -W ignore -B light_round.py"""
import os, sys, math
import numpy as np
from scipy.linalg import solve_banded
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.join(HERE, ".."); sys.path.insert(0, LANE); FN = os.path.join(LANE, "ovl1_round.py"); sys.argv = ["x"]
src = open(FN).read(); R_ = {"__file__": FN, "__name__": "lib"}; exec(compile(src[:src.index('P(f"OVL1 part B, round systems')].replace("np.geomspace(1e-11, 1e-3, 240)", "np.geomspace(1e-16, 1e-3, 400)"), FN, "exec"), R_)
Round, M200, GM = R_["Round"], R_["M200"], R_["GM"]; F1 = lambda t: t * t / (1 + t); law = lambda b: b / 2 + np.sqrt(b * b / 4 + b)


def ofu(N, u):
    """y >= 0 with y/(1+y) + F1(y+u) = N, by bisection; u >= 0, a0 = 1"""
    lo, hi = np.zeros_like(N), N.copy()
    for _ in range(70):
        m = (lo + hi) / 2; b = m / (1 + m) + F1(m + u) > N; hi = np.where(b, m, hi); lo = np.where(b, lo, m)
    return (lo + hi) / 2


def solve(w, frozenK=False, n=1600):
    a0 = w.a0; t = np.linspace(math.log(1e-3), math.log(30), n); r = np.exp(t); d = t[1] - t[0]; rm = np.exp((t[1:] + t[:-1]) / 2)
    b = np.array([GM * w.Mb(x) for x in rm]) / rm ** 2 / a0; c = np.array([GM * w.Mc(x) for x in rm]) / rm ** 2 / a0; N = b + c; b0 = np.array([GM * w.Mb(x) for x in r]) / a0
    Eb = w.eb / a0; m2 = w.Teb / w.eb if frozenK else None                                         # Te = 2 m^2 eta; range term in the flux: Int (Te - Teb)/4 r^2 dr
    V = lambda x: ((m2 * x) if frozenK else (w.Te((x + Eb) * a0) - w.Teb) / a0) / 4; dV = lambda x: (np.full_like(x, m2) if frozenK else w.Tee((x + Eb) * a0)) / 4
    x = -np.array([np.trapz(np.maximum(law(b) - N, 0)[i:] * np.exp(-rm[i:] / .5), rm[i:]) if i < n - 2 else 0 for i in range(n)]); vol = r ** 3 * d; vol[0] /= 2; vol[-1] /= 2; src = np.diff(np.r_[0, rm ** 2 * b, b0[-1]]); src[0] = rm[0] ** 2 * b[0]; src[-1] = 0.0; src[-1] = b0[-1] - rm[-1] ** 2 * b[-1]
    def flux(u, ep):
        au = np.sqrt(u * u + ep * ep); y = ofu(N, au - ep); T = y + au - ep; f = F1(T); d1 = 1 - 1 / (1 + T) ** 2; cy = 1 / (1 + y) ** 2; dT = cy / (cy + d1); return f * u / au, d1 * dT * (u / au) ** 2 + f * ep * ep / au ** 3, y, T
    # balance on shell i: r^2 P(i+1/2) - r^2 P(i-1/2) = d(GM_b) + V vol; outermost: P = its own value from the balance -> natural condition P_out = GM_b/r^2 there replaced by eta -> eta_bar
    for ep in 10.0 ** np.arange(-3, -8.1, -0.5):
        for it in range(200):
            u = np.diff(x) / (d * rm); P, dP, y, T = flux(u, ep); J = rm ** 2 * P; g = np.zeros(n); g[:-1] += J; g[1:] -= J; g -= src + V(x) * vol; g[-1] = -x[-1]; k = rm ** 2 * dP / (d * rm); A = np.zeros((3, n)); A[1, :-1] -= k; A[0, 1:] += k; A[1, 1:] -= k; A[2, :-1] += k; A[1] -= dV(x) * vol; A[1, -1] = -1; A[2, -2] = 0; g_ = -g; dx = solve_banded((1, 1), A, g_); s = 1.0; n0 = np.abs(g).sum()
            for _ in range(30):
                xn = x + s * dx; un = np.diff(xn) / (d * rm); Jn = rm ** 2 * flux(un, ep)[0]; gn = np.zeros(n); gn[:-1] += Jn; gn[1:] -= Jn; gn -= src + V(xn) * vol; gn[-1] = -xn[-1]
                if np.abs(gn).sum() < n0: break
                s /= 2
            x = xn
            if np.abs(gn).sum() < 1e-11 * b0[-1]: break
    u = np.diff(x) / (d * rm); P, dP, y, T = flux(u, ep); return rm, y + np.abs(u) * np.sign(u + 1e-300), np.maximum(law(b), N), np.abs(gn).sum() / b0[-1]


if __name__ == "__main__":
    for f, n, xi in (("canonical", 8, 1.29e4), ("canonical", 4, 1.3e6), ("alt", 4, 7e5)):
        for M in (1e11, 1e10):
            w = Round(f, n, 0.2, M, 2e-3, M200(M), xi=xi); th = Round(f, n, 0.2, M, 2e-3, M200(M), xi=xi).solve(); R = (0.05, 0.1, 0.2, 0.3, 0.5, 1.0)
            for tag, fk in (("own", False), ("own, K held at its background value (as in the web)", True)):
                r, tot, rule, res = solve(w, fk); print(f"[{f}] n {n} xi {xi:.3g}, {M:.0e} Msun, z 0.2, total pull over the rule at {R} Mpc: {tag} " + " / ".join(f"{np.interp(math.log(q), np.log(r), tot / rule):.3f}" for q in R) + (f"; lane " + " / ".join(f"{th.at(q):.3f}" for q in R) if not fk else "") + f" (balance {res:.0e})", flush=True)
