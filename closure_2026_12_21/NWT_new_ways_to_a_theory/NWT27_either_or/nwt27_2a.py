#!/usr/bin/env python3
"""NWT27 step 2a: a potential V(eta) without K in NWT9's action. The statement the frozen file asks for, plus static solutions as INFORMATION.
    nice -n 10 python3 -B nwt27_2a.py   -> nwt27_2a.out / .json     (exit 0 iff the controls pass)
lap phi = 4 pi G rho_b + V'(eta)/4 + 4.5 xi (H0/c)^2 eta, grad eta = W(|grad phi|/a0) grad phi, V = K0^2 eta^2 (eta/eta_*)^(m-2).
Solved as a boundary-value problem (Newton on a log grid; the discrete problem is convex), not by shooting: DEPARTURES D3.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
import numpy as np, sympy as sp
from scipy.linalg import solve_banded
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = []; BAD = []; RES = {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def control(n, ok, m_):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m_}")
    if not ok: BAD.append(n)
G, MS, C, MPC = 6.6743e-11, 1.98892e30, 2.99792458e8, 3.0856775814913673e22; H0 = 67.4e3 / MPC; hc2 = (H0 / C) ** 2; OC = 0.2645
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
R = np.geomspace(3e-3, 30, 600) * MPC; dR = np.diff(R); RM = np.sqrt(R[1:] * R[:-1]); N = len(R); h = math.log(R[1] / R[0]); vol = h * R[:-1] ** 3 / G
pull = lambda M, a0: (lambda g: np.sqrt(g * g / 4 + a0 * g) - g / 2)(G * M / RM ** 2)                         # the law's extra pull
class Term:
    """added source of lap phi at d = eta - eta_0 (SI, (m/s)^2); m = 2 gives nothing new, so controls use xi only"""
    def __init__(s, m, es, xi=0.0, e0=0.0): s.m, s.es, s.xi, s.e0, s.k = m, es, xi, e0, m * 9 / 4 * hc2
    def V1(s, e): return s.k * e * np.abs(e / s.es) ** (s.m - 2)
    def f(s, d): return s.V1(s.e0 + d) - s.V1(s.e0) + 4.5 * s.xi * hc2 * d
    def U(s, e): return s.k * e * e / s.m * np.abs(e / s.es) ** (s.m - 2)
    def F(s, d): return s.U(s.e0 + d) - s.U(s.e0) - s.V1(s.e0) * d + 2.25 * s.xi * hc2 * d * d
    def df(s, d): return s.k * (s.m - 1) * np.abs((s.e0 + d) / s.es) ** (s.m - 2) + 4.5 * s.xi * hc2 + 0 * d
EPS = 1e-7                                                                                                     # flux floor: keeps the equation regular where the screened field dies out exactly (p = 0)
def solve(Mb, a0, term):
    """extra pull at RM; Mb = enclosed baryons (kg) at RM. Minimum of a convex energy: damped Newton with a decrease test, the term's strength raised in steps"""
    e = np.concatenate([-np.cumsum((pull(Mb, a0) * dR)[::-1])[::-1], [0.0]]); dMb = np.concatenate([[Mb[0]], np.diff(Mb)]); c = RM ** 2 / G; ea = EPS * a0
    flux = lambda p: c * p * (np.abs(p) + ea) / (a0 - np.abs(p)); W = lambda q: -q * q / 2 - (a0 + ea) * q - a0 * (a0 + ea) * np.log1p(-q / a0)   # W' = q (q + ea)/(a0 - q)
    grad = lambda e, A: (lambda F: F - np.concatenate([[0.0], F[:-1]]) - dMb - A * vol * term.f(e[:-1]))(flux(np.diff(e) / dR))
    for A in np.geomspace(1e-6, 1, 7):
        en_ = lambda e: float((c * dR * W(np.abs(np.diff(e) / dR))).sum() + (dMb * e[:-1]).sum() + A * (vol * term.F(e[:-1])).sum())
        for it in range(400):
            r = grad(e, A); q = np.abs(np.diff(e) / dR); dF = c * ((2 * q + ea) * (a0 - q) + q * (q + ea)) / (a0 - q) ** 2 / dR; ab = np.zeros((3, N - 1))
            ab[1] = -dF - np.concatenate([[0], dF[:-1]]) - A * vol * term.df(e[:-1]); ab[0, 1:] = dF[:-1]; ab[2, :-1] = dF[:-1]
            de = np.concatenate([solve_banded((1, 1), ab, -r), [0.0]]); s = 1.0; E0 = en_(e); sl = float((-r * de[:-1]).sum())
            while s > 1e-12:
                en = e + s * de
                if (np.abs(np.diff(en) / dR) < a0).all() and en_(en) <= E0 + 1e-4 * s * sl + 1e-13 * abs(E0): break
                s *= 0.5
            e = en
            if s == 1.0 and np.abs(de).max() < 1e-8 * np.abs(e).max(): break
    return np.diff(e) / dR, e, float(np.abs(np.cumsum(grad(e, 1.0))).max() / Mb[-1])
pt = lambda M: np.full(N - 1, M * MS)
def beta(M, rc, cut):
    f = lambda x: x - np.arctan(x); return M * MS * f(np.minimum(RM / MPC, cut) / rc) / f(cut / rc)
at = lambda y, r: float(np.interp(math.log(r), np.log(RM / MPC), y))
if __name__ == "__main__":
    P("NWT27 step 2a. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled\n\n== 1. The statement")
    K, eta, K0, et, xi, lam, mm = sp.symbols("K eta K0 eta_s xi lambda m", positive=True); V = K0 ** 2 * eta ** 2 * (eta / et) ** (mm - 2); L0 = -lam * K ** 2 - xi * K ** 2 * eta ** 2
    D = sp.hessian(L0 - V, (K, eta)) - sp.hessian(L0, (K, eta)); control("no_K", sp.simplify(D[0, 0]) == 0 and sp.simplify(D[0, 1]) == 0, "V changes neither the K K nor the K eta entry of the second variation: the kinetic form is NWT9's, on the uniform background and in every well")
    control("mass_sign", sp.simplify(sp.diff(V, eta, 2) / (mm * (mm - 1) * K0 ** 2 * (eta / et) ** (mm - 2)) - 1) == 0, "V'' = m (m-1) K0^2 (eta/eta_*)^(m-2) > 0: it only stiffens eta")
    P("   So the condition stays NWT9's: lambda k^2 > 8 pi G rho, and with the range term lambda > 3 xi eta^2. V adds no condition of its own.\n\n== 2. Controls")
    nw = {f: float(l.split("m <=")[1].split(";")[0]) for l in open(os.path.join(HERE, "..", "NWT26_shrinking_reach", "nwt26.out")) for f in A0 if l.startswith(f"[{f}] reach 1.0 Mpc needs m <=")}
    for f, a0 in A0.items():
        t = Term(2, 1.0, nw[f]); t.k = 0.0; M = pt(1e11); p, e, r = solve(M, a0, t); q = at(p / pull(M, a0), 1.0); control(f"quadratic_{f}", abs(q - 0.9) < 0.01, f"NWT26's edge value {nw[f]:.2e} of the K^2 term alone: the law at 1 Mpc is {q:.4f} of full (0.90 there, by shooting); residual {r:.0e}")
    SRC = {"lg 9.5": pt(10 ** 9.5), "lg 10.75": pt(10 ** 10.75), "lg 11.3": pt(10 ** 11.3), "group 13": beta(1e13, .05, 1.0), "cluster 14": beta(1e14, .1, 2.0), "cluster 14 point": pt(1e14)}
    gal = (RM / MPC <= .3) & (RM / MPC >= .005); clu = (RM / MPC >= .3) & (RM / MPC <= 2.0); VS = {f: {} for f in A0}
    def bg(m, es, xi0):                                                                                         # uniform background, c = 1: 2 xi K0^2 eta + V'(eta) = 16 pi G rho_c exp(-eta)
        es = es / C ** 2; return brentq(lambda x: 18 * xi0 * x + 9 * m * x * (x / es) ** (m - 2) - 6 * OC * math.exp(-x), 1e-14, 1, xtol=1e-16) * C ** 2
    LO = {4: 6.5, 6: 8.5, 8: 9.0}
    P("\n== 3. INFORMATION. Pass = extra pull >= 0.90 of the law's to 300 kpc in the three galaxies and <= 0.10 of it from 0.3 to 2 Mpc in the cluster")
    X1 = {"canonical": 2.9e4, "alt": 2.7e4}; X0 = {"canonical": 0.0, "alt": 0.0}
    for lab, x0, off in (("primary: no range term, eta zero far away", X0, False), ("range term at NWT9's 1 Mpc value", X1, False), ("no range term, on the uniform background V itself sets", X0, True), ("range term and its background", X1, True)):
        for f, a0 in A0.items():
            for m in (4, 6, 8):
                oks = []; seen = {}
                def one(les, names):
                    es = 10 ** les; e0 = bg(m, es, x0[f]) if off else 0.0; o = {}; t = Term(m, es, x0[f], e0)
                    for n in names: M = SRC[n]; p, e, r = solve(M, a0, t); q = p / pull(M, a0); o[n] = dict(gmin=float(q[gal].min()), cmax=float(q[clu].max()), r=r, at=[at(q, x) for x in (.3, .5, 1.0)], sun=float(np.interp(math.log(8e-3), np.log(R / MPC), e)))
                    g, c = min(o[k]["gmin"] for k in names if k.startswith("lg")), o["cluster 14"]["cmax"]; return max(0.9 - g, 0) + max(c - 0.1, 0), float(les), g, c, o, e0, max(v["r"] for v in o.values()), t
                for les in np.arange(LO[m], 11.51, 0.5): seen[float(les)] = one(les, ("lg 11.3", "cluster 14"))            # the deepest galaxy and the cluster; all six sources at the best value
                b0 = min(seen, key=lambda k: seen[k][0])
                for les in (b0 - .25, b0 + .25): seen[les] = one(les, ("lg 11.3", "cluster 14"))
                oks = [k for k, v in seen.items() if v[0] == 0]; best = one(min(seen, key=lambda k: seen[k][0]), SRC)
                s, les, g, c, o, e0, worst, t = best; xe = m * (m - 1) / 2 * (e0 / 10 ** les) ** (m - 2) + x0[f]
                P(f"[{f}] {lab}; m {m}: " + (f"meets both for lg eta_* {min(oks):.2f} to {max(oks):.2f}" if oks else "never both") + f"; best lg eta_* {les:.2f} (sqrt {math.sqrt(10**les)/1e3:.0f} km/s): galaxies least {g:.3f}, cluster most {c:.3f} (point {o['cluster 14 point']['cmax']:.3f}), group at 0.3 / 0.5 / 1 Mpc " + " / ".join(f"{x:.2f}" for x in o['group 13']['at']) + f"; residual {worst:.0e}" + (f"; eta_0 {e0/C**2:.1e}, equivalent xi today {xe:.1e}" if off else ""))
                RES[f"{lab}|{f}|{m}"] = dict(ok=oks, best=les, g=g, c=c, eta0=e0 / C ** 2, xi_eff=xe)
                if lab.startswith("primary"): t = Term(m, 10 ** les); VS[f][m] = (abs(float(t.f(o["lg 10.75"]["sun"]))), float(t.df(o["lg 10.75"]["sun"])))
    P("\n== 4. Planets and preferred frame, at the best eta_* of the primary rows")
    for f in A0: P(f"[{f}] " + "; ".join(f"m {m}: V'/4 at 8 kpc from a galaxy of lg M_b 10.75 {a:.1e} s^-2 (line for a tide 5e-27), mass^2 of eta x (1 AU)^2 {b*1.496e11**2:.0e}" for m, (a, b) in VS[f].items()))
    P("   V holds no time derivative, no K and no shift: alpha1 and alpha2 could change only through the last number.")
    json.dump(RES, open(os.path.join(HERE, "nwt27_2a.json"), "w"), indent=0, default=float); open(os.path.join(HERE, "nwt27_2a.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
