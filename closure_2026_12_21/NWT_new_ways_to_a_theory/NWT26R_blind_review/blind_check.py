#!/usr/bin/env python3
"""NWT26R blind step (written before opening NWT26's RESULT, DEPARTURES, script or outputs).
(a) growth from -lambda K^2 alone, with radiation; (b) kinetic form with the power-n range term. Information only."""
import os, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import warnings; warnings.filterwarnings("ignore")
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
h, Om, Ob = 0.674, 0.315, 0.0493; fb = Ob / Om; Or = 4.18e-5 / h**2; FG = 0.5913; CH = 2997.92458 / h   # c/H0 in Mpc
OL = 1 - Om - Or; ADEC = 1 / 1090.

def grow(lam, kM, ai=None, mode="R", rad=True, Omb=None):
    """8 pi G = 1 convention for clumping: rho = 3 Om a^-3 in units of (H_ref)^2; H^2 = rho/3/(1 + 1.5 lam).
    clock without charge keeps K uniform: (k^2/a^2 + 1.5(rho + P)) phi = -(drho + 3 dP)/2 ; delta' = -(1+w)(3 H phi + k^2 pi/a^2)."""
    k = kM * CH; m0 = 3 * Om; r0 = 3 * Or if rad else 0.; L0 = 3 * (1 - Om - (Or if rad else 0))
    if mode == "H0": L0 = 3 * (1 + 1.5 * lam) - m0 - r0      # H0 fixed too: Lambda takes the change
    HH = lambda a: math.sqrt((m0 / a**3 + r0 / a**4 + L0) / 3 / (1 + 1.5 * lam))
    if ai is None: ai = 1e-8
    fc = 1 - fb
    def f(n, y, early):
        a = math.exp(n); H = HH(a); dc, pc, db, pb, dg, pg, dn, pn = y
        rm = m0 / a**3; rr = r0 / a**4; rg = rr * FG if early else 0; rn = rr * (1 - FG) if early else 0
        dr = rm * (fc * dc + fb * db) + rg * dg + rn * dn; ph = -(dr + rg * dg + rn * dn) / 2 / (k * k / a**2 + 1.5 * (rm + 4 / 3 * rr)); q = k * k / a**2
        o = np.zeros(8); o[0] = -(3 * H * ph + q * pc); o[1] = ph
        if early:
            Rb = 0.75 * rm * fb / (rr * FG); o[4] = -4 / 3 * (3 * H * ph + q * pg); o[5] = ph + (dg / 4 + H * pg) / (1 + Rb)
            o[2] = 0.75 * o[4]; o[3] = o[5]; o[6] = -4 / 3 * (3 * H * ph + q * pn); o[7] = ph + dn / 4 + H * pn
        else: o[2] = -(3 * H * ph + q * pb); o[3] = ph
        return o / H
    H = HH(ai); d = 2 * k * k / (ai**2 * r0 / ai**4); p = -d / (12 * H)   # curvature R = 1 outside the horizon
    y0 = [0.75 * d, -d / (8 * H), 0.75 * d, p, d, p, d, p]                 # cold: pi' = phi = -d/2, pi ~ a^4
    s1 = solve_ivp(f, (math.log(ai), math.log(ADEC)), y0, args=(True,), rtol=1e-8, atol=1e-10, method="LSODA", dense_output=True)
    y = s1.y[:, -1].copy(); y[4:] = 0
    s2 = solve_ivp(f, (math.log(ADEC), 0.), y, args=(False,), rtol=1e-8, atol=1e-10, method="LSODA", dense_output=True)
    dm = lambda a: (lambda z: fc * z[0] + fb * z[2])(s2.sol(math.log(a)))
    n = np.linspace(math.log(ADEC) - 1.2, math.log(ADEC), 1500); amp = np.max(np.abs(s1.sol(n)[4]))
    return np.array([dm(1 / 3), dm(1.0)]), amp, s1, s2

P("== (a) lambda alone, universe with radiation, two fluids, decoupling at 1/1090")
base = {}
for kM in (0.05, 0.2):
    b, ab, _, _ = grow(0, kM); P(f"k {kM}: standard delta_m at z = 2 / today {b[0]:.4g} / {b[1]:.4g} per unit curvature")
    for lam in (9.2e-4, 1.3e-3):
        g, ag, _, _ = grow(lam, kM); gh, _, _, _ = grow(lam, kM, mode="H0"); r = g / b - 1; rh = gh / b - 1; ca = ag / ab - 1
        P(f"   lambda {lam:g}: fixed early curvature and physical densities {100*r[0]:.3f} / {100*r[1]:.3f} per cent; H0 fixed too (Lambda adjusts) {100*rh[0]:.3f} / {100*rh[1]:.3f}; "
          f"photon wave amplitude at decoupling changes {100*ca:+.3f}; fixed CMB amplitude gives {100*(r[0]-ca):.3f} / {100*(r[1]-ca):.3f}")
    g4 = [grow(9.2e-4, kM, ai=q)[0] / grow(0, kM, ai=q)[0] - 1 for q in (1e-8, 3e-8)]; P(f"   start at 1e-8 or 3e-8: {100*g4[0][1]:.3f} / {100*g4[1][1]:.3f} today")

P("\nSub-horizon only (no horizon entry): cold and baryons, start at a_i with delta growing as in the standard case, coupling 1.5 Om(a) (1 + 1.5 lambda)")
def sub(lam, ai, rad=True, coupled=True):
    rr = Or if rad else 0.; LL = 1 - Om - rr
    def f(n, y):
        a = math.exp(n); m, r, l = Om / a**3, rr / a**4, LL; E2 = m + r + l; q = (-1.5 * m - 2 * r) / E2; dc, vc, db, vb = y; free = (not coupled) or a > ADEC
        s = 1.5 * m / E2 * (1 + 1.5 * lam) * ((1 - fb) * dc + (fb * db if free else 0)); return [vc, s - (2 + q) * vc, vb if free else 0, (s - (2 + q) * vb) if free else 0]
    aeq = rr / Om; g = 1.0 / (1 + (aeq / ai) * 2 / 3) if rad else 1.0
    y = [1, g, 0 if coupled else 1, 0 if coupled else g]; s = solve_ivp(f, (math.log(ai), 0), y, rtol=1e-9, atol=1e-12, max_step=0.05, dense_output=True)
    return np.array([(1 - fb) * s.sol(math.log(q))[0] + fb * s.sol(math.log(q))[2] for q in (1 / 3, 1.)])
for nm, ai, rad, cp in (("radiation, coupled baryons, from 1e-5", 1e-5, True, True), ("radiation, coupled baryons, from 1e-4", 1e-4, True, True), ("radiation, from 1e-3", 1e-3, True, False),
                        ("NO radiation, single fluid, from 1e-3", 1e-3, False, False), ("NO radiation, single fluid, from 1.6e-8 (SHO30's start at k = 0.05)", 1.6e-8, False, False)):
    r = 100 * (sub(9.2e-4, ai, rad, cp) / sub(0, ai, rad, cp) - 1); P(f"   {nm}: {r[0]:.3f} / {r[1]:.3f} per cent at z = 2 / today")

P("\nSHO30's own set-up repeated (its run(), law off = constant W floor, no radiation, single dust, from k-horizon epoch)")
def run30(kH, lam0, W, x0=0.05):
    alp = 2 * W / (1 + W); r00 = 3 * Om; ai = Om * (x0 / kH)**2; k2 = kH * kH; HHf = lambda a: math.sqrt((Om / a**3 + 1 - Om) / (1 + 1.5 * lam0))
    def f(n, y):
        a = math.exp(n); H = HHf(a); S, u, p, q, d = y; pd = q / (a * alp); Sd = lam0 * u / (2 * (2 + 3 * lam0) * a**3); r = r00 / a**3
        return np.array([Sd, 2 * a * k2 * (pd + S + H * p), pd, -2 * a * Sd - 3 * lam0 * a * r * p / (2 + 3 * lam0), 2 * Sd / lam0 - k2 * p / a**2]) / H
    s = solve_ivp(f, (math.log(ai), 0), [1., 0, 0, 0, 0], method="Radau", rtol=1e-8, atol=1e-11, dense_output=True); return np.array([abs(s.sol(math.log(q))[4]) for q in (1 / 3, 1.)])
for kM in (0.05, 0.2):
    kH = kM * CH; ref = run30(kH, 1e-7, 2e-3)
    for lam in (9.2e-4, 1.3e-3, 4e-3):
        P(f"   k {kM}, lambda {lam:g}: " + "; ".join(f"W floor {W:g}: {100*(q[0]/ref[0]-1):.2f} / {100*(q[1]/ref[1]-1):.2f}" for W in (2e-3, 2e-4, 2e-5) for q in [run30(kH, lam, W)]) + "   (per cent, z = 2 / today)")

P("\n== (b) kinetic form with -xi K0^2 (K/K0)^n eta^2")
n, e, K, et, l, s, q = sp.symbols("n e K eta lambda s q", positive=True); dK, de = sp.symbols("dK de", real=True); K0 = sp.symbols("K0", positive=True); x = sp.symbols("x"); xi = e * (K / K0)**(2 - n)
T = xi * K0**2 * ((K + x * dK) / K0)**n * (et + x * de)**2; Q = sp.simplify(sp.diff(T, x, 2).subs(x, 0) / 2); Q = sp.expand(sp.powsimp(Q.subs(K0, K)))
P(f"   minus the second variation, e = xi E^(n-2): {sp.factor(Q)}")
full = l * dK**2 + Q + s * q**2 * de**2; sol = sp.solve(sp.diff(full, de), de)[0]; leff = sp.simplify(sp.expand(full.subs(de, sol)) / dK**2)
P(f"   with the gradient term s q^2 deta^2 (s = 2/W along the field) and deta eliminated: lambda_eff = {sp.simplify(leff)}")
P(f"   q -> 0: {sp.factor(leff.subs(q, 0))};  q -> infinity: {sp.factor(sp.limit(leff, q, sp.oo))}")
P("   So: positive at all wavelengths if and only if lambda > n(n+1)/2 xi E^(n-2) eta^2. Short waves are always positive; the loss is at waves longer than about the law's reach.")
nn, EE = 10, lambda z: math.sqrt(0.315 * (1 + z)**3 + 0.685)
P("   Depth at which positivity goes, lambda 9.2e-4, xi 1e4 (illustration): " + "; ".join(f"n {m} z {z}: eta {math.sqrt(9.2e-4 / (m*(m+1)/2 * 1e4 * EE(z)**(m-2))):.1e}" for m in (4, 8, 10, 12) for z in (0, 1, 2.5)))
P("   Uniform clock momentum in a well: 2 lambda K + n xi K0 (K/K0)^(n-1) eta^2 = 2 lambda K_cosmic, so dK/K = -(n/2) e eta^2/lambda for small values: -1/(n+1) at the line above. The left side is monotonic in K only as in")
P("   d/dK > 0, always true at fixed eta; the reaction of eta to K is what turns the sign.")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "blind_check.out"), "w").write("\n".join(OUT) + "\n")
