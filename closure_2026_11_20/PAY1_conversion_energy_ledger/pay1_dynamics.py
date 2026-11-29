#!/usr/bin/env python3
"""PAY1 stage A, known answer KA4 (FROZEN_CRITERIA.md section 5): held shells released from rest off equilibrium.

Units r_M, M_b, a0, eps0 (G = M_b = a0 = 1). X_s = 5, N = 200 held shells of equal mass m; point-mass baryons, no free charge.

Force per unit mass on a held shell (section 1): -1/x^2 from the baryons plus the held charge's net self term -g_h + A = -w + w/(1 - w)
(w = g_h / a0). Across a thin shell w runs from w_- = M_in / x^2 to w_+ = (M_in + m) / x^2, so the force averaged over the shell's
own mass is the secant  [Phi(w_+) - Phi(w_-)] / (w_+ - w_-),  Phi(w) = -w^2/2 - w - ln(1 - w)  (Phi' = -w + w/(1 - w)).
CONVENTION USED: that exact shell average (the 'held mass strictly inside plus half its own shell' midpoint rule is its second-order
approximation; it is not energy-consistent and is not used for the line).
Energy: kinetic + E_bh + U_rep, E_bh = -sum m/x_i, U_rep = Int Phi(M(<x)/x^2) x^2 dx evaluated EXACTLY for the piecewise-constant
enclosed mass (closed-form antiderivative per interval, checked against quadrature). Twin: kinetic + E_bh + E_hhN (Newtonian
self-energy of the same piecewise mass), which must NOT be conserved. Line: PASS if drift <= 1e-6 and twin drift >= 1e-3.

PART 1 is KA4 as the criteria state it: shells from the centre (mass coordinates 0 .. X_s), equilibrium radii of the capped
profile, x 1.2 (then 1.1). The run stops if any shell's outer face reaches w_+ = 1 (the support's edge, g_h = a0).
PART 2 (SUPPLEMENTARY, NOT KA4): the same test with the held charge inside x_c kept as a static core in its continuum equilibrium,
shells only outside it, each started at x_c + amp (x_eq - x_c) from rest (x_eq the discrete equilibrium; the displacement is measured
from the core's edge so the innermost shell cannot fall through it); declared ladder x_c = 1 then 2, amp 1.2 then 1.1. A first form
of PART 2 (start at amp x_eq) was run once and stopped within 1 to 3.6 time units when the innermost shell fell through the core's
edge (energy drift <= 7e-12 up to the stop); that form is recorded in the .out. Reported for the lead; it does not replace KA4.

  python3 -I pay1_dynamics.py -> pay1_dynamics.json / .out
kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import os, json, math, time, warnings
warnings.filterwarnings("ignore")
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
T0 = time.time()
XS, N = 5.0, 200
WEDGE = 1 - 1e-9

def Phi(w): return -0.5 * w * w - w - np.log1p(-w)
def Xof(x): return 2 * x * x / (math.sqrt(1 + 4 * x * x) + 1)

def F_anti(x, M):
    """antiderivative of Phi(M/x^2) x^2 that vanishes as x -> infinity (x > sqrt(M))."""
    sM = math.sqrt(M)
    return M * M / (2 * x) - M * x / 3 - x ** 3 / 3 * math.log1p(-M / x ** 2) + M ** 1.5 / 3 * math.log1p(-2 * sM / (x + sM))

class System:
    def __init__(self, xc):
        self.xc = xc; self.Mc = Xof(xc) if xc > 0 else 0.0
        self.m = (XS - self.Mc) / N
        self.Min = self.Mc + np.arange(N) * self.m; self.Mout = self.Min + self.m
    def acc(self, x):
        wm = self.Min / x ** 2; wp = self.Mout / x ** 2
        if np.any(wp >= 1): return np.full_like(x, np.nan)
        s = np.where(wm > 0, (Phi(wp) - Phi(np.where(wm > 0, wm, 0.0))) / (wp - wm), Phi(wp) / np.maximum(wp, 1e-300))
        return -1 / x ** 2 + s
    def U_rep(self, x):
        U = 0.0
        if self.Mc > 0: U += F_anti(x[0], self.Mc) - F_anti(self.xc, self.Mc)       # (x_c, x_0): the core's mass alone (varies as x_0 moves)
        for k in range(N - 1): U += F_anti(x[k + 1], self.Mout[k]) - F_anti(x[k], self.Mout[k])
        return U - F_anti(x[N - 1], XS)
    def U_rep_quad(self, x):
        U = quad(lambda y: Phi(self.Mc / y ** 2) * y * y, self.xc, x[0], epsabs=0, epsrel=1e-13)[0] if self.Mc > 0 else 0.0
        for k in range(N - 1): U += quad(lambda y: Phi(self.Mout[k] / y ** 2) * y * y, x[k], x[k + 1], epsabs=0, epsrel=1e-13, limit=200)[0]
        return U + quad(lambda y: Phi(XS / y ** 2) * y * y, x[N - 1], np.inf, epsabs=0, epsrel=1e-13, limit=200)[0]
    def E_hhN(self, x):
        E = -0.5 * self.Mc ** 2 * (1 / self.xc - 1 / x[0]) if self.Mc > 0 else 0.0
        for k in range(N - 1): E += -0.5 * self.Mout[k] ** 2 * (1 / x[k] - 1 / x[k + 1])
        return E - 0.5 * XS ** 2 / x[N - 1]
    def E_bh(self, x): return -np.sum(self.m / x)
    def KE(self, v): return 0.5 * self.m * np.sum(v * v)
    def eq_radii(self):
        """discrete equilibrium radius of each shell (its force depends only on its own radius); nan where none exists with w_+ < 1."""
        r = np.full(N, np.nan)
        for i in range(N):
            lo = math.sqrt(self.Mout[i]) * (1 + 1e-13)
            def f(x):
                xx = np.full(N, 1e9); xx[i] = x; return self.acc(xx)[i]
            if f(lo) > 0: r[i] = brentq(f, lo, 1e3, xtol=1e-15, rtol=1e-15, maxiter=500)
        return r
    def cont_radii(self):
        Xc = self.Mout; return np.sqrt(Xc * (1 + Xc))     # continuum radius at each shell's OUTER-face mass coordinate (w_+ = continuum w < 1)

def run(S, x0, nper=10, tmax=4000.0):
    y0 = np.concatenate([x0, np.zeros(N)])
    def rhs(t, y): return np.concatenate([y[N:], S.acc(y[:N])])
    def ev_wall(t, y): return WEDGE - np.max(S.Mout / y[:N] ** 2)
    ev_wall.terminal = True
    def ev_core(t, y): return y[0] - S.xc if S.xc > 0 else 1.0
    ev_core.terminal = True
    def ev_cross(t, y): return np.min(np.diff(y[:N]))
    ev_cross.terminal = True
    ts, ys = [0.0], [y0]; t = 0.0; y = y0; nfev = 0; stop = None
    while True:
        te = np.linspace(t, t + 20.0, 401)[1:]
        sol = solve_ivp(rhs, (t, t + 20.0), y, method="DOP853", rtol=1e-11, atol=1e-13, t_eval=te, events=(ev_wall, ev_core, ev_cross))
        nfev += sol.nfev
        if len(sol.t): ts.extend(sol.t.tolist()); ys.extend(sol.y.T)
        if sol.status == 1:
            names = ("outer face of a shell reached w_+ = 1 - 1e-9 (support's edge)", "innermost shell reached the core", "two shells crossed")
            k = [j for j in range(3) if len(sol.t_events[j])][0]; stop = dict(reason=names[k], t=float(sol.t_events[k][0]))
            ts.append(float(sol.t_events[k][0])); ys.append(sol.y_events[k][0]); break
        if not sol.success: stop = dict(reason=f"integrator: {sol.message}", t=t); break
        t = float(sol.t[-1]); y = sol.y[:, -1]
        r = np.array([yy[N - 1] for yy in ys])
        maxima = [ts[k] for k in range(1, len(r) - 1) if r[k] > r[k - 1] and r[k] >= r[k + 1]]
        if len(maxima) >= nper + 1 or t >= tmax: break
    Y = np.array(ys); X = Y[:, :N]; V = Y[:, N:]
    r = X[:, N - 1]; maxima = [ts[k] for k in range(1, len(r) - 1) if r[k] > r[k - 1] and r[k] >= r[k + 1]]
    E1 = np.array([S.KE(v) + S.E_bh(x) + S.U_rep(x) for x, v in zip(X, V)])
    E2 = np.array([S.KE(v) + S.E_bh(x) + S.E_hhN(x) for x, v in zip(X, V)])
    shell_hit = int(np.argmax(S.Mout / X[-1] ** 2))
    return dict(t_end=float(ts[-1]), stop=stop, n_samples=len(ts), outer_periods=[float(p) for p in np.diff(maxima)], n_periods=max(0, len(maxima) - 1),
                crossed=bool(np.any(np.diff(X, axis=1) <= 0)), w_plus_max=float(np.max(S.Mout[None, :] / X ** 2)), shell_at_max_w=shell_hit,
                E0=float(E1[0]), drift_main=float(np.max(np.abs(E1 - E1[0])) / abs(E1[0])), E0_twin=float(E2[0]),
                drift_twin=float(np.max(np.abs(E2 - E2[0])) / abs(E2[0])), nfev=int(nfev))

def bookkeeping(S, x0, tag):
    uc, uq = S.U_rep(x0), S.U_rep_quad(x0)
    a = S.acc(x0); errs = []
    for i in (0, 1, 50, 120, N - 1):
        h = 1e-6 * x0[i]; xp = x0.copy(); xm = x0.copy(); xp[i] += h; xm[i] -= h
        g = -(S.U_rep(xp) + S.E_bh(xp) - S.U_rep(xm) - S.E_bh(xm)) / (2 * h) / S.m
        errs.append(abs(g - a[i]) / abs(a[i]))
    P(f"{tag} bookkeeping: U_rep closed form {uc:.15g} vs quadrature {uq:.15g} (rel {abs(uc-uq)/abs(uq):.1e}); force = -grad(E_bh + U_rep)/m at shells 0,1,50,120,{N-1}: max rel {max(errs):.1e}")
    return dict(U_closed=uc, U_quad=uq, grad_maxrel=max(errs))

RES = dict(lane="PAY1", stage="A", script="pay1_dynamics.py", X_s=XS, N=N, convention="exact shell average (secant)", note="kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
P(f"PAY1 KA4 dynamics. X_s = {XS}, N = {N}, convention: exact average of the section 1 force over each thin shell's own mass (secant of Phi).")

# ---------------- PART 1: KA4 as stated
S = System(0.0)
req = S.eq_radii(); rc = S.cont_radii()
n_noeq = int(np.isnan(req).sum())
mid0 = S.Min[0] + 0.5 * S.m
P(f"PART 1 (KA4 as stated): shells from the centre, m = {S.m}. Discrete equilibria with w_+ < 1 - 1e-13 exist for {N - n_noeq} of {N} shells; none for shells {list(np.where(np.isnan(req))[0])} "
  "(the innermost shell would need Phi(w_+) = w_+^2 / m, i.e. 1 - w_+ ~ exp(-1/m)). The continuum radius at mass coordinate (i + 1/2) m puts shell 0's outer face at w_+ = "
  f"{float(S.Mout[0] / (mid0 * (1 + mid0))):.3f} > 1, so the start state uses the continuum radius at each shell's OUTER-face mass coordinate (w_+ = the continuum's w < 1), x amplitude.")
P1 = dict(n_shells_without_discrete_equilibrium=n_noeq, runs={})
P1["bookkeeping"] = bookkeeping(S, 1.2 * rc, "PART 1")
for amp in (1.2, 1.1, 1.0):
    r = run(S, amp * rc); P1["runs"][str(amp)] = r
    P(f"PART 1 amplitude {amp}: stopped at t = {r['t_end']:.5f}: {r['stop']['reason'] if r['stop'] else 'no stop'}; shell {r['shell_at_max_w']} at max w_+ {r['w_plus_max']:.10f}; "
      f"outer-shell periods completed {r['n_periods']}; drift of kinetic + E_bh + U_rep up to the stop {r['drift_main']:.3e}; twin drift {r['drift_twin']:.3e}")
r12 = P1["runs"]["1.2"]
ka4 = False
for a_ in ("1.2", "1.1"):
    r = P1["runs"][a_]
    if r["stop"] is None and not r["crossed"] and r["n_periods"] >= 10 and r["drift_main"] <= 1e-6 and r["drift_twin"] >= 1e-3: ka4 = True
P1["KA4_pass"] = ka4
P(f"KA4 (as stated): {'PASS' if ka4 else 'FAIL'}" + ("" if ka4 else ": the run cannot reach 10 outer periods; the innermost held shell's own field drives its outer face to g_h = a0 (the support's edge, where"
  " A diverges only logarithmically, so the energy barrier is finite) within a fraction of a time unit, from 1.2 x, 1.1 x and from the continuum radii themselves (1.0 x)."
  " Energy up to that stop: drift above."))
RES["part1_KA4_as_stated"] = P1; RES["KA4_pass"] = ka4
RES["drift_main"] = r12["drift_main"]; RES["drift_twin"] = r12["drift_twin"]

# ---------------- PART 2: supplementary, static core
P("PART 2 (SUPPLEMENTARY, NOT KA4): held charge inside x_c static in its continuum equilibrium (its energy is constant while all shells stay outside x_c);"
  " N shells of equal mass outside, started at rest at x_c + amp (x_eq - x_c), x_eq the DISCRETE equilibrium radii; declared ladder x_c = 1, 2; amp 1.2 then 1.1."
  " (A first form, start at amp x x_eq, stopped within 1.0 to 3.6 time units for every rung: the innermost shell fell through the core's edge; drift up to the stop <= 7.1e-12, twin 1.1e-2 to 3.7e-2.)")
P2 = dict(runs=[])
chosen = None
for xc in (1.0, 2.0):
    Sc = System(xc); rq = Sc.eq_radii()
    if np.any(np.isnan(rq)) or not np.all(np.diff(rq) > 0) or rq[0] <= xc:
        P(f"PART 2 x_c = {xc}: discrete equilibria missing or unordered ({int(np.isnan(rq).sum())} missing)"); P2["runs"].append(dict(xc=xc, ok=False)); continue
    bk = bookkeeping(Sc, xc + 1.2 * (rq - xc), f"PART 2 x_c = {xc}")
    for amp in (1.2, 1.1):
        r = run(Sc, xc + amp * (rq - xc)); r.update(xc=xc, amp=amp, M_core=Sc.Mc, m=Sc.m, eq_first_last=[float(rq[0]), float(rq[-1])], bookkeeping=bk); P2["runs"].append(r)
        ok = r["stop"] is None and not r["crossed"] and r["n_periods"] >= 10
        P(f"PART 2 x_c = {xc} (core mass {Sc.Mc:.6f}, m = {Sc.m:.6f}) amplitude {amp}: t_end {r['t_end']:.2f}, stop {r['stop']}, outer periods {r['n_periods']}"
          + (f" (mean {np.mean(r['outer_periods']):.4f})" if r['n_periods'] else "") + f", crossed {r['crossed']}, max w_+ {r['w_plus_max']:.6f}; "
          f"drift kinetic + E_bh + U_rep {r['drift_main']:.3e} (E0 {r['E0']:.12g}); twin {r['drift_twin']:.3e}; nfev {r['nfev']}")
        if ok: chosen = r; break
    if chosen: break
if chosen:
    line = chosen["drift_main"] <= 1e-6 and chosen["drift_twin"] >= 1e-3
    P(f"PART 2 line (supplementary, x_c = {chosen['xc']}, amplitude {chosen['amp']}): drift {chosen['drift_main']:.3e} (<= 1e-6?), twin {chosen['drift_twin']:.3e} (>= 1e-3?) -> {'meets the KA4 line' if line else 'does NOT meet the KA4 line'}")
    P2["chosen"] = dict(xc=chosen["xc"], amp=chosen["amp"], meets_line=bool(line))
else:
    P("PART 2: no rung of the declared ladder ran 10 periods inside the domain."); P2["chosen"] = None
RES["part2_supplementary_core"] = P2
P(f"wall time {time.time() - T0:.1f} s")
P("kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
json.dump(RES, open(os.path.join(HERE, "pay1_dynamics.json"), "w"), indent=1)
open(os.path.join(HERE, "pay1_dynamics.out"), "w").write("\n".join(OUT) + "\n")
