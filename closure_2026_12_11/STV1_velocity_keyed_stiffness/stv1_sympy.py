#!/usr/bin/env python3
"""STV1 sympy: field-level steps for the velocity-keyed stiffness, each step named.

Criteria FROZEN_CRITERIA.md (commit e09eac0d2b, committed alone). Carl's decision (2026-12-11).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Units c = 1. Signature (-,+,+,+). K = 4 pi G. Reading M: (A)'s stiffness term with mu_K^2 -> mu0^2 S(Delta).

Steps
  S1  Delta on FLRW / comoving matter is 0 (any lapse, any scale factor).
  S2  Delta = gamma_rel - 1 for a held clock (tau = (1+q) t) and matter at speed v.
  S3  Derivative order: L_stiff contains first derivatives of tau only -> Euler-Lagrange order 2.
  S4  Clock equation: the new current J^mu = dL/d(d_mu tau) (the charge gains a flux, as in TKS1).
  S5  Hessian of L_m + L_stiff in the velocities (pi_t, xi_x', xi_y') at the background (decoupling limit).
  S6  Neon's literal sign (H-sign): the clock coefficient.
  S7  TT tensor perturbation: no derivative of h enters L_stiff -> c_T = 1; the mass-like coefficient.
  S8  f(x) = S_x + 2 x S_xx and S_x for p = 2, 3 (closed forms used by the row grader).
"""
import json
import sympy as sp

out = {}
lines = []


def say(k, v):
    lines.append(f"{k}: {v}")
    out[k] = str(v)


t, x, y, z = sp.symbols('t x y z', real=True)
q, mu0, K = sp.symbols('q mu0 K', positive=True)
Dl = sp.Symbol('Delta', real=True)
Sf = sp.Function('S')
S0s = sp.Symbol('S0', positive=True)
S1s, S2s = sp.symbols('S1 S2', real=True)  # S'(Dbar), S''(Dbar)
vv_ = sp.Symbol('v', positive=True)
Dbar = 1 / sp.sqrt(1 - vv_**2) - 1
v = vv_

def St(D, Db=Dbar):
    """S about the background value Db, to second order: exact for every first and second derivative at Db."""
    return S0s + S1s * (D - Db) + S2s / 2 * (D - Db)**2


# ---------- S1: FLRW, comoving matter ----------
a, N = sp.symbols('a N', positive=True)
tauF = sp.Function('T')(t)
g_inv = sp.diag(-1 / N**2, 1 / a**2, 1 / a**2, 1 / a**2)
dtau = sp.Matrix([sp.diff(tauF, t), 0, 0, 0])
QF = sp.sqrt(-(dtau.T * g_inv * dtau)[0])
n_low = -dtau / QF
um_up = sp.Matrix([1 / N, 0, 0, 0])  # comoving matter, g_mn u^m u^n = -1
DeltaF = sp.simplify(-((n_low.T * um_up)[0] + 1))
say("S1 Delta on FLRW with comoving matter (dT/dt > 0)", sp.simplify(DeltaF.subs(sp.diff(tauF, t), sp.Symbol('Tdot', positive=True))))

# ---------- general flat-space set-up for S2-S6 ----------
pi = sp.Function('pi')(t, x, y)
Vx, Vy = sp.symbols('V_x V_y', real=True)
tau = (1 + q) * t + pi
d = [sp.diff(tau, w) for w in (t, x, y)]
Q = sp.sqrt(d[0]**2 - d[1]**2 - d[2]**2)
gam = 1 / sp.sqrt(1 - Vx**2 - Vy**2)
# n_mu u_m^mu with n_mu = -d_mu tau / Q, u_m^mu = gam (1, Vx, Vy)
n_dot_u = -gam * (d[0] + d[1] * Vx + d[2] * Vy) / Q
Delta = -(n_dot_u + 1)

# S2
D_bg = sp.simplify(Delta.subs({sp.Derivative(pi, t): 0, sp.Derivative(pi, x): 0, sp.Derivative(pi, y): 0}).subs(pi, 0).doit())
D_bg = sp.simplify(D_bg.subs({Vx: v, Vy: 0}))
say("S2 Delta at the held background (pi = 0), matter speed v", D_bg)
say("S2 check Delta - (gamma - 1)", sp.simplify(D_bg - (1 / sp.sqrt(1 - v**2) - 1)))

# ---------- S3: derivative order ----------
L_stiff = mu0**2 * St(Delta) * (Q - 1)**2 / (2 * K)
derivs = [dd for dd in L_stiff.atoms(sp.Derivative)]
orders = sorted({sum(c for _, c in dd.variable_count) for dd in derivs})
say("S3 derivative orders of pi appearing in L_stiff", orders)
say("S3 Euler-Lagrange order", 2 * max(orders))

# ---------- S4: clock current ----------
pt, px, py = sp.symbols('p_t p_x p_y', real=True)
rep = {sp.Derivative(pi, t): pt, sp.Derivative(pi, x): px, sp.Derivative(pi, y): py}
Ls = L_stiff.subs(rep)
J = [sp.diff(Ls, s_) for s_ in (pt, px, py)]
bg = {pt: 0, px: 0, py: 0, Vx: v, Vy: 0}
J_bg = [sp.simplify(j.subs(bg).doit()) for j in J]
say("S4 J^t at background", J_bg[0])
say("S4 J^x at background", J_bg[1])
say("S4 J^y at background", J_bg[2])
say("S4 reading", "J^x is proportional to S'(Delta) q^2 v: a moving-matter current; div J = 0 for steady axisymmetric rotation (v along the symmetry direction), so a held rotating disc stays a clock solution")

# ---------- S5: Hessian in velocities ----------
rho = sp.Symbol('rho', positive=True)
L_m = -rho * sp.sqrt(1 - Vx**2 - Vy**2)
Ltot = (L_m + mu0**2 * St(Delta) * (Q - 1)**2 / (2 * K)).subs(rep)
vars_ = [pt, Vx, Vy]
H = sp.zeros(3, 3)
for i in range(3):
    for j in range(3):
        e = sp.diff(Ltot, vars_[i], vars_[j]).subs(bg).doit()
        H[i, j] = sp.simplify(e)
for i in range(3):
    for j in range(i, 3):
        say(f"S5 Hessian[{['pi_t','V_x','V_y'][i]},{['pi_t','V_x','V_y'][j]}]", H[i, j])
# small-v leading terms of the matter-direction corrections
eps = sp.Symbol('eps', positive=True)
Hxx_corr = sp.simplify(H[1, 1] - sp.diff(L_m, Vx, 2).subs({Vx: v, Vy: 0}))
Hyy_corr = sp.simplify(H[2, 2] - sp.diff(L_m, Vy, 2).subs({Vx: v, Vy: 0}))
say("S5 V_x inertia correction (exact)", Hxx_corr)
say("S5 V_y inertia correction (exact)", Hyy_corr)
say("S5 V_x correction, leading in v", sp.simplify(sp.series(Hxx_corr, v, 0, 3).removeO()))
say("S5 V_y correction, leading in v", sp.simplify(sp.series(Hyy_corr, v, 0, 3).removeO()))
say("S5 reading", "with S' = S_x/Delta_*, S'' = S_xx/Delta_*^2, v^2 = 2 x Delta_*: V_x correction = (mu0^2 q^2/2K) (S_x + 2 x S_xx)/Delta_*, V_y correction = (mu0^2 q^2/2K) S_x/Delta_* (leading order); pi_t coefficient = mu0^2 S0/K + O(S1)")
# determinant sign structure at v = 0 exactly
H0 = H.subs(v, 0)
say("S5 Hessian at v = 0", H0)

# ---------- S6: Neon's literal sign ----------
Lneon = (-mu0**2 * St(Delta) * (Q - 1)**2 / (2 * K)).subs(rep)
c_neon = sp.simplify(sp.diff(Lneon, pt, 2).subs(bg).subs({Vx: 0}).doit())
say("S6 H-sign: pi_t coefficient with Neon's literal sign at v = 0", c_neon)

# ---------- S7: TT perturbation ----------
hxy = sp.Function('h')(t, z)
g_low = sp.Matrix([[-1, 0, 0, 0], [0, 1, hxy, 0], [0, hxy, 1, 0], [0, 0, 0, 1]])
Vv = sp.Matrix([1, Vx, Vy, 0])
norm = (Vv.T * g_low * Vv)[0]
um = Vv / sp.sqrt(-norm)
tau7 = (1 + q) * t
dt7 = sp.Matrix([sp.diff(tau7, w) for w in (t, x, y, z)])
ginv7 = g_low.inv()
Q7 = sp.sqrt(-(dt7.T * ginv7 * dt7)[0])
n7 = -dt7 / Q7
D7 = -((n7.T * um)[0] + 1)
D7bar = 1 / sp.sqrt(1 - Vx**2 - Vy**2) - 1
L7 = mu0**2 * St(D7, D7bar) * (Q7 - 1)**2 / (2 * K)
has_dh = any(isinstance(w, sp.Derivative) for w in L7.atoms(sp.Derivative))
say("S7 L_stiff contains a derivative of h", has_dh)
m2 = sp.diff(L7, hxy, 2).subs(hxy, 0).subs({Vy: 0})
m2 = sp.simplify(m2)
say("S7 d^2 L/dh^2 at h = 0, V_y = 0 (mass-like coefficient)", m2)
m2b = sp.simplify(sp.diff(L7, hxy, 2).subs(hxy, 0))
say("S7 d^2 L/dh^2 at h = 0 (general V)", m2b)
say("S7 reading", "no derivative of h: the GW dispersion keeps omega^2 = k^2 + m_h^2 with m_h^2 ~ mu0^2 q^2 S' V^2 / M_pl^2-scale; c_T = 1 at k >> m_h")

# ---------- S8: closed forms ----------
xx = sp.Symbol('x', positive=True)
for p in (2, 3):
    S = 1 / (1 + xx**p)
    Sx = sp.diff(S, xx)
    Sxx = sp.diff(S, xx, 2)
    f = sp.factor(sp.simplify(Sx + 2 * xx * Sxx))
    say(f"S8 p={p} S_x", sp.factor(Sx))
    say(f"S8 p={p} f = S_x + 2 x S_xx", f)
    roots = [r for r in sp.solve(sp.numer(sp.together(f)), xx) if r.is_positive]
    say(f"S8 p={p} positive root of f", roots)

with open(__file__.replace('.py', '.out'), 'w') as fh:
    fh.write("# STV1 sympy steps. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.\n")
    fh.write("\n".join(lines) + "\n")
with open(__file__.replace('.py', '.json'), 'w') as fh:
    json.dump(out, fh, indent=1)
print("\n".join(lines))
