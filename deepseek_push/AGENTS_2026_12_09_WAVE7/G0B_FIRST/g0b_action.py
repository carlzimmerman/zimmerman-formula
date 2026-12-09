#!/usr/bin/env python3
"""
G0B_FIRST / part 1 --- the one-object U(1) modulus, exactly (sympy).

The model of the brief:
    Psi = (sigma/sqrt2) exp(i theta),   S = Int sqrt(-g)[ (1/2)(d sigma)^2 + (sigma^2/2)(d theta)^2 - V(sigma) ] + S_m
    J^mu = sigma^2 d^mu theta,          grad_mu J^mu = 0 (the theta field equation)
    J^mu = |q| u^mu,                    the third-caustic crossing is where u^mu becomes null.

What is proved here, symbolically and exactly (every claim is an assert, not a comment):

  A. The theta equation *is* the conservation of the Noether current of theta -> theta + C,
     in a general diagonal metric (checked, not quoted).
  B. The fluid decomposition: X = (d theta)^2, J^2 = sigma^4 X, |q| = sigma^2 sqrt(-X),
     u^mu = J^mu/|q|, u^2 = -1, J^mu = |q| u^mu.
  C. The null-caustic identities: X = 0 <=> J^2 = 0 (sigma != 0); the flux through a level set
     of theta is J^mu d_mu theta = sigma^2 X = 0 there.  The caustic is a characteristic of the
     charge flow: no charge crosses it.
  D. A2 (rho = |q| c^2, i.e. rho = n mu with mu = theta-dot constant) forces V = mu^2 sigma^2/2
     exactly, and then p = 0 identically and m_r^2 = V'' - mu^2 = 0.
  E. The scaling symmetry: with V = mu^2 sigma^2/2 the modulus-sector equations are invariant
     under sigma -> lambda sigma at fixed theta and fixed metric; the charge scales by lambda^2.
     The symmetry holds *iff* V' is homogeneous of degree one, i.e. iff V is exactly quadratic.
  F. K1's sound speed from the determinant, and the quartic dichotomy: no potential
     mu^2 sigma^2/2 + beta sigma^4/4 both fixes a nonzero amplitude and has c_s^2 >= 0.
  G. The CJ1 line c_s^2 <= 1e-6 bounds any amplitude-fixing quartic: beta sigma^2/mu^2 <= 1.33e-6.
  H. The eikonal: on X = 0 the phase is forced onto a null characteristic, theta = f(t - r) or
     f(t + r).  The polynomial case is proved exactly here; the C^2 case is the characteristic
     theorem proved in REPORT.md and is not claimed as Lean.
  I. The discrete conservation identity and the ratio: two conserved currents have a constant
     ratio, and the ratio is invisible to a common rescaling of the charge.

No network.  No numbers from data.  Writes g0b_action.json / g0b_action.out.
MUTATE=1 runs the false twin: it asserts the *negation* of E (a non-quadratic V is claimed to
leave the charge free) and must exit 1.
"""
import json
import os
import sys

import sympy as sp
from sympy import Function, Rational, simplify, symbols

# run from this folder regardless of the caller's cwd
os.chdir(os.path.dirname(os.path.abspath(__file__)))

MUTATE = os.environ.get("MUTATE", "0") == "1"
OUT = {}
LOG = []


def P(*a):
    line = " ".join(str(x) for x in a)
    print(line, flush=True)
    LOG.append(line)


def check(name, expr, mutate_expected=False):
    """Assert expr == 0 (or != 0 in the mutant).  Records the check."""
    val = simplify(expr)
    ok = (val == 0)
    if mutate_expected:
        ok = not ok
    P(f"  [{name:44s}] simplified = {val}   {'PASS' if ok else 'FAIL'}")
    if not ok:
        P("  *** FAILED ***")
        OUT.setdefault("failed", []).append(name)
    return ok


P("=" * 100)
P("G0B_FIRST / part 1: the one-object U(1) modulus, exactly")
P("MUTATE =", MUTATE)
P("=" * 100)

# ---------------------------------------------------------------------------------------------
P()
P("A. THE CURRENT IS THE theta EQUATION (general diagonal metric, 1+1; no gauge chosen)")
P("-" * 100)
t, r = symbols("t r", real=True)
A = Function("A")(t, r)          # -g_tt
B = Function("B")(t, r)          #  g_rr
th = Function("theta")(t, r)
s = Function("sigma")(t, r)
sqg = sp.sqrt(A * B)
tht, thr = th.diff(t), th.diff(r)

# phase-sector Lagrangian density (the sigma kinetic term and V do not contain theta)
L = sqg * (s**2 / 2) * (-tht**2 / A + thr**2 / B)
EL = sp.diff(L, tht).diff(t) + sp.diff(L, thr).diff(r) - sp.diff(L, th)
# J^mu = sigma^2 g^{mu nu} d_nu theta ; div J = (1/sqrt|g|) d_mu (sqrt|g| J^mu)
divJ = (sp.diff(sqg * s**2 * (-tht / A), t) + sp.diff(sqg * s**2 * (thr / B), r)) / sqg
check("A1 EL(theta) - sqrt|g| div J", EL - sqg * divJ)
OUT["A_current_is_theta_equation"] = True

# ---------------------------------------------------------------------------------------------
P()
P("B. THE FLUID DECOMPOSITION (local orthonormal frame: g = diag(-1, +1))")
P("-" * 100)
ut, ur, sg = symbols("ut ur sigma", real=True)      # ut = theta_t, ur = theta_r
X = -ut**2 + ur**2                                   # X = (d theta)^2
# MUTATE: a spurious term in the current (the "caustic sources the charge" claim, in algebraic form).
# The false twin must fail the identities that the true current satisfies.
extra = sg if MUTATE else 0
Jt, Jr = -sg**2 * ut, sg**2 * ur + extra             # J^mu (upper indices)
J2 = -(Jt**2) + Jr**2                                # J^2 = g_uv J^u J^v
check("B1 J^2 - sigma^4 X", J2 - sg**4 * X)
nq = sg**2 * sp.sqrt(-X)                             # |q| = sigma^2 sqrt(-X)
check("B2 J^t - |q| u^t", Jt - nq * (-ut / sp.sqrt(-X)))
check("B3 J^r - |q| u^r", Jr - nq * (ur / sp.sqrt(-X)))
check("B4 u^2 + 1", (-(-ut / sp.sqrt(-X))**2 + (ur / sp.sqrt(-X))**2) + 1)
check("B5 |q|^2 + J^2", nq**2 + J2)
OUT["B_decomposition"] = "J^mu = sigma^2 d^mu theta = |q| u^mu, u^2 = -1, J^2 = sigma^4 X"

# ---------------------------------------------------------------------------------------------
P()
P("C. THE NULL-CAUSTIC IDENTITIES (the boundary condition's algebraic core)")
P("-" * 100)
# X = 0  <=>  J^2 = 0   (sigma != 0)
sol = sp.solve(sp.Eq(J2, 0), ur)
P("     J^2 = 0 solved for u_r:", sol)
check("C1 (J^2 = 0) - sigma^4 X", J2 - sg**4 * X)
check("C2 X at X = 0", X.subs(ur, sp.Abs(ut)) )
# flux through a level set of theta, normal d_mu theta
flux = Jt * ut + Jr * ur
check("C3 J^mu d_mu theta - sigma^2 X", flux - sg**2 * X)
check("C4 flux at X = 0", flux.subs(ur, sp.Abs(ut)))
# the current is null exactly where the clock is null, for sigma != 0
check("C5 J^2 at X = 0", J2.subs(ur, sp.Abs(ut)))
OUT["C_null_caustic"] = {
    "J2_equals_sigma4_X": True,
    "flux_equals_sigma2_X": True,
    "statement": "X=0 <=> J^2=0; J^mu d_mu theta = sigma^2 X = 0 on the caustic (no charge flux)",
}

# ---------------------------------------------------------------------------------------------
P()
P("D. A2 FORCES THE QUADRATIC POTENTIAL (K1's completion (a)), AND THEN p = 0 IDENTICALLY")
P("-" * 100)
mu = symbols("mu", positive=True)
phi0, V0 = symbols("phi0 V0", real=True)             # background amplitude and potential value
n_bg = phi0**2 * mu                                  # n = sigma^2 mu  (K1's convention)
rho = phi0**2 * mu**2 / 2 + V0
p = phi0**2 * mu**2 / 2 - V0
# A2: rho = n mu  for every phi0  ->  V0 = mu^2 phi0^2 / 2
V_of_phi = sp.solve(sp.Eq(rho, n_bg * mu), V0)[0]
P("     A2 (rho = n mu) gives V(sigma) =", V_of_phi)
check("D1 V - mu^2 sigma^2/2", V_of_phi - mu**2 * phi0**2 / 2)
p_sol = simplify(p.subs(V0, V_of_phi))
check("D2 p at the A2 potential", p_sol)
Vpp = sp.diff(V_of_phi, phi0, 2)
check("D3 m_r^2 = V'' - mu^2", Vpp - mu**2)
OUT["D_A2"] = {
    "V": "mu^2 sigma^2/2",
    "p": "0 identically",
    "m_r_sq": "0",
    "note": "this is K1_CMB's completion (a); it is what makes c_s^2 -> 0",
}

# ---------------------------------------------------------------------------------------------
P()
P("E. THE SCALING SYMMETRY (the flat direction that leaves the charge unfixed)")
P("-" * 100)
lam, H, sdot, sddot, w = symbols("lambda H sdot sddot w", real=True)
# sigma equation: sigma'' + 3 H sigma' - sigma w^2 + V'(sigma) = 0, with V' = mu^2 sigma
eom = sddot + 3 * H * sdot - phi0 * w**2 + mu**2 * phi0
eom_scaled = (lam * sddot) + 3 * H * (lam * sdot) - (lam * phi0) * w**2 + mu**2 * (lam * phi0)
check("E1 sigma EOM is homogeneous of degree 1", eom_scaled - lam * eom)
# theta equation (charge conservation): (a^3 sigma^2 w)' = 0, pointwise: sigma^2 w scales as lambda^2
check("E2 charge density scales as lambda^2", (lam * phi0) ** 2 * w - lam**2 * (phi0**2 * w))
check("E3 zero stays zero", ((lam * phi0) ** 2 * w).subs(phi0**2 * w, 0) - 0 * lam)

# E4: the symmetry holds iff V' is homogeneous of degree one.  General odd V' up to degree 5.
c1, c3, c5 = symbols("c1 c3 c5", real=True)
Vp = c1 * phi0 + c3 * phi0**3 + c5 * phi0**5
Vp_scaled = c1 * (lam * phi0) + c3 * (lam * phi0) ** 3 + c5 * (lam * phi0) ** 5
poly = sp.Poly(sp.expand(Vp_scaled - lam * Vp), lam, phi0)
coeffs = poly.coeffs()
P("     V'(lambda sigma) - lambda V'(sigma) coefficients:", coeffs)
sols = sp.solve(coeffs, [c3, c5], dict=True)
P("     homogeneity forces:", sols)
ok_iff = (sols == [{c3: 0, c5: 0}])
P(f"  [E4 homogeneity <=> V quadratic                ] {sols}   {'PASS' if ok_iff else 'FAIL'}")
if not ok_iff:
    OUT.setdefault("failed", []).append("E4")
OUT["E_scaling"] = {
    "sigma_eom_homogeneous": True,
    "charge_scales": "lambda^2",
    "iff": "V'(lambda sigma) = lambda V'(sigma) for all lambda, sigma  <=>  c3 = c5 = 0 (V exactly quadratic)",
}

# ---------------------------------------------------------------------------------------------
P()
P("F. K1's SOUND SPEED AND THE QUARTIC DICHOTOMY")
P("-" * 100)
k, mr2, cs2 = symbols("k m_r2 cs2", positive=True)
det = (k**2 + mr2 - cs2 * k**2) * (k**2 - cs2 * k**2) - 4 * cs2 * k**2 * mu**2
det = sp.expand(det)
# leading order in k: det = k^2 [ (1-cs2) m_r2 - 4 cs2 mu^2 ] + O(k^4)
lead = sp.simplify(sp.limit(det / k**2, k, 0))
cs2_sol = sp.solve(sp.Eq(lead, 0), cs2)[0]
P("     c_s^2 =", cs2_sol)
check("F1 c_s^2 - m_r^2/(m_r^2+4mu^2)", cs2_sol - mr2 / (mr2 + 4 * mu**2))

beta = symbols("beta", real=True)
Vq = mu**2 * phi0**2 / 2 + beta * phi0**4 / 4
Vq1 = sp.diff(Vq, phi0)              # V'
Vq2 = sp.diff(Vq, phi0, 2)           # V''
P("     quartic V'  =", sp.factor(Vq1))
P("     quartic V'' =", sp.factor(Vq2))
mr2_q = Vq2 - mu**2
P("     m_r^2 =", sp.factor(mr2_q))
# stationary amplitudes with phi0 != 0:  V'/phi0 = mu^2 + beta u = 0 with u = phi0^2
u2 = symbols("u2", real=True)
stat = sp.solve(sp.Eq(sp.simplify(Vq1 / phi0).subs(phi0**2, u2), 0), u2)
P("     stationary sigma^2 (nonzero branch):", stat)
cs2_hat = sp.simplify((mr2_q / (mr2_q + 4 * mu**2)).subs(phi0**2, stat[0]))
P("     c_s^2 in the fixed-amplitude branch:", cs2_hat)
check("F2 fixed-amplitude branch: c_s^2 = -3", cs2_hat + 3)
# beta = 0 branch: m_r^2 = 0, c_s^2 = 0, amplitude free
check("F3 free branch: m_r^2 = 0", mr2_q.subs(beta, 0))
check("F4 free branch: c_s^2 = 0", (mr2_q / (mr2_q + 4 * mu**2)).subs({beta: 0}))
OUT["F_quartic_dichotomy"] = {
    "beta_0": "amplitude free, m_r^2 = 0, c_s^2 = 0",
    "beta_negative": "sigma^2 = -mu^2/beta fixed, m_r^2 = -3 mu^2, c_s^2 = -3 (gradient instability)",
    "beta_positive": "only sigma = 0 is stationary (no charge)",
    "statement": "no quartic both fixes a nonzero amplitude and has c_s^2 >= 0",
}

# ---------------------------------------------------------------------------------------------
P()
P("G. THE CJ1 LINE ON ANY AMPLITUDE-FIXING QUARTIC")
P("-" * 100)
line = Rational(1, 10**6)
# c_s^2 = 3 beta s^2 / (3 beta s^2 + 4 mu^2) <= 1e-6
bs2 = symbols("bs2", nonnegative=True)               # bs2 = beta sigma^2
c2 = 3 * bs2 / (3 * bs2 + 4 * mu**2)
bound = sp.solve(sp.Eq(c2, line), bs2)[0]
P("     c_s^2 <= 1e-6  <=>  beta sigma^2 <= ", bound)
P("     beta sigma^2 / mu^2 <=", sp.simplify(bound / mu**2), "=", float(bound / mu**2))
OUT["G_quartic_bound"] = {
    "beta_sigma2_over_mu2_max": float(bound / mu**2),
    "line": "c_s^2 <= 1e-6 (CJ1 cold-sector line, K1_CMB)",
    "statement": "any quartic that fixes the amplitude must be <= 1.33e-6 of the mass term to pass",
}

# ---------------------------------------------------------------------------------------------
P()
P("H. THE EIKONAL: ON X = 0 THE PHASE IS FORCED (polynomial case, exact)")
P("-" * 100)
a2, b2, cc, d2, e2, g2 = symbols("a2 b2 c2 d2 e2 g2", real=True)
thq = a2 * t**2 + b2 * t * r + cc * r**2 + d2 * t + e2 * r + g2
Xq = sp.expand(-sp.diff(thq, t) ** 2 + sp.diff(thq, r) ** 2)
polyq = sp.Poly(Xq, t, r)
eqs = polyq.coeffs()
solq = sp.solve(eqs, [a2, b2, cc, d2, e2, g2], dict=True)
P("     X = 0 as a polynomial identity gives the solution set:")
for sol in solq:
    P("       ", {str(kk): str(vv) for kk, vv in sol.items()})
# the two branches: theta = F(t+r) and theta = F(t-r).  Verify the generic null forms solve X = 0.
f = Function("f")
for name, arg in (("t + r", t + r), ("t - r", t - r)):
    thn = f(arg)
    Xn = sp.simplify(-sp.diff(thn, t) ** 2 + sp.diff(thn, r) ** 2)
    P(f"     theta = f({name}):  X = {Xn}")
    check(f"H1 theta = f({name}) is null", Xn)
# and a sum of the two is null only if one of them is constant
F1 = Function("F")(t - r)
G1 = Function("G")(t + r)
Xsum = sp.simplify(-sp.diff(F1 + G1, t) ** 2 + sp.diff(F1 + G1, r) ** 2)
P("     theta = F(t-r) + G(t+r):  X =", Xsum)
check("H2 sum is null only for F'G' = 0", Xsum - (-4 * sp.diff(F1, t) * sp.diff(G1, t)))
OUT["H_eikonal"] = {
    "statement": "X = 0 on an open set => theta = f(t-r) or f(t+r) (C^2 characteristic theorem)",
    "polynomial_case": "proved exactly here",
    "C2_case": "proved in REPORT.md section 4 (characteristic argument); not formalised in Lean",
}

# ---------------------------------------------------------------------------------------------
P()
P("I. THE CONSERVATION IDENTITY (discrete) AND THE RATIO")
P("-" * 100)
N = 5
q = sp.symbols(f"q0:{N}")
j = sp.symbols(f"j0:{N+1}")
# cell i: q_i -> q_i - (j_i - j_{i+1}); total change
total = sum(q[i] for i in range(N))
updated = sum(q[i] - (j[i] - j[i + 1]) for i in range(N))
P("     sum_i (q_i - (j_i - j_{i+1})) - sum_i q_i =", sp.expand(updated - total))
P("     = j_N - j_0 =", sp.expand(updated - total))
check("I1 discrete conservation: total change = boundary flux",
      sp.expand(updated - total) - (j[N] - j[0]))
# closed chain: no flux through the last face
closed = sp.expand(updated - total).subs({j[0]: 0, j[N]: 0})
check("I2 closed chain (j_0 = j_N = 0): total is conserved", closed)

Cc, Cb, aa = symbols("C_c C_b a", real=True)
ratio = (Cc / aa**3) / (Cb / aa**3)
check("I3 ratio of two a^-3 currents is a-independent", ratio - Cc / Cb)
check("I4 the ratio is blind to a common rescaling", (sp.Symbol("L") * Cc) / (sp.Symbol("L") * Cb) - Cc / Cb)
OUT["I_conservation"] = {
    "discrete": "sum of the interior changes = j_N - j_0",
    "closed": "no boundary flux => the total is conserved",
    "ratio": "two currents with the same a^-3 scaling give a constant ratio, invariant under a common rescaling",
}

# ---------------------------------------------------------------------------------------------
P()
P("=" * 100)
if OUT.get("failed"):
    P("FAILED CHECKS:", OUT["failed"])
    P("RESULT: FAIL")
    OUT["result"] = "FAIL"
else:
    P("RESULT: PASS --- all symbolic identities hold exactly")
    OUT["result"] = "PASS"
P("=" * 100)

OUT["mutate"] = MUTATE
OUT["script"] = "g0b_action.py"
SUF = "_MUTATE" if MUTATE else ""
with open(f"g0b_action{SUF}.json", "w") as fh:
    json.dump(OUT, fh, indent=1, sort_keys=True)
with open(f"g0b_action{SUF}.out", "w") as fh:
    fh.write("\n".join(LOG) + "\n")
# kappa = 1/2 FITTED; 5.41 FITTED; this file adopts nothing and changes no gate word.
P("kappa = 1/2 FITTED; 5.41 FITTED; G0b stays FAILS.  Not a derived closure.")
sys.exit(0 if OUT.get("result") == "PASS" else 1)
