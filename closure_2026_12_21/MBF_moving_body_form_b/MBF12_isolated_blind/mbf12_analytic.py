#!/usr/bin/env python3
"""MBF12 (part B, blind): B-1 analytic step.

Does a galaxy falling freely in the field of distant structure feel a relative push on its charge, of what size, and is
it the same field that enters the law as the external-field effect?

Weak-field equations (V3_FULL_PICTURE section 2, mu_K = 0):
  4 pi G rho_tau = -div(J_Y grad Xi),  J_Y = mu(|grad Xi|/a0) - 1
  lap phi        = 4 pi G (rho_b + rho_tau)
  D v_tau/Dt     = -grad phi + grad Xi        (charge: cold dark energy, a gravitating field component)
  D v_b/Dt       = -grad phi                  (baryons)

Run:  python3 mbf12_analytic.py            -> mbf12_analytic.out / .json
      MBF12_MUTATE=1 python3 mbf12_analytic.py -> mbf12_analytic_MUTATE.out / .json
The mutation drops grad Xi_ext from the charge's force law; the push must vanish and the identity check must fail.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import os
import sys

import numpy as np
import sympy as sp

MUT = os.environ.get("MBF12_MUTATE", "0") == "1"
TAG = "_MUTATE" if MUT else ""
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, f"mbf12_analytic{TAG}.out")
JS = os.path.join(HERE, f"mbf12_analytic{TAG}.json")

lines = []


def say(*a):
    s = " ".join(str(x) for x in a)
    lines.append(s)
    print(s)


res = {"mutate": MUT, "checks": {}}

x, y, z = sp.symbols("x y z", real=True)
X = (x, y, z)
G, a0 = sp.symbols("G a0", positive=True)
C, Cp = sp.symbols("C Cp", real=True)
gx, gy, gz = sp.symbols("g_x g_y g_z", real=True)          # uniform external free-fall acceleration (vector)
ex, ey, ez = sp.symbols("e_x e_y e_z", real=True)          # uniform khronon acceleration of an unheld source
phi_int = sp.Function("phi_int")(*X)
phi_ext = sp.Function("phi_ext")(*X)
Xi_ext = sp.Function("Xi_ext")(*X)
M = sp.Function("M")(*X)                                    # mu(|grad Xi|/a0) as a field


def grad(f):
    return sp.Matrix([sp.diff(f, v) for v in X])


def div(V):
    return sum(sp.diff(V[i], X[i]) for i in range(3))


def lap(f):
    return div(grad(f))


def zero(expr):
    if isinstance(expr, sp.MatrixBase):
        return all(sp.simplify(e) == 0 for e in expr)
    return sp.simplify(expr) == 0


say("MBF12 B-1 analytic step" + ("  [MUTATE: grad Xi_ext dropped from the charge's force law]" if MUT else ""))
say("=" * 100)

# ---------------------------------------------------------------------------------------------------------------
# Step 0. The field-equation identity (Poisson + hold, mu_K = 0): div(mu grad Xi) = 4 pi G rho_b + lap(Xi - phi)
# ---------------------------------------------------------------------------------------------------------------
phi_g = sp.Function("phi")(*X)
Xi_g = sp.Function("Xi")(*X)
rho_tau = div((1 - M) * grad(Xi_g)) / (4 * sp.pi * G)      # hold equation with J_Y = M - 1
rho_b = lap(phi_g) / (4 * sp.pi * G) - rho_tau             # Poisson
ident = div(M * grad(Xi_g)) - 4 * sp.pi * G * rho_b - lap(Xi_g - phi_g)
ok0 = zero(sp.expand(ident))
say("Step 0  identity div(mu grad Xi) = 4 pi G rho_b + lap(Xi - phi)  (generic phi, Xi, mu):", "HOLDS" if ok0 else "FAILS")
res["checks"]["field_identity"] = bool(ok0)

# ---------------------------------------------------------------------------------------------------------------
# Step 1-2. Split int / ext; the galaxy's own charge is held: Xi_int = phi_int + C.
# Relative push on a charge element at rest in the galaxy's frame (frame falls at -grad phi_ext at the centre O).
# ---------------------------------------------------------------------------------------------------------------
Xi_int = phi_int + C
phi_tot = phi_int + phi_ext
Xi_tot = Xi_int + Xi_ext                                   # what enters mu in the law (field equations unchanged)
Xi_force = Xi_int if MUT else Xi_tot                       # what the charge's force law sees
a_tau = -grad(phi_tot) + grad(Xi_force)
A_O = -grad(phi_ext).subs({x: 0, y: 0, z: 0})              # free fall of the baryons' centre of mass
P = a_tau - A_O                                            # relative push (charge element at rest in galaxy frame)
tidal = -(grad(phi_ext) - grad(phi_ext).subs({x: 0, y: 0, z: 0}))
# The EFE vector: what adds to grad phi_int inside mu, i.e. E = grad Xi_tot - grad phi_int
E = grad(Xi_tot) - grad(phi_int)
resid = sp.simplify(P - tidal - E)
ok1 = zero(resid)
say("Step 2  relative push P = grad Xi_ext + tidal(phi_ext);  EFE vector E = grad Xi - grad phi_int = grad Xi_ext")
say("        identity  P - tidal - E = 0 :", "HOLDS" if ok1 else f"FAILS, residual = {list(resid)}")
res["checks"]["push_equals_efe_generic"] = bool(ok1)

# Uniform external field (no tides): phi_ext = -g.r ; two source cases.
gvec = sp.Matrix([gx, gy, gz])
r = sp.Matrix([x, y, z])
phi_ext_u = -(gvec.T * r)[0]
def push_and_efe(phi_ext_expr, Xi_ext_expr):
    """P and E for concrete external fields (recomputed from the force laws, free fall at the centre O)."""
    Xi_tot_c = Xi_int + Xi_ext_expr
    Xi_force_c = Xi_int if MUT else Xi_tot_c
    a_tau_c = -grad(phi_int + phi_ext_expr) + grad(Xi_force_c)
    A_O_c = (-grad(phi_ext_expr)).subs({x: 0, y: 0, z: 0})
    tid_c = -(grad(phi_ext_expr) - grad(phi_ext_expr).subs({x: 0, y: 0, z: 0}))
    P_c = sp.simplify(a_tau_c - A_O_c)
    E_c = sp.simplify(grad(Xi_tot_c) - grad(phi_int))
    abs_c = sp.simplify(a_tau_c + grad(phi_int) - grad(Xi_int))      # absolute acceleration of the galaxy's charge
    return P_c, E_c, abs_c, tid_c


# (a) held source: Xi_ext = phi_ext + C'
P_a, E_a, abs_acc_a, _ = push_and_efe(phi_ext_u, phi_ext_u + Cp)
ok_a = zero(P_a - E_a)
say("Step 4a held source (Xi_ext = phi_ext + C'):  P =", list(P_a), "  E =", list(E_a),
    "  identity:", "HOLDS" if ok_a else "FAILS")
say("        " + ("" if MUT else "|P| = |g_ext| (the actual free-fall acceleration);  ") +
    "absolute acceleration of the galaxy's charge =", list(abs_acc_a),
    "(the charge does not fall; its baryons fall away from it)" if zero(abs_acc_a) else "(the charge falls with its baryons)")
# remainder term of the field identity for the held source: lap(Xi - phi) = lap(C + C') = 0 -> exact AQUAL with EFE
rem_a = sp.simplify(lap((Xi_int + phi_ext_u + Cp) - (phi_int + phi_ext_u)))
say("        remainder lap(Xi - phi) =", rem_a, "-> exact AQUAL with external field E inside mu")
res["checks"]["held_source_identity"] = bool(ok_a)
res["held_source"] = {"P": [str(v) for v in P_a], "E": [str(v) for v in E_a],
                      "charge_absolute_acceleration": [str(v) for v in abs_acc_a], "remainder": str(rem_a)}

# (b) unheld source: Xi_ext = -e.r (its own khronon acceleration e != g), phi_ext = -g.r
evec = sp.Matrix([ex, ey, ez])
P_b, E_b, abs_acc_b, _ = push_and_efe(phi_ext_u, -(evec.T * r)[0])
ok_b = zero(P_b - E_b)
diff_fall = sp.simplify(P_b - (-gvec))                        # P minus the held-case value
say("Step 4b unheld source (Xi_ext = -e.r, e != g):  P =", list(P_b), "  E =", list(E_b), "  identity:",
    "HOLDS" if ok_b else "FAILS")
say("        what differs from the held case is P versus the free fall, by", list(diff_fall),
    "= grad(Xi_ext - phi_ext): the source's own unheld charge; the field identity gains lap(Xi_ext - phi_ext),",
    "the ambient unheld charge density (zero for a uniform field)")
res["checks"]["unheld_source_identity"] = bool(ok_b)
res["unheld_source"] = {"P": [str(v) for v in P_b], "E": [str(v) for v in E_b],
                        "P_minus_held_value": [str(v) for v in diff_fall],
                        "charge_absolute_acceleration": [str(v) for v in abs_acc_b]}

# (d) tides: a quadratic external potential (held source); identity must hold pointwise relative to local baryons
kxx, kyy, kxy = sp.symbols("k_xx k_yy k_xy", real=True)
phi_tid = phi_ext_u + (kxx * x**2 + kyy * y**2 + 2 * kxy * x * y - (kxx + kyy) * z**2) / 2
P_d, E_d, _, tid_d = push_and_efe(phi_tid, phi_tid + Cp)
ok_d = zero(P_d - tid_d - E_d)
say("Step 4d held source with tides: P - tidal - E =", list(sp.simplify(P_d - tid_d - E_d)), " identity:",
    "HOLDS" if ok_d else "FAILS", "(the tidal term acts on baryons and charge alike)")
res["checks"]["tidal_identity"] = bool(ok_d)

# (c) deep limit of the hold equation: J_Y = mu - 1 -> -1 + |grad Xi|/a0 ; leading order lap Xi = 4 pi G rho_tau.
yv = sp.symbols("y", positive=True)
nu = 1 / (1 - sp.exp(-sp.sqrt(yv)))
ser = sp.series(nu * yv, yv, 0, sp.Rational(3, 2)).removeO()
say("Step 4c deep limit: hold -> lap Xi_ext = 4 pi G rho_tau,ext (Xi_ext = Newtonian potential of the distant charge);")
say("        held distant source in the deep regime: |grad phi_ext| = sqrt(g_N a0), and nu(y) y =", sp.simplify(ser),
    "+ ...  so the push = nu(e_N) e_N a0 -> sqrt(e_N) a0; the distant charge's own Newtonian pull is",
    "|grad phi_ext| - g_N (fraction 1 - 1/nu of the push).")
res["deep_limit_series_nu_y"] = str(ser)

# Mutation statement
if MUT:
    say("MUTATE: the charge's force law lacks grad Xi_ext; P_held =", list(P_a), "; E_held =", list(E_a))
# ---------------------------------------------------------------------------------------------------------------
# Step 5. Rigid shift of a held charge against its baryons (isolated; translation covariance of the hold equation).
# Held: Xi = phi_b + phi_tau + C. Shift rho_tau -> rho_tau(r - d): Xi -> Xi(r - d), phi_tau -> phi_tau(r - d).
# Force per unit charge at r:  -grad phi_b(r) - grad phi_tau(r - d) + grad Xi(r - d) = g_b(r) - g_b(r - d).
# ---------------------------------------------------------------------------------------------------------------
say("-" * 100)
say("Step 5  rigid shift d of a held charge: force per unit charge f(r) = g_N,b(r) - g_N,b(r - d)  (derived)")
dx, dy, dz = sp.symbols("d_x d_y d_z", real=True)
phib = sp.Function("phi_b")
phitau = sp.Function("phi_tau")
Xi_sh = phib(x - dx, y - dy, z - dz) + phitau(x - dx, y - dy, z - dz) + C
f_sh = -grad(phib(x, y, z)) - grad(phitau(x - dx, y - dy, z - dz)) + grad(Xi_sh)
expect = -grad(phib(x, y, z)) + grad(phib(x - dx, y - dy, z - dz))
ok5 = zero(f_sh - expect)
say("        symbolic check f = g_b(r) - g_b(r - d):", "HOLDS" if ok5 else "FAILS")
res["checks"]["rigid_shift_force_form"] = bool(ok5)

# Numerical checks with a point-mass baryon (units G M_b = 1, lengths in units of r).
def gN(p):
    p = np.atleast_2d(p)
    rr = np.linalg.norm(p, axis=1)[:, None]
    return -p / rr ** 3


# (i) shell theorem: net force on a displaced shell (radius R, centre d xhat, enclosing the baryons at the origin).
# Term g_b(r): x-component averaged over the shell, by quadrature in c = cos(theta); term -g_b(r - d) is a shell centred
# on the baryons and averages to zero by symmetry.
from scipy.integrate import quad
out_shell = []
for R, dmag in [(1.0, 0.2), (1.0, 0.5), (1.0, 0.9), (2.0, 0.5), (1.0, 1.5)]:
    integrand = lambda c: -(dmag + R * c) / (dmag**2 + R**2 + 2 * dmag * R * c) ** 1.5
    val, err = quad(integrand, -1, 1, limit=400, epsabs=1e-13, epsrel=1e-12)
    net = 0.5 * val
    out_shell.append({"R": R, "d": dmag, "encloses_baryons": dmag < R, "net_force_x_per_unit_charge": net,
                      "g_b(R)": 1 / R ** 2})
    say(f"  C6 shell R={R}, |d|={dmag} (encloses baryons: {dmag < R}): net force on the shell = {net:+.3e}"
        f"  (g_b(R) = {1/R**2:.3f}; a shell that does not enclose them feels -GM/d^2 = {-1/dmag**2:+.3f})")
c6 = all(abs(o["net_force_x_per_unit_charge"]) < 1e-8 for o in out_shell if o["encloses_baryons"])
say("  C6 (net force on an enclosing shell vanishes):", "PASS" if c6 else "FAIL")
res["checks"]["C6_shell_theorem"] = bool(c6)
res["shell"] = out_shell
rng = np.random.default_rng(12)

# (ii) local sign: small radial and transverse shifts at r = 1 (point at +x)
p = np.array([[1.0, 0.0, 0.0]])
eps = 1e-3
f_rad = (gN(p) - gN(p - np.array([eps, 0, 0])))[0] / eps
f_tra = (gN(p) - gN(p - np.array([0, eps, 0])))[0] / eps
say(f"  local force per unit shift at r=1: radial shift -> {np.round(f_rad, 3).tolist()} (+2 g_b/r along the shift: "
    f"anti-restoring); transverse shift -> {np.round(f_tra, 3).tolist()} (-1 g_b/r: restoring)")
res["local_force_per_shift"] = {"radial": f_rad.tolist(), "transverse": f_tra.tolist()}

# (iii) the bound: element on the downstream axis (push points outward, +x) at r = 1. Largest inward component of
# f over all displacements |d| < s r.  For |d| < r the inward component stays below g_b(r) = 1.
best = {}
nd = 200000
for s in [0.25, 0.5, 0.75, 0.99]:
    dd = rng.normal(size=(nd, 3))
    dd /= np.linalg.norm(dd, axis=1)[:, None]
    dd *= (s * rng.random(nd) ** (1 / 3))[:, None]
    f = gN(p) - gN(p - dd)
    inward = -f[:, 0]
    best[s] = float(inward.max())
    say(f"  max inward restoring force on the downstream element at r, over |d| < {s} r: {best[s]:.4f} g_b(r)")
bound_ok = all(v < 1.0 for v in best.values())
say("  bound (inward restoring force < g_b(r) for every |d| < r):", "HOLDS" if bound_ok else "FAILS",
    "; for a point mass the supremum over |d| < r is g_b(r) (1 - 1/4) = 0.75 g_b(r), reached as d -> -r rhat")
res["checks"]["restoring_bound"] = bool(bound_ok)
res["max_inward_restoring_over_gb"] = best

# Proof sketch for the bound (written out)
say("  proof: inward component of g_b(r) - g_b(r - d) at r = r rhat is g_b(r) - [component of -g_b(r-d) outward]...")
say("         for |d| < r, (r - d).rhat > 0, so g_b(r - d) has a negative rhat-component and -g_b(r-d) adds an outward")
say("         piece: inward force = g_b(r) - GM (r-d).rhat/|r-d|^3 < g_b(r).  So a push g_X > g_b(r) on the side where")
say("         it points away from the baryons cannot be balanced by any rigid shift smaller than r: the charge there")
say("         drains.  This is the r_t edge of B2 (g_bar(r_t) = g_X), as a necessary condition; it does not cover a")
say("         non-rigid rearrangement of the charge (outside this rigid analysis).")

# ---------------------------------------------------------------------------------------------------------------
# A concrete numerical push (uniform external field, held source) and the mutation's effect
# ---------------------------------------------------------------------------------------------------------------
g_ext_num = 1.191e-12
P_num = [float(v) for v in P_a.subs({gx: g_ext_num, gy: 0, gz: 0})]
E_num = [float(v) for v in E_a.subs({gx: g_ext_num, gy: 0, gz: 0})]
say("-" * 100)
say(f"Concrete: held source, g_ext = {g_ext_num:.4g} m/s^2 along +x:  P = {P_num}  E = {E_num}")
push_vanishes = all(abs(v) == 0 for v in P_num)
say("  push vanishes:", push_vanishes)
res["concrete"] = {"g_ext": g_ext_num, "P": P_num, "E": E_num, "push_vanishes": push_vanishes}

word = "PUSH-EQUALS-EFE" if (ok1 and ok_a and ok_b and ok_d) else "PUSH-DIFFERS"
res["analytic_word"] = word
if word == "PUSH-DIFFERS":
    res["term_that_differs"] = "P - E = " + str(list(resid))
say("=" * 100)
say("Analytic word:", word)
if MUT:
    say("MUTATION EXPECTATION: push vanishes and the identity check fails ->",
        "MET" if (push_vanishes and not ok1) else "NOT MET")
    res["mutation_expectation_met"] = bool(push_vanishes and not ok1)
else:
    say("Checks:", json.dumps(res["checks"]))

with open(OUT, "w") as fh:
    fh.write("\n".join(lines) + "\n")
with open(JS, "w") as fh:
    json.dump(res, fh, indent=1, default=str)
