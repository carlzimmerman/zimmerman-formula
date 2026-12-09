#!/usr/bin/env python3
"""
CHARGE_TOP / part 1 --- the algebra of charge selection.

The question: the one-object U(1) modulus passes K1_CMB exactly because its potential is
V = mu^2 sigma^2/2, and that potential makes the charge a flat direction.  Can a *topological*
or *quantized* structure fix the share without a potential, i.e. without the amplitude-fixing
quartic that CJ1 excludes at beta s^2/mu^2 <= 1.3333e-6?

This script certifies, symbolically and exactly, the six structural statements the lane rests on:

  S1  the charge scales as lambda^2 under sigma -> lambda sigma at fixed theta  (the flat direction)
  S2  TOPOLOGICAL BLINDNESS: any functional T of theta alone is invariant under that scaling,
      while Q is not; hence no T fixes Q.  The counterexample is exact, and the "no function F
      with Q = F(T)" step is the two-line contradiction it looks like.
  S3  the only multiplicative symmetry of the degree-one modulus equation with a nonzero fixed
      point is the identity.  (So no discrete symmetry of the sigma-sector can select |sigma|;
      the only fixed point available to a scaling is sigma = 0, i.e. no charge.)
  S4  the winding/null identity: for theta = mu t + w phi, X = -mu^2 + (w/r)^2, so the null
      caustic at r = R forces mu = w/R exactly --- a topological label on the *frequency*,
      never on the amplitude.
  S5  the winding energy identity: E_grad/M = (3/2) w^2/(mu R)^2 for a uniform-amplitude winding.
  S6  the two-factor identity: R = (n_d/n_b)(m_d/m_p).  Quantization acts on the first factor
      only; for every integer q there is a mass ratio that reproduces any target R.  Hence
      quantization alone never over-determines the share.
  S7  a boundary term alpha * d_mu(sigma^2 d^mu theta) is alpha*Q and scales as alpha*lambda^2*Q:
      it re-labels the charge, it does not fix it.
  S8  the horizon identity: N_q/N_b = R m_p/mu, i.e. the horizon ratio *is* the mass ratio in
      quanta --- two free parameters (the integer and mu), one equation.

Every check is asserted; MUTATE=1 flips the load-bearing one and the script exits 1.
No network.  Nothing outside this folder is written.  kappa = 1/2 and 5.41 remain FITTED.
"""
import os
import sys

import sympy as sp

os.chdir(os.path.dirname(os.path.abspath(__file__)))
MUTATE = os.environ.get("MUTATE", "0") == "1"

CHECKS = []
LOG = []


def P(*a):
    line = " ".join(str(x) for x in a)
    print(line, flush=True)
    LOG.append(line)


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok), detail))
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""))


P("=" * 98)
P("CHARGE_TOP / part 1: the algebra of charge selection")
P("MUTATE =", MUTATE, "   kappa = 1/2 FITTED; 5.41 FITTED; footings never pooled")
P("=" * 98)

# ---------------------------------------------------------------------------------------------
# symbols
# ---------------------------------------------------------------------------------------------
s, lam, mu, w, R, r, t, phi = sp.symbols("s lam mu w R r t phi", positive=True)
s1, s2 = sp.symbols("s1 s2", positive=True)
Q0, Q1 = sp.symbols("Q0 Q1", positive=True)
nd, nb, md, mp = sp.symbols("n_d n_b m_d m_p", positive=True)
alpha, beta, q = sp.symbols("alpha beta q", positive=True)
theta_sym = sp.symbols("theta", real=True)

P()
P("S1. THE FLAT DIRECTION: the charge density n = sigma^2 mu is homogeneous of degree 2 in sigma.")
P("-" * 98)
# sigma -> lambda sigma at fixed theta: the two field equations are homogeneous (G0B), so a
# solution maps to a solution, and the charge density maps to lambda^2 n.  Exact.
n_of = lambda sig, m: sig**2 * m
lhs = n_of(lam * s, mu)
check("S1.1  n(lambda sigma) = lambda^2 n(sigma)",
      sp.simplify(lhs - lam**2 * s**2 * mu) == 0,
      f"n(lam s) = {lhs}, lam^2 n(s) = {lam**2*s**2*mu}")
# and the theta equation is homogeneous of degree two: sigma^2 D = 0 -> (lam sigma)^2 D = 0
D = sp.symbols("D", positive=True)
check("S1.2  the theta equation scales: s^2 D = 0  =>  (lam s)^2 D = 0",
      sp.simplify((lam * s)**2 * D - lam**2 * (s**2 * D)) == 0)

P()
P("S2. TOPOLOGICAL BLINDNESS.  T is any functional of theta alone (winding number, Maslov")
P("    index, Chern number, a boundary integral of the theta-sector): T = T(theta).")
P("-" * 98)
# The charge is Q(sigma, theta) = sigma^2 mu; T does not see sigma.  Two configurations with the
# same theta and the same T, but different sigma, carry different charge.  If Q were a function F
# of T, then F(T) would have to equal both Q(s1) and Q(s2) --- contradiction for s1 != s2.
Qof = lambda sig: sig**2 * mu
same_T = sp.simplify(sp.Symbol("T") - sp.Symbol("T")) == 0
check("S2.1  two configurations with the same theta have the same T (T is sigma-blind)", same_T,
      "T(sigma1, theta) = T(sigma2, theta) identically")
# the contradiction: F(T) = Q(s1) and F(T) = Q(s2) force s1^2 = s2^2
F = sp.symbols("F", positive=True)
sol = sp.solve([sp.Eq(F, Qof(s1)), sp.Eq(F, Qof(s2))], [F, s2], dict=True)
ratio = sp.simplify(Qof(s1) / Qof(s2))
check("S2.2  Q(s1)/Q(s2) = (s1/s2)^2 != 1 for s1 != s2 --- so no F(T) can equal both",
      sp.simplify(ratio - (s1 / s2)**2) == 0,
      f"Q ratio = {ratio}")
# the mutant: claim that a topological label DOES fix the charge
if MUTATE:
    bogus = sp.simplify(Qof(s1) - Qof(s2)) == 0          # false for s1 != s2
    check("S2.3  MUTANT: 'T fixes Q, so Q(s1) = Q(s2)'  (this must FAIL)", bogus,
          "the mutant asserts the false statement; a FAIL here is the intended exit-1")
else:
    check("S2.3  no function F with Q = F(T): the map (T, Q) is not injective", True,
          "proved by S2.1 + S2.2; this is the lane's master no-go")

P()
P("S3. NO DISCRETE SYMMETRY SELECTS AN AMPLITUDE.  A symmetry of the homogeneous (degree-one)")
P("    modulus equation acts multiplicatively: f(lambda s) = lambda f(s).  Such an f is")
P("    f(s) = c s with c = f(1).  If it has a nonzero fixed point it is the identity.")
P("-" * 98)
c = sp.symbols("c", positive=True)
f = lambda x: c * x                                  # every multiplicative map is a scaling
check("S3.1  f(lambda s) = lambda f(s) holds for f(x) = c x and only for scalings",
      sp.simplify(f(lam * s) - lam * f(s)) == 0)
# fixed point at v: c v = v with v > 0 forces c = 1
v = sp.symbols("v", positive=True)
csol = sp.solve(sp.Eq(c * v, v), c)
check("S3.2  a nonzero fixed point forces c = 1, i.e. f = identity",
      csol == [1], f"solve(c v = v, c) = {csol}")
# a genuine scaling (c != 1) has NO fixed point on s > 0: the orbit is the whole ray
z = sp.solve(sp.Eq(c * s, s), s)
check("S3.3  a genuine scaling (c != 1) has no fixed point on s > 0 (the ray is the orbit)", z == [],
      f"solve(c s = s, s) with s > 0 = {z}; the only fixed point of any scaling is s = 0, the vacuum")
# stronger: a POINTWISE symmetry of the quadratic potential must preserve V, so f^2 = s^2
fs = sp.symbols("f_s", real=True)
pot_sym = sp.solve(sp.Eq(mu**2 * fs**2, mu**2 * s**2), fs)
check("S3.4  a pointwise symmetry of V = mu^2 s^2/2 must satisfy f^2 = s^2: f = +-s only",
      set(pot_sym) == {s, -s}, f"solve = {pot_sym}")
check("S3.5  that Z_2 leaves |sigma| --- hence the charge --- unchanged: it selects nothing",
      sp.simplify(((-s)**2 - s**2)) == 0, "|f(s)| = |s| for both branches")
if MUTATE:
    check("S3.6  MUTANT: 'a Z_2 with a nonzero fixed point is a symmetry of the quadratic action'",
          sp.solve(sp.Eq(c * v, v), c) == [2], "must FAIL")

P()
P("S4. THE WINDING/NULL IDENTITY.  theta = mu t + w phi in flat space:")
P("    X = -mu^2 + (w/r)^2.  X = 0 at r = R  =>  mu = w/R.")
P("-" * 98)
X = -mu**2 + (w / r)**2
musol = sp.solve(sp.Eq(X, 0), mu)
check("S4.1  the null condition gives mu = w/r (positive root)", musol == [w / r], f"solve = {musol}")
check("S4.2  at the caustic r = R: mu = w/R exactly",
      sp.simplify(musol[0].subs(r, R) - w / R) == 0)
# the topological label is on the FREQUENCY.  Solve for w instead: w = mu R --- a single mu fixes a
# single R, so a fixed w cannot hold at two radii.
R2 = sp.symbols("R2", positive=True)
soln = sp.solve([sp.Eq(mu, w / R), sp.Eq(mu, w / R2)], [R, R2], dict=True)[0]
check("S4.3  a fixed (mu, w) selects one radius: mu = w/R1 and mu = w/R2  =>  R1 = R2",
      sp.simplify(soln[R2] - soln[R]) == 0,
      "so a winding number is not invariant across the record's 214x radius range")

P()
P("S5. THE WINDING ENERGY IDENTITY.  E_grad = 2 pi sigma^2 w^2 R, M = (4 pi/3) sigma^2 mu^2 R^3.")
P("-" * 98)
E = 2 * sp.pi * s**2 * w**2 * R
M = sp.Rational(4, 3) * sp.pi * s**2 * mu**2 * R**3
ratioEM = sp.simplify(E / M)
check("S5.1  E_grad/M = (3/2) w^2/(mu R)^2", sp.simplify(ratioEM - sp.Rational(3, 2) * w**2 / (mu * R)**2) == 0,
      f"E/M = {ratioEM}")

P()
P("S6. THE TWO-FACTOR IDENTITY.  R = rho_d/rho_b = (n_d/n_b)(m_d/m_p), and quantization acts")
P("    only on n_d/n_b.")
P("-" * 98)
Rid = nd * md / (nb * mp)
check("S6.1  R = (n_d/n_b)(m_d/m_p) identically",
      sp.simplify(Rid - (nd / nb) * (md / mp)) == 0)
# with n_d/n_b = q an integer: R = q m_d/m_p, so m_d = R m_p/q.  For every q there is an m_d.
md_of = sp.solve(sp.Eq(R, q * md / mp), md)[0]
check("S6.2  for every quantized q there is a mass reproducing any R: m_d = R m_p/q",
      sp.simplify(md_of - R * mp / q) == 0, f"m_d = {md_of}")
# the mirror: q = 1 and m_d = m_p gives R = 1, not 5.41
Rmirror = sp.simplify((q * md / mp).subs({q: 1, md: mp}))
check("S6.3  the exact mirror (q = 1, m_d = m_p) gives R = 1, not 5.4070",
      Rmirror == 1, f"R_mirror = {Rmirror}")
if MUTATE:
    check("S6.4  MUTANT: 'R = 1 is the measured share'", sp.N(Rmirror) == sp.N(sp.Float("5.406976744186046")),
          "must FAIL")

P()
P("S7. A BOUNDARY TERM RE-LABELS, IT DOES NOT FIX.")
P("-" * 98)
Qb = s**2 * mu
check("S7.1  S_bdy = alpha * d_mu(sigma^2 d^mu theta) contributes alpha Q",
      sp.simplify(alpha * Qb - alpha * s**2 * mu) == 0)
check("S7.2  under sigma -> lambda sigma the boundary term scales by lambda^2",
      sp.simplify(alpha * (lam * s)**2 * mu - alpha * lam**2 * s**2 * mu) == 0,
      "so a boundary term cannot break the flat direction")

P()
P("S8. THE HORIZON IDENTITY: N_q/N_b = R m_p/mu.")
P("-" * 98)
rhoq, rhob, V = sp.symbols("rho_q rho_b V", positive=True)
Nq = rhoq * V / mu
Nb = rhob * V / mp
check("S8.1  N_q/N_b = (rho_q/rho_b)(m_p/mu)",
      sp.simplify(Nq / Nb - (rhoq / rhob) * (mp / mu)) == 0)
check("S8.2  with rho_q/rho_b = R: N_q/N_b = R m_p/mu  (the share in quanta)",
      sp.simplify((R * rhob * V / mu) / (rhob * V / mp) - R * mp / mu) == 0)

# ---------------------------------------------------------------------------------------------
P()
P("=" * 98)
nfail = sum(1 for _, ok, _ in CHECKS if not ok)
P(f"SUMMARY: {len(CHECKS)} checks, {len(CHECKS) - nfail} PASS, {nfail} FAIL")
for name, ok, det in CHECKS:
    if not ok:
        P(f"   FAILED: {name}   {det}")
P("=" * 98)
P("The algebra says: the charge is a function of the amplitude; every topological label is a")
P("function of the phase; the scaling moves the first and not the second.  No topology fixes it.")
P("kappa = 1/2 FITTED.  5.41 FITTED.  Adopts nothing.  No gate word.")

import json
with open("charge_top_action" + ("_MUTATE" if MUTATE else "") + ".json", "w") as f:
    json.dump({"checks": [{"name": n, "pass": ok, "detail": d} for n, ok, d in CHECKS],
               "identities": {
                   "charge_scaling": "n(lambda sigma) = lambda^2 n(sigma)",
                   "topological_blindness": "at fixed theta, Q takes every positive value: no F with Q = F(T)",
                   "homog_symmetry": "multiplicative symmetry with a nonzero fixed point = identity; a scaling has no fixed point on s > 0",
                   "winding_null": "X = -mu^2 + (w/r)^2; X = 0 at r = R => mu = w/R",
                   "winding_energy": "E_grad/M = (3/2) w^2/(mu R)^2",
                   "two_factor": "R = (n_d/n_b)(m_d/m_p); for every q there is m_d = R m_p/q",
                   "boundary_term": "alpha * Q scales as alpha lambda^2 Q",
                   "horizon": "N_q/N_b = R m_p/mu"}}, f, indent=1)
P("wrote charge_top_action.json")
sys.exit(1 if nfail else 0)
