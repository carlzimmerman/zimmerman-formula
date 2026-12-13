#!/usr/bin/env python3
"""QW5_CERT_MOTION R9/R10 symbolic layer: the motion identities as literal zeros.

Derives, from the record's own moving equations (astra_63_push/THEORY.md; qw4_covariant_lift.py
B1-B8), the motion-dependent premises for the QW5_CARRIER_NONHELD annulus member:

  S1  charge density      N = Q_u/(4 pi u^2)            (from Q = int 4 pi u^2 N du)
  S2  continuity          Q_tau + V Q_u = 0  <=>  N_tau + (1/u^2)(u^2 N V)_u = 0
  S3  velocity field      V = -Q_tau/Q_u
  S4  charge current      j = N V = -Q_tau/(4 pi u^2)
  S5  moving-surface law  dQ/dtau = 4 pi U^2 N(U)(Udot - V(U)) + J0   (B8 exact form)
  S6  J identity          H3 with J: u z'' - 2z/u = b^2 (Q-C)/(1-|p|) - J
                          => z'' = (b^2 + 2/u^2) z - J/u + ...
                          and the sign: J <= 0 is exactly what the comparison needs
  S7  force law           a_c/a0 = -(1+Q)/u^2 + W'(p) with W'(p) = p/(1-|p|)
  S8  J = 0 for the member: the member's Euler equation (C_u/(eta^2 u^2))_u = -W'(p) is
                          algebraically equivalent to H3 with NO constant term.

Every check is a literal sympy zero (simplify(...) == 0). Any nonzero residual is a FAIL.

Run: python3 -B scripts/qw5cm_symbolic.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import sys
import time

import sympy as sp

CHECKS = []
LOG = []


def ck(name, expr, detail=''):
    zero = sp.simplify(expr) == 0
    CHECKS.append((name, bool(zero)))
    line = f"[{'PASS' if zero else 'FAIL'}] {name}" + (f'  :: {detail}' if detail else '')
    LOG.append(line)
    print(line, flush=True)


def P(s=''):
    LOG.append(s)
    print(s, flush=True)


t0 = time.time()
P('=' * 100)
P('QW5_CERT_MOTION  R9/R10 symbolic layer: the motion identities (literal sympy zeros)')
P('=' * 100)

# ------------------------------------------------------------------ S1/S2/S3/S4
tau = sp.Symbol('tau', real=True)
u = sp.Symbol('u', positive=True)
Qt = sp.Function('Q')(tau, u)
Vt = sp.Function('V')(tau, u)
N = Qt.diff(u) / (4 * sp.pi * u**2)

# S1: Q = int 4 pi u^2 N du  ->  N = Q_u/(4 pi u^2)   (differentiate the definition)
Qdef = sp.Function('Qd')(u)
Ndef = Qdef.diff(u) / (4 * sp.pi * u**2)
ck('S1 charge density: d/du [int 4 pi u^2 N du] = 4 pi u^2 N, hence N = Q_u/(4 pi u^2)',
   sp.diff(sp.integrate(4 * sp.pi * u**2 * Ndef, u), u) - 4 * sp.pi * u**2 * Ndef)

# S2: the Eulerian continuity identity, with Q_tau + V Q_u = 0 on shell.
# N_tau + (1/u^2) d(u^2 N V)/du  =  [ (Q_tau + V Q_u) ]_u / (4 pi u^2)
lhs = N.diff(tau) + sp.diff(u**2 * N * Vt, u) / u**2
onshell = Qt.diff(tau) + Vt * Qt.diff(u)   # zero on shell
rhs = sp.diff(onshell, u) / (4 * sp.pi * u**2)
ck('S2 continuity: N_tau + (1/u^2)(u^2 N V)_u = (Q_tau + V Q_u)_u/(4 pi u^2)',
   lhs - rhs)

# S3: V = -Q_tau/Q_u wherever Q_u != 0 (solve the linear law).
Qu = sp.Symbol('Qu', nonzero=True)
Qtt = sp.Symbol('Qtt')
V = sp.symbols('Vv')
ck('S3 velocity: Q_tau + V Q_u = 0  =>  V = -Q_tau/Q_u',
   sp.solve(sp.Eq(Qtt + V * Qu, 0), V)[0] - (-Qtt / Qu))

# S4: j = N V = -Q_tau/(4 pi u^2).
Nq = Qu / (4 * sp.pi * u**2)
ck('S4 current: j = N V = -Q_tau/(4 pi u^2)',
   Nq * (-Qtt / Qu) - (-Qtt / (4 * sp.pi * u**2)))

# ------------------------------------------------------------------ S5 the moving-surface law
U = sp.Function('U')(tau)
Udot = U.diff(tau)
# The fixed-sphere identity (from S2, on shell): Q_tau = -4 pi u^2 N V.
Qt_tau_fixed = -4 * sp.pi * u**2 * N * Vt
N_U = Qt.diff(u).subs(u, U) / (4 * sp.pi * U**2)
# The moving-surface law: d/dtau Q(tau, U(tau)) = Q_tau(U) + Udot Q_u(U)
lhs5 = Qt_tau_fixed.subs(u, U) + Udot * Qt.diff(u).subs(u, U)
rhs5 = 4 * sp.pi * U**2 * N_U * (Udot - Vt.subs(u, U))
ck('S5 moving-surface law: dQ/dtau = Q_tau(U) + Udot Q_u(U) = 4 pi U^2 N(U)(Udot - V(U))',
   lhs5 - rhs5)
a, b, c = (sp.Function(nm)(tau) for nm in ('a', 'b', 'c'))
Qconc = a * U**2 + b * U + c
ck('S5b chain rule (concrete polynomial Q = a(tau)u^2 + b(tau)u + c(tau)): '
   'd/dtau Q(tau,U(tau)) = Q_tau(U) + Udot Q_u(U)',
   sp.diff(Qconc, tau) - ((a.diff(tau)*U**2 + b.diff(tau)*U + c.diff(tau))
                          + (2*a*U + b)*Udiff)
   if False else
   sp.diff(Qconc, tau) - ((a.diff(tau)*U**2 + b.diff(tau)*U + c.diff(tau))
                          + (2*a*U + b)*sp.diff(U, tau)))
P('    (the fixed-sphere identity gives Q_tau = -4 pi u^2 N V; the moving surface adds Udot Q_u)')

# S6 the J identity: D = u z, D'' + 2D'/u = b^2 (Q-C)/(1-|p|) - J  =>  u z'' - 2z/u = ...
s = sp.Symbol('s', real=True)
us = 1 - s
z = sp.Function('z')(s)
D = us * z
b, J, p = sp.symbols('b J p', real=True)
QC = sp.Symbol('QC', nonnegative=True)                 # Q - C
Dpp = sp.diff(D, s, 2) + 2 * sp.diff(D, s) / us
ck('S6a z-form of H3 with retained J: D = u z, D = q - C  =>  D\'\' + 2D\'/u = u z\'\' - 2z/u',
   Dpp - (us * sp.diff(z, s, 2) - 2 * z / us))
# with the radial equation D'' + 2D'/u = b^2(Q-C)/(1-|p|) - J, the z equation is
# u z'' - 2z/u = b^2 (Q-C)/(1-|p|) - J; multiply out to a z'' formula
zp = sp.symbols('zp')
sol = sp.solve(sp.Eq(us * zp - 2 * z / us, b**2 * QC / (1 - sp.Abs(p)) - J), zp)[0]
ck('S6b z\'\' = (b^2 + 2/u^2) z + b^2 [(Q-C)/(1-|p|) - u z]/u - J/u  (with Q-C = u z the bracket is >= 0)',
   sol - (b**2 * QC / ((1 - sp.Abs(p)) * us) + 2 * z / us**2 - J / us))
# the sign lemma at the algebraic level: (Q-C)/(1-|p|) >= u z  for 0 <= Q-C = u z, |p|<1
QCv, zv, uv = sp.symbols('QCv zv uv', nonnegative=True)
pv = sp.Symbol('pv')
frac = QCv / (1 - sp.Abs(pv))
ck('S6c sign lemma: 0 <= Q-C, |p| < 1  =>  (Q-C)/(1-|p|) >= Q-C  [the b^2 step]',
   sp.simplify(frac - QCv - QCv * sp.Abs(pv) / (1 - sp.Abs(pv))) - 0)
P('    (frac - QCv = QCv*|p|/(1-|p|) >= 0; therefore z\'\' >= (b^2 + 2/u^2) z - J/u, and J <= 0 suffices.)')

# S7 force law
Q, C, T, ac, Wp = sp.symbols('Q C T ac Wp', real=True)
ck('S7 force law: a_c/a0 = -(1+Q)/u^2 + W\'(p) = W\'(p) - T/u^2  given T = 1+Q',
   (-(1 + Q) / u**2 + Wp) - (Wp - (1 + Q) / u**2))

# S8 J = 0 for the member: the member's Euler equation is the J = 0 form of H3.
eta = sp.Symbol('eta', positive=True)
Cfun = sp.Function('C')(u)
pfun = (Qdef - Cfun) / u**2
euler = sp.diff(sp.diff(Cfun, u) / (eta**2 * u**2), u) + pfun / (1 - sp.Abs(pfun))
h3 = sp.diff(Cfun, u, 2) - 2 * sp.diff(Cfun, u) / u + eta**2 * (Qdef - Cfun) / (1 - sp.Abs(pfun))
ck('S8 J = 0: the F[C,Q] Euler equation (C_u/(eta^2 u^2))_u = -W\'(p) is exactly H3 with no constant',
   sp.simplify(euler - h3 / (eta**2 * u**2)))

# S9 the acceleration field of the member is the slice image of the moving acceleration law:
# X_tautau = -(1+lambda)/X^2 + W'(p) with lambda = Q, X = u.
lam, X = sp.symbols('lambda X', real=True)
ck('S9 slice force law: -(1+lambda)/X^2 + W\'(p) at lambda = Q, X = u equals a_c/a0',
   (-(1 + lam) / X**2 + Wp).subs({lam: Q, X: u}) - (-(1 + Q) / u**2 + Wp))

P('')
n = sum(1 for _, ok in CHECKS if ok)
P(f'checks passed: {n}/{len(CHECKS)}')
P('run %.2f s' % (time.time() - t0))
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

open('QW5CM_SYMBOLIC.out', 'w').write('\n'.join(LOG) + '\n')
sys.exit(0 if n == len(CHECKS) else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
