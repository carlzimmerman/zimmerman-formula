#!/usr/bin/env python3
"""QW9_S14B_FLUX — exact known answers for the frozen statements (sympy, no floating point).

Checks, in exact symbolic arithmetic and independently of Lean, the mathematical statements frozen
in FROZEN_CRITERIA.md §2:

  (K1) the flux identity  ∫_{ball a} ∂_j h = a² ∫_{S²} h(a·) θ_j   (F6/F7), for polynomial h;
  (K2) the sphere tangential-divergence identity  ∫_{S²}(∂_j U − θ_j D_θ U) = 2∫_{S²} U θ_j  (F4);
  (K3) the four mutations of the twins are false on at least one frozen case:
       T1 `a` for `a²`, T2 the sign flipped, T3 the constant `1` for `2`, T4 the θ_j weight
       deleted, T5 `a³` for `a²`.

Both sides of (K1) are evaluated by exact integration in spherical coordinates:
  x = (r sinφ cosψ, r sinφ sinψ, r cosφ), d³x = r² sinφ dr dφ dψ, dθ = sinφ dφ dψ,
with r ∈ [0,a], φ ∈ [0,π], ψ ∈ [0,2π].  Adopted nothing; no number is fitted; this is a control.

Exit 0 only if every check passes.
"""
import sys
import sympy as sp

r, a, ph, ps = sp.symbols('r a phi psi', positive=True)
X1 = r * sp.sin(ph) * sp.cos(ps)
X2 = r * sp.sin(ph) * sp.sin(ps)
X3 = r * sp.cos(ph)
Xcart = (X1, X2, X3)
# unit sphere coordinates
T1 = sp.sin(ph) * sp.cos(ps)
T2 = sp.sin(ph) * sp.sin(ps)
T3 = sp.cos(ph)
T = (T1, T2, T3)

y1, y2, y3 = sp.symbols('y1 y2 y3', real=True)
Ysym = (y1, y2, y3)
SUB = {y1: X1, y2: X2, y3: X3}

CASES = [
    ("x_1", lambda x: x[0], 1, sp.Rational(1)),
    ("x_1^3", lambda x: x[0] ** 3, 1, sp.Rational(1)),
    ("x_2^3", lambda x: x[1] ** 3, 2, sp.Rational(1)),
    ("x_1^2", lambda x: x[0] ** 2, 1, sp.Rational(1)),
    ("x_1 x_2", lambda x: x[0] * x[1], 2, sp.Rational(1)),
    ("x_1^3", lambda x: x[0] ** 3, 1, sp.Rational(2)),
    ("x_2^3", lambda x: x[1] ** 3, 2, sp.Rational(3)),
]

out = []
fails = 0


def rec(line):
    out.append(line)
    print(line, flush=True)


rec('# QW9_S14B_FLUX exact known answers (sympy %s). Information only; adopts nothing; changes no gate word.' % sp.__version__)
rec('# kappa = 1/2, 5.41 and L* FITTED; footings never pooled.')

for name, hfun, j, aval in CASES:
    # LHS: ∫_{ball a} ∂_j h  d³x  (Cartesian derivative, then spherical substitution)
    dh = sp.diff(hfun(Ysym), Ysym[j - 1]).subs(SUB)
    lhs = sp.integrate(sp.integrate(sp.integrate(dh * r ** 2 * sp.sin(ph), (r, 0, a)),
                                   (ph, 0, sp.pi)), (ps, 0, 2 * sp.pi))
    # RHS: a² ∫_{S²} h(a·) θ_j
    h_sphere = hfun([a * t for t in T])
    rhs = a ** 2 * sp.integrate(sp.integrate(h_sphere * T[j - 1] * sp.sin(ph), (ph, 0, sp.pi)),
                                (ps, 0, 2 * sp.pi))
    lhs = sp.simplify(lhs)
    rhs = sp.simplify(rhs)
    ok = sp.simplify(lhs - rhs) == 0
    fails += 0 if ok else 1
    rec('K1 h=%-8s j=%d a=%s : LHS = %-22s RHS = %-22s %s'
        % (name, j, aval, lhs, rhs, 'PASS' if ok else 'FAIL'))
    # the four mutations (only meaningful where the flux is nonzero)
    if sp.simplify(lhs) != 0:
        m1 = sp.simplify(lhs - a * (rhs / a ** 2))
        m2 = sp.simplify(lhs + rhs)
        m4 = sp.simplify(lhs - a ** 2 * sp.integrate(sp.integrate(h_sphere * sp.sin(ph),
                            (ph, 0, sp.pi)), (ps, 0, 2 * sp.pi)))
        m5 = sp.simplify(lhs - a ** 3 * (rhs / a ** 2))
        rec('   T1 (a for a^2) : residual %-14s %s' % (m1, 'FAILS AS REQUIRED' if m1 != 0 else 'PASSES (bad)'))
        rec('   T2 (sign flip)  : residual %-14s %s' % (m2, 'FAILS AS REQUIRED' if m2 != 0 else 'PASSES (bad)'))
        rec('   T4 (no theta_j) : residual %-14s %s' % (m4, 'FAILS AS REQUIRED' if m4 != 0 else 'PASSES (bad)'))
        rec('   T5 (a for a^3)  : residual %-14s %s' % (m5, 'FAILS AS REQUIRED' if m5 != 0 else 'PASSES (bad)'))
        fails += (1 if m1 == 0 else 0) + (1 if m2 == 0 else 0) + (1 if m4 == 0 else 0) + (1 if m5 == 0 else 0)
    else:
        rec('   (flux vanishes: case not used for the mutations)')

# K2: the sphere tangential-divergence identity for U = x_m^n  and U = x_1 x_2 x_3
SCASES = [
    ("x_1^3", lambda x: x[0] ** 3),
    ("x_1^2", lambda x: x[0] ** 2),
    ("x_1 x_2 x_3", lambda x: x[0] * x[1] * x[2]),
    ("x_2^4", lambda x: x[1] ** 4),
]
for name, Ufun in SCASES:
    Us = Ufun(T)
    Uc = Ufun(Ysym)
    part = [sp.diff(Uc, Ysym[k]).subs({y1: T[0], y2: T[1], y3: T[2]}) for k in range(3)]
    radial = sum(T[k] * part[k] for k in range(3))
    for j in (1, 2, 3):
        lhs = sp.integrate(sp.integrate((part[j - 1] - T[j - 1] * radial) * sp.sin(ph),
                                        (ph, 0, sp.pi)), (ps, 0, 2 * sp.pi))
        rhs = 2 * sp.integrate(sp.integrate(Us * T[j - 1] * sp.sin(ph), (ph, 0, sp.pi)),
                               (ps, 0, 2 * sp.pi))
        lhs = sp.simplify(lhs)
        rhs = sp.simplify(rhs)
        ok = sp.simplify(lhs - rhs) == 0
        fails += 0 if ok else 1
        rec('K2 U=%-12s j=%d : LHS = %-18s RHS = %-18s %s'
            % (name, j, lhs, rhs, 'PASS' if ok else 'FAIL'))
        if lhs != 0:
            m3 = sp.simplify(lhs - (rhs / 2))
            rec('   T3 (1 for 2)   : residual %-14s %s' % (m3, 'FAILS AS REQUIRED' if m3 != 0 else 'PASSES (bad)'))
            fails += 1 if m3 == 0 else 0

rec('# checks failed: %d' % fails)
rec('QW9_S14B_FLUX KNOWN ANSWERS %s' % ('OK' if fails == 0 else 'FAILED'))
open('qw9_known_answers.out', 'w').write('\n'.join(out) + '\n' +
    'qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n'
    'pooled; adopts nothing; changes no gate word.\n')
sys.exit(0 if fails == 0 else 1)
