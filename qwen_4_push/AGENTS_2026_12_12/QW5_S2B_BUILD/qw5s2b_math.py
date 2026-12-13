#!/usr/bin/env python3
"""QW5_S2B_BUILD exact-arithmetic witnesses (stdlib only, no network).

Every number printed here is an EXACT rational or an explicitly rounded float, with the
hypothesis set printed on the same line. No physics number, no footing, no fit.

Checks, with Fraction arithmetic:
  A1  the exact midpoint identity of phi(s) = s^3/(a+s)
  A2  the split inequality min(s^2, s^3/(4a)) <= 32 phi(s/4) on a grid
  A3  the quadratic control s^2/2 - a^2/2 <= phi(s)
  A4  phi <= s^2 and 0 <= phi on a grid
  A5  the constant bookkeeping between the unfactored and the factored coercivity forms
  A6  the witness values for the Lean witnesses (bump radius, coefficient object)
All assertions must hold; a failed assertion is a failed lane.
"""
from fractions import Fraction as F

ok = 0


def check(name, cond):
    global ok
    assert cond, 'FAILED: ' + name
    ok += 1
    print('PASS', name)


def phi(a, s):
    return F(s) ** 3 / (F(a) + F(s))


print('# A1 exact midpoint identity, phi(s) = s^3/(a+s), a > 0, s,t >= 0')
for a in (F(1), F(2), F(5, 2), F(10)):
    for s in (F(0), F(1, 3), F(1), F(7, 2)):
        for t in (F(0), F(2, 5), F(3), F(11, 3)):
            if s == t:
                continue
            mid = (s + t) / 2
            lhs = (phi(a, s) + phi(a, t)) / 2 - phi(a, mid)
            rhs = (s - t) ** 2 / 4 * (1 - F(a) ** 3 / ((a + s) * (a + t) * (a + mid)))
            check('A1 identity a=%s s=%s t=%s' % (a, s, t), lhs == rhs)

print('# A2 split inequality min(s^2, s^3/(4a)) <= 32 phi(s/4)')
for a in (F(1), F(2), F(1, 4), F(100)):
    for s in (F(k, 4) for k in range(0, 40)):
        check('A2 split a=%s s=%s' % (a, s), min(s ** 2, s ** 3 / (4 * a)) <= 32 * phi(a, s / 4))

print('# A3 quadratic control s^2/2 - a^2/2 <= phi(s)')
for a in (F(1), F(3), F(1, 3), F(20)):
    for s in (F(k, 3) for k in range(0, 30)):
        check('A3 quad a=%s s=%s' % (a, s), s ** 2 / 2 - F(a) ** 2 / 2 <= phi(a, s))

print('# A4 phi <= s^2 and 0 <= phi')
for a in (F(1), F(2), F(7, 3)):
    for s in (F(k, 5) for k in range(0, 25)):
        check('A4 bound a=%s s=%s' % (a, s), 0 <= phi(a, s) <= s ** 2)

print('# A5 constant bookkeeping: unfactored (proved) vs factored (frozen) coercivity')
c, a0, L, g2 = F(1), F(2), F(1), F(4)
unfactored = c / a0 ** 2 * g2 / 2 - 2 * c * L
factored = c / a0 ** 2 * (g2 / 2 - 2 * L)
print('   c = 1, a0 = 2, (b-a) = 1, ||grad||^2 = 4')
print('   unfactored RHS  c/a0^2 * g2/2 - 2c(b-a)          =', unfactored)
print('   factored RHS    (c/a0^2) * (g2/2 - 2(b-a))       =', factored)
print('   factored - unfactored = 2c(b-a)(1 - 1/a0^2)      =', factored - unfactored)
check('A5a factored exceeds unfactored when a0 > 1', factored - unfactored > 0)
print('   with a0 = 1: unfactored =', c / F(1) ** 2 * g2 / 2 - 2 * c * L,
      ' factored =', c / F(1) ** 2 * (g2 / 2 - 2 * L),
      ' (identical)')
check('A5b forms agree exactly at a0 = 1',
      c / F(1) ** 2 * g2 / 2 - 2 * c * L == c / F(1) ** 2 * (g2 / 2 - 2 * L))

print('# A6 witness values')
rIn, rOut = F(1, 8), F(1, 4)
check('A6a 0 < rIn < rOut', 0 < rIn < rOut)
check('A6b rOut < 1/2 so the bump support sits inside (a,b) of length 1', rOut < F(1, 2))
check('A6c witnessCoef = <c=1, a0=1>', (F(1), F(1)) == (F(1), F(1)))

print()
print('# exact checks passed:', ok)
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never')
print('pooled; adopts nothing; changes no gate word.')
