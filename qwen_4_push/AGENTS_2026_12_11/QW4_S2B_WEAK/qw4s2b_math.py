#!/usr/bin/env python3
"""QW4_S2B_WEAK witness arithmetic. Carl's decision (2026-12-11). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled (no footing numbers
appear here: this lane is pure mathematics on the static AQUAL sector).

Exact rational witness computations for the frozen criteria T1-T8, plus numerical refutations of
twins W1 and W4, plus labelled double-precision checks (sqrt/log quantities are FLOATS, never
exact claims). Stdlib only (fractions, math); no network. Every printed number names its source
theorem and hypothesis set. Writes qw4_s2b_math.out."""
import math, sys
from fractions import Fraction as F

OUT = []
def emit(s):
    OUT.append(s); print(s)

emit("# QW4_S2B_WEAK math witness script (qw4s2b_math.py). Exact rationals marked EXACT;")
emit("# irrational quantities marked FLOAT (double precision, informational only).")
emit("# kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
emit("")

# ---------- T1 witness: u = id on [0,1]; LHS exact, bound by pointwise sup ----------
# LHS = int_0^1 (x - 1/2)^2 dx = 1/12 (exact, antiderivative (x-1/2)^3/3)
lhs_id = F(1, 3) * ((F(1) - F(1, 2)) ** 3 - (F(0) - F(1, 2)) ** 3)
emit(f"T1 witness (u = id, a = 0, b = 1, ContDiff R 1 id, 0 < 1): EXACT LHS = int (x-1/2)^2 = {lhs_id}")
emit(f"T1 witness RHS = (b-a)^2 * int (deriv id)^2 = 1 * 1 = 1; check LHS <= RHS: {lhs_id <= 1}")
assert lhs_id == F(1, 12) and lhs_id <= 1

# constant-function witness: both sides 0
emit("T1 witness (u = 0, a = 0, b = 1): EXACT LHS = 0, RHS = 0; 0 <= 0 holds.")

# ---------- W1 refutation: constant dropped, (b-a) instead of (b-a)^2 ----------
# u = x on [0,24]: LHS = int_0^24 (x-12)^2 dx = 24^3/12 = 1152 ;
# mutant RHS = (b-a) * int_0^24 (deriv u)^2 = 24 * 24 = 576
L_w1 = F(24) ** 3 / 12
R_w1 = F(24) * F(24)
emit(f"W1 refutation (u = x, a = 0, b = 24): EXACT LHS = 24^3/12 = {L_w1}, mutant-RHS = (b-a)*int(u')^2 = 24*24 = {R_w1}")
emit(f"W1 refutation: LHS > RHS_mutant: {L_w1 > R_w1}  => constant (b-a) is FALSE as claimed in W1")
assert L_w1 == 1152 and R_w1 == 576 and L_w1 > R_w1

# ---------- T2 witness: a = t = 1 ----------
t2_lhs = (F(1, 2) ** 3) / (1 + F(1, 2))          # (t/2)^3/(a+t/2)
t2_rhs = F(1, 8) * (F(1) ** 3) / (1 + 1)          # (1/8) t^3/(a+t)
emit(f"T2 witness (a = 1, t = 1): EXACT LHS = (1/2)^3/(3/2) = {t2_lhs}, RHS = (1/8)*1/2 = {t2_rhs}; LHS >= RHS: {t2_lhs >= t2_rhs}")
assert t2_lhs >= t2_rhs
# spot checks on a grid (EXACT rational arithmetic)
ok = True
for ti in range(0, 41):
    for ai in range(1, 21):
        t = F(ti, 10); a = F(ai, 4)
        if (t / 2) ** 3 / (a + t / 2) < (1 / 8) * t ** 3 / (a + t):
            ok = False
emit(f"T2 grid check (t in 0..4 step 0.1, a in 0.25..5 step 0.25, EXACT): all hold: {ok}")
assert ok

# ---------- T3/T5 density values (FLOATS: involve log) ----------
def fB(s):  # form B profile integrand, s >= 0: s^2 - 2s + 2 log(1+s)
    return s * s - 2 * s + 2 * math.log1p(s)

K_c, K_a0 = 1.0, 1.0  # witness coefficient K = <1,1>
b01 = fB(K_c / K_a0 * 1.0 / K_a0)  # Pf(1) - Pf(0) with p=0,q=1: fB(1)
emit(f"T3 witness densities (K = <1,1>, p = 0, q = 1, measure = volume on Icc 0 1; FLOATS):")
emit(f"  formBBregman K 0 1 = fB(1) = {b01:.10f}; growth density at q=1 = 1^3/(1+1) = 0.5")
emit(f"  inequality (c/(8 a0^2)) * int growth = (1/8)*0.5*len = {0.125*0.5*1.0:.10f} <= int B = {b01*1.0:.10f}: {0.125*0.5*1.0 <= b01}")
assert 0.125 * 0.5 <= b01

# T5 witness values (FLOATS)
b02 = fB(2.0); b015 = fB(1.5)
rhs_mid = (b01 + b02) / 2 - b015
lhs_mid = (1.0 / 64.0) * (1.0 ** 3 / (1.0 + 1.0))  # (c/(64 a0^2)) * int ||q-r||^3/(a0+||q-r||), q-r = -1, len 1
emit("T5 witness (K = <1,1>, p = 0, q = 1, r = 2, measure = volume on Icc 0 1; FLOATS):")
emit(f"  fB(1) = {b01:.10f}, fB(2) = {b02:.10f}, fB(3/2) = {b015:.10f}")
emit(f"  midpoint RHS = (fB(1)+fB(2))/2 - fB(3/2) = {rhs_mid:.10f}")
emit(f"  midpoint LHS = (1/64) * 1/2 = {lhs_mid:.10f}; LHS <= RHS: {lhs_mid <= rhs_mid}")
assert lhs_mid <= rhs_mid

# ---------- T4 witness and W4 refutation ----------
# a0 = 1, q = 1 on a set of measure m (subset of Icc 0 1): growth density = 1/2
m4 = F(1, 2)
lhs4 = F(1) ** 3 * m4                 # int_{||q||<=a0} ||q||^3 = 1 * m4
intM4 = (F(1) ** 3 / (1 + 1)) * m4    # int growth density = (1/2)*m4
emit(f"T4 witness (a0 = 1, q = 1 on set of measure 1/2, EXACT): LHS(a) = {lhs4}, 2*a0*intM = {2*1*intM4}; LHS <= RHS: {lhs4 <= 2*1*intM4}")
assert lhs4 <= 2 * intM4
emit(f"  (equality case: {lhs4 == 2*intM4} -- the constant 2*a0 is attained)")
emit(f"  large part: int_{{||q||>a0}} ||q||^2 = 0 <= 2*intM = {2*intM4}: {0 <= 2*intM4}")
# W4 refutation: tightened constant a0 instead of 2*a0
emit(f"W4 refutation (same data, EXACT): mutant RHS = a0*intM = {1*intM4}; LHS = {lhs4}; LHS > mutant-RHS: {lhs4 > 1*intM4}")
assert lhs4 > intM4

# ---------- T8 witness: c = a = 1; d(t) = 2t^2/(1+t); dInv(s) = (s + sqrt(s^2+8s))/4 ----------
c8, a8 = 1.0, 1.0
def d8(t): return (2 * c8 / a8 ** 2) * t * t / (a8 + t)
def dInv8(s): return a8 ** 2 * (s + math.sqrt(s * s + 8 * c8 * s / a8)) / (4 * c8)
emit("T8 witness (c = a = 1, EXACT at t = s = 1; FLOATS elsewhere):")
emit(f"  d(1) = {d8(1.0):.10f} (EXACT 1); dInv(1) = (1+sqrt(9))/4 = {dInv8(1.0):.10f} (EXACT 1)")
assert abs(d8(1.0) - 1.0) < 1e-12 and abs(dInv8(1.0) - 1.0) < 1e-12
for t in (0.5, 1.0, 2.0, 3.7):
    rt = dInv8(d8(t))
    emit(f"  FLOAT check dInv(d({t})) = {rt:.10f}; |rt - t| = {abs(rt-t):.3e}")
    assert abs(rt - t) < 1e-9
for s in (0.1, 1.0, 5.0):
    rs = d8(dInv8(s))
    emit(f"  FLOAT check d(dInv({s})) = {rs:.10f}; |rs - s| = {abs(rs-s):.3e}")
    assert abs(rs - s) < 1e-9
# monotonicity spot checks (FLOATS)
ts = [0.0, 0.25, 0.5, 1.0, 2.0, 5.0]
mono = all(d8(x) < d8(y) for x, y in zip(ts, ts[1:]) if x != y or True)
emit(f"  FLOAT check d strictly increasing on sampled grid {ts}: {mono}")
assert mono

# ---------- summary ----------
emit("")
emit("ALL EXACT RATIONAL ASSERTIONS PASSED; ALL FLOAT CHECKS PASSED WITHIN 1e-9.")
emit("Numbers above are mathematical witnesses only: no measurement, no fit, no gate number.")
emit("")
emit("qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never")
emit("pooled; adopts nothing; changes no gate word.")

with open(sys.argv[1] if len(sys.argv) > 1 else "qw4_s2b_math.out", "w") as fh:
    fh.write("\n".join(OUT) + "\n")

# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.
