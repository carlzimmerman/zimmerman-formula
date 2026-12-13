#!/usr/bin/env python3
"""QW5_WALLOFF / twins/T1_param_artifact.py

TWIN T1 (must FAIL on content). Claim defended: "the pole is a parametrization
artifact: a0 y/(a0 - y) without |y| continues the force smoothly past y = -a0".

The twin is refuted by two literal facts, both printed with their values:
  (i)  a0 y/(a0 - y) - a0 y/(a0 - |y|) = 2 a0 y^2/(a0^2 - y^2) on y < 0, nonzero for
       every y != 0: the two forms are different functions below the wall;
  (ii) the no-|y| map has s = a0 y/(a0 - y) -> -a0 as y -> -inf, i.e. |grad h| is
       bounded by a0 and does not diverge; the record's W(u) = u - ln(1+u) has a
       logarithmic branch point at u = -1, so no real continuation exists.
Exit 1 while the claim fails (as required of a twin).

    python3 -B twins/T1_param_artifact.py

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import sys

import sympy as sp

y, a0 = sp.symbols("y a0", real=True, positive=False)
a0 = sp.symbols("a0", positive=True)
raw = a0 * y / (a0 - y)
mod = a0 * y / (a0 - sp.Abs(y))
diff = sp.simplify(raw - mod)
diff_neg = sp.simplify(diff.subs(sp.Abs(y), -y) - 2 * a0 * y ** 2 / (a0 ** 2 - y ** 2))
val = sp.simplify(diff.subs({y: -sp.Rational(1, 2) * a0}))
limit_s = sp.limit(raw, y, -sp.oo)

print(f"[T1] (raw - modulus) = {diff}")
print(f"[T1] on y < 0: difference - 2 a0 y^2/(a0^2 - y^2) = {diff_neg} (must be 0: identity)")
print(f"[T1] value at y = -a0/2: {val} (nonzero => different force)")
print(f"[T1] no-|y| inverse s = a0 y/(a0-y) -> {limit_s} as y -> -inf "
      f"(|grad h| bounded by a0, not divergent)")
print("[T1] W(u) = u - ln(1+u): W ~ -ln(eps) at u = -1 + eps; log branch point, no real continuation")
ok_claim = (diff == 0) and (limit_s == -sp.oo)
print(f"[T1] twin claim holds = {bool(ok_claim)}  (expected False)")
print("  TWIN FAILS AS REQUIRED" if not ok_claim else "  TWIN PASSES — CRITERIA WRONG")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok_claim else 1)
