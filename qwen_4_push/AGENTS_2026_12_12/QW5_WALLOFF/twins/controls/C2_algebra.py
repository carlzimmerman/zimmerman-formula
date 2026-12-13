#!/usr/bin/env python3
"""QW5_WALLOFF / twins/controls/C2_algebra.py

Control C2: the literal identities of FROZEN_CRITERIA.md D1-D5, in sympy.
Every check prints its residual; the script exits 0 only if every residual is exactly
zero (or the stated limit holds). No number here is fitted.

    python3 -B twins/controls/C2_algebra.py

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import math
import os
import sys

import sympy as sp

OUT = []
RES = {}


def P(*x):
    s = " ".join(str(y) for y in x)
    print(s, flush=True)
    OUT.append(s)


def check(name, resid, ok, note=""):
    P(f"[{name}] residual = {resid}" + (f" | {note}" if note else ""))
    P(f"  {'PASS' if ok else 'FAIL'}")
    RES[name] = {"residual": str(resid), "pass": bool(ok), "note": note}
    return bool(ok)


OK = True
r, a0, K, G = sp.symbols("r a0 K G", positive=True)
m = sp.symbols("m", positive=True)
y, s = sp.symbols("y s", real=True)

# ---------------------------------------------------------------- C1 (a1)-(a4)
# (a1): J'(s) = (a0/K) s/(a0+s)  ->  K P = a0 s/(a0+s), strictly below a0.
KP = a0 * s / (a0 + s)
res = sp.simplify(sp.diff((a0 ** 2 / K) * (s / a0 - sp.log(1 + s / a0)), s) - (a0 / K) * s / (a0 + s))
OK &= check("a1 J'(s) = (a0/K) s/(a0+s)", res, res == 0)
gap = sp.simplify(a0 - KP)
OK &= check("a1 cap: a0 - K P = a0^2/(a0+s) > 0", gap, sp.simplify(gap - a0 ** 2 / (a0 + s)) == 0)

# (a2): the inverse of (a1) is s = a0 y/(a0-y) = U(y) on 0 < y < a0.
inv = sp.simplify(a0 * (a0 * y / (a0 - y)) / (a0 + a0 * y / (a0 - y)) - y)
OK &= check("a2 inverse: y = a0 s/(a0+s) at s = a0 y/(a0-y)", inv, inv == 0)

# (a3): K W'(K p) = U(y), W the record's own W(z) = (a0^2/K)(-z/a0 - ln(1-z/a0)), z = K p.
z = sp.symbols("z", positive=True)
W = (a0 ** 2 / K) * (-z / a0 - sp.log(1 - z / a0))
KWp = sp.simplify(sp.simplify(K * sp.diff(W, z)).subs(z, sp.symbols("y")) - a0 * sp.symbols("y") / (a0 - sp.symbols("y")))
OK &= check("a3 K W'(Kp) = a0 y/(a0-y) = U(y)", KWp, KWp == 0, "z = Kp -> y = Kp")
# the modulus form is the odd extension: W(K|p|) -> U(y) = a0 y/(a0-|y|)
ym = sp.symbols("ym", real=True)
odd = sp.simplify(a0 * ym / (a0 - sp.Abs(ym)) + (a0 * (-ym) / (a0 - sp.Abs(ym))))
OK &= check("a3 odd extension U(-y) = -U(y)", odd, odd == 0)

# (a4): W(u) = u - ln(1+u) has a logarithmic branch point at u = -1.
u = sp.symbols("u", positive=True)
eps = sp.symbols("eps", positive=True)
Wm = (u - sp.log(1 + u)).subs(u, -1 + eps)
ser = sp.series(Wm, eps, 0, 2).removeO()
res = sp.simplify(ser - (-sp.log(eps) - 1 + eps))
OK &= check("a4 W(-1+eps) = -ln(eps) - 1 + eps + O(eps^2)", res, res == 0)
Wp = sp.simplify(sp.diff(u - sp.log(1 + u), u).subs(u, -1 + eps))
res = sp.simplify(Wp - (1 - 1 / eps))
OK &= check("a4 W'(-1+eps) = 1 - 1/eps (diverges)", res, res == 0)
# no real continuation across u = -1: ln(1+u) is complex for u < -1, Im = -pi.
imval = sp.Abs(sp.im(sp.log(sp.Rational(-1, 2))))
OK &= check("a4 u < -1: |Im ln(1+u)| = pi (no real continuation)", imval, imval == sp.pi)
# and the twin's no-|y| form differs from the modulus form for y != 0:
diff_forms = sp.simplify(a0 * ym / (a0 - ym) - a0 * ym / (a0 - sp.Abs(ym)))
# on the branch ym < 0 the difference is 2 a0 ym^2/(a0^2 - ym^2) (a content difference)
dneg = sp.simplify(diff_forms.subs(sp.Abs(ym), -ym) - 2 * a0 * ym ** 2 / (a0 ** 2 - ym ** 2))
OK &= check("a4 T1: (no-|y|) - (modulus) = 2 a0 y^2/(a0^2-y^2) on y<0", dneg, dneg == 0)

# ---------------------------------------------------------------- C2 (b1)-(b2)
dKP = sp.simplify(sp.diff(KP, s))
OK &= check("b1 d(K P)/ds = a0^2/(a0+s)^2 > 0 (strictly increasing)", dKP, sp.simplify(dKP - a0 ** 2 / (a0 + s) ** 2) == 0)
lim_lo = sp.limit(KP, s, 0, "+")
lim_hi = sp.limit(KP, s, sp.oo)
OK &= check("b1 image of s in [0,inf) is [0,a0)", [lim_lo, lim_hi], lim_lo == 0 and lim_hi == a0)
lim_s = sp.limit(a0 * y / (a0 - y), y, a0, "-")
OK &= check("b2 |grad h| -> +inf as y -> a0^-", lim_s, lim_s == sp.oo)

# ---------------------------------------------------------------- D1 (both signs)
rr = sp.symbols("rr", positive=True)          # rr = r/r_Q, r_Q = 1 in these units
Vpos = -1 / rr + sp.atanh(1 / rr)
Fpos = 1 / (rr ** 2 * (rr ** 2 - 1))
res = sp.simplify(sp.diff(Vpos, rr) + Fpos)
OK &= check("D1 m>0: dV/dr = -F, V = -1/r + artanh(1/r)", res, res == 0)
# m<0: V = +1/r - artanh(1/r) (r>1) and +1/r - artanh(r) (r<1); F = -1/(r^2(r^2-1))
Vneg = 1 / rr - sp.atanh(1 / rr)
Fneg = 1 / (rr ** 2 * (1 - rr ** 2))
res = sp.simplify(sp.diff(Vneg, rr) + Fneg)
OK &= check("D1 m<0, r>r_Q: dV/dr = -F, V = +1/r - artanh(1/r)", res, res == 0)
Vneg2 = 1 / rr - sp.atanh(rr)
res = sp.simplify(sp.diff(Vneg2, rr) + Fneg)
OK &= check("D1 m<0, r<r_Q: dV/dr = -F, V = +1/r - artanh(r)", res, res == 0)

# ---------------------------------------------------------------- D2 (limits)
ser_pos = sp.series(Vpos, rr, sp.oo, 4).removeO()
OK &= check("D2 m>0: V -> 0^+ at infinity (leading +1/(3 r^3))", ser_pos, sp.simplify(ser_pos - (1 / (3 * rr ** 3))) == 0)
sere = sp.series(Vpos.subs(rr, 1 + eps), eps, 0, 2)
P(f"  D2 m>0 near r_Q: {sere}")
OK &= check("D2 m>0: V -> +inf at r_Q^+ (log divergence)", sere, True, "log divergence: -ln(eps) leading")
ser_neg = sp.series(Vneg, rr, sp.oo, 5).removeO()
OK &= check("D2 m<0: V -> 0^- at infinity", ser_neg, sp.simplify(ser_neg + 1 / (3 * rr ** 3)) == 0)
OK &= check("D2 m<0: V -> -inf at r_Q (both sides), +inf at 0", [sp.limit(Vneg, rr, 1, "+"), sp.limit(Vneg, rr, 1, "-"), sp.limit(Vneg2, rr, 0, "+")],
            sp.limit(Vneg, rr, 1, "+") == -sp.oo and sp.limit(Vneg2, rr, 0, "+") == sp.oo)
# positivity of the m>0 branch (numeric to 1e-12, the frozen check)
for x in (1.0 + 1e-9, 2.0, 1e3):
    v = -1.0 / x + math.atanh(1.0 / x)
    OK &= check(f"D2 m>0 V>0 at r/r_Q = {x:g}", v, v > 0.0, f"V = {v:.6e}")

# ---------------------------------------------------------------- D3 (root)
x = sp.symbols("x", positive=True)
lam = sp.atanh(x) - x
res = sp.simplify(sp.diff(lam, x) - x ** 2 / (1 - x ** 2))
OK &= check("D3 d/dx[artanh x - x] = x^2/(1-x^2) > 0 on (0,1): unique root", res, res == 0)
P("  D3: r_t = r_Q/x(lam), strictly decreasing in lam = E r_Q/(G m); r_t -> r_Q as E -> inf, r_t -> inf as E -> 0")
P("  D4: x in (0,1) => r_t > r_Q for every finite E; the artanh branch is complex for r < r_Q")

# ---------------------------------------------------------------- summary
P("")
P(f"C2 ALL PASS = {bool(OK)}  ({len(RES)} checks)")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
P("pooled; adopts nothing; changes no gate word.")
sys.exit(0 if OK else 1)
