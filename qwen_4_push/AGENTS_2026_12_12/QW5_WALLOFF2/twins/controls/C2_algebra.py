#!/usr/bin/env python3
"""QW5_WALLOFF2 / twins/controls/C2_algebra.py — control C2: F1a-F1d's literal identities.

Exact sympy residuals of FROZEN_CRITERIA.md section 2.  Every residual must be
exactly 0; exit 0 iff all checks pass.  No number of the lane depends on this
script's floating point: everything here is symbolic.

    python3 -B twins/controls/C2_algebra.py

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import sys

import sympy as sp

OUT = []


def P(*x):
    s = " ".join(str(y) for y in x)
    print(s, flush=True)
    OUT.append(s)


def check(name, residual, extra=""):
    ok = sp.simplify(residual) == 0
    P(f"[{name}] residual = {sp.simplify(residual)}  -> {'PASS' if ok else 'FAIL'}" + (f" | {extra}" if extra else ""))
    return ok


ok = True
x, eps, G, a0, M1, Qc, m, k, rQ = sp.symbols("x eps G a0 M Q m k r_Q", positive=True)

# ---------------------------------------------------------------- F1b: the four literal pieces
P("== F1b: the four literal pieces of Phi (each derivative vs the force term)")
ok &= check("V_bar", sp.diff(-G * M1 / sp.sqrt(x ** 2 + eps ** 2), x)
            - G * M1 * x / (x ** 2 + eps ** 2) ** sp.Rational(3, 2))
ok &= check("V_dust", sp.diff(-G * Qc / x, x) - G * Qc / x ** 2)
ok &= check("V_bg", sp.diff(-sp.Rational(1, 2) * k * x ** 2, x) + k * x, "Phi_bg = -k x^2/2, F_bg = +k x")
ok &= check("V_law", sp.diff(-G * m / x + (G * m / rQ) * sp.atanh(rQ / x), x)
            - (G * m / x ** 2 - G * m / (x ** 2 - rQ ** 2)))

# ---------------------------------------------------------------- F1a/F1b: the full potential
P("")
P("== F1a/F1b: -dPhi/dx = F_full, literally (r_Q^2 = G m/a0 substituted)")
Phi = (-G * M1 / sp.sqrt(x ** 2 + eps ** 2) - G * Qc / x - sp.Rational(1, 2) * k * x ** 2
       - G * m / x + (G * m / rQ) * sp.atanh(rQ / x))
Ffull = (-G * M1 * x / (x ** 2 + eps ** 2) ** sp.Rational(3, 2) - G * Qc / x ** 2 + k * x
         - G * m / x ** 2 + G * m / (x ** 2 - rQ ** 2))
res = sp.simplify(sp.diff(Phi, x) + Ffull)
ok &= check("full_derivative", res)

# ---------------------------------------------------------------- the law sector alone
P("")
P("== the law sector: -y + U(y) with y = G m/x^2, U(y) = a0 y/(a0 - y), r_Q^2 = G m/a0")
y = G * m / x ** 2
U = a0 * y / (a0 - y)
law = -y + U
law_alt = -G * m / x ** 2 + G * m / (x ** 2 - rQ ** 2)
ok &= check("law_identity", sp.simplify(law.subs(rQ, sp.sqrt(G * m / a0)) - law_alt.subs(rQ, sp.sqrt(G * m / a0))))

# ---------------------------------------------------------------- V_law is strictly decreasing
P("")
P("== F1d: dV_law/dx = -G m r_Q^2/(x^2 (x^2-r_Q^2)) < 0 for x > r_Q")
dV = sp.simplify(sp.diff(-G * m / x + (G * m / rQ) * sp.atanh(rQ / x), x)
                 + G * m * rQ ** 2 / (x ** 2 * (x ** 2 - rQ ** 2)))
ok &= check("V_law_decreasing", dV, "sign: -Gm r_Q^2/(x^2(x^2-r_Q^2)) < 0 on x > r_Q")

# ---------------------------------------------------------------- Phi -> +inf at r_Q
P("")
P("== F1d: Phi -> +inf as x -> r_Q^+")
lim = sp.limit(-G * m / x + (G * m / rQ) * sp.atanh(rQ / x), x, rQ, '+')
P(f"[limit_at_rQ] V_law -> {lim}  -> {'PASS' if lim == sp.oo else 'FAIL'}")
ok &= (lim == sp.oo)

# ---------------------------------------------------------------- the turning root: uniqueness and monotonicity
P("")
P("== F1d: the root of artanh(u) - u = lam on (0,1), lam = E r_Q/(G m) > 0")
u, lam = sp.symbols("u lam", positive=True)
g = sp.atanh(u) - u - lam
dg = sp.simplify(sp.diff(g, u) - u ** 2 / (1 - u ** 2))
ok &= check("root_monotone", dg, "g' = u^2/(1-u^2) > 0 on (0,1): unique root; r_t decreasing in E")
P(f"[root_limits] g(0+) = -lam, g(1-) = +inf -> a root exists for every lam > 0: "
  f"{sp.limit(g, u, 0, '+')} / {sp.limit(g, u, 1, '-')}")

# ---------------------------------------------------------------- the m < 0 branch (check only, not used)
P("")
P("== the m < 0 branch (check only; the barrier never reflects m <= 0)")
mu = sp.symbols("mu", positive=True)
Vneg = G * mu / x - (G * mu / rQ) * sp.atanh(rQ / x)
# y = -G mu/x^2 < 0, U(y) = a0 y/(a0 - |y|) = -a0 |y|/(a0 - |y|) -> -y + U = +G mu/x^2 - G mu/(x^2 - rQ^2)
yneg = -G * mu / x ** 2
Uneg = a0 * yneg / (a0 - sp.Abs(yneg))
Fneg = (-yneg + Uneg).subs(rQ, sp.sqrt(G * mu / a0))
dVn = sp.diff(Vneg, x).subs(rQ, sp.sqrt(G * mu / a0))
ok &= check("m_neg_branch", sp.simplify(dVn + Fneg), "the m<0 sink branch: -dV/dx = -y + U(y)")

# ---------------------------------------------------------------- the two footings' a0 (floats, exact rationals)
P("")
P("== the two footings: a0 in the device's units (kpc, km/s), exactly as the record's constants give them")
KPC_M = 3.0857e19
for ft, a0si in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    val = a0si * KPC_M / 1e6
    P(f"[footing:{ft}] a0 = {a0si:.4e} m/s^2 -> {val:.6f} (km/s)^2/kpc")
    P(f"   r_Q(m=1e8 Msun) = sqrt(G m/a0) = {(4.30091e-6 * 1e8 / val) ** 0.5:.6f} kpc")

P("")
P(f"C2 ALL PASS = {bool(ok)}")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open("twins/controls/C2_algebra.out", "w").write(
    "QW5_WALLOFF2 control C2 — exact sympy residuals of FROZEN_CRITERIA section 2\n\n"
    + "\n".join(OUT) + "\n")
sys.exit(0 if ok else 1)
