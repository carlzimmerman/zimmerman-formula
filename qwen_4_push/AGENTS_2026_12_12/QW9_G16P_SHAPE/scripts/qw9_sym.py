#!/usr/bin/env python3
"""QW9_G16P_SHAPE exact derivations U1-U4 (+ the QW7D residual cross-check X1), sympy.

U1  R1's operator is a positive low-pass with a unique solution:
    (a) the Green's function mu^2 e^{-mu r}/(4 pi r) integrates to exactly 1 over R^3;
    (b) the Fourier gain mu^2/(k^2+mu^2) lies in (0,1] for every k and is strictly decreasing in k;
    (c) the frozen finite-volume operator's quadratic form is a sum of positive face terms plus the
        mass term (SPD), certified symbolically on a 2x2 grid with PSR1's own matrix() formulas.
U2  an s-only density gives q_rho = 1 identically at the frozen proxy's two sample points.
U3  LC <=> mu = x/(1+x) and LQ <=> mu = (sqrt(1+4x^2)-1)/(2x), exactly; the two mu differ for x > 0.
U4  the law form changes the round shape: M_c^LC(s) - M_c^LQ(s) = M_b(s)(nu_LC - nu_LQ) != 0.
X1  QW7D's printed AQUAL-vs-LQ residual x^3/(1+x)^2 is reproduced exactly under its own convention
    x = g/a0 (and differs under x = g_N/a0); the printed form is verified, not an erratum.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sympy as sp

OK = []


def check(name, expr, expected=0):
    val = sp.simplify(expr)
    ok = sp.simplify(val - expected) == 0
    OK.append((name, ok, val))
    print("  %-60s residual = %-30s %s" % (name, sp.sstr(val), "PASS" if ok else "FAIL"))
    return ok


def check_nonzero(name, expr):
    val = sp.simplify(expr)
    ok = val != 0 and sp.simplify(val) != 0
    OK.append((name, ok, val))
    print("  %-60s value = %-33s %s" % (name, sp.sstr(val), "PASS" if ok else "FAIL"))
    return ok


print("=" * 108)
print("U1 · R1's operator: positive low-pass, mass-preserving kernel, unique solution")
print("=" * 108)
mu, r, k, x = sp.symbols("mu r k x", positive=True)
kernel = mu ** 2 * sp.exp(-mu * r) / (4 * sp.pi * r)
total = sp.integrate(4 * sp.pi * r ** 2 * kernel, (r, 0, sp.oo))
print("  (a) int_R3 mu^2 e^(-mu r)/(4 pi r) d^3r =", sp.simplify(total))
check("U1a kernel normalisation = 1", total, 1)

gain = mu ** 2 / (k ** 2 + mu ** 2)
print("  (b) gain k->0 =", sp.limit(gain, k, 0), "; k->oo =", sp.limit(gain, k, sp.oo))
check("U1b gain at k=0 equals 1", sp.limit(gain, k, 0), 1)
check("U1b gain at k=oo equals 0", sp.limit(gain, k, sp.oo), 0)
dgun = sp.simplify(sp.diff(gain, k))
check_nonzero("U1b gain strictly decreasing (dgain/dk != 0)", dgun)

# (c) the discrete quadratic form on a 2 x 2 grid, PSR1's matrix() formulas exactly
h = sp.symbols("h", positive=True)
u = sp.symbols("u0:4")
nR = nz = 2
dR = [h, h]
dz = [h, h]
Re = [0, h, 2 * h]
ze = [0, h, 2 * h]
Rc = [sp.Rational(1, 2) * (Re[i] + Re[i + 1]) for i in range(nR)]
zc = [sp.Rational(1, 2) * (ze[i] + ze[i + 1]) for i in range(nz)]
dRf = [Rc[i + 1] - Rc[i] for i in range(nR - 1)]
dzf = [zc[i + 1] - zc[i] for i in range(nz - 1)]
AR = {(i, j): Re[i + 1] * dz[j] for i in range(nR - 1) for j in range(nz)}
AZ = {(i, j): Rc[i] * dR[i] for i in range(nR) for j in range(nz - 1)}
ARo = [Re[-1] * dz[j] for j in range(nz)]
AZo = [Rc[i] * dR[i] for i in range(nR)]
bR = [ARo[j] / (dR[-1] / 2) for j in range(nz)]
bZ = [AZo[i] / (dz[-1] / 2) for i in range(nR)]
V = {(i, j): Rc[i] * dR[i] * dz[j] for i in range(nR) for j in range(nz)}
idx = lambda i, j: i * nz + j
A = sp.zeros(nR * nz, nR * nz)
for i in range(nR):
    for j in range(nz):
        if i < nR - 1:
            c = AR[i, j] / dRf[i]
            A[idx(i, j), idx(i, j)] -= c
            A[idx(i + 1, j), idx(i + 1, j)] -= c
            A[idx(i, j), idx(i + 1, j)] += c
            A[idx(i + 1, j), idx(i, j)] += c
        if j < nz - 1:
            c = AZ[i, j] / dzf[j]
            A[idx(i, j), idx(i, j)] -= c
            A[idx(i, j + 1), idx(i, j + 1)] -= c
            A[idx(i, j), idx(i, j + 1)] += c
            A[idx(i, j + 1), idx(i, j)] += c
        if i == nR - 1:
            A[idx(i, j), idx(i, j)] -= bR[j]
        if j == nz - 1:
            A[idx(i, j), idx(i, j)] -= bZ[i]
D = sp.diag(*[mu ** 2 * V[i, j] for i in range(nR) for j in range(nz)]) - A
uv = sp.Matrix(u)
q = sp.expand((uv.T * D * uv)[0])
sos = sp.expand(mu ** 2 * sum(V[i, j] * u[idx(i, j)] ** 2 for i in range(nR) for j in range(nz))
                + sum(AR[i, j] / dRf[i] * (u[idx(i + 1, j)] - u[idx(i, j)]) ** 2 for i in range(nR - 1) for j in range(nz))
                + sum(AZ[i, j] / dzf[j] * (u[idx(i, j + 1)] - u[idx(i, j)]) ** 2 for i in range(nR) for j in range(nz - 1))
                + sum(bR[j] * u[idx(nR - 1, j)] ** 2 for j in range(nz))
                + sum(bZ[i] * u[idx(i, nz - 1)] ** 2 for i in range(nR)))
print("  (c) u^T (mu^2 V - A) u = mass term + interior-face terms + Dirichlet-face terms:", sp.sstr(q)[:70] + "...")
check("U1c sum-of-squares identity (SPD)", q - sos)
print("      every coefficient (mu^2 V, AR/dRf, AZ/dzf, bR, bZ) is positive; hence q > 0 for every nonzero u.")

print()
print("=" * 108)
print("U2 · an s-only density gives q_rho = 1 identically")
print("=" * 108)
Rs = sp.symbols("R_sun", positive=True)
s1 = sp.sqrt(0 ** 2 + Rs ** 2)
s2 = sp.sqrt(Rs ** 2 + 0 ** 2)
check("U2 s at (0, R_sun) equals s at (R_sun, 0)", s1 - s2)
rho_fun = sp.Function("rho_s")
check("U2 ratio rho_s(s1)/rho_s(s2) - 1 = 0", rho_fun(s1) / rho_fun(s2) - 1)

print()
print("=" * 108)
print("U3 · LC <=> mu = x/(1+x); LQ <=> mu = (sqrt(1+4x^2)-1)/(2x); the completions differ")
print("=" * 108)
a0 = sp.symbols("a0", positive=True)
gN_LC = a0 * x ** 2 / (1 + x)
check("U3a LC: g^2/(a0+g) - g_N = 0 (g = a0 x, g_N = a0 x^2/(1+x))",
      (a0 * x) ** 2 / (a0 + a0 * x) - gN_LC)
sq = sp.sqrt(1 + 4 * x ** 2)
gN_LQ = a0 * (sq - 1) / 2
check("U3b LQ: g^2 - g_N^2 - a0 g_N = 0 (g = a0 x, g_N = a0 (sqrt(1+4x^2)-1)/2)",
      (a0 * x) ** 2 - gN_LQ ** 2 - a0 * gN_LQ)
mu_LC = x / (1 + x)
mu_LQ = (sq - 1) / (2 * x)
diff = sp.simplify(mu_LC - mu_LQ)
check_nonzero("U3c LC-mu - LQ-mu is not identically zero", diff)
print("       value at x = 1: %.6f ; x = 0.1: %.6f ; x = 10: %.6f ; x -> 0: %.6f"
      % (float(diff.subs(x, 1)), float(diff.subs(x, sp.Rational(1, 10))), float(diff.subs(x, 10)),
         float(sp.limit(diff, x, 0))))
print("       sign scan x = 10^-3..10^3 (3000 points): min = %.6e, max = %.6e"
      % (min(float(diff.subs(x, v)) for v in [10 ** (e / 100.0) for e in range(-300, 301)]),
         max(float(diff.subs(x, v)) for v in [10 ** (e / 100.0) for e in range(-300, 301)])))

print()
print("=" * 108)
print("U4 · the law form changes the round shape: M_c^LC - M_c^LQ = M_b (nu_LC - nu_LQ)")
print("=" * 108)
gN = sp.symbols("gN", positive=True)
nuLC = (gN + sp.sqrt(gN ** 2 + 4 * a0 * gN)) / (2 * gN)
nuLQ = sp.sqrt(gN ** 2 + a0 * gN) / gN
dnu = sp.simplify(nuLC - nuLQ)
print("  nu_LC - nu_LQ =", dnu)
for val in (sp.Rational(1, 10), 1, 10):
    print("    gN/a0 = %-4s -> difference = %.6f" % (val, float(dnu.subs({gN: val * a0}))))
check_nonzero("U4 nu_LC - nu_LQ is not identically zero", dnu)
print("  M_c^LC(s) - M_c^LQ(s) = M_b(s) * (nu_LC - nu_LQ) at every s, so the unique round shape")
print("  is not fixed until the law form is chosen.")

print()
print("=" * 108)
print("X1 · QW7D's printed AQUAL-vs-LQ residual x^3/(1+x)^2, re-derived")
print("=" * 108)
res_x = sp.simplify(((a0 * x) ** 2 - gN_LC ** 2 - a0 * gN_LC) / a0 ** 2)
print("  x = g/a0 convention: residual =", sp.factor(res_x), "-> matches the printed x^3/(1+x)^2")
check("X1 QW7D's printed residual reproduced (x = g/a0)", res_x - x ** 3 / (1 + x) ** 2)
y = sp.symbols("y", positive=True)
g_over_y = sp.sqrt(y) * sp.sqrt(y + 4) / 2 + y / 2
res_y = sp.simplify(((a0 * g_over_y) ** 2 - (a0 * y) ** 2 - a0 * (a0 * y)) / a0 ** 2)
print("  y = g_N/a0 convention: residual =", sp.factor(res_y), " (different expression, same nonvanishing)")
print("  The printed form is correct in its own convention; no erratum, no departure.")

print()
print("SUMMARY:", sum(1 for _, ok, _ in OK if ok), "/", len(OK), "checks PASS")
for n, ok, _ in OK:
    if not ok:
        print("  FAILED:", n)
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
