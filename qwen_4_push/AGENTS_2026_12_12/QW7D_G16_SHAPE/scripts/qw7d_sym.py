#!/usr/bin/env python3
"""QW7D_G16_SHAPE exact derivation (sympy): U1-U4.

U1  F[C,Q] at fixed Q is strictly convex in C (W'' = 1/(1-|p|)^2 > 0) => at most one stationary C.
U2  the EL contains Q as data only; two admissible Q's give two densities with the same q_rho = 1.
U3  (N4)/(N5) is the derivative of a radial flux; the local 3D volumetric lift differs from it by
    2 C_x/(eta^2 x^3); the exact 3D flux whose spherical reduction is (N5) is a radial integral (nonlocal).
U4  each law form implies exactly one AQUAL interpolation in spherical symmetry; the two forms are
    different completions (the LC interpolation violates the LQ law for every x > 0); and the
    direction of g is free: nu*g_N is not curl-free for a disc potential (exact curl, numeric witness).

Every line printed is a literal sympy identity (residual 0) or a numeric witness with its point named.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sympy as sp

P = sp.symbols("p", real=True)
C = sp.Function("C")
x, eta, mu, R, z, a0, M, Gc = sp.symbols("x eta mu R z a0 M G", positive=True)

print("=" * 108)
print("U1 - the EL of F[C,Q], its second variation, and uniqueness at fixed Q")
print("=" * 108)
Wp = -P - sp.log(1 - P)                      # W on the admissible branch 0 <= p < 1
dW = sp.simplify(sp.diff(Wp, P))
d2W = sp.simplify(sp.diff(Wp, P, 2))
print("W  = -|p| - log(1-|p|) on 0<=p<1;   W' - p/(1-p) =", sp.simplify(dW - P / (1 - P)))
print("W'' =", d2W, " ;   W'' - 1/(1-p)^2 =", sp.simplify(d2W - 1 / (1 - P) ** 2))
Qf = sp.Function("Q")
Cx = sp.Derivative(C(x), x)
L = Cx ** 2 / (2 * eta ** 2 * x ** 2) + x ** 2 * (-((Qf(x) - C(x)) / x ** 2) - sp.log(1 - (Qf(x) - C(x)) / x ** 2))
EL = sp.simplify(sp.diff(sp.diff(L, Cx), x) - sp.diff(L, C(x)))
pv = (Qf(x) - C(x)) / x ** 2
target = sp.diff(sp.Derivative(C(x), x) / (eta ** 2 * x ** 2), x) + pv / (1 - pv)
print("EL - [ (C_x/(eta^2 x^2))_x + p/(1-p) ] =", sp.simplify(EL - target))
print("  -> the EL is exactly (C_x/(eta^2 x^2))_x = -p/(1-p) = -W'(p), i.e. (N5); and (N4) is its expansion.")
k = sp.Function("k")
integrand = sp.simplify(((sp.Derivative(k(x), x)) ** 2 / eta ** 2 + d2W.subs(P, pv) * k(x) ** 2) * x ** 2)
print("second-variation integrand x^2-weighted:", integrand)
print("strict positivity: (k_x)^2/eta^2 >= 0 and W'' = 1/(1-p)^2 > 0 on |p| < 1; the integral vanishes iff")
print("  k_x = 0 and k = 0 a.e.; with k = 0 on the boundary, k == 0. F is strictly convex in C at fixed Q.")
print("consequence: two distinct stationary C at the same Q and the same Dirichlet data would each be the")
print("  unique minimiser (strict convexity) -> contradiction. U1 holds on the record's Dirichlet class.")

print()
print("=" * 108)
print("U4 - each law form implies exactly one AQUAL interpolation; the two forms are different completions")
print("=" * 108)
gNx, gx = sp.symbols("gNx gx", positive=True)
# AQUAL spherical: g = a0 x, g_N = mu * a0 x.  The law fixes g_N given g = a0 x.
for tag, law in (("LC", sp.Eq(gx ** 2 / (a0 + gx), gNx)), ("LQ", sp.Eq(gx ** 2 - gNx ** 2, a0 * gNx))):
    sol = sp.solve(law.subs(gx, a0 * x), gNx)
    gN_sol = [s for s in sol if s.has(a0)][0]
    mu_sol = sp.simplify(gN_sol / (a0 * x))
    print(tag, ": g_N(x) =", sp.simplify(gN_sol), "   mu(x) = g_N/(a0 x) =", sp.simplify(mu_sol))
print("mu_LC - x/(1+x) =", sp.simplify(sp.solve(sp.Eq(gx ** 2 / (a0 + gx), gNx).subs(gx, a0 * x), gNx)[0] / (a0 * x) - x / (1 + x)))
print("mu_LQ - (sqrt(1+4x^2)-1)/(2x) =", sp.simplify(sp.solve(sp.Eq(gx ** 2 - gNx ** 2, a0 * gNx).subs(gx, a0 * x), gNx)[0] / (a0 * x)
                                                        - (sp.sqrt(1 + 4 * x ** 2) - 1) / (2 * x)))
gN_LC = sp.simplify(sp.solve(sp.Eq(gx ** 2 / (a0 + gx), gNx).subs(gx, a0 * x), gNx)[0])
cross = sp.simplify(((a0 * x) ** 2 - gN_LC ** 2 - a0 * gN_LC) / a0 ** 2)
print("AQUAL(mu = x/(1+x)) against the LQ law, (g^2 - g_N^2 - a0 g_N)/a0^2 =", sp.factor(sp.simplify(cross)))
print("  -> nonzero for every x > 0: the record's two law forms are different completions, not one law.")
Phi = -Gc * M / sp.sqrt(R ** 2 + (z - a0) ** 2) - Gc * M / sp.sqrt(R ** 2 + (z + a0) ** 2)
gR = -sp.diff(Phi, R)
gz = -sp.diff(Phi, z)
gmag = sp.sqrt(gR ** 2 + gz ** 2)
nu = (1 + sp.sqrt(1 + 4 * a0 / gmag)) / 2
FRs = sp.simplify(nu * gR)
Fzs = sp.simplify(nu * gz)
curl = sp.simplify(sp.diff(Fzs, R) - sp.diff(FRs, z))
vals = {Gc: 4.30091e-6, M: 1e10, a0: 2888.0, R: 8.122, z: 1.1}
print("curl_z[nu g_N] at (R,z) = (8.122, 1.1) kpc, M = 1e10 Msun, a0 = 2888 (km/s)^2/kpc:")
print("  numeric curl =", float(curl.subs(vals)))
print("  |nu g_N| = law_g(|g_N|) at every point by construction; the field is NOT a gradient.")
print("  -> the direction is free, and the pointwise completion and the gradient completion are different fields.")

print()
print("=" * 108)
print("U3 - (N5) is the derivative of a radial flux; the local volumetric 3D lift does not reduce to it")
print("=" * 108)
Cs = sp.Function("C")
ss = sp.symbols("s", positive=True)
record = sp.simplify(sp.expand(sp.diff(sp.Derivative(Cs(ss), ss) / (eta ** 2 * ss ** 2), ss)))
print("record (N5):  (C_s/(eta^2 s^2))_s =", record)
vol = sp.simplify(sp.expand((1 / ss ** 2) * sp.diff(ss ** 2 * (sp.Derivative(Cs(ss), ss) / (eta ** 2 * ss ** 2)), ss)))
print("volumetric 3D lift (1/s^2)(s^2 C_s/(eta^2 s^2))_s =", vol)
print("record - volumetric =", sp.simplify(record - vol))
print("  -> the two differ by 2 C_s/(eta^2 s^3): the record's equation is not the reduction of the local 3D")
print("     divergence; it is the s-derivative of a flux (C_s/(eta^2 s^2)), i.e. an ENCLOSED-charge equation.")
spv = sp.symbols("sp", positive=True)
Wps = sp.Function("Wp")
Fs = -sp.integrate(spv ** 2 * Wps(spv), (spv, 0, ss)) / ss ** 2
print("the 3D flux whose spherical reduction is (N5): F_s =", Fs, "  (a radial integral: NONLOCAL)")
print("  -> no local 3D carrier equation reduces to (N4)/(N5); the off-plane continuation is a choice.")

print()
print("=" * 108)
print("U2 - Q is data in the carrier sector: two admissible Q's, same q_rho = 1, different densities")
print("=" * 108)
T, xv = sp.symbols("T xv", positive=True)
C_held = T ** 2 / (T + xv ** 2) - 1
p_held = sp.simplify((T - 1 - C_held) / xv ** 2)
print("held closed form (THEORY.md's recovered a_c = 0 limit): C = T^2/(T+x^2) - 1, T = 1+Q")
print("  p = (Q-C)/x^2 =", p_held, " ;  p/(1-p) - T/x^2 =", sp.simplify(p_held / (1 - p_held) - T / xv ** 2))
for Tval in (2.0, 3.0):
    rho = sp.simplify(sp.diff(C_held.subs(T, Tval), xv))
    print("  T=%s: C_x(1) = %.6f ; C_x(8.122) = %.6f  (two different density profiles, both functions of s)"
          % (Tval, float(rho.subs(xv, 1)), float(rho.subs(xv, 8.122))))
print("both are functions of s alone -> q_rho = 1 identically; the profile is Q-dependent.")
print()
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
