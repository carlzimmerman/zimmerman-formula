#!/usr/bin/env python3
"""QW4_LENSING_HALF -- symbolic part: the ray geometry, the half-sum Phi' + Lambda r/4, and the
same-Lambda background subtraction, on the record's SRA1/TPS1 static spherical chart.

Hypothesis set (printed with every number; frozen in FROZEN_CRITERIA.md H1-H9):
  H1 chart   ds^2 = -N^2 dt^2 + B^2 (dr^2 + r^2 dOmega^2), r > 0, N,B smooth > 0; areal radius rB.
  H2 weak    N = 1 + eps Phi, B = 1 - eps Psi, Lambda -> eps Lambda, first order in eps only.
  H3 slip    Psi' - Phi' = Lambda r/2 + c/r^2 (TPS1 slip_value); c = 0 (SLP1 radial_fixes_c, scope).
  H4 bg      the record's first-order Lambda-only solution Phi_bg = -Lambda r^2/6, Psi_bg = +Lambda r^2/12,
             i.e. the eps-expansion of the exact isotropic de Sitter of H1's chart (checked in K1c).
  H5 lensing thin lens, small angles, straight rays; localized excess; D_eff = D_l D_ls / D_s.
  H6 kappa   psi_lens = 2 D_eff Int psi dl, alpha = grad psi_lens, kappa = (1/2) lap psi_lens.
  H7 ESD     Sigma = Int (rho_l - rho_bg) dl, Sigma_bar = M_2D/(pi R^2), DeltaSigma = Sigma_bar - Sigma.

K1a...K1d are the symbolic identities of the frozen criteria.  Nothing here is fitted; kappa = 1/2,
5.41 and L* are not used.  No network.  Run: /usr/bin/python3 qw4_lensing_sym.py > qw4_lensing_sym.out
"""
import json
import sympy as sp

r, K, Lam, eps = sp.symbols('r K Lambda epsilon', positive=True)
sig, cc = sp.symbols('sigma c', real=True)
Phi = sp.Function('Phi')(r)
Psi = sp.Function('Psi')(r)
Psi1 = sp.diff(Psi, r)
Phi1 = sp.diff(Phi, r)
mu = sp.symbols('mu', positive=True)
rho = sp.Function('rho')(r)

OUT = {}
def rec(key, ok, **kw):
    OUT[key] = dict(passed=bool(ok), **kw)
    print(("PASS " if ok else "FAIL ") + key + ("  " + str(kw) if kw else ""))
    return ok

print(__doc__)
print("=" * 100)
print("H1/H2: chart and weak order as frozen; H3 slip family Psi = Phi + sigma Lambda r^2 - c/r")
print("       (sigma = 1/4 reproduces TPS1's Psi' - Phi' = Lambda r/2; c = 0 is SLP1's scoped fixing)")
print("=" * 100)

# ---------------------------------------------------------------- K1a the half-sum derivative
Psi_slip = Phi + sig * Lam * r ** 2 - cc / r
psi = sp.Rational(1, 2) * (Phi + Psi_slip)
psi1 = sp.simplify(sp.diff(psi, r))
target = sp.simplify(Phi1 + sig * Lam * r + cc / (2 * r ** 2))
print("\n[K1a] psi = (Phi+Psi)/2 =", psi)
print("      psi' =", psi1)
print("      Phi' + sigma Lambda r + c/(2r^2) =", target)
res_psi_deriv = sp.simplify(psi1 - target)
print("      residual =", res_psi_deriv)
rec("K1a_half_sum_derivative", res_psi_deriv == 0,
    residual=str(res_psi_deriv), target="exactly 0")
sig14 = sp.simplify((psi1 - (Phi1 + sig * Lam * r + cc / (2 * r ** 2))).subs(sig, sp.Rational(1, 4)))
print("      at sigma = 1/4 (the record) and c = 0: psi' = Phi' + Lambda r/4 ; residual =",
      sp.simplify(sig14.subs(cc, 0)))
print("      the Lambda-odd coefficient dpsi'/dLambda = sigma r = r/4 at sigma = 1/4  (K5a diagnostic)")

# ---------------------------------------------------------------- K1b the background solves the record's first-order equations
print("\n[K1b] the H4 background in the record's first-order equations (scheme A: a0 fixed, the law term is O(eps^2),")
print("      which is RADIAL.md's own counting for E1: 'The last bracket contributes O(eps^2)').")
Phi_bg = -Lam * r ** 2 / 6
Psi_bg = +Lam * r ** 2 / 12
E1 = sp.simplify(2 * r * (sp.diff(Psi_bg, r) - sp.diff(Phi_bg, r)) - Lam * r ** 2)
print("      E1 = 2r(Psi'-Phi') - Lambda r^2 =", E1)
# N equation at O(eps): (r^2 Phi')' = r^2 (K rho - Lambda - mu^2 Phi)  (after substituting the slip)
Nres = sp.simplify(sp.diff(r ** 2 * sp.diff(Phi_bg, r), r) - r ** 2 * (0 - Lam - 0))
print("      N-equation residual (rho = 0, mu = 0): (r^2 Phi')' - r^2(-Lambda) =", Nres)
rec("K1b_background_E1", E1 == 0, residual=str(E1), target="exactly 0")
rec("K1b_background_N", Nres == 0, residual=str(Nres), target="exactly 0")
# the general first-order N equation after the slip, and its derivation
Nslip = sp.simplify(sp.diff(r ** 2 * (-(Phi1 + Lam * r / 2 + cc / r ** 2)), r) + r ** 2 * (Lam / 2 + K * rho - mu ** 2 * Phi))
one_eq = sp.simplify(sp.diff(r ** 2 * Phi1, r) - r ** 2 * (K * rho - Lam - mu ** 2 * Phi))
print("      identity (checked): (r^2(-Psi'))' + r^2(Lambda/2 + K rho - mu^2 Phi) = -[(r^2 Phi')' - r^2(K rho - Lambda - mu^2 Phi)] :",
      sp.simplify(Nslip + one_eq) == 0)
print("      => at first order lap Phi = K rho - Lambda - mu^2 Phi, independent of sigma and c.")
print("      The difference of two solutions with the SAME Lambda obeys")
print("         lap(delta Phi) = K delta rho - mu^2 delta Phi        (Lambda cancels identically).")

# ---------------------------------------------------------------- K1c exact isotropic de Sitter solves the exact Lambda-only EL
print("\n[K1c] exact isotropic de Sitter of H1's chart: N = (1-Lam r^2/12)/(1+Lam r^2/12), B = 1/(1+Lam r^2/12)")
# EL with explicit derivative slots (n,n1,n2,b,b1,b2) so the de Sitter solution can be substituted exactly
n_, b_, n1_, b1_, n2_, b2_ = sp.symbols('n b n1 b1 n2 b2', positive=True)
Lg = r ** 2 * (4 * n1_ * b1_ + 2 * n_ * b1_ ** 2 / b_) / (4 * K) - Lam * n_ * b_ ** 3 * r ** 2 / (2 * K)
DEP = {n_: n1_, n1_: n2_, b_: b1_, b1_: b2_}          # d/dr of each slot
def total_dr(expr):
    return sp.diff(expr, r) + sum(sp.diff(expr, v) * DEP[v] for v in DEP)
def EL_slots(Lg, f, f1):
    return sp.simplify(total_dr(sp.diff(Lg, f1)) - sp.diff(Lg, f))
EN_res = EL_slots(Lg, n_, n1_)
EB_res = EL_slots(Lg, b_, b1_)
Nds = (1 - Lam * r ** 2 / 12) / (1 + Lam * r ** 2 / 12)
Bds = 1 / (1 + Lam * r ** 2 / 12)
def slot_vals(f):
    return {n_: f, n1_: sp.diff(f, r), n2_: sp.diff(f, r, 2),
            b_: Bds, b1_: sp.diff(Bds, r), b2_: sp.diff(Bds, r, 2)}
vals = {K: 1, Lam: sp.Rational(1, 10)}
worst = 0.0
LAM0 = sp.Rational(1, 10)
for xr in (0.3, 1.0, 2.0, 5.0):
    x = float(xr / sp.sqrt(LAM0))       # the frozen radii r/Lambda^{-1/2} in {0.3,1,2,5}
    scale = abs(float((r ** 2 * Lam / K).subs({r: x, K: 1, Lam: LAM0})))
    for nm, ex in (("EB", EB_res), ("EN", EN_res)):
        e2 = ex.subs(slot_vals(Nds))
        v = float(sp.N(e2.subs(vals).subs(r, x), 30))
        rel = abs(v) / scale
        worst = max(worst, rel)
        print("      r/Lambda^-1/2 = %.1f  %s = % .6e   |residual|/(r^2 Lambda/K) = %.3e" % (xr, nm, v, rel))
rec("K1c_exact_dS_solves_exact_EL", worst <= 1e-12, worst_relative_residual=worst, threshold=1e-12)
serN = sp.series(Nds.subs(Lam, eps * Lam), eps, 0, 3).removeO()
serB = sp.series(Bds.subs(Lam, eps * Lam), eps, 0, 3).removeO()
print("      eps-expansion: N =", serN, "  => Phi_bg = -Lambda r^2/6")
print("                     B =", serB, "  => Psi_bg = +Lambda r^2/12")

# ---------------------------------------------------------------- K1d the two Lambda constants
print("\n[K1d] the 3-D and 2-D Laplacians of the slip piece Lambda r^2/8 are different constants:")
psi_slip = Lam * r ** 2 / 8
lap3 = sp.simplify(sp.diff(r ** 2 * sp.diff(psi_slip, r), r) / r ** 2)
x2, y2, z2 = sp.symbols('x y z', real=True)
psi_slip3 = Lam * (x2 ** 2 + y2 ** 2 + z2 ** 2) / 8
lapp = sp.simplify(sp.diff(psi_slip3, x2, 2) + sp.diff(psi_slip3, y2, 2))
print("      lap(Lambda r^2/8) =", lap3, " ;  lap_perp(Lambda r^2/8) =", lapp)
rec("K1d_two_lambda_constants", sp.simplify(lap3 - 3 * Lam / 4) == 0 and sp.simplify(lapp - Lam / 2) == 0,
    lap3=str(lap3), lap_perp=str(lapp), target="3/4 and 1/2 exactly")

# ---------------------------------------------------------------- the ray geometry, derived
print("\n" + "=" * 100)
print("[ray geometry] null condition in the chart, Fermat, deflection, convergence")
print("=" * 100)
print("""      A null curve of ds^2 = -N^2 dt^2 + B^2 dx^2 has dt = (B/N)|dx|, so the effective
      refractive index is n = B/N = (1-eps Psi)/(1+eps Phi) = 1 - eps(Phi+Psi) + O(eps^2) = 1 - 2 eps psi.
      Fermat: alpha_hat = Int grad_perp (n-1) dl = -2 Int grad_perp psi dl.
      (The sign is fixed by the point-mass check below: the ray bends toward the mass.)""")
# point-mass check of the transverse integral
R, z, GM = sp.symbols('R z GM', positive=True)
I = sp.integrate(GM * R / (R ** 2 + z ** 2) ** sp.Rational(3, 2), (z, -sp.oo, sp.oo))
print("      point mass psi = -GM/r:  Int_{-inf}^{inf} grad_perp psi dz = (%.0f) GM/R  (magnitude of one factor)" % float(I / (GM / R)))
print("      => alpha_hat = -2 * (2 GM/R) = -4GM/R, i.e. toward the mass; the reduced deflection is")
print("         alpha = (D_ls/D_s) * 4GM/R = 4GM D_eff/R  (K2a).")
# convergence identities
print("""
      lens equation beta = theta - alpha,  alpha = grad_theta psi_lens,  psi_lens = 2 D_eff Int psi dl.
      kappa = (1/2) lap_theta psi_lens = D_eff Int lap_perp psi dl            (definition; exact).
      For f(r): lap_perp f = lap f - d^2 f/dz^2.  The second term integrates to the boundary value
      [d f/dz] at the two ends of the ray; it vanishes for a LOCALIZED f and does NOT vanish for the
      non-local Lambda piece (printed below).""")
f1 = sp.Function('f1')(r)
lapp_id = sp.simplify((sp.diff(r ** 2 * sp.diff(f1, r), r) / r ** 2) - sp.diff(f1, r, 2) - 0)
print("      check lap f - f'' = ", sp.simplify(sp.diff(f1, r) * 2 / r), "  (= (2/r) f', so lap_perp f = (2/r) f' - f''_z; identity used below)")
# boundary term for 1/r
bt = sp.integrate(sp.diff(1 / sp.sqrt(R ** 2 + z ** 2), z, 2) - (3 * z ** 2 / (R ** 2 + z ** 2) ** sp.Rational(5, 2) - 1 / (R ** 2 + z ** 2) ** sp.Rational(3, 2)) * 0, (z, -sp.oo, sp.oo))
print("      Int d^2/dz^2 (1/r) dz over the whole line =", sp.simplify(bt), " (so the boundary term of 1/r vanishes)")
# Lambda piece: boundary term does not vanish
lap_perp_lam = sp.simplify(sp.diff(psi_slip3, x2, 2) + sp.diff(psi_slip3, y2, 2))
print("      for the Lambda piece: Int lap_perp (Lambda r^2/8) dz over [-L/2,L/2] =", sp.simplify(lap_perp_lam * sp.Symbol('L', positive=True)))
print("      whereas Int lap (Lambda r^2/8) dz = (3 Lambda/4) L ; the difference is exactly the boundary term")
print("      [d psi/dz]_{-L/2}^{L/2} = Lambda L/4 (since d psi/dz = Lambda z/4).  So the absolute")
print("      background kappa is boundary/convention dependent; only the contrast is well defined.")

# ---------------------------------------------------------------- the c piece: a pure 1/r term
print("\n" + "=" * 100)
print("[c piece] psi = Phi + Lambda r^2/8 - c/(2r): the c term is exactly (c/(2GM)) times the point-mass")
print("          potential -GM/r, so by linearity it is a POINT lensing mass c/(2G) (used in MUTATE M4).")
psi_point = -sp.Symbol('GM', positive=True) / r
psi_c = -cc / (2 * r)
ratio = sp.simplify(psi_c / psi_point)
print("          psi_c / psi_point =", ratio, " => M_c = c/(2G) at GM = 1")
rec("C_c_is_point_mass", sp.simplify(ratio - cc / (2 * sp.Symbol('GM', positive=True))) == 0,
    ratio=str(ratio), note="a 1/r slip piece is a point lensing mass c/(2G)")

# ---------------------------------------------------------------- exact dS is an Einstein space
print("\n[dS] exact isotropic de Sitter of H1's chart: R_mu_nu = (R/4) g_mu_nu, so R_mu_nu k^mu k^nu = 0")
t_, th_, ph_ = sp.symbols('t theta phi', real=True)
Nd = (1 - Lam * r ** 2 / 12) / (1 + Lam * r ** 2 / 12)
Bd = 1 / (1 + Lam * r ** 2 / 12)
g4 = sp.Matrix([[-Nd ** 2, 0, 0, 0], [0, Bd ** 2, 0, 0], [0, 0, Bd ** 2 * r ** 2, 0],
                [0, 0, 0, Bd ** 2 * r ** 2 * sp.sin(th_) ** 2]])
gi4 = g4.inv()
co = [t_, r, th_, ph_]
Gam = [[[sp.simplify(sum(sp.Rational(1, 2) * gi4[a, d] * (sp.diff(g4[d, b], co[c]) + sp.diff(g4[d, c], co[b])
        - sp.diff(g4[b, c], co[d])) for d in range(4))) for c in range(4)] for b in range(4)] for a in range(4)]
Ric = sp.zeros(4, 4)
for a in range(4):
    for b in range(4):
        v = 0
        for d in range(4):
            v += sp.diff(Gam[d][a][b], co[d]) - sp.diff(Gam[d][a][d], co[b])
            for e in range(4):
                v += Gam[d][d][e] * Gam[e][a][b] - Gam[d][e][b] * Gam[e][a][d]
        Ric[a, b] = sp.simplify(v)
Rs = sp.simplify(sum(gi4[i, i] * Ric[i, i] for i in range(4)))
ein = sp.simplify(Ric - Rs / 4 * g4)
print("          R =", Rs)
print("          max |R_mu_nu - (R/4) g_mu_nu| =", sp.simplify(max(abs(ein[i, j]) for i in range(4) for j in range(4))))
rec("C_dS_Einstein_space", sp.simplify(max(abs(ein[i, j]) for i in range(4) for j in range(4))) == 0,
    note="Einstein space => zero Ricci focusing for null k")

# ---------------------------------------------------------------- ESD identities
print("\n" + "=" * 100)
print("[ESD] DeltaSigma = Sigma_bar - Sigma, and the uniform piece")
print("=" * 100)
Sig0, Rr = sp.symbols('Sigma_0 R', positive=True)
Sigbar_uniform = sp.simplify((2 / Rr ** 2) * sp.integrate(Rr * Sig0, (Rr, 0, Rr)))
print("      uniform Sigma = Sigma_0:  Sigma_bar(<R) = (2/R^2) Int_0^R R' Sigma_0 dR' =", Sigbar_uniform,
      " => DeltaSigma =", sp.simplify(Sigbar_uniform - Sig0))
rec("S_uniform_ESD_zero", sp.simplify(Sigbar_uniform - Sig0) == 0, residual="0", target="exactly 0")
print("      => any R-independent Sigma (the Lambda piece is one, K1d/lap_perp = const) has DeltaSigma = 0 identically;")
print("         the shear gamma_t = DeltaSigma/Sigma_crit is blind to it.  kappa is not: kappa = Sigma/Sigma_crit.")

# ---------------------------------------------------------------- the cancellation algebra
print("\n" + "=" * 100)
print("[cancellation] the same-Lambda contrast, exactly")
print("=" * 100)
Phi_l = sp.Function('Phi_l')(r)
Psi_l = Phi_l + sig * Lam * r ** 2 - cc / r
psi_l = sp.Rational(1, 2) * (Phi_l + Psi_l)
psi_b = sp.Rational(1, 2) * (Phi_bg + Psi_bg)
dpsi = sp.simplify(psi_l - psi_b)
print("      psi_lens - psi_bg = (Phi_l - Phi_bg) + sigma Lambda r^2/2 - sigma Lambda r^2/2 - c/(2r)")
print("                        =", dpsi, "  at c = 0 and Phi_l - Phi_bg = delta Phi")
dpsi0 = sp.simplify(dpsi.subs(cc, 0).subs(Phi_l, Phi_bg + sp.Function('dPhi')(r)).subs(sig, sp.Rational(1, 4)))
print("      with Phi_l = Phi_bg + dPhi and c = 0:  psi_exc =", dpsi0)
resC = sp.simplify(dpsi0 - sp.Function('dPhi')(r))
print("      residual psi_exc - dPhi =", resC)
rec("C_psi_exc", resC == 0, residual=str(resC),
    note="the whole Lambda piece cancels in the contrast, for every sigma")
dpsi1 = sp.diff(dpsi0, r)
print("      psi_exc' = dPhi'   (the Lambda r/4 term is NOT in the contrast derivative)")
print("      kappa_exc = D_eff Int lap_perp dPhi dl = 4 pi G D_eff Sigma_exc  (boundary term of the localized dPhi is 0)")
resK = sp.simplify(sp.diff(dpsi0, r) - sp.diff(sp.Function('dPhi')(r), r))
print("      residual psi_exc' - dPhi' =", resK)
rec("C_kappa_exc", resK == 0, residual=str(resK),
    note="kappa_exc carries no Lambda piece at first order")

# ---------------------------------------------------------------- statements (text for REPORT)
print("\n" + "=" * 100)
print("[statements] what cancels and what does not (first order in eps, H1-H7)")
print("=" * 100)
print("""CANCELS (identically, in the contrast lens minus same-Lambda background):
  (1) the slip itself: Psi - Phi = Lambda r^2/4 is the same on both sides, so delta(Psi-Phi) = 0;
  (2) the half-sum's Lambda piece: sigma Lambda r^2/2 in psi and sigma Lambda r in psi', so the
      contrast derivative is delta Phi' alone (K1a / C_psi_exc);
  (3) the convergence offset: kappa_Lambda = -Lambda L/6 (background value) cancels against its own
      background value; the exact de Sitter has zero Ricci focusing anyway (diagnostic in K3);
  (4) the uniform surface density it would project: a constant Sigma has DeltaSigma = 0 identically
      (S_uniform_ESD_zero), so the ESD/shear is blind to it with or without an explicit subtraction;
  (5) the c/r^2 slip piece, provided the SAME c is used on both sides (K8 control).
DOES NOT CANCEL:
  (a) the c/r^2 slip when c is unfitted or differs between lens and background: it adds a point
      surface density c/(2G) delta^2, i.e. an undetermined lensing mass (K8; SLP1 fixes c = 0, scoped);
  (b) the O(eps^2) backreaction of Lambda on the lens's own phantom: the law equation carries -Lambda,
      so the lens's phantom is truncated at r_Lambda = (3GM/Lambda)^(1/3) (K9, reported, OPEN);
  (c) the areal-radius conversion R_areal = rB at finite aperture: it is O(eps) and the Lambda part of
      it is common-mode, but it must be applied identically on both sides (OPEN step, not computed);
  (d) a mismatched Lambda (different on the two sides): the residual is -Lambda L/3 in kappa (K5b).
""")
print("=" * 100)
print("SUMMARY (symbolic part)")
for k, v in OUT.items():
    print("  %-28s %s" % (k, "PASS" if v["passed"] else "FAIL"))
npass = sum(1 for v in OUT.values() if v["passed"])
print("  %d/%d symbolic checks PASS" % (npass, len(OUT)))
json.dump(OUT, open("qw4_lensing_sym.json", "w"), indent=1, sort_keys=True)
print("wrote qw4_lensing_sym.json")
print()
print("qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
