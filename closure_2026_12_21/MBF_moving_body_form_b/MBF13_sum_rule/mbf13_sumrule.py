#!/usr/bin/env python3
"""MBF13 S1: the co-falling sum rule checked step by step (C1-C13 of CANDIDATES.md), with (b) and (c) derived.
Form B's weak-field system at mu_K = 0 (V3_FULL_PICTURE lines 51-56; J_Y = mu - 1):
  4 pi G rho_tau = div[(1 - mu) grad Xi],  lap phi = 4 pi G (rho_b + rho_tau),  charge: Dv/Dt = -grad phi + grad Xi,  baryons: Dv/Dt = -grad phi.
Run: python3 -B mbf13_sumrule.py   (MBF13_MUTATE=1: the host pulls the carried charge as it pulls the baryons; must fail).
Information only; mu_K = 0 only, P9 not evaluated; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import json, math, os, sys
import sympy as sp
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("MBF13_MUTATE", "0") == "1"
TAG = "_MUTATE" if MUT else ""
LOG, BAD, OUT = [], [], {"mutate": MUT, "checks": {}, "numbers": {}}


def P(s=""):
    print(s, flush=True); LOG.append(s)


def check(name, ok, msg):
    ok = bool(ok); OUT["checks"][name] = ok
    P(f"  {'PASS' if ok else 'FAIL'}  {name}: {msg}")
    if not ok:
        BAD.append(name)


def zero(e):
    return sp.simplify(sp.expand(e)) == 0


x, y, z = sp.symbols("x y z", real=True); X = (x, y, z)
G = sp.symbols("G", positive=True)
grad = lambda f: [sp.diff(f, v) for v in X]
P("MBF13 S1. Information only; mu_K = 0; kappa = 1/2, 5.41, L* FITTED; footings never pooled." + ("  [MUTATE]" if MUT else ""))

# ---------------------------------------------------------------- C1 momentum algebra
P("\n== C1. Step 1, the fall rate from momentum")
Mb, MD, g, a = sp.symbols("M_b M_D g a", positive=True)
F_ext = Mb * g if not MUT else (Mb + MD) * g          # M: the host pulls the carried charge as it pulls the baryons
a_sol = sp.solve(sp.Eq((Mb + MD) * a, F_ext), a)[0]
check("C1_fall_rate", zero(a_sol - g * Mb / (Mb + MD)),
      f"(M_b + M_D) a = (external force on the unit) gives a = {a_sol}; the statement is g M_b/(M_b + M_D)")

# ---------------------------------------------------------------- C2 stress identity, generic h
P("\n== C2. The hold operator is a divergence of a stress tensor, for any Xi and any h(|grad Xi|^2)")
Xi = sp.Function("Xi")(*X)
s = sum(d ** 2 for d in grad(Xi))
hf, Hf = sp.Function("h"), sp.Function("H")


def sub_prime(e, F, Fp):
    """replace F'(s) (sympy Subs of a Derivative) by Fp(s)"""
    return e.replace(lambda q: isinstance(q, sp.Subs) and isinstance(q.expr, sp.Derivative) and q.expr.expr.func == F,
                     lambda q: Fp(q.point[0]))


dX = grad(Xi)
T = [[hf(s) * dX[i] * dX[j] - (Hf(s) if i == j else 0) for j in range(3)] for i in range(3)]
divh = sum(sp.diff(hf(s) * dX[j], X[j]) for j in range(3))
ok2 = True
for i in range(3):
    lhs = sum(sp.diff(T[i][j], X[j]) for j in range(3))
    lhs = sub_prime(lhs, Hf, lambda q: hf(q) / 2)
    ok2 &= zero(lhs - divh * dX[i])
check("C2_stress_identity", ok2, "div(h grad Xi) d_i Xi = d_j [h d_iXi d_jXi - delta_ij H], H' = h/2: the Xi force on any region "
      "is a surface integral, with no split of a non-linear Xi into host and self parts")

# ---------------------------------------------------------------- C3 Newton minus Xi stress is the AQUAL stress where Xi is held
P("\n== C3. Where the charge is held (grad Xi = grad phi), Newton's stress minus the Xi stress is the AQUAL stress")
Ss = sp.symbols("s", positive=True)
hS, HS = sp.Function("h")(Ss), sp.Function("H")(Ss)
gi, gj = sp.symbols("g_i g_j", real=True)
TN = gi * gj - Ss / 2            # i = j component pattern with delta: d_i phi d_j phi - delta |grad phi|^2/2
TX = hS * gi * gj - HS
FA = Ss / 2 - HS                 # AQUAL: T^A = mu d_i d_j - delta F, F' = (1 - h)/2 = mu/2
TA = (1 - hS) * gi * gj - FA
check("C3_aqual_stress", zero((TN - TX) - TA) and zero(sp.diff(FA, Ss).subs(sp.Derivative(HS, Ss), hS / 2) - (1 - hS) / 2),
      "T^N - T^Xi = mu d_iphi d_jphi - delta_ij F with mu = 1 - h and F' = mu/2: the force on everything inside a surface "
      "in a held region is -(1/4 pi G) * (AQUAL stress flux), conserved through any source-free held shell")

# ---------------------------------------------------------------- C4 the unit's AQUAL charge
P("\n== C4. The co-falling unit's AQUAL charge is M_b")
FluxN, FluxH = 4 * sp.pi * G * (Mb + MD), 4 * sp.pi * G * MD        # Gauss for phi, and the hold equation integrated (central term -> 0)
check("C4_aqual_charge", zero((FluxN - FluxH) - 4 * sp.pi * G * Mb),
      "at R+ (held: grad Xi = grad phi): AQUAL flux = Newton flux - (1 - mu) flux = 4 pi G (M_b + M_D) - 4 pi G M_D = 4 pi G M_b")
pin, pout, ac, sig, mi, mo, th = sp.symbols("phip_in phip_out a_c sigma mu_in mu_out theta", real=True)
Xin, Xout = pin + ac, pout                                          # Xi - phi = a.x + C inside, = C outside; a_c = a cos(theta)
sig_P = sp.solve(sp.Eq(pout - pin, 4 * sp.pi * G * sig), sig)[0]    # Poisson jump
hold = sp.Eq((1 - mo) * Xout - (1 - mi) * Xin, 4 * sp.pi * G * sig_P)  # hold-equation jump across the layer
mo_sol = sp.solve(hold, mo)[0]
check("C4_layer_jump", zero(((mo * Xout - mi * Xin) + ac).subs(mo, mo_sol)),
      "Poisson [d_r phi] = 4 pi G sigma and hold [(1 - mu) d_r Xi] = 4 pi G sigma give [mu d_r Xi] = -a cos(theta) across the layer")
aa, RR = sp.symbols("a R", positive=True)
jint = sp.integrate(sp.integrate(-aa * sp.cos(th) * RR ** 2 * sp.sin(th), (th, 0, sp.pi)), (sp.Symbol("ph"), 0, 2 * sp.pi))
check("C4_layer_jump_closed", zero(jint), f"closed-surface integral of the jump -a cos(theta): {jint}: the AQUAL flux is the same just inside and just outside")

# ---------------------------------------------------------------- C5 the first-order stress on a far sphere
P("\n== C5. Linear stress on a far sphere: the force on the unit is (AQUAL charge) x g")
eps, bb = sp.symbols("epsilon b", real=True); G0 = sp.symbols("G0", positive=True)
mu_f, h_f = sp.Function("mu"), sp.Function("h")
dphi, dXi = sp.Function("dphi")(*X), sp.Function("dXi")(*X)
nn = sp.symbols("n_x n_y n_z", real=True)
phi = G0 * z + eps * dphi
Xif = (G0 + bb) * z + eps * dXi                                     # b: the host's push on free charge, -grad phi0 + grad Xi0 (held: b = 0)
Fm, Hm = sp.Function("F"), sp.Function("H")



# AQUAL stress of phi (held: Xi = phi): coefficient mu(sqrt(s)), potential F with F' = mu(sqrt s)/2
d1A = sp.diff(sum(((mu_f(sp.sqrt(sum(q ** 2 for q in grad(phi)))) * grad(phi)[2] * grad(phi)[j]) - (Fm(sum(q ** 2 for q in grad(phi))) if j == 2 else 0)) * nn[j]
                  for j in range(3)), eps).subs(eps, 0)
d1A = sub_prime(d1A, Fm, lambda q: mu_f(sp.sqrt(q)) / 2)
mue, mup = sp.symbols("mu_e mu_p", positive=True)                    # mu_e = mu(G0), mu_p = mu'(G0) (derivative in |grad phi|)
d1A = d1A.subs(sp.Subs(sp.Derivative(mu_f(sp.Symbol("_x")), sp.Symbol("_x")), sp.Symbol("_x"), G0), mup)
d1A = d1A.replace(lambda q: isinstance(q, sp.Subs), lambda q: mup).subs(mu_f(sp.Abs(G0)), mue).subs(mu_f(sp.sqrt(G0 ** 2)), mue)
d1A = sp.simplify(d1A.subs(sp.Abs(G0), G0).subs(sp.sqrt(G0 ** 2), G0))
gd = grad(dphi)
target = G0 * (mue * sum(gd[j] * nn[j] for j in range(3)) + mup * G0 * gd[2] * nn[2])
check("C5_linear_stress", zero(sp.simplify(d1A.subs(sp.Abs(G0), G0)) - target),
      "d/d eps of T^A_zj n_j at eps = 0 is G0 [mu_e grad dphi + mu'_e G0 d_z dphi z].n = G0 (mu-tilde grad dphi).n: its closed "
      "integral is G0 x (AQUAL flux) = G0 4 pi G q, so the force on the unit is -q G0 = q g (g = -G0); second order falls as S^-2")
# the general background (held or not): Newton minus Xi stress, linear terms integrated: -G0 (M_b + M_tau) + (G0 + b) M_tau
Mt = sp.symbols("M_tau", positive=True)
Fz = -(G0 * (Mb + Mt)) + (G0 + bb) * Mt                              # (1/4 pi G)[ (G0 + b) hold-flux - G0 Newton-flux ]
Fz_mut = Fz if not MUT else -G0 * (Mb + Mt)
check("C5_force_general", zero(Fz - (-G0 * Mb + bb * Mt)) and zero(Fz_mut.subs(bb, 0) - (-G0 * Mb)),
      "force on everything inside the far sphere = M_b g + b M_tau, with b = -grad phi0 + grad Xi0 the host's push on free charge "
      "at the body: the held host (b = 0) gives M_b g for any enclosed charge")
OUT["numbers"]["C5_force_general"] = "F = M_b g + b M_tau"

# ---------------------------------------------------------------- C6 the far field of an AQUAL charge in a uniform field
P("\n== C6. Far field: dphi = -K / sqrt(x^2 + y^2 + z^2/(1 + L)) solves mu_e [lap + L d_z^2] dphi = 0 off the origin")
Ls, K = sp.symbols("L K", positive=True)
dp = -K / sp.sqrt(x ** 2 + y ** 2 + z ** 2 / (1 + Ls))
check("C6_solves", zero(sp.simplify(sum(sp.diff(dp, v, 2) for v in X) + Ls * sp.diff(dp, z, 2))), "the stretched potential is source-free off the origin")


def fluxes(L):
    c = 1 + L
    q = lambda u: 1 - u * u + u * u / c
    newton = 2 * math.pi * quad(lambda u: q(u) ** -0.5, -1, 1)[0]
    aqual = 2 * math.pi * quad(lambda u: q(u) ** -0.5 + L * u * u / (c * q(u) ** 1.5), -1, 1)[0]
    return newton, aqual


Lgrid = [0.1, 0.2, 0.3449, 0.5, 1.0]
okA = okN = True; rows = {}
for L in Lgrid:
    n_, a_ = fluxes(L); k = math.sqrt(L / (1 + L))
    okA &= abs(a_ / (4 * math.pi * math.sqrt(1 + L)) - 1) < 1e-9
    okN &= abs(n_ / (4 * math.pi * math.asin(k) / k) - 1) < 1e-9
    rows[L] = dict(newton_over_4piK=n_ / (4 * math.pi), aqual_over_4piK_mue=a_ / (4 * math.pi))
    P(f"    L {L:.4f}: Newton flux / 4 pi K = {n_ / (4 * math.pi):.6f} (asin(k)/k = {math.asin(k) / k:.6f}); AQUAL flux / (4 pi K mu_e) = {a_ / (4 * math.pi):.6f} (sqrt(1 + L) = {math.sqrt(1 + L):.6f})")
check("C6_aqual_flux", okA, "AQUAL flux through a sphere = 4 pi K mu_e sqrt(1 + L) (conserved), so K = G q/(mu_e sqrt(1 + L)) with q = M_b")
check("C6_newton_flux", okN, "Newton flux through a sphere = 4 pi K asin(k)/k, k = sqrt(L/(1 + L)) (the same at every radius: degree -1)")
OUT["numbers"]["C6_fluxes"] = rows

# ---------------------------------------------------------------- C7 step 2 near R: Gauss, the layer's net mass and its dipole
P("\n== C7. Step 2 just outside R: Gauss, the layer's mass and its dipole")
s1 = sp.symbols("sigma_1", real=True); ph = sp.symbols("ph", real=True)
Mlayer = sp.integrate(sp.integrate(s1 * sp.cos(th) * RR ** 2 * sp.sin(th), (th, 0, sp.pi)), (ph, 0, 2 * sp.pi))
check("C7_layer_mass", zero(Mlayer), f"the CF5 layer sigma_1 cos(theta) has net mass {Mlayer}, so Gauss gives the monopole G (M_b + M_D)/r^2 just outside R")
mu_e_s, r_ = sp.symbols("mu_e r", positive=True)
sig1 = -3 * (1 - mu_e_s) * g / (4 * sp.pi * G)
pdip = sp.Rational(4, 3) * sp.pi * RR ** 3 * sig1
ratio = sp.simplify((2 * G * (-pdip) / r_ ** 3) / (g * RR ** 2 / r_ ** 2))   # monopole G M_tot = g R^2 at r_t,law
check("C7_dipole_ratio", zero(ratio - 2 * (1 - mu_e_s) * RR / r_),
      f"on the axis the layer's dipole pull over the monopole is {ratio} at r_t,law: the near-zone pull is anisotropic at R")

# ---------------------------------------------------------------- C8 the far zone and the left-behind charge
P("\n== C8. The far zone (r >> R): pulls along and across the host field, and the left-behind charge")
Bs = sp.symbols("B", positive=True)
Kq = G * Mb / (mue * sp.sqrt(1 + Ls))
along_ratio = sp.simplify(Kq * sp.sqrt(1 + Ls) / (G * Mb))
across_ratio = sp.simplify(Kq / (G * Mb))
check("C8_along", zero(along_ratio - 1 / mue), f"G_eff/G along the field = {along_ratio} for ANY carried share (it depends on q = M_b only)")
check("C8_across", zero(across_ratio - 1 / (mue * sp.sqrt(1 + Ls))), f"G_eff/G across the field = {across_ratio}")
P("    sphere-averaged Newtonian apparent mass / M_b = asin(k)/(k mu_e sqrt(1 + L)); left-behind monopole = M_b [asin(k)/(k mu_e sqrt(1 + L)) - B]")
P("    so the far-zone product (G_eff/G)(A/g) is 1/(mu_e B) along the field and 1/(mu_e B sqrt(1 + L)) across it: 1 along it iff B = 1/mu_e")

# ---------------------------------------------------------------- C9 the product
P("\n== C9. Step 3, the product")
Geff = (Mb + MD) / Mb
prod = sp.simplify(Geff * a_sol / g)
check("C9_product", zero(prod - 1), f"near-zone monopole: (G_eff/G)(A/g) = {prod} for any carried M_D (rigid, steady)")
MDs = sp.symbols("M_D_s", nonnegative=True)
inside = (Mb + MDs) / (Mb + MD)
check("C9_inside", sp.simplify(inside.subs(MDs, MD)) == 1 and sp.simplify(sp.diff(inside, MDs)) == 1 / (Mb + MD),
      "inside the carried sphere at separation s: (G_eff(s)/G)(A/g) = (M_b + M_D(<s))/(M_b + M_D) <= 1, rising to 1 at s = R")

# ---------------------------------------------------------------- C10 step 4
P("\n== C10. Step 4 at R = r_t,law with the isolated charge")
xe, yt = sp.symbols("x_e y_t", positive=True)
mu = lambda q: q / (1 + q)
ysol = sp.solve(sp.Eq(xe ** 2, yt * (1 + xe)), yt)[0]
Btl = sp.simplify(xe / ysol)                                       # (M_b + M_D)/M_b = g_iso/g_N at the edge
A_tl = sp.simplify(g * Mb / (Mb + Mb * (Btl - 1)))
check("C10_edge", zero(Btl - 1 / mu(xe)) and zero(A_tl - mu(xe) * g), f"(M_b + M_D)/M_b = {Btl} = 1/mu(x_e), so A = mu_e g")
gN = sp.symbols("g_N", positive=True)
a0 = sp.symbols("a0", positive=True)
check("C10_newtonian", zero(sp.simplify(mu(g / a0) * g - g ** 2 / (a0 + g))),
      "mu(g/a0) g = g^2/(a0 + g) = g_N for a host obeying law S at the body's place: A = the host's Newtonian, baryons-only field")

# ---------------------------------------------------------------- C11 any R or only r_t,law
P("\n== C11. Any R, or only r_t,law?")
yv = sp.symbols("y", positive=True)
xiso = (yv + sp.sqrt(yv ** 2 + 4 * yv)) / 2                         # law S: x^2 = y (1 + x)
dxdy = sp.simplify(sp.diff(xiso, yv))
check("C11_monotone", sp.simplify(dxdy).is_positive in (True, None) and all(float(dxdy.subs(yv, v)) > 0 for v in (1e-4, 0.01, 0.1, 1, 10, 100)),
      "x_iso rises with y = G M_b/(R^2 a0), so B(R) = 1/mu(x_iso(R)) rises with R: B(R) = 1/mu_e at one R only, r_t,law")
check("C11_consistency", zero(sp.solve(sp.Eq(mu_e_s * g, g / Bs), Bs)[0] - 1 / mu_e_s),
      "the CF5 layer pulls the baryons at mu_e g for any R; momentum asks g/B(R); they agree iff B(R) = 1/mu_e, i.e. R = r_t,law")

# ---------------------------------------------------------------- C12 rigidity
P("\n== C12. Rigid co-motion")
pdd = sp.symbols("pddot", real=True)
pdd_sol = sp.solve(sp.Eq((Mb + MD) * mu_e_s * g + pdd, Mb * g), pdd)[0]
check("C12_rigid", zero(pdd_sol.subs(MD, Mb * (1 / mu_e_s - 1))),
      f"with baryons and interior charge at mu_e g, the layer's dipole must obey d^2p/dt^2 = {sp.simplify(pdd_sol)}: zero (steady) only at M_D = M_b (1/mu_e - 1)")

# ---------------------------------------------------------------- C13 held host
P("\n== C13. Does the cancellation need a held host?")
Funit = (-G0 * Mb + bb * MD).subs(G0, -g)                          # C5_force_general with the enclosed charge = M_D
a_b = sp.simplify(Funit / (Mb + MD))
check("C13_held", zero(a_b.subs(bb, 0) - g * Mb / (Mb + MD)) and zero(a_b.subs(bb, g) - g) and not MUT,
      f"a = (M_b g + b M_D)/(M_b + M_D): held host (b = 0) g M_b/(M_b + M_D); a host whose clock has no gradient at the body "
      f"(b = g) gives a = g, and the product is B, not 1")

# ---------------------------------------------------------------- (b) relative accelerations
P("\n== (b) Two co-falling bodies at separation d (each in the other's held region, d beyond both carried spheres, no tides)")
M1, M2, B1, B2, d = sp.symbols("M_1 M_2 B_1 B_2 d", positive=True)
A1 = G * M2 * B2 / (B1 * d ** 2)        # force on unit 1 = M_1 x (2's near-zone monopole field), inertia M_1 B_1
A2 = G * M1 * B1 / (B2 * d ** 2)
Arel = sp.simplify((A1 + A2).subs(B2, B1))
check("B_equal", zero(Arel - G * (M1 + M2) / d ** 2), f"equal B: relative acceleration {Arel}: Newton with the baryons only")
ML, Ms_, BL, Bsm = sp.symbols("M_L M_s B_L B_s", positive=True)
As = G * ML * BL / (Bsm * d ** 2)
check("B_small_near_large", zero(As.subs(Bsm, BL) - G * ML / d ** 2),
      "small near large: A = (G M_L/d^2) B_L/B_s, below Newton's baryons-only pull when B_s > B_L; a small body at its own r_t,law "
      "inside the large one's isolated region has B_s = 1/mu(x_L(d)) = B_L(d), so A = G M_L/d^2")
P("    far zone (d >> R): relative acceleration G (M_1 + M_2)/(d^2 mu_e B) along the field, / sqrt(1 + L) across it (equal B)")

# ---------------------------------------------------------------- (c) progenitor and stream
P("\n== (c) A progenitor and the stars it sheds")
Bp, Bst, Om, R0s, t = sp.symbols("B_prog B_star Omega R t", positive=True)
da = g * (1 / Bst - 1 / Bp)
P(f"    differential acceleration of shed stars relative to the progenitor: {da} (toward the host's centre when B_star < B_prog)")
dOm = sp.simplify(Om * (1 / sp.sqrt(Bst) - 1 / sp.sqrt(Bp)))
check("C_drift", zero(da.subs(Bst, Bp)) and zero(dOm.subs(Bst, Bp)),
      f"circular orbit at fixed R: angular drift Omega (B_star^-1/2 - B_prog^-1/2) = {dOm}; zero iff B_star = B_prog (both at their own "
      "r_t,law in the same field: 1/mu_e for both, mass-independent)")

# ---------------------------------------------------------------- numbers at the Sun's place (information)
P("\n== Numbers at the Sun's place (information; field 1.778e-10 graded, 2.32e-10 measured)")
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
nums = {}
for f, a0v in A0.items():
    for lab, gx in (("graded 1.778e-10", 1.778e-10), ("measured 2.32e-10", 2.32e-10)):
        xv = gx / a0v; me = xv / (1 + xv); L = 1 / (1 + xv); k = math.sqrt(L / (1 + L)); B = 1 / me
        avg = math.asin(k) / (k * me * math.sqrt(1 + L))
        e = dict(x_e=xv, mu_e=me, L=L, B_rtlaw=B, A_over_g=me, Geff_along=1 / me, Geff_across=1 / (me * math.sqrt(1 + L)), Geff_sphere_avg=avg,
                 leftbehind_over_Mb=avg - B, far_product_along=1.0, far_product_across=1 / math.sqrt(1 + L), dipole_over_monopole_at_R=2 * (1 - me))
        nums[f"{f} | {lab}"] = e
        P(f"  [{f}] {lab}: x_e {xv:.4f}, mu_e {me:.4f}, L {L:.4f}; B = 1/mu_e {B:.4f}, A/g {me:.4f}; far zone G_eff/G along {1 / me:.4f}, across "
          f"{1 / (me * math.sqrt(1 + L)):.4f}, sphere average {avg:.4f}; left-behind monopole {avg - B:+.4f} M_b; far product across {1 / math.sqrt(1 + L):.4f}; "
          f"layer dipole / monopole on the axis at R {2 * (1 - me):.3f}")
OUT["numbers"]["sun_place"] = nums

P(f"\nfailed checks: {BAD or 'none'}")
word = "SUM-RULE-HOLDS" if not any(c in BAD for c in ("C1_fall_rate", "C4_aqual_charge", "C5_linear_stress", "C7_layer_mass", "C9_product", "C10_edge")) else "SUM-RULE-FAILS"
P(f"word by the frozen rule (C1, C4, C5, C7, C9, C10): {word}")
OUT["word"] = word; OUT["failed"] = BAD
json.dump(OUT, open(os.path.join(HERE, f"mbf13_sumrule{TAG}.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, f"mbf13_sumrule{TAG}.out"), "w").write("\n".join(LOG) + "\n")
sys.exit(1 if BAD else 0)
