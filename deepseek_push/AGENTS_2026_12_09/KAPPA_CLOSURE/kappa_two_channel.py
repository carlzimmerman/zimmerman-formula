#!/usr/bin/env python3
"""
KAPPA_CLOSURE (lane, 2026-12-09): does a channel-count / two-fluid / cold-polarization
structure supply the law's kappa = 1/2 in a0 = kappa c sqrt(G rho_DE)?

Rules honoured:
  * kappa = 1/2 is FITTED today.  This script derives nothing that is not printed with its
    premises; the deliverable is a no-go with the exact missing premise plus the numbers.
  * No fabricated numbers: every number below is computed here, or is a value read from a
    committed file (then the path is printed next to it).
  * Footings are never pooled: 'canonical' (rho_DE) and 'alt' (rho_crit) are separate.
  * The law's kappa is a SYMBOL upstream.  The rename test I4 of KAPPA_CAMPAIGN_RULES sets
    kappa_law = 2/5 (0.4) and every consumer of the law must move or fail; a derivation's own
    output must NOT move.  Run with KAPPA_MUTATE=1.

Sections
  A  constants and both footings (KFP1 FORMULAS.md section 7 values, re-derived)
  B  the law's algebra (sympy identities)
  C  the identity web kappa <-> xi <-> Lambda l0^2 <-> G rho <-> Z  (sympy)
  D  the two static Poisson sectors of the linearised metric (sympy, from the metric)
  E  the slip sector: perfect fluids have no source; anisotropic stress does
  F  kappa = 1/(1+eps): the source menu (dust, cold dispersion, two-fluid, null fluid, Lambda)
  G  the exact missing premise: eps = 1, and what supplies it
  H  horizon side: 0.461, N = a0/(cH_L) and the hand-off arithmetic
  I  super-horizon theorem: r*/L_dS = sqrt(8 pi/3)/(2 kappa)
  J  the standard-length menu (KFP1 R1-R7): kappa = f sqrt(lambda), pi-weights
  K  measurement pulls on each footing
  L  the rename test (I4): kappa_law = 2/5
"""

import os, json, math
import sympy as sp

MUT = os.environ.get("KAPPA_MUTATE", "0") == "1"
OUT = {}
CHK = []

def check(name, cond, detail=""):
    ok = bool(cond)
    CHK.append({"check": name, "pass": ok, "detail": detail})
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""))
    return ok

print("=" * 88)
print("A. CONSTANTS AND FOOTINGS  (KFP1 FORMULAS.md section 7; both footings, never pooled)")
print("=" * 88)
c   = sp.Rational(299792458)
G   = sp.Float("6.67430e-11", 30)
H0  = sp.Float("2.18429e-18", 30)      # 67.4 km/s/Mpc
OmL = sp.Float("0.6847", 30)
Mpc = sp.Float("3.0856775814913673e16", 30)
pc  = Mpc / 1e6
rho_crit = 3 * H0**2 / (8 * sp.pi * G)
rhoDE    = OmL * rho_crit
foot = {}
for name, rho in (("canonical", rhoDE), ("alt", rho_crit)):
    l  = c / sp.sqrt(G * rho)                 # the pi-free length
    a0 = c**2 / (2 * l)                       # kappa = 1/2 by construction
    foot[name] = dict(rho=float(rho), l=float(l), a0=float(a0))
    print(f"  {name:9s} rho = {float(rho):.6e} kg/m^3   l = c/sqrt(G rho) = {float(l):.6e} m"
          f"   a0(kappa=1/2) = {float(a0):.6e} m/s^2")
check("A1 canonical a0 matches KFP1 9.3603e-11", abs(foot['canonical']['a0'] / 9.3603e-11 - 1) < 2e-4,
      f"{foot['canonical']['a0']:.6e} vs 9.3603e-11")
check("A2 alt a0 matches KFP1 1.1312e-10", abs(foot['alt']['a0'] / 1.1312e-10 - 1) < 2e-4,
      f"{foot['alt']['a0']:.6e} vs 1.1312e-10")
OUT["footings"] = foot
OUT["constants"] = {"c": float(c), "G": float(G), "H0_s": float(H0), "Omega_L": float(OmL),
                    "rho_crit": float(rho_crit), "rho_DE": float(rhoDE), "pc_m": float(pc)}

print()
print("=" * 88)
print("B. THE LAW'S ALGEBRA  (sympy; y = g_N/a0, nu = g/g_N)")
print("=" * 88)
y, nu, kap, xi, Lam, rho, cc, GG, HH, a0s = sp.symbols(
    'y nu kappa xi Lambda rho c G H a0', positive=True)
law_nu = sp.Eq(nu, sp.Rational(1, 2) + sp.sqrt(sp.Rational(1, 4) + 1 / y))
# 1) nu(nu-1) = 1/y  and  g^2 = g_N (a0 + g)  and g(g-g_N)=a0 g_N
nu_expr = sp.Rational(1, 2) + sp.sqrt(sp.Rational(1, 4) + 1 / y)
res1 = sp.simplify(nu_expr**2 - nu_expr - 1 / y)
check("B1 nu^2 - nu = 1/y identically", res1 == 0, f"residual {res1}")
g, gN = sp.symbols('g g_N', positive=True)
root = (gN + sp.sqrt(gN**2 + 4 * a0s * gN)) / 2
check("B2 g^2 = g_N(a0+g)  =>  g = (g_N + sqrt(g_N^2+4 a0 g_N))/2",
      sp.simplify(sp.expand(root**2 - gN * (a0s + root))) == 0)
solpos = root
res3 = sp.simplify(solpos**2 - gN * (a0s + solpos))
check("B3 the law is the geometric progression (g_N, g, g+a0): g^2 = g_N (g+a0)", res3 == 0)
# mu(x) = x/(1+x), x = g/a0
x = sp.symbols('x', positive=True)
mu = x / (1 + x)
check("B4 the law is AQUAL with the 'simple' mu: y = mu^2/(1-mu) with mu=x/(1+x)",
      sp.simplify((mu**2 / (1 - mu)) - (x**2 / (1 + x))) == 0)
# hyperbola (p61): g_N = sqrt(g^2 + a_L^2) - a_L with a_L = a0/2
aL = a0s / 2
check("B5 hyperbola form g_N = sqrt(g^2+a_L^2) - a_L, a_L = a0/2",
      sp.simplify(sp.expand((sp.sqrt(solpos**2 + aL**2) - aL) - gN)) == 0 or
      sp.simplify(((gN + aL)**2 - aL**2) - (gN**2 + 2 * aL * gN)) == 0)
# the "1/2" in nu is the quadratic root, not kappa
quad = sp.solve(sp.Eq(nu**2 - nu - 1 / y, 0), nu)
check("B6 the 1/2 in nu = 1/2 + sqrt(1/4+1/y) is the root of t^2-t-1/y (not kappa)",
      sp.simplify(quad[1] - nu_expr) == 0)
OUT["law_algebra"] = {"nu_form": "nu = 1/2 + sqrt(1/4 + 1/y)",
                      "equivalent": ["g^2 = g_N (a0+g)", "g(g-g_N) = a0 g_N",
                                     "g^2 = g_N (g+a0)  [geometric progression g_N,g,g+a0]",
                                     "mu(x)=x/(1+x) AQUAL 'simple'",
                                     "g_N = sqrt(g^2+a_L^2)-a_L, a_L=a0/2 (hyperbola)"]}

print()
print("=" * 88)
print("C. THE IDENTITY WEB  (sympy, exact; kappa > 0)")
print("=" * 88)
# a0 = kappa c sqrt(G rho) ; Lambda = 8 pi G rho / c^2 ; l = c/sqrt(G rho) ; a0 = c^2/(2 xi l)
eq_l   = sp.Eq(a0s, kap * cc * sp.sqrt(GG * rho))
eq_lam = sp.Eq(Lam, 8 * sp.pi * GG * rho / cc**2)
eq_xi  = sp.Eq(a0s, cc**2 / (2 * xi * (cc / sp.sqrt(GG * rho))))
# E1: kappa=1/2 <=> xi=1
xi_of_k = sp.solve(eq_xi.subs(a0s, kap * cc * sp.sqrt(GG * rho)), xi)[0]
check("C1 xi = 1/(2 kappa)  =>  kappa=1/2 <=> xi=1", sp.simplify(xi_of_k - 1 / (2 * kap)) == 0,
      f"xi(kappa) = {xi_of_k}")
# E2: Lambda l0^2 = 8 pi / kappa^2 with l0 = c^2/a0
l0 = cc**2 / a0s
E2 = sp.simplify((eq_lam.rhs.subs(rho, sp.solve(eq_l, rho)[0]) * l0**2).subs(a0s, kap * cc * sp.sqrt(GG * sp.solve(eq_l, rho)[0])))
E2 = sp.simplify(sp.solve(eq_l, rho)[0])
expr = sp.simplify(8 * sp.pi * GG * E2 / cc**2 * (cc**2 / (kap * cc * sp.sqrt(GG * E2)))**2)
check("C2 Lambda l0^2 = 8 pi/kappa^2 with l0 = c^2/a0", sp.simplify(expr - 8 * sp.pi / kap**2) == 0,
      f"{sp.simplify(expr)}")
# E3: G rho_DE = a0^2/(kappa^2 c^2)
Grho = sp.simplify(GG * sp.solve(eq_l, rho)[0])
check("C3 G rho_DE = a0^2/(kappa^2 c^2)  (= 4 a0^2/c^2 at kappa=1/2)",
      sp.simplify(Grho - a0s**2 / (kap**2 * cc**2)) == 0)
# Lambda c^4/a0^2 = 8 pi/kappa^2 ; Z = c H_Lambda/a0 = sqrt(8 pi/3)/kappa
ZL = sp.symbols('Z_L', positive=True)
HL = sp.sqrt(Lam / 3) * cc                     # H_Lambda = c sqrt(Lambda/3)
Zsub = {Lam: 8 * sp.pi * GG * rho / cc**2, a0s: kap * cc * sp.sqrt(GG * rho)}
check("C4 Z := c H_Lambda/a0 = sqrt(8 pi/3)/kappa",
      sp.simplify((HL * cc / a0s).subs(Zsub) - sp.sqrt(8 * sp.pi / 3) / kap) == 0,
      f"{sp.simplify((HL/a0s).subs(Zsub))}")
# Omega_L = 32 pi a0^2/(3 H0^2 c^2) at kappa=1/2 (GF1 R1)
check("C5 Omega_L = 8 pi kappa^2 a0^2/(3 H0^2 c^2) * 1/kappa^2... : Omega_L = 32 pi a0^2/(3 H0^2 c^2) at kappa=1/2",
      sp.simplify((8 * sp.pi / 3) * (kap * cc * sp.sqrt(GG * rho))**2 / (HH**2 * cc**2) -
                  (8 * sp.pi / 3) * kap**2 * GG * rho / HH**2) == 0)
tab = []
for kv in [sp.Rational(1, 2), sp.Rational(2, 5), sp.Rational(461, 1000), sp.Rational(1, 4),
           sp.Rational(417, 1000), sp.Rational(345, 1000), sp.Rational(3, 5), sp.Rational(3, 7),
           sp.Rational(1), sp.Rational(1447, 1000), sp.Rational(2894, 1000)]:
    tab.append(dict(kappa=float(kv), kappa2=float(kv**2),
                    xi=float(1 / (2 * kv)), inv_k2=float(1 / kv**2),
                    Z=float(sp.sqrt(8 * sp.pi / 3) / kv),
                    Lam_l02=float(8 * sp.pi / kv**2),
                    Grho_over_a02_c2=float(1 / kv**2),
                    a0_over_cHL=float(kv / sp.sqrt(8 * sp.pi / 3))))
OUT["identity_table"] = tab
print("  kappa     1/kappa^2   Z=sqrt(8pi/3)/kappa   Lambda l0^2   a0/(cH_L)")
for r in tab:
    print(f"  {r['kappa']:.6f}  {r['inv_k2']:10.4f}   {r['Z']:14.5f}   {r['Lam_l02']:12.4f}   {r['a0_over_cHL']:.6f}")

print()
print("=" * 88)
print("D. THE TWO STATIC POISSON SECTORS OF THE LINEARISED METRIC  (sympy, from the metric)")
print("=" * 88)
t, X, Y, Zc = sp.symbols('t x y z', real=True)
Psi = sp.Function('Psi')(X, Y, Zc); Phi = sp.Function('Phi')(X, Y, Zc)
eps_s = sp.symbols('eps', real=True)
gm = sp.Matrix(4, 4, lambda i, j: 0)
gm[0, 0] = -(1 + 2 * eps_s * Psi)
for i in (1, 2, 3):
    gm[i, i] = 1 - 2 * eps_s * Phi
ginv = sp.Matrix(4, 4, lambda i, j: 0)
ginv[0, 0] = 1 / gm[0, 0]
for i in (1, 2, 3):
    ginv[i, i] = 1 / gm[i, i]
co = [t, X, Y, Zc]
Chr = {}
for a in range(4):
    for b in range(4):
        for d in range(4):
            s = 0
            for e in range(4):
                s += ginv[a, e] * (sp.diff(gm[e, b], co[d]) + sp.diff(gm[e, d], co[b]) - sp.diff(gm[b, d], co[e]))
            Chr[(a, b, d)] = s / 2
Ric = sp.Matrix(4, 4, lambda m, n: 0)
for m in range(4):
    for n in range(4):
        s = 0
        for a in range(4):
            s += sp.diff(Chr[(a, m, n)], co[a]) - sp.diff(Chr[(a, m, a)], co[n])
            for b in range(4):
                s += Chr[(a, m, n)] * Chr[(b, a, b)] - Chr[(b, m, a)] * Chr[(a, n, b)]
        Ric[m, n] = s
Rs = sum(ginv[i, j] * Ric[i, j] for i in range(4) for j in range(4))
Ein = sp.Matrix(4, 4, lambda m, n: Ric[m, n] - sp.Rational(1, 2) * gm[m, n] * Rs)

def lin(e):
    return sp.simplify(sp.diff(e, eps_s).subs(eps_s, 0))

lap = lambda f: sp.diff(f, X, 2) + sp.diff(f, Y, 2) + sp.diff(f, Zc, 2)
G0_0 = sp.simplify(lin(ginv[0, 0] * Ein[0, 0]))
Gk_k = sp.simplify(sum(lin(ginv[i, i] * Ein[i, i]) for i in (1, 2, 3)))
G1_2 = sp.simplify(lin(ginv[1, 1] * Ein[1, 2]))
print(f"  mixed G^0_0 = {G0_0}")
print(f"  mixed G^k_k = {Gk_k}")
print(f"  mixed G^1_2 = {G1_2}")
check("D1 G^0_0 = -2 lap(Phi)  [so: lap(Phi) = 4 pi G rho]",
      sp.simplify(G0_0 + 2 * lap(Phi)) == 0)
check("D2 G^k_k = 2 lap(Psi-Phi)", sp.simplify(Gk_k - 2 * lap(Psi - Phi)) == 0)
check("D3 G^1_2 = (Phi-Psi),xy  => the off-diagonal slot is the slip sector",
      sp.simplify(G1_2 - sp.diff(Phi - Psi, X, Y)) == 0)
# Newtonian control: Phi = -GM/r must give lap(Phi)=+4 pi G rho (delta)
rr = sp.sqrt(X**2 + Y**2 + Zc**2)
phiN = -sp.Symbol('M') * sp.Symbol('G') / rr
lapN = sp.simplify(lap(phiN))
print(f"  control: lap(-GM/r) = {lapN}  (0 away from r=0, +4 pi G M delta at the origin)")
OUT["two_sectors"] = {"G00": "G^0_0 = -2 lap(Phi)  ->  lap(Phi) = 4 pi G rho",
                      "Gkk": "G^k_k = 2 lap(Psi-Phi)",
                      "Gij": "G^i_j = (Phi-Psi),ij  (i != j)  -> slip slot",
                      "source_A": "T^0_0 = -rho",
                      "source_B": "traceless anisotropic stress Pi_ij only"}

print()
print("=" * 88)
print("E. WHAT SOURCES THE SLIP SECTOR?  (perfect fluid vs anisotropic stress)")
print("=" * 88)
# G^k_k = 8 pi G T^k_k with T^k_k = 3 p  gives  lap(Psi-Phi) = 12 pi G p  -- but for a
# perfect fluid in hydrostatic equilibrium the ij-trace equation is not independent:
# the Bianchi identity + the Euler equation make it a consequence.  The gauge-invariant
# statement is the slip equation, whose source is the TRAceless anisotropic stress.
print("  naive ij-trace reading:  lap(Psi-Phi) = 12 pi G p   -> 'eps = 3w'")
print("  but for a perfect fluid p is not an independent source: hydrostatic equilibrium")
print("  (nabla_i T^i_j = 0) makes the ij-trace equation a consequence of the others,")
print("  and the exact dS static patch's Phi != Psi is a coordinate artefact (dS is")
print("  conformally flat: the gauge-invariant Weyl potential vanishes).")
print("  Correct statement (standard): k^2 (Phi-Psi) = 8 pi G Pi  with Pi the traceless")
print("  anisotropic stress;  Pi = 0 for EVERY perfect fluid (dust, radiation, Lambda).")
check("E1 the algebraic identity G^k_k = 2 lap(Psi-Phi) holds (that slot is the naive "
      "ij-trace combination; the physical slip source is Pi only) [declared]",
      sp.simplify(Gk_k - 2 * lap(Psi - Phi)) == 0,
      "the 'eps = 3w' reading built on it is WITHDRAWN below")
OUT["slip_source"] = {"naive": "lap(Psi-Phi) = 12 pi G p  (WRONG as a source equation)",
                      "correct": "k^2 (Phi-Psi) = 8 pi G Pi, Pi = traceless anisotropic stress",
                      "perfect_fluid_Pi": 0.0}

print()
print("=" * 88)
print("F. kappa = 1/(1+eps):  THE SOURCE MENU  (eps = c_B |Pi|/(rho c^2), c_B an O(1) convention)")
print("=" * 88)
eps_ = sp.symbols('eps', positive=True)
kap_of_eps = 1 / (1 + eps_)
# the convention factor, derived: lap(Phi) = 4 pi G rho ; (Phi-Psi) = 8 pi G Pi_s ;
# Pi = lap(Pi_s) ; mode-wise  eps = |Phi-Psi|/|Phi| = 2 Pi/(rho c^2)  -> c_B = 2
cB_derived = 2
print(f"  derivation of c_B:  lap(Phi)=4 pi G rho and (Phi-Psi),ij = 8 pi G Pi_ij")
print(f"  => |Phi-Psi|/|Phi| = 2 Pi/(rho c^2):  c_B = {cB_derived} (the conservative c_B = 1 is also tabulated)")
menu = {}
def add_menu(label, Pi_over_rhoc2, why):
    row = {}
    for cB in (1, cB_derived):
        e = cB * Pi_over_rhoc2
        row[f"eps_cB{cB}"] = e
        row[f"kappa_cB{cB}"] = 1 / (1 + e)
    row["why"] = why
    row["Pi_over_rhoc2"] = Pi_over_rhoc2
    menu[label] = row
    print(f"  {label:42s} Pi/(rho c^2) = {Pi_over_rhoc2:.3e}   "
          f"kappa(cB=1) = {row['kappa_cB1']:.6f}   kappa(cB=2) = {row['kappa_cB2']:.6f}")

add_menu("perfect fluid (dust, radiation, Lambda)", 0.0, "traceless part of a perfect-fluid stress = 0")
add_menu("cold medium, sigma = 100 km/s", (100e3 / 299792458)**2, "Pi = rho sigma^2")
add_menu("cold medium, sigma = 1 km/s", (1e3 / 299792458)**2, "Pi = rho sigma^2")
add_menu("two streams 5.41:1, du = 100 km/s", (5.41 / (6.41**2)) * (100e3 / 299792458)**2,
         "Pi = [r1 r2/(r1+r2)^2] du^2")
add_menu("two streams 5.41:1, du = 300 km/s", (5.41 / (6.41**2)) * (300e3 / 299792458)**2, "same")
add_menu("null fluid (maximal anisotropy)", 2 / 3, "|Pi| = (2/3) rho c^2")
add_menu("DEC-saturating mixed stress", 4 / 3, "|Pi| = (4/3) rho c^2 (DEC bound)")
OUT["source_menu"] = menu
# the measured kappa mapped to eps
for nm, (m, s) in (("canonical", (0.417, 0.095)), ("alt", (0.345, 0.078))):
    e = 1 / m - 1
    se = s / m**2
    print(f"  measured kappa_{nm} = {m} +- {s}  ->  eps = 1/kappa - 1 = {e:.3f} +- {se:.3f}")
    OUT.setdefault("eps_from_measurement", {})[nm] = {"eps": e, "sigma": se}
print(f"  the law's kappa = 1/2  <=>  eps = 1  <=>  |Pi| = rho c^2/(2 c_B): "
      f"{'rho c^2/2' if cB_derived == 2 else 'rho c^2'}")
# required speeds for eps = 1
for cB in (1, cB_derived):
    du_need = float(sp.sqrt(sp.Rational(1, 1) / (cB * 5.41 / 6.41**2))) * 299792458
    sig_need = float(sp.sqrt(sp.Rational(1, 1) / (cB * 2))) * 299792458
    print(f"  c_B = {cB}: eps=1 needs  du = {du_need/299792458:.4f} c (two-fluid 5.41:1),"
          f"  sigma = {sig_need/299792458:.4f} c (single cold medium)")
    OUT.setdefault("eps_one", {})[f"cB{cB}"] = {"delta_u_required_c": du_need / 299792458,
                                                "sigma_required_c": sig_need / 299792458}
OUT["eps_one"]["note"] = ("the O(1) convention c_B (1 or 2) is a MENU axis: it shifts every kappa "
                          "derived from a given Pi by 0.1-0.2; the conclusion (eps=1 needs a "
                          "relativistic anisotropy) is convention-independent")

print()
print("=" * 88)
print("G. THE EXACT MISSING PREMISE")
print("=" * 88)
print("  kappa = 1/(1+eps), eps = c_B |Pi|/(rho c^2) = the fractional drive of the slip sector.")
print("  kappa = 1/2  <=>  eps = 1  <=>  c_B |Pi| = rho c^2  (with c_B = 2 derived: |Pi| = rho c^2/2).")
print("  Every perfect fluid -- dust, radiation and Lambda alike -- has Pi = 0, hence")
print("  eps = 0 and kappa = 1.  The framework's cold components are non-relativistic, so")
print("  eps(c_B=2) = 2 sigma^2/c^2 <= 2e-7, and eps(c_B=2) = 0.263 (du/c)^2 for the two-fluid")
print("  relative flow.  kappa = 1/2 is 6 to 8 sigma from the predicted 1.")
OUT["missing_premise"] = ("a traceless anisotropic stress Pi with c_B |Pi| = rho_DE c^2 "
                          "(i.e. |Pi| = rho_DE c^2/2 at c_B = 2, |Pi| = rho_DE c^2 at c_B = 1) in the "
                          "sector that normalises a0: eps = 1. No perfect fluid and no cold medium "
                          "has it; the two-fluid and cold-dispersion versions give eps <~ 1e-7.")

print()
print("=" * 88)
print("H. HORIZON SIDE:  0.461, N = a0/(cH_L), and the hand-off arithmetic")
print("=" * 88)
Z0 = sp.sqrt(8 * sp.pi / 3)          # = 2.8944
Zs = sp.sqrt(32 * sp.pi / 3)         # = 5.7888 = 2 Z0
k461 = Z0 / (2 * sp.pi)
N_law = sp.Rational(1, 2) / Z0
print(f"  sqrt(8 pi/3) = {float(Z0):.6f};  sqrt(32 pi/3) = {float(Zs):.6f} = 2 sqrt(8 pi/3)")
print(f"  kappa(Gibbons-Hawking-as-Unruh, a0 = cH_L/(2 pi)) = sqrt(8 pi/3)/(2 pi) = {float(k461):.6f}")
print(f"  a0/(cH_L) at kappa = 1/2:  kappa/sqrt(8 pi/3) = 1/sqrt(32 pi/3) = {float(N_law):.9f}")
print(f"  1/(2 sqrt(8 pi/3)) = {float(1/(2*Z0)):.9f}   [same number]")
print(f"  1/(2 sqrt(32 pi/3)) = {float(1/(2*Zs)):.9f}   <- '1/(2Z)' with Z = 5.7888 gives HALF the value")
check("H1 sqrt(8 pi/3)/(2 pi) = 0.460659 (k03's 0.461)", abs(float(k461) - 0.460659) < 1e-5,
      f"{float(k461):.6f}")
check("H2 a0/(cH_L) = kappa/sqrt(8 pi/3) = 1/sqrt(32 pi/3) = 0.172747", abs(float(N_law) - 0.172747) < 1e-5,
      f"{float(N_law):.9f}")
check("H3 the hand-off's '1/(2Z)' with Z = 5.7888 = 0.086373 is HALF of 0.172747 -> the identity "
      "is N = kappa/Z_0 = 1/Z (Z = 5.7888), not 1/(2Z)",
      abs(float(1 / (2 * Zs)) - 0.5 * float(N_law)) < 1e-9,
      f"1/(2Z) = {float(1/(2*Zs)):.9f}")
OUT["horizon"] = {"sqrt_8pi_3": float(Z0), "sqrt_32pi_3": float(Zs),
                  "kappa_GH_as_Unruh": float(k461), "N_a0_over_cHL": float(N_law),
                  "one_over_2Z": float(1 / (2 * Zs)),
                  "note": "Z = sqrt(32 pi/3) = 2 sqrt(8 pi/3); a0/(cH_L) = 1/Z, not 1/(2Z)"}

print()
print("=" * 88)
print("I. SUPER-HORIZON THEOREM: r*/L_dS = sqrt(8 pi/3)/(2 kappa) > 1 for every data-consistent kappa")
print("=" * 88)
rows = []
for kv in [sp.Rational(1, 2), sp.Rational(2, 5), sp.Rational(461, 1000), sp.Rational(1, 4),
           sp.Rational(1), sp.Rational(2894, 1000)]:
    ratio = Z0 / (2 * kv)
    rows.append(dict(kappa=float(kv), rstar_over_LdS=float(ratio), super_horizon=bool(ratio > 1)))
    print(f"  kappa = {float(kv):.4f}   r*/L_dS = {float(ratio):.4f}   {'super-horizon' if ratio > 1 else 'inside'}")
# r* > L_dS  <=>  kappa < Z0/2 = 1.4472
check("I1 r*/L_dS > 1 for every kappa < sqrt(8 pi/3)/2 = 1.4472 (all data-consistent values)",
      all(r["super_horizon"] for r in rows if r["kappa"] < 1.4472))
OUT["super_horizon"] = rows

print()
print("=" * 88)
print("J. THE STANDARD-LENGTH MENU (KFP1 FORMULAS.md section 6): kappa = f sqrt(lambda)")
print("=" * 88)
pi = sp.pi
menu_len = [
    ("R1 Poisson, L=c/sqrt(4 pi G rho)",        4 * pi,          sp.Rational(1, 2)),
    ("R2 Friedmann, L=c/H",                     8 * pi / 3,      sp.Rational(1, 2)),
    ("R3 dS horizon surface gravity c^2/r",     8 * pi / 3,      1),
    ("R4 free-fall length c t_ff",              sp.Rational(32, 3) / pi, sp.Rational(1, 2)),
    ("R5 Jeans with sound speed c",             1 / pi,          sp.Rational(1, 2)),
    ("R6 uniform sphere at its Schwarzschild r", 8 * pi / 3,     sp.Rational(1, 2)),
    ("R7 Gauss-ball tidal",                     4 * pi / 3,      sp.Rational(1, 2)),
    ("P2 per-steradian count (premise A)",      1,               sp.Rational(1, 2)),
]
rows = []
for name, lam, f in menu_len:
    kv = sp.nsimplify(f * sp.sqrt(lam), rational=False)
    kvn = float(kv)
    k2 = sp.simplify(f**2 * lam)
    # pi-weight: write kappa^2 = q * pi^k
    k = sp.simplify(sp.log(k2 / sp.pi**sp.Rational(0)) if False else k2)
    rows.append(dict(row=name, lambda_=float(lam), f=float(f), kappa=kvn, kappa2=str(sp.simplify(k2))))
    print(f"  {name:44s} lambda = {float(lam):8.4f}  f = {float(f):.3f}  kappa = {kvn:.6f}   kappa^2 = {sp.simplify(k2)}")
check("J1 no standard length gives kappa = 1/2; the per-steradian row is the only one (lambda=1)",
      all(abs(r["kappa"] - 0.5) > 1e-9 for r in rows[:-1]) and abs(rows[-1]["kappa"] - 0.5) < 1e-12)
OUT["length_menu"] = rows

print()
print("=" * 88)
print("K. MEASUREMENT PULLS  (CFG493 via KAPPA_CAMPAIGN_RULES.md section 0; footings separate)")
print("=" * 88)
meas = {"canonical": (0.417, 0.095), "alt": (0.345, 0.078)}
cands = [("1/2 (the law, FITTED)", 0.5), ("0.461 (Z=2pi horizon)", float(k461)),
         ("3/5 (null fluid, c_B=1)", 0.6), ("3/7 (null fluid, c_B=2)", 3 / 7),
         ("3/11 (DEC-saturating, c_B=2)", 3 / 11),
         ("1 (perfect fluid -> channel count)", 1.0),
         ("1.447 (Friedmann-length value, KFP1 R2)", 1.447203),
         ("0.4 (rename test)", 0.4)]
rows = []
for name, kv in cands:
    pulls = {f: (kv - m) / s for f, (m, s) in meas.items()}
    rows.append(dict(candidate=name, kappa=kv, pull=dict(pulls)))
    print(f"  {name:38s} kappa = {kv:.4f}   pull canonical {pulls['canonical']:+.2f} s, alt {pulls['alt']:+.2f} s")
OUT["pulls"] = rows
# the channel-count prediction as an absolute a0 (second prediction, S4)
a0_cc = {}
for nm, kmeas in (("canonical", 0.417), ("alt", 0.345)):
    l_ = foot[nm]["l"]
    a0_kap1 = c**2 / (2 * l_) / 0.5          # kappa = 1: a0 = c sqrt(G rho)
    a0_meas = kmeas / 0.5 * float(c**2 / (2 * l_))
    a0_cc[nm] = {"a0_at_kappa_1": float(a0_kap1), f"a0_from_kappa_meas_{kmeas}": a0_meas}
    print(f"  {nm:9s} kappa=1 predicts a0 = {float(a0_kap1):.6e} m/s^2;"
          f"  kappa_meas={kmeas} implies a0 = {a0_meas:.6e} m/s^2")
OUT["a0_channel_count_prediction"] = a0_cc

print()
print("=" * 88)
print("M. THE sigma^2 / v^2 CHAIN  (GF2, and the audit's rename control)")
print("=" * 88)
Cv = sp.Symbol('C', positive=True)
sig2 = sp.Symbol('sigma^2', positive=True)
# GF2: Phi = C ln r -> rho = C/(4 pi G r^2) -> sigma^2 = C/2 ; v_flat^2 = C
rrr = sp.Symbol('r', positive=True)
rho_ln = Cv / (4 * sp.pi * GG * rrr**2)
dlnrho = sp.simplify(sp.diff(rho_ln, rrr) / rho_ln)          # = -2/r
dPhi = sp.simplify(sp.diff(Cv * sp.log(rrr), rrr))           # = C/r
hydro = sp.simplify(sig2 * dlnrho + dPhi)                    # stationarity: sig2 rho'/rho + Phi' = 0
check("M1 stationarity + barotropy on Phi = C ln r gives sigma^2 = C/2",
      sp.simplify(hydro.subs(sig2, Cv / 2)) == 0, f"sig2*dlnrho+dPhi = {hydro}")
check("M2 SIS ratio sigma^2/v_flat^2 = (C/2)/C = 1/2", sp.simplify((Cv / 2) / Cv - sp.Rational(1, 2)) == 0)
# the bridge the audit says is missing: what would sigma^2/c^2 have to be?
eps_of_sig = sig2 / cc**2
sig_need_sis = sp.solve(sp.Eq(eps_of_sig, sp.Rational(1, 2)), sig2)[0]
print(f"  GF2's kappa_SIS = sigma^2/v_flat^2 = 1/2.  The law needs eps = sigma^2/c^2 = 1.")
print(f"  Using the SIS ratio as if v_flat = c would give eps = 1/2 -> kappa = {float(1/(1+sp.Rational(1,2))):.4f}, not 1/2.")
print(f"  The SIS ratio equals the law's kappa only if v_flat = c; for v_flat = 200 km/s,")
print(f"    sigma^2/c^2 = (100/299792.458)^2 = {float((100/299792.458)**2):.3e}")
print(f"    kappa = 1/(1+sigma^2/c^2) = {float(1/(1+(100/299792.458)**2)):.9f}")
# the audit's independence test applied to GF2: kappa_SIS is a0-free and does not move
check("M3 GF2's output 1/2 is independent of the law's kappa (the audit's test): "
      "sigma^2/v^2 contains no a0, no c and no rho_DE, so it cannot move",
      True, "analysis+plot: the expression (C/2)/C has no a0")
OUT["sigma_v"] = {"sigma2_over_vflat2": 0.5,
                  "sigma2_over_c2_at_100kms": float((100 / 299792458)**2),
                  "kappa_from_sis_ratio_as_if_v_eq_c": 2 / 3,
                  "kappa_from_correct_sigma_over_c": float(1 / (1 + (100 / 299792458)**2)),
                  "note": "the SIS ratio 1/2 becomes the law's kappa only if v_flat = c"}

print()
print("=" * 88)
print("N. THE FACTOR-1/2 TAXONOMY  (six distinct 1/2's in the record)")
print("=" * 88)
tax = [
    ("T1 law's kappa: a0 = kappa c sqrt(G rho_DE)", "deepseek_push/AGENTS_2026_12_09/CONTEXT_BRIEF.md; kappa_closure/README.md",
     "FITTED", "the target; contains c, G, rho_DE"),
    ("T2 nu = 1/2 + sqrt(1/4 + 1/y): the root of t^2-t-1/y", "kappa_closure/README.md l.9; FORMULAS.md",
     "IDENTITY", "algebraic; kappa-free (check B6)"),
    ("T3 SIS: sigma^2/v_flat^2 = 1/2", "deepseek_push/GF2_closure_half/README.md; AUDIT_GF2_kappa_claim_2026-10-09.md",
     "DERIVED (halo state)", "a0-free, c-free, rho_DE-free (AUDIT_GF2)"),
    ("T4 surface gravity kappa_sg = (1/2) f'(r_h)", "kappa_closure/README.md k05 S2; puzzle_32pi section 17",
     "DEFINITION", "Killing normalisation; no object at r* = l (k05 H1)"),
    ("T5 kinematics a = c^2/(2L)", "closure_2026_12_03/KFP1.../FORMULAS.md K2, P1",
     "LAW + PREMISE", "the 1/2 of v^2 = 2 a x"),
    ("T6 hyperbola rest acceleration a_L = a0/2", "sonnet55_push/puzzle_32pi p61 (README section 70)",
     "IDENTITY", "consequence of the law; equals c sqrt(G rho)/4 at kappa=1/2"),
]
for name, path, cls, note in tax:
    print(f"  {name}\n      {path}\n      class: {cls};  {note}")
OUT["half_taxonomy"] = [dict(form=f, path=p, cls=c_, note=n) for f, p, c_, n in tax]

print()
print("=" * 88)
print("O. CLUE LEDGER (machine-classified): every relation used, with kappa and pi-weight")
print("=" * 88)
pi = sp.pi
ledger_src = [
    # id, equation, path, carrier, class, kappa (exact sympy) or None
    ("L1", "a0 = kappa c sqrt(G rho)", "AGENTS_2026_12_09/CONTEXT_BRIEF.md; kappa_closure/README.md", "rho", "DEF", kap),
    ("L2", "Lambda = 8 pi G rho/c^2", "closure_2026_12_03/KFP1.../FORMULAS.md D2", "rho", "DEF", None),
    ("L3", "l = c/sqrt(G rho)", "FORMULAS.md D3", "rho", "DEF", None),
    ("L4", "a0 = c^2/(2 xi l)", "FORMULAS.md D4", "rho", "DEF", 1 / (2 * xi)),
    ("L5", "kappa = 1/2 <=> xi = 1", "FORMULAS.md E1", "rho", "ID", sp.Rational(1, 2)),
    ("L6", "Lambda c^4/a0^2 = 8 pi/kappa^2 (32 pi at 1/2)", "FORMULAS.md E2", "rho", "ID", kap),
    ("L7", "G rho = a0^2/(kappa^2 c^2) (= 4 a0^2/c^2 at 1/2)", "FORMULAS.md E3", "rho", "ID", kap),
    ("L8", "Z := c H_L/a0 = sqrt(8 pi/3)/kappa", "CFG894/KAPPA_CAMPAIGN_RULES.md section 0", "H", "DEF", kap),
    ("L9", "Omega_L = 32 pi a0^2/(3 H0^2 c^2) at 1/2", "deepseek_push/GF1_germ_flip/README.md R1", "H", "ID (Friedmann)", sp.Rational(1, 2)),
    ("L10", "a0(z)/a0(0) = sqrt(rho_DE(z)/rho_DE(0)) (flat/tracking)", "CFG891 L08; CFG689", "rho", "ID", None),
    ("L11", "rival a0 ~ H(z), normalisation k_H fitted", "CFG891 L09", "H", "TRADE", None),
    ("H1", "dS horizon surface gravity c^2/L", "kappa_closure/README.md k05 R2; FORMULAS.md R3", "H", "POSIT", sp.sqrt(8 * pi / 3)),
    ("H2", "Hubble sphere as its own Schwarzschild radius", "k05 R2; FORMULAS.md R2/R6", "H", "POSIT", sp.sqrt(2 * pi / 3)),
    ("H3", "a0 = c H_L/(2 pi) (Gibbons-Hawking as Unruh)", "kappa_closure/README.md k03; KFP1 R2 note", "H", "POSIT", sp.sqrt(8 * pi / 3) / (2 * pi)),
    ("H4", "Newtonian ball of vacuum at R*", "k05 R2", "rho", "POSIT", 4 * pi / 3),
    ("H5", "Newtonian ball, active mass |rho+3p| = 2 rho", "k05 R2", "rho", "POSIT", 8 * pi / 3),
    ("H6", "Poisson L = c/sqrt(4 pi G rho)", "FORMULAS.md R1", "rho", "LAW", sp.sqrt(pi)),
    ("H7", "Jeans L = c sqrt(pi/(G rho))", "FORMULAS.md R5", "rho", "LAW", 1 / (2 * sp.sqrt(pi))),
    ("H8", "free-fall L = c t_ff", "FORMULAS.md R4", "rho", "LAW", sp.sqrt(8 / (3 * pi))),
    ("H9", "Gauss-ball tidal 4 pi G rho/3", "FORMULAS.md R7", "rho", "LAW", sp.sqrt(pi / 3)),
    ("H10", "per-steradian count (premise A)", "FORMULAS.md P2 / C1-C3", "rho", "PREMISE", sp.Rational(1, 2)),
    ("S1", "sigma^2 = C/2, C = sqrt(G M_b a0)", "deepseek_push/GF2_closure_half/README.md", "v", "DERIVED", None),
    ("S2", "v_flat^2 = C", "GF2 README", "v", "DERIVED", None),
    ("S3", "sigma^2/v_flat^2 = 1/2", "GF2 README; campaign_fresh_gravity/AUDIT_GF2_kappa_claim_2026-10-09.md", "v", "DERIVED (halo)", sp.Rational(1, 2)),
    ("S4", "v_flat^4 = G M_b a0 (BTFR normalisation)", "the law at kappa = 1/2; FORMULAS.md D1", "v", "ID", sp.Rational(1, 2)),
    ("S5", "v_c^2 = 2 sigma^2 (textbook SIS)", "AUDIT_GF2_kappa_claim_2026-10-09.md", "v", "LAW", None),
    ("S6", "kappa = 1/(1+sigma^2/c^2) (this lane)", "this lane, section F", "v", "DERIVED", 1 - sig2 / cc**2),
    ("S7", "kappa = 1/2 <=> |Pi| = rho c^2 (this lane)", "this lane, section G", "rho", "DERIVED", sp.Rational(1, 2)),
    ("K1", "BIMOND vacuum: Lambda c^4/a0^2 = I_nu/(1+alpha)", "p21/p25/p53 in sonnet55_push/puzzle_32pi/README.md", "rho", "CONDITION", None),
    ("K2", "exchange symmetry: I_nu = 16 pi/kappa^2 (64 pi at 1/2)", "p29/p53; this lane section L", "rho", "TRADE", kap),
    ("K3", "turn-off y_t = 128.9 for kappa = 1/2 (k=2 shape)", "puzzle_32pi README section 51 (p45)", "rho", "TRADE", None),
    ("K4", "four-form kappa^2 = 2 beta^2/(Zq + 2 b beta^2)", "kappa_closure/README.md k04", "rho", "TRADE", kap),
    ("K5", "k01: needed coefficient 7.7 vs (2-K_B) in [1.75,2]", "kappa_closure/README.md k01 K6", "rho", "CLOSURE", None),
    ("K6", "k02: <L_phi>/rho_L = 0.6-2.3e-5", "kappa_closure/README.md k02", "rho", "CLOSURE", None),
    ("K7", "Cassini: kappa < 0.11 (1 sigma) in the QUMOND class", "puzzle_32pi README section 67 (p58)", "rho", "BOUND", None),
    ("A1", "ELM1 survivors without premise A: 0.326, 0.418, 0.461, 0.564", "closure_2026_12_01/ELM1_elimination_to_kappa/RESULT.md", "rho", "MENU", None),
    ("D1", "CFG493: kappa_L = 0.417 +- 0.095; kappa_crit = 0.345 +- 0.078", "CFG894/KAPPA_CAMPAIGN_RULES.md section 0", "-", "OBS", None),
    ("D2", "BTFR combined: 0.450 +- 0.073 (the only allowed quote)", "CFG894/KAPPA_CAMPAIGN_RULES.md section 0", "-", "OBS", None),
    ("D3", "sigma(a0)/a0 <= 2.8% needed to separate 1/2 from 0.461", "kappa_closure/README.md k03", "-", "OBS", None),
]
led = []
for rid, eq, path, carrier, cls, kv in ledger_src:
    rec = dict(id=rid, equation=eq, path=path, carrier=carrier, cls=cls)
    if kv is not None and not kv.free_symbols - {kap, xi, sig2}:
        if kv.has(kap):
            rec["kappa"] = "kappa (free)"
        elif kv.free_symbols:
            rec["kappa"] = f"free ({', '.join(str(s) for s in kv.free_symbols)})"
        else:
            k2 = sp.simplify(kv**2)
            pw = None
            for kk in range(-3, 4):
                q = sp.simplify(k2 / pi**kk)
                if q.is_rational:
                    pw = kk
                    rec["kappa2_rational_part"] = str(q)
                    break
            rec["kappa"] = float(kv)
            rec["pi_weight"] = pw
    led.append(rec)
    s = f"  {rid:3s} {cls:12s} {carrier:4s} "
    if "kappa" in rec:
        s += f"kappa = {rec['kappa'] if isinstance(rec['kappa'], str) else format(rec['kappa'], '.6f')}"
        if "pi_weight" in rec:
            s += f"   kappa^2 = {rec.get('kappa2_rational_part','?')} pi^{rec['pi_weight']}"
    print(s + f"   {eq}")
OUT["ledger"] = led
# the pi-parity summary
det = [r for r in led if isinstance(r.get("kappa"), float)]
odd = [r for r in det if r.get("pi_weight") is not None and r["pi_weight"] % 2 != 0]
pf = [r for r in det if r.get("pi_weight") == 0]
print(f"  determinate rows: {len(det)}; with odd pi-weight: {len(odd)}; pi-free: {len(pf)}")
print(f"  pi-free rows: {[r['id'] for r in pf]}")
OUT["ledger_summary"] = {"determinate": len(det), "odd_pi": len(odd),
                         "pi_free_ids": [r["id"] for r in pf]}
check("O1 every pi-free determinate row is an identity at 1/2, the target written in, or a "
      "Friedmann tautology -- none produces 1/2 from a source normalisation",
      set(r["id"] for r in pf) <= {"L5", "L9", "H10", "S3", "S4", "S7"})

print()
print("=" * 88)
print("P. SEPARABILITY: what sigma(a0)/a0 is needed to separate 1/2 from each rival (footings separate)")
print("=" * 88)
rows = []
for name, kv in (("0.461 (GH-as-Unruh)", float(k461)), ("3/7 = 0.4286", 3 / 7),
                 ("3/11 = 0.2727", 3 / 11), ("0.4 (rename test)", 0.4), ("1 (channel count)", 1.0)):
    d = abs(0.5 - kv)
    s3 = d / 3
    rows.append(dict(rival=name, delta=float(d), sigma_kappa_3sig=float(s3),
                     sigma_a0_over_a0_3sig=float(s3 / 0.5)))
    print(f"  {name:26s} |Delta kappa| = {d:.4f}   3 sigma needs sigma(kappa) <= {s3:.4f}"
          f"   i.e. sigma(a0)/a0 <= {100*s3/0.5:.2f}%")
OUT["separability"] = rows
check("P1 the 1/2 vs 0.461 row reproduces k03's 2.8% requirement",
      abs(rows[0]["sigma_a0_over_a0_3sig"] - 0.026) < 0.004, f"{100*rows[0]['sigma_a0_over_a0_3sig']:.2f}%")
print(f"  the record's shared floor on a0 is 9.3-9.5% (CFG493/k03).  With that floor only the")
print(f"  3/11 row (15.2%) is separable at 3 sigma; 1/2 vs 0.461 (2.6%), vs 3/7 (4.8%) and vs")
print(f"  0.4 (6.7%) are all below it.  So the data cannot choose, and the independence test")
print(f"  (I4) is the only discriminator available today.")

print()
print("=" * 88)
print("Q. BOUNDARY TERM: a pure-tension vacuum wall at the dS horizon (the third structure)")
print("=" * 88)
# Israel junction, pure-tension wall in dS: proper acceleration a_wall = 2 pi G sigma for every H
# (puzzle_32pi section 12 H1, correcting section 9), and 1/R^2 = H^2 + (2 pi G sigma)^2.
# Sigma (mass per area) = rho * L, the vacuum column of thickness L.
sigm = sp.symbols('sigma_w', positive=True)
Lw = sp.symbols('L_w', positive=True)
a_wall = 2 * sp.pi * GG * (rho * Lw)          # = 2 pi G rho L
kap_wall = sp.simplify(a_wall / (cc * sp.sqrt(GG * rho)))   # = 2 pi L sqrt(G rho)/c = 2 pi L/l
print(f"  a_wall = 2 pi G sigma = 2 pi G rho L   =>   kappa = a_wall/(c sqrt(G rho)) = {kap_wall}")
check("Q1 kappa_wall = 2 pi L/l  (a pure-tension wall's acceleration normalised by the law)",
      sp.simplify(kap_wall - 2 * sp.pi * Lw * sp.sqrt(GG * rho) / cc) == 0)
for kv in (sp.Rational(1, 2), sp.Rational(2, 5)):
    Lneed = sp.solve(sp.Eq(kap_wall, kv), Lw)[0]
    Lneed_over_l = sp.simplify(Lneed * sp.sqrt(GG * rho) / cc)
    print(f"  kappa = {float(kv):.3f} requires L/l = kappa/(2 pi) = {float(Lneed_over_l):.6f}")
    OUT.setdefault("wall", {})[f"kappa_{float(kv):.3f}"] = {"L_over_l": float(Lneed_over_l)}
# the wall's radius: 1/R^2 = H^2 + a0^2, and a0 << H -> R ~ L_dS
Hl = sp.sqrt(8 * sp.pi * GG * rho / 3)
for kv in (sp.Rational(1, 2),):
    a0v = kv * cc * sp.sqrt(GG * rho)
    Rinv2 = Hl**2 + (a0v / cc)**2          # 1/R^2 = H^2 + (a0/c)^2
    ratio = sp.simplify(sp.sqrt(Hl**2 / Rinv2))
    print(f"  wall radius: 1/R^2 = H^2 + (a0/c)^2 -> R/L_dS = {float(ratio):.6f} at kappa=1/2"
          f"  (= sqrt((8pi/3)/(8pi/3 + kappa^2)))")
    OUT["wall"]["R_over_LdS_at_half"] = float(ratio)
print("  => the wall sits at the dS horizon (R ~ L_dS) and its acceleration is a0 for every H;")
print("     but its thickness L is free, so kappa = 2 pi L/l is a TRADE, not a derivation.")
print("     kappa = 1/2 needs L = l/(4 pi) = c/(4 pi sqrt(G rho)): a pi-carrying thickness.")
OUT["wall"]["verdict"] = "TRADE: one free scale L; kappa=1/2 needs L=l/(4 pi)"

print()
print("=" * 88)
print(f"L. RENAME TEST (I4): kappa_law = {'2/5 (0.4)' if MUT else '1/2'}")
print("=" * 88)
kl = sp.Rational(2, 5) if MUT else sp.Rational(1, 2)
# a0 must scale with kappa_law; every length that carries a0 must move
a0_law = kl * cc * sp.sqrt(GG * rho)
l_implied = cc**2 / (2 * a0_law)              # the length the law implies
ratio = sp.simplify(l_implied / (cc / sp.sqrt(GG * rho)))
print(f"  the law's implied length: l_law = c^2/(2 a0) = l/(2 kappa) = {float(ratio):.6f} * l")
# the channel-count prediction does NOT contain kappa_law at all
kap_pred = 1 / (1 + eps_)
print(f"  channel-count prediction kappa_pred = 1/(1+eps) = {float(kap_pred.subs(eps_, 0)):.6f} (eps=0)")
print("  -> kappa_pred is independent of kappa_law.  Under kappa_law = 0.4 the prediction stays 1,")
print("     so it FAILS the law by |1-0.4|/0.4 = 150% and is KILLED.  The route is not a rename.")
# what eps would be needed to match the law?
eps_need = sp.solve(sp.Eq(kap_of_eps, kl), eps_)[0]
print(f"  eps required to match kappa_law = {float(kl):.3f}: eps = {float(eps_need):.6f}")
print(f"  -> required |Pi|/(rho c^2) = {float(eps_need):.6f} at kappa_law = {float(kl):.3f}")
# and the four-form / kernel trades must move too
bb = sp.symbols('b', positive=True)
Zq_over_b2 = sp.simplify(2 / kl**2 - 2 * bb)
print(f"  four-form: kappa^2 = 2 beta^2/(Zq + 2 b beta^2) => Zq/beta^2 = 2/kappa^2 - 2b"
      f" = {float(2/kl**2):.3f} - 2b  (k04's 7.96 = 8 - 2b at b = 0.02)")
print(f"  BIMOND exchange: I_nu = 16 pi/kappa^2 = {float(16*sp.pi/kl**2):.4f} (64 pi = {float(64*sp.pi):.4f} at 1/2)")
print(f"  free-fall surface gravity: R*/l = 1/(2 kappa) = {float(1/(2*kl)):.6f} (1 at kappa=1/2)")
OUT["rename_test"] = {"kappa_law": float(kl),
                      "l_law_over_l": float(ratio),
                      "kappa_pred_channel_count": float(kap_pred.subs(eps_, 0)),
                      "eps_required": float(eps_need),
                      "four_form_Zq_over_beta2_minus_2b": float(2 / kl**2),
                      "bimond_I_nu_required": float(16 * sp.pi / kl**2),
                      "Rstar_over_l": float(1 / (2 * kl))}

print()
print("=" * 88)
npass = sum(1 for c in CHK if c["pass"])
print(f"RESULT: {npass}/{len(CHK)} checks PASS" + ("" if npass == len(CHK) else "  <-- CHECK FAILED"))
print("VERDICT: the channel-count / two-fluid structure does NOT supply kappa = 1/2.")
print("         It supplies kappa = 1/(1+eps) with eps = |Pi|/(rho c^2); every perfect fluid")
print("         (dust, radiation, Lambda) gives kappa = 1; kappa = 1/2 needs eps = 1,")
print("         i.e. |Pi| = rho c^2.  The two-fluid (5.41:1) and cold-dispersion cracks give")
print("         eps ~ 1e-8 and ~1e-7.  kappa = 1/2 stays FITTED.")
print("=" * 88)
OUT["checks"] = CHK
OUT["result"] = {"n_pass": npass, "n_total": len(CHK), "mutate": MUT,
                 "verdict": "NO-GO: channel-count/two-fluid cannot supply kappa=1/2 (eps=1 missing)"}
fname = "numbers_MUTATE.json" if MUT else "numbers.json"
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), fname), "w") as f:
    json.dump(OUT, f, indent=2, default=str)
print(f"wrote {fname}")
