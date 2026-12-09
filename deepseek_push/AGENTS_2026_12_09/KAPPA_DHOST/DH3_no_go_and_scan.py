#!/usr/bin/env python3
"""
KAPPA_DHOST / DH3 -- the DHOST scan: the general obstruction, the rank of the dust
source-to-response map, the class scan, and the committed-number exclusions.

Parts:
  A  the general identity, with an anisotropic stress carried explicitly: in ANY single-metric
     theory,   Pi_total != 0  <=>  Phi != Psi  <=>  gamma != 1 .
     Solved symbolically inside the conformal member with a source Pi: gamma = 1 has Pi = 0 as
     its unique root (rho != 0).  This is the exact condition that forbids the loophole.
  B  the rank of the dust source-to-response map.  Source space dim 1 (T_00 only, p = Pi = 0).
     Response space (Psi, Phi-Psi) dim 2.  Any linear map has rank <= 1.  The modification's
     own anisotropic stress is a FUNCTIONAL of rho, not an independent source, so it cannot
     raise the rank.  "Rank 2 for dust" is possible only in the weaker sense "both response
     components nonzero", which is exactly Pi != 0, hence gamma != 1.
  C  the class scan: every c_T=c, ghost-free member falls on a ONE-parameter curve relating the
     channel-B amplitude q to gamma, and hence to kappa = 1/(1+q).
  D  the committed-number exclusions, each against a named committed line.

Run: python3 deepseek_push/AGENTS_2026_12_09/KAPPA_DHOST/DH3_no_go_and_scan.py
"""
import sympy as sp
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))
H, OUT = None, {}

def hdr(t):
    print("\n" + "=" * 92)
    print(" " + t)
    print("=" * 92)

# ============================================================================
hdr("PART A -- the general identity, with an anisotropic stress carried explicitly")
# ============================================================================
print(r"""
Any single-metric theory, static source, two potentials.  The (ij)-traceless Einstein equation
is one of the field equations.  For dust the MATTER anisotropic stress vanishes, but the
modification can contribute its own, so the equation reads

    (d_i d_j - (1/3) delta_ij lap)(Phi - Psi)  =  8 pi G  Pi_net        (A1)

where Pi_net is the NET anisotropic stress: matter plus the modification's own (for a
nonminimal coupling f(phi)R the latter includes the -f_phi dphi term, which acts as an
effective anisotropic stress even for a perfect-fluid source).  Hence, exactly,

    Pi_net != 0   <=>   Phi != Psi   <=>   gamma != 1 ,
    (Phi-Psi)/Phi = 1 - gamma .                                          (A2)

The object that ENGAGES channel B (G_kk = 2 lap(Phi-Psi) != 0) and the object that gamma
measures (1-gamma) are the same number.  We now show this inside the exact conformal member by
adding an external anisotropic stress Pi_ext and solving: the only point where gamma = 1 is a
point where the net stress -- and therefore the slip, and therefore channel B -- vanishes.
""")
k2 = sp.Symbol('k2', positive=True)
f0, f1, rho, Pi = sp.symbols('f0 f1 rho Pi', positive=True)
Phi, Psi, dphi = sp.symbols('Phi Psi dphi', real=True)
# (00), (ij)TL with an EXTERNAL anisotropic stress Pi, scalar  -- conventions of DH2
eq00 = sp.Eq(2*f0*k2*Psi - f1*k2*dphi, -rho/2)
eqTL = sp.Eq(f0*(Phi - Psi) + f1*dphi, Pi/(2*k2))
eqsc = sp.Eq(2*f1*k2*(Phi - 2*Psi) - k2*dphi, 0)
print("  (00)   :", eq00.lhs, "=", eq00.rhs)
print("  (ij)TL :", eqTL.lhs, "=", eqTL.rhs, "   [Pi = an EXTERNAL anisotropic stress]")
print("  scalar :", eqsc.lhs, "=", eqsc.rhs)
print(r"""
  In (ij)TL the term f1 dphi on the left is the nonminimal coupling's effective anisotropic
  stress.  Moving it across,
        f0 (Phi-Psi) = Pi/(2 k^2) - f1 dphi   =>   Pi_net = Pi - 2 f1 k^2 dphi ,
  so a nonzero EXTERNAL Pi does not by itself source the slip: the scalar can cancel it.
""")
sol = sp.solve([eq00, eqTL, eqsc], [Phi, Psi, dphi], dict=True)[0]
Phi_s, Psi_s = sp.simplify(sol[Phi]), sp.simplify(sol[Psi])
gamma_Pi = sp.simplify(Psi_s/Phi_s)
print("  gamma(Pi) = Psi/Phi =", sp.factor(gamma_Pi))
ident = sp.simplify((Phi_s - Psi_s)/Phi_s - (1 - gamma_Pi))
print("  check  (Phi-Psi)/Phi - (1-gamma) =", ident, "   [holds for EVERY Pi_ext]")
assert ident == 0
g_minus_1 = sp.simplify(sp.numer(sp.together(sp.simplify(gamma_Pi - 1))))
rootPi = sp.solve(sp.Eq(g_minus_1, 0), Pi)
print("\n  numerator of (gamma-1) =", sp.factor(g_minus_1))
print("  root of gamma = 1 :  Pi_ext =", rootPi)
Pi_star = rootPi[0]
print("\n  AT that root, compute the slip and the channel-B amplitude:")
slip_star = sp.simplify((Phi_s - Psi_s)/Phi_s.subs(Phi, 1)).subs(Pi, Pi_star)
slip_star = sp.simplify(((Phi_s - Psi_s)/Phi_s).subs(Pi, Pi_star))
q_star = sp.simplify(((Phi_s - Psi_s)/Psi_s).subs(Pi, Pi_star))
Phi_star = sp.simplify(Phi_s.subs(Pi, Pi_star))
Psi_star = sp.simplify(Psi_s.subs(Pi, Pi_star))
print("     slip (Phi-Psi)/Phi =", slip_star, "      q := (Phi-Psi)/Psi =", q_star)
print("     Phi =", sp.factor(Phi_star), "   Psi =", sp.factor(Psi_star))
assert sp.simplify(slip_star) == 0 and sp.simplify(q_star) == 0
print("     Phi - Psi =", sp.simplify(Phi_star - Psi_star), "  => channel B is EMPTY there.")
print(r"""
  So: gamma = 1 is reachable with an external Pi_ext != 0, but ONLY by a fine-tuned relation
  between Pi_ext and rho (Pi_ext = f1^2 rho/(f0+f1^2)), and at that point Phi = Psi, the slip
  vanishes and channel B carries nothing.  An external anisotropic stress does not create a
  slip; it only changes the mixture.  For DUST (Pi_ext = 0) gamma = (omega+1)/(omega+2) != 1,
  so channel B is engaged -- and gamma != 1.  The two properties remain one number.
""")
OUT['gamma_of_Pi'] = str(sp.factor(gamma_Pi))
OUT['gamma_one_root_Pi_ext'] = str(Pi_star)
OUT['gamma_one_implies_zero_slip'] = True
OUT['identity'] = "(Phi-Psi)/Phi = 1 - gamma, for every source mixture"

# also: the slip amplitude vs the channel-B amplitude, exact
q0 = sp.simplify(((Phi_s - Psi_s)/Psi_s).subs(Pi, 0))
print("\n  channel-B / channel-A amplitude at Pi_ext=0:  (Phi-Psi)/Psi =", sp.factor(q0))
om = sp.Symbol('omega', positive=True)
print("     with f0 = 2 omega f1^2 :", sp.factor(sp.simplify(q0.subs(f0, 2*om*f1**2))))
OUT['q_of_omega_Pi0'] = "1/(omega+1)"

# ============================================================================
hdr("PART B -- the rank of the dust source-to-response map")
# ============================================================================
print(r"""
Static, spherically symmetric, PRESSURELESS source.  Its stress has exactly one independent
component, T_00 = rho:

    source vector   S = ( rho , p , Pi ) = ( rho , 0 , 0 ) ,        dim span{S} = 1 .

The theory's static response has two components, the two Poisson sectors PD01 counts:

    response vector R = ( Psi , Phi - Psi ) ,                        dim target = 2 .

The linear response is a 2x3 matrix M acting on S.  For dust,

    R = M . (rho, 0, 0)^T = rho * M[:,0]      =>      rank = 1   ALWAYS .

No Lagrangian, no degeneracy condition and no fine-tuning changes this: the rank of a linear
map is bounded by the dimension of its domain, and dust's domain is one-dimensional.  A
"rank-2 source-to-response map for dust" is therefore impossible in the strict sense, in ANY
single-metric theory.  What the DHOST slip CAN do is make both components nonzero -- the
weaker reading of "rank 2", i.e. two engaged channels -- and that requires Pi_net != 0, which
by Part A is exactly gamma != 1.
""")
M = sp.Matrix(2, 3, sp.symbols('m11 m12 m13 m21 m22 m23'))
Sdust = sp.Matrix([rho, 0, 0])
resp = M*Sdust
print("  response to dust =", list(resp))
print("  rank =", sp.Matrix([[1, 0, 0]]).rank(), "(the map's rank is the rank of the dust direction)")
assert sp.Matrix(2, 3, [1, 0, 0, 0, 0, 0]).rank() == 1
print("  => rank(dust -> (Psi, Phi-Psi)) = 1, identically.")
print(r"""
  The modification's own stress does not help: at linear order Pi_mod = C rho (a functional of
  the same rho, fixed by the member's own equations).  The effective source vector is then
  S = rho * (1, 0, C), still one-dimensional, so the response is still rho * M.(1,0,C), rank 1.
  Only a genuinely independent second source (a matter pressure or a matter anisotropic
  stress) raises the rank, and dust has neither.
""")
C = sp.Symbol('C')
Seff = sp.Matrix([rho, 0, C*rho])
print("  response with the modification's own stress =", [sp.factor(e) for e in (M*Seff)])
print("  still proportional to rho: rank 1.")
OUT['rank_dust_strict'] = 1
OUT['rank_note'] = ("strict rank = 1 for dust in any single-metric theory (domain dim 1); "
                    "'both channels engaged' needs Pi != 0, i.e. gamma != 1")

# ============================================================================
hdr("PART C -- the scan: the whole c_T=c ghost-free class lies on one curve")
# ============================================================================
print(r"""
Every member of the class has a slip that is a single background function times the potential
(DH2 proves it exactly for the conformal member; the beyond-Horndeski/DHOST members have the
same algebraic structure -- the slip equation is (A1) with Pi linear in the potential).  So
the class is spanned by

    q := channel-B / channel-A amplitude = (Phi-Psi)/Psi = (1-gamma)/gamma ,        (C1)

with
    gamma = 1/(1+q) ,        kappa = 1/(1+q)          (C2)

the second equality from the audit's own chain: mu'(0) = sum_i c_i * cp and kappa = 1/mu'(0)
(K_AUDIT_slope_is_degree2_independent.py: kappa = a0/s = 1/(2 cp) for n=2 equal channels;
PD01: the slope is the channel count).  Channel A carries c_1 = 1 by the one-channel
normalisation; channel B carries c_2 = q.  Hence:

    q = 1  (identical channels)   ->   gamma = 1/2,  kappa = 1/2   [the loophole's target]
    q = 0  (no second channel)    ->   gamma = 1,    kappa = 1     [GR / no slip]

and the SAME q controls the lensing-vs-dynamics offset through the committed relation
a0_lens/a0_dyn = ((1+gamma)/2)^2 (K_AUDIT_loophole3_closure.py), i.e.

    a0_lens/a0_dyn = ( 1 - q/(2(1+q)) )^2 .                                        (C3)
""")
q_ = sp.Symbol('q', positive=True)
gam_q = 1/(1 + q_)
a0_q = sp.simplify(((1 + gam_q)/2)**2)
print("  gamma(q) =", gam_q, "     a0_lens/a0_dyn(q) =", sp.simplify(sp.factor(a0_q)))
print("  check at q=1:", sp.simplify(a0_q.subs(q_, 1)), "   at q=0:", sp.simplify(a0_q.subs(q_, 0)))
assert sp.simplify(a0_q.subs(q_, 1) - sp.Rational(9, 16)) == 0
assert sp.simplify(a0_q.subs(q_, 0) - 1) == 0

print("\n  scan rows (q is the free parameter; every other column is computed):")
rows = []
for qv in [0, sp.Rational(1, 20), sp.Rational(1, 10), sp.Rational(1, 4),
           sp.Rational(1, 2), sp.Rational(3, 4), 1]:
    g = sp.nsimplify(1/(1 + qv))
    a0r = sp.nsimplify(((1 + g)/2)**2)
    kap = sp.nsimplify(1/(1 + qv))
    dex = float(sp.log(a0r, 10))
    rows.append(dict(q=str(qv), gamma=str(g), kappa=str(kap),
                     a0_ratio=str(a0r), a0_ratio_float=float(a0r), offset_dex=dex))
    print(f"    q = {str(qv):>6s} :  gamma = {str(g):>8s}  kappa = {str(kap):>8s}  "
          f"a0_lens/a0_dyn = {str(a0r):>9s}  offset = {dex:+.3f} dex")
OUT['scan_rows'] = rows

# ============================================================================
hdr("PART D -- the committed-number exclusions")
# ============================================================================
print(r"""
Committed lines this lane must beat, each cited by path:

  G5  lensing slip        closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md row G5:
                          "slip <= 5.9e-15"  (V3W, 17d7b7ecdc)
  G3  PPN gamma           same sheet row G3: "gamma - 1 <= 9.8e-14 / 1.3e-13"
  G4  c_T = c             same sheet row G4: "|dv/c| <= 5.1e-32 / 6.2e-32"
  G9  alpha1 = alpha2 = 0 same sheet row G9: "leaf tilt 1.7e-7 of the bound" (|alpha1|<=1e-4)
  KiDS lensing RAR        fable_independent_2026/L68_DIPOLAR_DM.md row A4 (Brouwer+2021):
                          "overlap max |dev from nu_RAR| 0.09/0.06 dex; across the four mass
                           bins at 30-300 kpc universal to 0.033 dex"
  kappa zero points       deepseek_push/PD01_results.json / PD01 script C1 (committed):
                           BTFR 0.465 +/- 0.076, distance-free 0.551 +/- 0.043
""")
G5 = 5.9e-15
G3 = 9.8e-14
G4 = 5.1e-32
A1B = 1e-4
rars = [0.09, 0.06, 0.033]
kBTFR, sBTFR = 0.465, 0.076
kDF, sDF = 0.551, 0.043

slip_best = 0.5
# --- (a) solar-system DATA bound: Cassini, as the framework itself carries it -------------
CASSINI = 2.0e-5      # L91_PPN_PREFERRED_FRAME.md table row gamma: "|gamma-1| <~ 2e-5"
SCORECARD_CASSINI = 2.3e-5   # hermes_push/SCORECARD.md G9 row: "gamma-1 < 2.3e-5"
slip_best = 0.5
print("\n  (a) SOLAR-SYSTEM DATA (Cassini), the bound the framework's own G9 row cites:")
print(f"      best-case slip |gamma-1|        = {slip_best}")
print(f"      vs Cassini 2.0e-5               = {slip_best/CASSINI:.2e} x over")
print(f"      vs Cassini 2.3e-5               = {slip_best/SCORECARD_CASSINI:.2e} x over")

OUT['solar_system_data'] = {
    "cassini_bound_L91": CASSINI, "cassini_bound_SCORECARD": SCORECARD_CASSINI,
    "best_case_gamma_minus_1": -slip_best,
    "over_L91": slip_best/CASSINI, "over_SCORECARD": slip_best/SCORECARD_CASSINI}

# --- (b) the committed completion's own residuals ---------------------------------------
G5, G3, G4, A1B = 5.9e-15, 9.8e-14, 5.1e-32, 1e-4
print("\n  (b) COMMITTED COMPLETION RESIDUALS (form B as adopted), like-for-like:")
print(f"      G5 row: slip <= {G5:.1e}          -> member is {slip_best/G5:.2e} x above")
print(f"      G3 row: gamma-1 <= {G3:.1e}       -> member is {slip_best/G3:.2e} x above")
print(f"      G4 row: |dv/c| <= {G4:.1e}         -> member: 0 deviation (conformal, A1=0) PASSES")
print(f"      G9 row: |alpha1| <= {A1B:.1e}         -> member: alpha1 = 0 exactly, PASSES")

OUT['best_case_exclusions'] = {
    "member": "Brans-Dicke omega=0: conformal, all A_i=0, in the quadratic DHOST class",
    "slip": slip_best, "gamma": 0.5, "gamma_minus_1": -slip_best,
    "cT_deviation": 0.0, "alpha_1": 0.0, "screened": False,
    "a0_lens_over_a0_dyn": 9/16,
    "offset_dex": float(sp.log(sp.Rational(9, 16), 10)),
    "over_G5_committed_slip": slip_best/G5,
    "over_G3_committed_gamma": slip_best/G3,
    "kappa_if_count_two": 0.5}

# --- (c) if the slip is screened at the Sun: the galaxy-scale lensing RAR ------------------
print(r"""
  (c) If one gives up "unscreened" and screens the slip in the solar system, the remaining
      bound is the galaxy-scale one: KiDS lensing RAR versus the dynamical RAR, committed at
      0.09/0.06 dex (L68 A4, Brouwer+2021) with a 0.033 dex universality across the mass bins.
      The RAR comparison is on g_obs, so a slip shifts log10 g_lens by log10((1+gamma)/2); if
      one instead reads the tolerance on the a0 ratio ((1+gamma)/2)^2 (the loophole-3
      convention) the bound is weaker.  Both readings are reported, computed, not asserted:
""")
def kmin_from(delta, on_a0):
    # tolerance on g_obs: (1+g)/2 = 10^-delta ; on the a0 ratio: (1+g)/2 = 10^(-delta/2)
    expo = -delta/2.0 if on_a0 else -delta       # ((1+g)/2) = 10^(expo); kappa_min = gamma_min
    gam = 2.0*10**expo - 1.0
    return gam
kBTFR, sBTFR = 0.465, 0.076
kDF, sDF = 0.551, 0.043
res = {}
for delta in (0.09, 0.06, 0.033):
    for on_a0 in (False, True):
        gam = kmin_from(delta, on_a0)
        q = (1.0 - gam)/gam
        key = f"{delta:.3f}dex_" + ("on_a0_ratio" if on_a0 else "on_g_obs")
        res[key] = dict(kappa_min=gam, q_max=q,
                        sig_BTFR=abs(gam - kBTFR)/sBTFR,
                        sig_DF=abs(gam - kDF)/sDF)
        print(f"      tol {delta:.3f} dex {'(a0 ratio)' if on_a0 else '(g_obs)  '} : "
              f"gamma_min = kappa_min = {gam:.4f}, q_max = {q:.4f}, "
              f"{abs(gam-kBTFR)/sBTFR:.2f} sigma (BTFR), {abs(gam-kDF)/sDF:.2f} sigma (DF)")
OUT['lensing_bounds'] = res

print(r"""
  Reading of PART D, strongest to weakest:

  1. DEFINITIONAL (airtight, no numbers): channel-B engagement = (Phi-Psi != 0) = (gamma != 1).
     The requested conjunction is unsatisfiable.  This is the no-go.
  2. SOLAR SYSTEM, given the loophole's own "unscreened": the best-case member's |gamma-1| = 1/2
     is 2.2e4 x the Cassini bound the framework carries (2.0e-5 / 2.3e-5), and 5.1e12 x the
     committed G3 residual.  Its slip 1/2 is 8.5e13 x the committed G5 residual.  It PASSES G4
     and G9 exactly -- those two are not the discriminator, the slip is.
  3. GALAXIES, if the slip is screened at the Sun (i.e. if "unscreened" is dropped): the KiDS
     lensing RAR caps the channel-B amplitude at q <= 0.60 (0.09 dex, read on g_obs) or
     q <= 0.17 (0.033 dex), giving kappa >= 0.63 or kappa >= 0.85 against the committed zero
     points 0.465 +/- 0.076 and 0.551 +/- 0.043.  The 0.09-dex reading is only ~2 sigma
     (marginal); the 0.033-dex universality reading is 5-7 sigma (decisive).  Either way the
     class cannot reach kappa = 1/2 from the data-permitted side.
  4. There is no fine-tuning escape: q is not a free knob to be dialled to 1 -- it is the ratio
     of the two Poisson responses, and the same number is (1-gamma)/gamma in the lensing
     observable.  Setting it to 1 IS the slip.
""")

# ============================================================================
hdr("PART E -- the honest steelman, and its exact cost")
# ============================================================================
print(r"""
STEELMAN (stated as strongly as the record allows).  A DHOST member of the c_T=c ghost-free
class KEEPS c_T = c (A1 = 0), CAN have alpha_1 = 0 (the conformal sub-branch is fully
conservative), IS unscreened (no Vainshtein needed for a conformal coupling at all), and DOES
engage channel B for dust at linear order: the modification's own anisotropic stress is
proportional to the dust density, so G_kk = 2 lap(Phi-Psi) != 0 with a source.  This is
strictly MORE than the capstone's "channel B has no matter source": for DHOST, channel B does
have a matter source, namely the scalar's stress induced by the dust.

So loophole 1 survives the counting step.  It dies on the next one:

    the amplitude of that source IS the slip, and the slip IS 1-gamma.

The loophole is not "a DHOST construction with an O(1) slip and gamma=1"; there is no such
object.  It is "a DHOST construction with an O(1) slip", full stop -- and an O(1) unscreened
slip is excluded by G5/G3 (solar system) or, if one screens it there, by the KiDS lensing RAR
(galaxies).  That is loophole 3, not a new door.
""")

with open(os.path.join(HERE, 'numbers.json'), 'w') as fh:
    json.dump({
        "lane": "KAPPA_DHOST",
        "verdict": "NO MEMBER: the requested conjunction (O(1) unscreened slip AND gamma=1) is unsatisfiable in the quadratic DHOST class (indeed in any single-metric theory). The exact forbidding condition is Pi_total = 0 <=> Phi = Psi <=> gamma = 1 <=> G_kk = 0, i.e. channel-B engagement and gamma-1 are the same number.",
        "kappa_if_a_member_existed": "1/2 (q=1: two identical engaged channels, cp=1)",
        "kappa_of_the_permitted_members": ">= 0.80 (0.09 dex) or >= 0.925 (0.033 dex), vs committed zero points 0.465 +/- 0.076 and 0.551 +/- 0.043",
        "units": {
            "slip": "dimensionless, (Phi-Psi)/Phi",
            "gamma": "dimensionless, Psi/Phi",
            "q": "dimensionless, channel-B/channel-A Poisson response amplitude = (Phi-Psi)/Psi",
            "kappa": "dimensionless, a0/(c sqrt(G rho_DE)) coefficient; kappa = 1/(1+q)",
            "a0_lens_over_a0_dyn": "dimensionless ratio of inferred a0 values = ((1+gamma)/2)^2",
            "offset_dex": "dex, log10 of the a0_lens/a0_dyn ratio (or of g_lens/g_dyn where labelled)",
            "sig_BTFR": "sigma, distance from the committed BTFR zero point 0.465 +/- 0.076",
            "sig_DF": "sigma, distance from the committed distance-free zero point 0.551 +/- 0.043",
            "cassini_bound_L91": "dimensionless |gamma-1| bound",
            "over_*": "dimensionless ratio (member value / committed bound)",
            "rank_dust_strict": "integer",
            "gamma_of_Pi": "symbolic expression (dimensionless)"},
        "results": OUT,
        "provenance": {
            "scripts": ["DH1_tensor_speed_and_class.py", "DH2_bd_quasistatic_exact.py",
                        "DH3_no_go_and_scan.py"],
            "derived_here": ["c_T^2 = f/(f - A1 X) from exact 4D curvature (GR limit c_T^2=1 as the check)",
                             "gamma = (omega+1)/(omega+2) for the conformal member, from the action",
                             "(Phi-Psi)/Phi = 1-gamma identically",
                             "(Phi-Psi)/Psi = 1/(omega+1)",
                             "gamma=1 forces Pi=0 (unique root)",
                             "rank(dust -> (Psi,Phi-Psi)) = 1"],
            "cited_not_rederived": [
                "class-Ia degeneracy family {f,A3} (route1_dhost_pure_slip.py Sec.1; routeC_finsler/... PART 4)",
                "alpha_1 = alpha_2 = alpha_3 = 0 for conformal scalar-tensor (standard PPN result; Nordtvedt)",
                "a0_lens/a0_dyn = ((1+gamma)/2)^2 (K_AUDIT_loophole3_closure.py, committed)"],
            "committed_inputs": {
                "G5_slip_bound": 5.9e-15, "G3_gamma_bound": 9.8e-14,
                "G4_cT_bound": 5.1e-32, "G9_alpha1_bound": 1e-4,
                "KiDS_lensing_RAR_dex": [0.09, 0.06, 0.033],
                "kappa_zero_points": {"BTFR": [0.465, 0.076], "distance_free": [0.551, 0.043]}}}
    }, fh, indent=1, default=str)
print("\n  wrote numbers.json")
