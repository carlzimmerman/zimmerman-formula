#!/usr/bin/env python3
"""
KAPPA_DHOST / DH2 -- the exact quasi-static response of the conformal member, from the action.

The DHOST class contains, at A1=..=A5=0, every conformal scalar-tensor.  This script solves
the member EXACTLY from the action

    S = int d^4x sqrt(-g) [ f(phi) R - (1/2)(d phi)^2 ] + S_m[g, psi] ,     f(phi) = f0 + f1 dphi

around a constant background phi0, for a STATIC, PRESSURELESS (dust) source, in the
quasi-static limit.  Nothing is quoted: the three linearized equations are built from the
linearized Einstein tensor in Fourier space, and the 3x3 system is solved symbolically.

Equations (Newtonian gauge, static, k^2-leading):
   (00)         2 f0 k^2 Psi  -  f1 k^2 dphi            = -rho/2
   (ij,TL)      f0 (Phi - Psi)  +  f1 dphi               = 0
   (scalar)     f1 R^(1)  +  k^2 dphi                    = 0 ,   R^(1) = 2 k^2 (Phi - 2 Psi)

Outputs, all exact:
   gamma := Psi/Phi = (omega+1)/(omega+2) ,     omega := f0/(2 f1^2)
   slip  := (Phi-Psi)/Phi = 1/(omega+2) = 1 - gamma
   channel-B / channel-A amplitude = (Phi-Psi)/Psi = 1/(omega+1) = (1-gamma)/gamma
   the identical-channel member (channel-B amplitude = channel-A amplitude) is omega = 0,
   i.e. gamma = 1/2, and it is the tightest case for the loophole.

These are the standard Brans-Dicke PPN values (gamma_BD = (1+omega)/(2+omega), and
G_eff = G(4+2omega)/(3+2omega) reproduces the amplitude below), so the derivation is
cross-checked against a known limit.

Run: python3 deepseek_push/AGENTS_2026_12_09/KAPPA_DHOST/DH2_bd_quasistatic_exact.py
"""
import sympy as sp
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = {}

def H(t):
    print("\n" + "=" * 92)
    print(" " + t)
    print("=" * 92)

# ============================================================================
H("PART 1 -- the linearized Einstein tensor of the two-potential static metric, verified")
# ============================================================================
print(r"""
ds^2 = -(1+2 Phi) dt^2 + (1-2 Psi) dx^2 ,   static, Fourier k_mu = (0, k_i).

h_00 = -2 Phi ,  h_ij = -2 Psi delta_ij ,  h = eta^{mu nu} h_mu nu = 2 Phi - 6 Psi .

R^(1)_mu nu = (1/2)( d_r d_m h^r_nu + d_r d_n h^r_mu - box h_mu nu - d_m d_n h )
            -> (1/2)( -k_r k_m h^r_nu - k_r k_n h^r_mu + k^2 h_mu nu + k_m k_n h )
""")
k1, k2, k3 = sp.symbols('k1 k2 k3', real=True)
kv = sp.Matrix([k1, k2, k3])
k2sq = kv.dot(kv)
Phi, Psi, dphi = sp.symbols('Phi Psi dphi', real=True)
km = [sp.S.Zero, k1, k2, k3]                     # k_mu
h = sp.Matrix(4, 4, lambda i, j: 0)
h[0, 0] = -2*Phi
for i in (1, 2, 3):
    h[i, i] = -2*Psi
eta = sp.diag(-1, 1, 1, 1)
hup = eta*h*eta                                   # h^mu_nu
htr = sp.simplify((eta*h).trace())
print("  h = eta^{mu nu} h_mu nu =", htr)
assert sp.simplify(htr - (2*Phi - 6*Psi)) == 0

def R1(m, n):
    s = sp.S.Zero
    for r in range(4):
        s += -km[r]*km[m]*hup[r, n] - km[r]*km[n]*hup[r, m]
    s += k2sq*h[m, n] + km[m]*km[n]*htr
    return sp.expand(sp.simplify(s/2))

R = sp.Matrix(4, 4, lambda m, n: R1(m, n))
Rsc = sp.expand(sum(eta[i, j]*R[i, j] for i in range(4) for j in range(4)))
G = sp.Matrix(4, 4, lambda m, n: sp.expand(R[m, n] - sp.Rational(1, 2)*eta[m, n]*Rsc))
print("\n  R^(1)_00 =", sp.simplify(R[0, 0]))
print("  G^(1)_00 =", sp.simplify(G[0, 0]))
print("  G^(1)_ij =", sp.simplify(G[1, 1]), " (diagonal i=j piece; off-diagonal holds k_i k_j)")
print("  R^(1)    =", sp.simplify(Rsc))
# checks
G00_closed = -2*k2sq*Psi
R_closed = 2*k2sq*(Phi - 2*Psi)
assert sp.simplify(G[0, 0] - G00_closed) == 0
assert sp.simplify(Rsc - R_closed) == 0
print("\n  check G^(1)_00 = -2 k^2 Psi        :", sp.simplify(G[0, 0] + 2*k2sq*Psi) == 0)
print("  check R^(1)    = 2 k^2 (Phi-2Psi)  :", sp.simplify(Rsc - 2*k2sq*(Phi - 2*Psi)) == 0)
OUT['G00_in_k_space'] = "-2 k^2 Psi"
OUT['R1_in_k_space'] = "2 k^2 (Phi - 2 Psi)"

# traceless (ij) part of G and of the f1 term
TL_G = sp.expand(G[1, 1] - sp.Rational(1, 3)*(G[1, 1] + G[2, 2] + G[3, 3]))
print("\n  (ij)-traceless part of G^(1)_ij (i=j=1) =", sp.simplify(TL_G),
      "   [i.e. (k_i k_j - delta_ij k^2/3)(Phi-Psi)]")
assert sp.simplify(TL_G - (k1**2 - k2sq*sp.Rational(1, 3))*(Phi - Psi)) == 0

# ============================================================================
H("PART 2 -- the three linearized equations of the conformal member")
# ============================================================================
print(r"""
Varying S = int sqrt(-g)[ f(phi) R - (1/2)(d phi)^2 ] + S_m :

  delta g :  f G_mu nu + (g_mu nu box - nabla_mu nabla_nu) f  =  (1/2) T_mu nu
             + (1/2)[ d_mu phi d_nu phi - (1/2) g_mu nu (d phi)^2 ] ,
             and the scalar's stress is O(perturbation^2) about a constant background,
             so at linear order only the f-coupling survives:
                 f0 G^(1)_mu nu + f1 (eta_mu nu box - d_mu d_nu) dphi = (1/2) T_mu nu
  delta phi: f_phi R + box(phi) = 0     ->     f1 R^(1) + box dphi = 0 .

Static, k^2-leading ("quasi-static": only k^2 terms kept, time derivatives dropped):
  (00)      2 f0 k^2 Psi - f1 k^2 dphi = -rho/2          [T_00 = rho, 1/2 rho on the RHS]
  (ij) TL   f0 (Phi - Psi) + f1 dphi  = 0                [T_ij^TL = 0 for dust]
  scalar    f1 * 2 k^2 (Phi - 2 Psi) - k^2 dphi = 0        [box dphi = -k^2 dphi]
""")
f0, f1, rho = sp.symbols('f0 f1 rho', positive=True)
eq00 = sp.Eq(2*f0*k2sq*Psi - f1*k2sq*dphi, -rho/2)
eqTL = sp.Eq(f0*(Phi - Psi) + f1*dphi, 0)
eqsc = sp.Eq(2*f1*k2sq*(Phi - 2*Psi) - k2sq*dphi, 0)
for e, lbl in ((eq00, '(00)'), (eqTL, '(ij)TL'), (eqsc, 'scalar')):
    print(f"  {lbl:8s}:  {e.lhs} = {e.rhs}")

sol = sp.solve([eq00, eqTL, eqsc], [Phi, Psi, dphi], dict=True)[0]
Phi_s = sp.simplify(sol[Phi])
Psi_s = sp.simplify(sol[Psi])
dphi_s = sp.simplify(sol[dphi])
print("\n  solution (sourced by rho):")
print("     Phi  =", sp.simplify(sp.factor(Phi_s)))
print("     Psi  =", sp.simplify(sp.factor(Psi_s)))
print("     dphi =", sp.simplify(sp.factor(dphi_s)))

gamma = sp.simplify(Psi_s/Phi_s)
print("\n  gamma := Psi/Phi =", sp.factor(gamma))

# express in omega
om = sp.Symbol('omega', real=True, positive=True)
f0_of = 2*om*f1**2                       # omega := f0/(2 f1^2)  =>  f0 = 2 omega f1^2
gamma_om = sp.simplify(gamma.subs(f0, f0_of))
print("  with omega := f0/(2 f1^2) :  gamma =", sp.factor(gamma_om))
assert sp.simplify(gamma_om - (om + 1)/(om + 2)) == 0
print("  check  gamma = (omega+1)/(omega+2)  [the Brans-Dicke PPN value] :", True)
OUT['gamma_omega'] = "(omega+1)/(omega+2)"

# ============================================================================
H("PART 3 -- the slip identity, exact")
# ============================================================================
slip = sp.simplify((Phi_s - Psi_s)/Phi_s)
slip_om = sp.simplify(slip.subs(f0, f0_of))
print("  slip := (Phi-Psi)/Phi =", sp.factor(slip_om))
print("  1 - gamma             =", sp.factor(sp.simplify(1 - gamma_om)))
ident = sp.simplify(slip_om - (1 - gamma_om))
print("\n  check   slip - (1 - gamma) =", ident)
assert ident == 0
print("  =>  (Phi-Psi)/Phi  ==  1 - gamma   IDENTICALLY.  Not a tuning: an algebraic identity.")
OUT['slip_identity'] = "(Phi-Psi)/Phi = 1 - gamma"

# channel amplitude ratio: channel A loads Psi, channel B loads (Phi-Psi)
ratio = sp.simplify((Phi_s - Psi_s)/Psi_s)
ratio_om = sp.simplify(ratio.subs(f0, f0_of))
print("\n  channel-B / channel-A amplitude  := (Phi-Psi)/Psi =", sp.factor(ratio_om))
print("     = 1/(omega+1) = (1-gamma)/gamma :",
      sp.simplify(ratio_om - (1 - gamma_om)/gamma_om) == 0)
assert sp.simplify(ratio_om - 1/(om + 1)) == 0
print("  => equal channel amplitudes (the OR-composition's 'n identical channels') require")
print("     omega = 0, i.e. gamma = 1/2.  That is the loophole's tightest member.")
OUT['channel_ratio'] = "(Phi-Psi)/Psi = 1/(omega+1)"

# overall amplitude, cross-checked against Brans-Dicke G_eff
Psi_amp = sp.simplify(Psi_s/(-rho/(4*f0*k2sq)))       # Psi / (the GR value with f=f0)
print("\n  amplitude check:  Psi / [-rho/(4 f0 k^2)] =", sp.factor(sp.simplify(Psi_amp.subs(f0, f0_of))))
print("     Brans-Dicke: -k^2 Psi = 4 pi G_eff rho gamma, G_eff = G(4+2w)/(3+2w), gamma=(1+w)/(2+w)")
gef = (4 + 2*om)/(3 + 2*om)
pred = sp.simplify(gef*(om + 1)/(om + 2))
print("     predicted amplitude factor = G_eff*gamma/G =", sp.factor(pred))
got = sp.simplify(-4*f0*Psi_s*k2sq/rho)   # Psi/Psi_GR  (f0 general)
print("     computed   Psi/Psi_GR = -4 f0 k^2 Psi/rho =", sp.factor(sp.simplify(got.subs({f1: 1/sp.sqrt(2*om), f0: 1}))))
assert sp.simplify(got.subs({f1: 1/sp.sqrt(2*om), f0: 1}) - pred.subs(om, om)) == 0
print("     MATCH: the amplitude is the standard Brans-Dicke one (independent cross-check).")
OUT['amplitude_matches_BD_Geff'] = True

# ============================================================================
H("PART 4 -- the members, their numbers, and which condition each fails")
# ============================================================================
print(r"""
Scan of the conformal branch (all A_i = 0, f(phi) free) -- this is a one-parameter family
(omega), and every quantity below is a function of that one parameter:

   gamma      = (omega+1)/(omega+2)
   slip       = 1/(omega+2) = 1-gamma
   chB/chA    = 1/(omega+1)
   a0_lens/a0_dyn = ((1+gamma)/2)^2       [K_AUDIT_loophole3_closure.py, committed]

Requirements the loophole needs:
   (i)  c_T = c            : AUTOMATIC for every conformal member (DH1: A1 = 0).
   (ii) alpha_1 = 0        : AUTOMATIC (conformal scalar-tensor is fully conservative:
                             alpha_1 = alpha_2 = alpha_3 = 0; standard result).
   (iii) unscreened        : AUTOMATIC (no Vainshtein/kinetic screening in f(phi)R at all).
   (iv) O(1) slip          : |1-gamma| = O(1)      <->  omega = O(1).
   (v)  gamma = 1          : omega -> infinity     <->  slip -> 0.
   (vi) chB/chA = 1        : omega = 0  =>  gamma = 1/2.
""")
rows = []
for omv in [0, sp.Rational(1, 2), 1, 2, sp.Rational(1, 10), 10, 100]:
    g = sp.nsimplify((omv + 1)/(omv + 2))
    s = sp.simplify(1/(omv + 2))
    cr = sp.simplify(1/(omv + 1))
    a0r = sp.simplify(((1 + g)/2)**2)
    rows.append((omv, g, s, cr, a0r))
    print(f"   omega = {str(omv):>5s} :  gamma = {str(g):>9s}   slip = {str(s):>9s}   "
          f"chB/chA = {str(cr):>9s}   a0_lens/a0_dyn = {str(a0r):>10s}")
OUT['scan_rows'] = [{"omega": str(r[0]), "gamma": str(r[1]), "slip": str(r[2]),
                     "chB_over_chA": str(r[3]), "a0_lens_over_a0_dyn": str(r[4])} for r in rows]

# the best-case member omega = 0
g0 = sp.Rational(1, 2)
slip0 = sp.Rational(1, 2)
a0r0 = sp.simplify(((1 + g0)/2)**2)
log10a0 = sp.log(a0r0, 10)
print("\n  BEST CASE (omega = 0, the identical-channel member):")
print("     gamma = 1/2 ; slip = (Phi-Psi)/Phi = 1/2 ; chB/chA = 1 (exactly 'two identical channels')")
print("     lensing potential (Phi+Psi)/2 = (3/4) Phi  ->  a0_lens/a0_dyn = (3/4)^2 =", a0r0)
print("     log10(a0_lens/a0_dyn) =", sp.nsimplify(log10a0), "=", float(log10a0), "dex")
OUT['best_case'] = {
    "member": "Brans-Dicke omega=0 (conformal, all A_i=0, in the quadratic DHOST class)",
    "gamma": "1/2", "slip_over_Phi": "1/2", "channel_ratio": "1",
    "a0_lens_over_a0_dyn": "9/16", "a0_lens_over_a0_dyn_float": float(a0r0),
    "log10_offset_dex": float(log10a0),
    "c_T": "c (A1=0)", "alpha_1": "0 (conformal scalar-tensor)", "screened": False}

# ============================================================================
H("PART 5 -- the two limits, stated as the no-go's exact content")
# ============================================================================
print(r"""
  omega -> infinity  (i.e. f_phi -> 0, pure GR + a decoupled scalar):
       gamma -> 1,  slip -> 0,  chB/chA -> 0.
       The second channel is EMPTY.  Count = 1.  kappa = 1/(1*cp) = 1.

  omega = 0  (the tightest loophole member):
       gamma = 1/2,  slip = 1/2,  chB/chA = 1.
       Count = 2, and kappa = 1/(2*cp) = 1/2.
       But the lensing and dynamical a0 differ by the factor 9/16 (-0.25 dex), and the
       slip is 1/2.

There is no member in between with both.  The interpolation is one-dimensional and both
properties are monotone functions of the same parameter omega:

     chB/chA = 1/(omega+1) = (1-gamma)/gamma = slip/gamma .

So 'channel B engaged at full strength' and 'gamma = 1' sit at opposite ends of the same
interval.  This is the exact condition that forbids the loophole member:

     channel-B amplitude  =  |1 - gamma| * (Phi/channel-A normalisation) ,
     gamma = 1            =>  channel-B amplitude = 0 .

DH3 turns this into the general statement (any single metric, any anisotropic-stress source)
and puts the committed numbers on it.
""")

with open(os.path.join(HERE, 'dh2_results.json'), 'w') as fh:
    json.dump(OUT, fh, indent=1, default=str)
print("\n  wrote dh2_results.json")
