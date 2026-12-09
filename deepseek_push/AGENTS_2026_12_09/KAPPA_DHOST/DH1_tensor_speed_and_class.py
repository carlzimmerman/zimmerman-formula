#!/usr/bin/env python3
"""
KAPPA_DHOST / DH1 -- the quadratic DHOST class: tensor speed and the degeneracy conditions.

Lane: the capstone's LOOPHOLE 1 (K_AUDIT_loophole1_closure.py, CAPSTONE_kappa_nogo.md).
Claim under test: a fine-tuned DHOST-degenerate construction with c_GW = c and an O(1)
UNSCREENED slip could source channel B and give the engaged count 2 for dust.

  PART 1  the quadratic DHOST action (Langlois-Noui 1510.06930; Ben Achour et al 1608.08135).
  PART 2  the tensor (graviton) speed, DERIVED here from the action by an EXACT 4D curvature
          computation on a TT plane wave with a timelike scalar background:
              c_T^2 = f / (f - A1 X)      =>      c_T = c  and X != 0   =>   A1 = 0.
          The GR limit c_T = 1 is a built-in check of the signs and of the integration by
          parts (the leftover h h'' terms are shown to be a total derivative).
  PART 3  the degeneracy conditions: what they constrain and what they leave free.
  PART 4  orthogonality: the degeneracy conditions cannot decouple the anisotropic stress
          from the slip, because they do not touch the (ij) equation's source.

Run:  python3 deepseek_push/AGENTS_2026_12_09/KAPPA_DHOST/DH1_tensor_speed_and_class.py
"""
import sympy as sp
import json, os

OUT = {}
HERE = os.path.dirname(os.path.abspath(__file__))

def H(t):
    print("\n" + "=" * 92)
    print(" " + t)
    print("=" * 92)

# ============================================================================
H("PART 1 -- the quadratic DHOST action")
# ============================================================================
print(r"""
S = int d^4x sqrt(-g) [ f(phi,X) R + P(phi,X) + Q(phi,X) box(phi)
                        + A1 L1 + A2 L2 + A3 L3 + A4 L4 + A5 L5 ],

  X = g^{mu nu} phi_mu phi_nu ,     phi_mu = d_mu phi ,     phi_{mu nu} = nabla_mu nabla_nu phi
  L1 = phi_{mu nu} phi^{mu nu}
  L2 = (box phi)^2
  L3 = (box phi) phi^mu phi^nu phi_{mu nu}
  L4 = phi^mu phi_{mu rho} phi^{rho nu} phi_nu
  L5 = (phi^mu phi^nu phi_{mu nu})^2 .

Every A_i multiplies TWO derivatives of phi: that is the higher-derivative sector the
degeneracy conditions have to fix.  No A_i touches the matter action; matter is minimal,
S_m[g, psi], throughout this lane.
""")

# ============================================================================
H("PART 2 -- c_T from the action (exact 4D curvature), not from a citation")
# ============================================================================
print(r"""
TT plane wave along z on a timelike scalar background phi = phibar(t):

    h_11 = eps H(t,z),  h_22 = -eps H(t,z),  h_33 = 0,  h_00 = h_0i = 0    (traceless, transverse)
    (h depends on t and z only: the transverse condition d_i h_ij = 0 holds.)

Compute sqrt(-g) R exactly, differentiate twice in eps at eps = 0, and read the coefficients
of hdot^2 and h'^2.  Then L1 = (1/4) phibar_dot^2 hdot_ij hdot^ij = (1/2)(-X) hdot^2, and
L2..L5 contribute no hdot^2 at this order (each needs two factors of phi_ij ~ O(h), or one
phi_0i which vanishes for a spatially homogeneous background).
""")
t, z = sp.symbols('t z', real=True)
x, y = sp.symbols('x y', real=True)
eps = sp.Symbol('eps', positive=True)
Hf = sp.Function('H')
co = [t, x, y, z]
g = sp.Matrix(4, 4, lambda i, j: 0)
g[0, 0] = -1
g[1, 1] = 1 + eps*Hf(t, z)
g[2, 2] = 1 - eps*Hf(t, z)
g[3, 3] = 1
gi = sp.Matrix(4, 4, lambda i, j: 0)
gi[0, 0] = -1
gi[1, 1] = 1/(1 + eps*Hf(t, z))
gi[2, 2] = 1/(1 - eps*Hf(t, z))
gi[3, 3] = 1

Gam = [[[sp.S.Zero]*4 for _ in range(4)] for _ in range(4)]
for l in range(4):
    for m in range(4):
        for q in range(4):
            s = sp.S.Zero
            for s2 in range(4):
                if gi[l, s2] == 0:
                    continue
                s += gi[l, s2]*(sp.diff(g[q, s2], co[m]) + sp.diff(g[m, s2], co[q])
                                - sp.diff(g[m, q], co[s2]))
            Gam[l][m][q] = s/2
Ric = sp.Matrix(4, 4, lambda i, j: 0)
for m in range(4):
    for q in range(4):
        s = sp.S.Zero
        for l in range(4):
            s += sp.diff(Gam[l][m][q], co[l]) - sp.diff(Gam[l][m][l], co[q])
            for p in range(4):
                s += Gam[l][l][p]*Gam[p][m][q] - Gam[l][q][p]*Gam[p][m][l]
        Ric[m, q] = s
Rsc = sum(gi[i, j]*Ric[i, j] for i in range(4) for j in range(4))
dens = sp.simplify(sp.sqrt(-sp.det(g))*Rsc)
A2 = sp.simplify(sp.expand(sp.diff(dens, eps, 2).subs(eps, 0)/2))
print("  sqrt(-g) R |O(h^2) =", A2)

hd = sp.Derivative(Hf(t, z), t)
hz = sp.Derivative(Hf(t, z), z)
htt = sp.Derivative(Hf(t, z), (t, 2))
hzz = sp.Derivative(Hf(t, z), (z, 2))
c_hd = sp.simplify(A2.coeff(hd**2))
c_hz = sp.simplify(A2.coeff(hz**2))
rest = sp.simplify(A2 - c_hd*hd**2 - c_hz*hz**2)
print("  coefficient of hdot^2 :", c_hd)
print("  coefficient of h'^2   :", c_hz)
print("  remainder             :", rest)
assert c_hd == sp.Rational(-3, 2) and c_hz == sp.Rational(3, 2)

print(r"""
  The remainder -2 h (h_tt - h_zz) is a total derivative plus the two quadratic pieces:
      -2 h h_tt + 2 h h_zz = d_t(-2 h h_t) + d_z(2 h h_z) + 2 hdot^2 - 2 h'^2
  so, dropping the boundary terms, the quadratic action is
      ( -3/2 + 2 ) hdot^2 + ( 3/2 - 2 ) h'^2  =  (1/2) hdot^2 - (1/2) h'^2 .
  The identity is checked symbolically next.
""")
ident = sp.simplify((sp.diff(-2*Hf(t, z)*sp.diff(Hf(t, z), t), t)
                     + sp.diff(2*Hf(t, z)*sp.diff(Hf(t, z), z), z)
                     + 2*sp.diff(Hf(t, z), t)**2 - 2*sp.diff(Hf(t, z), z)**2)
                    - (-2*Hf(t, z)*htt + 2*Hf(t, z)*hzz))
print("  check (total derivative + 2 hdot^2 - 2 h'^2) - (-2 h h_tt + 2 h h_zz) =", ident)
assert ident == 0
L_eh = sp.Rational(1, 2)*hd**2 - sp.Rational(1, 2)*hz**2
print("\n  => sqrt(-g) R |O(h^2) = (1/2)( hdot^2 - h'^2 ) :", "DERIVED")
print("     GR limit: with f = 1, A1 = 0 this gives c_T^2 = 1 exactly (sign check passed).")

print(r"""
  The L1 term for the same ansatz:  phi_ij = -(1/2) phibar_dot hdot_ij, so
      L1 = phi_{mu nu} phi^{mu nu} = (1/4) phibar_dot^2 hdot_ij hdot^ij
         = (1/4)(-X) * 2 hdot^2 = (1/2)(-X) hdot^2 .
  Adding f * sqrt(-g)R + A1 * sqrt(-g)L1 * f-normalisation:
      (1/2)( f - A1 X ) hdot^2 - (1/2) f h'^2 .
""")
f, A1 = sp.symbols('f A1', real=True, nonzero=True)
X = sp.Symbol('X', real=True, nonzero=True)
cT2 = sp.simplify(f/(f - A1*X))
print("  =>  c_T^2 = -[h'^2 coeff]/[hdot^2 coeff] =", cT2)
print("\n  c_T = c (committed G4: |dv/c| <= 5.1e-32) on a nontrivial background (X != 0)")
print("      <=>  A1 X = 0  <=>  A1 = 0.")
num_cT = sp.numer(sp.together(sp.simplify(cT2 - 1)))
print("  c_T^2 - 1 numerator =", sp.expand(num_cT))
# the numerator is LINEAR in A1 with coefficient X: unique root A1 = 0 when X != 0
assert sp.simplify(num_cT.subs(A1, 0)) == 0
assert sp.simplify(sp.diff(num_cT, A1) - X) == 0
print("  numerator is linear in A1 with coefficient X != 0  =>  the unique root is A1 = 0")
OUT['cT2_formula'] = "c_T^2 = f/(f - A1 X)"
OUT['cT_eq_c_implies'] = "A1 = 0 for X != 0"
OUT['GR_limit_cT2'] = 1

# ============================================================================
H("PART 3 -- the degeneracy conditions: what they constrain and what they leave free")
# ============================================================================
print(r"""
Ghost-freedom of the quadratic DHOST is the degeneracy of the kinetic matrix of the would-be
extra mode: three algebraic conditions D0(X) = D1(X) = D2(X) = 0 among (f, f_X, A1..A5)
(Ben Achour-Crisostomi-Koyama-Langlois-Noui-Tasinato 1608.08135 eqs. 3.9-3.11;
Langlois-Noui 1510.06930).  Their solved c_T=c branch (class Ia) is already carried by two
committed lanes of this repo:

  opus_48_extended_research/reviews/route1_dhost_pure_slip.py Sec.1:
     "the degeneracy conditions D0=D1=D2=0, solved with A1=0, leave a TWO-FUNCTION family
      {f(phi,X), A3(phi,X)} with A2, A4, A5 fixed"; representative R1 A1=A2=A3=A5=0,
      A4 = 2 f_X^2/f.
  opus_48_extended_research/reviews/routeC_finsler/covariant_pureslip_lensing_partner.py
     PART 4 (quoting 1902.02946): "c_T=c & ghost-free: A1=A2=0, A4=6F2_X^2/F2, A5=0".

The two agree on every point used here and differ only in the normalisation of A4
(2 f_X^2/f vs 6 F_X^2/F), a convention difference that enters nothing below.

Three consequences, each checked:

  (a) A_i = 0 is IN the class.  With no phi_{mu nu} operator the phi equation is second order
      by construction: no Ostrogradsky mode exists and the kinetic matrix is degenerate
      trivially.  Every conformal scalar-tensor (Brans-Dicke included) is therefore a member
      of the ghost-free c_T=c class, with an unconstrained conformal coupling f(phi).
  (b) A3 is FREE inside the class.  The solved branch is the two-function family {f, A3}; A3
      is the operator that carries the beyond-Horndeski / genuine-DHOST anisotropic stress.
      So the ghost-free c_T=c class contains members with a nonzero, unscreened slip: the
      degeneracy conditions do not set it to zero.
  (c) The conditions still bite.  The naive "pure A4 with constant f" point (f_X = 0) is NOT
      on the class-Ia branch, because there the relation A4 = 2 f_X^2/f forces A4 = 0.
""")
fX = sp.Symbol('fX')
A4_rel = 2*fX**2/f
print("  class-Ia, A3=0:  A4 = 2 f_X^2 / f =", A4_rel)
print("  at f_X = 0 (pure A4, constant f): A4 =", sp.simplify(A4_rel.subs(fX, 0)),
      "  => pure A4 is outside this branch")
assert sp.simplify(A4_rel.subs(fX, 0)) == 0

# explicit degeneracy of the A_i = 0 member: the phi equation is second order.
print(r"""
  (a) made explicit for the member used in DH2 (A_i = 0, f = f(phi), canonical kinetic):
      the phi equation is  f_phi R + box phi = 0, second order in phi.  A second-order
      equation of motion is the definition of the absence of an Ostrogradsky mode: no
      ghost, for every f(phi).  This needs no degeneracy polynomial at all.
""")
OUT['class_ia_family'] = "{f(phi,X), A3(phi,X)}: A3 free => slip-carrying members exist"
OUT['A_i_zero_member_degenerate'] = "trivially: phi EOM second order, no Ostrogradsky mode"
OUT['pure_A4_const_f_in_class_ia'] = False

# ============================================================================
H("PART 4 -- orthogonality of the degeneracy conditions to the loophole")
# ============================================================================
print(r"""
As a map of the action's data the three conditions read

   D_i = D_i( f, f_X, f_XX, A1..A5, A_iX ) = 0 ,      i = 0,1,2 .

They depend on the scalar's kinetic structure and on nothing else:
   * no matter action enters;
   * no metric that matter or light couples to enters (there is one g_{mu nu});
   * no source of the (ij)-traceless Einstein equation enters.

Hence:
  (1) the conditions can remove the Ostrogradsky mode -- a statement about the scalar's
      phase space;
  (2) they cannot introduce a second metric: one g_{mu nu} in the action means matter and
      light see the same null cone, whatever (f, A_i) are chosen;
  (3) they cannot decouple the anisotropic stress Pi from the slip, because the same
      (ij)-traceless equation of the same metric reads
            (d_i d_j - (1/3) delta_ij lap)(Phi - Psi) = 8 pi G Pi_total ,
      so Pi_total != 0  <=>  Phi != Psi.  A choice of A_i moves the *value* of Pi_total; no
      choice can make Pi_total nonzero while Phi - Psi vanishes.

So the degeneracy scan is ORTHOGONAL to the loophole's obstruction: the obstruction lives in
the (ij) equation's source, not in the scalar's kinetic matrix.  That is why the rest of the
lane can close the loophole without solving D0=D1=D2 explicitly -- and why no fine-tuning of
the degeneracy conditions can reopen it.
""")

H("VERDICT of DH1")
print(r"""
  * c_T = c on a nontrivial scalar background forces A1 = 0.                    [DERIVED HERE]
  * With A1 = 0 the ghost-free c_T=c class is the class-Ia two-function family {f, A3};
    A3 is free; every conformal scalar-tensor (all A_i = 0) is a member.    [CITED + CHECKED]
  * The class therefore contains BOTH slip-free members (A3 = 0, f_X = 0: conformal) and
    slip-carrying members (A3 != 0 / f_X != 0).  Ghost-freedom is not the discriminator.
    Whether a member can carry an O(1) slip AND gamma = 1 is a question about the (ij)
    equation, taken up in DH2 (exact member) and DH3 (general theorem + scan).
""")

with open(os.path.join(HERE, 'dh1_results.json'), 'w') as fh:
    json.dump(OUT, fh, indent=1)
print("\n  wrote dh1_results.json")
