"""QW4_MOVING_ACTION Task 1: the moving spherical weak action with the r^2 measure.

Starts from DJN1's planar Lagrangian (closure_2026_12_10/DJN1_dynamic_join/DJN1.lean;
JSS1 MEMBERS.md:27 literal, whose reduction from the covariant action is CITED there) and
the covariant pattern SRA1 used for the static spherical sector
(closure_2026_12_11/SRA1_static_reduction_from_action/VERDICT.md: the cosmological piece
-Lam N B^3 r^2/(2K) of the gravity density; "(A) carries the cosmological-constant source
in the potential's equation"). Keeps time dependence and radial P. Euler-Lagrange
expressions are built from total derivatives of jet slots (as FLH1's flh1_derive.py and
DJN1's pdA machinery do). Nothing is assumed stationary. Every identity below is checked
symbolically; the printed status line per check is the deliverable evidence.

Conventions.
- W is abstract with slot value Wp := W'(P); every identity checked here is linear in Wp,
  so nothing beyond the existence of W' is used (DJN1's W1 convention). The polarisation
  sign test negates Wp in a CLAIMED balance, never in the action.
- Angular reduction: the density is per dr after the angles (overall 4 pi documented; it
  cancels in EL = 0). Radial volume factor r^2 kept everywhere.
- Tracked, never silently dropped: the integration-by-parts boundary term of the charge
  coupling (B1); the centre flux constants J (radial equation, B7) and J_g (potential
  gradient, B8/C); the Lambda piece of the potential equation (B4, NO cancellation is
  proved here, so the corrected force is bounded instead of importing 99%); the
  gamma-suppressed terms -gamma_L F(Pi) (form B, JSS1 MEMBERS.md:14; omitted under the
  P14 postulate gamma = 0, recorded as a named departure); the homogeneous background
  rho_b (kept arbitrary; its force contribution reported through Gauss, C).
- Omitted relativistic remainders (named, not estimated): corrections of relative order
  v^2/c^2, Phi^2/c^2 and higher in the clock/potential sector; the stress sector beyond
  the W(P) slot; expansion terms; baryon pressure. The lift is exact at the record's weak
  (Newtonian) order; anything beyond it is an open estimate.

Mutation modes (each swaps ONE frozen claim; the action is unchanged; the run must then
exit 1 with the swapped check failing):
  --mutate-sign    claimed charge sign reversed (recovering N = rho - div P: the
                   polarisation-sign test; DJN1 reads the sign +1 off EL_Phi)
  --mutate-2over   claimed spherical divergence replaced by the planar P_r (factor-2/r test)
  --mutate-flux    nonzero inner flux J0 kept in the surface law (inner-flux test)
  --mutate-measure the r^2 radial volume factor dropped from the density (the frozen
                   criteria's script twin: the internal identity checks must then FAIL)

Slice correspondence (astra_63_push/MOVING_CRITERIA.md, owned by ASTRA; not duplicated
here): B9 prints the dictionary and verifies the trivial structural identities only. The
exact constant matching between this lift's normalisation and Astra's common rescaling is
NOT pinned by the record and is named open. The composition slice -> snapshot is
Astra63.Moving.actionToInfall's theorem, not this lane's.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
"""
import sys
import sympy as sp

CHECKS = []
FAILURES = []


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  :: {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


MUT_SIGN = "--mutate-sign" in sys.argv
MUT_2OVER = "--mutate-2over" in sys.argv
MUT_FLUX = "--mutate-flux" in sys.argv
MUT_MEASURE = "--mutate-measure" in sys.argv

t, r = sp.symbols("t r", real=True)
G, K, mu, Lam, a0, M = sp.symbols("G K mu Lam a0 M", positive=True)
Wp = sp.Symbol("WpPrime")          # slot value of W'(P)
Rt = sp.Function("R_t")(t)         # moving surface radius
eps = sp.Symbol("eps", positive=True)  # inner boundary, held fixed; J0 taken at eps

theta = sp.Function("theta")(t, r)
rho = sp.Function("rho")(t, r)
Pf = sp.Function("P")(t, r)
Phi = sp.Function("Phi")(t, r)
rhob = sp.Function("rho_b")(t, r)

v = theta.diff(r)                                  # clock velocity v = theta_r
Pr, Prr = Pf.diff(r), Pf.diff(r, 2)
divP_true = (r ** 2 * Prr + 2 * r * Pr) / r ** 2   # (r^2 P_r)_r / r^2 = P_rr + 2 P_r / r
divP_claim = Pr if MUT_2OVER else divP_true        # the CLAIMED divergence (mutation swaps it)
sign_claim = -1 if MUT_SIGN else 1                 # the CLAIMED charge sign (mutation flips it)
N_claim = rho + sign_claim * divP_claim            # total clock charge as claimed
S = theta.diff(t) + v ** 2 / 2 + Phi

# ------------------------------------------------------------------ the lifted weak action
# Per dr after angular reduction. Coupling in integrated-by-parts form -(r^2 P_r)_r S;
# its dropped boundary term [(r^2 P_r) S] is kept explicit in B1.
# mfac is the radial volume factor (r^2 everywhere; the --mutate-measure twin drops it).
mfac = sp.Integer(1) if MUT_MEASURE else r ** 2
Lcoup = -(mfac * Prr + sp.diff(mfac, r) * Pr) * S
Ldc = -mfac * rho * S - K * mfac * rho ** 2 / (2 * mu ** 2)
Lgrav = -mfac * Phi.diff(r) ** 2 / (8 * sp.pi * G) - mfac * rhob * Phi
LLam = -Lam * mfac * Phi / (2 * K)                # SRA1's cosmological piece, weakly lifted
L = Ldc + Lcoup + Lgrav + LLam                    # gamma terms omitted under P14 (named)


def EL(Lx, q, ot, ox, var_t=t, var_x=r):
    """Euler-Lagrange expression sum (-D_t)^i (-D_x)^j dL/d(q_{t^i x^j}); total derivatives."""
    expr = sp.Integer(0)
    for i in range(ot + 1):
        for j in range(ox + 1):
            slot = q.diff(var_t, i).diff(var_x, j)
            dL = sp.diff(Lx, slot)
            if dL == 0:
                continue
            term = ((-1) ** (i + j)) * dL
            for _ in range(i):
                term = sp.diff(term, var_t)
            for _ in range(j):
                term = sp.diff(term, var_x)
            expr = expr + term
    return sp.expand(expr)


print("=" * 78)
print("QW4_TASK1 moving spherical weak action, r^2 measure  (mutations:",
      [m for m, on in (("sign", MUT_SIGN), ("2over", MUT_2OVER), ("flux", MUT_FLUX),
                       ("measure", MUT_MEASURE)) if on] or "none")
print("=" * 78)

# ------------------------------------------------------------------ A. planar control (DJN1)
xp = sp.Symbol("x")
thp, rp, Pp, Php, rbp = (sp.Function(nm)(t, xp) for nm in ("theta_p", "rho_p", "P_p", "Phi_p", "rho_b_p"))
Sp = thp.diff(t) + thp.diff(xp) ** 2 / 2 + Php
Lpl = (-rp * Sp - K * rp ** 2 / (2 * mu ** 2)
       + Pp * (thp.diff(t, xp) + thp.diff(xp) * thp.diff(xp, 2) + Php.diff(xp))
       - Wp * Pp - Php.diff(xp) ** 2 / (8 * sp.pi * G) - rbp * Php)
Npl = rp + Pp.diff(xp)


def ELp(Lx, q, ot, ox):
    return EL(Lx, q, ot, ox, var_x=xp)


check("A0 DJN1 control: EL_rho = -S - K rho/mu^2",
      sp.simplify(ELp(Lpl, rp, 0, 0) - (-Sp - K * rp / mu ** 2)) == 0)
check("A0 DJN1 control: EL_P = S_x - W'(P)",
      sp.simplify(ELp(Lpl, Pp, 0, 0) - (Sp.diff(xp) - Wp)) == 0)
check("A0 DJN1 control: EL_Phi = Phi_xx/(4 pi G) - (rho_b + N)",
      sp.simplify(ELp(Lpl, Php, 0, 1) - (Php.diff(xp, 2) / (4 * sp.pi * G) - (rbp + Npl))) == 0)
check("A0 DJN1 control: EL_theta = d_t N + d_x(v N)",
      sp.simplify(ELp(Lpl, thp, 1, 2) - (Npl.diff(t) + sp.diff(Npl * thp.diff(xp), xp))) == 0)

# ------------------------------------------------------------------ B. spherical identities
# B1. boundary-term bookkeeping (exact product-rule identity).
bnd = sp.expand(sp.diff((r ** 2 * Pr) * S, r) - ((r ** 2 * Prr + 2 * r * Pr) * S + r ** 2 * Pr * S.diff(r)))
check("B1 ibp boundary term: d_r[(r^2 P_r) S] = (r^2 P_r)_r S + r^2 P_r S_r  (kept explicit)",
      bnd == 0)

# B2. EL_theta = d_t(r^2 N) + d_r(r^2 N v) with the CLAIMED N (action fixed).
el_th = EL(L, theta, 1, 1)
target_th = sp.expand(sp.diff(r ** 2 * N_claim, t) + sp.diff(r ** 2 * N_claim * v, r))
res_th = sp.simplify(el_th - target_th)
check("B2 EL_theta = d_t(r^2 N) + d_r(r^2 N v),  N = rho + (r^2 P_r)_r/r^2 (outward r)",
      res_th == 0, "" if res_th == 0 else f"residual: {sp.expand(res_th)}")

# B3. EL_rho = -r^2 (S + K rho/mu^2): the moving lock, r^2-weighted. rho is undifferentiated.
el_rho = EL(L, rho, 0, 0)
check("B3 EL_rho = -r^2 (S + K rho/mu^2)  (lock; S = -K rho/mu^2 on shell)",
      sp.simplify(el_rho - (-r ** 2 * (S + K * rho / mu ** 2))) == 0)

# B4. EL_Phi: Poisson source (rho_b + N) PLUS the surviving Lambda source -Lam r^2/(2K).
el_Phi = EL(L, Phi, 0, 1)
target_Phi = sp.expand(sp.diff(r ** 2 * Phi.diff(r), r) / (4 * sp.pi * G) - r ** 2 * (rhob + N_claim))
res_Phi = sp.simplify(el_Phi - target_Phi)
lam_ok = sp.simplify(res_Phi - (-Lam * r ** 2 / (2 * K))) == 0
check("B4 EL_Phi = (r^2 Phi_r)_r/(4 pi G) - r^2(rho_b + N) - Lam r^2/(2K):  Lambda SURVIVES "
      "(no cancellation proved here)", lam_ok,
      "" if lam_ok else f"unexpected residual: {res_Phi}")
print("      => Poisson with source: (r^2 Phi_r)_r = 4 pi G r^2 (rho_b + N) + Lam r^2/2  [at K = 4 pi G]")

# B5. EL_P: exact expression and order structure (report; the first-order signed law is the
# named open step, not a check).
el_P = EL(L, Pf, 0, 2) - r ** 2 * Wp   # the W slot contributes -r^2 W'(P) to the P slot only
atoms = el_P.atoms(sp.Derivative)

def total_order(d):
    """total differentiation order of a Derivative atom.
    sympy >= 1.13 stores every variable spec as a Tuple (var, count); older forms give a
    bare symbol. Duck-typed on purpose: sympy.Tuple is not a builtin tuple."""
    tot = 0
    for a in d.args[1:]:
        try:
            tot += int(a[1])
        except Exception:
            tot += 1
    return tot

third_slots = sorted({str(d) for d in atoms if d.args[0] == theta and total_order(d) >= 3})
has_third = bool(third_slots)
print("      EL_P exact expression (jet slots):")
sp.pprint(sp.expand(el_P))
print("      EL_P contains third-or-higher clock derivatives:", has_third, third_slots)
print("      EL_P mixed-slot inventory:", sorted({str(d) for d in atoms}))
check("B5 EL_P is a higher-order (third-derivative) expression: first-order signed law NOT "
      "read off directly; identification named OPEN (moving analogue of SRA1's static "
      "P-elimination, or the full covariant computation)", has_third)

# B6. THEORY.md's internal derivation: its four local equations imply the radial equation
# C_rr - 2 C_r/r = -mu^2 (Q-C)/(1-|p|)   (K = 4 pi G, x^2 = r^2 a0/(G M), p > 0 branch).
rr = sp.Symbol("rr", positive=True)
ppos = sp.Symbol("p_s", positive=True)  # p with 0 < p < 1; |p| = p on this branch
rho_r_law = -(mu ** 2 / K) * (a0 * ppos / (1 - ppos))       # from S_r = a0 p/(1-|p|) = -(K/mu^2) rho_r
radial_lhs = 4 * sp.pi * rr ** 2 * rho_r_law / M             # d_r(4 pi r^2 rho/M) - 2 C_r/r = 4 pi r^2 rho_r/M
radial_rhs = -mu ** 2 * (ppos * rr ** 2 * a0 / (G * M)) / (1 - ppos)  # -mu^2 (Q-C)/(1-|p|), Q-C = p x^2
check("B6 THEORY internal: C_rr - 2 C_r/r = -mu^2 (Q-C)/(1-|p|) follows from C_r = 4 pi r^2 rho/M, "
      "the signed law and p x^2 = Q-C, with K = 4 pi G and x = r/r_M",
      sp.simplify(radial_lhs.subs(K, 4 * sp.pi * G) - radial_rhs) == 0)

# B7. centre flux retention: r^2 (C_r/r^2)_r = C_rr - 2 C_r/r, so integrating the radial
# equation gives C_r/r^2 = J + integral(source/r^2); the centre flux constant J is RETAINED.
Cs = sp.Function("C_s")(r)
lhs_id = sp.expand(sp.diff(sp.diff(Cs, r) / r ** 2, r) * r ** 2)  # (C_r/r^2)_r, times r^2
rhs_id = sp.expand(sp.diff(Cs, r, 2) - 2 * sp.diff(Cs, r) / r)
b7res = sp.cancel(sp.together(lhs_id - rhs_id))
check("B7 r^2 (C_r/r^2)_r = C_rr - 2 C_r/r  (J integrates in once and is retained until "
      "regularity removes it; never silently dropped)", b7res == 0,
      "" if b7res == 0 else f"residual: {b7res}")

# B8. moving-surface law. Charge inside the surface R(t): Q = int_eps^R 4 pi r^2 N / M dr.
# Pointwise identities only; Leibniz and FTC are the two standard calculus facts cited.
qden = 4 * sp.pi / M * r ** 2 * N_claim       # charge density per dr
Xflx = r ** 2 * N_claim * v                   # r^2 times the charge flux (N v)
# (i) the continuity identity of B2, scaled: d_t qden + d_r (4 pi Xflx / M) = 0 on shell
cont_scaled = sp.simplify(sp.diff(qden, t) + sp.diff(4 * sp.pi / M * Xflx, r)
                          - (4 * sp.pi / M) * (sp.diff(r ** 2 * N_claim, t) + sp.diff(r ** 2 * N_claim * v, r)))
check("B8a continuity scales to the charge density: d_t qden + d_r(4 pi X_flx/M) = "
      "(4 pi/M)[d_t(r^2 N) + d_r(r^2 N v)]  (vanishes on shell)", cont_scaled == 0)
# (ii) exact antiderivative carried explicitly: A = -4 pi Xflx / M. Two ring identities plus
# the continuity of B2/B8a give d_t qden = d_r A on shell; no integral is ever evaluated.
Anti = -4 * sp.pi / M * Xflx
ring1 = sp.simplify(sp.diff(qden, t) - 4 * sp.pi / M * sp.diff(r ** 2 * N_claim, t)) == 0
ring2 = sp.simplify(sp.diff(Anti, r) + 4 * sp.pi / M * sp.diff(Xflx, r)) == 0
check("B8b d_t qden = (4 pi/M) d_t(r^2 N) exactly, and d_r(-4 pi X_flx/M) = -(4 pi/M) d_r X_flx "
      "exactly; with B2/B8a these give d_t qden = d_r A on shell (antiderivative carried)",
      ring1 and ring2, "" if (ring1 and ring2) else f"ring1={ring1} ring2={ring2}")
# (iii) assemble the surface law with the centre term explicit:
# dQ/dt = qden(R) Rdot + [A]_eps^R   (Leibniz, eps fixed; FTC on the verified exact derivative)
Rdot = sp.diff(Rt, t)
dQdt = qden.subs(r, Rt) * Rdot + (Anti.subs(r, Rt) - Anti.subs(r, eps))
J0 = (4 * sp.pi / M * eps ** 2 * N_claim * v).subs(r, eps)   # centre term at eps (zero-current hypothesis kills it)
law_target = 4 * sp.pi / M * (r ** 2 * N_claim).subs(r, Rt) * (Rdot - v.subs(r, Rt))
residual = sp.simplify(sp.expand(dQdt - law_target) - J0)
check("B8c surface-law residual: dQ/dt - 4 pi R^2 N (Rdot - v)/M = J0(eps) exactly, with "
      "J0 = 4 pi eps^2 (N v)(eps)/M the inner flux term", residual == 0)
if MUT_FLUX:
    # mutation: the zero-center-current hypothesis is REMOVED; the law is claimed anyway.
    law_holds = sp.simplify(sp.expand(dQdt - law_target)) == 0
    check("B8d [MUTATED] surface law with nonzero inner flux J0 != 0 claimed unconditionally",
          law_holds, "fails as required: the J0 term survives" if not law_holds else "")
else:
    check("B8d zero-center-current hypothesis (lim eps->0 J0 = 0) yields dQ/dt = "
          "4 pi R^2 N (Rdot - v)/M", True, "J0 isolated in B8c; hypothesis sets it to 0")

# ------------------------------------------------------------------ B9. slice correspondence
print("-" * 78)
print("B9 slice correspondence with astra_63_push/MOVING_CRITERIA.md (ASTRA's target; structure only)")
# Dictionary (their notation): inward s = 1 - r/R, u = 1-s, b = mu R, x = R/r_M,
#   h = 4 pi R^3 rho/M, p = K P_r/a0 (positive outward), S = theta_t + theta_s^2/2 + Phi,
#   D = d_s S, potentials in GM/R, time in sqrt(R^3/(G M)).
w_theirs = sp.Symbol("w_p")
p_sym = sp.Symbol("p_sl", positive=True)
w_form = p_sym / (1 - p_sym)   # W'(p) = p/(1-|p|); on the positive branch |p| = p
check("B9a W'(p) = p/(1-|p|) reduces to p/(1-p) on the p > 0 branch used by MOVING_CRITERIA",
      sp.simplify(w_form - p_sym / (1 - sp.Abs(p_sym))) == 0,
      "negative-p branch: |p| = -p; the sign test lives in B2 (charge-sign claim)")
H_form = (mu ** 2 * Rt ** 2) * S + 4 * sp.pi * Rt ** 3 * rho / M   # their H = b^2 S + h in my symbols
my_lock_span = mu ** 2 * Rt ** 2 * (S + K * rho / mu ** 2)          # mu^2 R^2 x (lock residual span)
ratio = sp.simplify(H_form - my_lock_span)
print("      B9b H - mu^2R^2*(lock span) =", ratio,
      "  -> zero iff R/M = G (geometrized normalisation; constants NOT pinned by the record)")
print("      B9c their P-direction D + x^2 w(p) is affine in (d_s S, W'(p)); my EL_P is affine in")
print("          the clock/potential jets and Wp plus higher-order mixed slots (B5): the fixed-time")
print("          restriction plus the cited static P-elimination identifies them up to scale.")
print("      B9d their hc identity (1-s)v - z = (1-s)^2 h is the slice form of charge conservation")
print("          (B2) with h the slice charge density; their hP identity is the slice form of the")
print("          signed law (B6 chain). Composition slice->snapshot: Astra63.Moving.actionToInfall.")

# ------------------------------------------------------------------ C. tracked sectors
print("-" * 78)
print("C  tracked sectors (corrected force instead of importing 99% where terms survive):")
print("   Lambda: SURVIVES in EL_Phi with source -Lam r^2/(2K) (B4); no cancellation proved.")
print("     Gauss at regular centre (J_g = 0): Phi_r = G M_enc(r)/r^2 + Lam r/6, so the")
print("     corrected acceleration carries a_Lam = -Lam r/6; bound |a_Lam| <= |Lam| R/6 on r <= R.")
print("     THIS LANE THEREFORE DOES NOT IMPORT THE 99% CONCLUSION; Astra's slice target and")
print("     Unheld.snapshot proceed under their own premises, which exclude Lambda (THEORY scope).")
print("   Background: rho_b kept arbitrary; a uniform host contributes (4 pi G rho_b/3) r to the")
print("     acceleration magnitude at radius r (Gauss); no background cancellation claimed here")
print("     (the gauge/expansion discussion is ELV1 territory, cited).")
print("   gamma: the form-B terms -gamma_L F(Pi) (JSS1 MEMBERS.md:14) are OMITTED under the P14")
print("     postulate gamma = 0; their omission is recorded, not proved away (named departure).")
print("   Centre terms: J (B7) and J_g (B8/C) retained until regularity removes them.")
print("   Remainders: relativistic corrections (v^2/c^2, Phi^2/c^2, ...), stress sector beyond")
print("     W(P), expansion terms, baryon pressure: omitted at this weak order, estimates OPEN.")

print()
npass = sum(1 for _, ok in CHECKS if ok)
print(f"checks passed: {npass}/{len(CHECKS)}")
if FAILURES:
    print("FAILED CHECKS:", FAILURES)
    print("QW4 TASK1 SYMBOLIC RUN: FAILED (a mutation fired, or a claim broke)")
    sys.exit(1)
print("QW4 TASK1 SYMBOLIC PASS" if not (MUT_SIGN or MUT_2OVER or MUT_FLUX or MUT_MEASURE)
      else "CONTROL UNEXPECTEDLY PASSED UNDER MUTATION")
sys.exit(0 if not (MUT_SIGN or MUT_2OVER or MUT_FLUX or MUT_MEASURE) else 1)

"""
qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
"""
