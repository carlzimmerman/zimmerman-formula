# FPC1 addendum A5 — P7 -> P1: action (A)'s static sector gives AQUAL with mu = x/(1+x)? (FROZEN CRITERIA)

Lane FPC1, addendum A5, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled (this link does not use a footing). The cold
component is cold dark energy. Committed alone, before `FPC1_A5.lean` exists.

## Question

CHAIN.md starts from the cap principle and the AQUAL class as postulates. CHAIN_CLOSE names the missing link P7 -> P1:
action (A) (QX17, the carrier v3s), static weak limit, gives AQUAL with mu(x) = x/(1+x). Build it in Lean and name the
exact condition. Cited, NOT formalised: the reduction (A) -> L_static (QX17 RESULT.md section 0, JOINTS J3 sympy):
  L_static = -(a0^2/(2K)) F(|p|^2/a0^2) - Lambda/(2K) + mu_K^2 (Phi + C)^2/(2K) - rho Phi,  F = DRV1.F = 2 Fj,
C = 0 in J3; C is the record's background offset (HLT1, FBR1). The Lean starts at L_static.

## Reading under test (not assumed)

(i) mu_K = 0: EL of L_static = AQUAL with muB; spherical first integral = the law; cap = theorem of (A)'s static
sector. (ii) mu_K at the record's stiffness: mu_K^2 |Phi + C| >= mu_K^2 |DeltaPhi|/2 at one of two radii, for every C;
many orders above 4 pi G rho_b/c^2. (iii) P7 -> P1 holds exactly under "cold term absent where the law is applied",
claimed to be rule 6 (P16) at the level of the static equation.

## Targets (`FPC1_A5.lean`; each PROVED / PROVED (PARTIAL) with the hypothesis / NOT PROVED with the obstacle)

- L1 `Fj_eq_half_F`; HasDerivAt of the gradient part -(a0^2/(2K)) F(p^2/a0^2) at every real p with value
  -(1/K) muB(|p|/a0) p (p > 0 and p < 0 both); tie to FPC1 `F_hasDeriv_muB`.
- L2 EL built from Mathlib `deriv` of L_static in Phi and in p (never defined as the target): planar
  EL = 0 iff d/dx[muB(|Phi'|/a0) Phi'] + mu_K^2 (Phi + C) = K rho; explicit form on the branch Phi' > 0; spherical
  (r^2 measure) EL = 0 iff d/dr[r^2 muB(|Phi'|/a0) Phi'] + r^2 mu_K^2 (Phi + C) = K r^2 rho.
- L3 mu_K = 0, spherical, Phi' > 0 and differentiable on r > 0, enclosed mass M' = 4 pi r^2 rho, DRV1's regularity:
  g_N = muB(g/a0) g = g^2/(a0 + g) and FPC1 `CapPrinciple`'s identity at every r > 0 (via DRV1 `spherical_law_rule4`).
- L4 max(|Phi1 + C|, |Phi2 + C|) >= |Phi1 - Phi2|/2 for all C. Certified numeric instance (rational, `norm_num`, pi
  bounded by Mathlib's pi bounds): ratio mu_K^2 (v/c)^2/2 over 4 pi G rho_b/c^2, v = 220 km/s, rho_b = 0.1 Msun/pc^3,
  at mu_K = 1e9 and 8.89e6 per Mpc (thresholds set by `fpc1_a5_si.py`, run before the Lean) and, as a control, an upper
  bound at the KiDS-host ceiling 0.063 per Mpc.
- L5 `structure ActionStatic`, `ColdTermAbsent`; theorem: ActionStatic + ColdTermAbsent + spherical data => AQUAL
  with muB + cap identity. Also: given the EL, AQUAL on a set iff ColdTermAbsent there; ColdTermAbsent with Phi taking
  two values forces mu_K = 0. Read `DRV1.P16Joint`: state whether its fields contain the condition, or it is rule 6's
  content at the static equation, or a NEW premise (capitals). Consistency instance. Converse: AQUAL class + cap iff
  F_q = (A)'s F on [0, inf) (FPC1 `T3_F_forced_by_cap`, `muB_cap`).

Every theorem: `#print axioms` -> `fpc1_a5_axioms.out`; only propext, Classical.choice, Quot.sound; any sorryAx = NOT
PROVED. No `sorry`, `axiom`, `native_decide`. Imports: `FPC1` (scratch olean), `ELV1.Radial`, DRV1, targeted Mathlib.

## MUTATE (`mutate/FPC1_A5_MUTATE_M1..M3.lean`, each must FAIL; `fpc1_a5_mutate.out`)

- A5-M1: the EL with - mu_K^2 (Phi + C) (Yukawa sign) claimed for this functional.
- A5-M2: the AQUAL equation claimed from the EL with mu_K > 0 and Phi not identically -C (cold term kept).
- A5-M3: mu = x/(1+x)^2 claimed as the action's mu (derivative of the gradient part).

## Words

Any error in the reading (sign, factor, what rule 6 says, the functional) is proved correctly and recorded in
`DEPARTURES_A5.md`. No target is weakened silently.
