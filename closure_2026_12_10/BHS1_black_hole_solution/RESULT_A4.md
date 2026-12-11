# BHS1 addendum A4 — RESULT: the reduced field equations of the stealth hole, in Lean

Criteria: `FROZEN_CRITERIA_A4.md`, committed alone first (local 2a1f2f487f). Carl's decision (2026-12-10). Information
only: adopts nothing, changes no gate word, edits no DRV1 file (the S18 patch is `BHS1_A4_S18_PATCH.md`, not applied).
kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED. Footings never pooled. Cold dark energy is a gravitating field
component.

## Verdict

**S18: PROVED MODULO NAMED POSTULATE (Palais).**

- **Proved in Lean** (`BHS1/Reduced.lean`, `BHS1.A4.stealth_reduced_EL`; standard axioms only, zero sorry): all four
  Euler-Lagrange expressions of the explicit 1-D Lagrangian vanish on Schwarzschild-de Sitter with the Painleve clock
  (Q = 1, A = 0, P = 0, charge 0). The Lagrangian is action (A) on the static spherical ansatz, with gamma_L F(Pi) kept.
  - The expressions are `EL_A`, `EL_B`, `EL_H`, `EL_p`, each built from `deriv` of the Lean-defined Lagrangian in its
    slot and the `deriv` in r of the derivative-slot partial.
  - The hypotheses:
    - every gamma_L (any sign, so every L*), every Lambda, M, mu_K, and every K != 0;
    - every W, F with W 0 = 0, HasDerivAt W 0 0, F 0 = 0, HasDerivAt F 0 0. These cover raw and blend (A3).
  - Domain: every r with r > 0 and 0 < f(r) < 1, where f = 1 - 2M/r - Lambda r^2/3.
- **The one named premise** is `PalaisStaticSpherical`. It covers three steps:
  - the restriction of (A) to the ansatz gives `ell` (after the time and angle integrals);
  - the total derivative of `eh_total_derivative` is dropped;
  - Palais symmetric criticality holds for SO(3) times static time translations.

  `stealth_solves_A` turns the theorem into "the stealth hole solves (A)" under that premise. Lean cannot state the
  covariant side, because Mathlib has no pseudo-Riemannian curvature.
- **Not S18 REDUCTION PROVED.** That word needed no premise beyond Mathlib, and was not expected.

The by-hand guess for the main word was right.

## What is in Lean (`BHS1/Reduced.lean`, 442 lines; 17 new `#print axioms` lines, 67/67 standard)

| theorem | content |
|---|---|
| `eh_total_derivative` | r^2 e^{a+b} R = L1 + dX/dr as a jet identity, X = -2 r^2 e^{a-b} A'; L1 = 2(2 r B' + e^{2B} - 1) e^{A-B} |
| `f_hasDeriv`, `A0/B0/H0_hasDeriv` | genuine derivatives of the background A = ln f / 2, B = -ln f / 2, H = s sqrt(1-f)/f (s^2 = 1) |
| `hamiltonian_A4` | r f' + f - 1 + Lambda r^2 = 0 |
| `Q_bg`, `sig_bg` | Q = 1 and sigma = 0 on the background |
| `ell_p0` | at p = p' = 0 the Lagrangian is GR + Lambda + the mu_K term (uses W 0 = F 0 = 0: Pi = 0 when P = 0) |
| `ell0_da`, `ell0_db`, `ell0_db1`, `ell0_dh` | the slot derivatives; the mu_K term has zero slot derivative where Q = 1 (`deriv_sq_at_one`) |
| `ell_dp`, `ell_dp1` | the p slot gives r^2 e^{A+B} sigma (W'(0) = F'(0) = 0, chain rule through Pi); the p' slot gives 0 |
| `EL_A/B/H/p_stealth` | the four equations; EL_A = EL_B = -(r f' + f - 1 + Lambda r^2)/(2K) = 0, EL_H = 0, EL_p = r^2 sigma = 0 |
| `stealth_reduced_EL` | the conjunction |
| `PalaisStaticSpherical`, `stealth_solves_A` | the named premise and the conclusion under it |

Only the background's f and f' enter: EL_B's derivative term is d/dr (r f)/K, so f'' never appears.

## K0 (term by term, `bhs1_a4_k0.py` → `.out`, `.json`): PASS

| check | result |
|---|---|
| (a) Lean `Rj` vs sympy Ricci scalar of the ansatz | residual 0 (symbolic) |
| (b) r^2 e^{A+B} R - dX/dr vs Lean `L1` | residual 0 (symbolic); both printed |
| (b2) EL of the dropped dX/dr | identically 0 (the H, p rows are empty because the term has neither) |
| (c) Lean `sig` vs covariant sigma (A3 part 1), 12 random jets, 40 digits | max 0 |
| (d) Lean `Pij` vs covariant Pi | max 0 |
| (e) A3's Lagrangian - dX/dr/(4K) vs Lean `ell` | max 4.6e-41 |
| (f) seven slot formulas vs sympy partials at Q = 1, p = p' = 0 | max 0 each; formulas printed |
| (g) sympy EL of the Lean Lagrangian on SdS-Painleve, F = F0 + F1 x + F2 x^2 + F3 x^3, W = w1 p + w2 p^2 + w3 p^3, three (M, Lambda, r) points | 0, 0, 0, 0 at F0 = F1 = w1 = 0 |
| (g) M-a F0 = 3/7 | EL_A = EL_B = gamma F0 r^2 (14.14, 127.3, 9.82), EL_H = EL_p = 0. **Bites** |
| (g) M-b background with Lambda' = 3 Lambda/2 (f with Lambda r^2/2) | EL_A, EL_B = 0.0161, 0.0145 (0 at the Lambda = 0 point, as it must be). **Bites** |

## MUTATE (Lean twin `BHS1_A4_MUTATE.lean` → `bhs1_a4_mutate_lean.out`): 3/3 fail, exit 1

- mutA (F 0 = 3/7): `ell_p0` no longer applies.
- mutB (wrong f, Lambda' = 3 Lambda/2 against action Lambda): `ring` fails on the Hamiltonian step.
- mutC (the same in slot B): type mismatch.

## Side item: A2's Lambda branch with gamma_L kept — NOT COMPUTED (bound and a corrected premise)

- **Proved structure (unchanged from A3).**
  - Wherever the held clock is in the law region (F' = 0, i.e. Pi <= 0), the held relation and Gauss are local, so
    m(r) is A2's.
  - A junction there has A2's m(r_j) and E_inf, so E_inf < 0, and the datum E_inf = 0 still excludes it.
  - The window can only shrink, to r_j >= max(r_pk, r_sw), where r_sw is the radius at which F' reaches 0
    (F' continuous, A3 `interface_step`).
- **The by-hand guess's premise fails.**
  - The guess assumed r_sw - r_pk is small. For the Sun, r_pk = 0.737 r_0, about 82-90 pc, about 4 L*.
  - LSB1's lone Sun under the adopted blend has g/g_law = 0.0177 / 0.0152 (canonical / alt) at 10 L*. It reaches the
    law only near 10^3 L*, about 22 kpc (0.99984 / 0.99996).
  - So at r_pk the held interior is deep in the stiff zone. Its phantom mass is a few per cent of A2's.
  - Whether a switch radius below the weak-field limit exists at all is not known.
  - Scaling hint (not a computation): the law-recovery radius grows like M^{1/4} (fixed Pi/b with rho_ph ~ sqrt(M)/r^2),
    while r_0 grows like M^{1/3}. A Milky-Way-mass galaxy is then also expected to have r_0 inside its stiff zone.
- **Why it was not computed.** The number needs LSB1's convex solver with the cosmic tidal term and a new outer
  boundary condition below c/H. That is a new boundary-value problem, not a cheap adaptation (LSB1's main run alone is
  30 min).
- **Word: NOT COMPUTED.** A2's Lambda-branch numbers (window from 0.737 r_0; Sun 111/122 pc; galaxy 0.44-0.48 Mpc) do
  not carry over to gamma_L > 0. The branch may shrink or vanish.
- **Words that stand regardless:** reverse orientation, E_inf < 0 on any surviving junction, and the datum
  E_inf = 0 excludes the whole branch.

## S18

S18's OPEN reason ("sympy step with no named postulate") is **removed**: the reduction is proved in Lean from the
explicit 1-D Lagrangian, under one named premise. S18 can be graded under A9's words as PROVED MODULO NAMED POSTULATE
(Palais). The patch is `BHS1_A4_S18_PATCH.md`, not applied.

## Limits

- The covariant-to-reduced step is a premise, not a theorem.
- The domain is 0 < f < 1, the static region where the Painleve H is real (D34).
- The background is the static spherical sector with mu_K free, but Q = 1 makes the mu_K term inert.
- Nothing about perturbations: health stays BHS1's and A3's.

Peak RSS: Lean build 856 MB; K0 74 MB.
