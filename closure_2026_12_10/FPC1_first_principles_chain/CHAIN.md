# FPC1 — form B end to end, from labelled principles plus measured data

Lane FPC1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED on the gate card. Footings (canonical / alt) are never pooled. The cold
component is cold dark energy.

Lean file: `FPC1.lean` (namespace FPC1; imports `DRV1.Spine`, `DRV1.Rules` only). 22 theorems and 3 definitions with
proof content; `#print axioms` on all 25 lists propext, Classical.choice, Quot.sound only (`fpc1_axioms.out`). No
`sorry`, no `axiom`, no `native_decide`.

## The chain

Each link: what it starts from, the theorem that proves the step, and what it gives.

1. **Cap principle (POSTULATE)**: the field's excess over Newton, g_d = g - g_N, adds in inverse with the scale,
   1/g_d = 1/g + 1/a0 (RSM1's rigid-span reading). `FPC1.T1_cap_iff_law`: this is equivalent to rule 4's law
   g_N = g^2/(a0 + g). `T1_cap_below`: g_d < a0. `T1_cap_product`: g g_d = a0 g_N. `T1_cap_nu`: g = nu(g_N/a0) g_N
   with DRV1's nu(y) = 1/2 + sqrt(1/4 + 1/y) (through `DRV1.law_iff_nu`).
2. **AQUAL class (POSTULATE) + cap**: any response mu_q with flux mu_q(g/a0) g that obeys the cap for every g > 0.
   `FPC1.T2_mu_forced`: mu_q(x) = x/(1 + x) = `DRV1.muB` for all x > 0. `muB_cap`: muB obeys the cap (not vacuous).
3. **AQUAL Lagrangian**: any F_q continuous on [0, inf) with F_q(0) = 0 and F_q'(s) = mu_q(sqrt s) on (0, inf).
   `FPC1.T3_F_forced` (equal derivatives, the mean value theorem on [0, s]) and `T3_F_forced_by_cap` (with link 2):
   F_q = `DRV1.F` = s - 2 sqrt s + 2 log(1 + sqrt s) on [0, inf). So DRV1's P1 ("the form of F is a choice") is
   replaced by: AQUAL class + cap principle, and then F is unique. `F_zero`, `F_continuous` supply F's own value and
   continuity at 0.
4. **Vacuum principle (POSTULATE; KFP1's premise A, same definition)**: a length L > 0 with G rho L = c^2 / L (the
   vacuum's field over one steradian) and c^2 = 2 a0 L. `FPC1.T4_kappa_half`: a0 = (1/2) c sqrt(G rho), i.e.
   kappa = 1/2 from the vacuum postulate. `T4_converse` and `T4_iff`: the principle holds at
   a0 = kappa c sqrt(G rho) iff kappa = 1/2. It is exactly as strong as the number (KFP1 `T6_premise_iff_half`, KME1).
5. **Footing (POSTULATE P7) + data**: rho = Omega_L rho_crit (canonical) or rho_crit (alt), with DRV1's
   `rhoCrit G H0` (`FPC1.rhoFoot`). One footing per instance.
6. **The structure** `FPC1.FirstPrinciples` (= `Core` + `X_measured` + `vac`). `FirstPrinciples.toFormB` builds
   `DRV1.FormB` with kappa := 1/2; `FirstPrinciples.a0_eq`: the principles' a0 IS DRV1's a0 on the same footing.
   `mu_forced`, `F_forced`: links 2 and 3 for the theory's own response and Lagrangian.
7. **One static spherical system (P2-P4)** with the response left open (`FPC1.CapSphere`: DRV1's `StaticSphere`
   with mu_q in place of muB). `CapSphere.toStatic`: once link 2 holds it is a `DRV1.StaticSphere`. P2 itself is a
   theorem of the action in spherical symmetry and on bounded open regions (ELV1 `radial_stationary_iff`,
   `EL_of_stationary`, `D3.formB_stationaryU_iff`).
8. **The chain** `FPC1.T6_chain` (from FirstPrinciples + CapSphere + `DRV1.Background`), by DRV1's own theorems,
   unweakened:
   - (0) mu and F forced (links 2, 3);
   - (1) the law, nu form (`StaticSphere.law`) and (2) rule-4 form (`StaticSphere.law_rule4`);
   - (3) Newtonian limit 0 <= g - g_N <= a0 (`StaticSphere.newton_limit`);
   - (4) deep form g = [nu(y) sqrt y] sqrt(g_N a0) (`StaticSphere.deep`);
   - (5) BTFR limit v^4 -> G M a0 (`FormB.btfr_limit`, carried to the principles' a0 by `a0_eq`);
   - (6) phantom mass derivative and rho_ph >= 0 (`StaticSphere.phantom`);
   - (7) a0's closed value on the chosen footing: alt a0 = c H0 / Z, canonical a0 = sqrt(Omega_L) c H0 / Z, with
     Z = 2 sqrt(8 pi/3) in (5.7888, 5.7889) (`FormB.a0_alt_value`, `a0_canonical_value`, `Z_bounds`);
   - (8) the conserved charge dilutes as a^-3 (`Background.dust`, P9);
   - (9) H^2/H0^2 = (1 + X) Omega_b a^-3 + Omega_L, the Omega_m share (`Background.expansion`, P10);
   - (10) the screen with the measured L*: Newton inside, the law outside (`P14Screen.newton_inside`, `law_outside`).
9. **Consistency** `FPC1.T6_consistent`: on each footing there is a FirstPrinciples (placeholder numbers, not data)
   with a CapSphere (DRV1's point mass) and a Background (de Sitter). The premises are not vacuous.
10. **Independence** `FPC1.T7a_kappa_free`: for every kappa' > 0 and either footing there is a model of everything
    except the vacuum principle (X = 5.41 kept, cap, AQUAL, sphere, background) with a0 = kappa' c sqrt(G rho); in it
    the vacuum principle holds iff kappa' = 1/2. `T7b_X_Lstar_free`: with `X_measured` dropped, every X' >= 0 and
    every L' > 0 satisfy all the principles, the vacuum principle included. Nothing else in the chain fixes kappa,
    X or L*.

Not in T6: lensing (P12's no-slip hypothesis is a per-call premise of `StaticSphere.lensing`, not a structure field;
it instantiates trivially but adds a postulate the frozen list did not name), rule 5's hot baryon fraction (P15),
rule 6's joint (P16), the solar-system PN rows (P13). They stand in DRV1 as before.

## Inputs

| input | kind | where |
|---|---|---|
| cap principle, 1/g_d = 1/g + 1/a0 | POSTULATE | `Core.cap` (`CapPrinciple`) |
| AQUAL class: flux mu_q(g/a0) g, F_q'(s) = mu_q(sqrt s), F_q continuous on [0, inf), F_q(0) = 0 | POSTULATE | `Core.μq`, `Fq`, `Fq_cont`, `Fq_zero`, `Fq_deriv` |
| vacuum principle (one steradian; c^2 = 2 a0 L) | POSTULATE (equivalent to kappa = 1/2) | `FirstPrinciples.vac` |
| footing (canonical / alt), never pooled | POSTULATE (P7) | `Core.footing` |
| P2 Euler-Lagrange (theorem of the action on spheres and bounded regions), P3 matter, P4 regularity | POSTULATE (P3, P4) | `CapSphere` fields |
| P9 conserved charge, P10 Friedmann | POSTULATE | `DRV1.Background` fields |
| P14 screen (radius key) | POSTULATE (form from the action's stiffness term, SKY1; key not in the action) | `FirstPrinciples.screen` |
| G | measured data | `Core.G` |
| c | measured data | `Core.c` |
| H0 | measured data | `Core.H0` |
| Omega_L | measured data | `Core.ΩΛ` |
| X = 5.41 | measured initial condition | `FirstPrinciples.X_measured` |
| L* | measured coupling | `Core.Lstar` |

## What is not derived

- (i) The vacuum principle is a postulate, and it is exactly equivalent to kappa = 1/2 (`T4_iff`, `T7a_kappa_free`;
  KFP1 T6; KME1). kappa = 1/2 is a consequence of a labelled postulate, not of the action. It stays FITTED on the
  gate card.
- (ii) X = 5.41 is a measured initial condition. Carl's decision (2026-12-10) reads 5.41 as free; G0b is recorded
  NO-GO (PROVEN). `T7b_X_Lstar_free` shows nothing in the chain fixes it.
- (iii) L* is a measured coupling. SKY1: the screen's form comes from the action's stiffness term; LSM1 and MCM1: no
  mechanism fixes its value. `T7b_X_Lstar_free` shows nothing in the chain fixes it.
- (iv) Rules 5 and 6 (P15, P16) are not consequences of the action and are not in this chain.
- (v) The cap principle and the AQUAL class are postulates too: FPC1 moves the choice from "this F" to "this cap",
  which is one line of algebra away from the law itself (`T1_cap_iff_law` is an iff). The law's form is a theorem of
  the cap principle, not of anything deeper.
- (vi) DRV1's five OPEN rows (S2b, S10c-disc, S12d, S13d, S14b) are worked by other lanes (SOB1, DRV1 A10) and are
  not touched here.

## Addendum A1 — the cosmology postulates from Einstein's equation, and the whole card

Addendum A1, 2026-12-10 (FROZEN_CRITERIA_A1.md, RESULT_A1.md). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. Lean file `FPC1_A1.lean` (imports `FPC1`,
`ELV1.Bianchi`); 13 theorems + 1 definition, axioms propext / Classical.choice / Quot.sound only, 0 sorryAx.

Postulates that became theorems, and from what:
- **P10 Friedmann**: from Einstein's equation on flat FRW in ELV1's form (`Gup = 8 pi G * TT`, G^00 = 3 (a'/a)^2 from
  ELV1's computed Einstein tensor): `friedmann_of_einstein`, `EinsteinFRW.friedmann`.
- **P8 rho_Lambda constant**: from Einstein's equation + ELV1's flat-FRW contracted Bianchi identity + the separate
  conservation of the non-Lambda sector (`lambda_const_of_einstein`): `EinsteinFRW.rhoL_const`, `rhoL_deriv_zero`.
- **a0 constant in time** (canonical tie on rho_Lambda): `EinsteinFRW.a0_const` (ELV1 `a0_const_of_einstein`).
- **P9's ODE** n' = -3 (a'/a) n: from the covariant conservation of the non-Lambda sector (ELV1 `conservation_iff`):
  `EinsteinFRW.conserved`.
- `EinsteinFRW.toBackground` builds DRV1's `Background` with every field proved; `EinsteinFRW.consistent` (de Sitter).
- `T8_full_chain`: T6's whole conclusion through `toBackground`, plus lensing (under P12), rule 5 (P15, 100/641),
  rule 6 (P16: join, continuity, monotonicity, counted once, v* falls), a0 in time (canonical; alt: rho_crit(H(t)) is
  the total density), and the solar rows (P13: alpha1, alpha2, c_T). `T8_consistent`: the premises are satisfiable.
- `null_slowness`: the weak-field null slowness is 1 - (Phi + Psi) within 20 (Phi^2 + Psi^2) for |Phi|, |Psi| <= 1/4.

What stays a postulate: Einstein's equation with this content (`efe`); the separate conservation of the non-Lambda
sector (covariant P9, `matter_conserved`); the clock sector's zero FRW stress (QX17B's identity
`ac2q_frw_stress_zero`, cited; the clock's covariant stress tensor is NOT in Lean); P12 no slip; P13 the clock's map
(and the Foster-Jacobson formulas, literature); P15 counted once; P16 the joint; the screen P14; the cap principle;
the AQUAL class; the vacuum principle (equivalent to kappa = 1/2); the footing (P7) and, on canonical, the
identification rho_Lambda(0) = Omega_L rho_crit(H0); Fermat's principle (literature).

## Addendum A2 — the screen link as a Yukawa-subtracted response

Addendum A2, 2026-12-10 (FROZEN_CRITERIA_A2.md, RESULT_A2.md). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. Lean file `FPC1_A2.lean` (imports `FPC1`,
`DRV1.Rules`, targeted Mathlib analysis); 37 theorems + 2 definitions, axioms propext / Classical.choice / Quot.sound
only, 0 sorryAx.

Scope: m depends on direction relative to the host field, so the isotropic 3-D statements are a model for one fixed
m, not the full anisotropic kernel; the per-direction factorisation and the planar kernel exp(-|x|/lam)/(2 lam) are
exact for SKY1's kernel; linear regime only.

Link 8 (10), the screen, now reads:
- **Stiffness term gamma_L F(Pi) (in the action; SKY1)** -> linear kernel m/(1 - m + q^2 m/2) ->
  `kernel_lorentzian`: chi0/(1 + lam^2 k^2), lam = L* sqrt(m/(2(1 - m))) (`lam_par_sq`, `lam_perp_sq`: SKY1's along /
  across lengths). The FORM is derived in the linear regime.
- Planar kernel exact: `planar_pos`, `planar_ode`, `planar_integral`. Radial (one fixed m): `u_radial_laplacian`
  (the phantom is a Yukawa-smeared point source), `yk_radial`.
- Point-mass excess gx = (G M chi0/r^2)(1 - (1 + r/lam) e^{-r/lam}): at most and tending to G M/L*^2 inside
  (`gx_le_inner`, `gx_inner_limit`, `gx_inner_value`), the unscreened G M chi0/r^2 recovered outside within
  (1 + N) e^{-N} for r >= N lam (`gx_deficit_le`, `gx_deficit_tendsto`).
- The P14 step is this curve's idealisation within those two bounds (`YukawaScreen.vs_step`), not exact; its edge
  L* is not the range lam (`lam_eq_Lstar_iff`: equal only at m = 2/3). `chain_screen_yukawa`: for every
  FirstPrinciples FP the Yukawa screen at FP's L* has `toP14 = FP.screen`, the step T6 uses, and the bounds hold with
  FP's G.
- **L* stays a measured coupling**: `Lstar_free` (every L' > 0), `mass_bij` and `mass_renames_Lstar` (a Yukawa mass
  hbar/(lam c) renames L*, it does not fix it). The khronon-mass reading L* = 1/mu_K is excluded by LSM1 M1, and a mass
  term has the opposite sign (MUTATE A2-M3).

The P14 row in the inputs table is unchanged in kind (POSTULATE for the key / radius form, FITTED for L*); its form
column now points to `FPC1_A2.lean` besides SKY1.

## Addendum A3 (2026-12-10): SSG1's star hedgehog reconciled

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. Criteria `FROZEN_CRITERIA_A3.md`;
full text `RESOLUTION_SSG1_A3.md`; Lean `FPC1_A3.lean` (standalone, 17 theorems, axioms propext / Classical.choice /
Quot.sound only, 0 sorryAx; MUTATE A3-M1 fails, exit 1).

**SAME QUANTITY, DIFFERENT VARIABLES.** SSG1's G M/(nu L*^2) is the hedgehog of the auxiliary field grad psi, with
SSG1's "nu" = the kernel slope m (m_par = 1/(1+x0)^2 for its bound), not the law's boost. The G M/L*^2 of SKY1, A2's
Y4 and QX17C / C6P is the phantom's own field Y. Since Y = m grad phi in the linear regime, hedgehog_Y = m x
hedgehog_psi (`map_Y_eq_m_psi`); SSG1's printed `hedgehog_over_x0` is G M/(m_par L*^2)/x0 in all 16 rows
(`ssg1_printed_is_psi_par`). Link 8's inner value G M/L*^2 (A2 `gx_inner_limit`) stands for the observable excess; no
graded number on the record used the wrong one; no erratum candidate.

## Addendum A4 (2026-12-10): the khronon charge's conservation at function level

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. Criteria
`FROZEN_CRITERIA_A4.md`; full text `RESULT_A4.md`; Lean `FPC1_A4.lean` (standalone, 95 theorems, axioms propext /
Classical.choice / Quot.sound only, no sorry-axiom line; twins A4-M1/M2/M3 each exit 1); sympy cross-check
`fpc1_a4_check.py` (C1-C4 residual 0, twins non-zero).

**C1 PROVED, C2 PROVED, C3 PROVED** (hypotheses: Phi, xi, chi C^∞; no mixed-partial assumption, symmetry derived
where used). With ELxi derived from ZBS2's Lagrangian (jet partials by `HasDerivAt`, standard second-order formula),
d_t N + div(xi_i N) + EL_xi = 0 holds identically in 1+1 and 3+1 (`xi_conservation_1p1`, `xi_conservation_3p1`;
doubled `2 (...) + EL_xi[2L] = 0`), and EL_Phi = Lap Phi/K - rho_b - N (`phi_source_1p1`, `phi_source_3p1`).
**C4**: SPINE3's F1 stayed OPEN because its jet `dL/dxi_x` carries xi_xxx where the derived partial has xi_xx; the
residual is exactly d_x[(psi_x - chi_x)(xi_xxx - xi_xx)]/K (`spine3_residual`, non-zero on an explicit field).
Effect on the chain: the local (weak-field, flat) conservation of the charge is now a theorem of the action, not a
symbolic check. Link 8's FRW dilution a^-3 (P9) and the clock sector's zero FRW stress stay cited steps; the inputs
table is unchanged in kind; kappa, 5.41 and L* untouched.

## Addendum A5 — the action's static equation and the law (the link P7 -> P1)

Addendum A5, 2026-12-10 (FROZEN_CRITERIA_A5.md, RESULT_A5.md, DEPARTURES_A5.md). Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. The link uses no
footing. Lean file `FPC1_A5.lean` (imports `FPC1`, `ELV1.Radial`); 34 theorems + 2 definitions, axioms propext /
Classical.choice / Quot.sound only, 0 sorryAx; three MUTATE twins fail.

- **Start.** The Lean starts at the static weak functional of action (A),
  L_static = -(a0^2/K) Fj(|grad Phi|^2/a0^2) + mu_K^2 (Phi + C)^2/(2K) - rho Phi, Fj = F/2 (`Fj_eq_half_F`). The
  reduction from the covariant action (A) to L_static (QX17; JOINTS J3's sympy check) is CITED, not formalised.
- **The equation (derived, not defined).** `ELplanar_iff`, `ELsph_iff`: the Euler-Lagrange expression of L_static
  vanishes iff div[muB(|grad Phi|/a0) grad Phi] + mu_K^2 (Phi + C) = K rho (planar; spherical with the r^2 measure).
  The mass term has the + (Helmholtz) sign; the Yukawa-sign twin fails.
- **The law, given the condition.** `L3_law`, `L5_link`: with the cold term absent and spherical symmetry (stated
  hypotheses: the spherical equation at every r > 0, g > 0 differentiable, the enclosed-mass relation, the centre
  condition), g_N = muB(g/a0) g = g^2/(a0 + g) and the cap identity holds. The cap is then a theorem of the action's
  static sector. Spherical symmetry is a hypothesis: in three dimensions without symmetry the law holds only up to a
  curl field (HLZ1's numerical bounds), which this addendum does not treat.
- **The condition is necessary.** `L5_aqual_iff_cold`, `L5_cold_iff_muK_zero`: given the equation, the AQUAL form
  holds on a region iff the cold term is absent there, and for a field with g > 0 that means mu_K = 0 on the region;
  no constant C can do it (`L4_half_gap`). `L5_P16_not_enough`: DRV1's `P16Joint` fields do not contain the
  condition. `ColdTermAbsent` is rule 6 written at the level of the static equation, and action (A), which has one
  constant mu_K, cannot produce it.
- **Size when the term is kept** (dimensionless potential Phi/c^2 on both sides; `fpc1_a5_si.py`): the bound
  mu_K^2 (v/c)^2/2 against 4 pi G rho_b/c^2 is above 4e12 at mu_K = 1e9 per Mpc (`L4_P9_ratio`), above 3e8 at the BBN
  floor 8.89e6 per Mpc (`L4_BBN_ratio`), and below 2e-8 at 0.063 per Mpc (`L4_KiDS_ratio`, control).
- **Premises are equivalent.** `L5_converse`: within the AQUAL class the cap principle holds iff the function is
  action (A)'s F. "The cap" and "action (A)'s F" are the same premise in two forms.

The link P7 -> P1 is therefore closed GIVEN rule 6's condition, and cannot be closed without it.

## Addendum A6 (2026-12-10): the clock composite's sign

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Full text: `RESULT_A6.md`; criteria `FROZEN_CRITERIA_A6.md`.

- The covariant clock scalar (QX17's Q, tau = t + xi) gives psi = -ln Q = Phi - xi_t + |grad xi|^2/2 (sympy,
  1+1 and 3+1). ZBS2's script, and A4 after it, used Phi - xi_t - |grad xi|^2/2.
- With psi = Phi + s_t xi_t + s_q |grad xi|^2/2: EL_xi = d_t(s_t N) + d_x(s_q xi_x N) (`xi_EL_general`, every real
  s_t, s_q). The Poisson source is +N for every sign pair (`phi_source_general`). The charge moves with
  v = s_t s_q xi_x and obeys v_t + v v_x = s_q (psi_x - Phi_x) (`dust_euler`). A plane wave about a uniform N0 has
  omega^2 (k^2 + mu^2) = -s_q sigma K N0 mu^2 (`disp_law_kept`). For sigma N0 > 0 it grows iff s_q = +1
  (`jeans_iff_sq_plus`).
- Words: **C5: TILT SIGN SLIP IN ZBS2**. With the corrected composite, the charge falls into wells and moves with the
  leaf normal, v = -xi_x (`xi_conservation_covariant`). **Action (A) / v3s: RECORD COMPOSITE ATTRACTIVE AS USED**
  (FLH1 / JSS1 / SMF1: Y = theta_t + theta_x^2/2 + Phi, s_q = +1). The record's dust dispersions are all s_q = +1.
- A4's C1 stays a correct identity of the slipped Lagrangian. No graded number found depends on the sign. The forward
  text is in RESULT_A6.md under "ERRATUM CANDIDATE, awaits Carl's decision".

## Closing addendum A7 (2026-12-10): the chain closed as one implication

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Criteria `FROZEN_CRITERIA_CLOSED.md`; page `CLOSED_CHAIN.md`; result `RESULT_CLOSED.md`; Lean `FPC1_CLOSED.lean`.

- Word: **CHAIN CLOSED (CONDITIONAL)**. One structure `FPC1Closed.ClosedPremises` (82 fields: PRINCIPLE 15, RULE 2,
  MEASURED 8, CITED STEP 2, EXISTENCE / REGULARITY 55; `fpc1_closed_premises.out`) and one master
  `closed_chain : T8Holds ∧ ScreenHolds ∧ ActionLawHolds ∧ ClockHolds ∧ KappaHolds ∧ ScopeHolds`, built from
  `T8_full_chain`, `chain_screen_yukawa`, `L5_link`, `L5_converse`, A6's covariant conservation and Jeans sign,
  `T4_kappa_half`, `T4_iff`; standard axioms only, 0 sorryAx; joint witness `closed_consistent` on each footing; twins
  C-M1/M2/M3 fail.
- Link 7 changes in kind: the static sphere is BUILT from the action's spherical solution with `ColdTermAbsent`
  (`ClosedPremises.capSphere`), so P2 is a theorem of (A)'s static sector here; P3 / P4 stay EXISTENCE / REGULARITY.
- M5: JSS1's first-order reduction has theta EL = d_t(rho + P_x) + d_x(theta_x (rho + P_x)) (`theta_EL`).
- This is a closed implication chain, not a derivation of its premises. The vacuum postulate is equivalent to
  kappa = 1/2. 5.41 and L* are measured. Rules 5 and 6 are inputs, and action (A) cannot produce rule 6's condition
  (A5). kappa = 1/2, 5.41 and L* stay FITTED on the gate card. The gate card itself (data comparison) is outside the
  Lean. DRV1's five OPEN rows are untouched; the master uses none of their residuals beyond the EXISTENCE premise
  (S2b, spherical only) and the cited PN formulas (S12d's cited part).

## Black-hole addendum A8 (2026-12-10)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Criteria `FROZEN_CRITERIA_BH.md`; result `RESULT_BH.md`; Lean `FPC1_BH.lean` (namespace `FPC1BH`).

- Word: **BLACK-HOLE SECTOR ADDED (CONDITIONAL)**. One premise structure `BHPremises P` (18 fields + 2 nested), one
  master `closed_chain_bh P B : (closed_chain's conclusion, unaltered) ∧ BHHolds P B`; 61 declarations, standard
  axioms only, 0 sorryAx; joint witness per footing `bh_consistent`; twins B-M1/M2/M3 fail.
- New link: the reduced field equations of action (A) on the falling clock (BHS1, sympy) are a CITED STEP field;
  from them and the hole's mass the Lean derives Schwarzschild-de Sitter (`sds_of_fe`), then the Killing and sound
  horizons, u_t = -1, photon sphere 3m and b_c = 3 sqrt 3 m (shift 0), r_M at the chain's a0 on its footing, and
  BHR1's relations as algebra (BHS1 and BHR1 theorems imported unedited).
- New link in the weak field (A6's covariant composite): the falling clock (psi = 0, Hamilton-Jacobi) has no
  stiffness charge for every mu_K, psi_x = 0 and free-fall dust; the held clock has psi = Phi + C and stiffness charge
  -mu_K^2 (Phi + C)/K; no static clock has the law on and the cold term absent unless mu_K = 0.
- The hole is SdS on the falling clock by a cited (sympy) reduction, not by a Lean derivation of the field equations;
  on that clock the law is off; the join of the falling clock near the hole with the held clock where the law acts is
  OPEN (BHS1; the same missing piece as the post-Newtonian lane's held clock); the black-hole data rows are consistency
  rows with no form-B-only signal, and BHR1's low-sigma row stays in tension as that lane graded it; the data
  comparison is outside the Lean.

## Addenda A9 to A16 (2026-12-10)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

- A9 (`FPC1_A9.lean`, `RESULT_A9.md`): **SPHERICAL EXISTENCE PROVED (for the stated class).** The static spherical
  solution of the action's EL is constructed from a continuous density with SuppAtZero (cold term absent only);
  uniqueness with equal central mass; `closedPremises_of_density_fp` builds A7's premises with mu_K := 0 (rule 6).
- A10 (`FPC1_A10.lean`, `RESULT_A10.md`): **CLOCK ON FRW DERIVED (minisuperspace).** From L = N a^3 f(tau'/N): charge
  a^3 n conserved, continuity, the record's f gives dust plus a stiff a^-6 part; the share is constant, its value is
  an initial condition.
- A11 (`FPC1_A11.lean`, `RESULT_A11.md`): **HELD-CLOCK CLASS STATEMENT PROVED. L1 PROVED (C1 = 13). L6 PROVED.** On a
  held clock the cold term is absent iff f' is flat on the spanned rate interval (quadratic: iff mu = 0).
- A12 (`FPC1_A12.lean`, `RESULT_A12.md`): **JEANS RELATION DERIVED (in A6's regime: chi not perturbed, its own
  equation not solved).** Growth iff s_q = +1; the rate halves at k = mu for every N0.
- A13 (`FPC1_A13.lean`, `RESULT_A13.md`): **BACKGROUND ON AN INTERVAL PROVED (with a matter witness); I1 PROVED.**
  A global `EinsteinFRW` has no positive matter density (`no_global_matter`); `EinsteinFRWOn I` and a dust + Lambda
  solution on (tb, inf).
- A14 (`FPC1_A14.lean`, `RESULT_A14.md`): **CLOCK ON FRW LOCALISED.** A10's results on an open preconnected time set.
- A15 (FS) (`FPC1_FS.lean`, `RESULT_FS.md`): **STATIC SECTOR REASSEMBLED (CONDITIONAL).** `StaticPremises` (45
  fields), the static conclusion for every background slot, the one-stiffness seam stated.
- A16 (FULL) (`FPC1_FULL.lean`, `RESULT_FULL.md`, `FULL_CHAIN.md`): **FULL CHAIN CLOSED (CONDITIONAL, with a matter
  witness).** One `FullPremises` (73 fields), one master `full_chain` (background on I built, the clock on it, the
  static sector, the seam at the background's stiffness, the Jeans relation, A7's scope block), a witness with matter
  and an explicit clock per footing; twins U-M1/M2/M3 fail.

These addenda add theorems; no link above is relabelled and no word above changes. Rules 5 and 6 stay inputs.
