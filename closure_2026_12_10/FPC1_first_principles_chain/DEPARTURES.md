# FPC1 DEPARTURES from FROZEN_CRITERIA.md

Lane FPC1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.

- D1 (T5 structure): the AQUAL class (mu_q, F_q with continuity, F_q(0) = 0, F_q' = mu_q(sqrt s)) and the cap
  principle are fields of the structure (`Core`), so T2 and T3 apply to the theory's own response and Lagrangian.
  `Core` also carries `a0_pos` (it follows from the vacuum principle, but the core without it needs it) and
  `X_nonneg`. `FirstPrinciples` = `Core` + `X_measured` + `vac`. A strengthening, not a weakening.
- D2 (T6 sphere): T6 takes `FPC1.CapSphere` (DRV1's `StaticSphere` with the response left open) instead of a
  `DRV1.StaticSphere`, and converts it with `CapSphere.toStatic` once T2 fixes the response. Every DRV1 statement
  is then applied unchanged. `ofStatic` gives the reverse map, so the two are interchangeable at mu_q = muB.
- D3 (T3 form): the derivative hypothesis is `muB (Real.sqrt s)`, which is definitionally DRV1's
  `F_hasDeriv` form sqrt s / (1 + sqrt s) (`F_hasDeriv_muB` is `F_hasDeriv` itself).
- D4 (T6 scope): lensing (`StaticSphere.lensing`) is left out because it needs P12's no-slip as a per-call
  hypothesis, which the frozen input list did not name; P13 (PN), P15 (rule 5) and P16 (rule 6) are also out. All
  stand in DRV1 unchanged. The screen is instantiated (`P14Screen`).
- D5 (files): the MUTATE twins are three files under `mutate/` (`FPC1_MUTATE_M1/M2/M3.lean`) rather than one
  `FPC1_MUTATE.lean`, so one failure cannot mask another. M3's first draft failed also at a twin-construction
  artefact (a rewrite on a non-normalised derivative); fixed so each twin fails only at its false step.

## Addendum A1

Addendum A1, 2026-12-10 (FROZEN_CRITERIA_A1.md). Carl's decision (2026-12-10). Information only; adopts nothing;
changes no gate word.

- DA1-1 (EinsteinFRW fields): besides the frozen list, `G_pos` (k = 8 pi G must be nonzero for ELV1's
  `conservation_of_einstein`), `X_nonneg` (to cancel 1 + X when the conserved charge's ODE is read off the non-Lambda
  sector) and `a_zero` (normalisation, as in Background). rho_L is a function of time with derivative rho_L'; its
  constancy is a theorem and `toBackground` sets Background's constant rho_L to rho_L(0).
- DA1-2 (P9): Background's `conserved` follows from the named POSTULATE `matter_conserved` (covariant conservation of
  the non-Lambda sector), not from Einstein's equation alone: Einstein + Bianchi give only total conservation. P9 is
  restated covariantly, and its ODE form is then a theorem (ELV1's computed connection). That the clock sector adds
  only the pressureless X n is part of the content written into `efe` (QX17B's identity cited, the clock's covariant
  stress tensor not in Lean).
- DA1-3 (T8 form): T6's conclusion is restated verbatim as the Prop `T6Holds FP S B` and proved by `T6_chain`.
- DA1-4 (rule 6): joints are tied to the theory by J.H0 = FP.H0 and the cold total X M_b; `monotone_slow` added;
  `lensing_inside` left out (a fixed-form identity, not tied to a system; it stands in DRV1).
- DA1-5 (P13): the postulate is named as `P13ClockMap` (c1 = K_B, c3 = -K_B, c4 = c14 - K_B) and DRV1's statements
  are applied after substitution; `alpha2_zero_locus` left out (it is about the closed form, not a row). P-aether
  stays literature.
- DA1-6 (a0 in time): on canonical, the identification rho_L(0) = Omega_L rho_crit(H0) is a named hypothesis inside
  the conjunct (a datum identification). On alt nothing time-dependent is proved beyond rho_crit(H(t)) = total density.
- DA1-7 (T5): C = 20; the metric is written ds^2 = -(1 + 2 Phi) dt^2 + (1 - 2 Psi) dx^2 (DRV1.Lensing swaps the
  names; Phi + Psi is the same). The scratch-olean route worked (`--root=<lane>`); no self-contained fallback needed.

## Addendum A2

Addendum A2, 2026-12-10 (FROZEN_CRITERIA_A2.md). Carl's decision (2026-12-10). Information only; adopts nothing;
changes no gate word. Scope: the isotropic 3-D statements are a model for one fixed m (m depends on direction relative
to the host field); the per-direction factorisation and the planar kernel are exact for SKY1's kernel; linear regime.

- DA2-1 (the reading): no error found. chi0/(2 lam^2) = 1/L*^2, the sign of the Yukawa (subtracted), and SKY1's m
  values (1/(1+x)^2 along, 1/(1+x) across, read from SKY1.lean) all hold as stated; re-proved here, not imported
  (SKY1.lean imports bare Mathlib).
- DA2-2 (imports): besides DRV1.Rules and Mathlib analysis modules, `FPC1_A2.lean` imports `FPC1` (scratch olean
  outside the repo, as A1) for the wiring theorem `chain_screen_yukawa`; the MUTATE twins import `FPC1_A2` the same way
  (not self-contained).
- DA2-3 (Y2): the unit integral was proved, so the alternative (jump of s' at 0) was not separately stated.
- DA2-4 (Y3): u, u', u'' are written for every r != 0 with explicit HasDerivAt; Y3(b) is stated with
  deriv (deriv u) at r > 0. The value of u at r = 0 (Lean's division by zero) plays no role.
- DA2-5 (Y4(b)): the limit is a squeeze with an added lower bound gx >= A/(2 lam^2) - A r/(3 lam^3) (`gx_ge_inner`,
  from 1 - (1+t)e^{-t} >= t^2/2 - t^3/3). Y4(a)'s "gx r" is read as gx(r).
- DA2-6 (Y5): the inside bound is proved at every r > 0, not only r < L*; the outside statement is the one-sided
  0 <= A/r^2 - gx <= (1+N)e^{-N} A/r^2 (gx < A/r^2 always). Added `lam_eq_Lstar_iff` (range = step radius only at
  m = 2/3). The step's outside value is the nonlinear law nu g_N, the Yukawa comparison is with the linear excess
  chi0 g_N; they are compared only in the linear regime.
- DA2-7 (extras): helper theorems beyond the frozen list (`lam_sq`, `lam_pos`, `chi0_pos`, `f_bounds`, `f_le_half_sq`,
  `f_ge`, `tail_antitone`, `yk_hasDerivAt`, `ykp_hasDerivAt`, `up_hasDerivAt`, `deriv_u`, `gx_inner_value`) and the
  wiring `chainYukawa`, `chain_screen_yukawa`. Record mismatch flagged, not resolved: SSG1's hedgehog G M/(nu L*^2)
  against G M/L*^2 here and in SKY1/C6.

## Addendum A3 (2026-12-10)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
- DA3-1: `FPC1_A3.lean` is standalone (targeted Mathlib imports, no lane imports); FPC1 A2's lam^2 and chi0 are
  restated as defs (`lamSq`, `chi0`) rather than imported, so `A2_inner_is_Y` re-proves A2's chi0/(2 lam^2) = 1/L^2
  in its own variables.
- DA3-2: the 1/k^4 <-> -r/(8 pi) Fourier step (a large-q kernel c/q^2 gives a constant hedgehog G M c/(2 L*^2)) is
  not certified; `hedgehogOf` encodes it as a definition and `quartic_green_radial` checks only its radial form.
- DA3-3: `psi_q0` carries the extra hypothesis m < 1 (needed for 1 - m != 0); extras beyond the frozen list:
  `chi_q0`, `psi_q0`, `psi_perp_le_par`, `boost_reading_lt_Y`, `boost_reading_lt_printed`, helper `den_pos`,
  `q2_kernel`.
- DA3-4: the numerical check read SSG1's committed json (`scales_0.5`) with a few lines of arithmetic; no script was
  committed and no solver was run. The A2 flag ("SSG1's hedgehog G M/(nu L*^2) ... not resolved") is resolved by A3.

## Addendum A4 (2026-12-10)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
- DA4-1: smoothness is `ContDiff ℝ ∞` of the uncurried fields (C^4 would suffice); stated, not weakened further.
- DA4-2: the main statement is in ZBS2's normalisation (factor 1); the frozen "2 (d_t N + d_x J) + ELxi = 0" is the
  doubled-Lagrangian corollary `xi_conservation_1p1_doubled`, and twin A4-M2 plants factor 1 there.
- DA4-3: second jets are ordered partials (xi_xt = d_x d_t xi; nine d_i d_j xi in 3+1) rather than SPINE3's six
  symmetric slots with both halves; the EL carries the integration-by-parts order; `EL_order_free` (1+1) shows the
  other order gives the same expression via the derived `mixed_symm`. The 3+1 order-free statement is not proved
  separately.
- DA4-4: S W_Q and the chameleon density are single spectator slots (no xi or Phi jet); their own Euler-Lagrange
  equations are not formalised. ELxi is the pointwise EL expression; stationarity of the action => EL = 0 is ELV1's.
- DA4-5: extras beyond the frozen list: `zbs2_flux_eq`, `mixed_symm`, `EL_order_free`, `xi_conservation_1p1'`,
  `phi_source_3p1`, `g0_*`; the sympy script also prints C1-doubled, C2, C3 and the C4 residual identity rows.
- DA4-6: the twins import the main file's olean built into a scratch directory with `lean -R <lane dir> -o ...`
  (lean requires the root flag for a file outside the lake root); `lakefile.toml` untouched.
- DA4-7: the 3+1 SPINE3 partials `dL3_dxix/y/z` are read to carry the same extra derivative by inspection only.

## Addendum A6 (2026-12-10)

- DA6-1: G2 as briefed (d_t(s_t N) + d_x(s_q xi_x N) + EL_xi = 0) has the opposite sign on EL_xi to A4's
  normalisation. The theorem proved is EL_xi = s_t d_t N + s_q d_x(xi_x N) for all real s_t, s_q (`xi_EL_general`).
  It agrees with the brief on shell and contains A4's C1 as the case (-1, -1) (`xi_conservation_record`). This is
  not a weakening: the briefed form is false off shell (it would force EL_xi = 0 identically).
- DA6-2: G3 is stated over C for general M (`disp_iff`); M = k^2 + mu^2 (law term kept, chi frozen) and M = mu^2 (law
  term absent) are corollaries. sigma multiplies both the Poisson source and the constitutive relation, as a
  normalisation of N does. The link from the Lagrangian to `LinSys` is sympy (Part C, eight cases agree), not Lean.
- DA6-3: the covariant expansion of Q and the leaf-normal velocity are sympy only (Part A), to O(e^2) in the NR
  counting. The 3+1 general-sign G2 is not formalised.
- DA6-4: extras beyond the frozen list: `phi_source_general`, `charge_velocity`, `xi_conservation_record`,
  `dust_euler_theta`, `vel_record`, `vel_covariant`, `disp_law_absent`, `polytrope_sign`, `f0_covariant`; A4's
  section 1 helpers are copied (namespace FPC1A6), not imported.
- DA6-5: twins import the main file's olean built into a scratch directory (as A4); `lakefile.toml` untouched.

## Closing addendum A7 (2026-12-10)

- DC-1: the static sphere is not a separate premise field: `ClosedPremises.capSphere` builds T6 / T8's `CapSphere`
  from A5's `SphData` with `ColdTermAbsent`, the ties a0 = a0 and K = 4 pi G, and two positivity fields (`cap_EL`).
  The "same solution" tie is a construction, not a premise. No target weakened.
- DC-2: a sixth P-independent block `ScopeHolds` carries links 9 and 10, A1-T5, A5's L4 sizes and M5 inside the master.
- DC-3: `lake env` resets LEAN_PATH; with it, a byte-identical copy of `FPC1.olean` left in the shared build directory
  by another session was used silently. `build_closed.sh` calls the lean binary with LEAN_PATH = scratch + lake's path.
  The shared build directory is not touched.
- DC-4: the P14 step, rule 5, rule 6's joint, the clock map and the Foster-Jacobson formulas enter as DRV1 definitions
  or as hypotheses inside the conclusion (as in T8), not as fields; named in CLOSED_CHAIN.md's ledger.
- DC-5: the slope m is typed RULE (screen key, Yukawa form); a0 is typed with the vacuum postulate.
- DC-6: the joint witness is placeholder data (de Sitter with n = 0, unit-gradient sphere, A6's polynomial clock
  fields); `A.Λ`, `A.C` and the clock fields are not tied to the background or the sphere.
- DC-7: M5 (stretch) done in Lean (`theta_EL`), jet slots copied in A6's pattern, A6's `dt`, `dx`, `Sm` reused.

## Black-hole addendum A8 (2026-12-10)

- DBH-1: during this addendum another session's uncommitted work changed the umbrella `BHS1.lean` (it now imports a
  new `BHS1.Join` not in the commit). A8 imports the three committed modules `BHS1.Stealth`, `BHS1.Horizons`,
  `BHS1.FarZone` directly, compiled unedited into the scratch directory; BHR1.lean is compiled unedited as module
  `BHR1`. Nothing of BHS1 / BHR1 is restated; every reused statement is an imported theorem.
- DBH-2: the CITED STEP is the reduction, not its solution: `StealthEqs` states that on the falling clock at j1 = 0 the
  reduced EL of (A) are r F' + F - 1 + Lambda r^2 = 0 and N = F. Schwarzschild-de Sitter is then DERIVED in Lean
  (`sds_of_fe`) with the hole's mass read at one radius (`mass_at`, MEASURED). The stealth residual formulas
  (`bhs1_derive.out` line 9) are quoted in the docstring, not fields. That the clock equation is "charge flux
  constant" (BHS1 4e) is cited; the Lean proves the flux is 0.
- DBH-3: the falling branch near the hole (Q = 1 on the exterior) and q = 1 are RULE fields (a choice of solution,
  BHS1 D7); no uniqueness is claimed; the held branch is the alternative (B3) and the join stays OPEN.
- DBH-4: Lambda is a free non-negative field, not tied to A7's background; horizon, sound-horizon and photon-sphere
  locations are proved at Lambda = 0 (BHS1's own scope); for every Lambda only N = 0 iff f = 0.
- DBH-5: B3 is global on (t, x) (A6's 1+1 carrier); the spherical-region form is A5's re-export. "Law on" is read as
  psi_x != 0 somewhere. On the falling branch the clock contributes nothing to the law's source (psi_x = psi_xx = 0);
  A6's N then equals -chi_xx/K, the auxiliary chi's own part (zero if chi is frozen at 0). The weak-field carrier and
  the hole's clock are linked by psi = -ln Q (A6 Part A, sympy), not by a Lean map.
- DBH-6: statement differences found, none of substance: BHS1 `killing_horizon` is f(2M) = 0 at Lambda = 0 only
  (uniqueness here via `sound_horizon_unique` at c_s = 1); `photon_sphere` is the numerator at 3M (the derivative and
  its unique zero on r > 2m are proved here, `photon_crit`); `ut_ne_zero` is generic algebra in q, Q; BHR1 `Q_eq` is
  (G M/a0)/(G M/sigma^2)^2 = sigma^4/(G M a0), combined here with BHS1 `rM_sq`. No BHS1 / BHR1 file edited.

## Addenda A9 to A16 (2026-12-10)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

- Departures of each addendum are in its RESULT file's "Departures" section: `RESULT_A9.md`, `RESULT_A10.md`,
  `RESULT_A11.md`, `RESULT_A12.md`, `RESULT_A13.md`, `RESULT_A14.md`, `RESULT_FS.md`, `RESULT_FULL.md`.
- A16's own (DU-1 to DU-6 in `RESULT_FULL.md`): extra lemmas and conjuncts (`K_pos`, `fq_same`, `charge_eq`,
  `full_static_of_closed`, `fullWitness_fields`; nb = the background's n, full conservation, eps / p in
  `ClockFRWHolds`; `jeans_locked` in `JeansHolds`; `ScopeHolds` in `full_chain`; 0 < X in `full_consistent`);
  BHHolds as the separate `full_chain_bh`; the background's matter density is read off Einstein's content and equals
  nb only through `baryons`; the seam uses A11's `fq`, equal to A10's by rfl; the witness's rate is written with
  sinh^2 and matched to the charge by `charge_w`; the static and background witnesses share only G, H0, X, a0;
  rho_L is a free function whose constancy is a theorem. A15's carrier still carries A7's global background slot,
  which its static conclusion does not read.
