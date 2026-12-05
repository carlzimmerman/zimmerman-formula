# AFS1 inventory: what the record's earlier law searches covered, and what a search run today can add

> Written before any criterion is frozen, any search is run or any fit is made. Information only. kappa = 1/2 and 5.41
> FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. The registered Gaia DR4 wide-binary label is UNDECIDED on
> both footings; this lane does not touch the wide-binary pairs. A hit of a symbolic search is a description of data,
> not a theory; a null applies to the searched grammar, leaves and run length only.

The owner's request (2026-12-05): "at this point we just need to go back to the [AI Feynman] technique of brute forcing
equations and variables and symbolic regression techniques to find the final theory.. please launch a new lane on this
with opus 5.5 to crank it computationally". His addition the same evening: "using the 15 or 16 gates as benchmarks for
the flow".

What the adopted form lacks (`closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md`
sections 4-7): rules 5 and 6 (where the cold component sits in collapsed systems) are stated on top of the action, not
solutions of it, so G0 FAILS; the gate count is 10 PASSES / 5 FAILS (G0, G2, G10, G11, G13) / 1 NOT DECIDED (G15), by
the owner's G8 decision. The open piece a symbolic search can address is a LAYOUT LAW: one closed form, from data, for
how much extra gravity a collapsed system shows as a function of its measurable baryonic properties.

## 1. The record's earlier searches (read 2026-12-05; paths relative to the repository root)

| lane | target | data (search / holdout) | leaves | operators, size cap | run length | controls | acceptance | verdict (record's words) | what it did NOT search |
|---|---|---|---|---|---|---|---|---|---|
| BF1 `rebuild_2026_10_22/BF1_exhaustive_law_search/` | one zero-float H lifting the bare law on clusters, sparing discs; wrappers W1 law(g_b, a0 H), W2 law(g_b H, a0), W3 law(g_b, a0) H | odd SPARC names (Q < 3, inc >= 30, Upsilon 0.5 / 0.7) + X-COP clusters 0, 2, 4, 6 at x <= 0.75 / even SPARC, other X-COP, LITTLE THINGS, groups, keys, Local Group, MW, DiskMass | y = g_b/a0, ell = r a0/c^2, f (gas share) | constants 1, 2, 1/2, pi; sqrt, log1p, 1/(1+x), square; + - * /; L2 capped at 150,000 (26,469 reached), L3 and L4 (A1) streamed | 2.1e9 (L3), 7.5e11 (L4) expressions | scrambled (f, ell permuted on X-COP): 0 Stage 1; planted (1 + f) log1p(1/y) recovered exactly; known answer H = 1; MUTATE 0 | X-COP train \|mean\| <= 0.05, rms <= 0.10; SPARC rms <= 1.05 x the law's, \|median\| <= 0.03 | "NO HIT ... zero Stage 1 survivors at either level, same as the scrambled control"; near misses law x (0.7-1.4 + pi^2 g_gas/a0) break discs | fitted constants; any fourth leaf; incumbent the bare law, not form B |
| SY1 `rebuild_2026_10_22/SY1_free_constant_law_search/` | BF1's question with <= 2 fitted floats and profile-shape leaves | BF1's split; classes weighted equally; Stage 3 = RQ3 | y, ell, f, s = dlog g_b/dlog r, D = rho_b/rho_DE (= y(2+s)/(16 pi ell)); temperature, dispersion and every class label BANNED ("class-blind") | PySR, BF1's operators, maxsize 30; arm T <= 2 floats, arm Z 0; wrappers W1-W3 | 1500 iterations; 166 searches (48 real, 48 scrambled, 64 planted, 6 mutate) | planted P1-P3 recovered both arms; MUTATE 0; scrambled Stage 1 444 (T) and 97 (Z) against real 363 and 262 (`CONTROL_RESULTS_2026-11-05.md`) | BF1's gates 1-2, gate 3 holdouts, gate 4 LITTLE THINGS, gate 5 FG1 path, Stage 3 RQ3 (no computed row FAILS) | `sy1_real_read.out` lines 365, 728: both arms "HOLDS OUT, FAILS ACCEPTANCE" canonical, "X-COP AND DISCS ONLY" alt; every Stage 3 read REJECTED; front dominated by ell switches near r about 180 kpc ("clusters are big") | dispersion / temperature, external field, redshift, surface density, system mass; no refit at alt; off-front rules; bare-law incumbent |
| RQ3 `rebuild_2026_10_22/RQ3_acceptance_v2/` | not a search: 96-row acceptance harness for any g(Q) | SPARC, Upsilon, LITTLE THINGS, dwarfs, MW, DiskMass, TDG, DF2/DF4, globulars, ellipticals, groups, X-COP, 15 cluster keys, Bullet, planets | Q: gb, gg, gs, r, a0, sample, lgMb, S, r500 (labels tagged) | n/a | about 18 min per run, 1.6 GB, one thread | known answers 110/110; MUTATE a0 x 1.5 exits 1; clause twin exits 1 | PASS / FAIL / FORM-DEPENDENT / NOT COMPUTABLE; Bonferroni p_joint | Newton, the law, UX3's term, cold halo: all REJECTED | no rule-5 / rule-6 machinery in g(Q); its CRG1 inputs (`rebuild_2026_10_22/CRG1_clean_room_regrade/inputs/`) hold only MANIFEST.txt on disk today and must be rebuilt in a copy before it can run |
| AF1 `rebuild_2026_10_22/AF1_residual_search/` | which clean variable carries log10(g_obs/g_law) across samples; then PySR | SPARC 3166, LITTLE THINGS 19, 63 groups, X-COP 35, shear stacks, Local Group dwarfs 81, MW (Ou 2024); half by sha parity | Stage 2 basis: y, f, ell, G Sigma/a0, kT/mc^2, m_sys, gas and star y's, host x/d, M500, Hubble type; Stage 3 PySR: ly, ly_star, lell, m_sys | + - * /, exp, log, sqrt, square; maxsize 25, depth 10, floats free | 400 iterations, one seed (deep 4000) | Stage 2 planted FAILED; Stage 3 planted recovered; scrambled front about real; label control | Holm per footing, noise mock, leave-one-sample-out R^2, TRANSFERS in >= 5 of 7 samples, both footings | "No formula transfers. No clean variable carries the a0 law's residual across samples" | gas in Stage 3; temperature and environment across samples; bare-law incumbent |
| SR3 `rebuild_2026_10_22/SR3_gas_switch_form/` | cleaner H(gas) in law x H, free per-galaxy Upsilon | BF1's split | f, y, yg, ys | + - * /, sqrt, square, log1p, exp; maxsize 25; <= 2 floats | 300 iterations, one seed, 11 jobs | scrambled f as good as real; label control "CLEAN" beats real; planted FAILED | gates 1-4 with free Upsilon; RQ3 top 3 | "NO CLEAN FORM ... f here acts as a sample label"; RQ3 all REJECTED | non-gas leaves; bare-law incumbent |
| CFG854 `campaign_fresh_gravity/CFG854_dwarf_excess_symbolic_regression/` | log10 M_extra(< r_1/2) of satellite dwarfs | 19 dwarfs, MW / M31 swap | log M*, log r_1/2, [Fe/H], tau90 | + - * /, maxsize 12 | 60 iterations | planted linear law FAILED | test RMSE <= 0.8 x baseline | "LINEAR SUFFICES, but the power control FAILED" | unary operators, external field, other classes |
| CFG855 / CFG642 `campaign_fresh_gravity/` | pure-number forms for Omega_c/Omega_b | Planck values; random targets | small integers, pi, e, roots; Buckingham monomials | exhaustive (27,301 values; 2.6e6 monomials) | seconds | K1 / injections | percentile, FDR | "ORDINARY (numerology level)"; "CHANCE-LEVEL" | not a gravity-law search |
| SLS1 `closure_2026_11_19/SLS1_second_law_lensing_search/` | which property carries the early-type KiDS excess | KiDS host-free lenses (40,667) | four frozen hypothesis splits (neighbours, M_b tertiles, sSFR, environment) | n/a | 40 shuffles per null | shuffled nulls, plants | CARRIES / PART / NO POWER | H1, H3 "CARRIES PART"; H2 "NO POWER"; H4 "NO VERDICT" | dispersion, Sersic, size; no formula |
| NED2 `closure_2026_11_20/NED2_second_law_mutation_search/` and SLR1 `closure_2026_11_20/SLR1_second_law_requirements/` | stiffness key S(X/X_c) for a second-law action term, screened against SLR1's requirement rows (walls W1-W3, keep rows H1-H14, fix rows T1-T7) | requirement rows on FRW, static halos, KiDS, settled surfaces, Solar probe | nine quantities (law-halo density, rho_b, delta_b, time since latch, N_orb, Q-1, theta, A_c, t_H) | monomials of arity <= 3, powers +-3 .. +-1/2, five switch forms, one fitted X_c | 23,806 keys graded | calibration of hand keys; nonsense plants fail; twins bite | SLR1 rows in order | "SURVIVOR PENDING AUDIT"; after audit all PARTIAL (W1 ONLY), resting on an N-body layout | not a data fit; SLR1 section 4 bans potential depth and measured host properties as switches of an ACTION key |
| EFR1 `closure_2026_11_19/EFR1_external_field_rule_search/` | an external-field rule for form B fixing row 36 (DF2, DF4, NGC 147, IC 1613) | X1 per-system table (178 rows) and others | x_e, y, g_iso, x_e/g_iso, host speed, formation tag, r_J | 10 hand rules (R0 = form B) | n/a | KA1-6; MU1-2 | fixes row 36, breaks nothing | "NO EXTERNAL-FIELD RULE FIXES ROW 36" | SPARC, X-COP, groups, lenses not regraded; no formula search |
| FA2 / FA3 `closure_2026_11_07/` | local action (F(ell), Yukawa phantom, two-branch h) / nonlocal history actions | GB1 battery (SPARC, X-COP, groups, ellipticals, Coma UDGs, dSphs, KiDS, Solar), KiDS 59 lenses, SV5 web | ell = r/\|s\|, L2; tau, z_f, N_eff | oracle-binned F, ladders, sympy | minutes | KA, MUTATE | GB1 G1-G8, web row | "no local action found"; "No candidate survives" | not a data-driven grammar |
| KPE1 `closure_2026_11_30/KPE1_kappa_premise_engine/` | premises forcing kappa = 1/2 | symbolic | couplings, conversions, dressings | 2562 premises | 13 s | KA1-8, twins | exact candidate rule | no premise in the grammar forces kappa = 1/2 (kappa stays FITTED) | not a data search |
| DRX1 `closure_2026_12_02/DRX1_dr4_reframing_search/` | forecast where DR4 separates form B from LCDM | no DR4 data read | n/a | n/a | n/a | self red-team | >= 3 sigma to freeze | "Nothing reaches 3 sigma" | not a search |
| CDT1 `closure_2026_11_19/CDT1_charge_delivery_diffuse_systems/` | can form B's charge machinery give the HUD deficit | 105 HUDs, FRIDA, AGC 114905, SPARC controls | rule-5 boost fraction as f(M_b, R/r_M) | 3 frozen candidates + matched controls | seconds | KA1-2, MUTATE | both footings | "The record's charge machinery cannot produce the deficit"; HUDs -0.64 against matched SPARC +0.005 | size / surface density at fixed R/r_M, stellar fraction, age (its own named gap) |

Benchmarks read and not edited: the 45-row scorecard `closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md`; the
gate table `closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md` with the gate definitions in
`closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md` section 3; today's map
`closure_2026_12_05/LCT1_tests_that_split_the_law_from_lcdm/MAP.md` (row 6, RAR residuals against galaxy properties,
reads OPEN AND RUNNABLE ON DISK).

## 2. Across the earlier searches

- **Leaves used:** y, ell, f (and its y-split), s, D (BF1, SY1, SR3); AF1's Stage 2 basis (G Sigma/a0, kT/mc^2, m_sys,
  M500, z, host field, Hubble type), of which only ly, ly_star, lell, m_sys reached its PySR stage; CFG854's dwarf
  properties; EFR1's host-field quantities in ten hand rules; NED2's action-key quantities.
- **Search data used:** SPARC and X-COP (BF1, SY1, SR3); AF1's seven samples; CFG854's satellites. KiDS, ellipticals,
  HUDs, globulars, Bullet and planets appeared only as gates.
- **Incumbent:** every symbolic or brute-force law search (BF1, SY1, AF1, SR3, CFG854) wrapped or residualised the
  BARE law. Form B with rules 5 and 6 was the baseline only in hand-rule lanes (EFR1, CDT1).

## 3. What is new for a search run today

1. **The incumbent.** For the first time the formula to beat is form B WITH rules 5 and 6 as the record's graders
   implement them (rule 6's share cap on the law's halo for slow systems, the PD1/RB1 hot branch for clusters, the
   KRR1 layout for KiDS lenses), not the bare law. A layout law is graded on whether it replaces the two stated rules.
2. **System-level leaves built from baryons only, never offered to a law search:** the system's total baryonic mass
   expressed as the law's asymptotic speed against form B's own v*(0) (the hot / slow quantity rule 5 and rule 6 turn
   on, built without any observed speed); the radius in units of the law's own radius r_M = sqrt(G M_b/a0) (the
   coordinate rule 6's third caustic lives on); the Newtonian potential depth G M_b(<r)/(r c^2); the mean enclosed
   baryon density against rho_DE; the external Newtonian field where the record has one. SY1 banned dispersion and
   temperature because they are measured dynamical quantities; this lane keeps that ban (a dispersion or temperature
   encodes the observed gravity) and builds the hot / slow quantity from baryons instead.
3. **Search data that no law search has used:** the KiDS lensing RAR by mass bin (Brouwer+2021 Fig. 9, the points
   G11a grades), the 105 HI-rich UDGs and AGC 114905 (G10c), the seven X-ray ellipticals at 2-8 R_e (G10d), the
   Local Group dwarf spheroidals with host fields (X1 table), LITTLE THINGS, together with SPARC and X-COP in one
   class-weighted loss. The Gaia DR4 Milky Way curve
   (`dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/`, read only) is one system: it can only
   be held out and graded (G12), never searched on. The KiDS re-reads (KRR1, KSY1, HFG1) are ESD stacks with
   covariances; the lane grades on the record's RAR points and uses KRR1's form-B layout as the incumbent there.
4. **The gate table as the benchmark** (owner's addition): no earlier search graded its candidates on G0-G15.
5. **Operators:** a switch in log space (1/(1+10^-v)) and a softplus in log space (log10(1 + 10^v)), the natural
   forms of "a rule that turns on at a boundary", alongside + - * / and square.

**Honest limits, stated before any run.** The cluster gate G13's recorded sub-rows (RB1's retained fraction, ZN4's
outer shear, the Bullet, the groups' census) are properties of form B's share machinery or need the record's cluster
chains; a closed-form g at a point cannot be put through them unedited, so they will read NOT COMPUTED HERE (their
RQ3 analogues are read beside). G0, G1, G4, G5, G8, G9 need an action and read NOT COMPUTABLE FROM A FORMULA whatever
the formula is; G14 needs a Boltzmann run; G15 is the data's registered label and reads the same for every formula.
A regression cannot earn the owner's name for the theory, which needs every gate to pass with a certificate.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
