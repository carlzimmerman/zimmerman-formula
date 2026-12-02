# ARA3 red team, part 2: hostile referee report on ARA2 ("The Bare a0 Law Made Relativistic")

> Read: `closure_2026_12_03/ARA2_bare_law_relativistic_action/` README.md, DEPARTURES.md, FROZEN_CRITERIA.md,
> constraint_table.json, paper/ARA2_paper.tex, ara2_derive.py (whole file), ara2_derive.out, ara2_verify_si.out,
> q2_aqual_new.out. Not a gate, adopts nothing. The registered DR4 wide-binary label now exists and reads UNDECIDED on
> both footings (`outcome_map_dr4.out`, commit 8dd8f50f84); nothing here reads it as a pass or a fail. kappa = 1/2
> FITTED; footings never pooled. Literature is PROVISIONAL (arXiv abstract / HTML through a fetch tool). New numbers:
> `redteam_checks.py` -> `redteam_checks.out` (parts P1-P9).

## Verdict

**Major revision; do not deposit as written.** The Q2 arithmetic is sound and doubly checked (two codes within 0.5-1.0 %,
controls and a biting operator twin). But both halves of the title rest on one unstated premise: that the Sun and every
wide binary sit at rest in the clock field's frame and are stationary. The lane's own inventory (ARA1 row B6) and the
record's own khronon results (X15, CQ2 MOVE) say that premise fails for binaries and for moving sources. Page one also
carries a false GR claim and health words stronger than the literature on this exact class allows.

## What holds up

- |Q2| = 3.19e-26 / 3.58e-26 s^-2 at 1.778e-10 (6.13x / 6.89x Park; 3.54x / 3.98x Hees), reproduced by the record's
  solver within 0.5-1.0 % on a refined grid (`ara2_verify_si.out` V6); QUMOND sits 1.22-1.36x below AQUAL as the record
  reports. My SI re-check of the scale: a0^1.5 / sqrt(GM_sun) = 7.86e-26 s^-2 canonical, (3/2)(0.2705)(7.86e-26) =
  3.19e-26. Right **for the static limit as derived**.
- a0 = c^2 sqrt(Lambda / 32 pi) = (1/2) c sqrt(G rho_Lambda) is an identity; C = 12.988 and Lambda_in / Lambda = 0.7416
  reproduce; the Saturn pull 1.21e-24 m/s^2 reproduces (my P4 gives 1.26e-25 at 1 AU, 2.1e-23 of g_N).
- The static weak-field reduction (Phi = Psi; div[(1 + J') grad Phi] = 4 pi G rho with 1 + J' = mu) is correct for a
  static metric with the clock's leaves fixed to the static slices.
- W, S4, M, R, L2 are honestly NOT EVALUATED; the page-one first sentence states the Solar-System failure; D1 reports the
  twin that did not bite.

## Findings (severity: CRITICAL changes the title or the headline; HIGH changes a row or a page-one sentence;
## MEDIUM a missing caveat or an overclaim; LOW wording or process)

### 1. CRITICAL: the wide-binary prediction is not derived for binaries
- **Where.** Paper lines 53-54 ("Its slow, weak-field limit is exactly the registered wide-binary kernel, so its
  wide-binary prediction is the registered band"); title; README line 12; constraint_table row W ("Prediction = Arm A's
  band ... by limit (b)").
- **Problem.** Limit (b) is derived with the khronon's leaves fixed to static slices (`ara2_derive.py` line 158: "the
  khronon leaves are t = const"), i.e. the khronon perturbation pi = 0. Flanagan 2023 (arXiv:2302.14846, sec. III.2, V)
  shows pi = 0 is consistent only for stationary systems; for non-stationary systems near a0 the khronon gives
  order-unity corrections, and for binary stars specifically the khronon perturbation is nonzero (an elliptic equation
  in the rotating frame) and Kepler's third law differs from the MOND form. Blanchet & Skordis 2024 (arXiv:2404.06584)
  claim MOND "for stationary systems" only. **The lane's own inventory grades this parent "WB: DOES NOT REDUCE"**
  (`ARA1_arm_a_relativistic_inventory/INVENTORY.md` line 551; `lookups/lit_L2_aest_khronon_aether.md` line 25). None of
  ARA2's three changes (J, stiffness, dust) touches the khronon's non-stationary dynamics.
- **Fix.** Row W: "prediction NOT DERIVED for orbiting binaries (order-unity khronon correction, Flanagan 2023); Arm A's
  band is the static-limit value only". Remove the page-one bullet or make it conditional. Change the title.

### 2. CRITICAL: both headline numbers assume each system is at rest in the clock frame; the record's moving branch inverts them
- **Where.** Title; page one; rows S3 and W. The paper never mentions motion relative to the clock frame (grep of
  `ARA2_paper.tex` for "at rest", "moving", "stationary", "Flanagan", "X15": no hit).
- **Problem.** The action is the record's v3 with beta = 0 and the stiffness and dust removed. For that khronon sector
  the record found: "at beta = 0 a moving source does not carry its hedgehog. For any k.w != 0 the linear solution is GR
  with the bare G, and the limits beta -> 0+ and w -> 0 do not commute" (`covariant_push_2026_10_22/V3_FULL_PICTURE.md`
  lines 277-280, X15), with the capture radius r_cap = 2 G M_b / V^2 (H5, same file) and the sealed reading
  "V3S-MOVE ... gamma_r = 1, Newton exactly" (`cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md` line 15).
  Flanagan 2023 writes the khronon density as a fluid with velocity v_T = -grad pi (a continuity equation), not tied to
  matter, and disproves the conjecture that the foliation is the cosmological frame. Arithmetic (P5): a solar-mass
  system holds a phantom at r_M only if it moves slower than 0.47-0.55 km/s relative to the clock flow; the Sun moves
  ~18 km/s relative to the local standard of rest and 370 km/s relative to the CMB, and local stars move at 10-50 km/s
  relative to one another. In the moving branch S3 would read PASSES (no hedgehog, no Q2) and W would predict 1.000.
- **Consequence.** The honest headline is "in the REST reading the construction gives Arm A's static law and fails
  Cassini; in the MOVE reading it passes Cassini and predicts Newtonian wide binaries; which reading the action realises
  for the Sun and the pairs is not derived." ARA3's own criteria carry this caveat (section 7, last bullet); ARA2 does
  not.
- **Fix.** Report both readings in S3 and W, and state the premise on page one.

### 3. HIGH: "general relativity to one part in 10^3457 at the Earth's orbit" is false in the theory's own Galactic field
- **Where.** Paper line 55 (page one, "What it gets right"); section 4 (a) lines 120-121; row S1 ("departure from GR at
  1 AU 10^-3457"); row S2 ("delta g / g = 10^-2269 at Mars").
- **Problem.** 10^-3457 is the monopole tail of an ISOLATED Sun (`ara2_derive.py` G1 loop; `frac_tail` uses g_N alone).
  The Sun is never isolated in this theory: the paper's own S3 quadrupole is a non-GR tidal acceleration Q2 r at the
  planets. P3: Q2 r / g_N at 1 AU = 8.0e-13 (canonical) / 9.0e-13 (alt), about 3,400 orders of magnitude larger than the
  quoted departure; at Mars and Saturn (2/3) Q2 r = 4.9e-15 and 3.1e-14 m/s^2 (canonical), 3.5x and 4.4x the BOUNDS.md
  constant-radial numbers (not the same observable as those bounds, which assume a constant sunward pull, so S2's narrow
  PASS can stand, but the sentence cannot). The Lambda step alone is 2.1e-23 of g_N at 1 AU (P4). Row S1 also quotes a
  Newtonian-order tail as the PPN departure: gamma = 1 follows from Phi = Psi, but beta was never derived.
- **A non-physicist reading page one** sees "gets right: GR to 10^-3457" next to "gets wrong: the planets' orbits".
  Both refer to the same planets.
- **Fix.** "Around an isolated Sun the new term is exponentially small (10^-3457 at 1 AU). In the Milky Way's field the
  Sun's quadrupole makes a non-GR tidal pull at the planets of about 1e-12 of the Sun's gravity, six times what Cassini
  allows." Make S1's number gamma only.

### 4. HIGH: the health rows H1 and H2 claim more than the literature on this exact class allows
- **Where.** Rows H1, H2; README lines 38-39; `ara2_derive.py` H1, H2 (H2 is `check(..., True)`).
- **Problems.**
  - **H2 against its own frozen rule.** FROZEN_CRITERIA H2 requires ellipticity or positive gradient energy "on
    Minkowski, FRW and the static MOND background". On Minkowski and FRW, Y = 0 and mu(0) = 0. The static quadratic
    action there is 2|grad Psi|^2 - 4 grad Phi . grad Psi + 2|grad Phi|^2 = 2|grad(Phi - Psi)|^2 (J'(0) = -1): no
    gradient energy for Phi + Psi, and no linear solution with a source (the Psi equation gives Phi = Psi, the Phi
    equation then gives 0 = 4 pi G rho). The row's own note concedes "degenerate only at exactly zero field"; the two
    backgrounds the rule names are exactly that point. By the frozen rule the word is FAILS or NOT EVALUATED, not PASSES.
  - **H1 is a gauge statement and a vacuous pass.** "No time derivative of the lapse or khronon enters the J term" holds
    in the unitary gauge only. In Flanagan's slow-motion form the clock's time derivative enters through
    Xi = Phi - pi_dot + (1/2)|grad pi|^2. At beta = lambda = 0 the scalar speed is c_s^2 proportional to (beta + lambda)
    = 0 (Bonetti & Barausse 2015, arXiv:1502.05554), the strong-coupling scale goes to zero (GSS18 eq. 15 by
    substitution, quoted in ARA1 lookups line 25), the 1PN expansion at low acceleration is strongly coupled (BB15),
    Blanchet & Skordis 2024 find an omega = 0 scalar on Minkowski, and Flanagan 2023 reports instabilities about
    Minkowski. ARA1 graded this parent's health NOT DECIDED (INVENTORY.md line 561). "No wrong-sign kinetic term because
    there is no kinetic term" is not a health result.
  - **A possible ghost for this kernel (conditional).** If Flanagan's slow-motion kinetic matrix applies as the record's
    own `theory_2026/routeB_khronon/routeB_flanagan_betalambda_kinetic.py` transcribes it (longitudinal coefficient
    proportional to -f_B'', i.e. to 1 - d(x mu)/dx in AQUAL language; that script calls the flip of mu_exp at x = 1 a
    "RADIAL GHOST"), then for Arm A's mu the longitudinal coefficient is negative wherever g_N > 2.54 a0 (g > 3.19 a0),
    most negative -0.034 at g ~ 7 a0 (P1): inside about 5,000 AU of every Sun-like star and in the inner parts of
    galaxies. I did not derive the kinetic matrix from ARA2's action; this needs the lane's own derivation.
- **Fix.** H1 and H2: NOT DECIDED (as ARA1 graded the parent), with the strong-coupling and Minkowski-instability
  sources; derive the khronon's quadratic action in a general gauge on the static MOND background.

### 5. HIGH: stale against the record as of tonight
- **Where.** Paper lines 35-36 and section 1; row W ("By rule: the fit has no registered label").
- **Problem.** The label exists: UNDECIDED on both footings; sigma_sys(b) 0.0412 / 0.0300; sigma_tot 0.0629 / 0.0572
  (`outcome_map_dr4.out` lines 3-13, commit 8dd8f50f84). The distances the paper prints to Newton, +2.89 / +3.23
  sigma_fit, become +2.19 / +2.75 sigma_tot. The same file's A3 AQUAL anchor at the 2.078e-10 field (1.1448) is below
  Arm A's band floor.
- **Fix.** Rebuild page one, section 1 and row W from the labelled file before any deposit; quote sigma_tot distances
  first.

### 6. MEDIUM: row G ("c_T = c in the principal part on every background") is asserted, not derived as the criteria require
- **Where.** Row G; section 4 (c); `ara2_derive.py` T1, T2.
- **Problem.** T1 builds Y from a plain symbol vector with no derivatives and then checks that it contains no
  derivative: true by construction. T2, H2 and F1 are `check(label, True)`. With these, "all checks pass" (README line
  56) counts four non-tests among the 17 printed checks. Criterion (c) asks for c_T from the quadratic action on the static weak-field
  background with |grad Phi| ~ a0; that action, including tensor-scalar mixing through 2 A^i delta A_i, was not written.
  The conclusion is probably right: in khronometric theory c_T^2 = 1/(1 - beta) and beta = 0 here (BB15 eq. 13; GSS18;
  ARA1 row B6 GW).
- **Fix.** Cite the khronometric result as the source, say "Minkowski and FRW exactly; elsewhere at the eikonal level",
  and drop "every background" and "derived". Mark structural rows as structural, not as checks.

### 7. MEDIUM: lensing (L1) is shown for static lenses at rest in the clock frame only
- **Problem.** Phi = Psi comes from the same static reduction as limit (b). Real lenses (galaxies, clusters) move at
  hundreds of km/s relative to any cosmic frame, and BB15 find the gravitomagnetic potential proportional to
  1/(beta + lambda) at low acceleration: divergent here. Light deflection by a moving lens carries g_0i at order v/c;
  that term is not shown to be small. Phi = Psi does give light the phantom mass for a static lens, so "light and matter
  see one potential" holds there.
- **Fix.** "L1 PASSES for static lenses; moving lenses not shown (strongly coupled gravitomagnetic sector)."

### 8. MEDIUM: row R omits the theory-level problem
- **Problem.** BB15: with beta = lambda = 0 the 1PN terms can dominate the Newtonian ones in the rotation-curve regime
  (rotating discs have matter currents even when stationary). ARA1 row B6 RC reads NOT DECIDED (BB15 vs F23). Row R
  cites only the SPARC scoring status.
- **Fix.** Quote the theory-level caveat beside the data status.

### 9. MEDIUM: the page-one picture of the failure misleads
- **Where.** Paper lines 25-27: "bends the Sun's field at a few thousand times the Earth-Sun distance by 6.13 times ...
  more than the planets' orbits allow".
- **Problem.** The anomaly is made at 2,000-24,000 AU but is measured as a tidal field acting on the planets at 1-10 AU.
  A lay reader will think something is observed at thousands of AU.
- **Fix.** "The field it makes a few thousand AU from the Sun pulls tidally on the planets six times harder than
  Cassini's tracking allows."

### 10. MEDIUM: "No such theory exists in the record or the literature (ARA1)" overclaims
- **Where.** Paper section 6, line 167.
- **Problem.** ARA1 inventoried theories that reduce to Arm A's kernel; it did not search for theories that break the
  lock. Its own row B6 lists a theory whose binaries do not reduce to the static law. Desmond, Hees & Famaey 2024 sec. 5
  name generalised QUMOND / TRIMOND (different interpolating functions in galaxies, wide binaries and the Solar System)
  and modified inertia as possible evasions; Vokrouhlicky, Nesvorny & Tremaine 2024 say screened variants are not
  excluded. ARA3's family A (an isotropic response) passes Q2 (it fails the band).
- **Fix.** "ARA1 found none that reduces to this kernel; ARA3 searches for lock-breaking theories."

### 11. MEDIUM: "no cold component" and row B are asserted for this action, not shown
- **Problem.** Removing the dust term does not remove the khronon's conserved density: Flanagan's eq. 21 is a
  continuity equation for rho_T = -(1/4 pi G) div[chi_bar grad Xi], and in a stationary system rho_T IS the phantom.
  Whether it behaves as a cold component in cosmology is uncomputed (Blanchet & Skordis add K(Q) precisely to make it
  dust). FRW is also the degenerate point of finding 4, so linear cosmological perturbation theory is singular. Row B's
  FAILS follows the frozen mapping from the bare-law row; the reason printed ("no cold component") is not established
  for this action.
- **Fix.** Keep the mapped word if the rule demands it, but print "the action's khronon density is conserved and its
  cosmology is uncomputed; FRW is a strongly coupled background".

### 12. MEDIUM: the external field and the headline ratio
- **Problem.** The headline 6.13x / 6.89x uses 1.778e-10, the most lenient of the three conventions. The Sun's measured
  acceleration is 2.32 +- 0.16e-10 (Gaia EDR3; DHF 2024 treat 2.0e-10 as the realistic 2-sigma floor), which gives
  7.61x / 8.69x. The verdict is unchanged, but the predicted band also depends on the field (outcome map: A3 AQUAL anchor
  1.1667 at 1.778e-10, 1.1448 at 2.078e-10), and the paper uses the band at one field and the Q2 range at three.
- **Fix.** Page one: "6.1-8.7 times, depending on the Galactic field adopted; the measured field gives the larger
  values"; give W's prediction at the same fields.

### 13. LOW-MEDIUM: the alternative footing is not this action, and a0 cannot track an evolving rho_DE
- **Problem.** Section 3 (line 116) concedes the alt a0 "cannot be written with Lambda alone and is taken as an input".
  The alt rows then belong to a different action (a^2 != Lambda / 32 pi). Page one's "set by the same constant that sets
  the dark-energy density" holds on the canonical footing only, and Lambda is a constant, so a0 cannot follow an
  evolving rho_DE (criterion (b) asked for this to be stated; it is stated only for the alt footing).

### 14. LOW: S4's note understates the problem
- **Problem.** BB15's alpha_2 has (beta + lambda) in its denominator and alpha -> 0 exponentially at high acceleration
  here, so the formula is 0/0 at beta = lambda = 0: undefined, not merely uncomputed. Flanagan: the slow-motion limit
  does not commute with beta, lambda -> 0.

### 15. LOW: page one never says the theory breaks local Lorentz invariance
- **Problem.** "A preferred way of slicing spacetime" is accurate, but a lay reader is not told this is a preferred frame
  (Lorentz violation), which is why alpha_1, alpha_2 and the moving-source questions (findings 2, 14) exist. H3's
  instantaneous mode is generic to preferred-foliation theories and is a property, not an observed failure; listing it
  under "what it gets wrong" beside the CMB and clusters mixes categories.

### 16. LOW: process and independence
- The derivation never writes the khronon's own field equation or the momentum constraint (S1 uses a diagonal static
  metric with no shift); the static solution's consistency rests on Flanagan's pi = 0 result, which is not cited.
- "Every number in the table has an independent second calculation" (paper section 7): V5 checks the planetary tails
  against the same asymptotic identity (-sqrt(g_N/a0)/ln 10), not an independent route; the structural rows have none.
- Twin T3 as frozen did not bite (D1, reported); T3b's replacement was chosen after the fact. Acceptable as reported.

## Minimum changes before any deposit

1. Title and first sentence conditional on the REST reading, with the MOVE reading stated (findings 1, 2).
2. Row W: prediction not derived for binaries; label UNDECIDED quoted from the labelled file (findings 1, 5).
3. Page one: remove "GR to 10^-3457"; restate the Cassini failure as a tidal pull on the planets (findings 3, 9).
4. H1, H2: NOT DECIDED with sources (finding 4).
5. G and L1 reworded to what was shown (findings 6, 7).

## Sources

Record: the ARA2 files listed at the top; `closure_2026_12_03/ARA1_arm_a_relativistic_inventory/INVENTORY.md` lines
546-561 and `lookups/lit_L2_aest_khronon_aether.md` line 25; `covariant_push_2026_10_22/V3_FULL_PICTURE.md` lines 270-330;
`cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md` lines 13-15; `theory_2026/routeB_khronon/routeB_flanagan_betalambda_kinetic.py`
step 0; `prep_2026/planetary_doors/BOUNDS.md` section 1.2; `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out`;
`closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md` section 7.

Literature (PROVISIONAL): Flanagan 2023, arXiv:2302.14846; Bonetti & Barausse 2015, arXiv:1502.05554; Blanchet & Marsat
2011, arXiv:1107.5264; Blanchet & Skordis 2024, arXiv:2404.06584; Desmond, Hees & Famaey 2024, arXiv:2401.04796; Park et
al. 2026, arXiv:2602.17884; Vokrouhlicky, Nesvorny & Tremaine 2024, arXiv:2403.09555; Gumrukcuoglu, Saravani & Sotiriou
2018 (arXiv:1711.08845, through ARA1's look-up, not re-read here).
