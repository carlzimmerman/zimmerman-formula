# ARA3 red team, part 1: the Solar-System / wide-binary lock, its assumptions and every escape

> Red-team reading for ARA3 (`../FROZEN_CRITERIA.md`, decision 2026-12-02m). Not a gate, not a verdict, adopts nothing.
> The registered Gaia DR4 wide-binary label now exists and reads **UNDECIDED on both footings**
> (`dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out`, commit 8dd8f50f84, sha256 0d93ee95...);
> nothing here reads it as a pass or a fail. kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Literature
> entries were read through a fetch tool on arXiv abstract / HTML pages only and are **PROVISIONAL**. Every new number is
> printed by `redteam_checks.py` (`redteam_checks.out`, exit 0; its twin `redteam_checks_TWIN.out` fails, exit 1).

## Bottom line

1. **The lock is a theorem only for one class: a single, local, quasi-static field equation whose MOND function depends
   on the local total field, with no length between the Sun's r_M (0.04 pc) and galaxies, for systems at rest in any
   preferred frame.** Inside that class it is solid: the Sun's quadrupole and the pairs' boost are made by the same
   phantom density at the same r / r_M (pairs at 2-30 kAU sit at 0.16-5.9 r_M for 0.5-2.5 Msun; the Sun's Q2 is made at
   0.3-3 r_M; P2), in the same Galactic field (1.778e-10 m/s^2 within 0.5-1.9 % in size and 6-11 degrees in direction
   for |z| <= 200 pc; P8). As a statement about "any theory" it is false: an isotropic (split-field) response gives
   Q2 = 0 by symmetry with a boost (P9; the lead's ARA3_isotropic_external_field lane gets Q2 at 1e-3 of Park).
2. **But every escape found either fails Arm A's band, adds a length or a free function, or is dead by another gate.**
   The sharpest form of the lock (section 3): Arm A's band sits BELOW the isotropic value only because of the
   anisotropic response L0 = d ln nu / d ln y at the Galactic field, and the Sun's Q2 is about 1.1 L0 a0 / r_M (canonical).
   Keeping the band means keeping L0 at s ~ r_M; passing Park means L0_eff <= 0.06 at r ~ r_M. Same place, same field.
3. **The khronon family (ARA2's own action) does not escape; it moves the lock.** At beta = lambda = 0 a source moving
   through the clock frame carries no MOND hedgehog (record X15; CQ2's MOVE reading "Newton exactly"). The hold speed
   at r_M is 0.47-0.55 km/s (P5); local stars move at 10-50 km/s relative to each other. Both the Sun and the pairs are
   then in the moving branch: Q2 near zero AND Newtonian wide binaries. The lock holds in the Newtonian direction.
4. **The most alive way out is on the premise side, not the theory side:** the label is UNDECIDED (+2.19 / +2.75
   sigma_tot from Newton), the measured central value sits below Arm A's floor, and the lead's post hoc shape test finds
   Newton x 1.044 at chi2 5.1 against Arm A's 37.5 / 74.5 (7 bins). A theory need not carry Arm A's boost.

## 1. The claim, restated with the record's numbers

"A theory whose slow, weak-field limit gives wide binaries (2-30 kAU, Galactic field about 1.8e-10 m/s^2) Arm A's
boost (one-field AQUAL, nu = 1/(1 - e^-sqrt y), a0 ~ 1e-10) gives the Sun the same external-field quadrupole, 6.1-6.9x
the Park 2026 bound |Q2| <= 5.2e-27 s^-2."

What is verified: ARA2's |Q2| = 3.19e-26 (canonical) / 3.58e-26 (alt) at 1.778e-10 (`../../ARA2_bare_law_relativistic_action/q2_aqual_new.out`),
two codes agreeing within 0.5-1.0 % (`ara2_verify_si.out` V6); larger fields give larger ratios, 7.61x / 8.69x at the
Gaia-measured 2.32e-10 (same files). Arm A's band was computed with the same one-field AQUAL (Amendment 10,
`prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md` lines 900-935), at the same field (B_par = nu(y_eN) = 1.4732,
B_perp = nu / sqrt(1 + L0) = 1.2598, L0 = 0.3674, canonical). The numbers the lock rests on are consistent.

## 2. Every assumption in the claim

| # | assumption | holds? | evidence |
|---|---|---|---|
| A1 | One field equation for the potential felt by stars governs both systems | holds for AQUAL / QUMOND / AeST-AQUAL limit / khronon static limit; fails by construction for modified inertia, split-field and multi-function theories | ARA2 limit (b); ARA4; ARA3_isotropic_external_field |
| A2 | Both systems are quasi-static sources at rest in any preferred frame | **fails for khronon theories**: Sun and pairs move at 10-370 km/s relative to any single frame; pairs are non-stationary (orbiting) | Flanagan 2023 (order-unity khronon corrections for non-stationary systems; binaries named); record X15, H5, CQ2 MOVE |
| A3 | The external field enters only as the boundary value of the total field, a vector, uniform and constant | holds for local one-field theories; Galactic tide ~8e-31 s^-2 (V_c^2 / R0^2) is 4-5 orders below Q2; the field's direction turns over 230 Myr, far slower than any elliptic response | P8; arithmetic |
| A4 | Same Galactic field at the Sun and at the DR4 pairs | holds to 0.5-1.9 % in size and 6-11 degrees in direction for \|z\| <= 200 pc | P8 |
| A5 | Same a0 and kernel for every star: nothing keyed on mass, density, compactness, composition, environment or number of bodies | holds in the class; every key tried in the record fails (section 4) | CT2 step 1 |
| A6 | The pairs' boost and the Sun's Q2 come from one phantom distribution that gravitates linearly (Poisson superposition) | identity in AQUAL / QUMOND; the near-origin tide is the l = 2 phantom at 0.3-3 r_M | CT2 step 2; ARA2 S3 |
| A7 | The Sun is a point mass alone in a uniform field | holds: Jupiter changes Q2 by 0.05 % (Park 2026 abstract); the Oort cloud's few Earth masses are negligible | Park et al. 2026 |
| A8 | Two-body pairs obey the same equation as one body plus a test particle | the equation is the same; the composition of the two-body force is Arm A's largest systematic (f_tm 1.41-1.74; band floor vs top), and the EFE-present exact two-body solve "does not exist" | Amendment 10 (b) |
| A9 | Park's bound applies to this Q2 (static, aligned with the Galactic field, no other tidal source) | holds unless an unmodelled distant mass biases the fitted Q2 (section 4, E13) | Park et al. 2026 (abstract: "classical modified gravity versions of MOND") |
| A10 | The field value: 1.778e-10 (prereg primary) | the most lenient of the three conventions; the Sun's measured acceleration 2.32e-10 gives a larger Q2 and a smaller predicted boost (outcome map line 8: AQUAL anchor 1.1448 at 2.078e-10) | `outcome_map_dr4.out` lines 7-8 |
| A11 | What must be kept is Arm A's band | a choice, not a datum: the label is UNDECIDED, the fit 1.1375 sits 0.38 sigma_tot below the floor | outcome map lines 3-6 |
| A12 | The boost's value is tied to the anisotropy that makes Q2 | holds for one-function theories consistent with the Milky Way RAR (section 3); breakable only with a second response function | ARA3_isotropic_external_field RESULT (A-ii argument) |

## 3. The lock in its sharpest form (a heuristic, canonical footing)

- In the EFE-dominated regime the linear response of a point mass is anisotropic with L0 = 0.3674 (Amendment 10). The
  frozen isotropic estimator averages B_par = 1.4732 and B_perp = 1.2598; that average is why Arm A's band (1.16-1.18)
  sits below the isotropic value. An isotropic response puts nu(y_eN) = 1.47 in every direction and lands at
  gamma_v = 1.23-1.33 (the lead's family-A lane, all variants), above the band and further from the measurement.
- The same L0 makes an l = 2 phantom ~ L0 P2(cos theta) / r^3 outside r_M, whose tide at the origin is dominated by its
  inner edge, r ~ r_M. ARA2's |Q2| = 0.406 a0 / r_M canonical (a0 / r_M = 7.86e-26 s^-2), i.e. about 1.1 L0 a0 / r_M.
  Park allows 0.066 a0 / r_M (CT2 step 2), so L0_eff <= ~0.06 at r ~ r_M.
- The pairs that carry the band sit at 0.16-5.9 r_M (P2). To keep L0 = 0.37 for them and 0.06 around the Sun, the theory
  must tell the Sun from the pairs. Nothing local at the same field, same r / r_M and same mass range can.
- The only way around without telling them apart: an isotropic response whose eigenvalue is a SECOND function, not the
  RAR's nu (E1b below). The Milky Way's RAR at y ~ 1.3 then no longer fixes the binaries' boost.

## 4. Escapes, one by one

Columns: what it breaks; a LOCAL covariant action?; what it costs; record; literature; alive?

| id | escape | breaks | local covariant action | cost (gate) | record | literature | alive |
|---|---|---|---|---|---|---|---|
| E1a | **Isotropic split-field response, one function** (internal and environment fields added in quadrature through a smoothing length ell; the lead's A-iii) | A1, A12 | nonrelativistic Lagrangian exists (variational identity 1.5e-8); covariant form proposed on ARA2's khronon, c_T and Phi = Psi not re-derived (G0 NOT EVALUATED) | **G2 FAILS**: gamma_v 1.23-1.33 above the band; post hoc shape chi2 62.7 / 111.9; new length ell >= 0.3 pc by hand; VNT24 Oort-comet test not run (the radial boost beyond r_M is kept) | `closure_2026_12_03/ARA3_isotropic_external_field/RESULT.md` (family A DEAD at G2) | none as an action; isotropic EFE appears only as an approximation in wide-binary papers | dead for Arm A's band |
| E1b | **Isotropic split field, two functions**: one Lagrangian Q(Y_r, Y_s) whose dQ/dY_r at Y_r = 0 (the binaries' boost) is independent of dQ/dY_s (the galaxies' RAR) | A1, A12 | as E1a; convexity of Q in two arguments needed (H2) | a length ell (0.3 pc to ~0.1 kpc) AND a free response function fitted to the wide-binary band post hoc: the RAR no longer fixes it, so the band becomes an input, not a prediction; VNT24 and the post hoc shape not checked; the lead's A-ii kill (a rescaled a0 forced to f = 1 by the Milky Way RAR) does NOT cover it | not in the record | DHF 2024 sec. 5 name generalised QUMOND / TRIMOND "with different interpolating functions" | **alive, at the price of a length and a function** |
| E2 | **Multi-potential interpolation without a length** (TRIMOND, Milgrom 2023; GQUMOND): the EFE anisotropy is a "secondary prediction" that can differ at fixed 1D (RAR) behaviour | A12 (partly) | nonrelativistic Lagrangian yes; relativistic only as a suggested BIMOND-plus-scalar limit; QUMOND-type auxiliary fields have an indefinite kinetic matrix | uncomputed. Against it: the saddle where internal and external fields cancel (CZ5) exists in any theory built on the local field, and section 3's L0 argument applies at the same r / r_M; bimetric GW speed (record: Chesler & Loeb, PROVISIONAL) | TRIMOND: not in the record (grep 0 files); Hessian / tidal GQUMOND keys closed (KT40/KT42 wrong-sign MW force; KT28-32 MW K_z; M1 R2b4 Ostrogradsky) | Milgrom 2023 arXiv:2305.19986; DHF 2024 sec. 5 | alive but doubtful; one Q2 + gamma_v calculation for a member fixed by SPARC decides |
| E3 | **Modified inertia** (the response depends on each body's own orbit; planets see none, so no field quadrupole) | A1, A6 | no: time-nonlocal (Milgrom 1994 theorem); no covariant local action | **lensing**: M_dyn / M_lens = 6.44 vs 1.0-1.3 (~21 sigma); clusters; the wide-binary prediction is formulation-dependent (theta of order a few, free) | ARA4 DEAD at L1 (also G0, C); PREREGISTRATION_DR4.md 833-840 | DHF 2024 sec. 5 propose it; Milgrom 2022 arXiv:2208.07073 | dead by the record's gates; alive only as "MI for matter + a field for light", which brings back a field matter must not feel (WEP / GW170817 photon-vs-GW timing) |
| E4 | **Khronon non-stationary response** (family N; ARA2's own action) | A2 | yes (khronon), but at beta = lambda = 0 strongly coupled (BB15; GSS18 M_SC ~ c_S^3/2 -> 0), unstable about Minkowski (F23), and a possible radial ghost for this kernel (REFEREE_ARA2 finding 4) | the moving branch screens both systems (X15: "a moving source does not carry its hedgehog"; CQ2 MOVE: gamma_r = 1 exactly); the held branch needs V < 0.47-0.55 km/s relative to a single-stream clock flow (P5) for every pair, impossible for a population with 10-50 km/s dispersion; caustics generic (X14) | V3_FULL_PICTURE.md lines 277-280 (X15), 314-326; CQ2 SEALED_PREDICTION.md line 15; ARA6 RESULT question 2 | Flanagan 2023 (order-unity correction for non-stationary systems; Kepler III differs from MOND for binaries; the foliation is not the cosmological frame); Blanchet & Skordis 2024 (MOND "for stationary systems") | **the lock holds, in the Newtonian direction**; the one open piece (Flanagan's binary correction with both systems held) cannot apply to the population |
| E5 | **Kernel shape** (family K): a sharper kernel passes Q2 | A11 (gives up Arm A's boost) | yes (AQUAL / AeST / khronon with that function) | mu_10 passes G1 (0.19x / 0.50x Park) and loses the boost; SPARC prefers nu_RAR over mu_5 / mu_10 in >= 99.9 % of resamples (f25); DHF 8.7 sigma fiducial | ARA3 calibration; D7c; KT16; f24 / f25 | DHF 2024; Park 2026 (3-15 sigma) | dead for Arm A's band; alive only for a smaller boost (premise side) |
| E6 | **Fixed screening length** (family S; v3s Lstar) | A5 | yes (v3s) | DR4 wants Lstar ~0.09 pc; Mars needs >= 9.98 pc (factor ~110); outer globulars >= 21.7 pc | ARA6 RESULT; C6; D10 | none | dead |
| E7 | **Distance screen around each mass** (family E: cubic Galileon / Vainshtein r_V ~ M^1/3; k-mouflage; Newtonian-keyed r_s ~ M^1/2) | A5 | Vainshtein yes (cubic: c_T = c); k-mouflage yes | k-mouflage keyed on \|grad phi\| IS AQUAL (the screen is the MOND transition itself); Vainshtein with Lambda-tied scale screens the Sun out to ~400 pc and every pair; any screen at eps r_M(M) treats Sun and pairs alike in units of r_M, and Cassini needs eps >= 0.52 / 0.59 (KT33/34), which screens the pairs' inner bins; needed mass exponent p ~ 0.45 (AST1) | CT2 step 1 and step 3 (#1, #2, #3); AST1 | DHF 2024 (Galileon could "completely suppress all MOND effects below a Vainshtein radius"); VNT24 (screened variants not excluded) | dead |
| E8 | **Screens keyed on the body**: density, compactness Phi/c^2, potential, composition | A5 | chameleon / symmetron yes | main-sequence stars have Phi/c^2 ~ 2e-6 like the Sun (R roughly proportional to M); density keys screen dense M dwarfs first (the wrong way); composition keys violate the equivalence principle | CT2 R2b1, R2b2 (Sun's Phi deeper than every galaxy; star-dominated SPARC -0.17 dex) | none | dead |
| E9 | **System-mass threshold** (Sun 1 Msun screened, pairs 1-2.5 Msun not) | A5 | no: "which mass" is nonlocal (O1: ownership cannot come from a local action) | pairs below 1 Msun total exist; the post hoc DR4 excess is LARGER in low-mass pairs (+0.061 +- 0.019, AST1); r_V / r_M ~ M^-1/6 screens lighter systems more, the wrong way | O1; AST1 | none | dead |
| E10 | **Two-body vs one-body nonlinearity** | A8 | same equation | not an escape: Q2 is a one-body quantity; the two-body composition only moves the band (floor / top) | Amendment 10 (b) | Banik et al. 2024 integrate orbits in the EFE field | not an escape; a caveat on the band's width |
| E11 | **Time dependence of the Galactic field / memory** | A3 | only with nonlocality in time | the field's direction turns in 230 Myr; any memory averages it identically for Sun and pairs (same orbit family) | none | none | dead |
| E12 | **Two metrics (BIMOND) or disformal coupling** | A1 | BIMOND yes; disformal yes | BIMOND's static limit is QUMOND-like: same phantom, Q2 1.19x Hees at best on alt; a species-dependent coupling breaks the equivalence principle (Sun and stars are the same matter); a disformal term enters only through time derivatives or light, not the Newtonian-order phantom | AX1 BIMOND (FAIL [G2a] alt, [G4] canonical) | Milgrom 2009 (BIMOND) | dead alone; only useful as the relativistic carrier of E1b or E2 |
| E13 | **The planets, the Oort cloud, an unmodelled distant planet** | A7, A9 | n/a | planets: 0.05 % (Park); Oort cloud: negligible mass. A 5-10 Earth-mass planet at 400-700 AU has a tidal amplitude 0.16-1.75 of ARA2's Q2 (1.0-10.7x Park; P7), so the fitted Q2 carries a systematic of the size of the bound; cancelling the MOND Q2 needs ~11 Earth masses at 500 AU on the Galactic-centre axis with the opposite sign (unverified), a fine-tuned coincidence that LSST-era searches test | hunt_2026 g04 / g04v (an unmodelled distant mass absorbs an eccentricity signal; not Q2) | Park et al. 2026 (the abstract does not say whether a distant planet was fitted) | low; a data-side caveat on A9, not a theory |
| E14 | **Relativistic corrections at r_M** | A2 | n/a | Phi/c^2 and v^2/c^2 are ~1e-12 at r_M; only a strongly coupled sector (the khronon gravitomagnetic potential ~ 1/(beta + lambda), BB15) can make them large, which is E4 | none | Park 2026 sec. II.4 (per ARA1 look-up): corrections depend on the formulation | folded into E4 |
| E15 | **Environment (ambient density)** | A5 | yes | Sun and pairs share the local ISM; the record's ambient-density key needs HI thickness > 371 pc | CT2 R2b3 (NO-GO, CONDITIONAL) | none | dead |

### Premise-side escapes (the lock stands, its consequence does not bind)

| id | escape | status |
|---|---|---|
| P-a | **The DR4 boost is not Arm A's** | label UNDECIDED both footings; central values 0.38 / 0.60 sigma_tot below Arm A's floor and +2.19 / +2.75 sigma_tot from Newton (outcome map lines 3-13); post hoc shape: Newton x 1.044 chi2 5.1 vs Arm A 37.5 / 74.5 (ARA5, 7 bins, statistical errors only); the mass trend looks like a noise or contamination systematic (AST1; DR4NZ1 running). Most alive, and it makes the lock moot rather than escaping it. |
| P-b | **A smaller boost from a sharper kernel** | Q2 and gamma_v trade off monotonically inside one-field theories; whether some kernel gives gamma_v ~ 1.05-1.10 with Q2 <= 5.2e-27 is uncomputed in the record; SPARC cost (f25, DHF). |
| P-c | **Park's Q2 biased by an unmodelled mass** | see E13. |

## 5. Ranking by how alive (theory side)

1. **E1b, isotropic split field with a second response function.** The only construction here that both passes Q2
   (by symmetry; P9 and the lead's family-A numbers) and can be set to Arm A's band. It pays with a length ell
   (0.3 pc to ~0.1 kpc, by hand; CT2: "No (G, c, a0, rho_DE) combination gives one") and a response function fitted
   to the binaries, so the wide-binary number stops being a prediction. Not in the record; nearest record object is the
   lead's A-iii (one function, dead at G2).
2. **E2, TRIMOND / GQUMOND without a length.** Named by DHF 2024 as a possible evasion; not in the record; uncomputed.
   The saddle and the L0 argument (section 3) make a factor-6 suppression of Q2 at fixed band doubtful.
3. **E3, modified inertia.** Q2-free by construction and alive in the literature, but dead by the record's lensing row
   (~21 sigma) and by locality.
4. **E4, khronon non-stationarity.** Alive as an uncomputed calculation (Flanagan's binary correction), but the record's
   own moving-source results screen both systems; it cannot keep Arm A's boost for a moving population.
5. **E13, an unmodelled distant mass.** A data caveat on Park's number, fine-tuned as an escape.

Dead: E1a (for the band), E5 (for the band), E6, E7, E8, E9, E11, E12 (alone), E14 (folded into E4), E15; E10 is not
an escape.

## 6. Notes for ARA3's gates

- **G2 as frozen gates on Arm A's band, not on the measurement.** The label is UNDECIDED and the fit sits below the
  floor. A family landing between Newton and the floor (P-b) reads FAILS at G2 although the data do not exclude it. This
  is recorded in FAMILIES.md (21:35 entry) and should stay visible in any no-go note.
- **The A-ii kill does not cover E1b.** "The Milky Way obeys the RAR at y ~ 1.3, so f = 1" constrains dQ/dY_s, not
  dQ/dY_r. A family-A no-go needs either a calculation of E1b or a stated reason for excluding two-argument Lagrangians.
- **Family N must report both readings.** REST (ARA2's static limit) and MOVE (X15 / CQ2) give opposite headlines
  (REST: band kept, Q2 fails; MOVE: Q2 near zero, gamma_v = 1). The hold-speed arithmetic (P5) says the population is in
  MOVE for any single-stream clock frame.
- **VNT24 is a gate for anything that keeps MOND beyond r_M around the Sun** (E1, E2). VNT24 exclude unscreened AQUAL
  with the Galactic field on long-period-comet binding energies and the detached disk (q > 38 AU), for every transition
  function they ran. The record's VNT1 lane scores form B only.
- **TRIMOND is absent from the record** (grep: 0 files). A one-family check is cheap: fix a member by SPARC's 1D relation,
  run ARA2's Q2 solver and the frozen estimator.

## Sources

Record (read-only, this checkout): `closure_2026_12_03/ARA2_bare_law_relativistic_action/` (q2_aqual_new.out,
ara2_verify_si.out, ara2_derive.py); `closure_2026_12_03/ARA1_arm_a_relativistic_inventory/INVENTORY.md` lines 546-561
and `lookups/lit_L2_aest_khronon_aether.md` line 25; `closure_2026_12_03/ARA3_isotropic_external_field/RESULT.md`;
`closure_2026_12_03/ARA4_modified_inertia/RESULT.md`; `closure_2026_12_03/ARA6_form_b_screen_moved/RESULT.md` section 4;
`closure_2026_12_03/ARA3_action_search_all_gates/FAMILIES.md` (21:25-21:55 entries for ARA5, AST1, the label, family A);
`complete_theory_2026_11_04/CT2_local_gravity/CT2_REPORT.md` steps 1-3; `qwen_claude_field_theory/theory_2026/york/cassini_widebinary_lock_2026.py`;
`hunt_2026/SUPPORT_BRIEF_FOR_ASTRA_2026-09-04.md` section 4; `rebuild_2026_10_22/AX1_action_for_law/README.md` and
`khronon/README.md`; `covariant_push_2026_10_22/V3_FULL_PICTURE.md` lines 270-330 (H5, O1, X14, X15);
`cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md` lines 13-15; `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md`
lines 900-1000 (Amendment 10); `prep_2026/planetary_doors/BOUNDS.md` section 1; `closure_2026_11_20/VNT1_oort_comets_form_b/FROZEN_CRITERIA.md`;
`theory_2026/routeB_khronon/routeB_flanagan_betalambda_kinetic.py` step 0; `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out`.

Literature (PROVISIONAL, arXiv abstract / HTML):
- Desmond, Hees & Famaey 2024, arXiv:2401.04796 (MNRAS 530): 8.7 sigma RAR-vs-quadrupole tension; Cassini implies
  Newtonian wide binaries under AQUAL / QUMOND; sec. 5 resolutions: RAR systematics, Galileon / Vainshtein screening,
  GQUMOND / TRIMOND with different interpolating functions, modified inertia.
- Park, Hees, Famaey, Desmond & Durakovic 2026, arXiv:2602.17884 (PRD): Q2 = (1.6 +- 1.8)e-27 s^-2; Jupiter 0.05 %;
  "classical modified gravity versions of MOND".
- Banik et al. 2024, arXiv:2311.03436 (MNRAS): 8,611 DR3 pairs within 250 pc, orbits integrated with the Galactic EFE,
  MOND excluded at 16 sigma (alpha_grav = -0.021 +0.065 / -0.045).
- Vokrouhlicky, Nesvorny & Tremaine 2024, arXiv:2403.09555: AQUAL fails the long-period / Oort-comet binding-energy
  distribution and the detached disk; screened variants not excluded; 1e2-1e5 AU.
- Flanagan 2023, arXiv:2302.14846 (ApJ 958): stationary systems obey MOND with pi = 0; non-stationary systems get
  order-unity khronon corrections; binaries named (elliptic equation in the rotating frame; Kepler III differs from MOND);
  the khronon density obeys a continuity equation with v_T = -grad pi; the foliation is not the cosmological frame; the
  slow-motion limit does not commute with beta, lambda -> 0.
- Bonetti & Barausse 2015, arXiv:1502.05554 (PRD 91): at beta = lambda = 0 the low-acceleration 1PN dynamics is strongly
  coupled (gravitomagnetic potential ~ 1/(beta + lambda)); MOND-compatible region needs \|beta + lambda\| bounded below;
  c_T^2 = 1/(1 - beta), c_s^2 = (alpha - 2)(beta + lambda) / [alpha (beta - 1)(2 + beta + 3 lambda)].
- Blanchet & Marsat 2011, arXiv:1107.5264; Blanchet & Skordis 2024, arXiv:2404.06584 (MOND "for stationary systems";
  a scalar mode with omega = 0 on Minkowski); Blanchet & Skordis 2025, arXiv:2507.00912.
- Milgrom 2023, "Tripotential MOND theories", arXiv:2305.19986 (PRD 108, 063009).
