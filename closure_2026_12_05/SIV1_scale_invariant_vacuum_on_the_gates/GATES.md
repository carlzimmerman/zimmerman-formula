# SIV on the record's sixteen gates G0-G15, beside form B

> **Information only. A test of a published theory (the scale-invariant vacuum, SIV), not a proposal to replace the
> adopted one.** Changes no row or gate word of form B and adopts nothing. Form B's words are copied from
> `closure_2026_12_05/LCG1_lcdm_on_the_same_gates/TABLE.md` (G8 as decided 2026-12-04). kappa = 1/2 and 5.41 FITTED.
> Footings never pooled. Rule 6 and P9 stay ADOPTED. The registered Gaia DR4 wide-binary label is UNDECIDED on both
> footings; nothing here reads it as a pass or fail of any theory.

Gate letters: `closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md:36-53`. Rules: `FROZEN_CRITERIA.md`
section 5, with D2 (two readings of SIV's weak field: R-EoM, the equation of motion as solved; R-RATIO, the ratio
argument with g_c at the Hubble radius; a cell reads NOT DECIDED where they differ) and D3 (G7). Sources S1-S7 are in
`SOURCES.md` (web reads, PROVISIONAL). Numbers from `siv1_grade.out` and `siv1_derive.out`. SIV's words hold for both
density cases (SIV-a Omega_m 0.25-0.35, SIV-b 0.045-0.055) and both footings unless a cell says otherwise.

| gate | SIV word | SIV tag | what decides it | form B word |
|---|---|---|---|---|
| G0 one covariant, local action; weak-field limit derived | **FAILS** | BY DEFINITION (structure); FROM THE LITERATURE (PROVISIONAL) | An action is written (S2 eq. 13) and lambda is varied, but lambda = t0/t needs a first-order gauging condition (homogeneous, isotropic, scale-invariant empty space) beyond the field equation (S2 eqs. 27-29); the authors list deriving it as open (S6, outlook). The constant a0 needs g_c taken at the Hubble radius rather than the system's own (S1 eqs. 75, 80; `siv1_derive.out` eq75_same_r_is_eq74), and the MOND form needs the equilibrium v^2 = GM/r (S1 eq. 74). | FAILS |
| G1 Q2 <= 5.2e-27 s^-2 | **NOT DECIDED** (D2) | PREDICTION (R-EoM) / - | R-EoM: the extra term lies along the velocity; the static field near the Sun is Newton's, Q2 = 0: PASSES. R-RATIO: an algebraic boost with no field equation and no external-field structure; Q2 not computed: NOT EVALUATED. | PASSES |
| G2 Arm A's band 1.1614-1.1814 / 1.1917-1.2267 | **NOT DECIDED** (D2) | PREDICTION | R-EoM: gamma_v = 1 (v^2 = GM/r at every epoch, S2 eq. 53; term size 3e-7 to 3e-5 of Newton at 2-30 kAU): outside, FAILS. R-RATIO: no validated mapping to the frozen estimator (a crude log-uniform mean 1.376 at Omega_m 0.315, 1.573 at 0.045, no external field): NOT EVALUATED. | FAILS |
| G3 PPN (S1); static planetary anomaly (S2) | **NOT EVALUATED** | - | S1: no PPN computation for SIV read or done: NOT EVALUATED. S2 by its letter (static radial anomaly): R-EoM 0, PASSES; R-RATIO sqrt(a0 g_N) = 4.4e-7 m/s^2 at Mars (Omega_m 0.315) against 1.4e-15, FAILS: NOT DECIDED (D2). Roll-up NOT EVALUATED. The secular orbital drift is not in G3's letter; item 3 grades it (FAILS). | PASSES |
| G4 c_T = c, derived | **PASSES** | PREDICTION (derived here from S2's action, PROVISIONAL) | The metric term is lambda(t)^2 times the Einstein-Hilbert term; the tensor mode's principal symbol is lambda^2 (omega^2 - k^2), so c_T = c; lambda_dot enters only first-order (friction) terms (`siv1_derive.out` G4_cT_equals_c). | PASSES |
| G5 light and matter see one potential, derived | **FAILS** | PREDICTION (derived here); FROM THE LITERATURE (PROVISIONAL) for the geometry | Null geodesics are conformally invariant (`siv1_derive.out` null_geodesics_conformal: the Christoffel change contracted with a null vector is parallel to it), so light feels no lambda term; slow matter carries the (psi0/tau0) dr/dtau term (S1 eq. 64). Both readings: under R-EoM the split is of order x = eps r / v (3e-3 at a disc's outskirts); under R-RATIO it is of order one (lensing sees baryons only, dynamics sees g_N + sqrt(a0 g_N)). No SIV lensing paper was found (S6). | PASSES |
| G6 outer globular clusters (D10's row) | **NOT EVALUATED** | - | The record's grader takes a static law; not ported in this light lane. | PASSES |
| G7 no dark-matter particle | **NOT DECIDED** (D3) | FROM THE LITERATURE (PROVISIONAL) | The galaxy papers use no dark component (S7 at Omega_m = Omega_b = 0.045); the nucleosynthesis fits keep a non-zero non-baryonic matter content of unstated nature (S6 section 3.7). | PASSES |
| G8 health H1-H3 | **NOT EVALUATED** | - | lambda is varied in the action (S2 eq. 23); the authors say no new field is introduced; the sign and propagation of its kinetic term (6 lambda^mu lambda_mu) were not analysed there or here. | PASSES (by decision) |
| G9 alpha1, alpha2 | **NOT EVALUATED** | - | Not computed. SIV has a preferred cosmic time (lambda(t)); the frame of the velocity in its extra term is not stated in the pages read. | PASSES |
| G10 rotation curves and the RAR | **NOT EVALUATED** | - | Grader not ported. Beside: R-EoM gives x = 3.4e-3 at 30 kpc (200 km/s) and 2.3e-3 for a 3 kpc dwarf, Newtonian at any one epoch; S7 attributes flat curves to the age-integrated orbital expansion (r0/r1 ~ 1.57); R-RATIO gives g = g_N + sqrt(a0 g_N) and the review's eq. 28, whose g -> k^2 as g_N -> 0 (`siv1_derive.out` eq28_square). | FAILS |
| G11 KiDS galaxy-galaxy lensing | **NOT EVALUATED** | - | Not ported. By G5, SIV's lensing is that of the baryons in GR. | FAILS |
| G12 Gaia DR4 Milky Way curve | **NOT EVALUATED** | - | Not ported. | PASSES |
| G13 clusters | **NOT EVALUATED** | - | Not ported. Beside: S7 claims SIV virial masses 1.4-3.7 times below standard ones at Omega_m = 0.30 and calls for simulations. | FAILS |
| G14 CMB era | **NOT EVALUATED** | - | No SIV CMB spectrum exists in the pages read; S6's outlook proposes it as future work. The nucleosynthesis fits keep a non-baryonic matter share (G7). | PASSES |
| G15 registered DR4 wide-binary label | **NOT DECIDED** | PREDICTION | The label is UNDECIDED on both footings (`dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out:6,13`). | NOT DECIDED |

**Counts for SIV:** PASSES 1 (G4); FAILS 2 (G0, G5); NOT DECIDED 4 (G1, G2, G7, G15); NOT EVALUATED 9 (G3, G6, G8, G9,
G10, G11, G12, G13, G14). Form B: PASSES 10, FAILS 5, NOT DECIDED 1.

**Gates where SIV FAILS and form B PASSES:** G5 only. **Where form B FAILS:** G0 both fail; G2 (SIV NOT DECIDED);
G10, G11, G13 (SIV NOT EVALUATED). No gate reads PASSES for SIV and FAILS for form B.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
