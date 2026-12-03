# STF1 RESULT: can form B's adopted stiffness point be repaired?

2026-12-03. Criteria `FROZEN_CRITERIA.md` committed alone first (c8f248fbda), before any script or number. Then
`stf1_grade.py` was run once (`stf1_grade.out` / `.json`), the second path `stf1_si_check.py` (`stf1_si_check.out`), and
the twins. `stf1_posthoc.py` was written after the frozen words existed. It is information and never sets a word.
TEST lane, not blind: every line was on the record. Footings canonical / alt, never pooled. kappa = 1/2 and 5.41 FITTED.
Rule 6 stays ADOPTED. Cold dark energy is a gravitating field component, never a particle. **Adopts nothing.**

## The words

| | canonical | alt |
|---|---|---|
| **PRIMARY (rule 6 as adopted)** | **REPAIRED** at mu_K = 1e7, 1e8 and 1e9 per Mpc | **REPAIRED** at mu_K = 1e7, 1e8 and 1e9 per Mpc |
| ACTION_ONLY (printed beside, never the verdict) | NOT REPAIRED: no point | NOT REPAIRED: no point |
| post hoc, BBN read at neutron freeze-out (not frozen) | only 1e9 keeps a margin; 1e8 sits on the line; 1e7 fails by about 100x | same |

**In plain words.** Move the dust stiffness from mu_K < 0.1 per Mpc to the pure-dust window, and form B passes BBN and
the forest on both footings. Every row it passed before keeps its word. Every row where its cold part has to behave as
dust also passes:

- the cold part is dust at matter-radiation equality;
- the primary CMB;
- the CMB-lensing Jeans line;
- linear growth.

Nothing on the record bounds mu_K from above once rule 6 is in force.

**What the repair costs.** At the adopted point the stiffness kept the cold part out of galaxies. At every repaired
point it does not, and rule 6 alone does that job. The action alone at mu_K = 1e7 would gather about 1,600 times the
planetary-ephemeris bound of charge inside Saturn's orbit. It would also add about 47 % of each wide binary's mass
inside 20 kAU (post hoc). So under the repair, rule 6 has to hold from the Solar System out to the third caustic, not
only in galaxy outskirts. Rule 6 is a rule, not derived. Without it no point passes (RPS1's ACTION_ONLY reading,
reached again here).

**The adopted point was graded as if it were already dust.**
- G14 (CMB) and the growth row were graded with the cold part as w = 0 dust.
- So were the forest-layout rows and the reference layout beyond R_3.
- At mu_K 0.05 the cold part is nothing like dust:
  - at z 1090 its stiff energy is 1.4e4 times the radiation;
  - at z 2 its sound speed is 4,400 km/s;
  - GL1 reads CMB lensing at mu_K 0.1 as dchi^2 667.5.
- So those recorded PASS words held only in the pure-dust window. The repair makes them consistent with the adopted
  parameters; it does not change any of them.

## Recomputed rows (frozen; numbers canonical, alt within 0.1 %)

| row | line | adopted 0.05 | adopted edge 0.1 | 1e7 | 1e8 | 1e9 |
|---|---|---|---|---|---|---|
| S1 BBN stiff / radiation at 0.1 MeV | <= 0.067 | 2.1e15 FAILS | 5.3e14 FAILS | 0.0530 PASSES | 5.3e-4 PASSES | 5.3e-6 PASSES |
| S2 w at z 3400 | <= 0.01 | 1.00 FAILS | 1.00 FAILS | 4.0e-12 PASSES | 4.0e-14 PASSES | 4.0e-16 PASSES |
| S3 forest, c_s at z 2 | <= 13 km/s | 4,426 FAILS | 2,213 FAILS | 2.2e-5 PASSES | 2.2e-6 PASSES | 2.2e-7 PASSES |
| S4 primary CMB: stiff / radiation at z 1090; (k/k_J)^2 at 0.3 per Mpc | <= 0.01; <= 1e-3 | 1.4e4; 4.3e7 FAILS | 3.5e3; 1.1e7 FAILS | 3.5e-13; 1.1e-9 PASSES | PASSES | PASSES |
| S5 CMB-lensing Jeans line (GL1) | mu_K >= 631 | FAILS | FAILS (GL1 dchi^2 667.5 / 667.3) | PASSES | PASSES | PASSES |
| S6 growth, (k/k_J)^2 at 10 per Mpc, z <= 3 | <= 1e-3 | 6.4e5 FAILS | 1.6e5 FAILS | 1.6e-11 PASSES | PASSES | PASSES |
| S7 caustics still form (X14's halt condition not met) | not (q_K >= 1 and c_s >= w) | PASSES (q_K <= 0.016) | PASSES | PASSES (c_s at the fold <= 0.0015 km/s against 68.75 / 74.8) | PASSES | PASSES |
| A1 KiDS hosts, stiffness alone | mu_K <= 0.063 | PASSES | FAILS | FAILS | FAILS | FAILS |
| A2 capture at turnaround | mu_K <= 79.43 | PASSES | PASSES | FAILS | FAILS | FAILS |
| A3 v3s S4 isolated-galaxy guard | mu_K <= 0.1 | PASSES | PASSES | FAILS | FAILS | FAILS |
| A4 iter_5 host-held gates | mu_K <= 0.63 | PASSES | PASSES | FAILS | FAILS | FAILS |
| A5 standing-clock density at 1 AU (reported) | none | 2.8e-30 kg/m^3 | 1.1e-29 | 1.1e-13 | 1.1e-11 | 1.1e-9 |

A1-A4 are the rows RPS1 flags `rule6_superseded`. They count only in ACTION_ONLY. **The rows whose word changes
between the adopted point and the candidates:**
- S1-S6 go from FAILS to PASSES.
- A1-A4 go from PASSES to FAILS. A1 already fails at the 0.1 edge.
- S7 does not change.

S7 matters because rule 6's R_3 is a caustic of the clock's infall. The caustics survive the move, and more easily
than before: the dust is colder.

## Carried rows (not recomputed: their graders do not take mu_K)

Each carried row keeps its recorded word at every candidate, on both footings. Read with rule 6 in force, the cold
component inside R_3 of a slow system is the law's own halo. The reference layout beyond R_3, and in fast systems,
is a w = 0 dust layout, which is what the candidates now are.

| ARA3 gate (TABLE.md, f27c844393 reading) | word, carried | why it does not depend on mu_K under rule 6 |
|---|---|---|
| G0 (G0a PASSES, G0b FAILS) | FAILS | the action's equations hold for any mu_K; rules 5 and 6 are still rules |
| G1 Cassini quadrupole | PASSES | inside R_3, law plus L* screening; ACTION_ONLY would add P2's charge (below) |
| G2 wide binaries against Arm A's band | FAILS | screened, Newtonian; ACTION_ONLY would add P3's charge |
| G3 PPN, planets | PASSES | as G1 |
| G4 c_T = c | PASSES | principal part; K(Q) has no second derivatives |
| G5 one potential for light and matter | PASSES | metric sector |
| G6 outer globulars | PASSES | L* floor, inside R_3 |
| G7 no particle | PASSES | unchanged |
| G8 health (H1 PASSES, H2 NOT DECIDED, H3 FAILS) | FAILS | X14's large-k limit is mu_K-free. Below k = 2 mu_K the K(Q) term gives the ordinary Jeans band of dust. A reading, not a computation here |
| G9 alpha1 = alpha2 = 0 | PASSES | at beta = 0, at PPN order |
| G10 rotation curves (a PASSES, b FAILS canonical / PASSES alt, c FAILS, d FAILS) | FAILS | the law inside R_3 |
| G11 KiDS (a FAILS, b NOT DECIDED, c PASSES) | FAILS | law inside R_3, dust reference beyond |
| G12 DR4 Milky Way curve | PASSES | inside R_3 |
| G13 clusters (a FAILS, b-d NOT DECIDED) | FAILS | rule 5 and the reference layout. KQ1's in-action reading over-predicts X-COP by 0.70 dex at mu_K 8.89e6, an ACTION_ONLY row |
| G14 CMB | PASSES | now through S4 / S5. At the adopted point the same word held only on the dust premise |
| G15 registered DR4 wide-binary label | NOT DECIDED | registered label |

Scorecard (PAPER72 v1.8 / RSC1, FORM_B_SIX_RULES.md section 4): no row's grader takes mu_K. The forest rows (flux level
HOLDS, fragile; matter level 2.87 PASS canonical, 6.37 FAIL alt), row 24, row 25 (FAILS), row 20 (FAILS) and row 36
(FAILS) carry unchanged. The growth row (CO2) and G14 read through S4-S6. **So the alt matter-level forest FAIL, row 20,
row 25 and row 36 stay fails at every candidate.** The repair fixes the stiffness and nothing else.

## Post hoc (written after the words; never a word)

**P1, BBN at neutron freeze-out (red team of the frozen line).**
- The record's BBN line is read at T = 0.1 MeV.
- A stiff component grows as T^2 against radiation. Helium is set near 0.8 MeV.
- Stiff / radiation, record convention / with g* = 10.75 above e+e- annihilation:

| mu_K | 0.8 MeV | 1 MeV | 3 MeV |
|---|---|---|---|
| 1e7 | 3.4 / 8.1 | 5.3 / 12.6 | 48 / 113 |
| 1e8 | 0.034 / 0.081 | 0.053 / 0.126 | 0.48 / 1.13 |
| 1e9 | 3.4e-4 / 8.1e-4 | 5.3e-4 / 1.3e-3 | 4.8e-3 / 1.1e-2 |

- The Delta N_eff <= 0.5 line above annihilation is 0.081.
- Read at freeze-out, the floor moves from 8.9e6 to about 1.0e8 (0.8 MeV), 1.2e8 (1 MeV) or 3.7e8 (3 MeV) per Mpc.
- So 1e7 survives only because the frozen line is read at 0.1 MeV. 1e8 sits on the line at 0.8 MeV and fails at 1 MeV.
  **1e9 is the one candidate with a margin at every temperature.**

**P2, Solar System, action alone.**
- The equilibrium standing-clock charge rho = mu_K^2 M_sun / (4 pi r) averages 1.7e-14 kg/m^3 inside Saturn's orbit at
  1e7: 1,590 times the Pitjev & Pitjeva 2013 bound of 1.1e-20 g/cm^3.
- At 1e9 it is 1.6e7 times the bound.
- Rule 6 overrides this in the adopted form. The supply of charge is not checked.

**P3, wide binaries, action alone.** The gathered fraction (mu_K r)^2 / 2 at 20 kAU is 0.47 at 1e7, 47 at 1e8 and
4,700 at 1e9. Rule 6 overrides it.

## Checks

- **C1** (known answers): PASS on both footings. The script reproduces KD1's mu_B1a 198.254 / 198.245 and mu_B1b
  8.8901e6 / 8.8893e6, and FLH1's forest line (17.02 against 17.0). S1 and S3 read FAILS at the adopted point.
- **C2** (second path, SI, separate code): PASS, 0 mismatches, worst relative difference 1.2e-3.
  - Its source: radiation from Stefan-Boltzmann, the stiff energy as rho c_s^2 / 2.
  - **Departure:** the first C2 run failed, every stiff ratio off by exactly c^2. The second path had compared an
    energy density with a mass density.
  - The fix (divide by c^2) is in the committed file. It was made before any word was read from the comparison. The
    primary script was not touched.
- **Twin T1** (I0 planted x10 in the primary): the checker reports 38 mismatches. **Bites.**
- **Twin T2** (mu_K = 1e6, below BBN): S1 reads FAILS (5.3, against 0.067). **Bites.**
- **Twin T3** (stiff energy planted as a^-4 in the second path): S1 at 1e7 moves from 5.3e-2 to 2.9e-19. **Bites.**
- **P2 / P3:** analytic and quadrature agree to 4 digits.

## Limits

- No Boltzmann run and no BBN network. S4-S6 are dust-limit criteria ((k/k_J)^2 and stiff-energy ratios), not
  likelihoods. At the candidates every one is below 1e-9, so a full run would only confirm the dust limit the CMB fit
  already assumed.
- S7 uses X14's fold densities and speeds for a Milky-Way-mass point mass (M_theta = 4 upper bracket).
- No Lean certificate: nothing here is deposited. A deposit needs the owner's go and a Lean file first.
- QAC1's canonical glide row is post hoc information (its red team, 7e57664522) and plays no part here.

Files: FROZEN_CRITERIA.md, stf1_grade.py / .out / .json, stf1_si_check.py / .out, stf1_grade_TWIN1.* /
stf1_si_check_TWIN1.out, stf1_grade_TWIN2.*, stf1_si_check_TWIN3.out, stf1_posthoc.py / .out / .json.

**For the owner (not adopted here):** should form B's adopted stiffness move from mu_K < 0.1 per Mpc to the pure-dust
value mu_K = 1e9 per Mpc? That value is the one candidate that also survives BBN read at freeze-out. The move hands the
whole job of keeping the cold part out of galaxies and the Solar System to rule 6.

Adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED.
