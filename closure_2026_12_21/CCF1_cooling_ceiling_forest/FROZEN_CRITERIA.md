# CCF1 frozen criteria: does the forest row survive if form B's split sits at the gas-cooling ceiling instead of v*(z)?

Committed alone, before any script or number of this lane. Carl's decision (2026-12-21): run the forest test. TEST lane: adopts nothing,
relabels nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) / alt (1.1312e-10 m/s^2) are
graded separately and never pooled. Cold dark energy is a gravitating field component, never a particle. A HOLDS means "not excluded by the
forest"; it never says the data favour the framework.

## 1. The question
Rule 6 of form B: a system slower than v*(z) keeps the law's halo, unscaled, inside the third caustic R_3 (XJ1's exact junction, reference
share outside); a faster one keeps the cold reference layout at every radius. v*(z) = a0 / (10 (1 + X) H(z)) is a crossing of two formulas,
not a derived switch, and it falls as 1 / H(z): 669 / 808 km/s today, about 209 / 243 at z 2.2.
The candidate replaces v*(z) by the **cooling ceiling V_c**: the largest flat speed at which a cloud obeying V^4 = G M_b a0 cools within one
crossing time. V_c holds no H, so with a0 constant it does not fall with redshift. At z 2.2 to 4.4 it hands far more haloes to the law than
v*(z) does. The forest is the row most likely to refuse that.
Prior art: the ceiling itself is Sanders 2008 (arXiv 0712.2576). COOL1 (2026-10) found no link between gas cooling and where cold dark energy
sits; this lane does not supply one. It tests only whether the forest allows the switch.

## 2. Not blind
Known before writing: a scratch run of V_c over 16 input choices: canonical median 353, range 208 to 617 km/s; alt median 372, range 223 to
656. Also XJ1's stored D for every case with v*(z), JNT2's twins (2 v* fails the matter-level gate under the old junction; removing the
boundary gives 38.7 / 36.7 there at 1 R_fold) and FWN1R's boundary-removed twin (x 1.50 / 1.26). No number of this candidate has been computed.

## 3. The ceiling, fixed here
- COOL1's rates, read from `rebuild_2026_10_22/COOL1_cooling_threshold/cool1.py` (H-He equilibrium cooling, Tozzi-Norman metals, mu 0.59).
- r_M = V^2 / a0, M_b = V^4 / (G a0), all of M_b gas, T = mu m_p V^2 / 2k. V_c is the largest V with t_cool(x r_M) <= x r_M / V.
- 16 choices: density uniform or isothermal; x = 1 or 2; metallicity 0, 0.1, 0.3, 1 solar.
- **Primary CC: the median of the 16.** Brackets: CL the lowest, CH the highest, CZ0 the median of the four metal-free choices (gas at these
  redshifts is metal-poor). No scan for a value that passes.
- Membership: a halo is below the ceiling when (G a0 M_b)^(1/4) <= V_c with M_b = M200c / 6.41 (all the baryons it brought).

## 4. Layout below the ceiling
XJ1's exact junction at R_3 (its shell runs, its library), unchanged for every halo slower than 265.8 / 288.1 km/s. The record never put the
law on a halo faster than that, and its code has a different baryon layout there, so the choice is fixed here:
- **T1 (primary):** the law, unscaled, on all of the halo's baryons as the reference lays them out: FRZ1's fast branch with its pre-share set
  to 0. The reference is untouched.
- **T2 (check):** the slow branch's baryons (a retained share only) used for these haloes in the case and in its own reference.

## 5. Graded numbers
**Flux level (the row's adopted measure since FRZ4).** XJ1 build B: FWN1R's box (384^3, 20 Mpc/h), gas, flux and guards read-only; DESI DR1
P1D, 755 points, 12 bins z 2.2 to 4.4. D = Delta chi^2 of the case against the reference. The change acts on rare heavy haloes, so 8 seeds
(0 to 7) instead of 4. SE = jackknife over seeds.
- HOLDS if D + 2 SE < 4 and every known answer passes; FAILS if D - 2 SE > 4; otherwise NO VERDICT.
- FRAGILE if a frozen gas bracket moves the 12-bin estimate across 4 (gas smoothing x 0.5 and x 2, gamma 1.2 and 1.6, tau x 0.9 and x 1.1;
  anchors z 2.2, 3.0, 4.4; seeds 0 and 1).
- CHOICE-DEPENDENT if T2, CL, CH or CZ0 reads HOLDS where the primary reads FAILS, or the reverse.

**Matter level (JNT2's G1 route, scorecard row 21; gate 4).** PASS if Delta chi^2 <= 4. Reported beside the flux word for every case. The
adopted form reads 2.87 PASS / 6.37 FAIL there.

**Lane word, per footing**, from the primary (CC, T1): THE FOREST ALLOWS THE COOLING CEILING / THE FOREST REFUSES THE COOLING CEILING / NO
VERDICT, with flags. If flux HOLDS but matter level FAILS where the adopted form passes, the word carries "AT A COST AT MATTER LEVEL".

## 6. Known answers (any failure: NO VERDICT, unless a bug is found and disclosed)
- KA1: with v*(z) as the boundary, this lane's own code gives XJ1's stored Ec3 and R flux spectra in all 96 files of seeds 0 to 3 (relative
  deviation <= 1e-6), and its matter-level 2.87 / 6.37 within 1 %.
- KA2: with V_c = 0 every halo keeps the reference: identical tables, D = 0.
- KA3: profiles for the primary, every bin and halo: the law's mass inside R_3 to 1e-12; total mass at r_ta to 1e-9; no negative shell
  (>= -1e-9 of the total); the outer factor t >= -1e-12.
- KA4: mean flux to 1e-4. KA5: seed noise D_noise <= 0.1 max(D, 4). KA6: realised over expected 3D power at k 1, 3, 5 h/Mpc at the anchors
  within 0.01 + 0.3 |expected - 1|.
- KA7: V_c solved a second way (own SI code, bisection) agrees to 0.1 %.

## 7. Twins (must bite)
- TW-1: the primary's change doubled in the field at the anchors: D at least 2.5 times larger.
- TW-2: the primary with the settled radius at 3 R_fold instead of R_3 (a layout XJ1 found the forest refuses) must read D > 4 at matter
  level on both footings.

## 8. Expectation, written now
Matter level FAILS on both footings (85 %). Flux level: HOLDS canonical 50 %, alt 40 %.

## 9. What each outcome means
- REFUSES: the cooling ceiling cannot replace v*(z). The door closes for a split that does not fall with time, inside rule 6 as adopted.
- ALLOWS: the candidate stays open and nothing more. It would still need the other rows (groups, clusters, z about 2 discs) and a reason why
  cooling should decide where cold dark energy settles.
