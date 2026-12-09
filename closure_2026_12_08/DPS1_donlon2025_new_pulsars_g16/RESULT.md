**DPS1 verdict: on the 24 new pulsars of Donlon et al. 2025 (23 spin-derived, 1 orbital), every reading (RM-v, RM-phi, exact field) and the predicted halo is EXCLUDED on both footings, so PRX1's table reads G16 FAILS, SHARED FAIL under G16-H and under G16-P. It is not fragile. The fail comes from the errors, not the field: Newton on the baryons alone is excluded too (chi2 per pulsar 12 to 15 for every model), and the readings are 0.5 to 2.3 sigma apart (S) on this set. The calibration-independent subset (J1518+4904) excludes nothing. The word set is NOT INDEPENDENT OF THE 69 ROWS. Information for Carl's decision; G16 stays NOT DECIDED until he decides.**

# DPS1 RESULT: G16 on binary pulsars not among the 69 rows (Donlon et al. 2025's catalogue)

Criteria `DPS1_CRITERIA.md` were committed alone at 3a2a0de2ec, before any fetch. Everything before unsealing was
committed at 0d96377c83: the fetch log, the RM-phi build, the open look-up, the circularity note, departure D1, the
predictions and the controls. The sealed file was then opened once, and its hash matched.

kappa = 1/2 and 5.41 FITTED. Canonical / alt, never pooled. The law is nu = 1/2 + sqrt(1/4 + 1/y). A halo is a
comparison model only. PSR1's frozen grade is not re-run or changed. **This lane is information only. It adopts
nothing and changes no gate word. G16's word changes only by Carl's dated decision.**

## The two facts going in

Both held (`DPS1_FETCH_LOG.md`).
- **27 to 53 pulsars:** the abstract says "from 27 to 53 sources".
- **Public on GitHub:** the repository is at the address the paper prints, thomasdonlon/Empirical_Model_MSP_Spindown_Accels, commit 6cb4e31f6b. It holds three versions. v3 is the one used in the published paper, and it is the version graded here.
- **Empirical magnetic-braking calibration:** also held. The paper fits a straight line for the spin-down against B_surf, using the D24 pulsars only.

## Words (frozen rule, graded once)

The rule: a reading is EXCLUDED when p < 0.0027 on every halo-free census row. For the halo, that means every row
and every one of the four masses.

**Word set (PRIMARY):** 24 pulsars.

| footing | RM-v chi2/N | RM-phi chi2/N | exact field chi2/N | halo chi2/N | Newton (beside) | bracket | halo | G16-H | G16-P |
|---|---|---|---|---|---|---|---|---|---|
| canonical | 12.4-14.3 | 12.2-13.7 | 12.8-14.3 | 12.5-14.6 | 11.8-13.1 | all three EXCLUDED | EXCLUDED | **FAILS, SHARED FAIL** | **FAILS, SHARED FAIL** |
| alt | 12.5-14.4 | 12.2-13.9 | 13.0-14.6 | 12.5-14.6 | 11.8-13.1 | all three EXCLUDED | EXCLUDED | **FAILS, SHARED FAIL** | **FAILS, SHARED FAIL** |

- Every p is below 1e-46.
- G16-P gives the same word as G16-H. No equation on the record fixes the round shape, so PASSES cannot be reached under G16-P.
- RM-v graded alone (information): **EXCLUDED** on both footings.

### Printed beside (no word)

| row | result |
|---|---|
| leave-one-out | no word and no reading's exclusion flips: **not fragile** |
| paper's own noise term (1.6 mm/s/yr in quadrature) | chi2/N 2.3-2.9, p 3e-6 to 3e-4: every model still EXCLUDED, same word |
| three pulsars more than 5 sigma from every model removed (J0125-2327, J0645+5158, J2017+0603) | chi2/N 2.5-3.1: every model still EXCLUDED, same word |
| z_Sun = 20.8 pc | same word |
| spin-only subset (23) | same word |
| all 28 new pulsars, including the 4 beyond 3 kpc | same word |
| **calibration-independent subset (J1518+4904 alone)** | nothing excluded (p 0.18 to 0.36): NOT DECIDED, SHARED NOT DECIDED; RM-v alone CONSISTENT |
| calibration-independent subset with J0218+4232 (3.15 kpc) added | nothing excluded on every row: NOT DECIDED; RM-v alone NEITHER |
| separation S on the word set | RM-v to halo 0.5-0.7; RM-v to exact field 1.2-2.0; RM-phi to exact field 1.4-2.3; exact field to zero 5.1-6.6 |
| line position RM-v (0) to exact field (1), error scaled by sqrt(chi2/dof) | -1.1 to 0.0, error 1.8 to 3.3: cannot separate them |

## Reading, both ways at equal strength

**As frozen.** PRX1's outcome table turns "all three readings excluded, halo excluded" into FAILS, SHARED FAIL. The
grade was blind, and the controls were ready before the seal was opened. The word holds against:
- leaving out any one pulsar;
- the paper's own noise term;
- removing the three worst pulsars;
- the alternative Sun height;
- both footings.

**What the word measures.** The exclusion does not separate the field readings from one another or from the halo:
- No smooth model fits these values at their printed errors. Newton on the baryons alone does marginally best and is excluded too.
- Even with the paper's own noise term, chi2 per pulsar is about 2.5 for every model.
- On this set the readings are under 2.3 sigma apart.

The kill-only line therefore reads the catalogue's errors, which understate the scatter, not form B's vertical field.
This is the failure mode the criteria named in advance (section 8: SHARED FAIL "for a reason that is the errors,
not the field").

The calibration-independent pulsar excludes nothing. The stated expectation (NOT DECIDED, SHARED NOT DECIDED) was
wrong for the word set and right for that subset.

Whether a SHARED FAIL that excludes Newton itself should move G16 is **Carl's decision**. Options he could take,
stated without choosing:
- take PRX1's table as written;
- add a rule that a kill-only exclusion counts only if some comparison model survives the same line, which here none does.

## Circularity (`DPS1_CIRCULARITY_NOTE.md`, committed before unsealing)

**Finding: C2 only, so the word set is NOT INDEPENDENT OF THE 69 ROWS.**
- The spin-down line (their eq. 12) is fitted to the D24 pulsars' Pdot_B. Their eq. 6 computes Pdot_B from each D24 pulsar's measured orbital acceleration.
- So the 23 spin-derived values inherit the accelerations of the Donlon+2024 rows that PSR1 already graded.
- No Galactic potential enters the subtraction.
- gala's MilkyWayPotential2022 was used to choose the validity cuts (B_surf < 3e8 G, age > 5 Gyr). That cut is a threshold, not a per-pulsar residual cut.
- Both couplings would pull the new values toward a Newton-plus-halo field and away from the exact field.
- The common calibration error is not modelled: the chi2 treats errors as independent.
- Calibration-independent subset: J1518+4904. J0218+4232 is beside, because it lies beyond 3 kpc under D1.

## Data handling

### Exclusion and cuts

- 25 of the 53 catalogue rows are pulsars of the 69 rows. All 25 matched by name, none by position alone.
- That leaves 28 new pulsars.
- D1 read "excluded from its own fit" literally, because the paper fits only within 3 kpc of the Sun. Four pulsars beyond 3 kpc go beside: J0218+4232, J1721-2457, J2010-1323, J2229+2643.
- Word set: 24 pulsars.

### Departure D1, before unsealing

- The graded version is v3. The units row is skipped.
- The orbital value is used where one exists, otherwise the spin value.
- The paper's noise term is used as an information row only.
- J2322-2650 is kept. J1012-4235 is graded on spin, because the catalogue has no orbital value for it.
- Units: mm/s/yr converted to m/s^2. The sign convention is the same as PSR1's (the paper's eq. 1).

### RM-phi, built on pulsars for the first time

- Construction: RKZ3's flux construction. N and L were re-solved to |z| = 18 kpc on PSR1's four rows with PSR1's solver.
- The extended tables equal PSR1's at R0 (difference 0).
- The cold-mass file `dps1_cold_mass.json` (sha256 e29c223f...bcb192) was committed before unsealing.

### Blind handling

- Fetching was done from the command line, into new empty directories. No browser tab was shared.
- The paper was read only in its abstract, data, method and data-availability passages, plus the "Fitting Procedure" paragraph for D1.
- Known before the grade: the abstract's headline (rho_0 = 0.108, rho_DM = 0.0098 Msun/pc^3) and the per-pulsar errors (open file).
- No measured value, sign or pattern was seen before unsealing. No slip occurred, so no blind note was needed.

## Controls (`dps1_field.out`, `dps1_predict.out`)

| control | result |
|---|---|
| K0 (a) exact field on PSR1's kept rows vs its committed predictions | max 3.0e-17 m/s^2 (line 1e-15) PASS |
| K0 (b) RM-v chi2 on Moran2024 (low row, canonical) | 1011.41 vs RKZ2's 1011.4 PASS |
| K0 (c) extended N, L vs PSR1's tables at R0 | 0 PASS (4 rows) |
| K0 (d) RM-phi code on RKZ3's mcm tables | 70.857 / 72.166 vs 70.86 / 72.17 PASS |
| K0 (e) a pulsar at the Sun | 0 PASS |
| K1a / K1b / K1c planted exact field (both footings) / halo / RM-phi | not excluded (p 0.31-0.48) PASS |
| K1d exact field with its sign flipped | chi2 162 / 179 vs 24, read EXCLUDED, PASS |
| MUTATE M-a (sigma / 100) | the exact-field mock reads EXCLUDED: bites, PASS |
| MUTATE M-b (line of sight reversed) | bites (p ~1e-22) |
| M_b by flux vs by density | within 0.18 % |
| Lean `DPS1.lean` (the words from p x 1e6 against 2700) | exit 0 |
| Lean planted-false twin `DPS1_MUTATE.lean` | exit 1 |

## Files

- Inputs and handling: `DPS1_CRITERIA.md`, `DPS1_FETCH_LOG.md`, `DPS1_CIRCULARITY_NOTE.md`, `DPS1_DEPARTURE_1_VERSION_CUTS_ERRORS.md`.
- Field build: `dps1_field.py`, `dps1_field.out`, `dps1_fields/` (12 extended tables), `dps1_field_manifest.json`, `dps1_cold_mass.json`.
- Sealing: `dps1_seal.py`, `dps1_open_lookup.csv`.
- Grading: `dps1_grade.py` (predict / grade), `dps1_positions.csv`, `dps1_predictions.csv`, `dps1_predict.out`, `dps1_predict.json`, `dps1_grade.out`, `dps1_grade.json`.
- Lean: `dps1_make_lean.py`, `DPS1.lean`, `DPS1_MUTATE.lean`, `dps1_lean.out`, `dps1_lean_MUTATE.out`.
- The fetched files and the sealed file are outside the repository.
- A note on commit 0d96377c83: its message abbreviates the v3 hash wrongly as "35a03b5d...2a5d9". The full value in the fetch log, 35a03b5d...a59e02, is correct.

## Limits

- One published value per pulsar, at the catalogue's distances.
- 23 of the 24 values depend on one calibration fitted to the old rows, with correlated errors that are not modelled.
- The readings are shapes chosen by hand, not predictions.
- The exact field is isolated, with no external field.
- No census row is matched to the measured rotation speed, which is the record's known G12 problem.
