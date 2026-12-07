# FPP1 addendum: Neon's gate S0 (spiral vs elliptical, pressure, Bullet), checked against the record (2026-12-07)

A separate file. The committed matrix `FPP1_AXIOM_MATRIX.md` (origin a756a21064) is not edited. This file freezes no
gate, runs no candidate and starts neither Phase 1 nor Phase 2. Neon's thresholds are **PROPOSED**. They become gates
only in a frozen FP kill-criteria file, and only by a dated owner decision.

kappa = 1/2 FITTED. Footings never pooled (canonical 9.3603e-11, alt 1.1312e-10 m/s^2). Form B, rule 6 and P9 stay
ADOPTED. Adopts nothing. Hashes are origin/main commits of the quoted files.

## 1. What Neon proposes (as pasted by the owner)

A gate S0, run before S1-S6, for any candidate that boosts ellipticals and clusters:
- **S0a degenerate-potential split.** A toy spiral (2.5e11 Msun at 25 kpc) and a toy elliptical (3.0e11 at 30 kpc),
  both |Phi_b|/c^2 = 4.8e-7, g_b/a0 = 0.60 / 0.50, v/sigma 10 vs 0.12. The spiral stays within 0.03 dex of the law. The
  elliptical, and an X-COP-like cluster by more, gets a positive boost. Boosts keyed to |Phi_b| alone are rejected, and
  so are boosts that lift Virgo-embedded spirals by > 0.05 dex.
- **S0b pressure audit.** Solar interior |dM/M| < 1e-10; BBN |dG/G| < 0.05; neutron stars safe.
- **S0c Bullet lensing.** 85 % shocked gas offset from 15 % collisionless galaxies; the null-geodesic convergence must
  peak on the galaxies.
- A MUTATE twin for each gate.

## 2. Neon's numbers, verified

| Neon's item | mark | the record |
|---|---|---|
| Ellipticals need ~+0.21 dex above the law | **CONFIRMED** | QX18 (`closure_2026_11_06/QX18_elliptical_gate/README.md`, 76cb811401): 7 X-ray ellipticals, Humphrey+2006, Kroupa: "D (Kroupa, graded) \| **+0.210** \| **+0.189**" (canonical / alt), "FAIL on both footings". |
| X-COP needs ~+0.47 dex | **CONFIRMED** (canonical; alt +0.435) | QX20 (`closure_2026_11_06/QX20_failure_ladder/README.md`, 41d601b6ce): "Class means (plain law): SPARC +0.027 / -0.001, ellipticals +0.210 / +0.189, groups (f* = 0.5) +0.264 / +0.226, X-COP +0.467 / +0.435". |
| The boost tracks dispersion support, not depth or acceleration | **OVERSTATED** | The "not depth, not acceleration" half holds. QX20's label is "NO SINGLE VARIABLE": no continuous function of mass, speed, gas fraction, g_N, r/r_M or potential depth gives it. The "dispersion support" half does not hold on the record. QX22 (`closure_2026_11_06/QX22_support_key/README.md`, 5b1ef8037b): "dispersion-supported red galaxies sit on the law exactly as rotation-supported ones do (+0.002 +- 0.045 ln)"; a support key predicts +0.14 ln and "is out at about 3 sigma, but not by the frozen rule" (word NO VERDICT). The record's miss is "a STEP between X-ray-hot systems and cold discs" (QX20). |
| The record has a Bullet-cluster row | **CONFIRMED** | RB1 (`closure_2026_11_09/RB1_form_b_hot_systems/RESULT.md`, 877a94368d): "4 Bullet \| **CONSISTENT [STRIPPING-DEPENDENT]**: S1 passes, S1/2 passes, S0 (= PD1 A2) fails". Form B puts its cold component with the galaxies; peak-to-galaxies 14 / 10 kpc (main / sub). "The Bullet passes only if the subcluster lost gas that is now credited to the main cluster's component ... its amounts rest on DB1's PROVISIONAL 15 % mass error." CJ1 scorecard row 19 (ff652c3e84) grades it "DEPENDS ON AN UNTESTED ASSUMPTION". |
| Bullet split 85 % shocked gas / 15 % collisionless galaxies | **NOT FOUND** as a record number | RB1 gives gas masses (S0: 2.000e14 main / 2.320e13 sub Msun) and B's cold fraction 0.85-0.89, not an 85/15 baryon split. Neon's figure is a construction for the gate. |
| Toy profiles: |Phi_b|/c^2 = 4.8e-7, g_b/a0 = 0.60 / 0.50 | **CONFIRMED as arithmetic; constructions, not data** | Point mass, G = 4.30091e-6 kpc (km/s)^2/Msun: |Phi|/c^2 = 4.785e-7 for both; g_b/a0 = 0.596 / 0.496 canonical and **0.493 / 0.411 alt**. Neon's 0.60 / 0.50 are canonical-footing values. v/sigma 10 / 0.12 are inputs. |
| The Sun's P/(rho c^2) ~ 1e-6 | **NOT FOUND** on the record (the arithmetic agrees) | kT/(mu m_p c^2) at the solar centre (T 1.57e7 K, mu 0.62) = 2.3e-6. The record's nearest: QX5 (`closure_2026_11_06/QX5_cluster_terms/README.md`, 8912072109), key b "matter pressure w = p/(rho c^2)": "SPARC <= 3.1e-7, ellipticals 7.4-7.8e-7; X-COP 3.3e-6-1.6e-5 ... **DEAD**". The Sun's interior sits above the ellipticals in w. |
| Neutron stars safe | **NOT FOUND** as a record gate | Nearest: QX7 iter_1 "White dwarfs and neutron stars are cold sites ... Not graded"; G9P1 proposes a moving-neutron-star test (`closure_2026_12_04/G9P1_preferred_frame_gate_hypotheses/RESULT.md`). |
| Pure MI fails S0c by construction | **CONFIRMED** | Matrix K4: ARA4 (d1c044f7d6) "the metric stays sourced by baryons and light has no inertia to modify, so lensing mass = baryonic mass". |

Count: **CONFIRMED 5, OVERSTATED 1, NOT FOUND 3.** Thresholds are PROPOSED (section 3).

## 3. Neon's thresholds: PROPOSED, with the record's nearest lines

| proposed | record's nearest existing line |
|---|---|
| spiral within 0.03 dex of the law (S0a) | SPARC class mean of the plain law +0.027 / -0.001 (QX20); SPARC rms line 0.110 (QX8) and 0.0660 (SPD1 LINE_S); G7's 0.15 dex (QX18); G10b tilt line 0.15. No 0.03 dex line exists. |
| Virgo-embedded spirals lifted by <= 0.05 dex (S0a) | QX24 environment key (`closure_2026_11_06/QX24_environment_key/README.md`, cdbbd45670): "KILLED (as frozen) ... but the kill is fragile". No 0.05 dex environment line exists. |
| solar interior \|dM/M\| < 1e-10 (S0b) | None on the record for the interior. Solar-System lines: G3 \|gamma - 1\| < 2.3e-5, \|beta - 1\| < 1e-4 (GTL1 G3, from ARA2:50); V3W W1 (ee4210e959) Cassini 2 sigma band [-2.5e-5, 6.7e-5]; inner-planet delta A_R <= 3.66e-14 m/s^2 (`STANDING.md` liability 0). |
| BBN \|dG/G\| < 0.05 (S0b) | Record lines disagree in size: "G_eff/G - 1 <= 3.4%" (`fable_independent_2026/L37_RECOMBINATION.md`, f64b01921e); "\|Delta G/G\| of order 0.1" (CFG897 criteria, 4c7a17d276); L69 uses a 0.2 bound; RTS1's BBN stiff-phase line is 0.067 (a different quantity). 0.05 sits inside that spread. |
| convergence peak on the galaxies (S0c) | RB1's Bullet grade (DB1 rows, within 2 sigma; peak-to-galaxies printed). No line on the peak position alone. |

## 4. The three columns mapped onto the matrix

**S0a (spiral vs elliptical at equal depth).**
- The record already shows the elliptical/X-COP miss is a hot/cold STEP that no single measured variable tracks (QX20).
  It shows that potential depth cannot split galaxies from ellipticals: QX5 key a, "SPARC <= 4.0e-6, ellipticals <= 4.6e-6".
  The keys overlap, and only X-COP sits a decade higher. So **any boost keyed to |Phi_b| alone fails S0a**, as Neon says;
  on the record that is QX5 + QX20, not a new result.
- Support keys: QX22 already places a support key ~3 sigma out (NO VERDICT as frozen). An S0a that requires a
  support-tracking boost would conflict with that row.
- Environment keys: QX24, KILLED (fragile).
- Cells: S0a is not an axis of the matrix. It applies to any cell's boost rule, including form B's own hot-system rule
  (rule 5).

**S0b (pressure).**
- **Pressure-coupled boosts fail S0b unless screened at g >> a0.** The record's form: QX5 key b is DEAD on shape, and the
  Sun's centre (w ~ 2e-6) sits above the ellipticals (7.4-7.8e-7). A w key large enough for ellipticals acts more
  strongly in the Sun.
- Cells: any cell that couples to T^{ij} of matter (GRT with a pressure-dependent vacuum response, O6; metric-affine
  theories whose connection is algebraic in T, O5) meets this column. The matrix's K15 (unscreened law fails the
  Solar System) is the acceleration analogue.

**S0c (Bullet lensing peak).**
- **Pure MI fails by construction** (K4).
- **The mixed MG-MI family as run in MGMI1 fails before S0c is needed.** MGMI1 RESULT (`closure_2026_12_07/
  MGMI1_mixed_gravity_inertia/RESULT.md`, origin 782ca25ac0): lensing window [0, 0.00] on both footings; the KiDS
  lensing RAR rejects eta = 0.01 (Delta chi2 +8.84 / +7.44). The eta = 0 survivor is AQUAL, whose lensing follows the
  baryons, mostly the gas, in the Bullet.
- **Structural reading, not a record theorem:** a cell whose lensing source is the *instantaneous* baryon distribution
  with a monotone local response puts the convergence peak near the baryon peak, i.e. on the gas. This covers O1
  (closed anyway), O4 Finsler, O5 metric-affine with an algebraic connection, and O6 with a tensor algebraic in the
  instantaneous baryons. Two kinds of cell can pass:
  - cells with a collisionless component (DE2; form B's cold dark energy, which RB1 grades CONSISTENT
    [STRIPPING-DEPENDENT]);
  - cells whose source has memory: time-nonlocal or retarded covariant operators, part of O3, e.g. box^-1 with
    retarded boundary conditions. Whether a retarded kernel can lag the lensing peak behind the shocked gas by the
    Bullet's offset is OPEN; nothing on the record computes it.

## 5. What S0 would close at once (if adopted as written)

- Pure MI (any time axis): S0c, already closed by K4.
- Any boost keyed to |Phi_b| alone: S0a, already excluded by QX5 + QX20.
- Pressure-keyed boosts without high-g screening: S0b, already DEAD on the record (QX5 key b) for clusters, and S0b
  adds the solar interior.
- 1C cells whose lensing follows the instantaneous baryons (O4, O5-algebraic, O6-algebraic): S0c, if the structural
  reading above is turned into a computed gate.
- Left open by S0: DE2 cells with a collisionless component (form B's cell, CONSISTENT [STRIPPING-DEPENDENT] on the
  Bullet), and retarded / history-dependent lensing sources (part of O3).

## 6. Not done here
- No gate is frozen, no toy profile is solved, no MUTATE twin is written; those belong to a frozen FP kill-criteria file
  after the owner's decision.
- The structural S0c reading in section 4 is an argument, not a calculation.
