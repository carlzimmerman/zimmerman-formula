# RNP1 RESULT: the five scorecard rows never re-read under the adopted rule 6 (rows 9, 10, 17, 18, 26)

Rule-6 check 4 of 4. Criteria be562efc0b (CRITERIA.md and CRITERIA_SHA256.txt, committed alone before any script or
number); amendment A1 c76fe280a5 (before any graded number: row 26's token `profile` replaced by `profile_E`, because
AZ2's and AZR's scripts use "profile" only for the profile Delta chi^2). TEST lane, not blind. It adopts nothing,
relabels nothing and changes no scorecard word; the words below are this lane's. Footings canonical (a0 9.3603e-11) /
alt (1.1312e-10), never pooled. Cold dark energy is a gravitating field component, never a particle. Nothing here says
the data favour the framework or the standard model.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## 1. Frozen words (as run)

| row | scorecard word | entered? | word under the adopted rule (canonical / alt) | label |
|---|---|---|---|---|
| 9, ALPAKA ring curves | NO POWER | no | **NO POWER / NO POWER** | READING UNCHANGED, ROBUST |
| 10, ALMA limit on one disc | NO POWER | no | **NO POWER / NO POWER** | READING UNCHANGED, ROBUST |
| 17, groups f_ret at R500 | NO POWER | yes (re-run) | **NO POWER / NO POWER** | READING UNCHANGED, ROBUST |
| 18, groups to turnaround | NO POWER | no | **NO POWER / NO POWER** | READING UNCHANGED, ROBUST |
| 26, flat a0 at z 2.33 | EQUALS THE LAW | yes (MDZ1 part) | **NO VERDICT (ENTERED, NOT RE-RUN) / same** | READING CHANGED, ROBUST |

Source lines: `rnp1_galaxy.out` (rows 9, 10, 18, 26) and `rnp1_groups.out` (row 17), lines beginning `WORD`.

### Row 9 (ALP1, ALP1R)
- Every ALPAKA disc below v* has its outermost ring far inside R_3. Main run: largest R_max / R_3 **0.1307 / 0.1308**
  (ALPAKA 12, 5.45 kpc against R_3 41.7 kpc); over all twelve of ALP1's runs and the M_b +-0.3 dex brackets the largest
  is 0.1647 / 0.1648. The mass change at R_max is 0 (inside R_3 the adopted halo is the law's, unscaled).
- So ALP1's BELOW numbers (the law at every ring) are the adopted form's numbers; the discs above v* keep the reference
  as they did in ALP1. ALP1's word stands: NO POWER on both sides. ALP1R reads the same.
- Known answer KA2: ALP1's v_L and v* recomputed from each member to 1e-6, and the above / below split equal in every run.

### Row 10 (U4L1)
- U4_27928 (z 1.419) is below v* in all 16 framework cells (v_L 133-205 km/s against v* 295 / 356; at most 0.730 /
  0.599 of v* over the M* brackets). The aperture R = 8.27 kpc is 0.13 to 0.20 / 0.13 to 0.21 of R_3 (R_3 40 to 62 kpc).
  U4L1's law cells are therefore the adopted form's cells; its labels stand (ALLOWED at alpha_CO 4.36, MARGINAL in
  case d).
- The word cannot move in any case (CFG806 forms no Delta_m on a non-detection). Measured-speed bracket: 6 / 2 cells
  go above v* and keep the reference halo; in the stated simplified model the reference needs 0.02 to 0.06 dex less
  gas than the law, so D rises by that much (case c canonical +0.107 -> +0.168; case d -0.219 -> -0.176).

### Row 17 (RB1, JNT2, JNT2R): re-run with XJ1's exact junction in SRJ1's group systems
- Every group's R500 lies **beyond** its R_3 (R500 / R_3 1.17 to 1.57; R_3 319 to 598 kpc), so the junction acts at
  R500. 19 / 20 groups below v* on canonical (IC1633 above), 20 / 20 on alt, as in JNT2.
- q at R500 (RB1's G-H class; FAILS only if lo > 1):

  | layout | canonical | alt |
  |---|---|---|
  | reference (RB1) | 0.597 [0.556, 0.637] CONSISTENT | 0.597 [0.556, 0.637] CONSISTENT |
  | the law (JNT2, f 1) | 0.651 [0.573, 0.710] | 0.654 [0.593, 0.714] |
  | **adopted rule 6** | **0.698 [0.593, 0.759] CONSISTENT** | **0.703 [0.637, 0.768] CONSISTENT** |

- The adopted form puts 11 to 22 % more cold mass inside R500 than the reference, and more than the law. The gate is a
  ceiling, and every layout sits well under it. **NO POWER stays.**
- Brackets, every one NO POWER: B-REM 0.698 / 0.703; B-FOLD 0.689 / 0.708; B-MEAS 0.688 / 0.703 (7 / 3 groups above);
  R_3 x 0.8 0.640 / 0.656; R_3 x 1.25 0.659 / 0.662. The largest hi of any run is 0.768.
- Known answers KA4: f = 0 equals rb1.json's G-H to 7e-14; JNT2's stored f 0.75 and f 1.00 rows reproduced exactly;
  XJ1's surface column equals SRJ1's R_fold exactly; the adopted layout is continuous at R_set (2e-12), keeps the
  charge at r_ta (0) and never decreases.

### Row 18 (GO1, GO2)
- The graded quantity is f_ret(< r_ta) against 1. Under the adopted layout the charge inside r_ta is the share,
  exactly: |M3(r_ta) / X - 1| <= 4.4e-16 / 2.2e-16 over 36 nodes (log M_b 12 to 14, z 0.05 to 0.30). r_ta is 13.3 to
  13.4 R_3. Both GO lanes' NOT EVALUABLE reasons are data reasons (r_ta not reached in the stack; sigma(f_ret) 0.9 to 1.8
  against the frozen 0.20), found in their RESULT files. **NO POWER stays.**

### Row 26 (AZ2, AZ2R, MDZ1)
- **AZ2 / AZ2R cannot be entered.** Their scripts contain no layout term (0 tokens under A1's list) and import only
  json, numpy and scipy, with no `exec`. The a0(z) they test comes from the expansion history alone.
- **MDZ1 is entered on both footings.** No MUSE-DARK node is above v* (v_L / v* at most 0.698 / 0.577). But the base
  window (log g_bar >= -11.5) lets a point-mass body of log M_b 10.2 to 11.3 at z >= 0.82 place points beyond R_3 (31 of
  156 nodes; largest r_win / R_3 1.53), where the adopted mass differs from the law's by up to **0.157 / 0.136 dex**,
  above RSC1's 0.02 dex line. MDZ1 has no per-galaxy data on disk, so the row cannot be re-run. As frozen the word is
  **NO VERDICT (ENTERED, NOT RE-RUN)**, READING CHANGED. The r_win x 1.2 bracket gives the same word, so it is ROBUST.

## 2. Twins

- TW1 (R_fold in place of R_3): fails KA1 in both scripts (Milky Way R_3 185.8 kpc against 99.5); no word printed;
  exit 1 (`rnp1_galaxy_MUTATE.out`, `rnp1_groups_MUTATE.out`).
- TW2 (R_3 x 0.1): bites. Row 9 gains discs beyond R_3 (largest e 1.31 / 1.31, `rnp1_galaxy_TW2.out`). Row 17's median
  moves by 0.101 / 0.106 (line 0.005), back to the reference (0.597).

## 3. Post hoc (after every frozen word; no word or label changes). `rnp1_posthoc.out`

- **Row 26.** The MDZ1 entry sits only at large radii. The smallest R_3 among the entering nodes is 26.2 kpc, and the
  mass change first passes 0.02 dex at 32.6 / 33.2 kpc. For the worst node (log M_b 11.3, z 1.434: R_3 61 kpc) it passes
  at 64 kpc. The sign is positive everywhere: beyond R_3 the adopted form holds more mass than the law, so it would
  make the inferred a0 rise. That is the same sign as MUSE-DARK's measured rise. The entry is real only if MUSE-DARK's
  points reach beyond about 26 to 33 kpc with g_bar above 10^-11.5. Typical MUSE curves probably stop well inside
  that, but this lane has not read the paper's radii (PROVISIONAL). If they do stop inside it, the row would read
  EQUALS THE LAW. That reading is not frozen here.
- **Row 17.** B-REM equals the primary to every printed digit because the share-spread term is 0 for every group
  (rem / T = 0: the law's phantom at r_ta already fills the share). The junction factor t is 0.71 to 0.82.
- The adopted q (0.698 / 0.703) is above the law's (0.651 / 0.654) even though the law is unscaled inside R_3. At R500
  the junction's reference-shaped part, t [C_R(r) - C_R(R_3)], adds more than the law's capped phantom would have.

## 4. Limits

- Row 9 and 10 radii are the source lanes' own (ring radii; U4L1's 2 R_e aperture). Point baryons are used in the mass
  change, as in RSC1. Inside R_3 the change is identically 0, so this matters only for row 26.
- Row 10's measured-speed bracket uses a stated simplified model (spherical enclosed mass, exponential discs, n = 1 law),
  not U4L1's Freeman-disc kernels. Only the shift is used.
- Row 17's adopted layout is XJ1's junction transcribed into SRJ1's group system (CRITERIA section 1), with SRJ1's law
  layout (FRZ1 mode B, stiffness fraction fc) as "the law's own halo". The fold radius and r_ta for group masses
  (log M above 12) are SRJ1's and XJ1's extrapolations as M^(1/3). The group data are RB1's.
- Row 18 uses a mass-redshift grid, not the GO stacks' own haloes. The identity holds by construction of the exact
  junction, so the grid only confirms it numerically.
- Row 26's MDZ1 test uses the window's point-mass radius r_win, an upper bound. It is not the measured radii, which
  are not on disk. The x 1.2 bracket covers a disc's excess over a point mass only roughly.
- PROVISIONAL inputs (not read in full here): ALPAKA I, KMOS3D and ALMA data for U4_27928, Lovisari groups and KVM18,
  the DESI / eRASS1 group stacks, the DESI DR2 Lyman-alpha AP pair, MUSE-DARK's a0(z) and its window.
- CRITERIA_SHA256.txt, compile.txt and compile_MUTATE.txt had the lane's standing line appended at the result commit.
  The CRITERIA.md hash is unchanged.

## 5. Checks and compute

| check | result |
|---|---|
| KA1 Milky Way R_3 99.48 / 99.43, R_fold 185.81 / 185.78 kpc; mass ratio 1 inside | PASS (both scripts) |
| KA2 ALP1 membership | PASS (max rel dev below 1e-6; splits equal) |
| KA3 U4L1 R = 8.2713 kpc; 16 cells | PASS |
| KA4 RB1 / JNT2 reproduced, junction continuity, charge, monotone | PASS |
| KA5 row 18 charge identity | 4.4e-16 / 2.2e-16 |
| KA6 AZ2 and AZR scripts read | PASS |
| Lean `RNP1.lean` (entry rule, margins of rows 9, 10, 17, 18, 26, TW2 bite) | exit 0, no error, no sorry (`compile.txt`) |
| Lean `RNP1_MUTATE.lean` (6 false variants) | exit 1, an error in each (`compile_MUTATE.txt`) |

Compute: `rnp1_galaxy.py` 40 s, `rnp1_groups.py` 33 s, `rnp1_posthoc.py` 64 s, twins about 40 + 41 + 32 s. One process
at a time at nice 19, at most two together; well under 4 GB. Lean built with `lake env lean` from
`fable_independent_2026/lean_2026`.

## 6. Files

CRITERIA.md, CRITERIA_SHA256.txt, AMENDMENTS.md, rnp1_galaxy.py / .json / .out (+ _MUTATE, _TW2), rnp1_groups.py /
.json / .out (+ _MUTATE), rnp1_posthoc.py / .json / .out, RNP1.lean, RNP1_MUTATE.lean, compile.txt, compile_MUTATE.txt.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
