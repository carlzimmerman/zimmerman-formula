# XCF1 FROZEN CRITERIA: how much of the law's demand inside R_k has actually crossed k times (2026-11-21)

Scratch lane, untracked (commit freeze until Gaia DR4). Written and hashed before any graded number exists.
Cold dark energy is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt
1.1312e-10 m/s^2, never pooled.

## 0. What was read before freezing (disclosure)

- MBS1 RESULT.md, mbs1_screen.py, mbs1_posthoc_A1.py and the first rows of mbs1_posthoc_A1.json (t* per cell, e.g.
  canonical 9.4 z0 k2 t* 5.99 Gyr; ranges 3.0-10.8 canonical, 2.6-9.4 alt as stated in RESULT.md).
- RRG1 rrg1_budget.json row format (x_k, R_k_kpc, C_R_k; one dwarf row: canonical z0 k2 8.0, R_k 14.37 kpc, x_k 37.23).
- XJ1 xj1_shells.py and the at_z block of shells/xj1_shells_canonical_M10.45.json (law ON: R_fold 139.30, R_2 95.01,
  R_3 74.55 kpc at z 0; first crossings near z 8.5 in its series).
- FLD1 fld1_shells.py and the metadata of runs/hubble_canonical_M10.45_zi10_N2400_lawoff.json (law OFF: R_fold(end)
  160.87 kpc, first crossing outside 3 kpc at z 7.0, outside 30 kpc at z 3.1).
- No per-shell crossing count, no f_k and no crossing epoch has been seen by me. The shell tables do NOT store per-shell
  counts (only R_1..R_3 = largest radius among shells with >= 1, 2, 3 centre passages), so a light re-run is needed.

## 1. Machinery (no new physics)

`xcf1_shells.py` executes FLD1's `fld1_shells.py` unchanged except for stated text insertions (as XJ1 did):
(i) a per-shell count of centre passages (the reflection at the wall; XJ1's definition of a crossing) and the cosmic time
of each shell's 1st..6th passage; (ii) XJ1's three series columns R_1, R_2, R_3; (iii) snapshots of all shell radii and
counts at z = 3.0 and z = 0.3 (and the end state, z = 0). These insertions do not touch the dynamics.

Arms:
- **REC (primary)**: law OFF (`law='off'`): CMB-cold self-gravitating dust falling on the ramped point-mass baryons from
  z = 10 in the Hubble flow, FLD1's independent-shell equation (each shell feels its Lagrangian charge MX), reflection at
  RS = 0.3 kpc with FLD1's energy correction. This is the dust phase C* requires before conversion.
- **EX (robustness)**: as REC, but each shell feels the charge actually inside its current radius (shells sorted every
  step). Behind the fold the record's independent-shell equation is not exact; EX is the exact spherical version. If any
  word differs between REC and EX on a footing, that word is suffixed "(NOT ROBUST)".
- **ON (known answers only)**: law ON, REC equation, canonical log M_b 10.45 (XJ1's run).

Masses: KiDS log M_b 9.4, 10.45, 10.7, 10.9 (graded); dwarfs 8.0, 9.0 (reported, no word). Both footings, separately.
N = 2400, z_i = 10, scaled grid (FLD1 defaults).

## 2. Quantities

For each footing, mass, z in {0, 0.3}, k in {2, 3}:
- R_k and C_law(R_k) are taken from RRG1 (rrg1_budget.json rows `footing|z|k|logMb`: R_k_kpc, x_k), with
  C_law = 2 x^2 / (sqrt(1 + 4 x^2) + 1) at x = x_k, in units of M_b (exactly MBS1's demand).
- Q_k(z) = total charge (sum of dM, in M_b) of the shells that have completed >= k centre passages by cosmic time t(z).
- **f_k = Q_k / C_law(R_k)** (primary; Lagrangian: all k-crossed charge wherever it sits, the most a conversion at the
  k-th crossing can supply).
- f_k^in (reported): the same, restricted to shells whose radius at z is < R_k.
- Conversion epochs: charge-weighted median (and 10th / 90th percentiles) cosmic time of the k-th passage of the
  k-crossed shells; and of their FIRST passage (collapse).
- Cosmic time from FLD1's own Cosmo (t_of_a), per footing.

## 3. Words (per footing; graded on the 16 KiDS cells: 4 masses x z {0, 0.3} x k {2, 3}; REC arm)

- **Amount**: "ENOUGH HAS CROSSED" if f_k >= 0.794 in every KiDS cell; "TOO LITTLE HAS CROSSED" if f_k < 0.794 in any
  KiDS cell (with the count of failing cells).
- **A1 timing**: MBS1's A1 says the infall pays only if the converted charge collapsed no earlier than t*(cell)
  (mbs1_posthoc_A1.json, same footing / mass / z / k). "A1 MET" if, in every KiDS cell, the charge-weighted median
  cosmic time of the FIRST passage (collapse; D_ta's t is the collapse epoch) of the k-crossed shells is >= t*(cell);
  "A1 NOT MET" otherwise (with the count). Reported beside it, no word: the same with the k-th passage epoch, the
  fraction of the converted charge that collapsed at t >= t*, and t* recomputed with MBS1's D_ta for Q = Q_k.
- **W1 early**: BBN (z ~ 4e8) and CMB (z 1090) precede the run start (z = 10, pure Hubble flow): zero crossings there
  by construction (structural, stated, not a test). Graded at z = 3: "W1 MET AT z 3" if the k-crossed charge at z = 3 is
  zero for k = 2 and 3 in every KiDS cell; "W1 NOT MET AT z 3" otherwise, with the k-crossed charge in M_b and as a
  fraction of the z = 0 k-crossed charge. (A nonzero value means C* converts inside forming galaxies before z = 3; it
  is not a statement about the FRW background, which has no crossings.)

## 4. Known answers (all must pass, else the lane word is "NO VERDICT (known answer failed)")

- KA1: ON arm, canonical 10.45: series columns (all 8 of XJ1's) equal XJ1's stored
  shells/xj1_shells_canonical_M10.45.json to 1e-9 relative; R_fold(z 0) = 139.30 kpc (+-0.05).
- KA2: ON arm: R_2/R_fold at z 0 = 0.68 +- 0.005 and R_3/R_fold = 0.535 +- 0.005 (XJ1).
- KA3: REC arm, canonical 10.45: first 5 series columns equal FLD1's stored
  runs/hubble_canonical_M10.45_zi10_N2400_lawoff.json to 1e-9 relative; R_fold(end) 160.87 kpc.
- KA4 (internal): in the ON arm, the largest z = 0 radius among shells with count >= 2 (from the per-shell counts)
  equals the series' R_2 at the final output to 1e-9 relative (the per-shell count is XJ1's count).

## 5. MUTATE twins (graded on the same cells; at least the one aimed against the main word must change it)

- MU1: k -> 4 in place of k (same R_k and C_law as the k cell). Aimed against "ENOUGH HAS CROSSED" (fewer crossers).
- MU2: demand C_law divided by 10. Aimed against "TOO LITTLE HAS CROSSED".
- If the main word is ENOUGH, MU1 must change it; if TOO LITTLE, MU2 must change it; otherwise the lane word is
  "NO VERDICT (MUTATE did not bite)". The other twin is reported.

## 6. Limits stated in advance

Spherical, radial orbits, point-mass baryons with FLD1's ramp, no mergers, independent-shell equation in REC
(EX corrects it), reflection at a 0.3 kpc wall as the centre passage. A crossing here is a centre passage of a
Lagrangian shell; the stream count of C* (Morse index) is counted the same way in XJ1 / CSK1. Nothing is fitted.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
