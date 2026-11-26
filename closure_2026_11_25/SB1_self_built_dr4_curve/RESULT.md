# SB1 RESULT: the DR3 gate PASSES; the self-built curve counts for Gaia DR4 (row P2)

Run 2026-11-25 (EST), before any Gaia DR4 byte exists. Criteria `FROZEN_CRITERIA.md` (76de9a3cd8, committed alone),
amendment `AMENDMENT_A1.md` (3004ed1287, committed alone before any code). kappa = 1/2 FITTED; not theory closed.
Nothing here says the data favour the framework.

## Words
- **K1 PASS** (Ou+24 Table 1 transcription: 37 rows, star counts sum to 33,335).
- **K2 PASS** (frame round trip of the solar velocity: 0 km/s).
- **K3 PASS** on the second run: SB1's velocities match Ou's catalogue columns, median |diff| vR 0.032, vphi 0.005,
  vz 0.117 km/s. Run 1 read K3 FAIL (vphi 436 km/s): a sign bug in SB1's v_phi (negative for disc rotation), compared
  against |Ou's v_phi|. vR and vz already matched to 0.03 / 0.12 km/s; the 436 km/s was exactly twice the rotation speed.
  The sign was fixed in the code only (no criterion changed); run 1's output is kept as
  `sb1_dr3_run1_K3_SIGN_BUG.out/.json`. Stated because the criteria say a K3 failure stops the lane: it stopped, the
  cause was a coding error in SB1's own convention, not a frame mismatch, and the rerun is the first run that reached
  the gate.
- **GATE PASS** (`sb1_dr3.out`): chi^2/N 0.72 (<= 1.5); worst bin 2.34 sigma (<= 3); 37 of 37 radii; slope 15-27.5 kpc
  SB1 -0.354 +- 0.162 against Ou's -0.343 (within 1 sigma).
- **MUTATE bites** (`sb1_dr3_MUTATE.out`, v_phi x 1.05): chi^2/N 57.94, worst 16.11 sigma, GATE FAIL, exit 1.
- **Lean** `SB1.lean`: 6 theorems, exit 0 (`compile.txt`). Twin `SB1_MUTATE.lean`: 6 of 6 fail (`compile_MUTATE.txt`);
  the first twin run had 5 of 6 (`compile_MUTATE_run1_5of6.txt`: the mutated helper still proved the mutated
  mutate-numbers theorem); its number was changed so the twin must fail, the certificate itself unchanged.

## Notes, against interest
- Disc sample 33,743 against Ou's 33,335 (1.2 % more); not a gate criterion. Ou's catalogue file is the parent sample;
  the difference is in the disc cuts' details (for example ALPHA_M as [alpha/Fe]).
- SB1's DR3 outer slope, -0.354 +- 0.162 (bootstrap, this lane), is steeper than form B's sealed -0.148 (canonical) /
  -0.136 (alt) and the NFW's -0.174. The bootstrap error is wide because of the outer bins; the record's own S3 test
  (Ou+24 with Jiao+23) reads Z -3.63 / -3.90 against form B. P2's slope row is expected to read against form B on DR4.
- The gate is a near replay of Ou+24 (their own parallaxes, catalogue and solar parameters). A PASS shows the code
  reproduces their curve; it does not show the method is right.

## Next (FROZEN_CRITERIA section 5)
The DR4 run joins the catalogue's Gaia ids to DR4 proper motions and reruns the same code (`--run dr4 --pm FILE`). The
gate result is hashed in `GATE_SEAL.md` before any DR4 byte exists.

## Files
`sb1_curve.py`; `sb1_dr3.out/.json`; `sb1_dr3_MUTATE.out/.json`; `sb1_dr3_run1_K3_SIGN_BUG.out/.json`; `ou24_table1.json`;
`SB1.lean`, `SB1_MUTATE.lean`, `compile*.txt`. Ou's catalogue stays outside the repo (CC BY; sha256 of the FITS in the
run output; zip sha256 in AMENDMENT_A1.md).
