# MWB1: the scorer for form B's sealed Milky Way rows on Gaia DR4 (pre-data)

Commissioned by owner decision 2026-11-24b (`prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md`,
local 8c5637703b, sha256 f060081b...). Criteria committed alone first (4126da29dc); amendment A1 committed alone before the
DR3 rehearsal (71ecf67a7b). Offline; nothing downloaded. kappa = 1/2 FITTED; footings never pooled; not theory closed.
Nothing here says the data favour the framework. Every DR3 number here is NON-SCORING.

## Verdict: READY, with one finding against the seal's own wording

- **Self-test: ALL PASS** (`mwb1_selftest.out`). C1 hash gates (a changed byte refused); C2 the census bands equal
  CFG553's to 0; C3 an RM-v-truth curve reads consistent for RM-v (chi^2 0.00); C4 an NFW-truth curve prefers the NFW
  (dchi^2 -27.8 canonical / -48.6 alt); C5 the slope estimator (Kepler -0.5, flat 0); C6 the vertical bracket (inside the
  RM / PD gap reads NO VERDICT, far below reads EXCLUDED (vertical)); C7b (A1) the direction-averaged external-field
  change is at most 0.0003 %.
- **C7 FAILED AS FROZEN** (run 1 kept, `mwb1_selftest_run1_C7_FAIL.out`; amendment A1). The actual-field external field
  is a **dipole**: in the direction along the field V shifts by up to -3.44 % / +3.33 % at 60 kpc (canonical; alt
  -3.17 / +3.07), -1.42 / +1.40 % at 27 kpc, and the average over directions is zero to 0.0003 %. The decision's
  "at most 0.6 % of y_N" was right as arithmetic and wrong as a bound on V (the correction goes as sqrt(e_N / y_N)).
  Algebraic estimate, not a QUMOND solve.
- **Mutation twins:** MUTATE 1 (RM-v <-> NFW) DETECTED; MUTATE 2 (one byte of the sealed JSON) DETECTED (refused).
- **Lean:** `MWB1.lean`, 12 theorems on the label rules, exit 0 (`compile.txt`); twin `MWB1_MUTATE.lean`, 12 of 12 fail
  (`compile_MUTATE.txt`; a first twin of `scalar_exclusive` stayed true and was made false before this was written).

## DR3 rehearsal (NON-SCORING; `mwb1_dr3_rehearsal.out`)

Ou+24 (Gaia DR3) and Eilers+19 run through the scorer as if they were DR4 analyses, with criteria section 4's error
model (CFG532's per-point errors, which include 3 % inside 22 kpc and 15 % beyond, plus a 3 % correlated normalisation).

| row (canonical / alt) | Ou+24 | Eilers+19 |
|---|---|---|
| P2 vector | chi^2 RM-v 8.3 / 7.9, NFW 6.6 / 6.6 of 37: NOT DIAGNOSTIC | 8.6 / 8.8, NFW 7.2 of 38: NOT DIAGNOSTIC |
| slope 15-27.5 kpc | -0.325 +- 0.074 against RM-v -0.157..-0.137 / -0.145..-0.126: NOT DIAGNOSTIC | -0.278 +- 0.071: NOT DIAGNOSTIC |
| V(20), V_c(R0) | NOT DIAGNOSTIC | NOT DIAGNOSTIC |
| K_z(R0, 1.1) = 66.4 +- 2.2 (CFG516's value) | NO VERDICT FOR FORM B (inside RM-phi's band) | — |

**Read this with care.** The slope row reads NOT DIAGNOSTIC here only because this error model gives the slope +- 0.074.
CFG532's own slope test on the same giants (Ou+24 with Jiao+23, independent errors) gives +- 0.045 and Z -3.63 / -3.90
against RM-v, which the decision quotes. On DR4 the label depends on the error each DR4 analysis publishes; a
DR4 curve with errors like CFG532's test would read against form B on this row if the decline stays at -0.32.

## Open for the owner (not decided here; the sealed rules apply until answered)

- **The external-field dipole at 30-60 kpc.** For a measurement that averages over azimuth or over the sky (the usual
  halo-tracer Jeans analysis), CFG553's numbers stand. For a one-direction measurement the model is off by up to
  about 3 % at 60 kpc, more than the 2 % V_c floor. The options are to leave the rules as sealed (state the dipole beside
  any one-direction P5 label) or to add the dipole in quadrature to the P5 floor before 2026-12-02.

## Files

`FROZEN_CRITERIA.md`, `AMENDMENT_A1.md`, `mwb1_score.py`, `mwb1_selftest.out`, `mwb1_selftest_run1_C7_FAIL.out`,
`mwb1_selftest_MUTATE1.out`, `mwb1_selftest_MUTATE2.out`, `mwb1_dr3_rehearsal.out` / `.json`, `MWB1.lean`,
`MWB1_MUTATE.lean`, `compile.txt`, `compile_MUTATE.txt`. On release day: build one measurement JSON per qualifying
DR4 analysis (schema in the script's docstring) and run `python3 -B mwb1_score.py --score A.json B.json ...`.
