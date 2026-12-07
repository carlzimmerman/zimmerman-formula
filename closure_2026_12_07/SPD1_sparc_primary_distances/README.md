# SPD1: the G10b tilt fail is not an H0 distance artefact; G10b HOLDS on both footings

Kappa = 1/2 FITTED; not theory closed. Footings never pooled. Adopts nothing. Criteria `SPD1_CRITERIA.md`
(abd5b72d4a, committed alone first); departure D1 (38e62acd05, post result, committed alone before its number).
Opened on the owner's "yes open the SPARC primary distances lane" after the 12-07 LCDM-assumption audit (rows 1-2:
97 of 175 SPARC distances are Hubble-flow at H0 = 73, while a0 is Planck-footed at 67.4).

## Plainly
The audit's suspicion was that the canonical G10b fail (exact-field tilt +0.170 against 0.15) might come from
Hubble-flow distances on the wrong H0. It does not.
- On the 50 galaxies with TRGB / Cepheid / supernova distances (no H0 at all) the canonical tilt is +0.160; adding the
  Ursa Major cluster galaxies gives +0.235. The fail is there without any Hubble-flow distance.
- Putting the 97 Hubble-flow distances on the footings' own H0 (D x 73/67.4) moves the canonical tilt the wrong way for
  the law: +0.180 (160x48) and +0.200 on the finer grid. Alt stays at +0.110 and passes.
- G10a passes in every row on both footings, except alt on the primary-distance subsets, where median U falls just
  under the 0.50 window (0.49 / 0.46) with rms 0.047-0.050.
- Every tilt reading has a bootstrap sd of 0.09-0.20, so none is RESOLVED; the word is the frozen line's, without error.
- My by-hand guess (tilt falls, G10b canonical flips to pass) was wrong.

## Words
| row | canonical | alt |
|---|---|---|
| H1 P (TRGB/Ceph/SN, n 50) | t +0.160 (sd 0.200) TILT FAILS, NOT RESOLVED; S 0.0461 @ U 0.55 PASSES | +0.090 (0.136) PASSES, NOT RESOLVED; S 0.0470 @ U 0.49 FAILS (U) |
| H1 PU (+ UMa, n 78) | +0.235 (0.182) FAILS, NOT RESOLVED; S 0.0489 @ 0.51 | +0.140 (0.126) PASSES; S 0.0496 @ 0.46 FAILS (U) |
| H1 HF (n 97, catalogue D) | +0.155 (0.176) FAILS | +0.075 (0.151) PASSES |
| H2 frozen word | GRADER FAILED (K4 0.0060 vs 0.005) | GRADER FAILED |
| H2 reading, 160x48 | +0.180 (0.127) FAILS, HOLDS; G10a PASSES 0.0564 @ 0.54 | +0.110 (0.090) PASSES, HOLDS; G10a 0.0577 @ 0.51 |
| D1 ladder (post result) | +0.200 FAILS, GRID-STABLE (|dt| 0.020, at its line) | +0.110 PASSES, GRID-STABLE |
| H3 at a0 9.64e-11 (information, partly circular) | +0.170 FAILS | - |

Algebraic law beside every row: tilt -0.11 to +0.09, passes everywhere. The fail is the exact AQUAL field's, as QX11 said.

## Controls
K1 subset = all reproduces QX11 (+0.170 / +0.090) and QX8's S exactly. K2 re-solve determinism |dT| 0. K3 rescale
bookkeeping 1e-14. K4 ladder on three rescaled galaxies 0.0060 > 0.005: FAIL (QX8's own K5 read 0.0032); D1's full
ladder: per-galaxy max |dT| median 0.002, worst 0.031 dex. Mutation (g_obs x 1.5 at Vflat < 100): tilt +0.60 to +0.77,
caught on every subset, H2 and D1, both footings.
Lean: SPD1.lean exit 0; SPD1_MUTATE.lean exit 1.

## Not covered
No new distance catalogue (Tully-Fisher distances would reuse the rotation speeds). The a0 footing stays Planck-built;
inclinations, the U window and the bulge 1.4 x U unchanged (audit row 8). The subsets are information about where the
fail lives; G10b is a full-sample statistic.

Files: spd1.py, spd1.out/.json, spd1_MUTATE.out/.json, spd1_d1.py, spd1_d1(_MUTATE).out/.json, run_solve*.txt,
parts/ (h2_*, h2L_*, h3, k2_*, k4_canonical), Lean files and outputs.
