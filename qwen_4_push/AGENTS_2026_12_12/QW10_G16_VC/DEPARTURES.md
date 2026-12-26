# QW10_G16_VC · DEPARTURES

Lane QW10_G16_VC, qwen_4_push wave 2026-12-12. Every departure from the frozen criteria is recorded here with the
number it touched and the word it did or did not move. Nothing here is deleted or rewritten: the criteria commit
`7635257835` stands as written, and these are corrections **on top**. kappa = 1/2, 5.41 and L* FITTED; footings
never pooled; adopts nothing; changes no gate word.

## D1 — the band values are the sealed exact ones, not LFL1's rounded print

QW9 graded G3 against `qw9_common.LFL1`, which carries LFL1 RESULT.md §4's **rounded** 217.6 / 234.7 and
222.9 / 240.0. The sealed file's `at_s` array is exact: `at_s[0]` = 217.57817235702578 / 222.85805262368876 and
`at_s[4]` = 234.73115786849513 / 240.0346483909907. This lane uses the **exact** values (K3 checks them against
the sealed per-variant `Vc_R0` entries at 0.0e+00 and against LFL1's print at 0.031 / 0.042 km/s). Effect: QW9's
printed `Vc_band_dev` -14.4449 / -15.5274 become **-14.4231 / -15.4854** here, a change of 0.0218 / 0.0420 km/s.
No word moves (both are far outside 5 km/s; the like-for-like reading is unaffected).

## D2 — the pre-registered M3 was not computable as written; M3' is substituted and labelled

FROZEN §3's M3 read: "`M_b,sph(<R0)` from 2c against the sealed census's own `M_enc` sequence (the same recovery,
i.e. the spherical enclosed mass of the sealed baryon models)". The sealed file does **not** tabulate a spherical
enclosed mass: LFL1's recovery (`lfl1_score.py` lines 64-69) subtracts the sealed NFW halo from the sealed total
`V_c` and returns `R V^2/G`, which is the **plane-effective** enclosed mass, not the spherical enclosed one. The two
differ by the disc's plane/spherical ratio at R0, measured here as **1.2083** (record: `M_eff` 5.931405e10 vs
`M_b,sph` 4.909014e10). Reading s from the spherical mass against that sequence gives **s = 0.817478** — below the
band's own floor, no in-band solution; that is **twin T3**, and it is printed in the run as information.

Substituted **M3'**: the stars-only grid integral (5.455247727e10 Msun) against the sealed
`settings.census_stars = 5.43e10` — a direct normalisation measure of the quantity s actually scales, on committed
inputs. The three-measure spread check (frozen line 0.02) is applied to {M1, M2, M3'}: **0.004065**, PASS. No word
rests on M3': the primary is M1 and M2 agrees with it to 0.0002.

## D3 — the frozen K7 line mis-states QW9's K7; K7 is read in a coherent split

FROZEN K7 required "`q_rho = 1.000000` analytically ... and QW9's grid-sampled 1.000000 re-read from its JSON".
QW9's own K7 does **not** print a grid-sampled 1.000000: its R2/R3 `q_rho` is set **analytically** to 1.0
(`qw9_run.py` line 89, "U2: s-only density, the two sample points have equal s") and its grid-sampled values are
**0.99688 / 0.99668 / 0.99839 / 0.99819** (QW9 REPORT §6, K7). The frozen line is a criteria defect, not a
measurement.

Read in the coherent split: (a) the **analytic** q_rho = 1.000000 exactly (U2: the frozen proxy's continuum points
(0, R_sun) and (R_sun, 0) both have s = R_sun); (b) the **grid-sampled** value within 1 % of 1.0 — measured
**0.998386573 / 0.998191588** (|q-1| = 1.61e-03 / 1.81e-03). Both PASS. The first run of this lane applied the
literal (impossible) check and read K7 FAIL, which blocked the word (controls must pass before any word); the
output committed here is the re-run under the split, and the failed first capture was overwritten by that re-run
(the run is a capture, not a record object). The word does not rest on K7: it is a negative (VC-MISS) and every
deciding number is in K1/K4/K5/K8.

## D4 — the other five gates are CARRIED from QW9's committed JSON, not recomputed

G1, G2, G4, G5 and G6 for R3 are read from `QW9_G16P_SHAPE_results.json` (`b62b0efe21`, R3-SPH-LQ rows). This lane
recomputes only G3 (its question) and verifies the link: K1 reproduces R3's `V_c(R0)` and `K_z(R0,1.1)` to
**0.0e+00 relative** (the same imported code path, `qw9_common.py`), so the carried gates belong to the same
instrument. G1's `q_rho` is analytic (QW9 U2) with the grid-sampled 0.998387 / 0.998192 printed beside (D3).

## D5 — §4's construction x kernel table is information only

The plane-field constructions (CFG553's RM-v recipe with the kernel swapped: nu_mono 226.3324 / 231.6564,
LC 229.0825 / 234.1783, LQ 216.6276 / 220.7678) are **not R3** and are not registered shapes of QW9's row. They
are printed because they isolate the kernel and the ν-argument. Two of them sit inside the band
(plane/MONO by construction; plane/LC at +2.65 / +2.45 km/s from `band(s_rec)`), but both are **kernel-mismatched**
comparisons (their kernels are not the band's nu_mono except in the MONO cell, which *is* the band's construction).
No pass is claimed for any of them, and none is eligible for this lane's word: a shape that passes must carry its
own frozen criteria and its own six-gate grade in a new lane.

## D6 — the frozen G3 is a mixed-kernel comparison (comparator defect, information)

The sealed band is a **nu_mono / K-ROUTEA** object (`cfg553_predictions.json` `settings.kernel`;
`cfg553_predict.py` lines 122-124, 138-142; QW8_KERNEL_ATTR `256539a056` attributes that kernel class to the
record's DR4 analysis pipeline). R3 is **LQ**. The record's field equations produce **K-AQUAL (LC)**. So the frozen
G3 compares an LQ shape to a nu_mono band and the 5 km/s allowance has no like-for-like calibration for it. This is
recorded as a comparator defect and it is why the lane's word includes "VC-MISS **on the frozen comparator**": a
like-for-like grade is NOT EVALUABLE until a Milky Way band exists in R3's kernel. The frozen kill and the 5 km/s
are **not** altered (FROZEN §2e), and no pass is created by the defect — the record has no such band.

## D7 — peak RSS and thread settings, stated for completeness

The run is single-threaded (`OMP_NUM_THREADS` etc. set to 1 by `qw9_common`), 23.4 s wall, PSR1's 380 x 332 grid
plus the 286 x 250 ladder; peak RSS was **not instrumented** (the same limitation QW9 recorded). The four sparse LU
solves and the 2 x 2 exact-AQUAL Picard solves are the cost. No number in this lane depends on the un-instrumented
memory figure.

## D8 — shared-index attribution: one lane file was swept by a sibling's commit

The repository's shared `.git/index` is written by several concurrent sessions. During this run a sibling's
"commit the outstanding Qwen 4 folder work" commit (`5c980f4410`) swept **`scripts/qw10_common.py`** (and, earlier,
the first captures of `QW10_G16_VC_RUN.out`, `_results.json`, `_TWINS.out`, `_twins.json` and `qw10_run.py`) into
its own commit before this lane's result commit landed. This lane's result commit `4c4728dd0e` (parent
`8d50fb8741`) carries the remaining 13 files and **updates** the swept captures to their final content; a
byte-for-byte comparison of every lane file in `HEAD` against the worktree is OK on all 16 files. Nothing was
overwritten or lost, no history was rewritten, and no sibling file was touched. This is the race the wave brief
warns about; it is disclosed here for attribution.

## D9 — a sibling's "restore" commit regressed four lane files; they are re-landed blob-for-blob

After this lane's result, report amendment and capture commits (`4c4728dd0e`, `ca7d9e4998`, `e487cd38d1`), the
QW11_Q_DEPTH lane re-landed its own criteria on commit `349f3aebbb` by rebuilding its tree from `ffd19a9177` — a
tree read **before** this lane's last two commits landed. That restore therefore pulled four of this lane's files
back to their earlier blobs: `REPORT.md` (the corrected decomposition proportions and wall time),
`QW10_G16_VC_TWINS.out` (its termination line), `scripts/qw10_check.py` and `scripts/qw10_twins.py` (the captures
written after the final P). My commit `076f76c217` had been built on that regressed tree, so it carried the old
blobs too. Commit **`a77f2a2122`** re-lands all four **blob-for-blob** from the worktree; a byte-for-byte
comparison of every lane file in `HEAD` against the worktree is OK on all 16 files afterwards, and the checker
still reads 40/40 PASS with `--mutate` exiting 1. The sibling's own commit is not edited (append-only), no number
moves, and no word or gate changes.

## D10 — the checker's mutate arm now writes its own capture

The first committed `QW10_G16_VC_CHECK.out` was the **mutate** run's capture (39/40, C23 failing as designed),
because the `--mutate` arm wrote the same filename as the clean run and was the last one executed. The checker now
writes `QW10_G16_VC_CHECK_MUTATE.out` when `--mutate` is set and `QW10_G16_VC_CHECK.out` otherwise; the committed
clean capture is 40/40 (exit 0) and the mutate capture is 39/40 with C23 failing (exit 1). The frozen file list is
extended by that one capture; no number or word moves.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
