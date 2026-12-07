# MDS1: a dispersion lane for the MUSE-DARK cubes (criteria, frozen before any number)

2026-12-07. Opened on the owner's "open a dispersion lane for the MUSE cubes", relayed by the a0(z) session. Follows FN3c (`finish_2026_11_04/FN3c_musedark_new_hi/`, NOT DECIDABLE) and A0ZB4 (`../A0ZB4_level_gap_diagnostic_split/`, UNDECIDED). The law is g^2 / (a0 + g) = g_N (STANDING.md), on FN3's engine. kappa = 1/2 FITTED. Not theory closed. No cold component, no particle. Adopts nothing.

## What was known when this was written (disclosed, not blind)
- FN3c Arm O: with gas known exactly, K2 still fails (third-0 bias -0.142). Its information arm OS, with sigma_0 held at truth, clears lines (a)-(c). So the degeneracy is stellar mass against dispersion (pressure support).
- FN3c's mutation line (d') missed for the second time. The budget lever L_band x log10 2 does not predict the noisy-fit shift.
- A0ZB4: its P1 (a +30 % AD error detected) passed in 27 of 200, and its P3 was biased toward "mass". Ungraded, its gap tracks v/sigma: rotation-dominated discs sit at or above flat a0.
- FN3c's Opus lookup found no per-galaxy dispersion for these galaxies. The only independent number is a population prior, sigma_0 ~ 30 +- 10 km/s at z ~ 0.9 (Ubler et al. 2019, arXiv:1906.02737, read in the abstract; mostly M* > 1e9.5).
- Sample counts only, no outcome: the released v22 / sigma_0 of FN3's 71 primary galaxies has a median 2.76. A cut at v22 / sigma_0 >= 2.0 keeps 19 / 14 / 15 per third. That is the strictest cut in steps of 0.5 that keeps >= 12 per third (FN3's grader floor). 2.5 keeps 17 / 12 / 10.

## Routes considered, and one excluded on structure
- **Excluded: a sigma_0 measured from the same cube by a model-free fit (arctan curve + free sigma_0), then held fixed in the law fit.** The law fit already fits sigma_0 to the same line widths. A two-step fit on the same pixels adds no information. Holding sigma_0 at a value from the same data would understate its error.
- **Excluded for now: the sigma(R) profile shape (constant vs declining, Burkert et al. 2010).** Within a cube fit, an AD-coefficient or AD-form error trades exactly against the mass normalisation. It can't be tested without an independent mass. The route below sidesteps it instead.

## Arms (synthetic only; FN3's 71 templates, setup, bounds and engine)
Gas is realistic in every arm, because no gas ingredient exists: planted Sigma_HI = 6.0 x 10^N(0, 0.15), fitted at 6.0, as FN3b. Fresh seeds: noise 80261207 + id; draws 90261207 + id. S/N 30. Scenarios: flat and rising (0.6 (z - median z)). MUTATE a0 x 2 on the flat fits, in separate fields.
- **D1, population prior (gate candidate):** all 71 galaxies. sigma_0 is fitted with an added Gaussian residual (sigma_0 - 30) / 10 km/s.
- **D2, rotation-dominated subsample (gate candidate):** galaxies with released v22 / sigma_0 >= 2.0 (48 galaxies). sigma_0 is free.
- **D12, both (gate candidate):** the D2 subsample with the D1 prior.
- **D4, an independent per-galaxy sigma_0 at +- 5 km/s (information, the forecast of what would decide):** all 71 galaxies. The prior is centred on truth + N(0, 5) (seed 95261207 + id), width 5 km/s.
- **ADS, AD sensitivity (gate for attribution):** the flat scenario regenerated with the drift term x 1.3 (`drift_scale` 1.3 in the truth), fitted with 1.0, on the D2 subsample, with the same seeds as D2's flat run. Printed beside it, as information: the same on all 71 (ADF).

## Lines (each gate-candidate arm, all must pass)
- (a) abs(median bias) <= 0.07 dex in every third, flat.
- (b) flat Theil-Sen slope within 0 +- 0.10 per unit z.
- (c) planted 0.60 rise recovered within 0.60 +- 0.10.
- (d) MUTATE a0 x 2: the median shift is <= -0.15 dex in every third (it bites). The lever prediction L_band x log10 2 is printed beside it as information. This weakens FN3c's (d'), which twice used a lever that is not a prediction of noisy fits. The change is made after seeing that failure, and it is disclosed.
- (e) power and calibration, stricter than FN3b / FN3c: FN3's grader with FN3b's budget must label the flat scenario BAND CONSISTENT, and the rising scenario TENSION or RISE REQUIRED (not BAND CONSISTENT, not NOT DECIDABLE), on both footings.

**K2 PASSES if at least one of D1, D2, D12 passes (a)-(e).** Three tries are disclosed. The passing arm(s) are named.

## Attribution gate (A0ZB4's question)
- P1': on the K2-passing arm's sample, the planted +30 % AD error must shift the median fitted Delta, relative to the same-seed flat run, by at most 0.05 dex in every third.
- For D2 / D12 this uses ADS. For D1 it uses ADF, with the D1 prior added. ADS and ADF fits use the arm's own sigma_0 treatment.
- If P1' passes, a level read on that sample cannot be produced by an AD error of 30 % or less. That is how the lane meets A0ZB4's goal: by construction (insensitivity), not by detection.
- A0ZB4's own P1 (>= 140 of 200 detections) is a detection test on released quantities, and this lane does not re-run it.

## Decision
- **K2 fails for all three candidates:** RESULT = NOT DECIDABLE. Name what would decide it (D4 is the forecast). No cube byte is read.
- **K2 passes and P1' passes:** a real-cube read is frozen in its own criteria, committed alone. The cutout fetch (FN3's `fn3_fetch.py --approved`, about 0.98 GB of byte-range reads, kept outside the repo) is asked of the owner by name first. FN3's record requires the owner's yes for the fetch, and "open a dispersion lane" is not read as that yes. Grading on real data: both footings, never pooled; flat vs E(z) vs MUSE-DARK III's law; level as well as slope.
- **K2 passes and P1' fails:** NOT DECIDABLE for attribution. K2's pass is reported.

## Certificates and compute
- Lean `MDS1.lean` (decide on the scaled line comparisons) must exit 0. `MDS1_MUTATE.lean` (one comparison flipped) must exit 1.
- `nice -n 15`, `OMP_NUM_THREADS=1`, checkpoint per fit, SIGTERM exits 75. Script `mds1.py`, outputs `mds1_<arm>.*`.
- Any departure goes in a separate file, committed alone.
