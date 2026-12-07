# VKZ2 stage 2 RESULT: frozen word AQUAL PREFERRED on both footings (sample), every row flagged NEITHER DESCRIBES THE DATA

kappa = 1/2 FITTED. Footings never pooled: canonical a0 = 9.3603e-11, alt 1.1312e-10. Form B, rule 6 and P9 stay
ADOPTED. Adopts nothing. The G-table is untouched.

## Record

- **Criteria:** `VKZ2_STAGE2_CRITERIA.md`, committed alone before any cube was fitted (origin 8699c5b878).
- **Departures:** `VKZ2_STAGE2_DEPARTURES.md`. D1-D3 cover the inclination range, the rotation sign and the own LM
  solver. D4 moved the AQUAL grid to 480 x 96 after the frozen 240 x 96 grid failed its own C2b ladder. Every
  departure was committed before any mock or real pass-2 fit.
- **Data:** `VKZ2_STAGE2_DATA_MANIFEST.md` lists URLs, sizes and checksums. The cubes are not in the repository.

## The test

- Five public edge-on HI cubes were each fitted with a simultaneous 10-ring, all-free model: Sigma, V, sigma_HI, a
  Gaussian thickness h and a y-offset per ring, plus the global centre, v_sys and i. NGC 891 also has a thick layer.
  - The four HALOGAS cubes are convolved with their Gaussian beam.
  - UGC 1281 is convolved with its Apertif dirty beam, in both the fit and the mocks.
- The measured h(R), with sigma_HI(R) as the hydrostatic dispersion, is compared with the thickness each model predicts
  at the measured sigma:
  - the exact AQUAL field per footing (QX4 solver, gas layer at its fitted thickness);
  - Newton plus GR halos fitted to the same SPARC curve and baryons: NFW and ISO, at q = 1.0, 0.7, 0.6 and 0.5.

## Recovery and gate (M3-M5)

There are 12 mock fits per galaxy: planted AQUAL (P_A) and planted spherical NFW (P_H), each in 6 noise boxes cut from
the same cube.

| galaxy | resolved rings | unresolved rings | max abs bias of h (resolved) | max scatter of h (resolved) | passes |
|---|---|---|---|---|---|
| NGC 891 | 9 / 10 | 1 | 0.01 | 0.07 | yes |
| IC 2233 = UGC 4278 | 9 / 10 | 8 | 0.07 | 0.08 | yes |
| NGC 5023 = UGC 8286 | 10 / 10 | none | 0.07 | 0.09 | yes |
| NGC 5229 = UGC 8550 | 9 / 10 | 10 | 0.04 | 0.12 | yes |
| UGC 1281 (Apertif, dirty beam) | 6 / 10 | 1, 8, 9, 10 | 0.11 | 0.14 | yes |

- **Gate: 5 of 5 pass (line 5), so the gate is REACHED.** On the strict A6 reading, which drops UGC 1281, the count is 4
  and the frozen word would be NOT EVALUABLE.
- **C4 known-answer power (canonical, reading A):**
  - planted AQUAL gives AQUAL PREFERRED in 6 of 6 realizations;
  - planted halo gives HALO PREFERRED in 6 of 6.
  - So the test has power.

## Grade (K3-K6)

D = chi2_halo - chi2_AQUAL. Dmin is the minimum over the 8 halos and Dsph over the 2 spherical halos. The line is 9.

| galaxy | canonical word (Dmin_A / Dsph_A) | alt word (Dmin_A / Dsph_A) | chi2/N, AQUAL can. | chi2/N, best halo |
|---|---|---|---|---|
| NGC 891 | AQUAL PREFERRED (34311 / 82490) | AQUAL PREFERRED (44877 / 93055) | 9152 | 12965 (ISO q 0.5) |
| UGC 4278 | AQUAL PREFERRED (170 / 2484) | DEGENERATE (NON-THERMAL PRESSURE) (-476 / 1838) | 343 | 361 (NFW q 0.5) |
| UGC 8286 | AQUAL PREFERRED (2890 / 10387) | AQUAL PREFERRED (2889 / 10387) | 227 | 516 (NFW q 0.5) |
| UGC 8550 | AQUAL PREFERRED (3282 / 6958) | AQUAL PREFERRED (3542 / 7218) | 663 | 1027 (ISO q 0.5) |
| UGC 1281 | DEGENERATE (NON-THERMAL PRESSURE) (6 / 47) | DEGENERATE (WITH OBLATE HALOS) (-9 / 33) | 10 | 11 (ISO q 0.5) |

- **Sample word (K6), canonical: AQUAL PREFERRED.** Dmin is 41058 in reading A and 41550 in reading B; Dsph is 102470.
- **Sample word (K6), alt: AQUAL PREFERRED.** Dmin is 51222 in A and 52279 in B; Dsph is 112634.
- **Oblate degeneracy.** The best halo is always the flattest, q = 0.5. Spherical halos do much worse in every galaxy.
- **The flag carried on every row is NEITHER DESCRIBES THE DATA.** chi2/N is 10 to 9000 for every model.
  - The errors are the mock-recovery scatter, 1-14 %. The mocks are drawn from the same model family the fitter uses,
    so that scatter measures noise only, not model error.
  - The cube fits themselves do not reach the noise. chi2 per voxel after pass 2 is 42.4 for NGC 891, 7.9 for UGC 4278,
    3.7 for UGC 8286, 2.4 for UGC 8550 and 0.98 for UGC 1281.
  - So the frozen Delta values are not significances. The frozen word stands as written; read it with this flag beside
    it.

## MUTATE and Lean

- **MUTATE:** with h_obs x 1.5, the sample min S_A moves from 41058 to 478 (canonical) and from 51222 to 107 (alt). That
  is a move of at least 9, so it PASSES. The words stay AQUAL PREFERRED but sit close to the line.
- **Lean:** `VKZ2S2.lean` exits 0. It checks the gate count, every per-galaxy and sample word, C4, MUTATE and the
  post-result lines. `VKZ2S2_MUTATE.lean`, which claims HALO PREFERRED on the canonical sums, exits 1.

## Post-result information (not frozen, changes no word: `vkz2s2_post.py/.out`)

- **Errors scaled per galaxy so the best model has chi2/N = 1:**
  - sample Dmin is 23.6 canonical and 22.9 alt; Dsph is 77.5 and 77.1;
  - leave-one-galaxy-out Dmin is 10.9 to 22.6 canonical and 10.2 to 23.4 alt, lowest when UGC 8286 is dropped. It
    stays above 9 every time.
  - Per galaxy, only UGC 8286 alone crosses the line, at 12.7. The others are 0.5 to 5.6, or -1.3 to -0.8 for UGC
    4278 alt and UGC 1281 alt.
- **Rings where AQUAL's prediction is closer to the measured h than the best oblate halo's:** 26 of 43 in all.
  - NGC 891 7/9, UGC 4278 5/9, UGC 8286 6/10, UGC 8550 6/9, UGC 1281 2/6.
  - Rings with sigma_HI on a bound (2 or 30 km/s) removed: 25 of 41.
- **Median of h_obs / h_pred:**
  - for AQUAL, canonical: 0.91, 0.93, 1.10, 1.02, 1.42;
  - for the best halo: 0.86, 0.66, 0.96, 0.80, 0.90.
  - The measured layers are as thin as AQUAL predicts in four galaxies. The flattest halo predicts them thicker than
    measured (h_obs / h_pred 0.66-0.96). UGC 1281, the Apertif dirty-beam galaxy, is the exception: its measured layer is thicker than both.

## By-hand expectation against the result

- **Guessed:**
  - NOT EVALUABLE (power) was live;
  - otherwise HALO PREFERRED in reading A, possibly rescued to DEGENERATE (NON-THERMAL PRESSURE) in reading B.
- **Both guesses were wrong:**
  - Recovery passed in all 5 galaxies, because the all-ring cube model resolves 0.05-0.3 kpc layers well below the beam
    at these S/N values.
  - The measured layers came out thin (0.2-0.3 kpc in the inner discs), not "a few hundred pc thick".
- **The by-hand AQUAL estimate of h ~ 0.15 kpc at NGC 5023 R = 6 kpc** assumed sigma = 8 km/s. The fit measures 10 km/s
  there, giving AQUAL h_pred of 0.36 against h_obs of 0.28 (best halo 0.45).

## Systematics (red-team, not graded)

1. **The errors.** The recovery scatter understates the real error by sqrt(chi2/N) ~ 3-95. This is the main weakness.
   Error scales fitted against the data, rather than taken from the mocks, would be a stage-3 criterion.
2. **Inclination.** The mocks start from the fitted inclination; i is free in [80, 100] but stays close to its start.
   An i - h degeneracy larger than the mocks probe is not excluded.
3. **Warps and asymmetry.**
   - NGC 891 has a known lopsided outer disc and an extended halo layer; the fitted thick layer is f 0.26, h 1.99 kpc,
     dV 20.5 km/s.
   - UGC 4278's outer rings hit the sigma bound of 30 km/s, the signature of an unmodelled warp along the line of sight.
     Those rings are in the grade because they passed recovery.
4. **The sigma_HI used as the hydrostatic dispersion is the fitted line width.** Unmodelled streaming inflates it, and
   both models then predict thicker layers. A sigma that is too large moves every model the same way, not toward
   AQUAL.
5. **Baryons.**
   - Upsilon 0.5 / 0.7 fixed. The stellar scale height uses z_d = 0.196 Rd^0.633.
   - The halos are fitted to the SPARC curve with SPARC distances. The cube's own distance enters only through the
     ring radii, which are set to 1.25 RHI.
6. **Ring 1 of UGC 1281 and NGC 891.** Pass 1 put Sigma = 0 there. Both rings are unresolved and out of the grade.

## Files

- **Code:**
  - `vkz2s2_model.py` (cube model, C1);
  - `vkz2s2_fit.py` (prep, pass 1, pass 2, mocks);
  - `vkz2s2_kz.py` (AQUAL and halo fields, h_pred, grading);
  - `vkz2s2_run.py` (planting, recovery, grade, C4, MUTATE);
  - `vkz2s2_c2.py` (C2);
  - `vkz2s2_queue.py` (niced, capped queue);
  - `vkz2s2_post.py` (post-result).
- **Outputs:** `vkz2s2_c2.json/.out`, `vkz2s2_grade.json/.out`, `vkz2s2_grade_MUTATE.json/.out`, `vkz2s2_post.json/.out`.
- **Compute:** about 2 h wall on at most 4 niced workers (2 while FPP2, RGR1 or CAN1 ran): 5 pass-1, 60 mock
  and 5 pass-2 fits.
