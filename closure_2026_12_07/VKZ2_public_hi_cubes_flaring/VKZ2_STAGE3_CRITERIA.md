# VKZ2 stage 3 criteria (FROZEN before any stage-3 number)

kappa = 1/2 FITTED. Footings never pooled: canonical a0 = 9.3603e-11, alt 1.1312e-10. Adopts nothing.

These criteria are committed and pushed alone, before any new mock, grade or printed sigma table.

## Why stage 3 exists

- **Stage 2's frozen word** was AQUAL PREFERRED on both footings, but every row carried NEITHER DESCRIBES THE DATA.
- **Red-team line 4 of stage 2 was wrong in sign for this sample.**
  - The medians of h_obs / h_pred are 0.91-1.10 for AQUAL and 0.66-0.96 for the q = 0.5 halo.
  - If the true dispersion is lower than the fitted line width, every prediction thins. AQUAL then undershoots and the
    halo comes closer.
  - So an inflated sigma_HI favours AQUAL here. An outside reviewer (Neon) raised this, and the sign argument is right.
- **Two more weaknesses carry over:**
  - The h errors came from noise-only mocks.
  - The mocks started at the true inclination.

## Data and fits

- Same cubes, preps, pass-2 fits and stage-2 mock fits as stage 2. No new fetch.
- No real-data refit.

## S1. sigma table

For every galaxy, print sigma_HI(R) from the pass-2 fit. Each ring is marked as resolved or not (stage 3 recovery), and
as on a bound (sigma <= 2.05 or >= 29.95 km/s) or not.

## S2. Dispersion readings (each graded separately, both footings, readings A and B of stage-2 K4)

- **S0 (continuity):** sigma_used = sigma_fit, the stage-2 value. Printed only, not a stage-3 word.
- **S_int (internal, from the cube):**
  - Unmodelled streaming, projection along the line of sight and warps only add width. So the least-broadened rings
    bound the intrinsic dispersion.
  - s_low = the 25th percentile (numpy linear) of sigma_fit over the galaxy's resolved rings not on a bound.
  - sigma_used(R) = min(sigma_fit(R), s_low).
- **S_ext (external prior):**
  - sigma_used(R) = min(sigma_fit(R), 8.0 km/s).
  - Sources:
    - Tamburro et al. 2009 (AJ 137, 4424; THINGS): HI dispersion 10 +- 2 km/s at r25, declining outward. This is a
      second-moment value, an upper estimate of a single-Gaussian width.
    - Ianjamasimanana et al. 2012 (AJ 144, 96; THINGS super profiles): narrow component 6.5 +- 1.5 km/s, broad
      component about 10-24 km/s.
  - Sensitivity rows at caps of 7 and 9 km/s are printed. They are not words.
- **In every reading:**
  - The fitted sigma error es enters unchanged.
  - Reading B's non-thermal term sigma_nt in [0, 8] km/s is still added in quadrature to sigma_used.

## S3. Data-fitted error scales (replace the noise-only scatter)

- **Base errors** come from the stage-3 recovery set (S4): e_h = h_obs x 1.4826 MAD(r_h), e_s = s_obs x 1.4826 MAD(r_s),
  over all 24 mocks of the galaxy.
- **Smooth reference.** It is model-independent: neither AQUAL nor a halo.
  - Over the resolved rings, fit ln h = a + bR + cR^2 by weighted least squares with errors e_h / h_obs.
  - f_h = sqrt(chi2 / (N - 3)).
  - In the same way, fit sigma = a + bR + cR^2 with errors e_s, giving f_s.
- **Errors used in the grade:** e_h' = e_h x max(1, f_h) and e_s' = e_s x max(1, f_s).
- **Same rule for mocks.** Each mock's errors are scaled by its own f_h and f_s.
- **Sensitivity (printed, not a word):** errors scaled per galaxy so the best model has chi2/N = 1. This is the stage-2
  post-result rule.

## S4. Recovery with widened inclination draws

- **New mocks per galaxy:**
  - planted P_A and P_H, as in stage 2 (same planted h and sigma);
  - planted at a physical inclination lower than the pass-1 value by Delta = 2 and 4 deg (raw i moved away from 90; if
    raw i = 90, it is lowered);
  - 3 noise boxes each: boxes 0-2 for Delta = 2, boxes 3-5 for Delta = 4;
  - 12 fits per galaxy, 60 in total.
- **Each fit starts from the real pass-1 parameters**, so the start inclination is wrong by Delta.
- **Recovered inclination:** the bias per galaxy is printed.
- **Ring RESOLVED (stage 3):** it passes the stage-2 M3 thresholds both in the stage-2 set (12 mocks) and in the
  widened set (12 mocks), each set judged separately.
- **Pass and gate:**
  - a galaxy passes with >= 4 resolved rings;
  - the gate needs >= 5 galaxies, else NOT EVALUABLE;
  - the strict A6 reading (without UGC 1281) is printed beside.

## S5. Words

D = chi2_halo - chi2_AQUAL. Dmin is the minimum over the 8 halos (NFW and ISO x q 1.0, 0.7, 0.6, 0.5); Dsph is over
q = 1.0. The line is 9.

- AQUAL PREFERRED if Dmin >= 9.
- HALO PREFERRED if Dmin <= -9.
- Otherwise:
  - DEGENERATE (WITH OBLATE HALOS) if Dsph >= 9;
  - else NOT DISTINGUISHED.
- If readings A and B differ in base word: DEGENERATE (NON-THERMAL PRESSURE).
- Words are given per galaxy and per sample (sum of D over the gate galaxies), per footing, for S_int and for S_ext.
- **Stage-3 word per footing:** the common sample word if S_int and S_ext agree. Otherwise "DEPENDS ON THE DISPERSION
  CORRECTION", with both words given.
- **Flag NEITHER DESCRIBES THE DATA** is set on any row whose best model has chi2/N > 2 under the S3 errors (reading A).

## S6. Controls

- **C4' power, per dispersion reading:**
  - The 12 mocks per planted answer (6 stage-2 plus 6 widened) are graded with S3 errors, canonical, reading A.
  - The mock's own sigma_fit goes through the same reading rule.
  - P_A must read AQUAL PREFERRED and P_H must read HALO PREFERRED in >= 8 of 12 sample realizations.
  - Realization j pairs index j of each galaxy's ordered set: stage-2 j = 0-5, then widened.
  - Otherwise that reading's word is NOT EVALUABLE (NO POWER).
- **MUTATE:** h_obs x 1.5 must move the sample Dmin by >= 9 in both S_int and S_ext (canonical). There is also a Lean
  twin that claims a flipped sample word and must exit 1.
- **Lean:** a decide-only certificate of the gate count, every word, C4' and MUTATE.

## By-hand expectation (before any stage-3 number)

- **Scaling.** h_pred grows with sigma like sigma^p, with p between 1 (K_z linear in z near the plane) and 2 (a
  self-gravitating sheet).
- **NGC 891.** Its fitted sigma is 12-25 km/s.
  - S_ext (cap 8) thins every prediction by about 2-9x, well below the measured 0.2-0.4 kpc. The thicker halo
    prediction then fits better, so NGC 891 reads HALO PREFERRED, or NON-THERMAL PRESSURE if reading B's sigma_nt
    restores it.
  - The dwarfs (sigma about 8-12) move less.
- **Guesses:**
  - S_ext sample: HALO PREFERRED or DEGENERATE (NON-THERMAL PRESSURE).
  - S_int sample: stays AQUAL PREFERRED. NGC 891's s_low is about 16 km/s, so the change is small.
  - Stage-3 word: DEPENDS ON THE DISPERSION CORRECTION.
- **Recovery:** the widened inclination draws may unresolve the outer rings of the most inclined galaxies, but the gate
  should hold.

## Compute

- Niced, with at most 4 workers, or 2 while RGR1, CAN1 or FPP2 run.
- Each fit checkpoints on SIGTERM, and finished fits are skipped.
- Free disk must be >= 20 GB.
- The cubes stay in the scratch cache.
