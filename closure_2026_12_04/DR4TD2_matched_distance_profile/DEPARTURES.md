# DR4TD2 departures (append-only)

## D-TD2-01 (2026-12-04, after td2_skies.py and td2_twins.py ran, before td2_run.py forms any data number)

1. **Code fix after the code commit (2ea6d259b9).** The first run of `td2_twins.py` stopped with a KeyError after printing
   the matched ranges, the Newton calibration SDs, B_ref and the powers: the "none" plant reused the Newton twins' analyses,
   which had been made without the own-mix fit that the twin table reads. The fix (one line) analyses the Newton twins again
   with the own-mix fit. Nothing else changed; the script was run once more from the start. Every number the first run had
   printed (all mock-only) came out identical in the second, because every random stream is seeded. No data vtilde entered
   either run.
2. **What the frozen rules now imply, recorded before the data (no rule changed):**
   - **Q3 cannot read NO STEP SEEN.** The power for a step of half of D_UV is 0.0 of 10, below 0.8 (sigma_S,eff about 0.027
     against a planted step of 0.037; a full-size step is seen in 4 of 10). Q3 can therefore read only A STEP IS SEEN or NOT
     DECIDABLE, with the bound printed. On the 10 Newton twins the mean S is -0.014 (SD of S over 16 calibration skies 0.023).
   - **Q5 close pool and rise cannot read a word other than NOT DECIDABLE (no power)** on the 3.0 arcsec floor. The trend
     plant's close power is 0.4, and the rise power is 0.4. The 2.0 arcsec floor (information) has close power 0.9.
   - **Q1:** power 1.0, and all gates pass. The mix-only twin reads a rise on the own-mix nine-slice profile in 10 of 10
     (mean own-mix slope +0.0234 per 100 pc, close to the data's own-mix +0.0238 from DR4TD1). On the matched profile it
     reads +0.0005 (RISES 0 of 10, IS FLAT 6 of 10). The near run (0-300 pc) has power 0.4, so it can read only RISES or NOT
     DECIDABLE.
   - **Q2:** no TP6 comparison is separable (largest sep 1.84). BL is separable only in a few cells. On the primary L1, BLc
     is separable only with no companions (sep 3.16), but its twins read AT in 0 of 10, so that population's gate FAILS. BLc
     L1 therefore reads NO WORD (a gating twin failed). BLa L1 is separable with no companions (3.65) and with LO (3.52),
     with gates passing, and not separable under C (2.42) or HI (2.50). Near-run gates that fail (information): BLc L1 N,
     BLa L1 C, BLa L2 LO, BLc D HI.
   - The second-path tolerances from mock scatter are B 0.00305, L1 0.01119 and S 0.00669, over 48 skies. The second path
     selects the same matched range as the main path: slices 100-500 pc, 14 cells.
3. The 0-100 pc slice falls outside the primary matched range (0 common cells with the far slices). It enters only the near
   run (0-300 pc), as the criteria allow.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
