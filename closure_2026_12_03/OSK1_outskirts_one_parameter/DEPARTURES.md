# OSK1 departures from FROZEN_CRITERIA.md (518643e0df)

Each item was found by the independent review of the three patches. That review was a subagent (Opus) that read the
code against its sources, as section 6 of the criteria asks. All three were found before any number of steps 2 and 3
existed. Step 1 was already running when they were found.

## D1. Step 1's golden-section bracket, and its second route

- **What the criteria say:** "Then golden-section on [0.25, 8] to 1e-4 in m, for TA", and the second route "golden-section
  and grid agree on m-hat to within one grid step".
- **What `osk1_fit.py` does:** it runs golden-section only between the grid neighbours of the scan minimum. So its m-hat
  can never lie more than one grid step from the grid minimum, and its second-route check passes by construction.
- **Repair:** `osk1_fit_full.py` runs golden-section over the full frozen range [0.25, 8] for TA on each footing, with the
  same harness and patch exec'd unchanged. It must agree with `osk1_fit.py`'s m-hat to 1e-3 in m. That comparison is
  the second route, and the in-file check is reported but not relied on.
- **Not graded:** TB's m-hat comes from the bracketed search only. TB is reported beside TA, not graded on its own.

## D2. The cluster run takes the TB fit's m

- **What happened:** `osk1_clusters.py` first read the TA fit's m-hat for the cluster run, but the cluster run is
  transfer TB.
- **Change:** it now reads `fit["B|<footing>"]`, the TB fit's m-hat and 1 sigma ends, which matches `osk1_hm.py`'s TB case.
- **If the two fits differ:** if TA's and TB's m-hat differ by more than 1e-3, the result reports both.

## D3. The halo-model patch at m = 1

- **Regime-L branch:**
  - **Problem:** that branch of `lay_exact_m` rebuilt the reference with `CUR[0] = 0`. The source returns the reference
    built with `CUR[0] = R_set`, so the result was not bit-identical to the source.
  - **Fix:** under TA it now returns the source's arrays. Under TB it rebuilds the reference with a node at R_3.
- **TB known answer:**
  - **Problem:** the TB path took a shortcut at m = 1, so the TB half of KA4 repeated the TA path and tested nothing.
  - **Fix:** the shortcut is removed. At m = 1 the TB path now runs its own code: a node is inserted at R_3 and the
    `np.where` branch is applied.
  - **New line:** an inserted grid node changes the reference only through integration on a different grid, so its
    known-answer line is 1e-3 relative on R_tot. The node offset must also be at most 1e-9. The TA path's KA4 line
    stays 1e-12.

Nothing here changes a word, a threshold or a statistic. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and
P9 stay ADOPTED. Adopts nothing.

## D4. The cluster wrapper's arithmetic at m = 1 (found by KA3, before any m != 1 cluster number was read)

- **What failed.** The first step-2 run stopped at its known answer: m = 1 through the wrapper differed from ZN4's
  committed Z by up to 1.2e-6, against KA3's line of 1e-9. The run printed NO VERDICT and computed no word. Its only
  other line was the bite: m = 2 moves G-OUT-M3's pred by up to 45.6 %.
- **The cause.** The wrapper wrote C_m = c3 + m (c - c3). At m = 1 that differs from c in the last binary digit, and an
  iterative solver inside the cluster grader carries that difference up to its own tolerance.
- **The fix.** The same function is now written c + (m - 1)(c - c3). It is identical for every m and exact at m = 1.
- **The rerun.** The job cache of the first run was deleted, and step 2 ran again from the start with KA3's 1e-9 line
  unchanged.
- **The same form elsewhere.** `osk1_fit.py` and `osk1_hm.py` multiply by m in forms that are exact at m = 1. Their
  known answers KA1 and KA4 read 0.

## D5. Step 3b: the DESI chain behind CFG592's import-time median is gone from disk

- **What happened.** `wlj2_shear.py` exec's CFG592's native library. At import, that library builds a DESI-background
  variant from the DESI DR2 + DES-Y5 CPL chain, and that chain is no longer under the external-data folder. The import
  raised FileNotFoundError before any number.
- **Why T1 is not affected.** T1, WLJ2's P4 scan, runs on the PM background (flat w = -1) and never uses the DESI
  background. That background feeds only the "DESI" robustness variant of C5, which this lane does not grade.
- **The fix.** `osk1_shear.py` replaces the import-time `DESI = desi_median()` with the median CFG592's committed output
  recorded (`cfg592_native_results.json`, background.DESI: w0 -0.7534, wa -0.8509, Om 0.3191, n 42,819). It does so in
  the exec'd text only; no file of another lane is edited.
- **The guard.** KA4 still requires T1(Ec3) to reproduce WLJ2's stored value to 1e-3.

## D6. Step 3b's T1 cannot be computed: its inputs are no longer on disk

- **What is missing.** After D5, the second start of `osk1_shear.py` stopped at CFG592's import (`run_shear.txt`):
  - the KiDS-1000 data vector under CFG592's external work folder is gone;
  - the DES Y3 file is gone;
  - CFG596's S0 reference run, whose snapshot spectra WLJ2's T1 needs, is gone. No committed file or worktree holds
    those spectra.
- **What rebuilding would take.** Two downloads, which need the owner's yes, and the S0 N-body run. This lane does
  neither.
- **What is reported instead.** T1 is NOT COMPUTED, so step 3's frozen word is not given. The halo-model ratios and the
  mass-budget line (step 3a, which passed KA4 and the bite) are reported as computed, and the direction they imply is
  stated as information.
- **The lane word is unaffected.** It is fixed by step 1 (FIT INADEQUATE gives ONE NUMBER CANNOT FIT KIDS). Steps 2-3
  were information from the moment step 1 read inadequate.
