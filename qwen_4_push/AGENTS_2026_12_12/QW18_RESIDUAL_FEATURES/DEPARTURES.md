# QW18_RESIDUAL_FEATURES — DEPARTURES

Every reading the frozen criteria leave open, and every addition made after the frozen word was read.

- **D1 output names.** One results file per run (`qw18_results.json/.out`), with each footing in its own
  block and never pooled, instead of one file per footing. The K2 twin writes `qw18_k2_injection.json/.out`,
  a name that cannot collide with the real run on a case-insensitive disk.
- **D2 clipping.** z_grp stays at the step-3 median of all velocity members during the three clipping passes.
  F2 (N_spec) counts the members that survive clipping.
- **D3 F12 central.** In 4,170 of 13,226 groups the central (IS_SAT == 0, else the most massive member) has no
  spectroscopic redshift, so it has no velocity. There, F12 uses the most massive surviving velocity member.
- **D4 non-finite rows.** The rule is to drop rows with any non-finite feature; none occurred (0 dropped).
  One catalogue row has an unusable LOGMSTAR and contributes zero mass.
- **D5 K2 injection.** F4 is standardised with half A's mean and SD on both halves. The 0.10 dex term is
  added to r before the baseline fit, so the whole pipeline sees it.
- **D6 diagnostic added after the word was read (PRINTED, NOT GRADED).** `qw18_diag.py` reports the A
  candidate's marginal slope on A and on B, and the B-half R^2 of the A-trained Lasso and boosting models.
  The red-team reason: step 2 chooses the candidate from a multivariate fit, while step 4 grades it alone.
  It changes no word.
- **D7 neighbour pools.** F10 counts groups with N_all >= 3, centred on the median z of all their members
  (any flag). F11's pool is restricted to groups whose L_TOT exceeds the smallest target L_TOT. This loses
  nothing, because only groups larger than the target can count.
- **D8 regime cut.** All 13,226 measured groups pass G M_b / R_rms^2 < 0.5 a0 on both footings. The two
  footings therefore have identical samples, and their residuals differ only by a constant
  (a0^(1/4)) offset, which the baseline absorbs. Identical words are expected by construction. They are
  still computed and printed separately.
- **D9 sky position.** The HEALPix position of a group is the circular median (RA) and median (DEC) of its
  surviving velocity members.
- **D10 warnings.** numpy 1.26 on macOS Accelerate prints spurious matmul RuntimeWarnings; all outputs are
  finite. The real run used `-W ignore`; the K2 run printed them.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
