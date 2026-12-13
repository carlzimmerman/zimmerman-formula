# QW12_SHARE_NINE — departures from FROZEN_CRITERIA.md (9434b31f12)

- **D1 (G11a harness cache).** KRR1's harness caches each ESD under the key (model, f, k, sup,
  mult, t1, lg); the outer rescale is not in that key, so the first run returned the X = 5.41 numbers
  for every X. Twin T3 caught it (MISSED on the first run: identical logA). `sn_g11a.py` now clears
  `_cache` before each graded run. The K4 control still reproduces 546.7336303534371 / 548.9640197837648
  at rel 0; T3 is DETECTED on both footings. No line or word changed.
- **D2 (KN scope).** The criteria ask a grep of every non-share row's record grader. Done for the
  G10c (RTG10) and G11a (FBR1) graders and the G0b delivery scripts (QW7D_G0B_PHASE); the other rows
  (G1-G9, G12, G15, G16, G2) are carried on the closure sheet's words and QW6_LAW_REGRADE's
  classification, not grepped file by file. None of them is regraded.
- **D3 (K3 V1 check).** K3's V1 reproduction is read from the X = 5.41 native row
  (L h0672 +0.2278 against QW10's 0.22779248647620062); it is printed in the grid, not as a separate line.
- **D4 (G14 profiling).** Gauss-Newton on the whitened bands, at most 10 iterations, stop when a step
  gains < 0.01 in chi2. Every graded Delta chi2 is >= 900 against a 6.18 line, so the word does not
  depend on convergence at the 0.01 level.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
