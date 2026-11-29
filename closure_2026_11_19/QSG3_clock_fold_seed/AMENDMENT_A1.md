# QSG3 AMENDMENT A1 (post hoc; written after the known answers, before any T1-T3 or kill-test number)

**Seen first.** `qsg3_ka.out` (first run): KA1, KA2, KA4, KA5 pass on both footings. KA3's bound clause passes in every
read (max M(<r) / (a0 r^2/G) = 0.85-0.965, never above 1). KA3's attainment clause (>= 0.9 where the naive mass exceeds
the cap) fails once: alt at 3 pc, 0.887. Reported checks: sigma_8 = 0.883 / 0.886 with the BBKS-Sugiyama transfer function
(FROM MEMORY comparator 0.81, so the spectrum runs about 9 % high; this favours early collapse, i.e. H-FOLD); the small-e
tail slope of the peak shapes is 4.5 / 4.7 (FROM MEMORY comparator 5).

**Why KA3's attainment clause fails, and what rests on it.** In KA3's set-up the infall energy per unit mass of the shell
whose wall sits at 3 pc is only about 0.84 a0 r_w (alt); X14's barrier potential a0 r_w [ln((x+1)/(x-1))/2 - 1/x] then stops
that shell at x = r/r_w of about 1.05, so the enclosed charge reaches 1/1.05^2 = 0.90 of the cap: the shortfall is the
barrier's soft part, as the equations require, not a solver error. The 0.9 threshold was a guess made before running.

- The labels rest only on the bound clause (the cap is an upper bound on what the fold can hold), which is also a theorem
  (Gauss on |K P| < a0). An upper bound that is not tight only makes the V-action ceiling more generous to H-FOLD.
- The attainment clause would matter only for a CONSISTENT or ALLOWED label that needed the ceiling to be reached. If a row
  ever turns on that, it is NO VERDICT, as frozen.
- Nothing else changes: thresholds, grids, labels, MUTATE as frozen.

Also a code note, no criteria change: numpy's matmul on macOS Accelerate raises spurious divide/overflow flags in the
peak sampler; the output is checked finite (assert) and the flags are silenced. KA numbers are unchanged by it.

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
