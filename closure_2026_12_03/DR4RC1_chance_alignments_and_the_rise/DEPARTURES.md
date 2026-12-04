# DR4RC1 departures (append-only)

## D-RC1-01: information added to the calibration (R clipped at 1)

After the first run of `rc1_control.py`, the U wide-pool sum of R over pre-cut candidates (196.0) was seen to be dominated by
7 candidates with R >= 1 (a KDE ratio, not a probability, can exceed 1). The script was extended to print, as information
only, the sum of min(R, 1), the factor kappa_clip1 it gives, the counts of R >= 1 and R >= 0.01, and the sum of R over
candidates with R < 0.01. The frozen kappa (unclipped) and every number derived from it are unchanged (the rerun gave the
same per-bin table). U wide: kappa 0.106 +- 0.004 (frozen), kappa_clip1 0.620; U close: 0.067 / 0.108; V close and wide
have no R >= 1 (kappa 0.280 / 0.258 both ways). The forward model's "kappa = 1" variant (R as it stands) already brackets
the clipped case from above.

## D-RC1-02: information-only scan above the frozen twin cap

The frozen TCa rate k_tw = clip(M / D, 1, 100) hit the cap (100), and at that rate the planted wide-pool shift is only
+0.003 (U) / +0.004 (V), too small for the trend to reach 2 sigma: TCa passed 1 of 10, so both words are NO WORD as
frozen. As information only (no word depends on it), `rc1_run.py` was extended after the first run to scan the forward model
at k = 300, 1000, 3000, 10000, 30000 and, if some k gives D >= M, to run TCa at the interpolated k_carry. No k reached M:
D peaks at +0.019 (k = 10000) and falls to -0.020 at k = 30000, because U's rate scales together with V's (U's mean R in the
wide pool is higher than V's). So the information TCa was not run. All primary numbers of the first run were reproduced
exactly by the rerun (checked by diff of the output lines).

## D-RC1-03: details the criteria did not state

- In the forward model and the twins a planted pair keeps its mock separation and draws its control vtilde from the control
  bin of that mock separation (the criteria say only that the mock vtilde is replaced).
- Control bins were merged to reach 30 control pairs (criteria rule): U bins 0.3-2 kAU all draw from 0.3-10 kAU (38 pairs);
  V bins 0.3-2 kAU from 0.3-15 kAU (37). Wide bins: U from merged ranges of 30-274 pairs, V 32-60 (`control_pools` in the
  json). The control set is small (U 389, V 87 shifted pairs over 30 realisations at 0.3-30 kAU after RUWE and ipd).
- Seeds of the kappa = 1 variant and of the information scan are offset from the primary's (SEED_FM + 50000 + 1000 k).
- Q4's no-rung row is computed with this lane's bootstrap seeds, so its all-pairs R - c L (+0.0220 +- 0.0090) differs in the
  fourth decimal from DR4ZX1's +0.0227 +- 0.0090.
