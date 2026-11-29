# RDU1 AMENDMENTS

## A1 (bug fix, written after the first run crashed at the decision block, before any word was printed)

The method-swap loop reused the name `R` (a radius) and overwrote the results dictionary `R`; the decision block then
failed. The loop variable is renamed `Rp`. No statistic changes; the first run's printed numbers (sections a, b, c) are
kept in run_main_first_crash.log and must be equal to the rerun's.

## A2 (POST HOC sensitivity, written after seeing sections a-c of the first run and before the frozen word was printed;
## the frozen word is reported as computed and is NOT replaced)

Seen in the first run: the only measurement observable whose frozen effect size passes +0.32 is M5 (log D at fixed
log M_b), and its x_ref is the S median distance (about 10 Mpc), an extrapolation far outside the HUD distance range
(about 40-110 Mpc). The other within-H drivers (M2 W50/W20, M3 e_W50/W50, and the BH-significant M1 log SNR) are
mechanically tied to W50 itself (peak S/N ~ S_int / W50; W20 - W50 is a near-constant broadening for narrow lines).
Post-hoc checks in `rdu1_posthoc.py` (reported, not graded):
1. M5 and M2 effect sizes with x_ref clamped to the HUD range (H 10th / 90th percentile in the raising direction).
2. Spearman of M1, M2, M3 against log W50 inside H (how much of each is W50 restated).
3. HUD Delta medians by distance tercile and by flow / Hubble zone, with the matched SPARC difference per tercile.
4. Joint within-H OLS without P6b (g-i covers 27 of 105 rows, which shrank the frozen joint fit to n 27).

## A3 (POST HOC, written after the --mutate run, before RESULT.md)

The frozen MUTATE line (median |rho_partial| < 0.10 for every observable) FAILS on one observable only: P6b, Durbala
g-i, which exists for 27 of the 105 HUDs (median |rho| under the shuffle 0.171 canonical / 0.123 alt). For n = 27 the
null median of |rho| is about 0.6745 / sqrt(26) = 0.13, so the frozen line could not be met for that observable; every
n = 105 observable passes (max 0.092). BH-driver rate under the shuffle 0.05 / 0.10 and |c_H| 0.053 / 0.030 pass.
By the frozen rule the run is VOID. That is reported as the frozen outcome. As a post-hoc reading only, the line is
scaled to 0.10 x sqrt(104 / (n - 1)) (0.20 for n = 27); under that scaling the shuffle passes. The frozen word is
therefore stated as "OBSERVATIONAL, VOID by the frozen MUTATE line", and nothing is graded on the post-hoc scaling.
The per-observable shuffle medians are now printed (one print line added to the --mutate branch; no statistic changed).
