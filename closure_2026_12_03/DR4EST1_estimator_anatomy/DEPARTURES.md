# DR4EST1 departures (append-only)

## D-EST1-01 (after the first stage-A run, before any mock sky, any reference or any word): the fixed-normalisation chi2

Criteria section 2 defined E-k as the chi2 over all usable bins, (med_b - k M_b(gamma))^2 / s_b^2 summed over anchors and
deep bins, and claimed that minimising it over k is "algebraically the same up to a constant" as the frozen fit. That claim
was wrong: the frozen fit replaces the anchors by their likelihood in k only, (k - k_hat(gamma))^2 / v_k(gamma), and drops
the anchors' shape residual, sum_anc d^2 / s^2 - k_hat^2 / v_k, which depends on gamma when there are two anchor bins. The
pre-declared check K1 caught it: the all-bins 2-D minimum missed the frozen gamma-hat by more than one grid step in 3 of 4
sample / footing cases (250 canonical 1.1300 vs 1.1375; 250 alt 1.1500 vs 1.1550; shell canonical 1.0675 vs 1.0600).

Change: E-k is now the frozen fit's own chi2 with its normalisation held at k, sum_deep (d - k M)^2 / s^2 +
(k - k_hat(gamma))^2 / v_k(gamma), with the frozen anchor / deep split and fallback. Minimised over k it equals the frozen
fit_gamma chi2 exactly, so K1 holds by construction (still checked numerically). k_common, the profile, the fixed-k refits,
the mocks and the CLI wrapper use this form. The all-bins version is kept as information (`surface_allbins`,
stage-A section [3b]).

Disclosure: the stage-A numbers of the all-bins version were seen before this change: the fit's normalisation 0.992 / 0.988
(250 pc) and 1.065 / 1.066 (shell); all-bins k = 1 refits 1.1175 / 1.1275 (250 pc) and 1.1850 / 1.1750 (shell); all-bins
k_common 1.0350 / 1.0375 with refits 1.0450 / 1.0500 and 1.1175 / 1.1025; the profile slopes about -2.2 (250 pc) and -1.8
(shell); and the data's leave-one-group-out, up-weight and 1 % values for gamma-hat (E-free, unchanged by this departure).
No mock sky had been drawn, so no reference, Delta, transfer or word had been seen.

Also noted (no change): this lane's E-free data fits use the frozen bootstrap seed of the criteria (20261233), which gives
gamma-hat 1.0600 (canonical) on the shell where DR4BF1's seed gave 1.0500 and DR4CS1's registered value is 1.0525. K2 (one
grid step against DR4BF1) is reported in stage A with an 8-seed spread; it is not one of the checks that gate the word.

## D-EST1-02 (lane stopped early by the coordinator): partial run

The main set (48 Newton skies with every leave-one-group-out / up-weight subset; U4, U8, TP6, TAIL at R = 48; COMP at R = 32)
finished and its stage-B outputs are `est1_result_prelim.out/.json` and `est1_mix.json`. The TW-M skies (24) and the direct
verification of the chosen mixes (32) were started and then stopped unfinished when the lane was called back; the CLI second
path was not run. So no word is given: K1, TW-U (r_b bite) and TW-B passed; TW-M, the mix verification and the second path are
NOT EVALUATED. RESULT.md is not written. Rerun: `est1_mocks.py --mode mut` (k 0-24), `--mode mix` (k 0-32), `est1_cli.py`
on the two CSV copies from `est1_data.py`, then `est1_result.py <scratch> --final`.

## D-EST1-03 (coordinator's request, before the remaining compute): companions alone planted, and the partial run resumed

The lane resumes from the stopped run (D-EST1-02); finished part files are kept, unfinished ones are completed with the same
seeds. Added to the direct planting of section 5: companions alone (DR4TR1's central population at fraction scale 0.5, no
velocity factor), at the level that best matches r_b in both samples by the straight-line transfer (least squares on the two
r_b numbers: 0.521, rounded to the 0.1 grid), planted in the same 32 skies per sample as the chosen mixes and read back in
gamma-hat (both footings) and r_b. It is reported number by number and does not enter the words. The planted mixes are the
ones chosen by the preliminary stage B (`est1_mix.json`): canonical TP6 x 0.7 + companions x 0.4; alt uniform 0.5 % + TP6 x
0.7 + companions x 0.3. The verification table now prints, for every planted input, each number's z and whether it is within
2 sigma. All remaining compute (TW-M, plantings, CLI second path, final stage B) runs as one chained background job.

## D-EST1-04 (after the run): TW-M failed; outcomes recorded, nothing rerun or retuned

TW-M (brightness third B_1 boosted by the declared shape at 1.40, 24 skies per sample) caught B_1 as the largest |z| of its
family with |z| >= 3 in 0.62 / 0.67 / 0.79 of the 250 pc skies (gamma canonical / gamma alt / r_b) and 0.79 / 0.96 / 0.96 of
the shell skies, against the frozen 0.80. So the frozen rule gives NO WORD (twin failed) on both footings; the rule alone
reads DISAGREEMENT NOT EXPLAINED on both. Reading: a one-third subset of 2,472 pairs boosted 40 % in the deep regime is found
by leave-one-out only most of the time at 250 pc, so the influence table's z values are a coarse screen there (|z| >= 3 is
missed for real carriers about a third of the time), sharper in the shell. Also: the bootstrap stage-A seed gives the shell
E-free gamma-hat 1.0600 / 1.0500, where the CLI's own stream gives the registered 1.0525 / 1.0450 (K2 information).
