# DR4TS2 departures (append-only; each entry committed alone before it is used)

POST HOC, information only. Registered Gaia DR4 wide-binary label UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED.
Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D1 (information only; words unchanged): more skies for the two known answers that failed

**Seen before writing:** the whole forecast (`ts2_forecast.out`, committed abde257eb3): every family mean and separation;
KA2 fails for T5 (factor-1.10 skies -0.0056 +- 0.0020; U -0.0097, V -0.0002) and KA3 fails for BLc (E halves 1.5218 / 1.5308,
SEM 0.0024). No data number has been computed.

**What is added:** 12 more skies (k = 12-23, same seed rule) of K10, BLc and BLa per sample, in `ts2_extra.py`; KA2 (T5) and KA3
are recomputed on all 24 skies and printed as information. **The frozen gates stay as computed on the first 12 skies:** S2-E and
S5 words remain NO WORD (check failed) whatever the extra skies show. The extra skies only say whether the failures look like
a fluke of 12 skies or a property of the statistic, which RESULT.md reports.

## D2 (information only; words unchanged): a paired, noise-cancelling estimate of the external-field signal for S5 and S3

**Seen before writing:** as D1. The forecast's |mu_B - mu_C| for T5 (0.0004-0.0043) and T3 (0.0023-0.0085) are differences of
means of 12 and 24 independent skies, with SEMs of 0.002-0.003, so the sample sizes for power printed in the forecast are
noise-dominated.

**What is added:** for each position-dependent template family (TPxc, TPxa, BLxc, BLxa) and each of its 12 seeds, the same sky
with the constant-field template (TP6 / BL of the same footing) and the same seed, orbits and noise (families TPpc, TPpa, BLpc,
BLpa). The paired difference T(position field) - T(constant field), averaged over the 12 seeds and combined over U and V with
the forecast's fixed weights, isolates the field-gradient signal: the constant-field template and the companion model carry no
dependence on R or |Z|, so this paired difference is the boost reading's expected T5 (and T3) relative to companions. It
replaces the noisy |mu_B - mu_C| only in the sample size printed for power (N_k = N_now (k sigma_fore / |signal|)^2, with an
upper bound |signal| + 2 SEM when the signal is within 2 SEM of zero). The frozen forecast words (NO POWER for every S3 and S5
reading) are not changed by it.
