# DWF1 (scratch, not a record lane): does the needed rearrangement depend on anything besides baryonic mass?

Written 2026-11-21 before the numbers. Context: RRG1 found the needed rearrangement is a smooth power of M_b in
the record's framework (demand and reference both depend on M_b only). Any physical key that varies at fixed M_b
(surface density, gas fraction, size) would, if it set the rearrangement, leave a fingerprint: galaxies at the same
M_b but different key values would sit above or below the law by different amounts.

Data: SPARC, Q <= 2, Inc >= 30, Vflat > 0; law residual as BHL1 (Upsilon 0.5 / 0.7, gas 1; median log g_obs - log g_law
over each galaxy's points), and an OUTER residual (median over points beyond 2 R_disk, where the halo dominates).
Mb = 0.5 L + 1.33 MHI.

Keys at fixed M_b: K1 log surface brightness SBdisk (disc central), K2 gas fraction 1.33 MHI / Mb, K3 log(Rdisk / r_M).
Statistic: partial Spearman rho(residual, key | log Mb) = rank-residualise both on log Mb (linear on ranks), then
Spearman. Also the slope of residual on key after removing the log Mb trend, in dex per dex (or per unit gas
fraction), with bootstrap 68 % interval (2000 resamples, seed 1).

Words per key and footing (outer residual is primary):
- "NO FINGERPRINT" if |partial rho| < 0.2 or p >= 0.01, and the bootstrap slope interval spans 0;
- "FINGERPRINT" if p < 0.01 and the slope interval excludes 0;
- otherwise "WEAK".
Known answer: the median full residual over the sample is within 0.1 dex of 0 on both footings (as BHL1 K1).
Control: shuffle the key within the sample 1000 times; report the mean |partial rho| (noise level).
Limits stated in advance: Upsilon fixed (a fingerprint in K1 could be a mass-to-light trend); SPARC selection.
