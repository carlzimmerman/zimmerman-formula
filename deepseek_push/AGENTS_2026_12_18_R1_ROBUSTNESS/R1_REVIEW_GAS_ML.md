# R1 review — does the SBeff slope survive a stellar M/L trend in gas-dominated galaxies?

Review test by Claude on DeepSeek's R1 (2026-12-19). Script `r1_gas_ml_test.py` (imports `r1_robustness.py`
unedited), output `r1_gas_ml_test.out`. Information only; no gate word; frozen v3s kappa = 1/2 FITTED;
footings never pooled (the form-B ratio is footing-invariant).

Model of the systematic: true stellar M/L = assumed x (SBeff/median)^g, applied to the stellar part of gbar only
(gas fraction fg per row from data_v3.json); gas untouched. Two uses: a NULL (law exact, data generated with the
trend, analysed without it) and a CORRECTION (real data re-analysed with the trend).

## Results

| | all (153) | fg>0.5 (70) | fg>0.7 (38) | fg<=0.5 (83) |
|---|---|---|---|---|
| data, no correction | +0.131 ± 0.035 | +0.204 ± 0.080 | +0.292 ± 0.129 | +0.095 ± 0.056 |
| data, corrected g = 0.05 | +0.085 ± 0.035 | +0.185 ± 0.080 | +0.281 ± 0.128 | +0.034 ± 0.057 |
| data, corrected g = 0.10 | +0.035 ± 0.035 | +0.167 ± 0.079 | +0.270 ± 0.128 | −0.033 ± 0.058 |
| null slope from g = 0.10 alone | +0.090 | +0.034 | +0.022 | +0.121 |

(At g = 0.2 the correction drives some gas-poor rows unphysical; gas-rich +0.131 ± 0.079, fg>0.7 +0.249 ± 0.127.)

## Reading

1. **Gas-poor galaxies: the slope is an M/L effect.** An ordinary trend (g 0.05–0.10) removes it entirely
   (+0.095 -> −0.033), and the null at g = 0.10 alone produces +0.12.
2. **Gas-dominated galaxies: the slope survives.** After a g = 0.10 correction, fg>0.5 keeps +0.167 ± 0.079 and
   fg>0.7 keeps +0.270 ± 0.128 (each z ≈ 2.1). An M/L trend can fake only +0.02 to +0.03 there.
3. **Gas-mass systematics do not rescue it.** A uniform HI-to-gas factor error (0.8 or 1.2) moves the gas-rich slope
   by ≤ 0.015. Unseen gas growing toward low SB gives the *opposite* sign. Faking +0.17 needs the gas mass to be
   overestimated toward low SB by a factor ~3.5 across the 2.5-dex SB range, far beyond the molecular-gas share in
   gas-rich dwarfs.
4. **Not tested here:** kinematic systematics that also concentrate in faint gas-rich dwarfs (inclination errors,
   pressure support / asymmetric drift, non-circular motions, thick HI discs). These are the next suspects.

## Verdict

R1's full-sample slope is not robust to a plausible M/L trend (+0.131 -> +0.035 ± 0.035 at g = 0.10). A residual
**gas-dominated slope of about +0.17 to +0.27 at z ≈ 2** survives M/L and gas-mass systematics. It is modest evidence,
confined to faint gas-rich galaxies, where kinematic systematics are largest. Not yet evidence for a varying a0.

## Addendum (2026-12-19): morphological-type control

R5 found SBeff degenerate with type T (r = −0.85 on the full sample). Script `r1_gas_type_control.py`, output
`r1_gas_type_control.out`: OLS of log a0_eff on log SBeff, without and with T as a covariate.

| sample | g = 0.10, SB only | g = 0.10, SB + T | corr(SB, T) |
|---|---|---|---|
| all (153) | +0.035 ± 0.035 | +0.015 ± 0.068 | −0.85 |
| fg > 0.5 (70) | +0.167 ± 0.079 | +0.114 ± 0.104 | −0.64 |
| fg > 0.7 (38) | +0.270 ± 0.128 | +0.277 ± 0.135 | −0.28 |

In the most gas-dominated galaxies SB and T are nearly independent, and the slope survives the type control
unchanged (z ≈ 2.1, n = 38). The residual is still about 2σ, and kinematic systematics in faint dwarfs remain
untested. The full-sample slope is consistent with zero once both M/L and type are allowed for.
