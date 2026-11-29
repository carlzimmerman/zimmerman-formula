# MIR1 RESULT (2026-11-19): Mirashi six, pooled word NO VERDICT; AGC 191707 STILL FAILS LOW on both footings and the result is not FRAGILE. AGC 242019 sealed: form B needs D = 14.5 (canonical) or 13.2 (alt) Mpc

TEST lane, not blind. Criteria: FROZEN_CRITERIA.md (sha256 5115638840..., in CRITERIA_SHA256.txt, frozen 14:07 EST before
any law prediction). Adopts nothing, relabels nothing, no scorecard change. kappa = 1/2 FITTED; not theory closed. Cold
dark energy is a gravitating field component, never a particle. Footings never pooled.
Run: `python3 mir1.py` and `python3 agc242019.py` (seconds each, < 200 MB); `MUTATE=1` for each. Downloads: arXiv sources
of 2605.17253 (Mirashi+2026) and 2101.01282 (Shi+2021) in `_external_data/mir1/` (6 MB).

## Part A: Mirashi+2026 uGMRT six (Delta = log10 V_obs / V_pred at r_HI, dex in V)

Inputs come from the paper's own tables. M_HI is the uGMRT value (ALFALFA as the high end of the bracket), x 1.33. M* is
Guo's value with a frozen bracket of x 0.5 to x 2. r_HI is measured from resolved maps; no row uses a mass-size
estimate. The gas follows the FRIDA median shape and is run through FRD1's ring code. V is the channel-map half-width,
converted by W_R^2 = W^2 - W_t^2 with asymmetric drift added (central W_t 20, eta 2, sigma 8). b/a is the HI ellipse,
with q0 = 0.2, 0.4 and 0.6. In total there are 864 systematic corners, with random D, r_HI, b/a and W added in quadrature.
All 8 known answers pass, including the reproduction of the published corrected V and M_bar. MUTATE (nu = 1) equals
Newton to 2e-16.

| galaxy | i (q0 0.4) | V_c | V_B can | Delta can / alt | envelope (can) | word (both footings) | Newton Delta |
|---|---|---|---|---|---|---|---|
| UGC 6438 | 39 | 57.7 | 68.7 | -0.08 / -0.09 | [-0.47, +0.18] | NO VERDICT | +0.23 |
| UGC 7983 (tidal, near Virgo) | 41 | 32.7 | 55.7 | -0.23 / -0.25 | [-0.92, +0.06] | NO VERDICT | +0.16 |
| UGC 9500 (i 12, ungraded) | 12 | 102.6 | 78.6 | +0.12 / +0.10 | [-1.10, +1.13] | NO VERDICT | +0.52 |
| **AGC 191707** | **73** | 25.7 | 54.0 | **-0.32 / -0.34** | **[-0.73, -0.14]** | **STILL FAILS LOW, not fragile** | +0.14 |
| AGC 220901 (in Virgo, e_host 0.45) | 39 | 41.1 | 48.9 | -0.08 / -0.09 | [-0.55, +0.45] | NO VERDICT | +0.35 |
| AGC 733302 | 37 | 30.6 | 57.2 | -0.27 / -0.29 | [-1.70, +0.12] | NO VERDICT (central reading LOW, FRAGILE to speed S_lo) | +0.17 |

**Pooled, 5 graded galaxies:** mean central -0.195 (canonical) / -0.214 (alt) +- 0.035. The envelope is [-0.73, +0.03] /
[-0.75, +0.01], so the word is **NO VERDICT on both footings**. The central reading is STILL FAILS LOW and is **not
FRAGILE**: no single element flips it. The envelope reaches zero at only one combined corner (M/L x 0.5, uGMRT gas, point
mass, the published width with eta 3, q0 0.2, the host field), where the mean is -0.04 / -0.06 before the +2 sigma
random term. The authors' four (an ungraded subset) give a mean of -0.23 / -0.24 with envelope max -0.04 / -0.06. That is
STILL FAILS LOW on alt and NO VERDICT on canonical. The largest single step is the speed definition: S_lo gives -0.23,
S_hi +0.05. Every other element moves the result by 0.05 or less. The W20 route sits lower, at -0.16 to -0.42.
Twins: MOND 1.2e-10 matches form B to within 0.03 dex (pooled -0.22, NO VERDICT; AGC 191707 STILL FAILS LOW). Newton is
high, +0.21 pooled (NO VERDICT). UDL1's rough -0.61 / -0.67 dex in g for AGC 191707 is confirmed by the full chain: -0.65
dex in g at central.
**Reading:** Mirashi's HI inclinations raise V, but by less than the gap. One object that is not face-on, AGC 191707 at
i = 73 by HI morphology, stays low against form B under every frozen corner. This is the first single-object low on record
where the face-on-inclination escape does not apply. It is a width-type row, not a resolved curve.

## Part B: AGC 242019, sealed (PREDICTION_AGC242019.md; SHA-256 in SEAL.md)

Form B fits Shi's seven HI rings at **D = 14.47 [13.85, 15.10] Mpc (canonical)** and **13.24 [12.68, 13.81] Mpc (alt)**.
The sealed windows are **[12.32, 17.46]** and **[11.28, 16.03] Mpc**. chi^2 / dof is 3.06 and 3.04: best fit, poor shape,
with the innermost ring high. The MOND twin lands at 12.88, which agrees with Lelli's 12.5. At the flow distance of 30.8 Mpc,
form B is 0.16-0.18 dex low in V.
Probability that an independent distance lands in the window: about 1e-5 in the central flow model (Mould-corrected 2237
km/s, H0 70, sigma_v 250), and at most 3e-2 over 18 flow models or Lelli's 30.8 +- 7.7. Grading rule: PASSES if D_T is in
the window +- sigma_T, FAILS if it lies more than 2 sigma_T outside, otherwise NO VERDICT. Both footings must agree. A
TRGB near 30 Mpc would make AGC 242019 a clean, high-inclination, resolved FAIL.

## Caveats

V in part A is a channel-map width; the tilted-ring fits did not converge, and the beam is 30-50 arcsec across a few
beams. The b/a error of +-0.05 and the beam deconvolution are assumptions. Paper numbers were read from the arXiv source
and are not provisional. The Lelli 12.5 Mpc gate value is provisional (UDL1, WebFetch). The flow probabilities are
Gaussian and do not model the tails; the CosmicFlows-4 calculator now needs an account and was not used.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
