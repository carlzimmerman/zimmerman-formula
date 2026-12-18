# TSC1 — does the thermal-vector completion (TVP) predict an intrinsic a0 scatter? (frozen criteria)

Written and committed alone, 2026-12-17, before any script, number or output of this lane.
Information only. Adopts nothing; no gate word moves; frozen v3s kappa = 1/2 FITTED unchanged;
footings never pooled.

## Question

TVP-1 puts a three-component acceleration field A in the de Sitter Gibbs state at
T_dS = hbar H_Lambda / (2 pi k_B); TVP-3 reads a0 as the second moment of |A|. SB2
(deepseek_push/AGENTS_2026_12_17_KRXIV_HARVEST, local 7cc4d2c901) replicated arXiv:2612.25635 on
SPARC: intrinsic scatter of log10 a0 sigma_int = 0.176 dex (correlated noise; 0.302 floor, 0.369
independent) and a surface-brightness slope beta = +0.120 +- 0.035 dex/dex (correlated). Does TVP
predict a galaxy-to-galaxy a0 scatter, and could it be the 0.18 dex?

## Readings (all declared now; none is chosen after the numbers)

- **R-ENS.** a0 is the ensemble (Gibbs) second moment: one number. Predicted sigma_int = 0, beta = 0.
- **R-LOC.** Each galaxy's a0 is the local second moment of the field it sits in:
  a0_g^2 = mean of |A|^2 over the galaxy's volume and dynamical time. Its scatter is set by the
  field's correlation length/time, which TVP fixes through T_dS (no free scale).
  Two field forms: **V** (vector, independent components, cov = delta_ij xi(r)) and **S** (K16
  scalar gradient, cov = -d_i d_j xi(r)). xi(r) is the thermal (vacuum-subtracted) correlator of a
  massless field at T_dS in flat space (de Sitter curvature ignored: separations << c/H).
- **R-DRAW (decoy limit).** Each galaxy is an independent single draw: a0_g proportional to |A_g|
  (chi-3) or to |A_g|^2. Not a TVP reading (it needs a correlation length at galaxy scale); it is
  computed only as the N = 1 limit, to show what an "independent per galaxy" field would give.

## Fixed inputs

H_0 = 67.4 km/s/Mpc, Omega_Lambda = 0.685, H_Lambda = H_0 sqrt(Omega_Lambda); thermal length
L_T = hbar c / (k_B T_dS) = 2 pi c / H_Lambda. Galaxy positions: the 153 SB2 galaxies (Q != 3,
Inc >= 30) at their SPARC distances D with isotropic random sky directions (SPARC master table
carries no coordinates), 200 realisations, seed 1217. Galaxy averaging volume: radius R_g = RHI
(fallback 5 Rdisk), dynamical time irrelevant if tau_c >> 1 Gyr (checked, not assumed).

## Computations

- T0. xi(r) for the thermal massless field from the mode integral, checked against a closed form
  if one is used (agreement < 1e-6 relative on 20 radii).
- T1. Correlation length l_c (where the normalised |A|-component correlation falls to 1/2) and
  correlation time, in Mpc and Gyr.
- T2. R-LOC predicted sigma_int (dex): Monte Carlo of correlated Gaussian A at the 153 positions
  (V and S), a0_g = |A_g| local RMS (the averaging inside a galaxy is a no-op if l_c >> R_g;
  checked), sigma_int = std over galaxies of log10 a0_g, median and 95th percentile over
  realisations.
- T3. R-DRAW: exact std of log10 chi-3 and of log10 chi-3^2 (single draw), and the required
  number of independent cells per galaxy N_req for 0.176 dex, and the corresponding required
  correlation length l_req = R_g,median / N_req^(1/3); report L_T / l_req.
- T4. beta under each TVP reading (R-ENS, R-LOC): computed as the regression slope of log10 a0_g on
  log10 SBeff in the T2 Monte Carlo.

## Verdict words (one-sided bite lines, set wide of the measured value)

Measured reference: sigma_int = 0.176 dex (SB2 correlated); paper's error +- 0.03.

- **TVP-PREDICTS-NO-SCATTER** if the R-LOC 95th-percentile sigma_int < 0.02 dex in both V and S
  (and R-ENS is zero by construction). Then TVP cannot be the source of the 0.18 dex; the 0.18 dex
  and beta are either noise/systematics or a problem shared by every constant-a0 law (frozen v3s
  included): the test does not separate TVP from v3s.
- **TVP-SCATTER-MATCHES** if the R-LOC median sigma_int lies in [0.10, 0.30] dex in V or S.
- **TVP-SCATTER-INTERMEDIATE** otherwise.
- beta: TVP is called **BETA-ZERO** if |beta_pred| 95th percentile < 0.02 dex/dex; then the SB2
  slope +0.120 +- 0.035 is reported as a 3.4 sigma tension shared by every constant-a0 law, not
  TVP-specific.

## Checks (normal run must pass all; script exits 1 on any failure)

- X0 xi(r) mode integral vs closed form / numerical self-consistency < 1e-6 (T0).
- X1 l_c and tau_c finite and positive; l_c reported in Mpc, tau_c in Gyr.
- X2 Monte Carlo covariance at zero separation reproduces sigma^2 delta_ij to < 2 % (100k draws).
- X3 R-DRAW exact std(log10 chi-3) matches a 1e6-sample Monte Carlo to < 1 %.
- X4 sigma_int, beta computed for V and S; all finite.
- X5 verdict word assigned from the rules above only.
- X6 wording: output states that the test does not separate TVP from frozen v3s if
  TVP-PREDICTS-NO-SCATTER, and that no gate word moves.

## Declared MUTATE (KAPPA_TSC1_MUTATE=1)

Replace L_T by 10 kpc (a galaxy-scale correlation length, not TVP's). Expected: R-LOC sigma_int
rises to the R-DRAW scale (> 0.1 dex); the word is no longer TVP-PREDICTS-NO-SCATTER; checks X5
and X6 fail as declared (the verdict and wording no longer match the TVP length), exit 1.

## Files

`FROZEN_CRITERIA.md` (this, committed alone), `tsc1_tvp_scatter.py`, `tsc1_tvp_scatter.out`,
`tsc1_tvp_scatter_MUTATE.out`, `tsc1_results.json`, `tsc1_results_MUTATE.json`, `TSC1_RESULT.md`.
