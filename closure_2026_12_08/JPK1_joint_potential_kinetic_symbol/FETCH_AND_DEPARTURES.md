# JPK1 fetch record and departures

Written 2026-12-08 after Carl's typed GO ("GO, fetch them"), before the JPK1 script ran on any grid cell. Committed alone,
before any JPK1 number. Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and ell FITTED.

## 1. Fetch (arXiv, PDF; the files are not committed)

| source | arXiv | sha256 of the PDF as fetched |
|---|---|---|
| Blas, Pujolas, Sibiryakov, JHEP 2011 ("Models of non-relativistic quantum gravity: the good, the bad and the healthy") | 1007.3503 | 78298f1d715dd382be553151e05ca5c0026db590364f5469729e01f358beed26 |
| Blas, Sanctuary, PRD 2011 ("Gravitational radiation in Horava gravity") | 1105.5149v3 | 2780b5cb4f65a408e319ca1d93573379f76524894787eb407cb8b18c678f122b |
| Jacobson 2014 ("Undoing the twist: the Horava limit of Einstein-aether") | 1310.5115 | 4241bec03c170c0043d7ebfca621e5ff1dc892c17aca57e4c097ffcdbc4b7ee0 |

## 2. Formulas transcribed (khronometric action M_P^2/2 [K_ij K^ij - lambda K^2 + R + alpha a_i a^i] in BPS's
## conventions, with lambda' = lambda - 1; here beta = 0)

- **alpha_1** (Blas-Sanctuary eq. 46; Jacobson eq. 26 with c_a = alpha, c_sigma = beta): alpha_1 = 4 (alpha - 2 beta) /
  (beta - 1), so alpha_1 = -4 alpha at beta = 0. Small-parameter check: BPS eq. 5.34, alpha_1 = -4 (alpha - 2 beta).
- **alpha_2** (Blas-Sanctuary eq. 46, exact): alpha_2 = (alpha - 2 beta)(-beta(3 + beta + 3 lambda') - lambda' +
  alpha (1 + beta + 2 lambda')) / ((alpha - 2)(beta - 1)(beta + lambda')). At beta = 0 this is
  alpha (alpha (1 + 2 lambda') - lambda') / ((2 - alpha) lambda'). Cross-checks: Jacobson eq. 25 with c_theta = 3 lambda'
  gives the same expression exactly (checked in the script by sympy); BPS eq. 5.34 gives
  alpha (alpha - lambda') / (2 lambda') at small parameters.
- **G_cosmo / G_N** (BPS eqs. 5.30, 5.32; Jacobson eqs. 22, 23): (1 - alpha/2) / (1 + 3 lambda'/2 + beta/2). BBN line
  as frozen: 0.1 (BPS quotes 0.13).
- **Khronon speed** (BPS eq. 5.29b): c_chi^2 = (lambda' + beta) / alpha at small parameters; the record's exact form
  ((2 - alpha)/alpha)(lambda'/(3 lambda' + 2)) (ROUTE3) is printed beside it. The Cherenkov line (BPS 5.29) is
  c_chi >= 1, information only (C2), as frozen.
- **Strong coupling** (BPS eqs. 5.14, 5.15): with M_alpha^2 = alpha M_P^2 and M_lambda^2 = lambda' M_P^2, the cut-offs are
  Lambda_p = min(M_alpha^(-1/2) M_lambda^(3/2), M_alpha^(3/2) M_lambda^(-1/2)) and Lambda_omega likewise; Lambda ~ M_alpha
  when M_alpha ~ M_lambda. Reported, not graded.

## 3. Departures (each stated before any grid number)

- **D1, the map.** In the frozen-Fourier form GMA1 uses (units 4 pi G = 1, L = -k^2 Phi^2 + k^2 (Phi - a - chi)^2 + ...),
  the covariant term delta_alpha a_i a^i enters as delta_alpha k^2 (Phi - a)^2, with A_i = d_i (Phi - xi-dot) as in
  GMA1's criteria (line 29). The term lambda_s K^2 enters as the potential lambda_s c^2 k^4 xi^2. The map to BPS is fixed
  by KA4 (G rescale) and KA3 (speed): alpha = 2 delta_alpha and lambda' = 2 lambda_s. The record's c2 (L350, read as
  lambda - 1 by HZ1's RESULT) is then 2 lambda_s. KA3 is a leading-order check: the potential term omits the
  1/(1 + 3 lambda') factor that the K^2 term's mixing with the spatial metric gives; at C1's edge (lambda' ~ 0.07) that
  is a 20 % change in the speed and does not enter H1 on the band, where the lambda_s term only sets where omega^2 turns
  positive.
- **D2, H3 with no propagating mode.** Where omega^2 <= 0 at every k on the grid (lambda_s = 0 on the band), c_chi is
  not defined; H3 reads FAILS there (no propagating khronon on the band).
- **D3, S1 read as frozen.** The frozen S1 needs A3 to hold: SFA1's law up to a constant G rescale. The script prints
  A3's exact static solution. If A3 holds only up to a non-constant correction, S1 FAILS in the frozen reading, and the
  size of that correction is printed beside the word as post hoc information. It does not enter the frozen word.
- **D4, neglected background terms of delta_alpha.** With a background acceleration, delta_alpha a_i a^i also adds
  terms of order delta_alpha x (tidal rate GM/r^3 ~ 1.5e-27 s^-2 at the band) to the potential of xi. They are not
  modelled (frozen-Fourier on SFR1's band, as in FSY1). Their size against |rho~| (2.6e-28 s^-2) is about 6 delta_alpha,
  printed per cell, and is below 1e-4 wherever P1 passes.
- **D5, stage C grading.** P1, P2 and C1 use the exact beta = 0 forms in section 2 with alpha = 2 delta_alpha and
  lambda' = 2 lambda_s. C2 uses the high-k vacuum speed c_chi^2 = lambda_s (1 - delta_alpha) / delta_alpha (the script's
  own dispersion) and the record's exact form; information only.
