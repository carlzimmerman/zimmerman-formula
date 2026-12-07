# BEO1 FROZEN CRITERIA: the occupation-number reading of the law's boost, and its fugacity family

Frozen before any number of part C is computed or looked at. Changes after this commit go to DEPARTURES.md, committed
alone before the changed step runs. Field language only: "modes of a field in a thermal state", "occupation number",
"fugacity". Cold dark energy is a gravitating field component, never a particle. Footings never pooled:
canonical a0 = 9.360324825027975e-11, alt a0 = 1.1312035414413022e-10 m/s^2.

## 0. The two families (decided from RECORD_CHECK.md, before any data number)

The record's law, as graded by QX8, LCT1, UDP1 and CDT1 and written by RTS1 as g^2 / (a0 + g) = g_N, is
nu_L(y) = 1/2 + sqrt(1/4 + 1/y). The brief's function nu_E(y) = 1 / (1 - exp(-sqrt y)) is the literature's RAR
fitting function, not the function those graders use. Write t = e^x, n = 1/(t - 1), nu = 1 + n.

- **L-family (PRIMARY, graded):** t_L(y) = (sqrt(y)/2 + sqrt(1 + y/4))^2, i.e. x_L = 2 arsinh(sqrt(y)/2), so
  nu_L = 1 + n(x_L) exactly. For a row whose record law value is not the isolated nu_L (CDT1's tidal or host-field rows),
  t_row = nu_row / (nu_row - 1) with nu_row = g_law / g_N of that row as CDT1 computes it; for isolated rows this equals
  t_L(y) identically.
- **E-family (SECONDARY, the brief's literal family):** t_E(y) = exp(sqrt y). At z = 1 it is NOT the record's law;
  its known answers at z = 1 against LCT1 / CDT1 are not expected to hold and are printed as information. Its words
  are printed as SECONDARY beside the L-family words; they never stand for the record's law.
- Fugacity family, both: nu_z = 1 + z / (t - z), 0 <= z <= 1 (= 1 + 1/(t/z - 1); z = 0 gives 1 exactly).

## Part A: identities (exact)

Script `beo1_identities.py` (sympy + mpmath at 40 digits) -> `beo1_identities.out/.json`; mutation run
`--mutate` -> `beo1_identities_MUTATE.out/.json`. Units G = M = a0 = 1, so r_M = 1, sigma^2 = 1.

- I0 (added): nu_L(y) = 1 + n(2 arsinh(sqrt(y)/2)); and the empty-form remark x = ln(nu/(nu - 1)) for any nu > 1.
- I1 nu_E = 1 + n(sqrt y); I2 nu_E = 1/2 + (1/2) coth(sqrt(y)/2); I3 nu_E = sum_{k>=0} exp(-k sqrt y) (mpmath nsum).
- I4 phantom mass inside r = M n(r_M/r) (from M nu(y) - M with y = (r_M/r)^2); I5 its density
  M r_M n(n+1) / (4 pi r^4) (mpmath derivative of I4 over 4 pi r^2); I6 Phi = Phi_N - sigma^2 ln(1 - exp(Phi_N/sigma^2)),
  dPhi/dr = g_N nu_E (mpmath derivative).
- I7 for k = 1..6, limit y -> infinity of y^k (nu_E - 1) = 0 (sympy, in x = sqrt y).
- I8 sympy series of nu_E in x = sqrt y: 1/x + 1/2 + x/12 - x^3/720 + O(x^5).
- Also the saturation bound: nu_z <= 1/(1 - z) for t >= 1, 0 <= z < 1, checked on a grid.
- Grid: y in 25 log-spaced values 1e-4 ... 1e2; r in 25 log-spaced values 0.05 ... 50 r_M.
- Pass line: every numeric identity |lhs - rhs| <= 1e-30 * max(1, |rhs|); sympy items return exactly zero / the stated
  series. Mutation (`--mutate`): I5 with n(n - 1), I1 with sqrt replaced by identity (y instead of sqrt y), I0 with
  arsinh(sqrt y) in place of 2 arsinh(sqrt(y)/2); each must FAIL (max deviation > 1e-10). Word: IDENTITIES HOLD
  (all pass and every mutation fails) / NOT ALL HOLD.

Lean 4 + Mathlib: `BEO1.lean` -> `compile.txt` with `exit=0`; `BEO1_MUTATE.lean` (a false twin) -> `compile_MUTATE.txt`
with `exit=1`. Target theorems: I1 in t (1/(1 - 1/t) = 1 + 1/(t - 1), t > 1) and with t = exp x, x > 0; I2 in t
(1 + 1/(t-1) = 1/2 + (1/2)(t + 1)/(t - 1)); I3 via `tsum_geometric_of_lt_one`; the saturation bound; I0's rational core
(with w >= 0, w^2 = 1 + u^2, u > 0: (u + w)/(2u) = 1 + 1/((u + w)^2 - 1)). A theorem that does not close is dropped and
named in RESULT.md; no `sorry`.

## Part B: prior art (web, provisional)

Generic physics queries only (no project, repo or person names). Abstract pages only (arXiv abs, ADS). Output
`PRIOR_ART.md`, every line marked provisional. Word: KNOWN (cite) / PARTLY KNOWN (say which part) / NOT FOUND IN THIS
SEARCH. Nearest neighbours one line each: Debye-function entropic gravity; Milgrom's de Sitter Unruh-temperature
interpolation; superfluid phonon force; dipolar medium.

## Part C: data on disk only (no fetch)

### C1 discs (SPARC, 175 galaxies) -> `beo1_c1.py` -> `beo1_c1.out/.json`; mutation `beo1_c1_MUTATE.out/.json`

- Build: import `lct1_rar_residuals` read-only (bytecode off), use its `load()` (QX8 loader, mask, weights W), its
  `I50` (Upsilon disk 0.50, bulge 0.70) and its `glaw`. Points: all `OK[:, I50]` points of all galaxies.
  Prediction log10(g_N nu_z(g_N/a0)); residual r = log10 g_obs - prediction.
- rms(z) = sqrt(sum W r^2 / sum W) over all points (QX8 weights). z grid {1, 0.9995, 0.999, 0.998, 0.995, 0.99, 0.98,
  0.97, 0.95, 0.9, 0.8, 0.6}. z_best = grid argmin. d(z) = rms(z) - rms(z_best).
- Bootstrap over galaxies (2,000 resamples with replacement, numpy default_rng(20261207501) created fresh for each
  family x footing): rms_b(z) from resampled per-galaxy sums; sd(d(z)) = sd over resamples of rms_b(z) - rms_b(z_best)
  (z_best fixed from the full sample). Allowed = {z : d(z) <= 2 sd(d(z))} (z_best always allowed).
- Words per footing: PINNED AT ONE (1 allowed and no z <= 0.95 allowed) / BELOW ONE PREFERRED (1 not allowed) /
  NO POWER (1 allowed and some z <= 0.95 allowed). Print lowest allowed z.
- K0 (L-family only; stop C1 and report if it fails): (i) per galaxy, the W-weighted mean residual at z = 1 equals
  `per_galaxy[*].A0` in `lct1_rar_residuals_real.json` to 5e-5 dex for every galaxy with a finite A0 (LCT1 needs >= 3
  points); (ii) pooled rms at z = 1 equals the pooled rms of LCT1's own `glaw` on the same points to 5e-5. (LCT1's json
  and out carry no pooled A0 rms; (ii) is the nearest available form.) E-family: K0 printed as information only.
- FIT column (not graded, label FIT): the same profile with one best Upsilon per galaxy on QX8's grid UPS (per galaxy and
  z, the Upsilon minimising that galaxy's sum W r^2), pooled rms, no bootstrap.
- Controls, 200 mocks each, default_rng(20261207502) fresh per family x footing x control; the same generator draws the
  mock noise and then that mock's 2,000 bootstrap index sets. Mock: real g_N (Upsilon 0.5/0.7), real W, log10 g_obs =
  log10(g_N nu_z0) + N(0, s), s = (2/ln 10) eV/Vobs where eV > 0 and Vobs > 0 and finite, else 0.056 dex.
  K1 z0 = 1: word must not be BELOW ONE PREFERRED in >= 95 % of mocks. K2 z0 = 0.95: word must be BELOW ONE PREFERRED in
  >= 90 %. If K1 or K2 fails on a footing (for that family), C1's word there is NO WORD.
- M1 mutation (separate outputs): g_N permuted among all mask points pooled over galaxies (default_rng(20261207506)),
  g_obs and W unchanged; the word must not be PINNED AT ONE (else the grader is called broken and C1 is NO WORD).

### C2 one fugacity for the low family -> `beo1_c2c3.py` -> `beo1_c2c3.out/.json`; mutation `beo1_c2c3_MUTATE.*`

- Build: copy UDP1's row builder (`udp1.py` source up to its "main" marker, executed from text) with the FRIDA block
  (the lines from "# R1: FRIDA" to "# R2:") replaced by: the `I_FR` name dictionary (literal in UDP1's source, used to skip
  FRIDA names in the HUD list) and AGC 114905's `add(...)` with Sigma = nan (UDP1 takes only Sigma from the sealed folder).
  Nothing under the sealed FRIDA folder is opened. CDT1's `rowgeom` logic is copied for kinds disp / ud1 / hud / sparc /
  pm; the HIW1 central correction (`hiw1_table.csv`, D_B_can_central - D_B_can_udp1) is added to HUD rows exactly as CDT1
  does (the canonical-based shift on both footings). FRIDA rows are dropped. CFG936's tidal dwarfs are left out (no
  per-row table under CFG936*).
- Per row and footing: residual(z) = mean over the row's points of log10(g_obs / (g_N nu_z)) + shift.
- Known answers (stop C2/C3 and report if any fails): L-family z = 1 per row equals `udp1_table.csv` D_B_can / D_B_alt
  (raw, before the shift) within 5.01e-5 (the table is rounded to 4 decimals); z = 0 equals D_N within 5.01e-5; class
  medians at z = 1 and z = 0 equal CDT1's `cdt1.json` LAW and N for HUD, six LOW dispersion rows, AGC 114905, and the
  SPARC control / MW / M31 / cluster UDG (stars) classes, both footings, within 5e-5. U320 inner (median over observed
  points with R <= 2.5 kpc, rebuilt as CDT1 does from `prediction_table.csv` / `observed_curve.csv`) equals CDT1's
  U320 inner N and LAW times 2/ln 10 within 5e-5. E-family: only the z = 0 checks apply.
- Classes. Low family: HUD (105 rows, R2), six LOW dispersion rows (Crater II, NGC 147, IC 1613, DF2, DF4, PUDG_R16),
  AGC 114905 (single row: information), U320 inner (single object: information). Controls: SPARC control (R5),
  MW satellites (D1), M31 satellites (D2), cluster UDGs (stars) (D5).
- z_C: bisection on [0, 1] (60 steps) of the class median residual (monotone in z). Median < 0 at z = 0: BELOW NEWTON
  (z_C = 0). Median > 0 at z = 1: ABOVE THE FAMILY (z_C = 1). Bootstrap over rows, 2,000, default_rng(20261207503) fresh
  per family x footing, classes in the order listed; clamped values (0 / 1 as above) enter the percentiles; 95 % interval
  = 2.5 / 97.5 percentiles; fractions clamped are printed.
- Words per footing: NO POWER if a multi-row low class (HUD, six LOW) has interval width > 0.8; else ONE FUGACITY SERVES
  THE LOW FAMILY if the two intervals overlap and the overlap holds a z < 0.9 (max lower edge <= min upper edge and max
  lower edge < 0.9); else DOES NOT. Final: ONE FUGACITY SERVES only if both footings read it; NO POWER if either footing
  reads NO POWER; else DOES NOT. Control: the SPARC control interval must contain 1 or have lower edge >= 0.95 on each
  footing, else C2 is NO WORD. Classes ABOVE THE FAMILY are listed plainly (a family below the law cannot describe a class
  above it).

### C3 shape inside the HUD class (105 rows), same script

- L_obs = log10 g_obs + shift; L_N = log10 g_N; y = g_N / a0. (a) L_N + c; (b) L_N + log10 nu(y) + c; (c) L_N + log10 nu_z(y),
  z on the grid 0, 0.001, ..., 1 (argmin of rms); rms = sqrt(mean residual^2) with c at its least-squares value.
  nu = nu_L for the graded L-family. E-family numbers (b, c with nu_E) printed as information, no word, no mocks.
- Bootstrap rows, 2,000, default_rng(20261207504) fresh per footing, refitting c and z each resample; sd of
  D_ab = rms_a - rms_b, D_ca = rms_c - rms_a, D_cb = rms_c - rms_b.
- Words, checked in this order: SATURATING SHAPE (rms_a - rms_c > 2 sd(D_ca) and rms_b - rms_c > 2 sd(D_cb)) /
  NEWTON-PARALLEL (rms_b - rms_a > 2 sd(D_ab) and not rms_a - rms_c > 2 sd(D_ca)) / LAW-PARALLEL (rms_a - rms_b > 2 sd(D_ab))
  / NOT SEPARATED.
- Slope b: OLS of (L_obs - L_N) on log10 nu_L(y) with intercept; bootstrap sd (same resamples).
- K3 (200 mocks, default_rng(20261207505) fresh per footing; noise then the
  mock's 2,000 bootstrap index sets from the same generator): true M_b, R = R_out from the real HUD rows; truth
  L_obs = L_N,true + c_a + N(0, rms_a) with c_a, rms_a from the real model (a); measured M_b' = M_b 10^N(0, 0.10),
  R' = R 10^N(0, 0.08); L_N' = log10(G M_b' / R'^2); L_obs' = L_obs,true + log10(R / R') (velocity held). No shift in mocks.
  If the planted truth reads NEWTON-PARALLEL or SATURATING in < 50 % of mocks, C3's word is NO POWER. Print the mock mean
  slope b. K4 (same seed procedure, default_rng(20261207505) continuing after K3's mocks): truth
  L_obs = L_N,true + log10 nu_L(y_true) + c_b + N(0, rms_b); must read LAW-PARALLEL in >= 50 %, else C3 is NO POWER.
- Mutation (`--mutate`, separate outputs): HUD g_obs permuted among HUD rows (default_rng(20261207507)); printed beside
  the real reading (information: shows what a shape with no M_b-g_obs link reads).

## RESULT.md

First line = the words. Tables per part, both footings, controls, limits; "both readings at equal strength" where a data
word exists. Says what the lane does not show: an identity is not a derivation; for any nu > 1 an occupation form exists
(x = ln(nu/(nu-1))), so the content is only in x; kappa = 1/2 stays FITTED; nothing is adopted.

## Seen / not seen

- SEEN before freezing (C2 and C3 are NOT BLIND to them): CDT1 RESULT.md class medians, dex in g, Newton frame / law
  frame: HUD 105 +0.19 / -0.65; AGC 114905 +0.20 / -0.73; six low dispersion rows +0.10 / -0.68; U320 inner +0.03 / -0.68;
  SPARC control +0.61 / -0.00; MW satellites +1.97 / +0.50; M31 satellites +1.36 / +0.09; cluster UDGs +1.24 / +0.14.
  RDU1's size coefficient -0.33 per dex. The first rows of `udp1_table.csv` (header and two MW satellites) while checking
  its column names.
- SEEN (mathematics, not data): I0 checked to 40 digits at y = 1e-4, 1, 100 while writing RECORD_CHECK.md.
- NOT SEEN: any SPARC number of this lane (C1's z profile, K0, controls), any z_C or interval, any C3 rms or slope, any mock.

kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
