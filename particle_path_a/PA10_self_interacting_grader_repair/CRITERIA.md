PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA10 criteria: repair of the self-interacting dark medium (DS) grader, then DS on SPARC half A

Committed alone before any DS residual from the repaired grader is read on real galaxies. Lane id PA10 checked free.
Not blind: every PA7 / PA8 number is known (PA8: DS NOT EVALUABLE; information rms 0.0857-0.1398, none under 0.0660;
D 0.0956-0.1268 in PA7; form B 0.0507 / 0.0517 on half A). Before this file the repaired solver was run only on (a) six
single real galaxies at default inputs to count whether a solution is found (no residual graded) and (b) mocks (DIAG,
`cache/DIAG.json`). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## 1. Physics inputs: exactly PA7 / PA8

DS1 = 1 cm^2/g; DS2 = 3 / (1 + v^2/w^2)^2 cm^2/g, w = 200 km/s (the third party's suggested velocity-dependent cross
section IS this registered set; no extra row). Age 10 Gyr, Moster / Behroozi SHMRs, Dutton-Maccio / Duffy c(M)
(PROVISIONAL), responses none / AC, scatters 0.20 / 0.11 dex, seeds 7000 + k, 20 draws. Grader PA5 `fit_mean` / `pool`
(via PA7 / PA8 read-only). Gate T2.SPARC: rms <= 0.0660 and 0.50 <= U_median <= 0.80. All 91 Upsilon values computed
directly (PA8's shared path; D analytic; DS with cross-section 0 is D by construction).

## 2. Numerical repair (what replaces the failing step)

PA8's step that failed: a damped 2-D Newton iteration from one start, with r1 held fixed inside the Jacobian.
Replacement, in `pa10.py` `solve`:
- a bracketing table per case: 16 sigma0 columns (0.15 to 1.5 x the peak circular speed of halo + baryons), 24 rho0
  rows (ln rho_out(r1) + Phi_b(r1)/sigma0^2 + [-1, 9]); r1 recomputed for each column from the rate condition;
- per column the cored solution of the mass condition = its FIRST crossing from below in rho0 (linear interpolation);
  along sigma0 the density condition's sign changes at those points; the root with the lowest rho0 is adopted (PA8's
  cored-branch rule);
- a Newton polish (12 steps) whose residual includes r1's dependence on sigma0; accepted if both matching residuals are
  < 1e-4 and ln rho0 moved < 0.5 from the bracket;
- no bracket, or polish not accepted: frozen fallback = the D (NFW / AC) halo at that (galaxy, Upsilon, draw), counted.
Radial grid 120 points, 1e-3 to 100 kpc. Observed before freezing (counts only): bulge-dominated discs (NGC7814,
NGC3521, UGC03546 with DS1) have no bracket at any Upsilon; their mass condition folds before the density condition
changes sign, read here as no isothermal matching for these inputs, not a solver miss (not proved).

## 3. The mock fault (diagnosed on mocks only) and its fix

PA8's mock (DS2 M-Du none, injected 0.20 dex, realised 0.232) returned 0.290. DIAG, same mock and seeds: with velocity
noise switched off the fit returns 0.2325 (fit - truth spread 0.006), so the compiler is self-consistent; with noise on
the raw spread is 0.272-0.277. Cause: the spread of per-galaxy best fits adds each galaxy's measurement error in
quadrature to the intrinsic scatter (PA8 also weighted with the grader's (V/eV)^2, not the inverse variance of log g).
Fix, a standard estimator, not a tuned number: inverse-variance weights on log10 g (sigma = 2 eV / (V ln 10)); per-galaxy
error = half width of the Delta chi^2 <= 1 interval; intrinsic spread = sqrt(var(fits) - mean(err^2)), over galaxies
with err <= 0.15 dex (a curve that cannot place M200 to 0.15 dex carries no scatter information). Disclosed: this cut
and the estimator were chosen after seeing the 0.20 dex diagnostic.

## 4. Trust checks (ALL must pass before any word is read)

- T1 zero-cross-section limit returns D within 1e-6 (rms, none and AC) — PA8 path;
- T2 convergence: per row, >= 99 % of (galaxy, Upsilon, draw) matchings solved; the rest on the frozen fallback,
  counted; galaxies with any fallback also counted. A row failing T2 is NOT EVALUABLE; if every row fails T2 the class
  is NOT EVALUABLE;
- T3 mock recovery (DS2 M-Du none, Upsilon 0.5, seeds 9100 / 9200 / 9300) of injected 0.10, 0.20, 0.30 dex: the
  estimator of section 3 within +- 0.03 of the realised spread of the injected draws on the same galaxies; the combined
  bootstrap error of the two is printed beside it;
- T4 planted pass: curves from the DS model (DS2 M-Du none, zero scatter, Upsilon 0.5) plus Gaussian eV noise (seed
  9400), graded by the same compiler and grader: must PASS T2.SPARC; T5 planted fail: the same with every halo mass
  shifted by +0.5 dex in generation: must FAIL;
- T6 mutation twins on real half A, DS2 M-Du none zero scatter: cross section x 10; concentration +0.3 dex; abundance
  relation +0.3 dex in halo mass; each must move the pooled rms by >= 5 % relative; written to `twin_*.json`.

## 5. Words (per footing; halo rows use no a0 and read the same on both)

Per row: PASSES / FAILS T2.SPARC (zero scatter; Monte Carlo median with its pass fraction) / NOT EVALUABLE. Class:
DS PASSES ON HALF A (a row passes, all trust checks pass; MC pass fraction stated) / NO REGISTERED DS ROW PASSES ON
HALF A / NOT EVALUABLE (grader not trusted). Half B stays unread whatever happens; a pass stops the lane and goes to the
coordinating session. A pass is not an adoption.

## 6. Information (no word)

Form B beside every row; g_b < 0.1 a0 subset. The six Siljeg+2024 dwarfs (HRC1 table) are SKIPPED: the table holds one
outer speed and log g_N per galaxy, no stellar luminosity or mass profile, so the halo-mass relation and the baryon
potential would need new choices.

Never confirms, supports, rules out, proves, favours, closes, derives. One process, preemptible by stage.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
