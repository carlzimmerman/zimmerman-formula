# BMS1 result (2026-12-02): DR4 binary mass scale and the nss_multiplicity companion veto

Information only. Run by the frozen rules in FROZEN_CRITERIA.md (commit b8bda04099) and ADDENDUM_1_HEADLINE.md
(8f97008500), both committed before any BMS1 DR4 data. Departures D1-D7 in DEPARTURES.md. kappa = 1/2 and 5.41
FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## Verdict lines

- **Part A, mass scale:** DR4 dynamical (SB2) masses sit 4 % below the chain's mass relation on the sample:
  r = 0.958 +- 0.010, proxy-weighted. The evaluable bins cover 56 % of the sample's weight.
  - Propagated to gamma-hat, the central shift is +0.0003 +- 0.0122 (canonical) and +0.0016 +- 0.0134 (alt).
  - The mass calibration does not move the registered gamma-hat.
  - Its uncertainty is a candidate sigma_sys term of about 0.012-0.013. That is above the 10 % "not limiting" line,
    but small next to sigma_fit.
  - Feeding it into the fit needs an owner decision.
- **Part B, companion veto:** removing the 222 of 7,416 DR4 pairs that have a star in nss_multiplicity moves gamma-hat
  by -0.00 sigma_fit (canonical) and -0.10 sigma_fit (alt). VET1's word: "No contamination signal from this veto".
  Both shifts are in the direction named in advance (<= 0).
- **Separation (Addendum 1):** form B (gamma 1.000) vs Newton / LCDM (gamma 1) is 0 sigma before and after, on both
  footings, by construction. The mass calibration changes the reach to gamma-X by a factor F = 0.979 (canonical) and
  0.971 (alt). It does not sharpen the test; it costs 2-3 %.
- **Twins:** both FAIL under their strict rules, reported and not tuned. Details are under each part.

## Part A numbers

Sample: `gaiadr4.nss_masses` query A1 returned 39,367 rows (owner's logged-in run, D4). The frozen cut flow (A2):
- dynamical SB2 with no imported m1: 466
- parallax, quality and latitude cuts: 465
- sigma_ln m <= 0.3: 372
- bp_rp window: 346 systems, 583 component points

r(M_G) = M_DR4 / M_chain, primary per-component estimator (A3/A4; ML mean with intrinsic scatter, 1000-draw
system bootstrap):

| M_G bin | N | ln r | r |
|---|---|---|---|
| 0.6-3 | 53 | -0.098 +- 0.062 | 0.906 |
| 3-4 | 118 | -0.143 +- 0.039 | 0.867 |
| 4-5 | 143 | -0.118 +- 0.021 | 0.889 |
| 5-6 | 132 | -0.077 +- 0.019 | 0.926 |
| 6-7 | 80 | -0.098 +- 0.027 | 0.906 |
| 7-8 | 34 | -0.001 +- 0.026 | 1.000 |
| 8-9 | 14 | +0.090 +- 0.024 | 1.094 |
| 9-10 | 7 | NOT EVALUABLE | |
| 10-11.1 | 2 | NOT EVALUABLE | |

- Secondary system-light estimator (information): r_sample = 0.919 +- 0.014, from 5 bins.
- The faint bins hold most of the wide-binary proxy's stars, and DR4's SB2 masses barely reach them. This is the main
  limit of the route. H3 route 1 (a wider window) was not needed: 346 systems is above 30.

### Propagation (A5) on the DR3 proxy

Run with the pipeline's own run_fit and the RNG restored. Checks: K1 (baseline refit equals main()) True and K2
(sub-grid argmin equals fit_gamma) True, on both footings.

| footing | baseline | central r(M_G) | flat r_sample | flat 0.90 | flat 0.95 | flat 1.05 | sigma over 20 draws |
|---|---|---|---|---|---|---|---|
| canonical | 1.0750 | +0.0003 | +0.0082 | +0.0089 | +0.0171 | +0.0519 | 0.0122 |
| alt | 1.0775 | +0.0016 | +0.0050 | +0.0256 | +0.0162 | -0.0016 | 0.0134 |

- A uniform mass factor is largely absorbed by the kappa nuisance. The flat-factor shifts are not monotonic in the
  factor: the per-bin-median fit responds to pairs crossing bin edges. That response is the size of the 20-draw
  spread, which is why sigma_Delta (0.012-0.013) dominates sigma_mass.
- The proxy's sigma_fit (0.055 / 0.051) and the 0.020 floor give sigma_tot 0.0585 -> 0.0598 (canonical) and
  0.0550 -> 0.0566 (alt).

Reach S_X = (gamma_X - 1) / sigma_tot, before -> after:

| footing | Arm A floor | no-verdict edge 1.23 | MOND benchmark 1.33 |
|---|---|---|---|
| canonical | 2.76 -> 2.70 (1.1614) | 3.93 -> 3.85 | 5.64 -> 5.52 |
| alt | 3.48 -> 3.38 (1.1917) | 4.18 -> 4.06 | 6.00 -> 5.83 |

These use the DR3 local sigma_fit, as frozen. Reprinting with DR4's committed sigma_fit and sigma_sys(b) changes only
the before/after columns.

### Twin A (planted r = 0.90 + 0.02 (M_G - 6), run on the real DR4 sample, D6)

- **Strict FAIL.** Every bin recovers the planted value within 0.005 in ln r, but three bins land at |z| = 2.23,
  2.24 and 2.69 against a 2 sigma rule.
- The recovery error is about 20 times smaller than the measured offsets of about 0.1, so it does not threaten the
  Part A numbers.
- The mutant (BMS1_MUTATE=1, sign flipped) bites at z = 21-185.
- On the DR3 proxy synthetic sample, the edge bias in the faintest bin (D2) stands as reported earlier.

### DR3 rehearsal

Not run. ESA returned HTTP 500 on all 20 tries of the `gaiadr3.binary_masses` query (D6). It was non-scoring.

## Part B numbers

- **Trigger:** the release-day session's committed fit lines (origin pipeline_dr4.log, trigger commit 8f52c1dc67).
- **Catalogue:** the registered DR4 primary catalogue, 7,416 pairs.
- **Flags:** the release session's `nss_multiplicity` id file. 225 component stars are flagged, and 222 pairs are
  removed by the either-star rule. The veto is not contained in cut 12.
- **Fit:** VET1's child-fit path, the frozen pipeline unchanged. Idle gate per D7, because the release loop has ended.

| footing | registered (sigma_fit) | veto (N 7,194) | shift | word |
|---|---|---|---|---|
| canonical | 1.1375 +- 0.0475 | 1.1375 | -0.00 sigma_fit | No contamination signal from this veto |
| alt | 1.1575 +- 0.0487 | 1.1525 | -0.10 sigma_fit | No contamination signal from this veto |

Statistical error only, as in the registered lines. The shift does not change the registered result.

### Twin B (10 % of proxy pairs with v_perp x 1.5, one star flagged)

- **Strict FAIL, for lack of power, not for the veto's logic.**
  - The veto output is byte-identical to the clean catalogue minus the planted pairs. The mechanism works.
  - But the planted contamination raised gamma-hat by only +0.0425 (canonical, 0.8 sigma) and +0.005 (alt). That is
    below the 2 sigma rise the rule required, so the veto's shift (-0.65 / -0.55) could not reach VET1's "down" word.
- The mutant (BMS1_MUTATE=2, both stars flagged) keeps every contaminated pair and loses byte-identity. It is caught
  by the identity check but not by the words.
- Reading: on this pipeline, a 10 % companion contamination at x1.5 is under a sigma. So a veto of 3 % of DR4 pairs
  could only have shown a signal if the companions were far more extreme.

## Files

- Code: bms1_fetch.py, bms1_mass_scale.py, bms1_propagate.py, bms1_headline.py, bms1_veto.py.
- Runners: run_fetches.sh, run_fetch_login.sh (the owner ran it), run_part_b.sh, run_rest_idle.sh.
- Outputs:
  - partA_dr4*.json
  - partA_prop_dr4/{propagation,fits,cats}.json and child.log
  - headline_dr4.json
  - partb_dr4/veto_result.json and logs
  - twin_b*/veto_result.json
  - *.out
- The query and log of each fetch are under data/.
- Not committed (all can be regenerated):
  - the 5 MB DR4 nss_masses FITS file
  - the perturbed proxy CSVs
  - the DR4 veto subset CSV
- No credential value appears in any file.
