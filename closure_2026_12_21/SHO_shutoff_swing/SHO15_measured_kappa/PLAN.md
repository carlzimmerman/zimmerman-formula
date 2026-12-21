# SHO15 plan: the measured kappa, one error budget (written before this lane computed any a0; not edited afterwards)

Governing files: FROZEN_CRITERIA.md, ADDENDUM_A5.md. Information only. kappa = 1/2 is FITTED and stays FITTED whatever comes out.

**Not blind.** Known beforehand: the values on record (0.37 to 0.67 canonical), and the direction in which most choices push
(more stellar mass, more gas or longer distances lower kappa; pressure support raises it). Counted before this file: galaxies and
points passing cuts (no a0). So every choice below is fixed by a rule and not by its effect, and signed shifts are printed.

## 1. Data (all on disk)
- SPARC table and 175 mass-model files in `real_research/data`. V_gas there holds helium by the factor 1.33.
- Cross-check only: LITTLE THINGS curves with pressure correction, `CFG449_a0_rung_iorio_edd/data/iorio17_finalrot.zip`, for dwarfs also in SPARC.
- Not used: Oh et al. 2015 (no tabulated baryon curves), McQuinn et al. 2022 (no resolved curves with a mass model), high-redshift samples.

## 2. Inputs and footings
H0 = 67.4, Omega_L = 0.6847. canonical rho = Omega_L rho_crit, alt rho = rho_crit. kappa = a0/(c sqrt(G rho)). Never pooled.
The table's Hubble-flow distances (method 1) assume H0 = 73. They are multiplied by 73/67.4, because rho uses 67.4.
Ladder distances (tip of the red giant branch, Cepheids, supernovae) and the Ursa Major distance (18 Mpc) stay.

## 3. Baseline
Law: the adopted mu = x/(1+x), nu(s) = (1 + sqrt(1 + 4/s))/2. Disc mass-to-light 0.5, bulge 0.7, gas as tabulated.
Quality 1 or 2, inclination >= 30 deg. Algebraic (round) relation g = gN nu(gN/a0).
Rule for effects the tables leave out and whose sign is known (molecular gas, metals in the gas, pressure support, disc geometry,
external field): the centre is NOT moved; the full shift counts as one sigma. Reason: every earlier value used the tables as they
are, and the shifts have both signs. The value with all of them applied is printed beside the result.

## 4. Route A: outer points of gas-dominated galaxies
Points: gas share of V_bar^2 >= 0.6 at the baseline, gN < 3e-11 m/s^2, R >= half the last radius, errV > 0; galaxies with >= 3 such points.
The cuts use baryons and radii only, not the observed speed.
Per galaxy: d_i(a0) = error-weighted mean of log g_obs - log(gN nu(gN/a0)), weights 1/(errV/V)^2 with errV/V not below 0.03.
Across galaxies: weight 1/(s_i^2 + s_int^2); s_i^2 from quoted distance and inclination errors, disc mass-to-light 0.1 dex, gas 10 per cent, and
measurement; s_int fitted by maximum likelihood together with a0. No nuisance is fitted.

## 5. Route B: the whole relation
As SHO7 (own code, checked against SHO7's): errV/V <= 0.10, all radii, four nuisances per galaxy integrated out (disc and bulge
mass-to-light 0.10 dex each, distance and inclination from the table), fractional floor f fitted with a0. Law fixed to the baseline.

## 6. Statistical error
2000 resamples of whole galaxies, the SAME draw for both routes, so their covariance is measured. Half the 16 to 84 per cent range of ln a0.

## 7. Systematic list (each by refitting; J = size is a judgement)
| item | change | size taken |
|---|---|---|
| stellar mass-to-light | all stars x 1.2 and x 0.8 (J) | half the difference |
| helium and metals | gas x 1.38/1.33 (one-sided) | full shift |
| gas flux scale | gas x 1.07 and x 0.93 (J) | half the difference |
| molecular gas | stars' mass x 1.07 (one-sided) | full shift |
| distance scale | all distances x 1.03 and x 0.97 (J), H0 held | half the difference |
| inclination | common shift of +- one third of each quoted error (J), capped at 90 deg | half the difference |
| pressure support | V^2 + sigma^2 R/h, sigma = 8 km/s (J), h of the gas disc from M_HI and R_HI (one-sided) | full shift |
| error model | A: equal galaxy weights, and median; B: 5 km/s floor, and no floor | larger shift |
| quality cut | A: errV/V <= 0.10; B: errV/V <= 0.20 | full shift |
| law shape | usual relation nu = 1/(1 - exp(-sqrt s)) | full shift |
| disc geometry | nu taken at sqrt(gN^2 + (2 pi G Sigma)^2), exact for a Kuzmin disc | full shift |
| external field | nu taken at gN + gNe, external pull 0.03 a0 (J) | full shift |
Each item has one sign for both routes and is treated as fully correlated between them; items add in quadrature.
H0 is an input, not an item: the power of kappa in H0 is given, and the value at H0 = 73.

## 8. The final number
y = (ln a0_A, ln a0_B), covariance = statistical (section 6) + sum over items of s s^T. Weight w of A from minimum variance, limited to 0..1.
If the two routes differ by more than one sigma of their difference, the total error is multiplied by that ratio.
kappa per footing = exp(w y_A + (1-w) y_B)/(c sqrt(G rho)); 68 per cent window exp(+- sigma), 95 per cent exp(+- 1.96 sigma).
NOT EVALUABLE if the systematic part exceeds 50 per cent or a mock control fails.
Reported beside, never used to choose: subsamples (ladder, flow, Ursa Major), quality 1, no bulges, cut variants for A (gas share 0.5 and 0.7,
gN < 2e-11, all radii), free mass-to-light centre, table distances at H0 = 73, LITTLE THINGS curves put in place of SPARC's.

## 9. H0 power
D ln kappa/ln H0 measured by moving H0 from 65 to 70 on flow-only and on ladder-only samples. Expectation in the deep limit: a0 goes as 1/D^2,
flow D as 1/H0, so kappa goes as H0^+1 for flow and H0^-1 for ladder distances.

## 10. Controls
Mocks: 100 per route at a0 = 0.9e-10 and at 1.2e-10; same galaxies and radii, nuisances drawn from their priors, noise errV plus 6 per cent, correlated
along radius (0.7 per point). Pass: |mean ln a0 - truth| < one third of the real-data statistical error, both routes.
Mutations, each must break that test: (m1) mocks analysed without the helium factor (gas/1.33); (m2) kappa computed with the critical density while the
truth was set with the dark-energy density.

## 11. Closed forms by chance
Set fixed here: kappa = (p/q) pi^s 2^(t/2) 3^(u/2), p, q in 1..8, s in {-2..2 by 1/2}, t, u in {0, 1}, distinct values in 0.1 to 10.
The hit rate is the share of the set inside the window, compared with the window 0.47 to 0.71. The criteria's "1 in 7" has no script on
record; its change is scaled by the ratio of the two shares.

## 12. Old values
Reasons read from the scripts, then one estimator taken from the setting of each old value to the next, one switch at a time.
