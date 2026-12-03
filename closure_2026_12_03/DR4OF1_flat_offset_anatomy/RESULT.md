# DR4OF1 result: anatomy of the flat DR4 wide-binary velocity offset

**POST HOC. Information only.** No registered word changes: the 250 pc DR4 wide-binary labels and DR4CS1 stay UNDECIDED on
both footings. Nothing is adopted. kappa = 1/2 FITTED. Statistical errors only, plus one stated systematic (about 0.009 on
rho, from the failed Newton twin). Footings never pooled (no fit here depends on a0). Nothing here says the data confirm,
support, rule out or close anything.

Criteria: `FROZEN_CRITERIA.md`, committed alone first (8c9eede9b9). Code and outputs: 3c8f7daed5. Departures D-OF1-01..03.

## The word

**OFFSET PARTLY IDENTIFIED** (joint U + S, eccentricity alpha = 1.39).

- Flat offset before any term (rho0, a constant velocity scale): **+0.090 +- 0.004** joint (U +0.076 +- 0.005, S +0.124 +- 0.008).
- Best single term: **(d) RUWE-linked hidden companions** in U, in S and jointly (Delta chi2 498 vs Newton on 81 cells; next
  best single, (c), 434; constant (a) 427). It leaves rho = **+0.029 +- 0.008**.
- Best model without the constant term (forward selection, AIC): **(c) + (d)**: parallax shift delta = **-0.124 +- 0.018 mas**,
  companions sigma_d = **0.070 +- 0.004 km/s per axis** with added mass mu = **0.18 +- 0.03**; chi2 87.1 on 81 cells (Newton
  620.9). It leaves rho = **-0.024 +- 0.012** (2.1 sigma; with the 0.009 systematic, 1.6 sigma). The residual is less than half
  of rho0, so PARTLY; it is not under 2 sigma on statistical errors alone, so not IDENTIFIED.

## In plain words

The offset behaves most like a population effect concentrated in pairs with high RUWE: a small extra velocity (about
0.07-0.10 km/s per axis) plus about 20-25 % extra mass in roughly the high-RUWE half of the pairs, which is what unresolved
inner companions would do. That single term removes about two thirds of the flat offset at alpha = 1.39 and all of it if
eccentricities are thermal (alpha = 1: rho -0.001 +- 0.007). A pure mass-scale error (a), a pure proper-motion systematic (b)
and noise inflation (f) each fit far worse; (b) and (f) fit worse than a plain constant. The parallax term (c) helps only in
combination and only jointly: its fitted -0.12 mas is about three times larger than any parallax zero-point offset quoted for
Gaia (PROVISIONAL, from memory: a few hundredths of a mas), U alone wants +0.02 +- 0.04 mas, and S alone -0.11 +- 0.03, so in
the joint fit it mainly absorbs the larger excess of the 250-500 pc shell compared with the 250 pc sample. How sure: the
ranking (companions first) holds in both samples, both eccentricity baselines and the second path; the sizes depend on the
eccentricity law. What is left over: after the best model the excess still rises with each pair's own velocity error
(sigma_v / v_c), with faintness and redness and toward low total mass (about +-0.04 at the end quintiles in both samples);
uniform noise inflation cannot absorb it (eta runs to its bound), so a part of the offset looks like underestimated errors or
companions among faint, low-mass stars that RUWE does not flag.

## Fits (chi2 over cells; full tables in `of1_fit.out`)

| model | U chi2 (54 cells) | S chi2 (27) | joint chi2 (81) | joint parameters | joint rho |
|---|---|---|---|---|---|
| Newton (alpha 1.39) | 313.3 | 307.5 | 620.9 | | +0.090 +- 0.004 |
| (a) mass scale | 110.5 | 58.5 | 193.7 | a +0.090 +- 0.004 (eps = +0.189) | (itself) |
| (b) pm systematic | 212.7 | 129.7 | 379.4 | sigma_b 0.056 +- 0.002 mas/yr | +0.076 +- 0.005 |
| (c) parallax shift | 109.4 | 61.7 | 186.4 | delta -0.271 +- 0.013 mas | +0.045 +- 0.008 |
| (d) companions (RUWE) | 65.1 | 44.7 | 122.7 | sigma_d 0.100 +- 0.004 km/s, mu 0.26 +- 0.02 | +0.029 +- 0.008 |
| (e) eccentricity (alpha free) | 109.8 | 60.5 | 193.0 | alpha 0.46 +- 0.03 | +0.052 (at bound) |
| (f) noise | 215.2 | 99.4 | 314.7 | eta at its bound 3.0 | +0.090 +- 0.004 |
| **(c)+(d)** | 70.7 | 32.7 | **87.1** | above | **-0.024 +- 0.012** |
| best per sample (information) | (b)+(d) 60.6 | (d)+(e) 30.8 | | U: rho +0.024 +- 0.009; S: rho +0.053 +- 0.016 | |

Thermal variant (alpha = 1, joint): Newton chi2 371.8, rho0 +0.057 +- 0.004; (d) chi2 109.0 (sigma_d 0.093, mu 0.16), rho
-0.001 +- 0.007; (c) rho +0.013 +- 0.008; (b) rho +0.041 +- 0.005; (f) rho +0.057.

Information variants: (d_L), companions linked to over-luminosity instead of RUWE: chi2 160.9 (worse than RUWE-linked 122.7),
leaves a = +0.020 +- 0.018. (a_M), mass-dependent mass scale: see D-OF1-03 (confounded by the distance trend; uninformative).
(a) alone requires a mass-scale error of +19 %, while BMS1 found dynamical masses 4 % below the chain's relation.

## Excess by variable (quintiles; data / Newton alpha 1.39 - 1, then data / best model (c)+(d) - 1; error about 0.01-0.02)

| variable | U low -> high quintile (Newton / best) | S low -> high quintile (Newton / best) |
|---|---|---|
| distance | +0.045/-0.026, +0.080/+0.005, +0.083/+0.006, +0.075/-0.009, +0.098/+0.008 | +0.111/-0.002, +0.152/+0.036, +0.108/-0.010, +0.114/-0.016, +0.132/-0.008 |
| separation | +0.066/-0.016, +0.070/-0.005, +0.067/-0.006, +0.072/-0.000, +0.103/+0.007 | +0.125/+0.010, +0.119/+0.003, +0.106/-0.011, +0.114/-0.006, +0.157/+0.010 |
| angular sep. | +0.073/-0.014, +0.082/+0.007, +0.075/+0.004, +0.052/-0.021, +0.103/+0.009 | +0.126/+0.001, +0.113/+0.000, +0.130/+0.013, +0.104/-0.014, +0.150/+0.007 |
| fainter-star G | +0.033/-0.038, +0.056/-0.025, +0.080/-0.002, +0.101/+0.020, +0.112/+0.030 | +0.077/-0.041, +0.117/-0.006, +0.100/-0.023, +0.135/+0.009, +0.192/+0.065 |
| primary bp_rp | +0.038/-0.038, +0.061/-0.017, +0.063/-0.018, +0.095/+0.014, +0.112/+0.032 | +0.103/-0.024, +0.140/+0.012, +0.107/-0.015, +0.112/-0.005, +0.163/+0.040 |
| RUWE_max | +0.047/+0.008, +0.046/-0.015, +0.051/-0.028, +0.071/-0.026, +0.157/+0.034 | +0.085/+0.013, +0.082/-0.016, +0.131/+0.009, +0.100/-0.046, +0.248/+0.061 |
| total mass | +0.104/+0.027, +0.101/+0.018, +0.069/-0.011, +0.063/-0.018, +0.033/-0.041 | +0.186/+0.065, +0.157/+0.032, +0.111/-0.013, +0.120/-0.010, +0.061/-0.057 |
| sigma_v / v_c | +0.028/-0.041, +0.057/-0.020, +0.077/-0.002, +0.087/+0.007, +0.126/+0.033 | +0.054/-0.053, +0.088/-0.032, +0.124/+0.003, +0.159/+0.032, +0.188/+0.045 |
| over-luminosity | +0.029/-0.039, +0.066/-0.011, +0.070/-0.009, +0.080/-0.002, +0.125/+0.035 | +0.129/+0.007, +0.117/-0.004, +0.134/+0.010, +0.150/+0.021, +0.084/-0.037 |

Read directly: against Newton the excess is flat in separation and angular separation, rises mildly with distance in U and
not in S, and depends strongly on RUWE (top quintile), on the pair's own velocity error, on faintness, colour and (inversely)
on total mass. The best model flattens RUWE only partly and leaves the velocity-error / faintness / mass trends.

## Rise with separation (U, mid 2-30 kAU minus close 0.3-2 kAU, DR4SX1's edges and pooling)

| reference | close | mid | rise |
|---|---|---|---|
| Newton alpha 1.39 | +0.071 +- 0.007 | +0.081 +- 0.009 | +0.010 +- 0.011 |
| Newton thermal | +0.038 +- 0.007 | +0.047 +- 0.009 | +0.010 +- 0.011 |
| best nuisance model (c)+(d) | -0.005 +- 0.006 | -0.003 +- 0.008 | **+0.002 +- 0.010** |
| (c)+(d)+(a) | -0.004 +- 0.006 | +0.002 +- 0.008 | +0.006 +- 0.010 |

(The thermal row's close pool equals DR4SX1's +0.038; its rise, +0.010, is below DR4SX1's +0.017 +- 0.011 because the mid
pool here stops at 30 kAU on 0.3-30 kAU sample U with its own 32 uniform-e skies; not investigated further.) With the
nuisance model in place, no rise with separation is measured (+0.002 +- 0.010).

## Twins and second path

| twin | result | pass |
|---|---|---|
| T_a (a = 0.06) | best single a; a = +0.059 +- 0.004 | PASS |
| T_b (sigma_b = 0.05 mas/yr) | best single b; 0.050 +- 0.002 | PASS |
| T_c (delta = +0.10 mas) | best single c; +0.106 +- 0.010 | PASS |
| T_d (sigma_d 0.30 km/s, mu 0.3) | best single d; 0.308 +- 0.007, mu 0.25 +- 0.04 | PASS |
| T_N Newton sky | flat a -0.0086 +- 0.0037 (2.3 sigma); largest single-term improvement 8.0 (< 9) | **FAIL** (on the flat-a condition) |
| T_M faintest quarter x 1.15 | faintest-quarter residual +0.112 (10.5 sigma, U), +0.138 (10.1 sigma, S); chi2 p 1.6e-9 | CAUGHT |

Confusion matrix (rows planted a, b, c, d; columns best single): a->a, b->b, c->c, d->d (diagonal; nearest wrong term
Delta AIC 52, 88, 23, 1118).

T_N's failure means the importance-weighted reference and skies drawn directly at alpha = 1.39 differ by about -0.009 in a
flat scale; read as a systematic of about 0.009 on every rho above. It does not change the ranking.

Second path (per-cell mean ln vtilde, 16 skies drawn directly at alpha = 1.39, no weights at the baseline): best single term
(d) (chi2 189.6 vs Newton 1078.8; (c) 346.5, (e) 358.1, (a) 365.6); rho0 +0.100 +- 0.004 (headline +0.090 +- 0.004); (c)+(d)
chi2 157.2 with delta -0.099 +- 0.017 mas, sigma_d 0.085, mu 0.21; rho of (c)+(d) -0.032 +- 0.011. AGREE (same best single
term, rho0 within 2 sigma).

## Caveats

- Post hoc; the six forms and the cells were chosen after seeing the summaries listed in the criteria.
- The terms act on stored Newton skies; conditioning (the builders' cuts) is not redone per parameter value.
- The companion term is a phenomenological recipe (RUWE rank as probability, one Gaussian velocity, one mass factor). Its
  fitted mu partly plays the role of a flat scale restricted to high-RUWE pairs; "companions" is the reading of the recipe,
  not an identification of companions.
- The cells resolve separation, distance and RUWE but not magnitude, colour, mass or velocity error; the leftover trends in
  those variables are therefore not fitted, and the a_M variant was confounded (D-OF1-03).
- Term (f) ran to its bound (eta = 3); its errors and those of other at-bound rows are not meaningful.
- The per-footing gamma information row is uninformative (the frozen fit's normalisation absorbs a flat factor; D-OF1-02).
- Gaia proper-motion and parallax systematics are quoted from memory as PROVISIONAL; no such number enters any fit.
- Sample U lacks cuts 12 and 15 at 0.3-1.5 kAU (DR4SX1's caveats apply). U and S use different velocity models for the
  perspective term (DR4SX1 / DR4CS1).
- The eccentricity law sets the sizes: rho0 is +0.090 at alpha 1.39 and +0.057 at thermal.

## Files

`FROZEN_CRITERIA.md`, `DEPARTURES.md`, `of1_common.py`, `of1_skies.py` (+ `of1_skies_U.json`, `of1_skies_S.json`),
`of1_fit.py` (+ `.out`, `.json`), `of1_twins.py` (+ `.out`, `.json`), `of1_aM_rerun.py` (+ `.out`). Sky files (about 0.3 GB)
were kept outside the repository and are rebuilt by `of1_skies.py` (seeds in the criteria and D-OF1-01). Run time: skies 24 s,
fits 239 s, twins and second path 78 s, 4 processes, about 5 GB peak in total.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing. No registered label changes.
