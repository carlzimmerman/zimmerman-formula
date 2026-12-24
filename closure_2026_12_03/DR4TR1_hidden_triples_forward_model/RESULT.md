# DR4TR1 result: can ordinary unresolved inner binaries, with Newtonian gravity, reproduce the DR4 wide-binary excess?

**Checked again on 2026-12-23 ([WBM1](../../closure_2026_12_23/WBM1_full_map_of_wide_pairs/CORRECTIONS.md)):** the lift of gamma by hidden stars does not stand (skies without the cut on fast pairs); NO WORD stays.

**POST HOC. Information only.** No registered word changes: the 250 pc DR4 wide-binary labels and DR4CS1 stay UNDECIDED on both
footings. Nothing is adopted. kappa = 1/2 and 5.41 FITTED. Footings never pooled. No a0 enters the companion population or any r_b
row; a0 enters only the gamma-hat fit, per footing. Statistical errors only. Nothing here says the data confirm, support, rule out
or close anything.

Criteria `FROZEN_CRITERIA.md`, committed alone first (cc97183313). Code and outputs c169ed4925 (`tr1_results.out`,
`tr1_results.json`). Departures D-TR1-01 (Newton reference for the RUWE rows; more realisations, both before any comparison) and
D-TR1-02 (twin failures, after the run).

## The word

**NO WORD (twin failed), both footings.** Three twins failed as frozen (TW0 in 1 of 64 realisations, TW2 outside its window,
TWm mutated toward the models; D-TR1-02). The frozen rule alone reads **UNDECIDED** on both footings: none of the ten populations
puts all 20 numbers within 2 sigma, and neither the FALL SHORT nor the OVERSHOOT condition is met (the data sit inside the
bracket range in level and rise). The second path PASSED.

## In plain words

A standard population of hidden inner companions, taken from field-star statistics and pushed through the same mocks, cuts and
estimators as the data, with no change to gravity, gets the overall size of the r_b excess right: the central population predicts
+0.091 in the combined 2-30 kAU pool, where the data read +0.086 +- 0.006. It also makes the excess nearly flat with separation,
as the data show, and puts more of it in high-RUWE pairs. So the flat r_b offset is the kind of signal ordinary companions make,
at about the size they make it. But the population does not reproduce the details. It predicts too much excess in close pairs
(+0.069 against +0.046 +- 0.005) and therefore too small a rise (+0.014 against +0.032 +- 0.008, 2.3 sigma). It puts too little in
the shell's high-RUWE wide pairs (+0.14 against +0.23, 5.7 sigma) and too much in close high-RUWE pairs (data's close pairs carry
RUWE from their partner's light, which this model leaves out). In gamma-hat it predicts the 250-500 pc shell above the 250 pc
sample (+0.107 against +0.034), while the data show the reverse (+0.066 against +0.131): the 250 pc gamma-hat sits 2.1 / 2.3
sigma above the central population, and the shell 1.3 / 1.5 sigma below it. It does not make the middle brightness third stand
out, as the data do. What is left after the central population: almost nothing in the r_b level (-0.004 +- 0.006), a rise of
+0.018 +- 0.008, and a 250 pc gamma-hat excess of +0.097 +- 0.046 (canonical) / +0.110 +- 0.047 (alt), with the shell's gamma-hat
already 0.04 below the companions alone. Those remainders do not point one way: the r_b level needs no extra term, the 250 pc
gamma-hat is 2 sigma short, the shell is overshot. Because the twins failed, the lane gives no word.

## Rows (data Delta | central | HI corner | LO corner; z = (data - model) / sigma; r_b rows are the same on both footings)

| # | number | data | central (z) | HI corner (z) | LO corner (z) |
|---|---|---|---|---|---|
| 1 | U close | +0.0377 +- 0.0063 | +0.0567 (-3.0) | +0.113 (-11.8) | +0.034 (+0.6) |
| 2 | U mid | +0.0545 +- 0.0090 | +0.0731 (-2.1) | +0.153 (-10.8) | +0.044 (+1.2) |
| 3 | V close | +0.0606 +- 0.0081 | +0.0898 (-3.6) | +0.170 (-13.4) | +0.057 (+0.5) |
| 4 | V mid | +0.1071 +- 0.0073 | +0.1017 (+0.7) | +0.200 (-12.5) | +0.062 (+6.1) |
| 5 | U clean close | +0.016 +- 0.013 | +0.032 (-1.2) | +0.072 (-4.2) | +0.024 (-0.6) |
| 6 | U clean mid | +0.020 +- 0.014 | +0.054 (-2.4) | +0.115 (-6.6) | +0.029 (-0.6) |
| 7 | U top close | +0.063 +- 0.008 | +0.106 (-5.2) | +0.180 (-13.7) | +0.064 (-0.1) |
| 8 | U top mid | +0.116 +- 0.016 | +0.116 (+0.0) | +0.221 (-6.3) | +0.080 (+2.2) |
| 9 | V clean close | +0.027 +- 0.015 | +0.057 (-2.0) | +0.117 (-5.9) | +0.035 (-0.6) |
| 10 | V clean mid | +0.064 +- 0.010 | +0.080 (-1.5) | +0.165 (-9.8) | +0.049 (+1.5) |
| 11 | V top close | +0.088 +- 0.011 | +0.148 (-5.3) | +0.247 (-13.6) | +0.093 (-0.4) |
| 12 | V top mid | +0.227 +- 0.015 | +0.141 (+5.7) | +0.249 (-1.4) | +0.088 (+9.1) |
| 13 | gamma 250 all, can / alt | +0.131 / +0.145 | +0.034 / +0.036 (+2.1 / +2.3) | +0.096 / +0.100 | +0.027 / +0.029 |
| 14 | gamma shell all | +0.066 / +0.061 | +0.107 / +0.104 (-1.3 / -1.5) | +0.287 / +0.291 (-6.9 / -7.5) | +0.060 / +0.059 |
| 15-17 | 250 bright / middle / faint (can) | -0.055 / +0.269 / +0.141 | +0.040 / +0.033 / +0.029 (z -1.5 / +2.7 / +1.3) | | |
| 18-20 | shell bright / middle / faint (can) | +0.093 / +0.164 / -0.047 | +0.100 / +0.075 / +0.103 (z -0.1 / +1.7 / -3.1) | | |

Model SEMs are 0.001-0.003 (r_b) and 0.004-0.010 (gamma-hat). Alt brightness thirds: z -0.7 / +3.1 / +0.6 (250 pc), -0.4 / +2.1 /
-2.3 (shell). Diagonal chi2 over 18 rows (information; the rows overlap): central 151 / 148, best one-at-a-time bracket (E_hi,
thermal inner eccentricities) 121 / 120, HI corner 1268, LO corner 151. The HI corner (fraction x 1.5, mu_P 4.6, q^-0.5, e < 0.5)
and LO corner (x 0.75, mu_P 5.4, q^+0.5, thermal e) were chosen from model output only (`tr1_corners.json`).

Derived (data | central | HI | LO): combined close +0.046 +- 0.005 | +0.069 | +0.135 | +0.042; combined mid +0.086 +- 0.006 |
+0.091 | +0.182 | +0.055; combined rise +0.032 +- 0.008 | +0.014 | +0.035 | +0.008; V - U mid +0.053 +- 0.012 | +0.029 | +0.047 |
+0.018; gamma shell - 250 -0.065 / -0.084 +- 0.055 | +0.072 / +0.068 | +0.19 | +0.03.

Rule quantities: data minus HI corner, combined close -0.089 +- 0.005, mid -0.095 +- 0.006, rise -0.003 +- 0.008, gamma 250
+0.035 / +0.045 +- 0.047, shell -0.22 / -0.23 +- 0.03 (no FALL SHORT). LO corner minus data, close -0.8, mid -5.6, rise -3.1,
gamma 250 -2.2 / -2.4, shell -0.2 / -0.1 sigma (no OVERSHOOT).

## Twins and checks

- K1 / K2: the copied mock functions equal the hosts' Newton mocks bit for bit with no companion (r_b U and V; gamma-hat both
  catalogues). PASS.
- TW0 (zero fraction): every r_b row exactly zero in 64 / 64 realisations; gamma-hat exactly zero in 63 / 64; one realisation
  differs by up to 0.09 because the RUWE proxy's single-star noise occasionally rejects a star with no companion. FAIL as frozen.
- TW2 (fraction x 2): combined mid excess x 2.99 (window 1.4-2.6). FAIL as frozen; the surviving companion fraction grows faster
  than the input fraction (0.122 -> 0.306 in U).
- TWm (row 2 + 5 sigma): smallest |z| over the ten populations 2.0, central chi2 +4.2. FAIL as frozen (mutation toward the models);
  information: row 2 - 5 sigma is caught by all ten (|z| >= 3.8; chi2 +45).
- Second path (own Kepler, own photocentre fit, unconditioned mocks, SI): 250 pc gamma-hat excess +0.037 +- 0.006 / +0.038 +-
  0.006 against the main path's +0.034 +- 0.006 / +0.036 +- 0.005. PASS.

Companions after selection (central): 12 % of stars (U), 17 % (V), 12 % (250 pc catalogue), 19 % (shell catalogue); 23-33 % of
pairs hold at least one.

## Caveats (all)

- Every population number is PROVISIONAL, from memory (Raghavan et al. 2010, Winters et al. 2019, Duchene & Kraus 2013, Moe & Di
  Stefano 2017), and the brackets were set by hand. The fraction scale dominates: the excess moves by a factor of about 2.6 over
  0.75-1.5, and the period, mass-ratio and eccentricity brackets move it by at most 7 %.
- The detector model is DR4CS1's H4 (PROVISIONAL): a 4-parameter along-scan fit (no parallax), a Gaussian single-star RUWE_0 by G,
  an approximate ipd screen, a resolved-companion triple screen and an astrometric detection stand-in for cut 12 calibrated on the
  250 pc field; the shell uses the 250 pc field tables. It leaves out the RUWE that a close pair's own partner adds (most real
  0.3-0.5 kAU pairs are in the top RUWE third), so rows 5-12 compare subsets with different make-ups in close bins.
- Inner companions are drawn independently of the wide orbit except for the s / 3 stability cut; any real correlation of inner
  multiplicity with wide companions is not modelled.
- The r_b rows overlap (subsets of the same pairs) and rows 13-20 share pairs; chi2 is diagonal and information only.
- V's catalogue is DR4UX1's session-scratch output (rebuilt by `ux1_build.py`); its R_chance cut is missing outside 2-30 kAU
  (D-UX1-01), which touches only the far bins, not used here.
- No over-luminosity screen exists in any sample, so none was modelled; DR4CS1's Q screens are not applied.
- Footings: r_b rows carry no a0; gamma-hat rows are per footing and never pooled.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
