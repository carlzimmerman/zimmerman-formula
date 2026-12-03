# DR4BF1 result: bright versus faint Gaia DR4 wide-binary pairs

**POST HOC, information only.** No registered word changes: the 250 pc labels and DR4CS1 stay UNDECIDED on both footings.
Nothing is adopted. kappa = 1/2 FITTED. Footings never pooled. Statistical errors only. Criteria `FROZEN_CRITERIA.md`
(5ce4062142, committed alone before any group was fitted); code and outputs db60621e36 (`bf1_data.out`, `bf1_result.json`);
notes `DEPARTURES.md`. Prior results seen before freezing are disclosed in the criteria.

## The words

| footing | bright-third headline (both samples' brightest thirds, inverse-variance mean) | trend vs apparent magnitude | trend vs absolute magnitude | carrier rule |
|---|---|---|---|---|
| canonical | **BRIGHT PAIRS AT NEWTON**: Delta +0.033 +- 0.040 | **NO TREND** (+0.000 +- 0.019 / mag, 0.0 sigma) | NO TREND (+0.019 +- 0.016, 1.1 sigma) | ABSOLUTE MAGNITUDE (chi2 3.4 vs 19.7, 4 dof) |
| alt | **BRIGHT PAIRS AT NEWTON**: Delta +0.049 +- 0.043 | **NO TREND** (+0.001 +- 0.020 / mag, 0.0 sigma) | NO TREND (+0.015 +- 0.017, 0.9 sigma) | ABSOLUTE MAGNITUDE (chi2 2.4 vs 15.8) |

The carrier rule reads only which axis lines the two samples up better; neither slope is significant (D-BF1-02).
Twin TW2 (a planted faint-only excess) FAILED on both footings, so NO TREND has little power (see Twins).

## Plain language

The brightest third of the pairs in each sample (fainter star brighter than G 14.8 within 250 pc, 14.5 in the shell),
taken together, move only 3-5 % faster than their own Newton mocks, 0.8-1.1 sigma from Newton and 2.5-2.6 sigma below the
registered 250 pc value. That meets the frozen "at Newton" rule. But the two brightest thirds do not agree well with each
other: within 250 pc they read at or below Newton (-0.06 / -0.01), in the shell they read +0.09 / +0.08, 1.6-1.8 sigma
above Newton and close to the slight-boost ceiling. The gamma-hat excess does not grow steadily toward fainter stars: in
both samples the middle third is the highest (+0.27 / +0.28 within 250 pc, +0.16 / +0.19 in the shell), and the faintest
third is high within 250 pc but at Newton in the shell. Against apparent magnitude the two samples go opposite ways and
the combined slope is zero; against absolute magnitude (which tracks mass) the six groups line up much better but with no
significant slope. A planted excess in the faintest third alone was found as a 3-sigma trend in only 36-41 % of mock
skies, so this test could miss a real faint-only effect of that size. The separate binned statistic r_b (2-30 kAU) does
grow toward faint pairs in both samples (below), and in the faint shell third it is flat across separation; this lane
cannot say whether that reflects measurement quality or mass, because in a single sample the two terciles nearly coincide.

## Per-group table (Delta = gamma-hat minus the group's own conditioned Newton reference; sigma = max(fit, mock SD))

| sample | group | n | median G | median M_G | canonical Delta | alt Delta | r_b excess 2-30 kAU | rise per dex |
|---|---|---|---|---|---|---|---|---|
| 250 pc | all | 7416 | 15.59 | 9.49 | +0.131 +- 0.046 | +0.145 +- 0.047 | +0.044 +- 0.009 | +0.067 +- 0.039 |
| 250 pc | A_0 bright | 2472 | 13.45 | 7.29 | **-0.055 +- 0.062** | **-0.012 +- 0.071** | +0.016 +- 0.015 | -0.045 +- 0.056 |
| 250 pc | A_1 | 2472 | 15.59 | 9.41 | +0.269 +- 0.086 | +0.283 +- 0.081 | +0.034 +- 0.017 | +0.182 +- 0.066 |
| 250 pc | A_2 faint | 2472 | 16.61 | 10.27 | +0.141 +- 0.084 | +0.093 +- 0.081 | +0.088 +- 0.016 | +0.081 +- 0.068 |
| 250 pc | M_0 | 2472 | 13.52 | 7.29 | +0.015 +- 0.067 | +0.047 +- 0.074 | +0.018 +- 0.015 | +0.030 +- 0.055 |
| 250 pc | M_1 | 2472 | 15.82 | 9.49 | +0.168 +- 0.076 | +0.174 +- 0.076 | +0.052 +- 0.015 | +0.107 +- 0.056 |
| 250 pc | M_2 | 2472 | 16.51 | 10.51 | +0.178 +- 0.090 | +0.136 +- 0.089 | +0.068 +- 0.017 | +0.108 +- 0.073 |
| shell | all | 13111 | 15.29 | 7.44 | +0.066 +- 0.030 | +0.061 +- 0.029 | +0.090 +- 0.007 | +0.034 +- 0.024 |
| shell | A_0 bright | 4370 | 13.50 | 5.61 | **+0.093 +- 0.051** | **+0.083 +- 0.054** | +0.059 +- 0.012 | +0.056 +- 0.042 |
| shell | A_1 | 4370 | 15.29 | 7.44 | +0.164 +- 0.052 | +0.186 +- 0.051 | +0.073 +- 0.012 | +0.112 +- 0.040 |
| shell | A_2 faint | 4371 | 16.47 | 8.76 | -0.047 +- 0.047 | -0.020 +- 0.051 | +0.136 +- 0.012 | -0.048 +- 0.051 |
| shell | M_0 | 4370 | 13.50 | 5.61 | +0.065 +- 0.049 | +0.067 +- 0.052 | +0.059 +- 0.012 | +0.062 +- 0.040 |
| shell | M_1 | 4370 | 15.29 | 7.44 | +0.140 +- 0.052 | +0.154 +- 0.051 | +0.070 +- 0.012 | +0.073 +- 0.047 |
| shell | M_2 | 4371 | 16.46 | 8.77 | +0.060 +- 0.059 | +0.076 +- 0.062 | +0.137 +- 0.012 | -0.009 +- 0.054 |

Tercile edges (fainter-star G): 14.828, 16.165 (250 pc); 14.541, 15.916 (shell). M_G edges: 8.748, 9.984; 6.653, 8.120.
In the shell the A and M terciles hold almost the same pairs (identical medians for groups 0 and 1).

## Headline sigma distances (targets as target minus 1)

| footing | measurement | Delta | from Newton | from ceiling (0.0725 / 0.0900) | from registered 250 pc (0.1375 / 0.1575) | from bare-law band | word |
|---|---|---|---|---|---|---|---|
| canonical | 250 pc A_0 | -0.056 +- 0.063 | -0.89 | -2.05 | -3.09 | -3.47 | AT NEWTON |
| canonical | shell A_0 | +0.093 +- 0.051 | +1.82 | +0.40 | -0.87 | -1.33 | UNDECIDED |
| canonical | **combined** | **+0.033 +- 0.040** | **+0.84** | **-0.99** | **-2.63** | **-3.23** | **AT NEWTON** |
| alt | 250 pc A_0 | -0.012 +- 0.071 | -0.16 | -1.43 | -2.37 | -2.85 | AT NEWTON |
| alt | shell A_0 | +0.083 +- 0.054 | +1.55 | -0.12 | -1.38 | -2.02 | UNDECIDED |
| alt | **combined** | **+0.049 +- 0.043** | **+1.14** | **-0.96** | **-2.53** | **-3.33** | **AT NEWTON** |

The two brightest thirds differ by 0.149 / 0.095 (1.8 / 1.1 sigma). The combined value is within 1 sigma of both Newton
and the slight-boost ceiling, so "at Newton" here does not separate Newton from the ceiling.

## Slopes (six independent groups per family; x = group median magnitude; Delta per magnitude)

| footing | apparent: all / 250 pc / shell | line chi2 | absolute: all / 250 pc / shell | line chi2 |
|---|---|---|---|---|
| canonical | +0.000 +- 0.019 / +0.081 +- 0.031 / -0.044 +- 0.023 | 19.7 / 4 | +0.019 +- 0.016 / +0.056 +- 0.033 / +0.004 +- 0.024 | 3.4 / 4 |
| alt | +0.001 +- 0.020 / +0.053 +- 0.033 / -0.029 +- 0.025 | 15.8 / 4 | +0.015 +- 0.017 / +0.035 +- 0.034 / +0.010 +- 0.025 | 2.4 / 4 |

Information (not frozen as a word): the r_b excess rises from the bright to the faint third in both samples, +0.016 ->
+0.034 -> +0.088 (250 pc) and +0.059 -> +0.073 -> +0.136 (shell). In apparent magnitude the two samples' faint thirds
(G 16.6 and 16.5) give +0.088 and +0.136; in absolute magnitude the 250 pc bright third (M_G 7.3) gives +0.018 against
+0.070 for the shell middle third (M_G 7.4). So for r_b neither axis lines the samples up cleanly; the shell sits higher
at fixed apparent and at fixed absolute magnitude.

## Twins (R = 64 conditioned mock skies per sample) and second path

- TW1 uniform boost (1.1375 / 1.1575 on all pairs): |slope| < 2 sigma in 90.6 % / 92.2 %; group means agree within
  0.020. PASS both.
- TW2 faint-only excess (1.25 on A_2): slope >= 3 sigma in 35.9 % / 40.6 % (mean z +2.7). **FAIL both** (frozen >= 80 %).
  The gamma-hat trend test has too little power to pick up an excess of that size confined to the faintest third.
- TW3 mutated bright group (1.40 on A_0): caught in 96.9 % / 96.1 %. PASS both.
- Newton null for the headline: |z| < 2 in 96.9 % / 98.4 %, mean z -0.05 / -0.06. PASS both.
- Second path (frozen pipeline CLI on copies): A_0 Deltas -0.061 / +0.093 (canonical) and -0.024 / +0.083 (alt) against
  the fast path's -0.056 / +0.093 and -0.012 / +0.083; all within sigma / 2. PASS. A_2 contrast also agrees.

## Caveats

- POST HOC. DR4UG1's union magnitude terciles (middle high) were seen before freezing.
- The words rest on gamma-hat. The binned r_b statistic behaves differently (it grows toward faint pairs). The two
  statistics weight separations and pairs differently; this lane does not reconcile them.
- NO TREND has little power (TW2 failed). The carrier rule names absolute magnitude only because the two samples line up
  better on that axis; neither slope is significant (D-BF1-02).
- The mocks hold no hidden companions or chance pairs, so Delta is "above companion-free Newton mocks".
- The two brightest thirds disagree by 1.1-1.8 sigma; the 250 pc bright third alone drives the "at Newton" word.
- Bootstrap-order jitter of 0.0025-0.0075 in gamma-hat (D-BF1-01). Statistical errors only; no systematic added.
- The 0.3-2 kAU r_b bins were not run (D-BF1-03).
- No line here says the data confirm, support, rule out or close anything.

kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
