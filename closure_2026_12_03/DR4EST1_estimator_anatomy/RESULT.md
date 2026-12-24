# DR4EST1 result: the anatomy of the two wide-binary estimators, gamma-hat and r_b

**Checked again on 2026-12-23 ([WBM1](../../closure_2026_12_23/WBM1_full_map_of_wide_pairs/CORRECTIONS.md)):** the hidden-star rows do not stand (their made-up skies lack the catalogue's cut on fast pairs); the overall NO WORD stays.

**Word, both footings: NO WORD (twin failed).** The mutated-group twin TW-M fell short of its frozen 80 % (D-EST1-04). The
frozen rule alone reads **DISAGREEMENT NOT EXPLAINED** on both footings: fixing the fit's normalisation puts the two samples in
r_b's order but 2.3-3.5 sigma apart, and no planted input mix reproduced all four data numbers.

**POST HOC, information only.** No registered word changes: the 250 pc labels and DR4CS1 stay UNDECIDED on both footings, and
the frozen fit stays the registered estimator. Nothing is adopted. kappa = 1/2 and 5.41 FITTED; "the fit's normalisation" (k)
is the frozen fit's free nuisance, a different quantity. Footings never pooled. Statistical errors only. Nothing here says
data confirm, support, rule out or close anything. Criteria `FROZEN_CRITERIA.md` (1241b94fe1, committed alone first);
departures D-EST1-01 to 04 in `DEPARTURES.md` (the fixed-k chi2 corrected after K1 failed; the lane stopped once and resumed;
companions alone added to the planted inputs; TW-M failed).

## In plain words: which statistic to trust for what

The two statistics measure different things, which is why they order the samples oppositely. **r_b measures the overall
level** of the pairs' velocities against Newtonian mocks. It has no free normalisation: a uniform 4 % velocity scale moves it by
+0.040, a 5 % tail by +0.024, companions strongly. Its excess sits evenly across separation and is carried by the low-mass and
faint thirds. **gamma-hat measures shape**: the contrast between the deep (low-acceleration) bins and the anchor bins
(log10 y >= 0.5), with the level absorbed by its normalisation. A uniform scale or a velocity tail moves it by about 0. A 1 %
speed-up of deep-bin pairs raises it by about 0.01 per bin; the same in the anchor bins lowers it by about 0.01. So r_b should
be read as a level-and-contamination gauge, and it cannot by itself tell gravity from scale errors or companions. gamma-hat
should be read as a deep-versus-anchor contrast that is blind to level, and it is only as good as the assumption that the
anchors are clean. The disagreement is mostly this: **the shell's velocities are about 6 % high everywhere, anchors included**
(the fit's normalisation 1.065 / 1.066 against 1.006 in the shell's own Newton skies; 250 pc: 0.992 / 0.988 against 1.000).
r_b counts that 6 %; gamma-hat removes it. Hold the normalisation fixed (at 1, or at the joint value 1.035 / 1.040) and the
shell reads above the 250 pc sample, as r_b does:

| footing | k | 250 pc Delta | shell Delta | shell - 250 |
|---|---|---|---|---|
| canonical | free (frozen fit) | +0.136 +- 0.046 | +0.085 +- 0.029 | -0.051 (-0.9 sigma) |
| canonical | 1 | +0.120 +- 0.021 | +0.198 +- 0.016 | +0.079 (+3.0 sigma) |
| canonical | 1.035 | +0.109 +- 0.020 | +0.197 +- 0.015 | +0.088 (+3.5 sigma) |
| alt | free | +0.154 +- 0.048 | +0.075 +- 0.028 | -0.079 (-1.4 sigma) |
| alt | 1 | +0.127 +- 0.021 | +0.189 +- 0.016 | +0.061 (+2.3 sigma) |
| alt | 1.040 | +0.117 +- 0.020 | +0.186 +- 0.015 | +0.070 (+2.8 sigma) |

What this means for the registered gamma-hat. In the two samples the registered numbers rest on different things. At 250 pc
the fit's normalisation sits at 1, so the registered value (1.1375 / 1.1575) is close to its fixed-k value (Delta 0.12-0.13).
In the shell, the frozen fit spends a 6 % level excess on k and reports a low gamma-hat. The registered shell value 1.0525 /
1.0450 is therefore the contrast left after that excess is removed. It is not a reading that the shell's pairs move like
Newtonian ones. With the level kept in, the shell's deep pairs read about 0.19-0.20 above Newton, more than the 250 pc pairs.
Both readings sit on the same valley: gamma and k are anti-correlated (corr -0.86 to -0.88). Along the valley, d gamma / d k is
-2.2 to -2.3 at 250 pc and -1.8 in the shell. In the frozen fit, then, gamma-hat's uncertainty is mostly the normalisation's.
The order flip between estimators does not come from the 1 % class of choices; it comes from whether the 6 % shell level is
counted. Neither statistic separates a gravity effect from a level effect: what puts the shell 6 % high is not identified
here.

## The influence table (which pairs carry each statistic; z against 48 Newton skies; full table `est1_result.out` [2])

| statistic | carried by (leave-one-out |z| >= 3, or nearest) | not carried by |
|---|---|---|
| gamma-hat, 250 pc | middle brightness third B_1 (I +0.090, z +3.4 canonical; +0.071, z +2.3 alt); separation 5-7 kAU alt (z +3.6) | no acceleration bin, no mass third |
| gamma-hat, shell | B_1 (I +0.064, z +2.8; +0.054, z +2.5) | no separation, acceleration or mass group at z >= 3 |
| r_b, 250 pc | mass thirds (heavy M_0 z +3.8 lowers it, light M_2 z -4.7 raises it); bright B_0 z -4.1 | every separation bin within 2.3 sigma |
| r_b, shell | faint B_2 z +5.3; M_0 +3.8 / M_2 -3.2; highest-acceleration bin z -3.2 | every separation bin within 2.1 sigma |

The 1 % responses: gamma-hat +0.009 to +0.012 per deep acceleration bin and -0.007 to -0.015 per anchor bin; r_b +0.001 to
+0.005 for any group, roughly in proportion to its share. (TW-M shows this z screen misses a real carrier about a third of the
time at 250 pc.)

## Transfer function (mean over paired skies; 250 pc / shell; canonical, alt within 0.02 except TP6)

| planted input | gamma-hat (frozen fit) | gamma-hat (k = 1) | r_b excess | the fit's normalisation |
|---|---|---|---|---|
| uniform x 1.04 | +0.001 / +0.002 | +0.077 / +0.083 | +0.040 / +0.040 | 1.040 / 1.045 |
| uniform x 1.08 | -0.005 / +0.000 | +0.151 / +0.164 | +0.080 / +0.079 | 1.081 / 1.086 |
| slight boost TP6 (1.0725 / 1.0900) | +0.074 / +0.071 (alt +0.092 / +0.090) | +0.073 / +0.071 | +0.027 / +0.028 | 0.999 / 1.006 |
| velocity tail (5 % x 2) | -0.005 / +0.005 | +0.044 / +0.051 | +0.024 / +0.024 | 1.025 / 1.028 |
| companions (DR4TR1 central) | +0.045 / +0.104 | +0.195 / +0.385 | +0.092 / +0.171 | 1.072 / 1.129 |
| **data** | **+0.136 / +0.085** (alt +0.154 / +0.075) | **+0.120 / +0.198** | **+0.042 / +0.091** | 0.992 / 1.065 |

## Planted checks (32 skies per sample; z = (data - planted) / sigma; `est1_result.out` [6])

| planted | gamma 250 | gamma shell | r_b 250 | r_b shell | all four |
|---|---|---|---|---|---|
| canonical mix: TP6 x 0.7 + companions x 0.4 | +1.60 / +1.98 | -0.06 / -0.32 | -0.78 | **+2.25** | no / no |
| alt mix: 0.5 % + TP6 x 0.7 + companions x 0.3 | +1.40 / +1.68 | -0.00 / -0.31 | -0.79 | **+3.06** | no / no |
| companions alone x 0.5 (r_b-matched level) | **+2.38 / +2.73** | +1.58 / +1.35 | +0.17 | **+2.90** | no / no |

(canonical / alt where the footing matters.) The straight-line sums said both mixes reproduce all four. Planted directly they
do not, because companions respond less than linearly in r_b (shell: planted 0.4 gives +0.075, the line said +0.088). **The
number no planted input reaches is the shell's r_b** (+0.091 +- 0.007): the mixes fall short by 0.016-0.022. Companions alone
also miss **the 250 pc gamma-hat** by +0.111 / +0.131 (2.4 / 2.7 sigma; companions give +0.025 there). The 250 pc
gamma-hat is otherwise reached only because its error (0.046) is large. Read beside the influence table, that number is carried by the
middle brightness third, which no planted input singles out.

## Twins and checks

- K1 PASS (after D-EST1-01). K2 (this lane's bootstrap seed against DR4BF1) FAIL in 3 of 4: the seed alone moves the shell's
  gamma-hat by up to 0.0075 (8-seed spread 1.0450-1.0525 canonical); information, not a gate.
- TW-U: r_b takes a planted uniform scale whole (PASS); **gamma-hat absorbs it into the normalisation** (+0.001 / -0.005),
  and gamma-hat at k = 1 doubles it (about +0.077 per 4 %).
- TW-B: TP6 recovered by gamma-hat (+0.074 / +0.071 canonical against 0.0725; +0.092 / +0.090 alt against 0.0900) and seen by
  r_b (+0.027 to +0.034): PASS both footings.
- TW-M: **FAIL** (250 pc 0.62 / 0.67 / 0.79; shell 0.79 / 0.96 / 0.96 for gamma canonical / alt / r_b, against 0.80).
- Second path: the frozen pipeline's command line, wrapped (`est1_cli.py`), reproduced all 8 fixed-k refits within
  max(0.0025, sigma / 2): PASS. Its own E-free fits give the registered 1.1375 / 1.1575 and 1.0525 / 1.0450, with the fit's
  normalisation 0.993 / 0.987 and 1.067 / 1.069.

## Caveats (all)

- The four data numbers are on the registered catalogues (7,416 / 13,111 pairs). DR4UX1's mid-pool r_b (+0.055 / +0.107) is
  on broader samples; the ordering is the same.
- The shell's E-free numbers here use this lane's bootstrap seed (1.0600 / 1.0500); the registered 1.0525 / 1.0450 come from
  the CLI stream. The difference is a quarter sigma.
- Companion responses come from DR4TR1's PROVISIONAL population and H4 detector model, and they are not linear in the fraction.
  The straight-line mix search is only a screen; the planted rows are the check.
- The mix amplitudes were chosen on the same data they are checked against; the planted check tests linearity, not
  independent prediction.
- The k = k_common Newton references are 0.92-0.94, so "Delta" at a fixed k removes the estimator's offset at that k; raw
  values are printed in `est1_result.out` [1].
- 48 Newton skies (32 for companions and plantings, 24 for TW-M). Statistical errors only.
- The lane was stopped once by the coordinator and resumed with the same seeds (D-EST1-02, 03).

## Files

`FROZEN_CRITERIA.md`, `DEPARTURES.md`, `est1_common.py`, `est1_data.py` (stage A: `est1_data_A.out/.json`), `est1_mocks.py`,
`est1_result.py` (`est1_result_prelim.out/.json` before the plantings, `est1_result.out/.json` final), `est1_mix.json`,
`est1_cli.py` (second path). Skies, CSV copies and CLI logs are in session scratch, not in git.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
