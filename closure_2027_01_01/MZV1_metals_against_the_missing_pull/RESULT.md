# MZV1 result: FCR1'S SIDE on both tests and both footings, FRAGILE. Dwarfs that turn too slowly for the law hold less oxygen for their gas than those on the law, against what the gas shares alone would give

**In plain words.** The theory has two readings of why some dwarfs turn too slowly, and they disagree about metals:
- **FCR1:** the slow ones took in late, unenriched gas that brought no charge, which lowers their effective yield.
- **FXS1:** the lit ones lost most of what fell in, and lost metals with it, which lowers the lit ones' yield instead.

In 63 nearby dwarfs with a published oxygen, the slow ones have the lower yield, by 0.24 dex (2.8 errors) on both footings. The gas shares alone, with the oxygen shuffled among the bodies, lean the other way (median rho -0.14). The measured rho (+0.22) is beyond every one of 2,000 shuffles. With direct (Te) abundances only, the sign is stronger (rho +0.44). **FRAGILE:** the signal comes mostly from the contrast between McQuinn's slow faint rotators and SPARC's lit dwarfs. Within either sample alone it is not significant, and with McQuinn's bodies left out there are only 3 slow bodies, too few.

| | T1: rho(missing pull, log y_eff) | T2: gap, slow - lit | words |
|---|---|---|---|
| alt | +0.218 (n 63), p = 0.043 | -0.237 +- 0.083 (17 slow, 46 lit) | **FCR1'S SIDE, FRAGILE; FCR1'S SIDE, FRAGILE** |
| canonical | +0.222, p = 0.040 | -0.235 +- 0.087 (16 slow, 47 lit) | **FCR1'S SIDE, FRAGILE; FCR1'S SIDE, FRAGILE** |

## Rows

| row (alt; canonical the same words) | n | rho | T1 | T2 gap |
|---|---|---|---|---|
| direct (Te) only | 34 | +0.437 | FCR1'S SIDE | -0.204 +- 0.082, FCR1'S SIDE |
| M/L 0.35 | 63 | +0.182 | **NO SIDE** | -0.236, FCR1'S SIDE |
| M/L 0.65 | 60 | +0.243 | FCR1'S SIDE | -0.222, FCR1'S SIDE |
| diffuse galaxies left out | 61 | +0.251 | FCR1'S SIDE | -0.267, FCR1'S SIDE |
| McQuinn's bodies left out | 46 | -0.181 | **NO SIDE** | **CANNOT TELL** (3 slow) |
| M_b < 1e9 Msun | 29 | +0.492 | FCR1'S SIDE | -0.333 +- 0.111, FCR1'S SIDE |

- **Shown only (no vote):**
  - The shuffled-oxygen null (departure 1): median rho -0.144, middle 90 per cent -0.30 to +0.02; none of 2,000 shuffles reaches +0.218.
  - The plain oxygen residual at a fixed star mass does not differ: slow minus lit +0.011 dex, rho +0.008. So the signal is in oxygen **for the gas share**. At the same star mass the slow bodies carry about the same oxygen concentration, but they have less gas than the lit ones, so a closed box would have made them richer.
- **After the fact (no vote), each sample alone:**
  - McQuinn's 17: rho +0.19 (direct only +0.29), gap -0.12 +- 0.24.
  - SPARC's 44: rho -0.15 (direct only +0.09), with only 2 slow bodies.
  - Neither is significant alone. The pooled signal is largely the contrast between the two samples, so a difference in how the two samples were measured (distances, stellar masses, the radius of the speed) could carry it.

## What it means

- **Of the two readings, the metals side with FCR1.** FXS1's reading, in which lit discs lost what fell in along with its metals, predicts the opposite sign, and the data reject that sign at p < 0.05 in the pooled sample and at any level against the shuffled null. This is the first measured marker that tells the two readings apart.
- **It is not yet FCR1's marker for single bodies.** The slow and lit bodies overlap. It holds as a trend over 63 bodies, not as a sorter, and it rests on McQuinn's sample.
- **Ordinary halos:**
  - They gave FXS1's sign here. At a fixed ordinary mass, a galaxy that lost more sits in a heavier halo and turns faster.
  - They could also give this sign, through late unenriched inflow, if late-forming dwarfs sit in lighter halos. So this does not beat ordinary halos; it picks between this theory's two readings.
- **Edmunds (1990):** outflow also lowers the effective yield. So the data could equally mean that the slow bodies lost enriched gas. That would be a third reading, in which slow bodies lost gas and kept no charge for it. Neither page has it.

## Checks and sabotage

- K1 (121 SPARC discs before the mass cut) and K2 (a closed box gives its yield back to 1e-12) pass.
- X1 (log y_eff set to the missing pull plus scatter) reads FCR1'S SIDE, rho +0.76. X2 (the opposite) reads FXS1'S SIDE, rho -0.76. Both bite, on both footings.
- The Lean file builds with no sorry: the closed box's yield, and that a lower yield at the same gas share means less oxygen.

## Departures

Four, all written before the run that counts: (1) the shuffled null added after a trial on made-up numbers; (2) bodies in two samples; (3) the direct-value rule mended, since "Te scale" in a strong-line note would have counted as direct; (4) how the oxygen list was built. The doubts each gatherer named (Sextans B 7.53 or 7.84, DDO 53 7.82 or 7.52, UGC 4278 7.69 or 8.1 to 8.4, MPA-JHU values running high) are in `mzv1_oxygen.csv` and were not acted on. A lane that wants them settled can rerun with its own choices.

## Files

FROZEN_CRITERIA.md (committed alone first), mzv1.py (committed before it read real oxygen), mzv1_oxygen.csv with mzv1_oxygen_A.csv and mzv1_oxygen_B.csv (every value with its reference and method), mzv1.out, mzv1_X1.out, mzv1_X2.out, DEPARTURES.md, MZV1.lean, build.sh, build.out (empty: no error).

Not blind: the diffuse galaxies' results were known. At rest. One program. Mixed abundance scales; the direct-only row stands for that.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
