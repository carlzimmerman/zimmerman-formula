# EQP1 frozen criteria: rings of different discs at equal ordinary pull

2026-12-24. TEST lane, idea 514 of [galaxy_spin_1000](../../galaxy_spin_1000/README.md). Written and committed before the gas number at equal pull is read by this program. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt footings are read apart, never pooled.

## Question
Gas-rich discs turn slower than the law says, at their edges. Their edges also lie at weaker ordinary pull (correlation -0.63 and -0.65). So is it the gas, or is the law's curve simply wrong at weak pull, with gas as a bystander? Compare rings of different discs **at the same ordinary pull**. If the trend goes away there, some other curve in pull would mend it. If it stays, no law that turns ordinary pull into whole pull ring by ring can.

## What was known before (this is not a blind test)
- GSH1 A2 fitted a free curve to one edge and one inside value per disc, after the fact: -0.041 +- 0.011 was left of about -0.056 (edge less inside). **So the likely answer, "it does not go away", was already in the record.** New here: every ring, the full error pattern, lines from made-up skies, pull against place in the disc.
- These are the discs the trend was found in. This can say what the trend goes with. It cannot confirm the trend.
- Before these rules I looked at how rings spread over pull and gas share (no speeds). From the real speeds the plan took two numbers only: how much discs differ in slope with pull (0.068) and how much they wiggle (0.014). The gas number was fitted along with them and not shown.

## Data
The 119 SPARC and 164 fresh discs (132 Apertif, 32 WALLABY) of GSH1, as ULM1 used them: 3,705 rings. Rings beyond one disc length, ordinary pull between 0.01 and 4 a0, averaged per disc in steps of 0.2 dex in pull; discs with at least two steps: 276, 1,184 steps.

## Reading
miss = log speed seen less the law's = own free level of the disc + f(pull) + mass term x pull + **c** x gas share x (- log pull)
- gas share = log(gas over stars) less its middle value at that mass; f = one free curve for all discs (7 numbers).
- The free level takes out tilt and most of the distance error. Errors of star mass, gas mass, distance, ring speeds, own slope and own wiggle are in the error pattern. A disc far off counts less.
- **usual reading**: the same with f = 0 (the law's curve taken as exact). **by place**: ring radius over last ring in place of - log pull. **better**: misfit by place less misfit by pull.

## Lines, from 240 made-up skies for each truth (`eqp1_rules.out`)
Truths, each tuned to give the usual reading known for these discs: PULL (one curve for all, falling below the law under a tenth of a0), GASPULL (gas-rich discs fall as pull falls), GASPLACE (gas-rich discs fall towards the edge), MIX (half and half), NONE.

| word | canonical | alt | how often right |
|---|---|---|---|
| NO TREND TO EXPLAIN | usual reading above -0.037 | above -0.043 | 98 % |
| **GOES AWAY** | c at or above -0.044 | -0.044 | 98 % / 97 % |
| **STAYS** | c at or below -0.062 | -0.063 | 98 % |
| **PARTLY** | between | between | MIX: 43 % |

- STAYS means: a law of pull alone does not do it. It does **not** mean pull plays no part (a third of MIX skies read STAYS).
- Second word: FOLLOWS THE PULL, FOLLOWS THE PLACE, or CANNOT TELL PULL FROM PLACE, by `better` against the lines in `eqp1_rules.out` (canonical: above -6.6 pull, below -5.9 place; both true gives CANNOT TELL).
- FRAGILE if the two footings differ or if any row changes the first word. Rows, each with its own lines: SPARC alone, fresh alone, last ring left out, beyond two disc lengths, above 10^9.5, SPARC tilt 45 to 80, SPARC distance error under 15 per cent.
- Error of c by redrawing discs, 1,000 times. The share the curve takes, 1 - c over the usual reading, is given with its 68 per cent range and has no vote.

## Said beforehand
- STAYS does not say why. Gas share could still stand for something else (age, birth spin, star masses read wrong).
- Star masses that are wrong in step with gas share move pull and gas share together and are only covered as chance errors here.
- One program, no blind repeat.

EQP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
