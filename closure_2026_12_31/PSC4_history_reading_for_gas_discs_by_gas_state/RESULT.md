# PSC4 result: the gas lanes' history reading, read again with shares set by each disc's gas

**A reading after the fact. Both gas lanes were read and graded first, and so were the stars (PSC3). PSC1's Virgo-only row had already shown the trend that leads this reading.** Frozen page: [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md), committed alone (cca8582b74). The program and the steps before the reading followed in 1c251eaf55.

**In one sentence:** with the shares set by each disc's own hydrogen, the gas lanes **can no longer rule out** the reading "the cold field is stripped with time since infall". The word is CANNOT TELL on both footings, and no row of the data changes it. But the new word is weak: its error is four times the old one, and it hangs on where the cut in hydrogen is put. A check made after the reading, with no vote, points the other way: the discs most stripped of gas are not slower at all.

## 1. How much of the old RULED OUT came from the shares (Part A, scale.out)

- **The arithmetic.** If every share were k times the PLAIN shares, b3 and its error would be divided by k; known answer K1 checks this, PASS. PSC1 keeps RULED OUT on the trend only for k over 0.44 / 0.40, and on its mean part only for k over 0.82 / 0.79. PSC2 keeps RULED OUT for k over 0.43 / 0.41 (table on the page).
- **Smaller shares alone do not close the gap.** Shared out evenly, a share smaller than PLAIN does not free the gas lanes unless it is under about 0.4 of PLAIN. At the stars' own scale (0.6 to 0.7 of PLAIN), PSC2 would still rule the reading out.
- **What the gas does instead (count.out).** It gives a share that differs from disc to disc. PSC1's 484 discs were found by a radio survey that sees only gas-rich discs at the other clusters' distances. **Against far ALFALFA discs of the same star mass and distance, only 35 are short of hydrogen by 0.4 dex or more: 34 in Virgo and 1 among the 395 discs of the other clusters.**
- **So the old RULED OUT came from the shares.** The published placement of gas-normal discs (Yoon and others 2017) puts all but one of 20 before the middle. The forecast PSC1 ruled out gave 0.6 of the full loss to the 28 gas-normal discs with Pi under 0.1, and those discs should have had none.

## 2. The re-read (Part B; read.out, grade.out)

| | canonical | alt |
|---|---|---|
| Question 1: b3 of reading 3 for gas discs (forecast 1) | +0.38 +- 0.44, **CANNOT TELL** | +0.33 +- 0.41, **CANNOT TELL** |
| rows (other width, Virgo only, within 2 r200, 50 nearest) | none changes it | none changes it |
| Question 2: the split, d = b_short - b_field level (forecast 1; PSC1's reading 0) | +0.34 +- 0.44 (b_n +0.11, b_s +0.45), **CANNOT TELL** | +0.30 +- 0.41, **CANNOT TELL**, FRAGILE: the other width gives HARD PRESSED |
| PSC1's forecast for every disc, read this new way | +0.12 +- 0.12, RULED OUT | +0.11 +- 0.11, RULED OUT |

- **Known answers and the mutation.** K2: PSC1's reading done again here its own way gives its b3 and S to 1e-6, PASS. K1, K3, K4, K4b and K4s were passed before the reading. **The mutation bites:** putting the forecast into the real shortfalls moves b3 and d by +1.00.
- **The cut decides more than the page's rows do.** The forms printed beside are not votes.
  - Short from **0.3 dex**: b3 -0.01 +- 0.35 (HARD PRESSED, canonical) and -0.02 +- 0.33 (RULED OUT, alt).
  - Short from **0.6 dex**: b3 -0.99 +- 0.58 and -0.94 +- 0.54, RULED OUT on both footings.
  - A share of 0.05 for gas-normal discs, or KIND shares for the short ones: CANNOT TELL.
  - **CANNOT TELL holds at the frozen cut of 0.4 and not on either side of it.** The nine discs between 0.4 and 0.6 carry it.
- **Power, said beforehand.** If the reading were true, 243 of 300 made-up samples would say CANNOT TELL. This lane could not have seen it. It could only say whether the old RULED OUT survives once the shares fit the discs, and at the frozen cut it does not.
- **The stars against the gas.** b3 +0.38 +- 0.44 sits 0.6 combined errors from the stars' +0.67 +- 0.22, so the gap is no longer significant. **It closes because the gas re-read has lost its power, not because the gas now agrees.**

## 3. Checked after the reading, no vote (check_after.py, check_after.out)

1. **The discs most stripped of gas are not slower.** Yoon and others place every disc cut back this far (deficiency 0.6 or more; 26 discs, all in Virgo) past the middle, whatever its Pi.
   - Their middle shortfall less the made-up samples is **+0.046 +- 0.033** (alt +0.046).
   - The history reading as PSC1 wrote it gives a disc that has passed the full loss, **-0.21** (alt -0.23). The gap is 6.5 to 7 errors with PSC1's common 0.022 added, and still about 6 after PSC3's way-of-reading bias of +0.019 is taken off.
2. **Within Virgo, gas-poor and gas-normal discs run at the same speed against the law.** The 55 gas-normal Virgo discs sit at +0.047 +- 0.018 and the 26 most stripped at +0.046 +- 0.033. The rank correlation of shortfall with deficiency in Virgo is +0.15 +- 0.11, the wrong sign for the reading.
3. **Virgo's trend with Pi is not carried by gas loss.** The trend that PSC1's Virgo row saw shows in gas-normal discs too: b_n +0.96 +- 0.37, b_s +1.90 +- 0.54. Reading 3 for gas discs wants 0 and 1. Virgo's discs as a whole sit about +0.05 above their far likes, which is more like a distance or selection effect in Virgo than a history.

**What this says, plainly.** If a disc that has passed the middle once lost its whole cold field, the Virgo discs most stripped of gas would be about 0.2 dex slow, and they are not. **So the history reading survives only if stripping of the cold field is much slower than stripping of the gas.** That is possible: tides take orbits, while ram pressure takes one passage. It is the same escape that ordinary halos have, so no point goes to either footing.

## What changes on the record

- PSC1's and PSC2's reading 3 stays **RULED OUT with the same shares for every disc**. Read with shares set by gas state, the word is **CANNOT TELL** (weak, and hanging on the 0.4 cut), labelled after the fact.
- PSC3's note that the gas lanes' RULED OUT "may lean on how they were picked" is borne out: their discs are almost all gas-normal.
- The after-the-fact check (no vote) says **a cold field lost within one passage is not seen in the discs that have lost their gas**.

## Faults and changes, in order

- **Before the page.** PSC1's own way of comparing each disc failed K4 for this forecast (b3 -0.275, with an error of 0.44, when nothing was put in). So each disc is read against its 25 likest after one field relation, as in PSC3. The mean test was dropped because the forecast's middle inside 1 r200 is 0 and K4b shows this way biases the mean by +0.019. Both are on the page.
- **At the reading.** The program stopped at the sixth form of the forecast, "every disc PLAIN". Its split had an empty column, because no disc is at the field's level with a cut of -99. It was fixed to cut the split at 0.4 for that form, since the split is defined by the cut alone, and the reading was run again. The five rows printed before the stop are byte-identical. The fix touches only the split beside that one form.
- The row "other clusters only" was left out before the page, because it holds one short disc.

Information only. It adopts nothing and moves no gate word. kappa = 1/2; 5.41 and L* are FITTED. The footings were graded apart and never pooled.
