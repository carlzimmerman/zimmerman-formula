# PSC4: the history reading of the gas lanes, read again with shares set by each disc's gas

**This is a reading after the fact.** PSC1 (ALFALFA discs) and PSC2 (optical discs in Abell clusters) are read, graded and pushed. Both ruled out reading 3, "the cold field is stripped with time since infall". PSC3 (MaNGA stars) then gave CANNOT TELL by a hair for the same reading, with b3 +0.67 +- 0.22, which is 2.2 to 2.6 combined errors above the gas lanes. One thing can explain that gap: a disc that still holds its gas has mostly not yet passed the middle of its cluster. If so, the shares PSC1 and PSC2 used, the same for every disc, were wrong for gas discs. This lane asks how much of the gas lanes' RULED OUT came from those shares.

Committed alone, before any disc's width in a cluster is read with a gas state. The program and the steps that come before the reading (scale, count, forecast, power) are committed next, also before the reading. Information only. It adopts nothing and moves no gate word. The canonical and alt footings are graded apart and never pooled.

## What is already known (not blind)

- PSC1 as read: b3 +0.105 +- 0.110 (canonical) and +0.091 +- 0.104 (alt), RULED OUT. PSC2: b3 -0.023 +- 0.150 and -0.014 +- 0.140, RULED OUT. PSC3: b3 +0.67 +- 0.22 and +0.57 +- 0.20.
- **PSC1's Virgo-only row** used PLAIN shares for every disc and gave b3 **+1.35 +- 0.30** (canonical) and **+1.24 +- 0.29** (alt). Both were HARD PRESSED because the mean fell short of the forecast. The other clusters alone gave -0.08 +- 0.11. PSC1's middle shortfalls by Pi are -0.006, -0.012 and -0.005. This matters because 34 of the 35 discs that are short of hydrogen are in Virgo (see count.out). So the main question below is led by discs whose trend under PLAIN shares was already seen. **A SEEN from the main question would not be new evidence by itself.**
- **Not seen:** any disc's shortfall split by its gas state. The gas state is set from hydrogen mass, star mass and distance only. PSC1's files of shortfalls per disc have not been joined to it.

## Part A: what the old words need from the shares (arithmetic, done; scale.out)

The fit is linear in the forecast. So if every share were k times PSC1's PLAIN shares (0.6, 0.3, 0.1 for Pi under 0.1, 0.1 to 0.4, over 0.4), b3 and its error both become b3 / k and error / k, and the forecast of the mean becomes k times itself. Known answer K1 checks this by fitting the saved galaxies of both lanes again with the forecast halved and quartered: the ratio is 1.000000, PASS.

| lane, footing | b3 as read | trend out (RULED OUT part) for k over | mean out for k over | word for k = 1 / 0.82 / 0.7 / 0.5 (KIND) / 0.44 / 0.4 / 0.3 / 0.25 |
|---|---|---|---|---|
| PSC1 canonical | +0.105 +- 0.110 | 0.436 | 0.825 | RULED OUT / HARD PRESSED / HP / HP / HP / CANNOT TELL / CT / CT |
| PSC1 alt | +0.091 +- 0.104 | 0.403 | 0.788 | RULED OUT / RULED OUT / HP / HP / HP / CT / CT / CT |
| PSC2 canonical | -0.023 +- 0.150 | 0.427 | (no mean test) | RULED OUT down to k 0.44; HARD PRESSED 0.40 to 0.30; CANNOT TELL at 0.25 |
| PSC2 alt | -0.014 +- 0.140 | 0.405 | (no mean test) | the same |

HP stands for HARD PRESSED and CT for CANNOT TELL. PSC1's RULED OUT needs both parts, the trend and the mean; its HARD PRESSED needs either one. PSC2's lines use the trend alone.

**Read plainly:**

- Shared out evenly, the gas lanes keep RULED OUT on the trend as long as the true shares are more than about 0.4 of PSC1's PLAIN ones.
- PSC1's mean part holds only above about 0.8.
- At the scale the stars prefer (b3 0.57 to 0.67 of PLAIN), PSC1 would be HARD PRESSED and PSC2 still RULED OUT.
- **So a share that is only smaller does not close the gap between stars and gas. What could close it is a share that differs from disc to disc.** That is Part B.

## Part B: shares set by each disc's own gas

**Basis (published; no share by Pi for gas discs is published anywhere we found):**

- Yoon and others 2017 (VIVA, 48 Virgo spirals in phase space):
  - Discs with no stripping (13, hydrogen deficiency 0.13 in the middle) and early stripping (7, deficiency 0.02) sit almost all before or near their first passage. One of those 20 is an exception.
  - Discs in active stripping (10, deficiency 0.76) are half near first passage and half past it.
  - Severely cut-back discs (10, deficiency 1.50) are all past it.
  - No disc with normal hydrogen was found past the middle.
- Jaffé and others 2015 (A963): no hydrogen is detected in the core; the cold gas goes within one passage.
- Rhee and others 2017 give phase-space regions, with no shares by gas.

**The rule (frozen):**

- **Reference discs:** the 13,309 ALFALFA discs of the Virgo lane's table that are farther than 4 r200 from every listed cluster (within 3 velocity spreads), outside Virgo's own region, farther than 5 Mpc, at any distance. They were found with the same radio survey and the same flux limit as the cluster discs.
- **Deficiency of a disc:** the middle log(M_HI / M_star) of the 30 reference discs nearest to it in star mass (scaled by 0.15 dex) and distance (0.05 dex), less the disc's own. Matching on distance keeps the flux limit the same on both sides.
- **Short of hydrogen:** deficiency 0.4 dex or more. Such a disc may have passed the middle and keeps PSC1's PLAIN shares by Pi.
- **At the field's level:** every other disc. It has not passed the middle, and its share is **0**.
- So the forecast is P3_gas = [short] x share_PLAIN(Pi) x L, where L is the full loss, as in PSC1.

**Count (done, count.out; no width read):**

- K3: the reference discs read against their own 30 nearest have a middle deficiency of -0.005 and a spread of 0.19. 3.8 per cent of them are short by 0.4 by chance. PASS (line: middle within 0.05 of 0).
- PSC1's 484 discs: 35 are short by 0.4 or more. **34 of them are in Virgo** (89 discs there, middle deficiency +0.26), and **1 is among the 395 discs of the other clusters** (middle -0.04).
- By distance: 12 per cent short under 100 Mpc, 0 per cent beyond.
- ALFALFA sees only gas-rich discs at the distances of the other clusters. **The gas lanes are built almost wholly of discs that still hold their gas.**
- By Pi: 4 of 32, 11 of 81 and 20 of 371 discs are short. By radius: 22, 6 and 0 per cent short inside 1, 1 to 2 and 2 to 3 r200.

**PSC2 gets Part A only.** Only 52 of its 140 galaxies lie in ALFALFA's sky, and 20 of those are detected in hydrogen. At 100 Mpc a non-detection is not a measured deficiency. This is printed beside, in count.out, and has no vote.

## Method (PSC1's, except how each disc is compared)

- Clusters, places, Pi, reading 2's forecast, far discs, widths and the guard are PSC1's, imported from its program.
- Before the page, PSC1's own comparison (the median of 150 like far discs) **failed known answer K4 for this forecast.** With nothing put in it gave b3 -0.275, with an error of 0.44, because the forecast sits in a few Virgo discs of low hydrogen.
- So, as in PSC3, each disc is read as its miss less one robust field relation of the far discs (stars, hydrogen, tilt, their squares and the stars-hydrogen product), less the mean of the same for its 25 likest far discs (PSC1's likeness). Made-up samples put one of the 25 likest in each disc's place and read it against the other 24.
- Known answer K4b puts in the 26th to 50th likest and reads them against the 25 likest. Both tries are printed in power.out.
- **The mean test is dropped; the trend alone votes, with PSC2's lines.** The forecast's middle inside 1 r200 is 0, because most discs there are at the field's level. K4b also shows that this way of reading biases the mean by +0.019, twice its error.

## The two questions and their words (each footing apart)

**Question 1, the main vote.** Fit y = c + b2 P2 + b3 P3_gas, where P2 is PSC1's main reading 2. Reading 3 for gas discs forecasts b3 = 1.

**Question 2, the split (not seen in any form).** Cut PSC1's PLAIN forecast in two: one column for the discs at the field's level, one for the discs short of hydrogen. Fit y = c + b2 P2 + b_n P3_normal + b_s P3_short and read d = b_s - b_n.

- Reading 3 for gas discs forecasts d = +1: only gas-poor discs lose.
- PSC1's reading, the same shares for every disc, forecasts d = 0.
- Neither Virgo's seen trend nor PSC1's other rows tell which discs carry it.

**Words, for b3 in question 1 and for d in question 2, with error s from the made-up samples:**

- RULED OUT: b + 3s < 1.
- HARD PRESSED: b + 2s < 1.
- SEEN: b - 3s > 0 and |b - 1| < 2s.
- A LOSS, NOT AS FORECAST: b - 3s > 0 otherwise.
- CANNOT TELL: anything else.

**FRAGILE** if any row changes the word. The rows are:

- the other width (W20);
- Virgo only;
- within 2 r200;
- the reference taken from the 50 nearest.

The forms of the forecast are printed beside and do not decide fragility:

- short from 0.3;
- short from 0.6;
- share 0.05 for discs at the field's level (question 1);
- KIND shares for short discs;
- every disc PLAIN, which is PSC1's forecast read this new way.

A row with only other clusters is not read, because it holds one short disc.

## Known answers and the mutation

- K1 (scale, PASS).
- K2: PSC1's reading done again here its own way must give its b3 and S to within 1e-6 (checked at the reading).
- K3 (PASS).
- K4: nothing put in gives b3 -0.021; the forecast put in gives +0.898 / +0.904. PASS (line: within 0.3 errors of 0 and of 1).
- K4b: b3 +0.074 / +0.068, PASS (line: within 0.5 errors of 0).
- K4s for the split: nothing put in gives d -0.027; reading 3 for gas discs gives +0.892 / +0.898; PSC1's forecast for every disc gives -0.064 / -0.061. PASS.
- **Mutation:** put reading 3 for gas discs into the real shortfalls. b3 and d must each move by +0.70 or more, or the reading does not count.

## Power, said beforehand (power.out)

- **Errors:** b3 0.44 / 0.41, against 0.12 when PSC1's forecast is read this way for every disc. d 0.44 / 0.41. The forecast lives in 35 discs.
- **If the law is kept** (canonical; alt alike):
  - question 1 gives RULED OUT 73, HARD PRESSED 125, CANNOT TELL 100 and SEEN 2 of 300;
  - question 2 gives RULED OUT 74, HARD PRESSED 115, CANNOT TELL 109 and SEEN 2.
- **If reading 3 for gas discs is true:**
  - question 1 gives CANNOT TELL 243, SEEN 43, HARD PRESSED 7 and A LOSS, NOT AS FORECAST 7;
  - question 2 gives CANNOT TELL 244 and SEEN 41.
- **The likeliest word for both questions is CANNOT TELL, whichever reading is true.** This lane cannot rule reading 3 in for gas discs. It can only say whether the old RULED OUT still holds once the shares fit the discs.

## What the words mean for the record

PSC4 does not replace PSC1's or PSC2's words. It stands beside them, labelled after the fact.

- If question 1 is not RULED OUT, the record's line for reading 3 in the gas lanes reads: "RULED OUT with the same shares for every disc; with shares set by gas state, [word]".
- If question 1 is RULED OUT, the gas lanes' RULED OUT stands even for the discs the reading is about.
- Question 2 says whether the Virgo discs' loss goes with lost gas, as the history reading needs, or with nothing the gas shows.

No point goes to either footing over ordinary halos: a halo stripped with time since infall gives the same pattern (PSC3's page says so too).
