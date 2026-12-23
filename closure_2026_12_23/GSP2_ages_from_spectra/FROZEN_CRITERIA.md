# GSP2 frozen criteria: is gas share a passenger of a disc's age? Ages from spectra in place of colour

Written 2026-12-23, committed alone, before any program of this lane, before any spectral age was fetched for these discs or set beside a speed. TEST lane, opened on Carl's decision.
**Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Canonical (a0 = 9.36e-11) and alt (1.13e-10 m/s^2) are never pooled. What is tested is the law acting on ordinary matter ALONE.

## 1. The question, and why colour could not answer it

GSH1: of two discs with equal ordinary mass the gas-rich one turns slower than the law allows. GSP1, after the fact: beside star size and colour most of that goes away, so gas share looks like a passenger of a disc's history. But colour is tangled with the thing it is tested against. The star masses are made from it, and dust reddens tilted discs. If red stars are heavier than assumed, colour would seem to matter with no history behind it.

The break at 4000 Angstrom (Dn4000) in a spectrum grows as stars age, and dust hardly moves it. Two questions:
1. Beside age from spectra, does the gas-share trend go away as it did beside colour?
2. With colour ALSO in the fit, does age still matter? Colour then soaks up every star-mass error that goes with colour. What is left cannot come from there.

## 2. Known before writing (not blind to)

- GSP1, canonical, FASHI: gas share alone -0.064, beside star size -0.055, beside star size and colour -0.024; colour's own slope +0.188 +- 0.013 dex per mag. ALFALFA -0.071, -0.064, -0.033. With 0.8 more colour slope in the star masses the colour effect falls to +0.074; about 1.5 more removes it.
- SHD1: in Simba, ages play no part in the speeds beyond star mass.
- The day's overview (`ALL_LANES_2026-12-23.md`) left this test alone, because discs that keep or lose gas for ordinary reasons would show the same. That stays true, see section 9.
- To learn whether the server answers, its row count and one galaxy's two rows were read. About 80 of the discs were found to have DESI's Dn4000 on disk; it was counted, not looked at. **No Dn4000 has been set beside a gas share or a speed.**

## 3. Data

- **Discs:** GSH1's 8,523 of FASHI and DSC2's 3,525 of ALFALFA, as `gsh1.sample()` and `gsh1.sample(alfalfa=True)` give them, with their speeds, masses, rings and forecasts unchanged. The two samples share no disc. They are fitted apart.
- **Ages:** SDSS DR17, tables galSpecInfo and galSpecIndx (the MPA-JHU measurements): `d4000_n` and its error, `lick_hd_a` and its error, `sn_median`; redshift 0.003 to 0.09, `z_warning = 0`, `reliable = 1`, `d4000_n_err` between 0 and 0.1. 323,838 rows.
- **Match:** the fibre within 3 arcsec of the galaxy's optical centre (the Siena atlas for FASHI, the listed optical place for ALFALFA) and within 500 km/s of the hydrogen's velocity; the nearest fibre if several.
- **Kept:** Dn4000 from 0.8 to 2.5, error at most 0.05, `sn_median` at least 5; star size 0.3 to 40 kpc and a colour, as in GSP1.
- A sample with fewer than 800 discs left has no vote.

## 4. Measure

y = log10 speed less the law's forecast; x = gas share, s = log10 star half-light axis in kpc, d = Dn4000, c = g - r of the atlas (ALFALFA: SDSS g - i). Fit as in GSP1: robust (Huber at 1.5), an own level for each 0.25 dex of ordinary mass, one slope with mass inside the steps.

| name | what | columns in the fit |
|---|---|---|
| B0 | gas share alone | x |
| B1 | gas share beside size | x, s |
| B2 | gas share beside size and age | x, s, d |
| A | **age's own slope** | the same fit as B2 |
| A2 | **age's own slope with colour in the fit** | x, s, d, c |

**Share taken by age: T = (B1 - B2) / B1.** A fault in where zero lies for gas share moves B1 and B2 alike and largely drops out of their difference.

**False trends** are taken off every slope: 20 made-up samples in which the law is true, star masses wrong by 0.12 dex, gas masses by the listed error, speeds by 0.08 dex, Dn4000 by its listed error, all run through the same fit.

**Full error** of a slope: chance (200 redraws of the discs) and, in quadrature, the shifts from GSH1's own list (star scale and its drift, gas scale, distance, ring and its lean, layout leans, star-mass error 0.08 and 0.16 for 0.12, width slope, the rule's lean), and one new entry: **star masses that go with age at one colour**, 0.10 dex for each standard deviation of Dn4000 left at fixed ordinary mass and colour. That 0.10 is chosen, not measured.

## 5. Gate

If B0 on the discs with spectra is weaker than -0.03, or less than 3 chance errors from zero, that sample does not show the trend: **NO TREND HERE**, and it has no vote.

## 6. Words, for each sample and footing

**First word, is gas share a passenger of age?**

| word | when |
|---|---|
| **PASSENGER OF AGE** | A above zero by more than 3 full errors, T at least 0.5 in 97.5 per cent of the redraws, and B2 within 2 full errors of zero |
| **AGE TAKES A PART** | A above zero by more than 3 full errors, T at least 0.1 in 97.5 per cent of the redraws, and not the word above |
| **AGE DOES NOT CARRY IT** | A within 2 full errors of zero and T below 0.25 in 97.5 per cent of the redraws |
| **CANNOT TELL** | else |

**Second word, can star masses do it?** **AGE SPEAKS BEYOND STAR MASSES** if A2 is above zero by more than 3 full errors; **STAR MASSES COULD DO IT** if A2 is within 2; else **UNDECIDED**.

**Lane word, per footing.** Both samples alike: that word. PASSENGER and A PART: A PART. Either of these against DOES NOT CARRY IT: **CONTESTED**. Any other mix: CANNOT TELL. If one sample has no vote, the other's word stands and the page says so. Second word: both alike, else UNDECIDED.

**CONTESTED** also if A from measured rotation curves (GSH1 A2's 164 discs, speed at the last ring, those with a spectrum) differs from the voting samples' A by more than 3 joint errors. With fewer than 30 such discs this is not asked.

## 7. FRAGILE

The lane's first word is FRAGILE if any row gives another first word; the second word likewise.

r1 the H-delta index with its sign turned in place of Dn4000 (young stars make it large); r2 half-mass size of stars and gas (GSP1's) in place of star size; r3 the lean of the width rule not applied; r4 star masses with 0.4 dex per mag more colour slope; r5 the same with 0.8; r6 discs beyond 80 Mpc only (the fibre sees more of the disc); r7 ordinary mass above 10^10.25; r8 below it; r9 tilt 45 to 60 only (less dust); r10 fibre signal to noise at least 15; r11 FASHI: star masses from z light.

## 8. Controls, before any real speed is read with an age beside it

Made-up speeds on the real discs with their real sizes, colours and ages; 40 samples each, canonical.
1. **The law true:** every slope back within 0.01 of zero (A and A2 within 0.03) once false trends are off, on the average of the 40.
2. **Gas share drives,** -0.063: PASSENGER in none, DOES NOT CARRY IT in at least 34.
3. **Age drives,** with the slope that gives gas share alone -0.063, and Dn4000 blurred by its listed error and 0.05 more: PASSENGER or A PART in at least 36, DOES NOT CARRY IT in none. How often PASSENGER is printed.
4. **Red stars heavier, the law true:** true star masses with 1.5 dex per mag more colour slope. The second word must not be BEYOND in at least 38.
5. **MUTATE:** ages shuffled among discs of like ordinary mass. A must fall within 3 chance errors of zero. The program exits 1.

If 2, 3 or 4 fails in a sample, the word it guards may not be given for that sample: CANNOT TELL (2, 3) or UNDECIDED (4).
**Printed, no word:** Dn4000 of SDSS against DESI's for the discs that have both (how repeatable a fibre age is); the same slopes with halos in place of the law (counted, Moster, lensing, Simba).

## 9. What each ending means, fixed now

- **PASSENGER OF AGE:** the trend GSH1 found belongs to a disc's history, not to what its matter is made of. **This does not mend the law on ordinary matter alone.** It expects no trend with age either. Its miss keeps its size and changes its name: it has nowhere to keep a history.
- **AGE TAKES A PART:** history is one cause; the rest stays open. A fibre sees the middle of a disc, so its age is a blurred stand-in for the disc's, and a blurred stand-in always takes away too little.
- **AGE DOES NOT CARRY IT:** GSP1's lead rested on colour, and colour is then more likely to stand for star masses or dust than for age. For the same reason of the fibre this does not prove that gas share itself is the cause.
- **STAR MASSES COULD DO IT:** GSP1's colour effect may not be quoted as a sign of history.
- **No ending favours the law over halos, halos over the law, or form B over ordinary halos.** Old halos are denser, and a cold component can hold a history as well.

## 10. Known weak spots

The width rule was never calibrated against age. An old middle often means a bulge, a peaked rotation curve and so a wide line, which looks like a fast disc. Only the measured curves are free of this. Dn4000 also rises with heavy elements. SDSS took spectra of the brighter galaxies.

## 11. Second program, blind

Another agent, from this page and the data files alone: own match, own fit, own controls; it does not read this lane's programs, results or commits. It is not blind to GSP1. The words count if both agree; if not, the milder stands (nearer CANNOT TELL, or UNDECIDED).

## 12. Odds, written first

First word: PASSENGER 0.15, A PART 0.50, DOES NOT CARRY IT 0.10, CANNOT TELL or CONTESTED 0.25. Second word: BEYOND 0.40, STAR MASSES 0.35, UNDECIDED 0.25.
