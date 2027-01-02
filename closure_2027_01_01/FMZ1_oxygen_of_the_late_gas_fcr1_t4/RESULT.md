# FMZ1 result: FCR1's sealed test T4. CANNOT TELL (three galaxies measured, five needed), not fragile

2 January 2027. [Page](FROZEN_CRITERIA.md) (committed alone first), [grader](fmz1.py), [output](fmz1.out), [sabotage](fmz1_SAB.out), [departures](DEPARTURES.md), [Lean](FMZ1.lean) ([build](build.out)). Places: [fmz1_places.py](fmz1_places.py); fetches: `fmz1_fetch_*.py`; the lane's own line fits: [fmz1_lines.py](fmz1_lines.py) and [fmz1_lines.csv](fmz1_lines.csv); the one printed value: [fmz1_literature.csv](fmz1_literature.csv). Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* are FITTED. Footings never pooled.

**In plain words.** FCR1 says the gas of the slow gas-rich ultra-diffuse galaxies came in late without its cold charge, from gas that had never been through stars. Its sealed test T4: their gas should be poorer in oxygen than ordinary star-forming dwarfs of the same star mass, by at least 0.2 dex in the median. We searched the 153 galaxies (the 15 of HRC1 and the 143 of HBM4's loader) for oxygen. Three have it. **All three lie below ordinary dwarfs, by 0.22, 0.19 and 0.12 dex. The median is 0.19 below, just short of the 0.2 line.** With three galaxies nothing is decided: the page needs five. The side is the one FCR1 predicts, and the amount is close to it.

**The oxygen does not depend on the footing.** No a0 enters it. Alt and canonical get the same numbers and the same word.

| galaxy | sample | log M\* | 12 + log(O/H), N2 (Pettini & Pagel 2004) | SDSS dwarfs at that mass | Delta | from |
|---|---|---|---|---|---|---|
| UGC 8602 | S15 | 8.69 | 8.181 +- 0.074 | 8.396 | **-0.216** | SDSS BOSS fibre 6496-56363-576, the lane's own fit |
| AGC 234238 | S143 | 8.29 | 8.107 +- 0.10 | 8.293 | **-0.186** | Tang and others 2026, Keck KCWI map (printed 8.1 on Marino's scale, moved to this one) |
| UGC 8605 | S15 | 8.76 | 8.300 +- 0.067 | 8.417 | **-0.117** | DESI DR1 fibre 39628522574055440, the lane's own fit |

N = 3, median Delta -0.186, 95 per cent interval -0.350 to +0.007.

**Word on alt: CANNOT TELL. Word on canonical: CANNOT TELL.** The page's rule: fewer than five galaxies always gives CANNOT TELL. With five or more, the word would be THE PREDICTION HOLDS if the median were at most -0.20 and the interval's top end below 0.

**Not FRAGILE.** No row of the page turns the word. Star masses 0.2 dex higher give a median of -0.232; 0.2 dex lower give -0.149; dropping any one galaxy changes nothing. O3N2 (two galaxies, median -0.128), the direct method (none) and S15 alone (two) are not evaluable, because N is below 5.

## Checks and sabotage

- K1: the SDSS reference graded against itself gives a median of +0.004 (line 0.02). PASS. The reference is 17,881 star-forming SDSS dwarfs with N2 values, z 0.005 to 0.03, log M\* 7.0 to 9.6.
- K2: N2 = -1 gives 8.330 and O3N2 = 1 gives 8.410. PASS.
- K3: 10 planted galaxies at -0.35 give HOLDS; 10 at +0.05 give FAILS, REFUTED. PASS.
- **S1 bites.** Adding +0.3 dex to every diffuse galaxy moves the real median by exactly +0.300 (to +0.114). The word stays CANNOT TELL because N = 3. So, as the page says, S1 is graded on K3's first planted set, whose word flips from HOLDS to FAILS.
- Lean (`FMZ1.lean`, 8 theorems, no `sorry`, standard axioms only) certifies the arithmetic:
  - the calibrations' printed examples;
  - fewer than five galaxies give CANNOT TELL, whatever the numbers;
  - the three offsets are ordered, all lie below zero, and their median (-0.186) lies above -0.20;
  - the sabotage keeps their order and puts the median above zero.

## What was searched

| source | spectra at a galaxy's HI speed within 1 arcmin | usable for N2 under the page |
|---|---|---|
| SDSS DR17 (legacy, BOSS, eBOSS) | 4 galaxies (UGC 8602, UGC 8605, AGC 8055, AGC 231989) | 1 (UGC 8602) |
| DESI DR1 | 25 galaxies, 36 spectra | 1 (UGC 8605); AGC 321442 has [NII] but its fibre lies 3.2 arcsec from the middle, where the limit is 2.3 |
| MaNGA (DR17) | none within 2 arcmin | 0 |
| LAMOST DR10 | none (67 nearby spectra: stars and background galaxies) | 0 |
| literature (about 40 full texts, many phrasings) | AGC 234238 only | 1 |

- The DESI line catalogues at NOIRLab give errors that cannot be right for these fibres. Every spectrum was therefore fitted with one method of the lane's own (DEPARTURES 4).
- For AGC 231989 the fit agrees with the Portsmouth table: Halpha 49.7 against 50.3.
- No single download exceeded 1 GB, and no account was made. The largest piece was the SDSS reference table, 4.5 MB.

## What weighs most

- **The spectra are too shallow for [NII].** Twenty-four galaxies show Halpha with no [NII]6584. Their 3-sigma upper limits on oxygen lie above the relation in 23 of the 24, so they say nothing about being 0.2 dex low. The page's demand for [NII] at signal-to-noise 3 also leans the count against the prediction: metal-poor gas has the weakest [NII]. Among SDSS dwarfs below log M\* 8.8 with Halpha seen, 29 per cent lack [NII] by the same cut.
- **Ordinary halos also put gas-rich dwarfs low** at a given star mass, so even a HOLDS would be no win over them unless the gas-matched row held too. That row is now run on the three ([addendum 1](#addendum-1-the-gas-matched-row-shown-no-vote)): **the offset survives it.** Against HOX1's gas-rich discs put on the same scale ([addendum 2](#addendum-2-against-hox1s-gas-rich-discs-on-one-scale-shown-no-vote)) they sit 0.15 lower in the median, right at the line, and the reading is CANNOT TELL.
- **AGC 234238** lies in the outskirts of the Coma cluster. Its value comes from a map, moved between calibrations without line fluxes. With the paper's own star mass (8.02 in place of the loader's 8.29) it lies at -0.13.
- **UGC 8605**: only one of its four DESI fibres lies within half its optical radius. All fibres at its speed together give -0.08.
- **Context, not in the samples** (shown in HOX1): the Rong stack at +0.06 / -0.04, UGC 2162 at +0.39 / +0.29. Other diffuse galaxies in the literature (field and cluster) range from 7.7 to 8.4.

## What would settle it (FCR1 needs at least five galaxies; ten would make the test sharp)

The lines needed: Halpha and [NII]6584 deep enough to reach [NII]/Halpha = 0.02 at 3 sigma (12 + log(O/H) = 7.93 on N2), plus Hbeta and [OIII]5007 for O3N2 and the BPT cut. For the direct method, also [OIII]4363 and [OII]3727, which needs a blue arm. In a single knot that means Halpha at signal-to-noise of about 150, far beyond the present fibres (about 20 to 30). An integral-field map that sums a galaxy's knots reaches it more easily.

| galaxy | sample | RA, Dec (deg) | cz (km/s) | why it is a good target | instrument |
|---|---|---|---|---|---|
| AGC 321442 | S143 | 343.411, +31.996 | 3931 | DESI already sees [NII] (S/N 3.4), Halpha 63, but 3.2 arcsec from the middle | Keck KCWI (blue + red), or WHT WEAVE-LIFU |
| AGC 114882 | S143 | 18.356, +6.344 | 7817 | brightest Halpha knot of all (163), [NII] not seen (S/N 1.7); off centre | VLT MUSE (red lines) + KCWI blue for [OII], [OIII]4363 |
| AGC 321215 | S143 | 337.382, +26.971 | 4228 | Halpha 116, [NII] S/N 1.6 | KCWI or WEAVE-LIFU |
| AGC 8055 (UGC 8055) | S143 | 194.017, +3.808 | 616 | nearest, Halpha 90 in a knot, [NII] not seen | MUSE |
| AGC 122966 | S15 | 32.366, +31.858 | 6518 | resolved curve in HRC1; Halpha 35, [NII] not seen | KCWI |
| AGC 242019 | S15 | 218.471, +1.486 | 1830 | resolved curve in HRC1; four DESI fibres, Halpha up to 16 | MUSE |
| AGC 238636 | S143 | 208.475, +9.504 | 4871 | Halpha 28, [OIII] strong | MUSE or KCWI |
| AGC 114905, AGC 749290 (and the other S15 with no spectrum) | S15 | 21.325, +7.363; 139.003, +26.658 | 5435; 6510 | the best-known slow ones, no spectrum at all | KCWI (Halpha imaging first, to find knots) |
| UGC 8605, UGC 8602 | S15 | 204.226, +32.093; 204.192, +32.093 | 3008; 3031 | already measured; a map gives the whole-galaxy value and lifts the one-fibre caveat | KCWI or WEAVE-LIFU |

Public data still to come: DESI's next data release may add repeat exposures of the 25 galaxies DESI already covers. Fitting those is a small job, well under 1 GB.

## For Carl

Nothing here is adopted. The three measured galaxies all sit on the side FCR1 predicts, about as far as it predicts. But three are too few. Against dwarfs with as much gas for their stars, the offset stays (addendum 1), so gas-richness alone does not explain it in these data. That holds only with the loader's masses for AGC 234238: with the paper's own masses the row falls in between. Against ordinary gas-rich SPARC discs measured the same way (addendum 2) the three sit 0.15 dex lower, and 0.11 to 0.22 lower than discs of their own star mass. That too is the side FCR1 predicts, and too few to decide. The data lean slightly toward FCR1's side, but no word moves. The test stays sealed and open, and the table above says what would close it.

## Addendum 1: the gas-matched row (shown, no vote)

[Page](ADDENDUM_1_gas_matched_row.md) (committed alone first), [program](fmz1_gas.py), [output](fmz1_gas.out), [sabotage](fmz1_gas_SAB.out).

**In plain words.** Do these three sit low only because they are gas-rich? We compared each with SDSS dwarfs that have the same star mass *and* the same HI-to-star ratio. HI masses come from ALFALFA; 3,457 of the 17,881 reference dwarfs match. **The offset stays: median -0.206, against -0.186 on star mass alone.** Reading: **THE OFFSET SURVIVES**. It is the same on alt and canonical, and the lane's word stays CANNOT TELL.

| galaxy | log M\* | log(M_HI/M\*) | Delta (star mass only) | gas-matched dwarfs (N) | Delta_gas |
|---|---|---|---|---|---|
| UGC 8602 | 8.69 | 0.29 | -0.215 | 8.405 (423) | **-0.224** |
| AGC 234238 | 8.29 | 0.48 | -0.186 | 8.313 (190) | **-0.206** |
| UGC 8605 | 8.76 | 0.36 | -0.117 | 8.419 (599) | **-0.119** |

- **Why the match changes almost nothing.** Among ALFALFA-detected SDSS dwarfs, oxygen at a given star mass hardly depends on gas. A plane through the 3,457 gives +0.033 per dex of gas-to-star ratio (scatter 0.116), and the three read against it give a median of -0.213. The matched dwarfs as a whole lie -0.009 from the full reference. The three have ordinary gas ratios for ALFALFA dwarfs (their median is 0.45). So the "gas-rich sit low" trend the page feared is not seen in these data. The comparison is against HI-detected dwarfs only.
- **The weak spot is AGC 234238's masses.** With the paper's masses (log M\* 8.02, gas ratio 0.93) its Delta_gas is -0.124, the median of the three becomes -0.124, and the reading would be IN BETWEEN.
- **The three are among the less gas-rich.** HOX1 found the 143 carry about 6 times their stars in HI (0.8 dex). Galaxies that gas-rich have far fewer ALFALFA controls, so the row will be harder to run for them.
- **Checks.** G1: the controls read against themselves give +0.006 (line 0.03), PASS. G2 (sabotage): every control's HI mass times 10 moves the three matched references by +0.05 to +0.09 dex (line 0.02), so the matching bites.
- **Not done:** matching on star-formation rate or on aperture.

## Addendum 2: against HOX1's gas-rich discs, on one scale (shown, no vote)

[Page](ADDENDUM_2_against_hox1_discs.md) (committed alone first), [fetch](fmz1_discs_fetch.py) and [DESI spectra](fmz1_discs_desi_spectra.py), [program](fmz1_discs.py), [output](fmz1_discs.out), [sabotage](fmz1_discs_SAB.out), [per fibre](fmz1_discs_lines.csv).

**In plain words.** HOX1 had measured oxygen for only six of its 45 gas-rich SPARC discs, all on a different scale from ours. So the discs here go through exactly the same pipeline as the three diffuse galaxies: their own SDSS and DESI spectra (60 and 91 fitted), the same line fit, the same N2, the same SDSS reference. **14 discs get a value within half their Reff. They sit 0.04 below the reference in the median; the three sit 0.19 below. D = -0.150, interval -0.34 to +0.08.** The reading is **CANNOT TELL**: D is right on the line, but the interval reaches above zero. It is the same on alt and canonical, and the lane's word stays CANNOT TELL.

| | within 0.5 Reff (the row) | within 2 Reff (shown) |
|---|---|---|
| discs measured | 14 | 19 |
| median Delta_disc | -0.036 | -0.109 |
| D = three minus discs | -0.150 (-0.34 to +0.08) | -0.077 (-0.28 to +0.13) |
| three minus discs within 0.5 dex of star mass (8 or 11 discs each) | UGC 8602 -0.207, AGC 234238 -0.218, UGC 8605 -0.109 | -0.072, -0.110, +0.026 |

- **The side is FCR1's.** Against discs of their own star mass (fibres within half Reff), the three sit 0.11 to 0.22 below. With fibres out to 2 Reff the discs come out lower themselves (-0.11), and the gap halves. Outer fibres of nearby discs fall on single HII regions away from the middle, so that row leans on fewer, scattered spectra.
- **The gap of scales stays unmeasured.** Only two of Lee's six discs get an N2 value, and they disagree: NGC 2366 +0.28, IC 2574 0.00. So HOX1's direct-scale numbers still cannot be joined to ours. Against Berg's direct relation the three lie +0.05 to +0.15 without a bridge and -0.09 to +0.01 with that two-galaxy bridge. It decides nothing.
- **Checks.** D1: the MPA-JHU table and the lane's fit agree on the same 16 fibres (median +0.000), PASS. D2 bites on the real data (every disc -0.3 moves D by exactly +0.300 and turns the reading to AS RICH AS THE DISCS) and on the planted sets (POORER, then not).
- **Departure 10.** Spectra classed STAR are left out (the nearest discs move at only a few hundred km/s). Two false starts of the fetch (a parse fault and a wrong column for Reff) were stopped before any spectrum was fetched.

FMZ1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
