# FMZ1, addendum 1: the gas-matched row on the three galaxies

2 January 2027. Committed alone, before its program is written or run. **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L\* are FITTED. Footings never pooled; the oxygen does not depend on the footing.

**Why.** The [page](FROZEN_CRITERIA.md) promised a row shown beside the vote: the same offset against SDSS dwarfs matched also in gas-to-star ratio. Ordinary halos also put gas-rich galaxies lower in oxygen at a given star mass, so a low offset is no win over them unless it survives this match. The [result](RESULT.md) left the row out, because with three galaxies it could not change the word. It is run here on those three. **It is shown, not voted. The lane's word stays CANNOT TELL whatever it gives.**

**Known before writing.** The three offsets against star mass alone: UGC 8602 -0.216, AGC 234238 -0.186, UGC 8605 -0.117 (median -0.186). Their gas-to-star ratios, log(M_HI / M\*): UGC 8602 0.29 and UGC 8605 0.36 (HRC1's inputs), AGC 234238 0.48 (HBM4's loader; 0.93 with the masses Tang and others 2026 print). The HI masses of the reference dwarfs have not been looked at.

## The controls

- The page's SDSS reference dwarfs with an N2 value (same cuts, same calibration, same errors), each matched to the ALFALFA catalogue on disk (`real_research/data/alfalfa_a100_positions.tsv`). The match: the nearest ALFALFA source within 30 arcsec of the fibre, with heliocentric speeds within 150 km/s. A dwarf with two such sources takes the nearer one.
- The control's HI mass is ALFALFA's, moved to the distance MPA-JHU uses for the star mass (cz / 70 Mpc): log M_HI + 2 log(D_MPA / D_ALFALFA). Its gas-to-star ratio is log(M_HI / M\*), with M\* from MPA-JHU.

## The row

- For each of the three: the controls within 0.25 dex in star mass AND within 0.25 dex in gas-to-star ratio. Their median N2 oxygen is the reference, and **Delta_gas = oxygen - that median**. At least 10 controls are needed for a galaxy; with fewer, the windows widen together in steps of 0.05 dex up to 0.5. If 10 are still not reached, the galaxy is "not matched".
- Shown: the median Delta_gas of the matched galaxies, and the shift that the gas matching brings (Delta_gas - Delta), each galaxy and in the median.
- Shown beside it: a plane fitted to all matched controls in the window 7.0 <= log M\* <= 9.6, oxygen = a + b log M\* + c log(M_HI / M\*) (least squares). The three are read against it. The sign and size of c are printed.
- Shown: the same with AGC 234238's masses as Tang and others print them (log M\* 8.02, gas-to-star ratio 0.93).

## How it is read (no vote)

- **Gas matching removes the offset**: the median |Delta_gas| < 0.10 and the median shift is at least half the median Delta (+0.09 or more). Then the low oxygen is what ordinary gas-rich dwarfs have, and the test cannot favour FCR1 over ordinary halos.
- **The offset survives**: the median Delta_gas <= -0.15.
- **In between**: otherwise.

Check G1: the matched controls read against themselves (each as a galaxy, the windows as above, itself left out) give a median Delta_gas within 0.03 of zero. Sabotage G2: each control's HI mass made 10 times larger must change the matched references by more than 0.02 dex in at least one of the three, or the matching does nothing and the row is void.

FMZ1 addendum 1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
