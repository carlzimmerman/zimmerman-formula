# SAC1 frozen criteria: do star masses that are wrong with place make crowded discs look slow?

Written 2026-12-23, committed alone, before any star age, colour left over or star mass left over of these discs is set beside crowding in this lane. TEST lane, Carl's request (2026-12-23).
**Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Canonical (a0 = 9.36e-11) and alt (1.13e-10 m/s^2) are never pooled.

## 1. Question
SND2: at like ordinary mass, crowded discs turn slower: slope of log a0 on crowding y = -0.089 +- 0.021 (first program), -0.078 +- 0.021 (second). Star masses listed too high in crowds by about 0.10 dex per unit of y would make all of it. They come from red light and one colour (0.755 dex per mag of g - r). At one colour they can still be wrong with place: stars of another age, other metals, other dust. **Do spectra and colours show that?**

## 2. Known before writing (not blind to)
- KMP3, after the fact, listed distances, fresh discs: slope with z light -0.148, WISE 3.4 micron -0.132, no colour term -0.133, listed -0.146; WISE less colour mass goes with y by -0.006 +- 0.006 dex. So a surprise from r - z and WISE alone is unlikely. **The spectra have not been set beside y.**
- GSP2: older discs turn faster at like mass, +0.10 to +0.14 dex in speed per unit of Dn4000.
- The other session's try with speeds alone could not decide (about 2.3 errors) and made no reading.
- **Reach, worked out before these rules, no crowding used** (`sac1_k.out`, `sac1_reach.out`):
  - Age alone sees 0 to 3 per cent of a hidden star-mass error at one colour, and even its sign is not sure (-0.5 to +0.24 dex per unit of Dn4000, by library). **An age test alone cannot answer the question.** Age is therefore the first word only, not the verdict.
  - Dn4000, H-delta, r - z and r - WISE together see 0.50 of it in the main library, 0.26 to 0.83 in seven. Of an error made by metals they see 0.53 to 0.97, by dust 0.86 to 0.97 (0.36 in a library with little dust, where dust hardly matters).
  - One full spread of one hidden trait at one colour moves the star mass by at most 0.08 dex. The whole hidden spread is 0.07 to 0.10 dex.

## 3. Data
- **Discs:** RFS1's five sets, 10,728 discs, on SND2's tested distances, as `rfs1_lib.sets()` gives them, with y, misses, levels and terms unchanged.
- **Spectra:** GSP2's SDSS file; the nearest within 3 arcsec and 500 km/s. Kept: Dn4000 0.8 to 2.5, error at most 0.05, H-delta error under 3 A, `sn_median` at least 5. 4,928 discs have spectrum, colours and WISE.
- **Colours:** Siena atlas g, r, z at the 26th magnitude edge, WISE 3.4 micron flux, our own dust taken out (3.214, 2.165, 1.211, 0.184 times E(B-V)).

## 4. Measure
1. **Marks left over:** each mark less a cubic in g - r and a parabola in log distance, over all discs kept; pulled in to 5 spreads.
2. **Star mass left over, Delta** (true less listed, log10, at fixed r light) = colour part + marks part. Marks part = sum of slope times mark left over. Slopes come from a library of 40,000 made-up star histories on E-MILES BaSTI models, weighted until colour and marks have the discs' own spread, with the discs' errors (`sac1_reach.py`, main library, marks "wise"; frozen in `sac1_slopes.json`). Colour part = the library's cubic in g - r less 0.755 (g - r).
3. **What it does to the slope:** gamma = how much the law's forecast speed grows per dex of star mass, disc by disc. m = slope on y, in log a0, of gamma x Delta, through RFS1's own fit (own terms, levels and errors of each set). **m is the part of SND2's slope that star masses make.** The marks part is divided by the share seen (0.50 in the main library); the colour part is not.
4. **Error:** the larger of whole 40 Mpc cubes and shuffles, the marks part's divided by the share too; in quadrature the spread of m over the seven libraries, each with its own slopes and share.

## 5. Words
**First word, the stars themselves** (Dn4000 left over at one colour, star light, distance, tilt; slope A on y):
| word | when |
|---|---|
| **OLDER IN CROWDS** / **YOUNGER IN CROWDS** | A beyond +3 / -3 errors, and H-delta not against it by more than 2 errors |
| **NO DIFFERENCE THAT MATTERS** | size of A plus 2 errors below 0.066 (half the spread at one colour) and not a word above |
| **CANNOT TELL** | else |

**Lane word:**
| word | when |
|---|---|
| **STAR MASSES DO NOT MAKE IT** | m - 2 errors above -0.04 (half of SND2's slope) |
| **STAR MASSES MAKE HALF OR MORE** | m + 2 errors below -0.04 |
| **CANNOT TELL** | else |

Given per footing and per program. Where the two programs differ, the milder word (CANNOT TELL) stands.
**What DO NOT MAKE IT means:** errors made by metals, dust and age at one colour, as far as these marks show them. It says nothing about an error no mark can show: another mix of heavy and light stars, or star mass outside the 26th magnitude edge.

## 6. Rows (FRAGILE if any gives another lane word)
r1 r - z, Dn4000, H-delta without WISE; r2 to r7 the six other libraries, each with its own share; r8 signal to noise at least 15; r9 beyond 70 Mpc (the fibre sees more of the disc); r10 old discs; r11 fresh discs; r12 lone discs; r13 tilt below 60 degrees; r14 the most crowded tenth out; r15 slopes learned from DESI FastSpecFit star masses (g - r, r - z, r - WISE, Dn4000), not divided by a share; r16 colour part left out.
Not voting: colours only on all discs that have them; spectra only; age only.
Rows with one library use the main row's library spread as their systematic error.

## 7. Checks before the reading
- C1: y dealt out again among like discs, 100 times: at most 3 of 100 beyond 3 errors, mean within 0.3 errors of zero.
- C2: marks dealt out again, then a planted error of -0.10 dex per unit of y made by metals, and by dust, each showing in the marks as the library says: m found between 0.6 and 1.6 times the planted one. For age, cut and burst the found share is printed; where it is below 0.5 the page says that this cause is bounded only by its small size.
- If C1 fails, or C2 fails for metals or dust: no lane word.

## 8. Side readings, no word
- The crowding slope of these very discs with listed and with corrected star masses. This does not change SND2's words.
- The slopes of all four marks and of g - r on y, in spreads.

## 9. Second program
A second writer who sees no number of the reading, builds a library and a fit of their own from the same files, and gives both words. Started before the first reading is written anywhere the writer looks.

## 10. Reading it, fixed now
- DO NOT MAKE IT: the crowding slope loses its nearest ordinary excuse on the side of the measurement; it is then either distances below the supernovae's limit, something in the widths, or real. Real strains a law with one scale everywhere, form B included; ordinary halos expect the sign.
- MAKE HALF OR MORE: the strain on the law from crowding goes.
- Neither is evidence for the law, for dark energy varying, or against ordinary halos.

Guess: first word NO DIFFERENCE THAT MATTERS 0.45, OLDER 0.45. Lane word DO NOT MAKE IT 0.75, CANNOT TELL 0.22, MAKE HALF 0.03.

Termination line: SAC1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
