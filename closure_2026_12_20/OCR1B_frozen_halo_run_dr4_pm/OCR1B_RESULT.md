# OCR1B RESULT: the frozen OCR1 halo run with Gaia DR4 proper motions

2026-12-20. Status: INFORMATION; fills no registered row. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6
stays ADOPTED. Adopts nothing. Not blind (PRE_RUN_NOTE.md). Order of commits: pre-run note alone (2218232a76), script
copy (641427c390), departure D1 alone (c68cfd843c), exact-id copy and diff (fd9c0d4ea4), check script (bc81ee26de),
departure D2 with the variant script (7b78315580); each before the number it affects.

## The word (OCR1's frozen rule, amendments A1 + A2, per footing)

| run | canonical | alt |
|---|---|---|
| as frozen (`ocr1.py` unchanged) | **LEVEL (FRAGILE)** | **LEVEL (FRAGILE)** |
| exact ids (departure D1) | **LEVEL (FRAGILE)** | **LEVEL (FRAGILE)** |

The word of 2026-12-02 was LEVEL (FRAGILE) on both footings. It does not move. Amendment A1 said before any data that
this statistic cannot give form B a win over LCDM's predicted halo, and expected LEVEL.

This run was frozen on 2026-12-02 (criteria sections 3 and 5: anisotropy from the DESI BHB stars with DR4 proper
motions), promised in OCR1's DEPARTURES D6 and recorded as NOT RUN in D7 because the cross-match file had not arrived.
The file arrived a few hours after D7 and was never used. OCR1's own folder is untouched.

## The numbers

s is the halo slope of V_c = V40 (r / 40 kpc)^s over 20-80 kpc, bias-corrected as A2 says. Form B's band is -0.0904 to
-0.0866 (canonical) and -0.0840 to -0.0806 (alt); LCDM's predicted band is -0.1865 to -0.1151. d_B and d_L are the
distances of the RR Lyrae slope from those bands in its own sigma. "Split" is (s_RR - s_BHB) / sqrt(sum of squared
errors), an information row.

| run | BHB stars with proper motions | beta 40-55 kpc | beta 55-80 kpc | RR Lyrae s | d_B can / alt | d_L | BHB s | split |
|---|---|---|---|---|---|---|---|---|
| 2026-12-02 (BHB file's DR3 proper motions) | 1,444 | 0.441 +- 0.087 | not usable, held | +0.090 +- 0.063 | 2.82 / 2.72 | 3.27 | -0.157 +- 0.053 | 3.0 |
| as frozen (ids rounded) | 607 | 0.472 +- 0.107 | not usable, held | +0.128 +- 0.082 | 2.61 / 2.54 | 2.96 | -0.165 +- 0.054 | 3.0 |
| exact ids (D1) | 1,445 | 0.492 +- 0.065 | -0.235 +- 0.259 | +0.102 +- 0.063 | 3.00 / 2.90 | 3.45 | -0.019 +- 0.075 | 1.2 |
| post hoc V800 (D2) | 1,443 | 0.543 +- 0.058 | +0.029 +- 0.206 | +0.127 +- 0.061 | 3.47 / 3.37 | 3.93 | -0.072 +- 0.070 | 2.1 |
| post hoc V500 (D2) | 1,439 | 0.596 +- 0.051 | +0.330 +- 0.145 | +0.161 +- 0.061 | 4.04 / 3.94 | 4.50 | -0.137 +- 0.061 | 3.4 |

Beta on 20-30 and 30-40 kpc is 0.677 +- 0.020 and 0.692 +- 0.034 in every exact-id row (0.671 and 0.685 on
2026-12-02). In the exact-id run the canonical d_B is 2.9994, under the line of 3 by 0.0006: the word is LEVEL by that
margin, and the uncorrected slope reads BOTH EXCLUDED. The two variants read BOTH EXCLUDED (FRAGILE) on both footings as
computed; they are post hoc and are not words of this lane.

BHB circular speed at 30 / 40 / 50 / 60 kpc (km/s):

| run | V30 | V40 | V50 | V60 |
|---|---|---|---|---|
| 2026-12-02 | 198.4 +- 4.6 | 188.7 +- 4.1 | 181.5 +- 4.7 | 175.8 +- 6.0 |
| as frozen | 198.0 +- 4.6 | 187.8 +- 4.4 | 180.3 +- 5.1 | 174.3 +- 6.4 |
| exact ids | 198.1 +- 4.5 | 196.0 +- 4.7 | 194.4 +- 6.6 | 193.1 +- 8.2 |
| V800 | 197.6 +- 4.4 | 192.6 +- 4.5 | 188.8 +- 6.1 | 185.7 +- 7.4 |
| V500 | 197.0 +- 4.4 | 188.4 +- 4.1 | 182.0 +- 5.3 | 176.9 +- 6.5 |

RR Lyrae (exact ids): 170.4 +- 5.2 / 176.0 +- 4.2 / 180.5 +- 4.9 / 184.3 +- 6.0. Every BHB row of the two registered
scorers reads NOT DIAGNOSTIC (MWB1) and LEVEL (LFL1) on both footings in the exact-id run. The Cepheid file is
identical to the 2026-12-02 one (same inputs): NO VERDICT (DISTANCE SCALE), unchanged.

## What happened, plainly

1. **The frozen code had a defect (D1).** It read the cross-match file's 19-digit Gaia source ids as floating-point
   numbers. Those cannot hold 19 digits, so 2,228 of 6,327 BHB rows found their DR4 match instead of 6,323, and the
   as-frozen run fitted the anisotropy on 607 stars instead of 1,445. The twins carry no ids and the 2026-12-02 run
   never read the file, so no gate saw it. The exact-id copy differs by one function and one call
   (`ocr1_exactid.diff`).
2. **The exact-id run looked like news, and is not.** With all the stars, the 55-80 kpc anisotropy became measurable
   for the first time and came out tangential (-0.235 +- 0.259) where every earlier run had held it at the 40-55 kpc
   value near 0.45. That flattens the BHB curve (s from -0.157 to -0.019) and brings the two halo tracers from 3.0 to
   1.2 sigma apart.
3. **It rests on three stars (D2).** The 55-80 kpc bin holds three stars with tangential speeds of 975, 720 and 700
   km/s, and the 40-55 kpc bin three with 1,011, 617 and 566 km/s, each measured to 21-48 km/s. No star among the
   1,115 inside 40 kpc exceeds 328 km/s. Under the fitted model the expected number above 500 km/s among the 99 outer
   stars is 0.002. These speeds are two to three times any escape speed there. Without them the lane's own fit gives
   +0.330 +- 0.145 on 55-80 kpc, and the BHB curve falls again (s = -0.137 +- 0.061). An estimator that shares no code
   with the lane's fit, which recovers planted values of +0.45, 0.00 and -0.25 on mocks with the bin's own geometry
   and errors to within 0.04, moves from -1.14 to 0.00 when the three are removed (`ocr1b_beta_check.out`).
4. **With the fast stars removed the two tracers disagree more, not less.** The more radial anisotropy pushes the RR
   Lyrae slope up (+0.161 +- 0.061, 4.0 sigma above form B's band and 4.5 above LCDM's) and the BHB slope down, into
   LCDM's band and 0.8 to 0.9 sigma below form B's. The split is 3.4. At this precision the halo slope depends on the
   route. Neither route should be read alone, as OCR1 already said.

## What it does not show

- Nothing here separates form B from LCDM's predicted halo. A1's forecast was 0.57 / 0.70 sigma of separation; that
  stands.
- The exact-id BHB row (flat curve, tracers in agreement) is not a result. It is quoted only with point 3 beside it.
- The variants are post hoc. The cuts were chosen after the speeds were seen; 800 km/s is the number the frozen
  criteria use for the RR Lyrae route, and 500 km/s removes the six listed stars and no other.

## Not done

- Why six stars are that fast (distance too large, a wrong proper motion, or a different kind of star) was not looked
  at star by star.
- Why the RR Lyrae curve rises (density profile, distances, the anisotropy it borrows) is unexplained, as in OCR1.
  Four of six of its brackets change the word; the density-profile brackets alone move s from +0.03 to +0.24.
- The DR3-era anisotropy on 40-55 kpc that RAW1 and RRL3R measured from this BHB file (0.441) included the same three
  fast stars, hidden then by proper-motion errors near 60 km/s. No earlier lane is re-scored here.
- Equilibrium is assumed throughout (no correction for the Large Magellanic Cloud's pull on the outer halo).
- The Gaia DR4 verdict page still lists the OCR1 BHB tracer as pending; this lane edits no other lane's file.

## Files

`PRE_RUN_NOTE.md`, `DEPARTURES.md` (D1, D2); `ocr1.py` (byte-identical to OCR1's), `ocr1_exactid.py` and
`ocr1_exactid.diff`; outputs with suffixes `_asfrozen`, `_exactid`, `_exactid_vt800`, `_exactid_vt500` (`.out`,
results and the three measurement files each); `ocr1b_beta_check.py`, `.out`, `.json`; `ocr1b_variant.py`. Run logs
are not committed. Inputs are kept outside the repository; their sha256 values are in the pre-run note and at the top
of every `.out`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
