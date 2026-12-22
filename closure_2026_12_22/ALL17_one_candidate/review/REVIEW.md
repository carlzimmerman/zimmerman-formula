# REVIEW of ALL17: CONFIRMED WITH CORRECTIONS. Every number recomputed agrees and the ceiling of 12 agrees; G14's PASS is not shown, so the cards read 9 / 3 / 5 canonical and 8 / 4 / 5 alt

2026-12-22. Independent reviewer. Stages 1 and 2 were written (`BLIND.md`, 10:06 EST) before any lane file except `FROZEN_CRITERIA.md` was opened. Information only; adopts nothing; moves no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cards are PASS / FAILS / NOT DECIDED.

## 1. Side by side

| number | reviewer (own code, or the gate's own harness) | lane | agree? |
|---|---|---|---|
| G11a, law alone, canonical / alt | 127.03 / 95.08 | 127.03 / 95.08 | yes |
| G11a, C1 | 72.33, worst group 1.62 sigma, PASS | 72.33, 1.62, met | yes |
| G11a, C2 | 88.88, 2.04, FAIL | 88.88, 2.04, not met | yes |
| G11a, A1 | 74.20, 1.69, FAIL | 74.20, 1.69, not met | yes |
| G10a, C1 / C2 / A1 | 0.05491 / 0.05438 / 0.05449 dex | 0.0549 / 0.0544 / 0.0545 | yes |
| G12, C1 / C2 / A1 | FAILS / NOT DECIDED / FAILS | the same, and the same votes | yes |
| cold inside 50 kpc wanted by C1 | 4.67e10 Msun | 4.7e10 | yes |
| room inside 50 kpc, canonical | 1.03e10 at the lightest baryon mass, which decides the vote | 1.1e10 (1.08e10 at the mean one) | same limit, counted differently |
| card, canonical | **9 / 3 / 5** | 10 / 3 / 4 | **G14 differs** |
| card, alt | **8 / 4 / 5** | 9 / 4 / 4 | **G14 differs** |
| ceiling | 12, blocked: G10c, G12, G13a, G15, G16 | the same | yes, with correction 3 |

The lane used NWT33's lens matrix, I used the gate's harness: they agree to 0.01 in chi2. The other 16 words are the same on each footing.
The agreement on the ceiling is not blind: `FROZEN_CRITERIA.md`, which I was allowed to read first, names the five blocked gates (line 48) and the expected cards (line 68).

## 2. Corrections, in order of weight

1. **G14 should read NOT DECIDED on both footings.** The lane's source lists the CMB peaks under "Not done" (NWT9 RESULT:122-124), and so does the action that survives growth (SYN11A RESULT:95-97). The quoted "under 0.01 per cent" needs
   the term that stops the law near 0.35 Mpc; without it the share is 1 to 3 per cent, and a law that reaches 1 Mpc fails the growth line, 11 / 12 per cent against 2 (NWT9 RESULT:8, 11, 69). G11a here uses the law out to 2.7 Mpc. By the
   lane's own rule (FROZEN_CRITERIA:47) that is NOT SHOWN. Only the bare words of ARA3:52, "for the family's content", would carry a PASS.
2. **"One set of equations" is not shown.** The PASS words come from different actions: NWT9 (G4, G5, G9, G14), a static screen (G1, G2, G3, G6) and, for growth, SYN11A. I tested the step that worried me most: G11a with the law cut off at large
   distance as SYN11A needs (`rv_reach.py`, an estimate). **C1 keeps its pass, 71.9 / 72.4. A1 moves onto the line, 73.1 (pass) / 73.9 (fail)**, for two ways of carrying the cut outward. So alt's miss of 0.5 is smaller than this
   open choice, and "alt misses the lensing gate" is not firm. Better headline: "one hand-set static form, with words carried from several actions".
3. **12 is a reading, not a theorem; say so.** PRX1:140 reads G2 from a future label and its table has no PASS cell; PRX1:240 says "no D11a (today)": FAILS, the same form of words that blocks G10c. If those rows bind every theory the
   ceiling is **10**. If G10c is graded on data in hand, or G13a is taken as form B's rule only, it is 13 or 14. 12 is the reading of NWT15 as corrected by SYN3, and the one I would keep.
4. **The canonical wall hangs on the same single paper as alt's fail.** Section 7 calls the vote fragile for alt only. With Brooks et al. at 178 km/s in place of 168 to 169.5, C1 no longer fails (A1: 181; law alone on alt: 175).
   The decision note of 22 December puts the paper's own method at 176 to 181 km/s with the counts it cites (lines 15-16). "A new, sharp wall" should read "a new wall, if that measurement stands".
5. **Which Milky Way curve.** The lane adds the cold part to form B's sealed round curve, which holds a round cold cloud this candidate does not have. The frozen text says QUMOND form, law read by ordinary matter. On the sealed QUMOND
   disc curve of the same baryons canonical FAILS for all three: C1 at 50 kpc as before, C2 and the law alone because they are too slow at 20 kpc (195 km/s), the law alone also at the Sun (212). So C2's NOT DECIDED and
   the room of 1.1e10 hold on the round curve only.
   `nwt33_lib.py:77` still calls the two curves the same; the erratum of 21 December (b) says they are not.
6. **Small.** (a) G10c: the count of 12 was relaxed (decision 2026-12-09b, line 16); what is surely missing is a measured inclination and distance for AGC 114905. (b) Edge-on discs: the rule judges the case kindest to the theory, so
   canonical is STRAIN, not REJECT, and without the strongest 1 per cent of forecasts even that goes (3.2 to -0.2).

## 3. Checked and right

- The lane's "drawing, not a theory" is stronger than it says: the Milky Way exception can be at most about +-0.1 dex wide in lump mass (2 of 54). At +-0.15 dex the best G11a is 75.0 to 76.3, not met (`rv_band.py`).
- No theory can pass G12 today: a made-up curve through every published DR4 speed has nobody against it and still reads NOT DECIDED; one made-up published whole curve turns it to PASSES (`rv_g12_planted.out`).
- DEPARTURES D1 and D2 broke "one run" and are declared. D1 goes against the candidate. D2 changed no word: the first run's grid gives the same G11a words.
- I read `all17_lib.py`, `all17_fit2.py`, `all17_floor.py`, `all17_rows.py` and `all17_card.py` and found no error. In `all17_card.py` only G11 and G12 are computed; the other words are typed in.

## 4. How firm the two G11a words are

C1 passes by 1.35 in chi2, A1 fails by 0.52. With neighbours and hosts carrying the law only, the numbers are 69.85 and 72.10, so A1 would pass. If near neighbours carry their whole own profile, all three curves fail (170 to 177). The gate's own
treatment, used by both of us, is neither. The curves were fitted to this gate, so C1's PASS is no evidence.

## 5. Not checked

X-COP, groups, G13a and the edge-on disc numbers; the side question on 0.3 Mpc; NWT33's cluster curve. G1, G2, G3, G4, G5, G6 and G9 were read from their lanes, not recomputed. The cut law was run through the lens matrix, not the harness
(the machine was too loaded), with one cut for all lens masses. No fit was repeated, so "no form does both" was tested only through the free table.

## 6. Lane files opened

Before stage 1: `FROZEN_CRITERIA.md` (09:52). In stage 3, from 10:06: `RESULT.md`, `DEPARTURES.md`, `all17_card.out/.py`, `all17_rows_*.out/.json`, `all17_discs_*.out`, `all17_discs.py` (part), `all17_lib.py`, `all17_rows.py`, `all17_floor.out/.py`,
`all17_fit2.py`, `all17_fit2_*.out/.json` (not the MUTATE ones), `all17_fit_*.out` (part), `all17_range.out`. One slip: `rv_reach.out` was first written into the lane's folder and moved here within a minute; no lane file was touched.
