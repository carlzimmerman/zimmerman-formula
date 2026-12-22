# CGL2: crowded red galaxies shine about as brightly in X-rays as the gas the law needs would, but the light is too hot to be mostly that gas

**Note added 2026-12-22, after FSK1 (`closure_2026_12_22/FSK1_crowding_on_fresh_sky/`): read this page with a smaller need in mind.** The gas need used here for the crowded quarter, 6.05 [3.72, 8.61] / 5.03 [2.99, 7.47] star masses, comes from RGX1's split on one patch of sky. On 182 square degrees that RGX1 did not have, the climb with crowding does not repeat at its old size, and the most crowded quarter needs 3.89 [1.81, 6.78] star masses in all (canonical; blind program 2.83). Less its own stars and 0.89 of companions, as counted here, that is about **2.0 [-0.1, 4.9] of gas**, a third of the old figure; on alt about 1.5. FSK1 counts neighbours in another way and has brighter, nearer lenses, so this is a rough translation, not a new word. The light has more than enough room for that, also as gas of its own colour's temperature (4.17 [3.71, 4.41]). The words, the colour and the clash with smooth 1.4 keV gas do not depend on the need and are unchanged.

2026-12-22. eROSITA eRASS1 public tiles (148), 55,531 KiDS galaxies with exposure, 20 empty places each.
Criteria `FROZEN_CRITERIA.md` (ab824b6115), `ADDENDUM_A1.md` with departures D1 to D3 (a1be8cab38), `ADDENDUM_A2.md` (4e62555164); each committed alone. A2 was written after the main run had been read, before any photon energy was.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Adopts nothing, moves no gate word.

## Words
| group and test | canonical | alt |
|---|---|---|
| crowded quarter, amount of light (main) | **ROOM, NOT PROOF** [FRAGILE: 1 solar] | **ROOM, NOT PROOF** [FRAGILE: 1 solar] |
| crowded quarter, colour of the light (A2) | **CANNOT TELL unless metal-poor** | **ROOM REMAINS** |
| lonelier half, amount of light | **CANNOT TELL** [FRAGILE] | **CANNOT TELL** [FRAGILE] |
| crowded less lonely | CROWDED SHINE MORE, KEEPS PACE | CROWDED SHINE MORE, KEEPS PACE |

## Amount of light (star masses of gas inside 250 kpc, if all light is gas at the law's temperature, 0.3 solar)
| | canonical | alt |
|---|---|---|
| crowded: needed (CGL1) | 6.05 [3.72, 8.61] | 5.03 [2.99, 7.47] |
| crowded: light allows | 6.50 [5.95, 6.80], 16 sigma | 6.13 [5.60, 6.42], 16 sigma |
| the same, gas running on to 700 kpc | 3.75 [3.40, 3.93] | 3.60 [3.26, 3.78] |
| lonely: needed | 1.75 [0.81, 2.99] | 1.40 [0.54, 2.48] |
| lonely: light allows | 2.17 [-1.22, 2.99], 1.5 sigma | 2.00 [-1.11, 2.77], 1.5 sigma |

The criteria gave 75 per cent odds to a SHORT word for the crowded quarter. That was wrong: there is enough light.

## Colour of the light
- Crowded quarter, excess photons below 1.0, 1.0 to 1.5, 1.5 to 2.3 keV: 511 +- 31, 208 +- 25, 115 +- 16. 61 per cent lie below 1.0 keV; the needed gas would put 92 per cent there.
- One temperature: 1.41 [1.23, 1.61] keV (p 0.018, so a mixture fits better). The needed gas would be at 0.26 keV, 0.49 if it runs on to 700 kpc.
- **The needed gas alone is ruled out as the source** (p 1e-13; 2e-10 with the edge at 700). A power law alone, as from black holes, is ruled out too (p 2e-4 or less).
- A mixture fits: needed gas plus a power law of index 1.9 leaves the law's gas 4.13 [3.52, 4.62] canonical, 3.88 [3.30, 4.35] alt, with about a third of the photons; p 0.76. Beside gas of 1.5 keV it leaves 2.69 [-1.53, 3.78], p 0.04.

## Post hoc (`cgl2_posthoc.py`; sets no word)
- **All light as hot gas of the measured temperature (1.4 keV): 4.17 [3.71, 4.41] star masses**, both footings. Against 6.05 [3.72, 8.61] that is the lower end of the need on canonical; against 5.03 [2.99, 7.47] it is inside on alt. At 0.7 to 1.0 keV it is 3.6.
- The light climbs with crowding: 0.17, 0.21, 0.34, 0.52, 0.97 counts per galaxy and 135 s over the five fifths of the quarter. Mean gas over the fifths at 1.4 keV: 3.96, against 4.17 for one fit.
- Gas at 1.41 keV with this density slope sits in a well of 500 km/s; the law with all the needed gas gives 347 canonical, 349 alt, which is also what the lensing of the quarter asks for. So the light is not that of the average crowded galaxy: it leans on the deepest wells, on black holes, or both.
- **Light against pressure (`cgl2_joint.py`).** CGL1 read 11.3 +- 4.6 in the inner ring of the pressure map (1e-8 in y). If the light were smooth gas of 1.4 keV around every crowded galaxy it would press 23 there with the edge at 250 kpc, 40 at 400, 64 at 700: 2.6, 6 and 11 sigma too much. So it is not that. The needed kind of gas, at the law's own temperature, presses 5.5, 9.9 and 19 and is allowed.
- **The light does not stop early.** At 250 to 500 kpc it is still 0.361 +- 0.043 counts per galaxy and 135 s. Gas at the law's temperature that ends at 250 or 400 kpc gives 0.03 or 0.06 there, 7 sigma too little; running on to 700 kpc it gives 0.24, 2.8 sigma too little. Either the outer light belongs to the neighbours, which this test cannot separate, or the gas does run on, and then the light allows at most 3.93 (alt 3.78) and CGL1's pressure at most 3.20 (alt 3.05).
- The scatter of light between galaxies is not usable: its mean square, 0.54 +- 0.28, lies below the square of the mean, 1.33.

## What this does and does not say
- It does not show that the needed gas is there. It shows the X-rays leave room for it, most easily if part of it is metal-poor or cooler than the light seen.
- It does not rule the needed gas out. CGL1's finding (pressure map) stands: gas running on to 700 kpc is short on the canonical footing, and on that footing the light now agrees to within its ends (3.93 against a least need of 3.72 and a central need of 6.05).
- The lonely half can hardly be decided with these tiles: with the needed gas planted it still read CANNOT TELL 17 times of 20.
- All light was given to gas. Black holes and the stars' own X-ray sources are in it, so the upper ends are safe and the lower ends are not.
- Mean light, 0.5 to 2 keV inside 250 kpc, all sources: crowded 1.88e42 +- 0.11e42 erg/s if the gas is at 0.25 keV, 1.07e42 +- 0.09e42 (repeat) if at 0.7 keV; lonely 0.08e42 +- 0.05e42 and 0.04e42 +- 0.05e42.

## Checks
KA1 light of a planted gas ball 4.676e40 against 4.691e40; KA2 known clusters seen over expected 1.17 (n 261; passes under D3's wider line, set after it was seen); KA3 empty places as galaxies +0.05 +- 1.17 per cent; KA4 1.0000; KA5 X-ray hosts 58 sigma. Twins: needed gas and too little gas each read right 20 of 20 in the crowded quarter.
Colour: known clusters' shares by band within 0.01 of those expected from their catalogue temperatures (n 110); planted needed gas read right 20 of 20, planted black-hole light 20 of 20, both footings.

## The independent repeat (`blind/`, separate agent, own code, own empty places, saw no CGL number)
| star masses inside 250 kpc | first run | repeat |
|---|---|---|
| crowded, edge 250, 0.3 solar, canonical | 6.50 [5.95, 6.80] | 6.56 [6.15, 6.93] |
| the same, alt | 6.13 [5.60, 6.42] | 6.18 [5.79, 6.54] |
| crowded, edge 700, canonical / alt | 3.75 / 3.60 | 3.76 / 3.61 |
| crowded, light at 0-250 / 250-500 kpc, counts per galaxy | 0.416 +- 0.025 / 0.361 +- 0.043 (per 135 s) | 0.416 +- 0.032 / 0.424 +- 0.041 |
| crowded, share of the light above 1.0 keV | 0.387 | 0.379 +- 0.028 |
| crowded, all light as gas of 1.0 keV, canonical | 3.59 | 3.83 (all sources, one part) |
| lonely, edge 250, canonical | 2.17 [-1.22, 2.99] | 2.75 [1.77, 3.35] |

**They agree on the crowded quarter, amount and colour.** The repeat found the colour problem and the light beyond 250 kpc by itself. It also found:
- The crowded quarter's redshift halves disagree (6.31 [5.85, 6.71] below 0.33, 8.56 [7.87, 9.18] above; here 5.51 and 7.24 about 0.2). The model gas is too cool, so its light fades too fast with distance. That is the colour problem again.
- The lonely half: with bright places apart it sees a 3 sigma excess, 0.033 +- 0.011 counts, which lies within 125 kpc, so a nucleus or the stars' own sources could make it. Not decided.
- Known clusters give 1.23 to 1.29 times the expected counts in its code, 1.17 here. With that area every amount falls by about 7 per cent.
- Setting bright places apart adds about 0.1 star masses of false gas, from chance bright sources.
- Lonely galaxies sit in slightly darker sky than random places, so the zero level can hide some of their light.
- A stack of light gives a brightness-weighted amount, above the true mean if galaxies differ.
Both runs use the same tiles and galaxies, so they are not independent data.

## Found on the way: RAW13's camera area
RAW13 and RAW13b (9 December) took 1237 cm2 as the on-axis area. It is the average over the field of view, and the exposure maps already carry the loss off axis, so it was counted twice (D1). The survey's own conversion gives an area 1.49 times larger, which lowers a gas mass from light by 0.09 dex; its cluster catalogue would give 0.12.
GDC1 (21 December) had measured the raw route to read 0.130 +- 0.014 dex high without finding why. This is probably most of the cause. G13a is NOT DECIDED since 21 December for that excess, so no word changes. Not re-run here.
