# LWT1 frozen criteria: do line widths or tilts, by the way they are read, make gas-rich discs only look slower?

2026-12-24. TEST lane, ideas 551 and 562 to 564 of [galaxy_spin_1000](../../galaxy_spin_1000/README.md). Written and committed before any width of the fresh discs below is set beside a forecast or gas share. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. The law here acts on ordinary matter alone.

## Question
GSH1 turned one line width per disc into the speed at the disc's edge with one rule for all discs, and found that at one ordinary mass gas-rich discs turn slower than the law says: -0.062 / -0.065 dex per tenfold gas over stars. **A line is not an edge speed.** It adds up gas at all radii. If star-rich, compact discs peak inside and fall outward, their lines read the peak. Then the rule makes a trend by itself. And tilts read from pictures could lean on gas share.

## The new reading
For each disc a line is built: stars from the atlas's size and light profile, gas laid out as in measured SPARC discs of like mass and gas share, speeds from the law on that matter, gas's own motion 9 km/s, FASHI's resolution, the disc's tilt. Its width at half the peak is taken as FASHI takes it. **y = log10 (width seen) - log10 (width built); beta = GSH1's robust slope of y on gas share**, own level per 0.25 dex of ordinary mass. Zero if the law is right. No rule from width to speed enters. Star masses and sizes at every tilt are put on the level of the 45 to 60 degree discs, since what a disc is cannot depend on where we stand (takes out dust; no width enters).

## Known before (this is not a blind lane)
- **The old discs were already read this way** while the program was built (O below, a first version without bulges and without the tilt levelling): the law -0.016 / -0.020, halos by star mass (Moster) +0.004, counted halos -0.040. So the likely answer is known. The fresh discs decide.
- `lwt1_curves.out`: on 253 galaxies with a measured curve, built and measured widths agree to 0.01 dex, lean on gas share -0.003 +- 0.004. Picture tilts against gas tilts (157): lean -0.003 +- 0.009. Last measured speed over measured half width: -0.006 +- 0.006, where GSH1 had put in -0.026 +- 0.008.
- `lwt1_sizes.out`: widths built from atlas sizes against SPARC's own star layouts: lean +0.007 +- 0.008.
- `lwt1_shape_*.out`: if the law is exact, edge speed over the rule's speed leans by +0.035, at every tilt.
- `lwt1_dust.out`: colours and star masses drift with tilt; that is why masses and sizes are levelled.
- GSH1's variant x3 (tilt 60 to 80) kept its slope. KMP3 used many of the edge-on discs for crowding; no gas-share slope of them was printed.

## Discs (GSH1's cuts; tilt from the atlas)
| group | what | discs | status |
|---|---|---|---|
| **E** | 80 to 90 degrees: a tilt error changes nothing here | 2,926 | **fresh, decides** |
| **L** | 30 to 45 degrees: tilt errors count most | about 5,000 | fresh, beside it |
| O | 45 to 80, GSH1's own | 8,523 | read before |
| S | 45 to 80, also in ALFALFA | about 5,950 | galaxies read before with ALFALFA's widths |

## Errors
**Reading error** (does the reading make it?): chance (200 redraws), builder against real curves 0.005, star sizes 0.008, levelling 0.005 (O, S 0.002), gas layouts 0.0011, tilt lean 0.003 in E, 0.009 in O and S, 0.020 in L; and what beta moves by for own motion 6 or 12 km/s, hydrogen radius 0.05 dex and its lean 0.03, one side of the disc 1.3 times brighter.
**Full error** (the law's own word) adds: star scale 0.10, its drift 0.03, gas scale 0.06, star-mass error 0.08 or 0.16, half the range between star masses from r, z and W1 light; for halos their mass 0.10 and concentration 0.05.

## Words, per footing
"The record's way" is GSH1's method on the same discs, its lean of -0.026 put in.

| word on E | rule | lane word |
|---|---|---|
| **NOTHING SURE LEFT** | record's way lies at least 3 reading errors below beta, and beta within 2 of zero | **THE READING CAN MAKE IT** |
| **PART LEFT** | the same, but beta more than 2 below zero | **THE READING MAKES PART OF IT** |
| **TURNS ROUND** | the same, but beta more than 2 above zero | said as such |
| **ALL LEFT** | record's way within 2 of beta, beta at least 3 below zero | **THE READING DOES NOT MAKE IT** |
| CANNOT TELL | anything else | CANNOT TELL |

If the record's way on E gives a slope less steep than -0.031, the trend is not there edge-on and tilts are the suspect; that is said first.
**FRAGILE** if one of the 21 rows on E (list V in `lwt1.py`) gets another word, or L gets ALL LEFT against NOTHING SURE LEFT or the other way round. **NOT REPEATED** if a second program, written apart and without these numbers, gets another word.
**The law's word** by beta over its full error: HOLDS up to 2, STRAINED 2 to 3, BREAKS above 3 (GSH1's bars). The same for count, Moster, Behroozi, lensing halos.

## What made-up skies give (12 each, `lwt1_check_*.out`; canonical, edge-on)
| truth | record's way | lines built | word |
|---|---|---|---|
| **the law exact** | **-0.053** | +0.001 +- 0.006 | NOTHING SURE LEFT 12 of 12 |
| halos by star mass (Moster) | -0.069 | -0.016 +- 0.007 | NOTHING SURE LEFT 10 of 12 |
| the law and a true lean of -0.036 | -0.084 | -0.032 +- 0.006 | PART LEFT 11 of 12 |
| picture tilts that lean on gas share | -0.016 | +0.043 | TURNS ROUND 12 of 12 |

**Read the first row with care.** GSH1's rule was set on 128 real galaxies that have both a width and a measured curve. On a sky where the law is exact those galaxies would lean by about +0.035 too, the rule would follow, and GSH1's way would return zero. The real ones lean by -0.006 (GSH1 used -0.026). So -0.053 is what GSH1's way returns when **the widths** obey the law and only **the rule's galaxies** do not. In other words the test asks: did the 8,523 widths carry the trend, or did the rule bring it in from the galaxies with curves, whose slow edges are already on record as the resolved check?

Line widths can hardly tell the law from halos tied to star mass: 0.016 apart. Words assume a reading error of 0.0113.

## Meaning, fixed now
- **THE READING CAN MAKE IT:** the thousands of line widths are no witness of their own against the law: at one mass the law itself asks for narrower lines in gas-rich discs, and the trend came in with the rule. GSH1's word on line widths (BREAKS) may no longer be quoted without this lane. **It would not touch** the slow edges in measured rotation curves (GSH1's resolved check, A2, SWI2, SWI3) nor the companions (CGS1), which use no widths. It is no win for the law over halos.
- **THE READING MAKES PART OF IT:** the record's size is corrected, the witness stays.
- **THE READING DOES NOT MAKE IT:** ideas 551 and 562 to 564 are closed.
- Gates are Carl's decision; this lane moves none.

## Odds, written first
CAN MAKE IT 0.65, PART 0.20, CANNOT TELL 0.10, DOES NOT 0.03, TURNS ROUND 0.02. FRAGILE 0.5.

LWT1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
