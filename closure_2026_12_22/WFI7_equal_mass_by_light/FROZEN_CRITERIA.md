# WFI7 FROZEN CRITERIA: do lone galaxies of equal star mass bend light as ordinary simulated halos do, and do blue ones bend it less than red ones?

2026-12-22. Committed alone, before any tangential shear round these lenses was printed or read. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) are graded separately, never pooled. "Cold" always means cold dark energy, never a particle.

## 1. Why
WFI2 (addendum A8): at equal star mass companions of lone galaxies move as simulated halos predict (1.02 and 1.06, +- 0.06), and blue galaxies pull 0.70 +- 0.03 times as hard as red ones (0.64 in the first program). That rests on companions, which can be missing or unsettled. Light needs no companion.

## 2. Not blind
**Seen before:**
- KiDS-Legacy north (623 square degrees) has been read many times. The old part (441) by RGX1, GAP1, KLG1, RAW11, LSI1 with lone KiDS or DESI galaxies. The part kept fresh until this morning (182) by FSK1 (red and blue centrals of 10.9 to 11.3: the law needs 2.75 and 1.20 star masses there), LVM1 (lone, 10.9 to 11.3), WGH1 and SUP1 (pairs).
- From these I expect 0.8 to 0.9 of the simulated signal in the middle class (WGH1: pairs 0.88 +- 0.13; LVM1: light sees 0.77 +- 0.07 of the halo that speeds ask for), and blue below red.
- **Nobody here has set the light of lone galaxies beside simulated ones of equal star mass.** No lane has read the classes below 10.9 and above 11.3 on the fresh part.
- For this file: counts, source weights, cross shear, the simulated signal, the law's signal (`wfi7_kids_forecast.out`).

**New sky.** Another lane (SUP2) is fetching DECADE shapes round DESI galaxies outside KiDS. No lane has read a shear there. If they arrive, **they give the final word** (section 7).

## 3. Lenses
DESI DR1 BGS group catalogue, star masses and labels repaired (WFI2 addendum A5, copy ML), measured redshift. WFI2's lone rule: no measured galaxy above the host's log star mass less 0.15 within 1 Mpc and 1500 km/s, no unmeasured target brighter than the host within 300 kpc.

| class | log star mass | redshift (galaxies that could break the rule are seen that far) | KiDS red / blue | fresh part | read by no lane |
|---|---|---|---|---|---|
| light | 10.6 to 10.9 | 0.05 to 0.20 | 5,856 / 3,750 | 2,671 | 2,271 |
| middle | 10.9 to 11.2 | 0.05 to 0.25 | 8,288 / 3,002 | 3,353 | 253 |
| heavy | 11.2 to 11.7 | 0.05 to 0.30 | 5,845 / 1,025 | 1,954 | 1,153 |

## 4. What they are set against
- **Simulated halos:** UniverseMachine on Bolshoi-Planck (z 0.19), star masses matched to the sky's by number per volume inside each class's redshifts, sky area 2720, all lengths and masses with H0 70, galaxies loaded from log 9.0. Same lone rule, 80.4 per cent with a measured redshift at random (4 draws, 3 lines of sight). Weighted to the star masses of the sky's lenses. Signal: each halo with its own mass and concentration (NFW, smooth edge at 2.6 virial radii), stars as a point, satellites inside their hosts, all other halos above 10^10 within 3.5 Mpc across and 20 Mpc/h in depth. No colour enters.
- **The law** g^2/(a0+g) = g_N fed by N star masses, 1.15 to 2, cut at 1 Mpc, plus the same simulated surroundings.

## 5. Measure
KiDS-Legacy shapes, sources behind z + 0.2, LVM1's factor for source redshifts and shear bias at each lens's redshift, 60 random points per lens in the same patch of sky, divided by the lenses' own source weights (WGH1, A1). Rings 60 to 300 kpc (seven); four more to 1 Mpc.
- **a_c** = signal over simulated signal in class c, least squares over the seven rings, weights from the cross shear.
- **f_light** = plain mean of the three a_c. **Trend** = their slope with log star mass. Chi-square of the shape per class.
- **R** = blue over red at equal star mass: both against the same colour-blind simulated signal, each at its own star masses; one R for the three classes by least squares. Turned into halo mass by giving simulated galaxies colours tied to halo mass.
- Errors: larger of jackknife (20 patches) and bootstrap over lenses. For f also 3 per cent calibration, half the range over the ways to draw a halo, half the difference between areas 2600 and 3000.

## 6. Words, on KiDS
C = own errors of the a_c, plus 0.05 in each class for the simulation, plus 0.04 common to all. chi-square_H: the three a_c against 1. chi-square_L: against the law, best N from 1.15 to 2.

**All galaxies, per footing:**
- **LIGHT SAYS ORDINARY HALOS:** chi-square_L - chi-square_H of 9 or more, chance of H above 0.01, f_light within 0.85 to 1.15.
- **LIGHT SAYS THE LAW ON PLAIN STARS:** chi-square_H - chi-square_L of 9 or more, chance of L above 0.01.
- **NEITHER:** both chances below 0.01.
- **CANNOT TELL:** anything else.

**Colours, one word:** **BLUE PULLS LESS IN LIGHT TOO:** R + 3 errors below 1. **NO DIFFERENCE:** R + 2 errors reaches 1 and R - 2 errors is above 0.70. **CANNOT TELL** otherwise.

**On this sky the word is a first word.** The fresh 182 square degrees alone, and the lenses read by no lane, are graded beside it by the same lines. If the fresh part gives another word: NOT THE SAME ON FRESH SKY is added.

**FRAGILE** if a counted row changes the word. Rows: sources behind z + 0.3; no calibration factor; halos cut at the virial radius with the light ones counted nine times (all matter of the box); area 2600; area 3000; 0.1 dex more scatter in the simulated star masses, matched again; lone by 0.5 dex on both sides; lenses weighted by one over their chance of a redshift; DESI redshifts only; without 60 to 95, without 95 to 190, without 190 to 300 kpc; all rings to 1 Mpc; nearer half; farther half of each class. Reported, not counted: 0.2 dex more scatter; old sky.

**Forecast** (no shear read): noise on the a_c 0.09, 0.05, 0.03, on f_light 0.035, on R 0.07. The law reads 0.84, 0.70, 0.44 (canonical, N 2) and 0.92, 0.76, 0.48 (alt), at N 1.15 0.63, 0.52, 0.33 and 0.69, 0.57, 0.36. So the test can tell halos from the law, best among heavy galaxies; it cannot tell R 0.70 from 0.60. The surroundings add 1 per cent or less within 300 kpc.

## 7. New sky (DECADE), if the shapes arrive
Same classes, rule, rings, simulation, law, lines and rows (those that exist), KiDS cells cut out. Shapes over their published response per distance bin; a source counts if its bin's mean redshift is more than 0.2 behind the lens; the bending strength is averaged over the bin's published redshift distribution, or if only means can be had, over a stated shape, with the difference between two shapes added to the error. The details, with their checks, go into an addendum committed before the shear is read. The blocks come in random order, so a part is a fair sample; it is graded when the fetch has ended, or on what is there when this lane closes if the noise on f_light is 0.08 or less. **Its word is the final one.** Otherwise the KiDS word stays, marked "on sky read before".

## 8. Checks before the reading
(a) The simulated signal planted source by source: a_c = 1 within 0.02 in every class. (b) Cross shear: f_x zero within 3 errors, chi-square over classes and rings p above 0.01. (c) Random points in place of the lenses, against the other half of the random points: zero within 3 errors, and the word must not be ORDINARY HALOS (the check that must fail). (d) No ring with more sources than round random points by over 3 errors. (e) Lone share, simulated against sky, within 0.05 per class (seen: 0.43, 0.58, 0.79 against 0.44, 0.60, 0.80). If (a) to (d) fail: NOT EVALUABLE until understood in the open.

## 9. What may be said
- ORDINARY HALOS: two ways of weighing that share no companion agree. Halos holding what fell in are also what the framework's cold field is meant to give; this does not choose between that and standard cosmology, and it does not favour the law.
- Gas blown out of halos can take up to 16 per cent of the mass out of these rings. A reading of 0.85 to 1 is what ordinary halos with that would give, so f_light is not a clean test of the simulation at that level.
- R below 1: the law on what is seen gives 1 at equal star mass, and more if blue galaxies hold more cold gas. So R below 1 counts against it unless star masses of the two colours are off by the same factor.

**Expected, written now:** ORDINARY HALOS 0.65, NEITHER 0.2, CANNOT TELL 0.15, LAW below 0.01. BLUE PULLS LESS 0.8. f_light 0.90, R 0.65.

Termination line: WFI7; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
