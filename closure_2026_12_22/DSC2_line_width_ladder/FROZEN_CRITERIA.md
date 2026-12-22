# DSC2 FROZEN CRITERIA: does the line of disc speed against mass bend, as halos say, or run straight, as the law says?

Written 2026-12-22, committed alone, before any forecast was compared with a line width. TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
Footings (canonical a0 = 9.36e-11, alt 1.13e-10 m/s^2) are never pooled.

## 1. Question

DSC1's lead of the law rests on SPARC, where a0 was set. Fresh galaxies tie. With thousands of discs the galaxy-to-galaxy scatter no longer matters and the SHAPE of the relation can be read: the law gives an almost straight line, halo masses taken from star masses bend it upward in the giants (0.05 to 0.2 dex between 10^10.5 and 10^11.5).

## 2. Data, all on disk

- Hydrogen line widths: ALFALFA (Haynes et al. 2018), W50. Tilts and colours: SDSS axis ratios (Durbala et al. 2020) and, independently, the Siena Galaxy Atlas 2020.
- **Star masses** on SPARC's scale from the atlas's r light and colour (`apf1_light.out`, 0.5 per unit of 3.6 micron light); gas 1.33 M_HI.
- **Width to speed**, from 44 galaxies with both (12 SPARC, 32 Apertif; no forecast enters, `dsc2_width.out`): log V = log W50/(2 sin i) - 0.046 at 150 km/s, slope 0.896 +- 0.028. The two samples agree within 0.002 dex.

**Used:** ALFALFA code 1; line quality S/N x sqrt(W50/200) at least 12 (does not favour narrow lines at given flux); distance beyond 15 Mpc; tilt 45 to 80 deg from SDSS, both tilts within 8 deg; W50 error below 20 per cent; atlas star mass. About 3,700 discs, some 260 above star mass 10^11. SPARC and Apertif galaxies used in the calibration are left out.

## 3. Measure

Each galaxy: y = log10(V) - forecast at r = 1.10 hydrogen radii (radius from M_HI, Wang et al. 2016), stars' and gas's own V^2 = 1.12 and 1.28 times a point's (medians on SPARC). Median of y in steps of 0.25 dex in ordinary mass, 10^8.5 to 10^11.75, at least 20 galaxies.

**Errors in star mass** (0.12 dex) move galaxies along a steep relation. Every model alike is averaged over the true star masses a galaxy of that measured mass can have, given how many galaxies of each mass the sample itself holds.

**Models:** the law, and DSC1's four halo models (count; moster and behroozi with scatter averaged; lensing round blue galaxies), unchanged.

**Common errors, free within priors:** star mass scale 0.10 dex and its drift with mass 0.03 per factor ten; gas 0.04; distance 0.02; width to speed: its own fitted errors; halos also mass 0.10 and concentration 0.05. Each step also 0.008 dex for what is not modelled. G = chi^2(halos) - chi^2(law).

## 4. Words, per footing

40 made-up samples per truth, as in DSC1. **LAW NEARER**: G > 10 and above 97.5 per cent of samples with those halos true. **HALO NEARER**: G < -10 and below 97.5 per cent of samples with the law true. Else **CANNOT TELL**.

| lane word | when |
|---|---|
| **STRAIGHT, LAW LEADS** | LAW NEARER than all four |
| **BENDS, HALOS LEAD** | at least one HALO NEARER |
| **CANNOT TELL** | else |

Beside it the law alone: **FITS** if its chi^2 lies below that of 97.5 per cent of samples with the law true, else **DOES NOT FIT**.

**FRAGILE** if a variant gives another lane word: v1 SDSS star masses (McGaugh); v2 (Taylor); v3 tilt from the atlas; v4 tilt 60 to 80; v5, v6 ring at 0.7 and 1.4 times the radius; v7 distances x1.039 (H0 67.4 for 70); v8 above 10^9.5 only; v9 below 10^11 only; v10 drift of the star scale 0.09; v11 width rule from SPARC alone, v12 from Apertif alone; v13 blue galaxies only (g-i below 1.1).

An independent agent repeats it blind. Another lane word there: NOT REPEATED is added.

## 5. Meaning, fixed now

- **STRAIGHT, LAW LEADS:** the lead does not rest on SPARC. Still no proof against halos whose masses follow ordinary matter closely.
- **BENDS, HALOS LEAD:** then thousands of discs prefer ordinary halos to form B's law; the record must say so wherever it uses disc speeds for the law.
- **CANNOT TELL:** disc speeds do not choose; that closes the road.

## 6. Known before freezing

DSC1 (law leads, fragile; tie without SPARC), APF1, SYN2 (fastest discs pull 0.158 / 0.078 dex harder than the law). From the literature: the relation of baryonic mass and line width is close to a straight line of slope 3.3 to 4 (McGaugh 2012, Papastergis et al. 2016, Lelli et al. 2019). Star masses of the two scales differ by +0.27 at 10^7.5 to -0.04 at 10^11.
**Expectation:** the giants decide; the law too slow there by a few hundredths of a dex; lensing halos the hardest rival; CANNOT TELL as likely as a lead of either.
