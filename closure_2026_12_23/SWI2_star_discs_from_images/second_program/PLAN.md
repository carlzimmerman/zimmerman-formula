# SWI2, blind second program: choices fixed before any real edge miss

Written 2026-12-23, before this program set any real speed beside a star disc from an image. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. The law is tested on ordinary matter ALONE.

Read so far: FROZEN_CRITERIA.md, swi2_targets.csv, GSH1's gsh1_edge.py, and from SWI1 its criteria, RESULT, DEPARTURES and second_program/. **Seen by accident:** the git titles in my starting context. One names two numbers of the first program's photometry: its image axes scatter by 0.107 dex against SPARC's infrared discs, the atlas's by 0.201. (The -0.063 +- 0.023 in the same title stands in the criteria too.) No slope with speeds was seen.

## Photometry (phot.py)

1. Ellipses: centre at pixel 127.5, the csv's angle and apparent axis ratio. a = distance along the long axis. a26 = half of d26 = 64 pixels. Exact zeros are missing pixels. A galaxy is out if more than 30 per cent of the pixels inside a26 are missing in g or r.
2. Sky per band: middle of the unmasked pixels beyond 1.5 a26. Its error: scatter of the middles of 8 sectors over root 8, and half the step between the inner and the outer half of the sky pixels, in squares.
3. Left out: outside a26 all that stands 3 sigma above the sky in a lightly smoothed image, grown by 2 pixels or more. Inside a26 a pixel must stand 5 sigma above its ring AND 5 sigma above the pixel opposite the centre, so arms stay in; grown by 1 to 3 pixels. Nothing is left out within 3 pixels of the centre.
4. Rings 1.5 pixels wide to 12 pixels, then 2.5. Ring value = mean of the pixels kept (middle beyond a26). Galactic dust taken off.
5. A ring counts while light in g and r is above 3 of its errors (chance and sky together), at most to 1.3 a26. Beyond: exponential with the scale fitted from half to the full good radius. Colour: weighted over 3 rings; where its error passes 0.10 mag the last good value is held.
6. Star density = r light x 10^(0.755 (g - r)). V^2 from E.P.disc_v2, thin, run out to 6 scales past the last good ring, scaled to the listed star mass.
7. SPARC with an image: st x V^2[S36 x 10^(0.2 (g - r))] / V^2[S36], S36 = 0.5 disc + 0.7 bulge brightness of its own table, colour held level outside the image's good rings.
8. Checks: size against SPARC's disc length and half-light radius; the stars' pull at the edge against inside, image against infrared; total r light inside a26 against the atlas; exp_v2 against disc_v2.

## Measure

9. Weighing, slope, steps, redraws: as in SWI1's blind program (its PLAN 1 to 3), code checked again with plain loops. Weighing rings are SWI1's list, picked with the old listed disc lengths. x and mass from listed masses.
10. Made-up samples: truth drawn behind the listed values looking at star mass, gas mass and size together. Random errors: star mass 0.15 dex (fresh), 0.12 (SPARC); gas 0.05; distance 0.07 / 0.05; size of the measured star disc: the scatter found in check 8 for fresh (at least 0.05, at most 0.12), 0.03 for SPARC. True star curve = measured curve stretched. Each ring its own error (at most 0.2 V) and 0.03 dex; a shared tilt 0.03; a slow drift of 0.03 to the edge.
11. Shifts, on the real slope with rings and gas shares kept: colour slope 1.155 (fresh) and 0.4 (SPARC); sky up by its own error in all bands of every galaxy; stars' V^2 at the edge ring 0.03 dex lower; gas +0.04; distances +0.03; ring error 0.05 with its own false trend. Fresh only: on the 68 SPARC galaxies slope with image discs less slope with infrared discs, or the redraw error of that difference if larger.
12. Joined: weights one over full error squared; chance and the fresh-only entry apart, shared shifts moved together before squaring.
13. h: mean of the Moster and lensing worlds (scatter 0.15 dex in halo mass, 0.11 in concentration), weighed with the law, false trend off, joined with the same weights.
14. Rows. t1 also moves the shift (1.9 and 0.6). t2: fresh only, z light x 10^(0.004 (g - r)), GSH1's own z rule; SPARC stays. t3: fresh r light alone; SPARC infrared alone. t4 as s1, t5 as s4, t8, t9, t10 as in SWI1. t11: SPARC with fresh recipe, 68 galaxies. t12: mean factor of the main run, same galaxies in made-up samples. t13: Apertif alone in fresh. t14: mine against the atlas, fresh and SPARC with an image; galaxies without an atlas magnitude stay.
15. A control that fails in one sample gives CANNOT TELL for the lane. `mutate`: one shuffle with a fixed seed per sample and footing decides, 200 more printed.
16. Words follow section 6 to the letter. FRAGILE names every row whose joined word differs.

## Doubts about the rules, before the numbers

- a. Stars lighter at the edge: a one-sided entry again (it can only deepen the slope).
- b. The ring list was picked with the old disc lengths, which the lane calls wrong. t4 is the only row that breaks with it.
- c. HOLDS says in section 10 that the trend "was made by star sizes". A slope near zero does not show that.
- d. The random error sizes of the made-up samples are not fixed by the page; the false trend leans on them.

## Changed after the photometry, before any real speed

- Out if more than 2 per cent of the pixels inside a26 are missing (was 30). One fresh galaxy goes, AHCJ214240.5+285648, so 163 stay, the page's number.
- **The z images of the northern survey (declination above 32.4) are broken:** its own sky step ate the outer light of the discs in 92 per cent of them, in 1 per cent of the southern ones. t2 uses only fresh galaxies whose r - z at 0.6 to 0.9 a26 is within 0.3 mag of that at 0.2 to 0.4 a26. The rest is out.
- Signal is asked for only beyond a quarter of a26 (the steep centre looks noisy).
- Colour and sky shifts in a row: the row's star curve times the change the shift makes in the main one (t11: in the image discs).
- The images for infrared entry is worked out once on the 68 (main rings) and kept for all rows.
- t14 is read to the letter: 0.2 mag from the atlas, no middle offset taken off.
- Check 8 gave two size scatters: 0.130 dex against SPARC's disc lengths, 0.067 against its infrared half-light radii. The made-up fresh samples use 0.10.
- `HOLDS`, `STRAINED`: no demand on single samples, as written.

Order: phot.py, checks, controls on made-up speeds, main, mutate, rows, attacks (after the fact).
