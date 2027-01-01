# FLS1, frozen page: where does the floor of a small satellite end?

Written and committed on 1 January 2027, before any program of this lane is written and before any sum. Information only; it adopts nothing and moves no gate word. kappa = 1/2, 5.41 and L\* are FITTED. The vote is on alt (a0 1.1312e-10 m/s^2, 3490.54 (km/s)^2/kpc); canonical is shown beside it. Footings never pooled. Cold dark energy, never a particle.

## Why

- [CAN1](../../closure_2026_12_31/CAN1_the_candidate_on_one_page/THE_CANDIDATE.md) names the largest open part: how much cold charge each body has. A field galaxy wants 14 to 23 times the ordinary mass it shows, a small satellite about 100 times, up to 1,400.
- [FWT1](../../closure_2026_12_24/FWT1_threshold_weighs_faint_satellites/RESULT.md) found on 24 December that the push's threshold acts as a floor. Beyond 13.07 times sqrt(G M/a0), the "threshold radius", the cold charge of a body at rest pulls with a constant 0.0741 a0, the same for every body, so its cold mass grows as the square of the radius. On that floor the weight of a satellite does not depend on its stars. [SSP1](../../closure_2026_12_31/SSP1_satellites_with_their_measured_star_profiles/RESULT.md): the 26 satellites then move 1.20 [1.31] times as fast as the floor says.
- Read so, "how much charge" is one question: where the floor ends. For the Milky Way (6.6e10 Msun of ordinary matter, threshold radius 118 kpc) it has to end at about 140 kpc, 128 to 151 at one error of the measured mass, which is 1.1 to 1.3 threshold radii; without an end its mass inside 222 kpc comes out 3.0e12 against the measured 1.24 +- 0.19e12. For the 26 satellites only a lower bound can be read, since they are too fast even for a floor without end.
- **The bodies on which the end could be read were never used.** The end shows only in a body whose stars lie far outside its threshold radius and move slowly. The two best known, Crater 2 and Antlia 2, were left out by name when the satellites were chosen ([SDR1](../../closure_2026_12_24/SDR1_satellites_under_the_drag/sdr1_orbits.py), line 8), and every satellite lane since has used the same 26. Seventeen more bodies in the same table have a measured spread and were dropped by cuts on their orbits, which a sum at rest does not need.

## Not blind

Before writing this page I knew from the literature that Crater 2's stars move at about 2.7 km/s and Antlia 2's at about 6. By rough arithmetic of my own a floor without end gives about 11 and 18 for them, and a floor that ends at the threshold radius about 2.1 and 1.9. The same arithmetic put Canes Venatici I near the floor and Eridanus II a little above it. I have printed which bodies of the table have a measured spread, not the values, and I have not looked at the other new bodies.

## The bodies

From `_external_data/sdr1/lvdb_dwarf_mw.csv` as it lies on disk; nothing is fetched. A body counts if it is marked real and a galaxy, has a measured spread (not a limit) with an error under 0.35 of it (SDR1's cut, mean of the two sides), a half-light radius and a brightness. Left out by name, said now: the two Magellanic Clouds (discs with gas, held up by turning) and Sagittarius (torn apart at present). Nothing else is left out. At most 43 bodies. Three groups: **the 26** of SDR1, **the new ones**, and **all**.

Stars: 2 solar masses per unit of V light, as SDR1. Shapes and radii as SSP1: the measured Sersic index where the table has one, else the median of the measured ones; the round-equivalent half-light radius where the table has one, else the long-axis radius.

## The program

SSP1's own functions, read and not changed: the stars' layout, the cold charge at rest by the law with its threshold (FWT1's `rest`), the spread of the stars along the line of sight inside the half-light radius (LSS1's `spread`), and FWT1's grade. One thing is added: an end r_e of the floor, beyond which the cold mass stays as it is at r_e.

## Five rules for the end, none with a fitted number

- **A, the letter:** the floor ends at the threshold radius (RULES.md section 5; SSP1's body L).
- **B, no end** (SSP1's body F).
- **C, birth:** where the mean density of all the body holds falls to 200 times the cosmic matter density at z_f = 3 for a body brighter than M_V = -7.7 and z_f = 6 for a fainter one (HKR1; SSP1's body H).
- **D, the tide where the body is now:** the end is where the body's own pull over its radius, g(r)/r with the floor without end, falls to 3 times the Milky Way's pull over the body's distance, g_host(d)/d, d its distance from the Galaxy's middle today. The Milky Way is SDR1's `Host` for the footing.
- **E, the tide at the nearest pass:** the same with d the least distance on SDR1's path backward over ten billion years in the same host (`follow`, no drag, no Large Cloud), for every body with a proper motion in the table; for the others as D.

## The grade, SSP1's lines unchanged

G is the median of log10(measured spread / predicted spread) over a group. A body is "off" if measured and predicted differ by 3 or more of sqrt(error^2 + (0.1 predicted)^2). **A rule carries a group** if |G| is at most 0.10 and the number off is at most 3 in 26, in proportion to the group and rounded up.

**The vote, alt, all bodies:**
- **ONE RULE CARRIES THEM** if at least one of A to E carries all the bodies and also carries the 26 and the new ones each on their own.
- **NO RULE HERE CARRIES THEM** otherwise.
- **FRAGILE** is added if one of these rows gives the other word: stars 1 and 3 solar masses per unit of light; the long-axis radius; spreads lower by one error; 2 in place of 3 in the tide; a Galaxy of 8e10 Msun of ordinary matter; without the bodies whose host in the table is the Large Cloud.

## Read off, no vote

1. **The measured end of each body:** the r_e at which the predicted spread equals the measured one, if the measured spread lies between the predictions of A and B; otherwise "below the letter" or "above the floor". Given in kpc, in threshold radii and as cold mass over stars.
2. **What the end goes with.** The rank correlation of (measured spread / B's prediction) with three things named now: the distance today, the nearest pass, the half-light radius. Its chance value by 10,000 shuffles.
3. **The cold pull at the stars,** 3 sigma^2 / r - g_stars at r = 4/3 of the half-light radius, against that radius: the slope of the logarithms by least squares, its error by 2,000 resamplings. A floor says 0.
4. Canonical, all of the above.

## Known answers, before anything is read

- **K1.** For the 26, SSP1's numbers come back: body H G +0.078 with 3 off; body L 10.9 times too light with 18 off; body F as body H; canonical body H +0.117 with 4 off. To 0.002 in G, the counts exactly.
- **K2.** An end far outside gives body F, an end at the threshold radius gives body L, each to 0.002 in G.
- **K3.** The tide of a point mass m in a host of flat speed at distance d comes out as d (m / 3 M(d))^(1/3) to 1 per cent, on made-up numbers.
- **K4.** A body made with a known end gives that end back to 2 per cent.

If one fails the word is NOT EVALUABLE.

## Sabotage, written to separate outputs

- Measured spreads doubled: under B every group must have G above +0.10. Halved: below -0.10.
- The Galaxy 100 times heavier: under D the G of all bodies must rise by more than 0.10.

If one does not turn, the word is NOT EVALUABLE.

## Expected, written before

ONE RULE CARRIES THEM 0.15. A is known to fail the faint ones; B, D and E should fail Crater 2 and Antlia 2 and be too slow for the dense ones; C should come out as B. B carries the new ones taken alone: 0.35. The slope in item 3 negative by more than 2 errors: 0.8.

## What this page cannot say

- It is a sum at rest. A body whose charge was torn off on the way is not described, so a failure here is a failure of these five static rules for the end, not of the rules in motion.
- One program, not blind (see above). No second program is owed unless a word is to be quoted as firm.
- Small spreads are pushed up by double stars and by few stars; tides heat. The errors are the table's own.
- It says nothing about field galaxies beyond the Milky Way's own number, nothing about gas-rich or ultra-diffuse galaxies, clusters or mergers.

Termination line: FLS1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
