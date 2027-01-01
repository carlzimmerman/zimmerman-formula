# LBL1, rule M, frozen page: "each must be able to hold the other", galaxies in a cluster

Information only; adopts nothing; no gate word moves; kappa = 1/2, the ratio 5.41 and L* are FITTED. Alt only (a0 = 3490.54 (km/s)^2/kpc). Footings never pooled.

**This is one more version of the joining rule, made after failures were seen.** LTS3's LAST_VERSION.md allows a further one only for a new physical idea. The idea here: two cold bits can come to share a halo only if each is too slow to climb out of the other's. Whether that is new enough is Carl's to say, not this page's. A pass counts for less than a first version's would.

Written before any run of it; only a check of the program was made (checks_m.out: no mass was read). The main page of LBL1 was frozen before; none of its graded outcomes had been read when this was written. No change after an outcome.

## The rule

States, forces, the energy, rates of meetings, the drag q = 0.15 and the bodies are those of LTF1's RULES.md, set P. y_k is the depth of push of halo k at the place, on spheres (yg, yc there), for a pair the mean of its two bits. w is the speed of the two against each other.

- a. Two calm bits of the same halo: w' = 0.85 w, whatever w is.
- b. Calm bits of two halos: nothing, unless w^2/2 < the smaller of y_j and y_k. Then w' = 0.85 w, and the one whose height falls more goes over, if it falls.
- c. A broken bit and a calm one of k: nothing, unless w^2/2 < y_k and w < 375. Then w'^2 = (0.85 w)^2 - 4 max(H_k, 0), and the broken one settles in k; if that is below zero, nothing.
- d. After each round: a G bit outside the outermost sphere where D1 >= D0/2 becomes broken. Nothing else breaks. Two broken bits: nothing.
- e. Gone: held, who may join, at rest, 750 km/s, breaking by strangers, set P's 0.2.

**Read by me where the rule is silent.** Loose charge of the cluster has no halo: with a calm bit it counts as "two halos", its depth yl(R), and nobody goes over; with a broken bit nothing happens. A partner in another galaxy: two halos, depth as that of the bit (for a C bit: the mean depth of this galaxy's G bits), nobody goes over. The cluster's partner is never changed, as in RULES.md. Of "C and C" the partner's motion is not asked.

## Runs and lines

Program lbl1m.py (lbl1.py with this rule added). 8,000 star bits, **10,000 cold bits** (LTF1: 80,000), l = 6, 5 billion years. Galaxies 1e11 and 3e10; alone, round500, o1500_300, o1000_150; draw 1, then draw 2 if the time allows. The word is given on complete draws.

Reading: mass inside 4/3 Re, mean of the last five outputs, log10 of cluster over alone, same rule and draw.

- **Alone:** within 0.02 dex of orig (RULES.md) alone with the same draw. (With so few bits orig itself sinks by 0.02 to 0.03 from its start, so the start is told but is not the line.)
- **Each of the six orbits: the mean of its draws from -0.035 to +0.045.**
- **HOLDS:** both. **BY A HAIR:** the worst orbit is out by 0.015 or less, which is the noise of a run with so few bits. **MISSES:** further out, or the line for alone is missed.
- **Sabotage Mmut** (in b and c the condition is dropped for the cluster's charge, so it drags G bits at any speed), 1e11 o1000_150 and 3e10 round500, draw 1: must leave the lines on both. If not: no word.

**Not asked here:** growth of a halo, round clusters, two halos falling together, satellites, set J. A HOLDS says only that galaxies inside a cluster keep their inner mass.

**Seen on paper before the runs.** Y_k at a place is the climb from there to the edge in the whole pull. So c says: a broken bit settles on a bit at rest only if its own motion could not carry it past the edge. Whatever falls in from outside the edge arrives with more than that. By c alone a halo at rest takes in nothing from outside. And in b, once the smaller of two kinds has D below D0 everywhere, its y is nil and b stops, while d lets it go only when D is below D0/2 everywhere: a rest of a few to ten per cent of a second kind can stay.

**Expected:** HOLDS 0.55, BY A HAIR 0.20, MISSES 0.25 (more likely too heavy than too light: nothing is broken by strangers any more). Sabotage refused 0.97.

Termination line: LBL1 rule M; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
