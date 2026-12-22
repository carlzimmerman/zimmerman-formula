# MFG1 frozen criteria: do star clusters in many faint galaxies sink as the law says, as a movable halo says, or hardly at all?

2026-12-22. Committed before any cluster distance of this sample was looked at. Follows SSC1 (one galaxy, NGC 5846-UDG1: law and movable halo both fit, a stiff field did not).
Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled.

## 1. Question and worlds (as in SSC1)

- **L**, the law on stars alone (g^2/(a0+g) = g_N, no outside pull, field without delay): only stars make a wake, the law strengthens it. Form B's static equation.
- **H**, a cold halo with the same total pull that can move and makes a wake too.
- **S**, the same total pull from something stiff: only the stars make a wake, with Newton's strength.

All three have the same rotation curve. SSC1 ended with: in L clusters stop short of the middle, in H they build a nucleus. The first long simulations of this lane (made before these
rules) show that this is true only for galaxies with a flat middle such as UDG1. In a dwarf with the usual profile a cluster under L goes nearly all the way in. What still separates the
worlds is speed: L is fastest inside the stars and stops acting outside them, H is slower but acts everywhere, S is slowest.

## 2. Sample

Old star clusters in nearby dwarf galaxies seen by the Hubble telescope: Georgiev et al. 2009 (J/MNRAS/392/879 and 396/1075) and, for galaxies not in there, Sharina et al. 2005
(J/A+A/442/85). Kept: colour (V-I)0 from 0.7 to 1.0 (Georgiev's own blue clusters; redder ones are mostly background galaxies), M_V -6 or brighter, stellar mass of the galaxy 1e6 to 1e9
Msun. Left out: Holmberg IX (a young tidal dwarf) and galaxies missing from the Updated Nearby Galaxy Catalogue. That gives **86 clusters in 31 galaxies**. Distances, light and sizes of the galaxies: that catalogue
(J/AJ/145/101) and ELVES (J/ApJ/933/47). Where ELVES has no size: 0.92 x half the Holmberg diameter x sqrt(b/a), which repeats 139 ELVES sizes with a scatter of 0.22 dex; stellar mass
log L_K - 0.36, scatter 0.37 dex. Both scatters are carried in the predictions. Cluster mass 2 x V light, fixed.

**Not blind.** Known: SSC1's result; the general statement that bright clusters of dwarfs often sit in the middle; the Euclid statement for Perseus dwarfs that half of the clusters lie within about 1 to 2
effective radii; the five clusters of the Fornax dwarf (not in this sample). Seen before these rules: masses, sizes and cluster brightnesses of this sample. A program used the listed distances
only to form their ratio with the normalised distances (galaxy sizes; not used further, because the two papers disagree). **Not seen: any distance of any cluster of this sample**, by eye or in a summary. The sections
of the papers that discuss distances were left unread.

## 3. Method

1. Wake simulations (SSC1's program) for typical dwarfs, up to 10 or 12 Gyr. They set the friction factor of each world and, in L, where and how far the friction weakens near the middle.
2. Fast orbits for 10 Gyr on a grid of galaxies (mass, radius), cluster masses and start sizes. Stars: Sersic 0.8, the median of 1,589 MATLAS dwarfs. Clusters do not pull on each other.
3. Start: an exponential distribution of s effective radii, s in {1, 1.5, 2, 3, 4.5, 6.5}, the same s for all galaxies and cluster masses, free in each world.
4. Distances are measured from sky positions (catalogue centre of the galaxy). Every prediction is blurred by a centring error of 0.1 effective radii along each axis, by the errors of mass and radius, and cut to
   the camera's field. A share c of 0 to 0.4 of the clusters fainter than M_V = -7.5 may be stray objects spread evenly over the field; c is free in each world.
5. **Main comparison: clusters farther than 0.15 effective radii only.** Nearer than that a nucleus may have formed in place, and in H arriving clusters merge into one. So the middle
   is not used here, in any world.

**Known answers, before the distances are opened.** K1 the friction formula repeats the wake runs of dwarfs: time to half the starting radius within 25 per cent in at least three of four runs per world. K2 the stars keep their
half-mass radius within 5 per cent. K3 made-up samples from each world come back: power and share of wrong words are printed. A world pair whose made-up samples are told apart in less than half of the cases is marked LOW POWER.

## 4. Words, per footing

- **Each world**, at its best s and c: chi-square of the counts in 3 cluster-mass bins (below 1.5e5, to 4e5, above) and 4 distance bins (0.15 to 0.5, to 1, to 2, above 2 effective radii), graded with made-up samples that are fitted the same
  way: p >= 0.05 HOLDS; 0.0027 to 0.05 STRAINED; below FAILS.
- **Between two worlds**: difference D of the best -2 ln L (cluster by cluster). |D| >= 6 and the same sign in at least 95 per cent of 1,000 redraws of whole galaxies: PREFERRED; |D| >= 6 only: LEANS; else CANNOT TELL.
- **Middle, a word of its own**: every cluster seen outside with a predicted chance q to be outside stands for (1-q)/q partners that must have arrived in the middle. In L they stay separate (unless the long wake runs show that they meet), so their number is
  compared with the clusters seen within 0.15 effective radii; in H and S they may merge, so the number of galaxies with at least one is compared with the number of galaxies that show one. One-sided: if the world needs
  more than is seen with p below 0.0027, NEEDS MORE IN THE MIDDLE THAN IS SEEN; 0.0027 to 0.05, STRAINED IN THE MIDDLE; else FINE. More in the middle than needed is no failure (nuclei can form in place).
- **FRAGILE** if a word changes in any of: friction x 0.67 or x 1.5; hydrogen added to the pull and the friction; Sersic 0.6 or 1.1; stellar masses x 2 or / 2; radii x 1.25 or / 1.25; no strays; only M_V -7 or brighter; only lonely galaxies (tidal index
  below 1); only Georgiev's; without the richest galaxy (UGCA 86); any mixture of start sizes instead of one.
- Heavy clusters born closer in can imitate sinking (SSC1's weak point). A row with starts shrinking as mass^-0.2 is printed as information, without a word.

Whatever the word: L failing would count against form B's static equation in lonely dwarfs, not against its written rules on what a halo is; L preferred would not confirm the theory. Outside pulls are ignored in L; the row of lonely galaxies tests that.

## 5. Odds written beforehand

L FAILS or NEEDS MORE IN THE MIDDLE 0.45; H the same 0.25; S FAILS 0.30; L and H CANNOT TELL 0.40; H PREFERRED over L 0.30; L PREFERRED over H 0.15; at least one word FRAGILE 0.85.
