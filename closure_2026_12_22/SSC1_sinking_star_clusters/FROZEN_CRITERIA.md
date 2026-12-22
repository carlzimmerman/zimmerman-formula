# SSC1 frozen criteria: how fast do star clusters sink, and what does that say about the extra pull?

2026-12-22. Committed alone, before any program and before any distance or brightness of a cluster of this galaxy was read.
Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled.

## 1. Question

A heavy star cluster moving through a galaxy drags a wake behind it and sinks. How fast depends on what makes the extra pull:

- **L, the law on ordinary matter alone** (g^2/(a0+g) = g_N, no outside pull, field without delay): only the stars make a wake, but the law strengthens
  the pull of the wake and of the cluster. Sinking is fast inside the stars and stops outside them. This is form B's static equation.
- **H, a cold halo that can move**: same total pull at the start, but the extra part is made of material that makes a wake too. The halo is the law's own
  profile for this galaxy, so that L and H have the same rotation curve and stellar speeds.
- **S, a stiff extra field**: same total pull, nothing but the stars makes a wake, and the wake pulls with Newton's strength.

Rotation curves cannot tell the three apart. Sinking can.

## 2. The galaxy

NGC 5846-UDG1: stars 1.2e8 Msun (M/L_V 2), Sersic index 0.61, effective radius 1.9 kpc, distance 26.5 Mpc (Danieli et al. 2022, arXiv:2111.14851). It
moves at 455 km/s relative to NGC 5846, so it may not belong to it. Star speeds 17 +- 2 km/s (Forbes et al. 2021); the clusters move faster, 29.8 +6.4 -4.9
(Haacke et al. 2025, arXiv:2504.03132).

**Data.** Primary: Bar, Danieli and Blum 2022 (arXiv:2202.10179), figure 2: 33 clusters within two effective radii brighter than V = 25, about one of them
an intruder, given as the mean projected distance and the number in each brightness bin. Second, information: the 20 confirmed clusters of Haacke et al.,
table 2, whose faint ones were found mainly near the middle.

**Not blind.** Read before this: that bright clusters sit closer in; that halo fits to it want a light halo (about 1e9 Msun; Liang et al. 2024,
arXiv:2304.14431); how Bar et al. simulate. Not read: any distance, brightness, bin mean or bin number. Hand estimate for a cluster of 1e6 Msun at 2 kpc:
about 9 Gyr in a halo, 1 to 2 Gyr under L.

## 3. Method

1. **Wake simulation** (graphics chip, own code): live stars, live halo in H, one heavy cluster on a circular or an elongated orbit, the law solved on a
   grid in its QUMOND form, the same code for L, H and S. It measures how fast the cluster sinks, and where it stops.
2. **Fast model**: orbits of all clusters in the same pull for 10 Gyr with a friction formula (Chandrasekhar's; in L with the law's strengthened pull),
   with one factor and one stopping radius per world taken from step 1, never from the data. Clusters pull on each other. Masses are 2 x V light, fixed.
3. **Start**: the same distribution for all brightnesses, the stars' shape stretched by a factor s in {1, 1.5, 2, 3}; s is free in each world.
4. **Compare** the mean distance in each brightness bin, within two effective radii, with the same number of clusters per bin.

**Known answers, before the data are read.** K1: the grid solver returns the law's pull of a sphere within 2 per cent between 0.5 and 5 kpc. K2: without a
heavy cluster the stars keep their half-mass radius within 5 per cent for 3 Gyr in each world. K3: in S and H the measured sinking agrees with the usual
formula within a factor 1.5. K4: the fast model repeats the simulated tracks: time to half the starting radius within 25 per cent. K5: planted data
from L, H and S come back: how often the right world is preferred (the power). If K1 or K2 fails, no word is given.

## 4. Words, per footing

- For each world, at its best s: p >= 0.05 HOLDS; 0.0027 to 0.05 STRAINED; below 0.0027 FAILS (three bins, one free number).
- Between two worlds: a difference in -2 ln L of 6 or more: the better one is PREFERRED; else CANNOT TELL.
- FRAGILE if a word changes in any one of: Coulomb logarithm x 0.67 or x 1.5; masses x 1.3 (lost since birth); 8 or 12 Gyr; no pull between clusters;
  distance 10 per cent smaller; no stopping radius.
- **Nucleus, printed beside it, no word of its own:** this galaxy has no bright nucleus. The mass that has sunk to the middle (within 0.1 kpc) is given for each
  world; if in more than 95 per cent of runs it is above 3e6 Msun, the world is marked WOULD HAVE A NUCLEUS.
- An ordinary halo of 1e9 to 1e10.5 Msun (NFW, usual concentration) is run beside them as information.

Whatever the word, one galaxy cannot establish or rule out a theory by itself. L failing would count against the static equation of form B, not against its
written rules on what a halo is; L preferred would not confirm the theory.

## 5. Odds written beforehand

L preferred over S 0.35; L FAILS 0.20; L and H CANNOT TELL 0.55; at least one word FRAGILE 0.75.
