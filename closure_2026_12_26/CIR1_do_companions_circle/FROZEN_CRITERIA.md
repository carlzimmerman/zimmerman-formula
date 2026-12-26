# CIR1: do companions on opposite sides of a galaxy move together, or against each other?

Frozen 26 December 2026, before any direction of motion was formed from the real lists. Only numbers of pairs have been counted.

## 1. The question
Two published papers say that companions on opposite sides of a big galaxy move in ways that ordinary dark halos do not give. They say opposite things about different galaxies.
- **Claim A (2014, lone galaxies).** Ibata, Ibata, Famaey and Lewis, [arXiv 1407.8178](https://arxiv.org/abs/1407.8178): of 22 pairs of small companions within 8 degrees of exactly opposite, 20 move AGAINST each other, as on a turning disc. Recounts with the same rules on SDSS: 20 of 23 ([Cautun and others](https://arxiv.org/abs/1410.7778)), 21 of 27 ([Phillips and others](https://arxiv.org/abs/1505.05876)); both of those papers take it for chance.
- **Claim B (2024, rich systems).** Gu, Guo, Cautun and others, [arXiv 2401.10342](https://arxiv.org/abs/2401.10342): the two heaviest companions of galaxies of 10^11 to 10^11.5 suns in stars, on opposite halves of the sky, move the SAME way in 64.9 per cent of about 406 pairs, where two simulated skies give 54.8 and 55.3 per cent.

Both rest on SDSS alone. DESI has measured many more redshifts since. No repeat with DESI was found in three web searches on 26 December (a gap in the search is possible). This lane repeats both claims on systems that SDSS could not have used.

## 2. The lists
- **List A** (`cir1_list.py`, `list.npz`): every galaxy with a measured redshift below 0.1: DESI DR1 (group catalogue v1.0, then all DESI galaxies), SDSS, the Siena atlas, 2MRS; the same galaxy once (8 arcsec, 500 km/s; DESI's redshift first). Star masses on the scale of the SDSS list of SUP2, which is that of the DESI group catalogue; 53 per cent have one, those without are nearly all faint. "SDSS had it": an SDSS redshift within 8 arcsec and 500 km/s.
- **List B** (`bgs.npz`): the DESI DR1 group catalogue v1.0, galaxies with their own redshift only (flag 0, or -1, which is an SDSS redshift), star mass LOGMSTAR.
- Distances: flat, H0 67.74, matter 0.3089, from the host's redshift. Speed of a companion: c (z - z_host)/(1 + z_host).

## 3. The rules
**Claim A.** Host: star mass 10^10.0 to 10^11.6 (the paper's brightness range), z 0.002 to 0.05; no galaxy with more star mass within 500 kpc on the sky and 1500 km/s; in the part of the sky where bright galaxies all have a star mass (within 0.4 degree of a galaxy of the SDSS list or 0.25 degree of one of the group catalogue); not inside another galaxy's ellipse. Companions: at least 0.4 dex lighter than the host, or with no star mass; 20 to 150 kpc; speed above 35.4 km/s and below 300 exp(-(R/300 kpc)^0.8) km/s. All pairs of a host's companions count.
**Pieces of discs.** DESI puts fibres on the arms of big galaxies, and a piece of a turning disc would copy the claim. Dropped: every object inside another atlas galaxy's ellipse (D26, more than 8 arcsec from that galaxy's centre), and every companion within 1.5 times the host's own ellipse.
**Wide form of A.** The same hosts to z 0.08; companions 20 to 300 kpc, 35.4 to 400 km/s.
**Claim B.** Host: star mass 10^11.0 to 10^11.5, z 0.01 to 0.15; no galaxy with more star mass within 1 Mpc and 1000 km/s; none within 0.4 dex of the host's within 500 kpc and 1000 km/s. Companions: star mass above 10^10.08, 100 to 1000 kpc, 35.4 to 1000 km/s. Only the two heaviest: one pair for each host.
**Angle.** Seen from the host, how far the second companion is from the point straight opposite the first: 0 is opposite, 180 is the same direction.
**New.** A: at least one of the three redshifts was not in SDSS. B: z above 0.065 (the paper's limit), or at least one of the three was not in SDSS. The verdicts rest on new pairs only.
**Counts before the freeze.** A: 66 new pairs within 8 degrees. Wide: 2,877 new within 15 degrees, 11,270 at 60 to 120. B: 5,200 new systems, 2,130 of them within 90 degrees.

## 4. What is measured
1. A: the share of new pairs within 8 degrees that move against each other.
2. Wide: D = the share against at 0 to 15 degrees less the share against at 60 to 120. The host's own motion and an error in its redshift touch both alike and drop out.
3. B: the share of new systems within 90 degrees whose two companions move the same way.
Errors: hosts drawn again, and sky patches (15 degrees by 0.15 in the sine of declination) drawn again; the larger of the two.

## 5. What ordinary halos give
From two simulated skies put through the same rules, star masses by number density (`cir1_sky.py`, `cir1_forecast.out`): UniverseMachine on Bolshoi-Planck and TNG300, three viewing directions each.

| | UniverseMachine | TNG300 | the claim |
|---|---|---|---|
| A, within 8 degrees, against | 0.504 +- 0.014 | 0.455 +- 0.031 | 0.87 +- 0.07 |
| Wide, D | +0.002 +- 0.003 | +0.002 +- 0.008 | |
| B, within 90 degrees, the same way | 0.568 +- 0.007 | 0.524 and 0.532 +- 0.008 (z 0 and 0.18) | 0.649 +- 0.024 |

Turning discs of companions planted round 5, 10, 25, 50 per cent of hosts give D = 0.037, 0.069, 0.154, 0.258. With one galaxy in five unseen, as in DESI, B's numbers move by at most 0.007.

**The law of this programme** has no number on record for either claim, with or without cold dark energy. A row for information (`cir1_recoil.py`): if a big galaxy resisted being moved only with its stars and cold gas, its companions would shove it about more, and B's share would rise by about 0.03 (0.01 if it also carries hot gas). That is no larger than the difference between the two simulated skies, so B cannot decide it.

## 6. The words
lo and hi are the lowest and highest simulated sky; s is the measured error; the claim is c +- sc. For B, the claim is 0.10 +- 0.024 above the middle of the simulated skies.
- **REPEATED**: above hi + 3 s and above c - 2 root(s^2 + sc^2).
- **WEAKER THAN CLAIMED, ABOVE THE HALOS**: above hi + 3 s, but not the second.
- **NOT REPEATED**: below c - 3 root(s^2 + sc^2) and below hi + 2 s.
- **BELOW THE HALOS**: below lo - 3 s.
- **CANNOT TELL**: anything else.
- Wide, with s = root(error^2 + 0.006^2): **CIRCLING SEEN** if D > 3 s, **NONE SEEN** if |D| < 2 s (then a 95 per cent limit on the share of galaxies with a turning disc of companions), **BACKWARDS** if D < -3 s, else CANNOT TELL.

**FRAGILE** if any other fair choice in `cir1_rules.py` changes the word: for A and the wide form, ellipses (x 1, x 2, atlas galaxies inside an ellipse let back in), speeds, distances, redshift limits, host masses, companions' masses, two companions only, any sky, stricter loneliness; for B, star masses 0.1 lower and higher, loneliness in 2 Mpc and 2000 km/s, gap, distances, speeds, all companions, redshift limits, brightness in place of star mass, the survey's edge, heavier galaxies without a redshift, centrals only, DESI redshifts only. Where the simulated skies can take the same choice, they do. Two rows with pieces of discs left in are shown and have no vote.

## 7. Known answers to pass first
1. Signs drawn by lot give 0.5 everywhere, A and B.
2. A turning pattern given to one host in four is found.
3. On SDSS redshifts alone, claim A's rules find most of the 2014 paper's 22 pairs and about 20 in 22 against. (Old, published data; its outcome is known.)
4. On SDSS alone below z 0.065, claim B's rules give about the 2024 paper's 0.649. If they do not, that is said on the page, because the claim is then not what these rules measure.
5. A simulated box seen from its corner as a real sky, through the reading program, gives the box's own number.
6. A second program, written by another agent from this page alone, gives the same shares within one error.

## 8. What it will mean
- Claims repeated: ordinary halos, as simulated today, fail at how companions move, on new sky. That alone is no win for the law, which has no number here.
- Not repeated: one crack said to be in ordinary halos closes, and nobody here may use it any more.
- The result goes against or for all pictures by the same rule; no fitted number is involved.

Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
