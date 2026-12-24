# Open angles on Gaia DR4 wide pairs, with forecasts

Forecasts only: no real pair's scaled speed was formed here. Real pairs lend separation, brightness, distance, error; every speed is made up. Programs: `counts.py`, `fisher.py`, `fisher2.py`, `power2.py`, `power3.py`, `wdcount.py` (this folder).
Assumed boost: speeds times 1 + 0.15/(1 + gN/1.5 a0), which is +0.114 on average for pairs below a0 = 1.2e-10. This is a stand-in, not the law's own shape on either footing. Error of a middle speed: 0.71 / sqrt(N). All powers are statistical; common errors of 2 to 4 % come on top.
Weak-pull pairs (below 1.2e-10): U 1,473 of 7,416; R 2,208 of 13,111.
"Work" is a rough grade: small, middle, large.

| rank | angle | power | sturdiness | work | done before |
|---|---|---|---|---|---|
| 1 | hidden slow stars from star-by-star epoch positions | names the doubt at about 7 errors | high | middle | screen DR4EA1 stopped, never read |
| 2 | orbit-size law taken from positions | moves the prediction by 1 to 5 % | high | small | RAW2 only; outside teams |
| 3 | wide against close pairs matched star by star | 7.0 errors | middle | small | outside, unmatched |
| 4 | speeds and directions fitted at once | 6.9 errors, against 5.5 | middle | middle | outside (Eckert, Fung) |
| 5 | wide pairs with one solved inner orbit | about 4 errors | middle | large | not for gravity |
| 6 | brightness of the two stars against one track | sees 45 % of slow stars at best | middle | middle | splits in DR4HC1, DR4TS1 |
| 7 | white dwarf with ordinary star | 1.9 errors | high | middle | not found |
| 8 | inward against outward motion | one-way share to 2 to 3 % | high | small | not found |
| 9 | pairs with precise ground RVs | 3 errors need about 1,000 pairs | middle | large | WBRV1 (Gaia RVs) |
| 10 | edge of the spread | 6 against 31 pairs | low | small | DR4TS3, UNB1 |
| 11 | twins | 2.8 errors | middle | small | WBMQ1 |
| 12 | shapes and sides, positions only | none for a constant boost | high | small | outside |
| 13 | 30 to 200 kAU | 2.6 errors in U | low | large | DR4UX2 |
| 14 | giants with star-quake masses | 2 errors for 200 pairs | middle | large | not found |
| 15 | above and below the plane, toward and from the centre | none | | | WBEFE1, DR4AN1 |
| 16 | bend of the wide orbit itself | S/N 0.2 | | | EPRV1 (RVs) |
| 17 | old catalogues, long baselines | none for the wide orbit | | | |
| 18 | inside 50 pc | 2 weak pairs | | | |

## 1. Hidden slow stars, star by star
- **Measured:** acceleration of each star of U from DR4 epoch positions. **Why:** WBJ3 needs a hidden star in 0.14 of U's pairs on inner orbits over 30 years; WBJ4's motion changes cannot see them. An acceleration can.
- **Data:** already on this computer: 14,375 stars, **both stars of 7,187 of U's 7,416 pairs** (`real_research/data/widebinaries/dr4ea1/raw`; only the ids in the manifest were read). The fetch stopped on 9 December for lack of disk space.
- **Power:** error about 7.75 x motion error / 5.5 yr, near 0.02 mas/yr2. Of slow stars that kick the pair by 0.5 to 3 circular speeds 43 % are seen at 4 errors in U (22 % in R). A share of 0.14 then gives about 430 flagged pairs; a false-alarm rate of 2 % per star gives about 290. With that rate known to 20 % the difference is near 7 errors; at half the ideal sight about 3.5.
- **Can fool it:** the false-alarm rate. The field stars and controls meant to set it are NOT fetched. RUWE cut already removes some.
- **Before use:** Carl decided on 5 December "full run only", no interim look. Reading these files needs a new decision, or the rest of the fetch (about 25,600 stars).

## 2. Orbit-size law
- **Measured:** how many pairs there are at each separation, from positions only, with the cuts undone. **Why:** a pair seen at 15 kAU is near its farthest point more often when large orbits are rare, so it should look slower.
- **Seen here:** U's raw slopes are 1.53 +- 0.08, 1.82 +- 0.07, 2.80 +- 0.13 at 2 to 4, 4 to 10, 10 to 25 kAU; R's 1.44, 1.82, 2.42. The pipeline uses 1.6 everywhere.
- **Size:** Eckert's law (1.4 to 1.8) lowers Newton's middle speed below a0 by 1.0 to 1.5 %; the raw slopes by 4 to 5 %, which is an upper limit, since cuts on chance and error steepen them. Above a0 nothing changes. **Direction: the pairs' excess over Newton GROWS**, by 0.01 to 0.05 against a boost of 0.114.
- **Data, pairs:** all of U and R, on disk. **Can fool it:** cuts not undone; law assumed the same at all masses.

## 3. Matched wide and close pairs
- **Measured:** middle speed of weak pairs over strong pairs with the same two absolute magnitudes and distance. **Why:** masses, metallicity on average and parallax offset drop out. 96 to 98 % of weak pairs have a partner within 0.25 mag and 15 pc.
- **Power:** 0.026 in U, 0.021 in R, 4.4 and 5.4 errors, 7.0 together.
- **Can fool it:** hidden stars (a fixed kick weighs more in wide pairs), eccentricity that falls with separation, and angle 2. Needs 1 and 2 first.

## 4. Speeds and directions together
- **Why:** kicks point anywhere, orbits do not; eccentricity is measured in weak and strong pairs apart. This is the change WBJ3's page asks for.
- **Power, error of A (0 Newton, 1 the boost):** free kicks of five sizes, two free eccentricity slopes: speeds only 0.277 / 0.239 (U / R), with directions 0.228 / 0.187; together 5.5 and 6.9 errors. With the published kicks 0.204 / 0.162 and 0.182 / 0.143. **A gain of a fifth, not a change of kind.**
- **Can fool it:** R is not described by any model so far; one power law of e may be wrong (Jimenez Alba).

## 5. Pairs with one solved inner orbit
- **Measured:** wide motion against the centre of an inner pair whose orbit DR4 has solved. **Why:** the usual hidden star is no longer hidden. **Data:** `nss_two_body_orbit`, public; arXiv:2612.21015 counts 18,172 wide pairs of this kind.
- **Power:** if a tenth lie below a0 (a guess, to be counted first), 4.3 errors. **Can fool it:** masses of the inner stars, errors of the solved centre motion.

## 6. Too bright for its colour
- Two stars of a pair share age and metals, so one track fits both. At best 45 % of the slow, kicking hidden stars add over 0.10 mag; the spread of the track is about as large, so in truth fewer. XP metallicities are public. Works at any inner period. Fooled by age, spots, dust.

## 7. White dwarf with an ordinary star
- A hidden ordinary star would outshine the white dwarf, so one of the two is known to be single. In our extract (250 pc, G below 18.5): 2,160 pairs at 0.3 to 30 kAU, 667 clean ones beyond 2 kAU, 172 below a0: 1.9 errors. Deeper (G 20) would give more. Fooled by the push at the white dwarf's birth, which widens orbits.

## 8. Inward against outward
- Bound pairs move in and out equally often, whatever gravity's strength. More outward motion means pairs coming apart. Error of the one-way share 0.026 (U), 0.021 (R). No vote on the boost; tests one piece of every mixture model. Perspective must be taken out first.

## 9. Three-dimensional speeds
- Gaia's RVs: 0.25 error for U, 0.15 for R; only one weak pair has an RV error below half its circular speed. With 0.1 km/s for every weak pair of U 3.7 errors, so 3 need about 1,000 pairs. Optimistic: true depth and shifts of the spectral lines cost more. Pasquini's 27 weak pairs cannot decide.

## 10 to 18
- **Edge:** speeds of 1.2 to 1.41 below a0: 6 pairs in U under Newton, 31 with the boost; R 12 and 52. A hidden share of a few per cent fills the gap.
- **Twins:** 136 and 168 weak pairs within 0.25 mag; 1.9 and 2.1 errors.
- **Positions only:** a boost by a constant factor changes no shape. Only laws with a direction show.
- **30 to 200 kAU:** 155 pairs at 30 to 100 kAU in U (DR4UX2); chance pairs and the Galaxy's tide grow; motion error is 0.12 to 0.24 of the circular speed at 50 to 200 kAU.
- **Giants:** counts not known; the present cuts throw giants out.
- **Plane and centre:** the Galaxy's pull changes by only 1 to 2 % over the samples.
- **Bend of the wide orbit:** 1.1e-5 mas/yr2 against an error of 0.019 a pair; all of U stacked 0.2 errors.
- **Old catalogues:** over 110 years the bend moves a star by 0.0001 arcsec; old places are good to about 0.1 to 0.2. They can find hidden stars in bright pairs (Hipparcos against Gaia).
- **Inside 50 pc:** 83 pairs in U, 2 below a0.
