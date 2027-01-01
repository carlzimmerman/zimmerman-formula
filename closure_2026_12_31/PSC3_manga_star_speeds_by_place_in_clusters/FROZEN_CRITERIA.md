# PSC3, frozen page: do galaxies in clusters hold their stars with less pull by where they sit and how fast they move? (MaNGA star speeds)

Written and committed on 31 December 2026, alone, before the mass or star speed of any galaxy in a cluster was read. Information only; it adopts nothing and moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. The two footings, canonical (a0 = 9.3603e-11 m/s^2) and alt (1.1312e-10), are graded apart and never pooled. Cold dark energy, never a particle.

## Why

PSC1 and PSC2 (same day) split disc galaxies inside clusters by place and by speed along the line of sight. PSC1 used ALFALFA's radio line widths (gas, picked by hydrogen) and PSC2 used optical rotation speeds in Abell clusters (ionised gas, picked by light). Both gave the same words: the law with no outside field NOT SEEN TO FAIL, the cluster's own field acting on the galaxy RULED OUT, and ownership and history RULED OUT. Both measured gas. Gas is what a cluster strips, so a gas speed can be lowered for reasons that have nothing to do with gravity. This page asks the same question of the **stars' own motions**, which a cluster does not strip: MaNGA's dynamical models of some 10,000 galaxies, early types included. The three readings, the forecast rules and PSC1's two tests (a trend, and a mean against like galaxies far from clusters) are kept. What changed in the method, and why, is told below (the failed known answer K4).

## The three readings, as lines

For each galaxy the miss m is the log speed its stars show at the half-light radius Re, less the speed our law gives its ordinary matter there. It is worked out as half of log(M_t / M_b) less half of log nu, where:
- M_t is the total mass inside a sphere of radius Re, from the authors' model in which mass follows light (JAM, cylindrical orientation);
- M_b is the ordinary mass inside that sphere: the r-band light of the models, times the share of the light inside a sphere of Re for the galaxy's Sersic index (0.34 for n = 1, 0.42 for n = 4), times a mass-to-light ratio from g - r (Bell and others 2003, r band, from memory);
- nu is taken at the own pull G M_b / Re^2.

A galaxy in a cluster is put at the cluster's distance; a far galaxy is at its own. The shortfall y of a galaxy is its miss less a smooth field relation, less the same for its 25 likest far galaxies. The field relation is one robust fit of the far galaxies' misses against light, size, colour, Sersic index, their squares and products, and redshift. "Likest" means nearest in light (scaled by 0.15 dex), size (0.1 dex), g - r (0.08) and log Sersic index (0.1). y < 0 means the stars move slower than those of like galaxies far from clusters.

1. **The law with no outside field:** no trend of y with place or with speed along the line of sight, and no mean shortfall.
2. **The cluster's own field acting on the galaxy:** forecast P2 for each galaxy, PSC1's rule applied at Re. It takes the boost of Chae and Milgrom (2022, eq. 15) with the law's own nu in place of nu. The cluster's whole pull (NFW, concentration 4) is turned into the Newtonian pull the law needs (the actual-field reading Carl chose for the Milky Way on 12 November). For where a galaxy sits along the line of sight, PLAIN assumes galaxies crowd like an NFW of concentration 3 out to 2.5 r200.
3. **Ownership and history, the cold field stripped:** forecast P3 = s L. L is the full loss (Newton on the ordinary matter against the law, at Re). s is the share of galaxies that have passed the middle, read from Pi = (R / r200)(|dv| / spread): PLAIN 0.6 for Pi under 0.1, 0.3 for 0.1 to 0.4, 0.1 over 0.4. These shares are PSC1's, set by hand from memory.

**What they forecast for these galaxies** ([forecast.out](forecast.out); canonical / alt):
| | inside 1 r200 (middle) | R under 0.5 r200 (mean) | 2 to 3 r200 (mean) | Pi under 0.1 (mean) | Pi over 0.4 (mean) |
|---|---|---|---|---|---|
| reading 1 | 0 | 0 | 0 | 0 | 0 |
| reading 2, PLAIN | -0.0020 / -0.0018 | -0.010 / -0.010 | -0.0003 / -0.0002 | | |
| reading 3, PLAIN | -0.017 / -0.020 | | | -0.040 / -0.045 | -0.009 / -0.010 |

These are much smaller than for PSC1's and PSC2's discs. Most of these galaxies pull harder than a0 at their half-light radius: the own ordinary pull at Re has a middle of 1.83 / 1.51 a0, with 10 and 90 per cent at 0.57 and 5.04 a0 canonical. The full loss L has a middle of -0.072 / -0.081 dex. P2 and P3 correlate by +0.51. Of the other forms of reading 2, the 2020 form of Chae and others forecasts much more (middle inside 1 r200 -0.029 / -0.031) and the Newtonian source somewhat more (-0.007).

## Data and sample ([count.out](count.out))

- **Galaxies:** MaNGA DynPop (Zhu and others 2023, SDSS DR17), the file `SDSSDR17_MaNGA_JAM_v2.fits`, on disk since 3 November (`_external_data/lam1_dynpop_2026_11_03`; no new download). It holds 10,296 entries; with one entry per galaxy (best quality, then widest coverage), 10,160 galaxies. Kept: the authors' quality flag 1 or better, a colour g - r within 0.7 of 0.7, a light, a size and a Sersic index.
- **Clusters with hot gas:** PSC1's list and rule, unchanged: eRASS1 of Bulbul and others 2024 with M500 over 5e13 Msun and redshifts that are not photometric, plus the zones lane's well-known clusters by name, nearer than z = 0.065. A galaxy belongs to the nearest cluster within 3 r200 on the sky and 3 spreads of speed.
- **MAIN, in clusters: 488 galaxies in 25 clusters.** Coma 202, Abell 2199 143, the eRASS1 cluster at 220.16+3.48 27, Abell 779 26, Abell 119 13, three eRASS1 clusters with 13 each, Abell 2063 12, and so on. Coma and Abell 2199 hold 71 per cent of them. Within 1 r200 288, 1 to 2 r200 136, 2 to 3 r200 64. Pi under 0.1: 95; 0.1 to 0.4: 158; over 0.4: 235. Log light in r has a middle of 9.97, Re 2.9 kpc, g - r 0.705, Sersic index 3.26 (190 under 2.5). **Galaxies of early infall are mostly round and red:** the middle Sersic index is 4.0 for Pi under 0.1 and 2.5 for Pi over 0.4.
- **Far galaxies: 3,785.** They lie at 0.01 < z < 0.055, farther than 5 r200 on the sky from every cluster of the list out to z = 0.08 (within 3 spreads), anywhere on the sky (as PSC1's far discs). Log light has a middle of 10.08, Re 3.7 kpc, g - r 0.673, Sersic index 2.23. Only 996 lie in eRASS1's half of the sky, where every cluster over 5e13 Msun is known; a row uses those alone.

## The reading (one robust fit, as PSC1's)

y = c + b2 P2 + b3 P3, robust (Huber, the Virgo lane's `rob`). Reading 1: b2 = b3 = 0; reading 2: b2 = 1; reading 3: b3 = 1.
Beside it, the mean test: S = middle of y within 1 r200, against each reading's forecast of S. Its error adds 0.010 dex of speed (0.02 dex of mass, as DHC1 allowed for the stars) in quadrature, for star masses from colour in clusters against the field.
**Errors:** each error is the larger of two. The first comes from 300 made-up samples in which each galaxy in a cluster is replaced by one of its 25 likest far galaxies and read against the other 24 (the law kept, no cluster). The second comes from drawing the real sample again 300 times, cluster by cluster. The second is there because two clusters hold 71 per cent of the galaxies.

## Lines (each footing on its own; PSC1's, unchanged)

For reading 2 and reading 3 each:
- **RULED OUT:** b + 3 errors < 1, and S lies more than 2 errors above the reading's forecast of S.
- **HARD PRESSED:** one of the two: b + 3 errors < 1, or S more than 3 errors above the forecast.
- **SEEN:** b - 3 errors > 0 and b within 2 errors of 1. **A LOSS, NOT AS FORECAST:** b - 3 errors > 0 and b more than 2 errors from 1.
- **CANNOT TELL:** anything else.

For reading 1: **NOT SEEN TO FAIL** if |b2| < 3 errors, |b3| < 3 errors and |S| < 3 errors; else **PRESSED**.

**FRAGILE** if a row of the data changes a word. The rows:
- JAM with spherical orientation;
- total mass from the model with an NFW halo, and from the model with a free inner slope;
- inside the 3-d half-light radius in place of Re (the light inside is then half, with no Sersic share);
- the authors' star speed inside Re in place of the model's mass;
- quality 2 or better (only 89 galaxies in clusters);
- within 2 r200;
- star mass-to-light 0.6 times and 1.5 times;
- ordinary matter 1.3 times the stars;
- colour left out of the likeness, and the Sersic index left out of the likeness;
- far galaxies from eRASS1's half only;
- Coma left out (286 galaxies);
- a term in the galaxy's own pull, which guards against a miss of the law that follows own pull and would pass for reading 2 or 3.

The rows with fewer galaxies (quality 2, Coma left out) can change a word by weakness alone; the result will say when that is so.
**Rows of the forecast** say which forms a word holds for and do not make it fragile: reading 2 with galaxies spread farther (KIND: NFW of concentration 1.5 out to 3.5 r200) and reading 3's shares halved (KIND: 0.3 / 0.15 / 0.05); the cluster's ordinary matter alone as the source (whole pull / 6.41, Newtonian); the whole pull put in as if Newtonian; Chae and others' 2020 form in place of the 2022 one; cluster concentration 7.

## Known answers, checked first (no galaxy in a cluster opened)

- **K1:** with no outside pull both forms give the law exactly; an outside pull never speeds the stars up by more than 0.001 dex; Newton alone is slower at every own pull; this program's array forms equal PSC1's. [known.out](known.out): PASS (differences 0; largest -6e-10).
- **K2:** the share of light inside a sphere of Re, worked out by Abel's inversion, agrees for an exponential disc with the closed form through K0 within 0.5 per cent, comes to the whole light far out, and puts the 3-d half-light radius at 1.30 to 1.40 Re (from memory). PASS (0.3409 and 0.3409; 1.0000; 1.325 and 1.348 Re for n = 1 and 4).
- **K3:** the pull of Coma at r200, worked out apart in SI, agrees with the program within 1 per cent. PASS (0.9997; 0.41 a0 canonical). **K3b:** one galaxy's own pull at Re, worked out in SI. PASS (0.2832 and 0.2831 a0).
- **K4:** in made-up samples, a forecast put in comes back: the mean b over 300 lies within 0.3 errors of 0 with nothing put in, and within 0.3 errors of 1 with reading 2 or reading 3 put in. [power.out](power.out): PASS (b2 +0.03 and +1.03; b3 +0.02 and +1.02, canonical).
- **K4b:** the check that the way of reading is fair. The 26th to 50th likest far galaxy is put in place of each galaxy in a cluster and read against the 25 likest, and the means over 300 must lie within 0.5 errors of 0. PASS (b2 +0.15, b3 -0.08, S -0.001, against errors of 0.34, 0.19 and 0.004).
- **K5:** the models' light against the light from NSA's r magnitude (h = 0.677, the Sun at 4.65, from memory): middle within 0.15 dex. [count.out](count.out): PASS (-0.090, spread 0.057).
- **K6, at the reading:** the light inside a sphere of Re in the authors' own model (log_Mt_Re less log_ML_dyn, in which the mass-to-light ratio cancels) against this program's Sersic share: middle within 0.10 dex.

If a known answer fails at the reading, the word is NOT EVALUABLE.

### The way of reading was changed twice before this page, because K4 failed

The power step opens the far galaxies' masses (as PSC1 opened its far discs' widths); no galaxy in a cluster was opened.
1. PSC1's own way compares each galaxy with the middle of its 150 likest far galaxies, and draws each made-up galaxy's number in the same way about its own likes. With the law kept it gave b2 -0.12 and b3 +0.11, against errors of 0.32 and 0.18: **K4 FAILED**.
2. A smooth field relation alone gave b2 -0.08 and b3 +0.12: **FAILED**.

**The cause:** galaxies of early infall are mostly ellipticals, and far ellipticals like them sit about +0.004 dex above the smooth relation. That much lands on b3, because early infall is where P3 is largest. The way kept here reads each galaxy against its own 25 likest far galaxies, after the smooth relation has taken out the slopes, so a made-up galaxy is read against the same reference as a real one. K4 then passes by construction, which is why K4b was added.

## Sabotage

**M1:** reading 2's PLAIN forecast is added to the real shortfalls and the fit is run again. b2 must rise by 0.70 or more (a linear fit gives 1.0). If it does not, the reading does not count.

## How sharp it is ([power.out](power.out), made-up samples from far galaxies, before any galaxy in a cluster is read)

- **Errors:** b2 0.34 / 0.35, b3 0.19 / 0.17. S has 0.0044 from the samples, 0.011 with the common 0.010.
- **Reading 2 cannot be RULED OUT here.** Its trend would need b2 under -0.03 and its mean forecast is only -0.002. If the law is kept, reading 2 comes out CANNOT TELL in 178 / 179 of 300 made-up samples and HARD PRESSED in 122 / 121. If reading 2 PLAIN is true, it comes out SEEN in 156 / 155. This test is weak for reading 2 as forecast by the 2022 form.
- **Reading 3:** if the law is kept, it comes out HARD PRESSED in 239 / 175 of 300 and RULED OUT in 58 / 124. If reading 3 PLAIN is true, it comes out SEEN in 282 / 284. RULED OUT needs S above about +0.005 (the forecast -0.017 plus two errors), so the common 0.010 of the mean decides between RULED OUT and HARD PRESSED.
- If reading 3 KIND is true, b3 = 0.52 +- 0.18; if reading 2 KIND is true, b2 = 0.95.
- Drawing the real sample again by cluster may give larger errors than these; the larger one is used.

## What this page cannot say

- **Re is deep inside.** Most of these galaxies pull harder than a0 there, so both forecasts are small and reading 2 (2022 form) cannot be told. A galaxy's outer parts, where the outside field would matter most, are not reached by these models.
- **The mean test is not new.** DHC1 (24 December) compared the mass inside Re of galaxies in clusters with lone ones of the same light, size and colour, from these same models. It found the same, +0.011 +- 0.009 dex of mass (+0.016 +- 0.014 with clusters with hot gas). What is new here is the split by place and by speed together, the forecasts of readings 2 and 3 galaxy by galaxy, and the list of clusters.
- **Ordinary halos:** as on PSC1's page, reading 1 or reading 3 here is no win over ordinary halos. Only reading 2 would tell the law from halos, and this test is weak for it.
- The models assume equilibrium and a symmetric shape. The star mass-to-light ratio comes from one colour recipe, gas is left out (rows cover both), and the Sersic share of light is a sphere made from a profile seen on the sky (K6 checks it against the models' own).
- Reading 2 is the law with the usual estimate of an outside field, not form B's own field equation for a galaxy in a cluster. For a galaxy other than the Milky Way the record has not decided which outside pull goes in; the rows show the three.
- Where a galaxy sits along the line of sight is assumed, not measured. Cluster masses come from eRASS1's X-ray scaling or, by name, from the spread (from memory of the literature), as in PSC1.
- The far galaxies include groups under 5e13 Msun and, outside eRASS1's half of the sky, clusters not on the list; a row keeps only eRASS1's half.
- Coma's galaxies come largely from a program of MaNGA aimed at Coma, picked differently from the main sample. The likeness in light, size, colour and shape is meant to carry this; a row leaves Coma out.

## Not blind

No mass and no star speed of a galaxy in a cluster has been read for this page. I have read their places, redshifts, light, sizes, colours and shapes, and the far galaxies' misses (for K4 and the power). But:
- **DHC1's result is known to me.** Galaxies in clusters hold the same mass inside Re as lone ones of the same light, size and colour, to about 3 per cent. DHC1 also saw no climb towards the middle and none with the cluster's spread. It used much the same galaxies and the same models. So S here will likely lie near +0.005 dex of speed, about where reading 3's line for RULED OUT sits. **The word for reading 3 may therefore turn on the mean's line, and I cannot claim to be blind to it.** The trends b2 and b3 were not read by DHC1.
- PSC1's and PSC2's words are known to me.
- The common 0.010 added to S's error is set by hand, as DHC1's 0.02 dex of mass for the stars.

## What I expect

- **Reading 2 (main form):** CANNOT TELL 0.5, HARD PRESSED 0.4, anything else 0.1.
- **Reading 3 (PLAIN):** HARD PRESSED 0.5, RULED OUT 0.35, CANNOT TELL 0.1, SEEN or a loss 0.05.
- **Reading 1:** NOT SEEN TO FAIL 0.8.

## Files

`psc3.py count | forecast | known | power` were run before this page; no galaxy in a cluster was opened, and the function `speeds()` refuses to open one outside `read` and `mutate`. `read`, `mutate` and `grade` come after it. Outputs: `count.out`, `forecast.out`, `forecast.json`, `known.out`, `power.out`; later `read.out`, `read.json`, `mutate.out`, `mutate.json`, `grade.out`, `galaxies_<footing>.csv`. The read, mutate and grade parts were tried on made-up masses in a scratch copy outside this folder, to be sure they run. Beside lines, information only: PSC1's and PSC2's b2 and b3 next to these (never pooled), S in dex of mass next to DHC1's, and the shortfall in bins of place, of Pi and of own pull.

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
