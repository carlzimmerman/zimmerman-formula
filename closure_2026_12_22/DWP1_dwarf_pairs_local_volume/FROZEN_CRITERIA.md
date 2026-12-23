# DWP1 FROZEN CRITERIA: do pairs of nearby dwarf galaxies keep their speed with distance, as the law says, or slow down, as halos say?

2026-12-22. Committed alone, before any script of this lane. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 9.3603e-11 m/s^2) and alt (1.1312e-10) graded separately, never pooled. "Cold" always means cold dark energy, never a particle.

## 1. Question
arXiv:2612.15057 (Kozyrev and Karachentsev), Table 1, lists 33 links between dwarf galaxies nearer than 13 Mpc: 2.7 to 609 kpc apart in projection, most speeds good to a few km/s. Hunt item 47 asked for such pairs: its own (ALFALFA, 53 pairs) gave speeds 1.12 +- 0.29 of the law's and had few close ones. **Can 33 links tell the law from halos? If so, which do they follow?**

## 2. Not blind to
- The abstract: median distance 64 kpc, median speed difference 31 km/s. Table 1 was printed in the session that found the paper.
- **A rough look by eye in that session:** median speed about 33 km/s within 100 kpc and about 25 outside, set beside a rough scale of the law (about 24 along the line of sight). Nothing was computed pair by pair. The far links were seen to be few.
- Counts seen today: 37 of the 56 galaxies have a gas mass in the catalogue of section 3.
- MGP1 and WGH1: pairs of large galaxies move as ordinary halos say.

## 3. Data
- Table 1 of the paper: place, distance, method, log L_K, heliocentric speed and error, the primary of each link.
- **Ordinary mass:** b = 0.6 L_K + 1.33 M_HI. M_HI from the Updated Nearby Galaxy Catalog (Karachentsev+ 2013, J/AJ/145/101; copy in `../MFG1_many_faint_galaxies/data/ungc.tsv`), matched within 1 arcmin, scaled by distance squared to the paper's distance. Without a gas mass: the median M_HI / L_K of the matched dwarfs.
- **Speeds in the frame of the Local Group,** not heliocentric: some links span up to 11 degrees, over which the Sun's own motion differs by tens of km/s. Apex 316 km/s toward l = 93, b = -4 degrees (Karachentsev and Makarov 1996). Error in each link: both speeds, and 100 km/s times the angle for motion across the sky.
- The paper left out three links with 254 to 417 km/s. So everything is judged inside |dV| < 250 km/s, and each model's curve is normalised there.

## 4. Models
Pull between the two, at distance r:
- **L0, the law alone:** g^2/(a0 + g) = g_N, with a0 scaled so that the far limit is the exact two-body speed, v^2 = (2/3) sqrt(G a0) [M^1.5 - b1^1.5 - b2^1.5] / mu. No edge, no outside pull. The law's best case for a flat speed.
- **L1, the law with an outside pull** of 1.191e-12 m/s^2 (Carl's decision of 2026-11-12, read as an actual acceleration), the same for all links: g = g_N nu(sqrt(y^2 + y_e^2)), y = g_N/a0, y_e solves nu(y_e) y_e = 1.191e-12/a0.
- **B, form B with rule 6:** each galaxy carries the law's halo out to R_3, then the rest of its share (RGD1's reading B6, its code). The pair feels both enclosed masses.
- **H, ordinary halos:** Moster+ 2013 halo mass at 0.6 L_K, NFW, concentration as in item 47, to R_200.
- **N, ordinary matter only,** Newton. A control.

**Orbits (main row).** Each pair starts at redshift 20 with the expansion's speed and is followed to today (13.8 Gyr) under its pull, the mean matter around it (4 pi G rho_m r / 3) and Lambda; flat, H0 67.4, Omega_m 0.315. Sideways motion grows to eta times the round speed at the largest distance reached, eta uniform in 0 to 1. Pairs that already passed each other are kept; no friction. Starting distances fill the plane evenly; today's distances are then weighted to a density falling as r^-1.8, out to 1 Mpc, and to the projected distance seen. Where both distances come from the red-giant tip or surface brightness, the difference in distance is used too, with 0.10 and 0.20 mag each.
The same orbits, weights and errors for every model. Only the pull differs.

**Spread.** Speed scale A, lognormal prior on the whole sample: 0.06 for L0, L1, N (0.1 dex of mass), 0.10 for B, 0.20 for H (0.2 dex of halo mass). Link by link: 0.06, 0.10, 0.25. A flat floor of strangers with share f, uniform in 0 to 0.5.

## 5. First the forecast, and the stop
Made-up samples keep the real places, distances, masses and errors, and draw only the speeds. **No real speed is read by any program before section 6.**
- Measure: G(X, Y) = 2 ln(Z_X / Z_Y), Z the likelihood averaged over A and f.
- Null: 20,000 samples from Y, with A from its prior and f uniform in 0 to 0.3. Line: the value that only 0.135 per cent of them pass toward X (3 errors, one side).
- **Power P3(X over Y):** share of 4,000 samples from X (A = 1, f = 0.1) that pass the line. P2 the same at 2.3 per cent.
- Voting comparisons: L1 and H; L0 and H; L1 and B. Each both ways. Reported: B and H; N and each.
- **A comparison is SEPARABLE if P3 is at least 0.5 in at least one direction. If none is, on both footings: the lane's word is NO POWER, the real speeds are not scored, and that is the result.** The main row alone decides this; other rows can only make it weaker or are reported.
- Then reported: how many links of this kind would be needed (the list repeated 2, 4, 8, 16 times), and whether known distances along the line of sight would help (P3 with each link's true distance known).
- Rows of the forecast, reported: settled pairs (round orbits in random directions, no expansion) instead of the orbits above; density r^-1.2 and r^-2.4; no mean matter; H out to 5 R_200; only links with good distances on both sides.

## 6. Only if a comparison is separable
- For it: G(real) against both nulls. **FAVOURS X** if beyond Y's 3-error line and inside X's; **CANNOT TELL** if beyond neither; **NEITHER FITS** if beyond both. The weakest of the rows above counts.
- Each model by itself: free A; S = |ln A| / sqrt(its error^2 + prior^2). RULED OUT 5 or more, STRAINED 3 or more, else ALLOWED. Near (under 100 kpc) and far links apart.
- Leave out one association at a time; a word that changes is marked FRAGILE. Heliocentric speeds as a row.

## 7. Checks
(a) A pair of 4.731e12 and 5.815e12 Msun, no mean matter, reads -109.3 km/s today at 770 kpc with 0 and 82.4 km/s sideways (LGF1) within 1 km/s. (b) Energy of an orbit without expansion kept to 1e-3 in every model. (c) L0 settled: the made-up spread does not change with distance beyond 10 kpc (2 per cent). (d) R_3 of the Milky Way 99.5 kpc within 1. (e) Samples from X read X itself as ALLOWED in at least 95 of 100. (f) **Sabotage:** samples from L1 with all speeds doubled must be told from L1 at 3 errors in at least 90 of 100; else the measure is dead and the lane is NOT EVALUABLE. (g) A second program, written blind from this file alone: P3 within 0.10 and the same word.

## 8. What may be said
- NO POWER: these links do not choose. Not a win or a loss for anyone.
- FAVOURS the law would speak against halos of this kind for dwarfs far apart, not for form B, which carries halos too.
- Changes only by an amendment, committed before real speeds are read.

**Expected, written now:** NO POWER 0.75. L0 and H separable 0.2. If scored: CANNOT TELL 0.7.

Termination line: DWP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
