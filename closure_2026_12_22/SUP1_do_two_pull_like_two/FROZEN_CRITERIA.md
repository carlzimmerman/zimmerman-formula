# SUP1 FROZEN CRITERIA: do two galaxies side by side pull as much as the two added up?

2026-12-22. Committed alone, before any program of this lane read a shear. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) graded separately, never pooled.

## 1. Question
In general relativity at these weak fields, lensing adds up: whatever the extra mass is made of, two galaxies bend light as much as the first plus the second. A law in which the extra pull goes as the square root of the ordinary mass does not add up: seen from far enough, two equal galaxies pull only 0.71 times the sum. **Q = lensing of a lone pair / sum of the lensing of its two members as measured on lone singles.** Dark matter in any form has no way to give Q well below 1, unless the members of pairs sit in lighter halos than singles of the same star mass; a simulated universe says how large that is.

## 2. Not blind to, and not new
- FSK1, RGX1: red galaxies need more than the law gives for their stars (2.75 star masses), with a weak or absent climb with company. RBS1, KND1, WFI1 to 3. These hint at Q near 1 or above. No pair signal has been read here or, by a search of the record, anywhere in it. MGP1 (running, another session) uses the speeds of nearby lone pairs, not lensing.
- Theory: that halos of two bodies do not add in MOND is known (Bilek, arXiv:2408.02725); a review (arXiv:2612.15663) names galaxy pairs as a possible test. Pairs have been lensed before (Gonzalez et al. 2018, arXiv:1811.04940) without this ratio. Never "first to think of it".
- Seen before freezing: counts only. About 3,380 pairs at 20 to 300 kpc, |dv| < 500 km/s, median z 0.25, median log star mass 10.85; 77,782 singles.

## 3. Data
KiDS-Legacy north shapes and FSK1's shear loop, random points and sky (623 square degrees); DESI DR1 BGS group catalogue v1.0 (positions, redshifts, LOGMSTAR, QUIESCENT; its groups are not used). Flat 0.3 / 0.7, H0 70.
- **Pair:** both with a measured redshift (flag 0 or -1), 0.08 < z < 0.45, log star mass 10.5 to 11.4, less than 0.4 dex apart, projected distance d 20 to 300 kpc, |dv| < 500 km/s.
- **Lone:** no third measured galaxy above a member's mass less 0.4 dex within 1 Mpc and 1000 km/s of either member; no unmeasured target within 300 kpc brighter than that member's magnitude + 0.5. **Single:** the same rules with no partner.
- Hidden partners of singles beyond the survey's depth lower Q by at most about 0.03 (8 per cent of galaxies have a partner, at most half of them hidden). Not corrected, stated.

## 4. Measurement
- Pair: shear round the midpoint. Rings 100, 160, 250, 400, 630, 1000 kpc.
- Sum: every member gets 5 singles (star mass within 0.05 dex, z within 0.02, same colour class; widened to 0.1 and 0.04 if fewer than 5; pair dropped if still fewer). Shear is taken round a point d/2 away from the single in a random direction, so the off-centre smearing is the same as in the pair and no profile is assumed. Sum = mean over the first members + mean over the second.
- Random points subtracted and boost corrected for each set (FSK1's rule). 20 patches in right ascension, the same for all sets; errors by jackknife of Q itself.
- Q = sum over rings of w x pair / sum over rings of w x sum, w = law's shape (canonical) / variance of the cross shear or shape noise from the source weights. Weights use no tangential shear.

## 5. Forecasts, computed before any shear is read
- **Q_law per footing:** two point masses of 1.3 star masses each in the QUMOND form of the law (total Newtonian field of both, then the law), flux through cylinders round the midpoint, distances in depth from the simulated pairs; same weights and rings. Depth cut +- 1 Mpc; brackets 0.5 and 3 Mpc.
- **Q_stuff:** UniverseMachine DR1 on Bolshoi-Planck, star masses on DESI's scale, the same pair and single rules, NFW halos of the hosts, added up. Spread over three lines of sight.
- **Per-peak law (SYN20):** adds up like stuff, Q = 1, by construction. Not graded.

## 6. Words, per footing (e = jackknife error)
- **LESS THAN THE SUM**: Q + 3e < min(1, Q_stuff). LEANS LESS at 2e.
- **ADDS UP, LAW OUT**: Q - 3e > Q_law. LEANS TO ADDING UP at 2e.
- Both sides at 2e or more: BETWEEN. Neither: CANNOT TELL.
- FRAGILE if any stress row gives the opposite direction at 2e, or if the word is lost in more than half of the rows.

Stress rows: d below 150 and above 150 kpc; |dv| < 300; both red; not both red; log star mass above 10.8; rings within 400 and beyond 250 kpc; sources behind z + 0.3; old sky and fresh sky.

## 7. Checks before the pair signal is read
(a) Q planted source by source with 1.00 and 0.71: returned within 0.01. (b) Singles of one half against singles of the other half through the same code: 1 within 3 errors. (c) Cross shear of pairs and of singles: p > 0.01. (d) Q_law for d = 0 is 0.71 within 0.03 where the law is deep, and 1 for a huge distance in depth; the single-mass flux gives GAP1's table within 3 per cent. (e) MUTATE: singles used as members without the partner's half (sum of one member only) must give twice Q. If (a), (b) or (d) fails: NOT EVALUABLE.

## 8. Odds on record
CANNOT TELL 45 per cent, LEANS TO ADDING UP or LAW OUT 45, LEANS LESS 8, LESS THAN THE SUM 2.
