# LHL1B plan: my own choices where the frozen rules leave them open

2026-12-22. Written before any speed was printed by this program. Blind second program; of LHL1's folder only FROZEN_CRITERIA.md was read. Seen before this page: the radii test of Simba (its radii are COMOVING kpc: M = overdensity x critical density x 4/3 pi (a R)^3 holds to 1e-4 at 200, 500 and 2500; distances and radii are multiplied by a = 0.8389), WFI15's and OPR12's pages, WFI15's Simba-over-UM pulls. Information only.

## Source S
1. UM: galaxies of simbase.npz matched to the binary file by position. Host = the galaxy named by upid, if it is in the table. Simba: `parent_halo_index`, `central`; its stellar masses get UM's DESI-scale mass of the same number per Mpc^3 (Mpc without h; volumes 368.7^3 and 147.06^3).
2. Distance and peculiar velocity from the central galaxy's own position and velocity (UM: the halo's), v + H(z) d, d physical. Orphans stay "satellites" whichever way their flag; a satellite needs d > 40 kpc and d < R200c.
3. UM pull: NFW with Bryan-Norman mass and radius, concentration from highest speed; R200c worked out from it. No stars added: the box has all matter in it as dark matter. If the highest speed is below what any NFW gives, concentration 4 is the floor; ceiling 40.
4. Simba pull: total mass at R2500, R500, R200, straight lines in log M against log r between them; inside R2500, central's stars as a point plus the rest (M2500 less stars) with an NFW shape whose concentration comes from (M2500 - stars)/(M200 - stars). Where M2500 or M500 is missing the NFW with concentration 6 on M200 is used.
5. s in a bin = sqrt(weighted mean of |v|^2 / 3 / Vc^2). A pair with an orphan has weight q(d), d in physical kpc, for every host whatever its mass (the rule prints q for hosts below 11.2; used for all).
6. Moving orphans: v relative to the host with the expansion in it, times 1 + t (RAT - 1), RAT looked up as OPR12 does (host virial mass, d over virial radius). That is OPR12's own step, so t = 1 is its FAST.
7. Fit: chi-square in ln s over the four bins plus (ln f / 0.05)^2, f the common factor (Gaussian). Error of a bin: Simba's 27 rooms left out in turn, never below 1/sqrt(6 N), with UM's 27 rooms added in square. No correlation between bins. Grid of t from -0.5 to 2, step 0.01, parabola not needed.
8. Error of t: 27 rooms of Simba left out in turn (fit repeated), UM's 27 rooms the same, added in square; and check (b)'s scatter; the larger is used, also for the choice of the main class (line 0.35).
9. Check (b): 27 rooms of side 147.06 Mpc, corners at thirds of UM's box, periodic (they overlap a little). Orphans moved with t = 0.6 and each kept with chance q(d) by a random draw; the whole box with weights is the other side. Errors for the chi-square: Simba's. Same class, bins, limits. If over 1 in 5 rooms ends at a limit of t I say so.
10. Check (c): Simba against UM in bin 4 at the best (q, t), before the common factor.
11. Row "first bin out" is printed and named, but has no vote on SETTLED (the rules' list of rows does not name it).

## Source C
12. WFI15's `pairs`, `prep`, DESI option, two draws of UM; pair window opened to 500 kpc (R1 = 500) with nothing else changed; speed fit `_fit` at 1500 km/s in 50 to 120 and 200 to 400 kpc projected. Plain mean over the nine class-and-shell cells of the difference of ln speed. If a cell cannot be fitted, it is left out on both sides and named.
13. Orphans: velocities changed in the whole box first (step 6), then the line-of-sight speed of each pair changes by that; who is alone is not judged again. Weight q(true 3D distance) if either galaxy of the pair is an orphan.
14. Errors: DESI 40 patches, UM 27 rooms, 0.03 for shape. Shape term: mean over the three star-mass classes (equal rank, centrals) of ln Vc(80) - ln Vc(300), physical kpc, Simba less UM, with the pulls of 3 and 4.

## Scores
15. OPR12's functions with my own store `_external_data/lhl1b`. Sky and moved pairs are made on a grid t = 0, 0.4, 0.8, 1.2, 1.6, 2 (and -0.5 only if needed) before t is known; scores are read by interpolation (cubic through the grid) in t for each q. In the moved list a pair keeps the weight q of its starting distance. Mass weights are made again so that the weighted pairs match DESI in each ring. Halo weight 0.8784 +- 0.1114 and the blind 0.874 +- 0.098 as OPR12's joined run, divided by the model light's change for this q, as OPR12 did for OUT.
16. W1 = least over stiffness of hypot(light, pairs). W2 = 5.87 / 6.07 + (raw main row mended - raw main row as is), both from my own run.
17. Word: rows q = 1 (own t), q half (own t), t of C with q main, t of the other class with q main, t - e and t + e. t outside -0.5..2 is cut there.
18. Wrong twin (e): the factor is put on as many random other satellites instead of orphans; at (q 1, t 1) it must miss OPR12's FAST scores by more than 0.1.
