# SBL1 second program: choices, written before any Simba signal was computed here

Blind: of the lane folder only FROZEN_CRITERIA.md was read. WFI7's criteria, addenda, results and programs were read, none is imported. Its two result files are the measured data. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

1. **Units.** Lengths and halo masses of Simba (H0 68) are brought to H0 70, as WFI7 did for its box. Star masses are taken as they come (reading S). The size of this step is printed.
2. **Data.** The two skies are joined ring by ring with weights 1/e^2; a_c by least squares with the joined errors. Both skies are set against one simulated signal per class.
3. **Halo profile.** NFW times (t^2/(t^2+r^2))^2, t = 2.6 virial radii (117 times the critical density at z 0.19), as in WFI7's description. Mass and scale come from a least-squares fit in log mass to M200c, M500c and M2500c, each less the central's star mass (not less than a tenth of the total is left). c200 between 1 and 40. Where the catalogue gives no M200c, the mean M200c over total mass and c of halos of like total mass are used.
4. **Check of the profile:** fit to M200c and M2500c only, then foretell M500c; also the half-mass radius of all bound matter.
5. **Projection.** Mass in the cylinder from the mass in shells; halos off the axis by angle averages, both tabled in this program's own code. Rings: three-point Gauss mean in area.
6. **Satellites** that pass the lone rule: stars as a point, their host halo at its true projected distance, and 0.3 of the median halo of centrals of the same star mass, taken off the host. The catalogue has no halo of their own for them. Tried with 0 and 1 too.
7. **Neighbours:** all other halos of more than 10^10 in M200c within 3.5 Mpc across and 20 Mpc/h in depth either way.
8. **Lone rule:** as WFI7's simulation: hosts have a measured redshift; no measured galaxy above the host's log star mass less 0.15 within 1 Mpc and 1500 km/s (velocity includes the galaxy's own motion); no unmeasured galaxy heavier than the host within 300 kpc and 1500 km/s. 80.4 per cent measured at random, 4 draws, 3 lines of sight.
9. **Weights.** Star masses of lone galaxies over the whole DESI catalogue (star masses repaired, the file WFI7 read), chosen by this program's own rule, each weighted by (1 - D/Ds)^2 with sources at 0.7. Bins of 0.05 dex; the weight of a bin with no simulated galaxy goes to the nearest filled bin. (WFI7 drops it. The box has few galaxies above 11.5, so dropping would favour light halos.)
10. **Errors.** Own error of a_c = WFI7's error of the same row times a_c here over a_c there; two skies by inverse variance. Box: leave-one-eighth jackknife, with its covariance between classes. Then 0.05 per class and 0.04 common. The error of f comes from the same matrix.
11. **Reading N:** counts over number per volume as WFI7 (area 2720, geometric mean of all and of measured over 0.804), box volume with H0 70.
12. **r4:** Dutton and Maccio 2014, c200 at z 0.19. **r5:** total bound mass put in place of the virial mass, same c200. **r9/r10:** star masses shifted before the lone rule, and so the stars' own pull too.
13. **MUTATE:** halo and its scale shuffled among centrals above 10^10; judged on the dark part of the signal, 20 shuffles.
14. **UniverseMachine through this program:** raw catalogue, reading N, neighbours above 10^11 only.
