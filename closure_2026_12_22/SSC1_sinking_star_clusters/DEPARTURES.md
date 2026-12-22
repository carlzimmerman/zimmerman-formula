# SSC1 departures and choices made while building, before any cluster distance or brightness was read

- **D1. Friction formula.** The first form used the star density at the cluster's own place and missed the simulations by a factor 2 between 1.5 and 2.5 kpc,
  in L and in S alike. The formula now averages the density over the sphere of radius b round the cluster, for every impact parameter b up to r. It still has one
  factor and one stopping radius per world, both taken from the simulations.
- **D2. Grid.** K1 failed at 0.5 kpc on the first grid (0.125 kpc cells: 2.3 per cent low against a line of 2). All runs use 0.1 kpc cells, where it is 1.5 per
  cent. The runs made on the first grid were 0.1 Gyr long and are not used.
- **D3. Halo in H.** In the simulations the halo is tapered at 7 kpc to fit the grid; the calibration uses the same tapered halo. The ten-billion-year runs use
  the whole halo.
- **D4. Brightnesses.** Clusters are drawn from the galaxy's published brightness function (Gaussian, peak M_V = -7.5; a width of 1.1 is assumed), cut at V = 25.
- **D5. Two close clusters.** The pull between clusters is softened at 30 pc and mergers are not followed; the published simulations found 0.03 mergers per cluster.
- **D6. A slip found by a hand check**: the first mass sum of the star sphere was wrong far out (72 instead of 35 km/s at 5 kpc). Fixed before the first simulation.
- **D7. Settings.** The friction factors and stopping radii come from the canonical wake runs (first batch, all known answers K1 to K4 passed) and are used on both
  footings; the alt runs check that. C = 0.66 (L), 1.07 (H), 1.10 (S); stopping radius 0.78 kpc in L, none in H and S.
- **D8. Brightest cluster.** Drawn masses end at M_V = -9.9 (1.6e6 Msun), because a caption of Bar et al. read for the method says the heaviest has about 15e5 Msun.
- **D9. Time step.** 1 Myr in the main runs, 2 Myr in the variations; the radii of light and heavy clusters agree between the two within their noise.
- **D10. Outside check.** Bilek et al. 2021 (arXiv:2107.05667), another code with 0.05 kpc cells, a similar galaxy and the same kind of law: a cluster of 1e6 Msun
  slows down sharply once its farthest point is about 0.5 to 1 kpc. Here it stops near 0.8 kpc.

## After the data were read (13:39, 22 December)

- **D11. Four bins, not three.** The figure has four brightness bins (12, 12, 7 and 2 clusters) and also every single cluster; the four bins are used as they are.
  The brightest bin holds only two clusters.
- **D12. Post hoc, no word:** (a) the same grade without the two brightest clusters; (b) every cluster by itself instead of bins; (c) how much sinking the galaxy
  needs: S with its friction multiplied by 2, 3, 5, 8 and 12, and L by 2 and 3; (d) heavy clusters born closer in.
- **D13. Later simulations (13 more runs, after the data).** The frozen K4 line (25 per cent) was passed by the first batch and is missed by three of the later runs: L 1e6 Msun
  from 1.5 kpc with another random start (ratio 0.67), L 3e5 Msun (1.28), L alt from 2.5 kpc (1.40). Two L runs that differ only in the random start already differ
  by 29 per cent (2.05 and 2.64 Gyr), so the line was finer than the simulations' own scatter. Inside 1 kpc the halo world sinks faster than the fast model says
  (0.19 against 0.53 kpc). The settings in use were not changed; with all runs they would be C = 0.67 (L) and 1.20 (H).
- **D14. Two more post hoc checks, no word:** (e) start sizes below 1 for S, whose best value sits at the edge of the frozen range; (f) all distances of L and H stretched by 1.1 to
  1.35, because the direct simulation of the whole system leaves clusters farther out than the fast model.
