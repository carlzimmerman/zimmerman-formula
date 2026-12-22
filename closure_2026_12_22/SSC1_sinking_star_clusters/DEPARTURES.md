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
