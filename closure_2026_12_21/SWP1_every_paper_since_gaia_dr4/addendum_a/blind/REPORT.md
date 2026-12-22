# Blind check of 22 December 2026: what if the mock stars were counted as the cited source counts them?

Done by a second AI agent that was given the papers and the question, not SWP1's numbers. Not fully blind: its start-up notes said that this mass counts against one version of the theory. Scripts and outputs are as run, in a scratch folder together with the library files one level up;
`s10_predictive.py` also needs the numbers read off figure 13 (now in `../paper_dispersions.json`).

1. **The paper's counts.** Formula (r/s)^-1 (1 + r/s)^-3.55, inner slope and outer slope 4.55 held fixed, s free from 10 to 20 kpc. Local slope at 50 kpc 3.96, 3.73, 3.54 for s = 10, 15, 20; at 30 kpc 3.66, 3.37, 3.13; at 120 kpc 4.28, 4.16, 4.04 (`s2_slopes`).
2. **The cited source** (arXiv:2404.09825): 2.85 inside 19.1 kpc, 4.55 (+0.10 -0.11) outside.
3. **Same speeds, cited counts**, no Magellanic Cloud, the same anisotropy in both cases (`s3_jeans_q3`): (a) inside the paper's family of halos +13 to +25 per cent in mass, middle +19, 169 to 185 km/s; (b) without a halo shape +18 to +36, middle +27, 169 to 191 km/s.
4. **Second method.** Stars drawn from equilibrium distributions agree with (a) within half a point (`s5_*`); summed orbits give +27 to +28 for (b) (`s8_*`). Mass from orbit mixing alone failed its control and is not used. The same question with the Cloud included gave no result in the time allowed.
5. **What else could move the mass** (hand estimates). Down: 35 of 128 points were dropped as 2-sigma outliers, the dispersions among them mostly low; a similar step raised the earlier paper's mass by 9 per cent. Either way: 0.1 more anisotropy lowers it 6.5 per cent; 10 per cent larger distances raise it 6 to 10.
6. **Strongest objection to its own answer.** A copy of the paper's method with the Cloud and the published masses gives radial speeds 5 to 9 per cent above the printed predictions at anisotropy 0.6 (`s10_*`), cause unknown. If the code used steeper counts than printed, the shift shrinks or vanishes. If the anisotropy is nearer 0.4 it stays at about +17.

Addendum A was written to settle point 6.
