# MFG1 departures and choices made after the criteria, all before any cluster distance of the sample was opened

2026-12-22. Information only: adopts nothing. kappa = 1/2 is FITTED.

- **D1, settings of the formula** (`mfg_fit.py`, `mfg_calibration.json`). H keeps SSC1's friction factor (1.07). L and S were set again, because the first dwarf runs showed that clusters do not stop near the middle but go on slowly.
  - L: two families of runs were fitted apart and agree: friction factor 0.77 and, inside a radius a Re (m/M)^0.2, friction times 0.23. Only a depends on the profile: 0.8 for Sersic 0.8 and 1.0, 1.2 for Sersic 0.6
    (SSC1's galaxy, 11 runs). SSC1 used 0.66 and a full stop. Runs finished after the fit: 3e8 Msun galaxy and a light cluster, time to half the radius 1.17 and 1.09 times the run's.
  - S: with SSC1's 1.10 the first dwarf run fell 1.4 times too slowly in the formula (K1 not met). Two more runs were made. L's settling, untouched, and a factor of 1.50 repeat all three (1.02, 1.01, 0.97 times the run's time). In SSC1's flat galaxy the
    same rule wants 1.25. The S grids were run again.
  - H: two runs with a halving time 1.04 and 1.06; two that do not halve in ten billion years end within 0.1 of the radius.
  - K1 is met: six of six runs in L, two of two in H (two more have no halving), three of three in S (one run fewer than the criteria ask). K2 is met: the stars' half-mass radius moves by at most 4 per cent.
- **D2, friction x 0.67 and x 1.5** are read off the main grid at 0.67 and 1.5 times the cluster's mass, not run again: friction goes as the mass but for a logarithm. For the faintest clusters the smaller value
  hits the end of the grid (4e4 Msun).
- **D3, the middle in L.** The criteria compare the number of clusters in L "unless the long wake runs show that they meet". They do: with Sersic 0.8 or 1.0 a cluster comes within 0.02 to 0.1 effective radii (10 to 60 pc) in ten
  billion years, near the runs' blurring. So L is graded like H and S, by the number of galaxies that must show something in the middle. The number of clusters is printed too.
- **D4, grids.** 28 of 42 (mass, radius) cells were run, all that touch a galaxy of the sample; the others take the nearest one in units of its radius. Variations with hydrogen or another profile use 64 orbits
  per cell instead of 160 (four late moments of each). `mfg_grid.py` steps on the graphics chip or in compiled code (`--compiled`); both give the same medians within 0.01 of the radius, and the same as `mfg_pool.py`, which only lends it its grid.
- **D5, Sersic 0.8 instead of 1.0** was chosen before the criteria were committed (first grid thrown away); listed for completeness.
- **D6, restart.** The computer restarted at about 20:00 and emptied the temporary folder. All grids were made again with the final settings, and the blind catalogue columns were asked for again: the blind sample came back identical.
  Cluster positions had not been looked at before, and were asked for only after the power check (`mfg_queries.sh open`).
- **D7, leaner orbit program.** The computer ran short of memory with many other jobs on it. The remaining grids use `mfg_step.c`: the same equations, but the step length follows the orbit instead of being equal for all, and a cluster that has settled inside
  0.03 of the half-light radius is left there. Checked before the opening on three galaxies of a finished grid (`mfg_step_check.out`): medians agree within the noise of 160 orbits, and with friction off orbits keep their size.
  The stiff world's two main grids and the halo's alt grid were finished with equal steps and are kept.
- **D8, a fault found by the second power check, before the opening.** In the comparison, clusters that end nearer than 3 pc to the middle fell below the first bin and were lost. With the centring error of the criteria (0.1 radii along each axis) a third of the
  clusters in the exact middle should show up beyond 0.15 radii, so they have to be counted. The older orbit program puts sunken clusters at the exact middle and lost them; `mfg_step.c` leaves them at 0.03 radii and did not. That is how it was noticed: the
  halo's two footings disagreed. Now they are counted in all worlds. **It lowers the power for law against halo**; the power check committed before (3be3b0480c, canonical) was too good and is replaced. One variation is added that counts for FRAGILE: clusters that
  end within 0.05 radii have merged into one nucleus and are taken out.
- **D9, what LOW POWER means here.** The criteria say "told apart in less than half of the cases". Taken as the mean over the eight made-up worlds of a pair (two truths, four start sizes), fixed before the opening. Canonical / alt: law against halo 0.54 / 0.60, law against stiff
  0.91 / 0.94, halo against stiff 0.56 / 0.52. No pair is LOW POWER on average, but law against halo and halo against stiff are close to even odds, and below them for some start sizes.
- **D10, variation grids.** The eighteen variation grids were finished after the opening (22:10), with the settings committed before it, four threads per job and a slightly longer step (0.10 instead of 0.07 of the shorter of r/v and the free-fall time) for their 64 orbits. Threads
  change nothing (largest difference 1e-6 kpc). None of the three late rows (hydrogen, Sersic 0.6, Sersic 1.1) changes a word.
- **D11, added after the opening:** `mfg_posthoc.py` (centres, authors' distances, without KK 221). Information, no word.
