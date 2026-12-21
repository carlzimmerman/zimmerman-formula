# LCR1: are clusters only cluster-looking? (criteria, written before any script or number of this lane)

Date 2026-12-21. Carl's question: what if clusters are not really clusters and only look that way.
Information only: adopts nothing, changes no gate word. kappa = 1/2 and 5.41 are FITTED. Footings (a0 = 9.360324825e-11
and 1.131203541e-10 m/s^2) never pooled. QX32 closed intrinsic asphericity at fixed mass and states that a line-of-sight
orientation bias "is not graded here". This lane grades it, with two related readings.

Data on disk only: X-COP hydrostatic masses, gas and star profiles (`real_research/data/xcop`), X-COP temperatures
(`_external_data/xcop_thermo_2026_11_02`: T_X from spectra, T_SZ = SZ pressure / X-ray density). Outside numbers are
used only as information and are cited.

**Law:** g^2/(a0 + g) = g_N on the baryons alone. need = [g_obs^2/(a0 + g_obs)] / g_N,bar at R500: the factor by which
the baryons' Newtonian pull must rise for the law alone to hold the gas.

## Q1 stretched along the line of sight by a factor e
- X-ray brightness fixes n^2 L, the SZ signal fixes n T L. Reading a stretched cloud as a sphere gives
  n_sph = n sqrt(e), P_sph = e P, so T_SZ/T_X = sqrt(e), and e = (T_SZ/T_X)^2.
- Gas on stretched homoeoids has density n_sph/sqrt(e), stars rho_sph/e. The pull on the sky plane is
  g_R = 2 pi G e R INT_0^inf rho(R/sqrt(1+t)) dt / [(1+t)^2 sqrt(e^2+t)]. B(e) = that / the spherical pull.
  The hydrostatic pull on the sky plane does not change with e (logarithmic slopes).
- STRETCH CLOSED if, on a footing, max B(e) over 0.1 <= e <= 10 is below need in every cluster at R500.
  STRETCH OPEN if B(e) reaches need in at least half the clusters at an e inside the measured 2 sigma range.
  Otherwise PARTIAL.

## Q2 real gas, not settled
- If the law on the baryons is the only pull, the gas has a net outward push a_net = g_obs - g_law.
- A cloud that breathes in and out has a push that averages to zero (virial theorem), so signs must be mixed.
- UNSETTLED CLOSED if a_net > 0 at more than 1 sigma at R500 in at least 11 of 12 clusters AND the median time to
  expand 10 % from rest, sqrt(0.2 R/a_net), is below 1 Gyr. Otherwise PARTIAL or OPEN with the numbers.

## Q3 k separate clouds lined up
- Equal clouds at one sky position give T_SZ/T_X = sqrt(k) by the same algebra.
- LINE-UP CLOSED if k = 2 is excluded at 3 sigma for the sample mean, with a 10 % temperature-calibration error added
  linearly to the ratio, and in at least 9 of 12 clusters singly at 2 sigma (statistical).

## Checks
K1 B(1) = 1 to 1e-6. K2 uniform cloud, e to infinity: pull ratio at fixed density 1.5. K3 X-COP R500 plain-law ratio
M_obs/M_law reproduces MMR1's median (1.64 / 1.52) to 3 %. K4 independent evaluation of B(e) by direct 3D summation of
the pull. MUTATE: T_SZ multiplied by sqrt(2) must flip Q3 to not closed.
