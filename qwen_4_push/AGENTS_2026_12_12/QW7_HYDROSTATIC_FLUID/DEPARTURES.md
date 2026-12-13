# QW7_HYDROSTATIC_FLUID: departures from FROZEN_CRITERIA.md

None of these departures changes a word.

- **D1. KA1 compares enclosed mass.** The criteria state KA1 for rho. The script compares the enclosed mass M_f(<r),
  which is the integral of the stated rho, against its closed form 4 pi rho_inf r_ta^s r^(3-s) / (3-s) with
  s = V^2 / c_s^2 = 1. It uses 300 log points over [1e-3, 1] r_ta. The maximum relative error is 1.38e-5, inside
  the 1e-4 line. Differentiating to rho would only add finite-difference noise.
- **D2. Redshifts.**
  - X-COP, SPARC, KiDS and the Milky Way have no redshift field in the loaders used, so z = 0 for rho_inf and r_ta,
    as frozen. SLACS uses SLX1's zl.
  - In the G13a chain, z is read off the chain's own r_ta through X76's formula, as hsf_clusters.py states. Its
    range is printed in hsf_clusters.out.
- **D3. Overflow guard.**
  - The solver caps the dimensionless depth psi = dPhi / c_s^2 at 700 before exponentiating. That cap is only
    reached in systems the solver already marks NO EQUILIBRIUM, where the frozen SIS cap replaces the profile.
  - The diagnostic "max g_fluid/g_law" in the G10a line runs over all rows, including rows outside SPARC's OK mask
    (where g_law is floored at 1e-300). It is not a graded number. The graded rms uses the OK mask only.
- **D4. eps reaches the box edge.** The X-COP fit ends at eps = 1, the upper edge of the frozen box
  log10 eps in [-7, 0], on both footings. The edge was frozen before the fit, and the fit is reported as it stands.
  A larger eps would put more than the critical density into the fluid.
- **D5. Finite galaxy profiles (post-freeze, information only).**
  - **The problem.** The frozen H5 and H8 inputs treat the KiDS bins and the Milky Way as point masses. A point
    mass has an infinitely deep potential, and the fluid's density is exponential in depth, so the solver reports
    NO EQUILIBRIUM and then applies the SIS cap at c_s ~ 650 km/s. That cap is what fails H5 and H8 as frozen.
  - **The re-read.** `hsf_galaxy_fix.py` re-reads both with Hernquist spheres of the same mass, using
    a = G M / v_Phi^2 on CCC1's SLACS line. With those profiles both pass at the fit and at P-LYA:
    - KiDS d chi2 -11.5 / -9.4;
    - MW dSigma ~ 3e-4 Msun/pc^2.
  - **Effect on the word.** None. The word already fails on H1 (canonical), H2, H3 and H6.
  - The frozen grades stay in hsf_main.json. The T2 twin was not re-graded under D5.
