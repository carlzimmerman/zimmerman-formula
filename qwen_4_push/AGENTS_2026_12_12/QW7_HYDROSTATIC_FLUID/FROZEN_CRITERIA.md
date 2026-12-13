# QW7_HYDROSTATIC_FLUID: FROZEN CRITERIA. Central mass from an isothermal fluid in hydrostatic equilibrium

Written and committed alone, before any script or number of this lane. The request was to find a mechanism that adds
central mass and test it. Information only: this lane adopts nothing and changes no gate word. kappa = 1/2, 5.41 and
L* are FITTED. The footings are never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m s^-2. No network is
used; only inputs already on disk. qwen_4_push wave 2026-12-12.

## 0. Why this mechanism (record reading only, no new number)

- **The target.** QW7_TWOFLUID_BOGOLIUBOV (origin 6f4c6493e8) showed that redistributing a fixed budget outward fails.
  MMR1 (origin f97f4708a3) places the shortfall in the centres of the most massive systems.
- **The closest miss.** CCC1 (origin f7b6ecd78e) added a gated core whose gate was a step at v_Phi = 559.4 km/s. It
  fixed G-OUT-M3, but it overshot G-OUT-all in every cell. The low-mass clusters below the step stayed unfixed, and
  the ones above it overshot.
- **Routes already closed in the record:**
  - CN1 (adiabatic contraction of the cold share);
  - HC1/EW4 (the 11 eV thermal fermion);
  - QX26 (IMF variation);
  - FXG13 A3/A4/A5 (U-shape, transient, carrier fluid);
  - STV1 (velocity-keyed stiffness);
  - RCM1 (retained cold mass by infall).
- **The new mechanism.** A minority barotropic fluid with an ISOTHERMAL equation of state, p = c_s^2 rho, with c_s
  constant. Its cosmic density is rho_inf(z) = eps rho_crit,0 (1+z)^3. Inside a bound system it sits in
  hydrostatic equilibrium, which gives the Boltzmann form rho(r) = rho_inf exp(-[Phi(r) - Phi(r_ta)] / c_s^2).
  - It collects only in wells whose depth exceeds c_s^2, and the switch-on is smooth and exponential in depth.
    CCC1's switch was a step.
  - It is densest at the centre, and its amount rises with system mass.
  - The record has not used an isothermal (n = infinity) barotrope. (A)'s held carrier is the n = 1 member,
    rho linear in Phi (FDP1 A2).
- **Status in (A): NEW ASSUMPTION.** The hydrostatics follow from first principles: Euler's equation in a static
  well. The fluid itself, its c_s and its eps are put in. That makes two fitted constants. The lane reports this
  plainly.

## 1. Model (frozen)

- **Baryons.** Each system's enclosed baryon mass is M_b(r), taken from the record's own profile for that system.
  Beyond the last tabulated radius, M_b is held constant.
- **The law.** The law acts on baryons only: g_b = f_law(G M_b / r^2), with the simple nu, exactly as in CCC1's
  additive primary.
- **The fluid.** It gravitates Newtonianly and adds to the law: g = g_b + G M_f(<r) / r^2. The predicted enclosed
  mass is M_b nu + M_f (CCC1's additive reading).
- **Boundary.** rho_f(r_ta) = rho_inf(z), with r_ta the record's turnaround radius (X76 `rta_pc`):
  r_ta = [3 (Om/Ob) M_b,tot / (4 pi 5.55 rho_m0)]^(1/3) / (1+z). The native parameters are
  Om 0.2976016, h 0.6856427, wb 0.0223081, and M_b,tot is the system's total baryon mass.
  - In the G13a chain, the chain's own pp["rta"] is used, and its ratio to the X76 formula is printed.
- **Solution.**
  - **Primary: self-gravitating (SG).** Fixed-point iteration on M_f, damped in log M_f, up to 400 iterations,
    stopping at a relative change below 1e-7.
    - If it does not converge, or if M_f(<r_ta) exceeds 100 M_b,tot, the system is recorded as **NO EQUILIBRIUM**
      (the Bonnor-Ebert branch).
    - It is then graded with the fluid capped by the singular isothermal sphere, M_f(<r) = min(M_f,test,
      2 c_s^2 r / G). That cap is also reported.
  - **Bracket TF (test fluid): no self-gravity.** It is reported and moves no word.
- **Parameters.** One pair (c_s, eps) per footing, fitted on X-COP: the 35 rows at x <= 0.75 from CS2's block, as in
  CCC1. The fit minimises the sum of d^2, with d = log10(M_HSE / M_model).
  - Grid: c_s log-spaced over [200, 4000] km/s (61 points) and log10 eps over [-7, 0] (71 points), then refined
    with L-BFGS-B inside the box.
  - No other data set enters the fit.
- **Information only, P-LYA.** The same fit with eps fixed at the Ly-alpha cap eps_max = 0.01 x Om = 0.002976. Its
  hold-outs are reported, and it moves no word.

## 2. Regimes and lines (graded per footing, no refit)

| id | regime | PASS line |
|---|---|---|
| H1 | X-COP (in-sample, fitted) | abs(mean d) <= 0.05 and rms <= 0.10 (CCC1's line) |
| H2 | G13a, 15 keys, through CCC1's chain (ZN4 via OTA1, MMR1 substitution), four cells (f* 0.034 / 0.0615 x h0672 / h0686) | abs(Z) <= 2 for every one of the 15 keys in all four cells |
| H3 | SLACS (SLX1 loader and word), Chabrier | SLX1 word MATCHES. Salpeter is reported |
| H4 | SPARC G10a (QX8 grader, as CCC1 runs it) | rms <= 0.0660 and not more than rms(law) + 0.002 |
| H5 | KiDS RAR (Brouwer Fig 9, as CCC1 runs it) | not broken: chi2 - chi2(law) <= 9. The law alone already fails the line, so this is a no-break test |
| H6 | Ly-alpha | cosmic fluid fraction f = eps / Om <= 1e-2 (the line QW7_TWOFLUID_BOGOLIUBOV R6 used) |
| H7 | BBN | Delta N_eff = 0. Holds by construction for w = c_s^2/c^2 < 1e-4 and a non-relativistic fluid; printed |
| H8 | Milky Way K_z(1.1 kpc) at R0 = 8.2 kpc | the fluid's added surface density within abs(z) <= 1.1 kpc is <= 2.2 Msun/pc^2 (the datum's 1 sigma). The base already fails K_z, so this is a no-worsening test |

- **Galaxy inputs.** Each galaxy's fluid is computed with the same solver:
  - SPARC per Upsilon column, M_b(r) = running max of GB r^2 / G, held at M_b,tot beyond the last point;
  - KiDS bins as point masses at CCC1's M_b;
  - SLACS stars via SLX1's M3D;
  - MW as a point mass of 6.0e10 Msun.
  - The z per object follows the loader's own z where it has one, and is 0 otherwise.
- **Projection.** SLACS uses SLX1's `cyl`. The KiDS rows use the spherical g at the row radius, as in CCC1.

**Word, per footing.**
- **PASS** if H1-H8 all pass.
- **FAIL (list)** otherwise.
- **FRAGILE** if the TF bracket flips any of H2-H5.
- The line "NEW ASSUMPTION" is always attached.

## 3. Known answers, twins, controls (must all come out as stated, or the lane reports NO VERDICT)

- **KA1.** Test fluid in a pure deep-MOND point potential g = sqrt(G M a0) / r, with M = 1e14 Msun. The analytic form
  is rho = rho_inf (r_ta/r)^(V^2/c_s^2), with V^4 = G M a0. The numerical result must agree to a maximum relative
  error <= 1e-4 on 300 log points.
- **KA2.** Self-gravitating isothermal sphere with no baryons and large central density. Over 1e3-1e4 core radii,
  the mean of 2 pi G rho r^2 / c_s^2 must lie within 0.85-1.15 of 1, the SIS asymptote.
- **K0, CCC1's checks reproduced:**
  - SLACS law-only median FB as CCC1's REF_FB (+-0.002);
  - G10a law rms 0.0540874741 / 0.0537179723 (1e-6);
  - KiDS RAR law chi2 268.5756 / 207.7854 (rel 1e-9);
  - G13a base G-OUT-M3 +4.408134 / +4.073681 (1e-6);
  - G13a law cells equal MMR1's (1e-6);
  - X-COP law-only mean +0.468 / +0.435 (+-0.002).
- **K-zero.** eps = 0 reproduces the law-alone numbers exactly in H1-H5.
- **T1 (twin).** At the fitted c_s with eps -> 1e-12 (fluid off), H1 must FAIL.
- **T2 (MUTATE).** c_s / 3 at the fitted eps (fluid let into galaxies) must break H4 or H5 or H8. If it breaks none
  of them, the galaxy controls had no power to detect the fluid, and that is reported as NO POWER.
- **T3.** The P-LYA fit is reported in full; it moves no word.

## 4. Departures

Any change after the first number goes in DEPARTURES.md with its reason and whether it touches a word. The criteria
are never edited after commit.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
