# JDB1 RESULT: what form B's dust band at P9 predicts, and whether any measurement sees it

2026-12-04. Criteria `FROZEN_CRITERIA.md` committed alone first (8d8b146d45). Departure D1 (`DEPARTURES.md`, before any
number): the phantom density AT the Sun is printed beside the box minimum. Script `jdb1.py` -> `jdb1.out` / `jdb1.json`;
twins `jdb1_T1.*`, `jdb1_T2.*`, `jdb1_T3.*`. Inventory `INVENTORY.md`.

> **A measurement reads BOUNDED: OUTSIDE.** For the action alone (Case A, no rule 6), on both footings, the planetary
> ephemerides (M1) are exceeded: the action's standing-clock charge at P9 puts an extra inward acceleration of
> 6.97e-8 m/s^2 at Mars and Saturn, 5.0e7 / 1.0e7 times the record's bounds (2.3e7 at the best choice of the free
> constant C). This is the same fact STF1 P2 reported post hoc (1.6e7 x Pitjev & Pitjeva), now checked with the dust's
> own gravity, against C and against supply. With rule 6 (Case B, form B as adopted) nothing reads OUTSIDE: BOUNDED:
> INSIDE on both footings, and the band itself is reached by no measurement at the scales where it acts.
> What follows is the owner's decision. Information only: no gate word changes; nothing is adopted.
> kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED.

## The words (per footing)

| measurement | Case A canonical | Case A alt | Case B canonical | Case B alt |
|---|---|---|---|---|
| **lane word** | **BOUNDED: OUTSIDE** | **BOUNDED: OUTSIDE** | **BOUNDED: INSIDE** | **BOUNDED: INSIDE** |
| M0 CMB-lensing Jeans line (mu_K >= 631, STF1 S5) | BOUNDED: INSIDE | BOUNDED: INSIDE | BOUNDED: INSIDE | BOUNDED: INSIDE |
| M1 planetary ephemerides (Mars 1.4e-15, Saturn 7.0e-15 m/s^2; 1.1e-20 g/cm^3) | **BOUNDED: OUTSIDE** | **BOUNDED: OUTSIDE** | BOUNDED: INSIDE (law's halo inside R_3; G3 PASSES, CERTIFIED) | BOUNDED: INSIDE |
| M2 Oort cloud (OORT1/3D/4) | NOT EVALUABLE (no non-negative static state beyond 324 AU; the outcome there is nonlinear) | NOT EVALUABLE | NOT REACHED BY THE DATA (no band inside R_3; OORT1 NO POWER) | NOT REACHED |
| M3 wide binaries | NOT EVALUABLE (as M2; STF1 P3's 4,701 uses the 1/r form outside its domain) | NOT EVALUABLE | NOT REACHED BY THE DATA | NOT REACHED |
| M4 microlensing | NOT REACHED BY THE DATA (Sigma / Sigma_crit 6.8e-13) | NOT REACHED (7.8e-13) | NOT REACHED | NOT REACHED |
| M5 pulsar timing / substructure | NOT EVALUABLE (no bound in the record; needs a nonlinear clump profile) | NOT EVALUABLE | NOT EVALUABLE | NOT EVALUABLE |
| M6 forest / small-scale power (STF1 S3, S6) | BOUNDED: INSIDE | BOUNDED: INSIDE | BOUNDED: INSIDE | BOUNDED: INSIDE |

Beside, never a word: Case A's M1 on the free-falling-clock branch reads BOUNDED: INSIDE on both footings (the focused
ambient density at Mars is 4e-19 kg/m^3 even at 1 km/s, against 1.1e-17; the band would need a contrast of 2.9e4 /
2.6e4 at the Sun to reach the density bound).

## The prediction (linear)

The record's closed form (FBR1 D2) in units r_M, a0 / r_M, K = 4 pi G = 1:
omega^2 = rho~ (k^2 / chi - 1), chi = k^2 / (M_theta + gamma_L k^2) + (mu_K r_M)^2. sympy gives omega^2 -> -rho~ as
k -> 0 and omega^2 / (rho~ k^2) -> gamma_L / (gamma_L mu^2 + 1) as k -> infinity. Because chi is very nearly
(mu_K r_M)^2, the band is in practice Gamma^2 = K rho (1 - (lambda_c / lambda)^2): the ordinary Jeans band of a
pressureless medium, cut off at lambda_c = 2 pi / mu_K.

| quantity | canonical | alt |
|---|---|---|
| smallest unstable wavelength lambda_c | 1,296 AU (1 / mu_K = 206 AU) | 1,296 AU |
| density in the rate: phantom box minimum rho_0 (V3X README:105) | 3.73e-22 kg/m^3 = 5.5e-3 Msun/pc^3 | 4.18e-22 = 6.2e-3 |
| beside (D1): phantom at the Sun (V3X FROZEN:79) | 0.0447 Msun/pc^3 (8.1 x) | 0.0514 (8.3 x) |
| long-wavelength e-fold | 56.7 Myr (19.9 at the Sun's phantom) | 53.5 Myr (18.6) |
| e-fold at 2 / 1.5 / 1.1 lambda_c | 65 / 76 / 136 Myr | 62 / 72 / 128 Myr |
| clump one lambda_c across, rho_0 lambda_c^3 | 1.4e-9 Msun = 4.6e-4 Earth masses (sphere 7.2e-10) | 1.5e-9 Msun (sphere 8.0e-10) |
| the same at the Sun's phantom | 1.1e-8 Msun | 1.3e-8 Msun |
| the same at the cosmic mean cold density (2.27e-27 kg/m^3) | 8.3e-15 Msun | 8.3e-15 Msun |
| e-folds in 0.1 / 0.23 / 4.57 / 13.8 Gyr (static, uniform) | 1.8 / 4.1 / 81 / 244 | 1.9 / 4.3 / 85 / 258 |

**Linear growth says where clumping starts, not what the clumps become.** With about 80 e-folds over the Solar System's
age, any seed is nonlinear long ago; the linear numbers say only that the cold component, wherever the band applies,
fragments on scales from about 1,300 AU up, into objects of order 1e-9 to 1e-8 Msun in the Galaxy (1e-14 Msun at the
cosmic mean). These are clumps of a gravitating field component, not haloes of particles.

**Case A in the Solar System (the action alone), standing-clock branch.** The background term FBR1 D2 left unevaluated,
rho_d = -mu_K^2 (phi + C) / K, with the dust's own gravity, obeys (lap + mu_K^2) phi = K rho_b - mu_K^2 C, so
phi = -G M cos(mu r) / r:
- inside Saturn's orbit mu r <= 0.046, so STF1's 1/r form holds to 0.1 %: mean 1.746e-10 kg/m^3 (quadrature equal),
  1.59e7 x the Pitjev & Pitjeva bound; 1.07e-3 Msun = 356 Earth masses inside Saturn's orbit;
- extra inward acceleration G M mu^2 / 2 = 6.97e-8 m/s^2, nearly constant with radius: 5.0e7 x the Mars bound,
  1.0e7 x Saturn's;
- **against C:** a constant C adds a uniform density, which can cancel the mean density inside Saturn but not a
  constant acceleration at two radii; the minimum over C of the larger of the two ratios is 2.3e7;
- **against supply:** the charge is held by the ambient cold component within 0.36 / 0.35 pc of the Sun (free fall
  3.6 / 3.4 Myr), inside the Sun's Jacobi radius (1.40 pc, from V_c 229.8 km/s and a stated R_0 8.2 kpc);
- **where it exists:** rho_d >= 0 needs cos(mu r) >= 0, so this static state exists only inside 324 AU. Beyond it the
  action alone has no non-negative static configuration (at 20 kAU the Helmholtz g / g_N is +39, sign-changing with
  radius). Out there the prediction is the band's nonlinear outcome, which is why M2 and M3 read NOT EVALUABLE in Case A,
  and why STF1 P3's "4,700" is a number outside its own form's domain.

**Case B (rule 6).**
- R_3 from RGK1's committed grid (variant c, z 0): Milky Way 99.49 / 99.45 kpc. Over log M_b 7-13, R_3 scales as
  M_b^0.336 (fit residual <= 0.007 dex). EXTRAPOLATED, far outside the grid, to 1 Msun: R_3 = 23 pc. That is 16 times the
  Sun's Jacobi radius, so a star has no R_3 of its own in the Galaxy; the Sun sits 8.2 kpc deep inside the Milky Way's
  R_3. **The local volume fraction inside R_3 is 1.**
- The cosmic volume inside every slow system's R_3, if every baryon were in one, is at most 3.4e-4 to 3.9e-4 of the
  total (both footings). So under rule 6 the band is switched off by rule in under 0.04 % of the volume, including
  everywhere any small-scale measurement in this table looks, and operates as ordinary dust clustering in the rest.

## Checks

- **KA1 (first, passes on both footings):** k_c r_M 38.5887 / 35.1023 (record 38.59 / 35.10); lambda_c 1,296 AU (about
  1,300); long-wave e-fold 56.65 / 53.49 Myr (57 / 53); UV 6.716e-4 / 8.116e-4 (6.7e-4 / 8.1e-4). Numeric root equals the
  sympy quadratic root; the SI route gives the same e-fold.
- **KA2:** STF1 P2 1.7473e-10 kg/m^3 = 1.588e7 x bound; P3 4.7009e3. Reproduced.
- **Twins (all bite):** T1, mu_K 1e5: Case A's M1 moves OUTSIDE -> INSIDE, both footings (lane word INSIDE). T2, mu_K 100:
  M0 reads OUTSIDE in both cases. T3, rho~_min x 100: KA1 fails (e-fold 5.7 / 5.4 Myr) and the run prints NO VERDICT.
- No web look-up was made; nothing was fetched. One process, well under 1.5 GB.

## What is assumed

- mu_K enters the Solar System as a physical wavenumber today (as in FBR1 D2 and STF1 A5). A comoving reading would
  change lambda_c by (1 + z) at earlier times only.
- The growth rate uses a uniform, static background (the Jeans swindle). In the Galaxy the background orbits and the
  tide competes; growth times of 20-57 Myr are short against an orbit (about 230 Myr, stated), so the swindle is not
  the limiting caveat, nonlinearity is.
- Case A's primary is the standing-clock branch (rule 4's state, the one STF1 and the decision of 2026-12-03d quote).
  The free-falling-clock branch is not the law's state; it reads INSIDE and is printed beside.
- Field-star density 0.04 Msun/pc^3 and mass 0.5 Msun (clump heating ratio 4e-10 to 3e-8 of the stars'), the lensing
  geometry (8 / 4 kpc), R_0 8.2 kpc and the 230 Myr orbit are stated, not taken from the record.
- R_3 for a single star is an extrapolation seven decades below the grid.

## What a nonlinear treatment would need

The collapse and virialisation of a pressureless medium with a k^2 gradient term below lambda_c (a mass function and
density profiles of the clumps), tidal stripping in the Galaxy, and, for Case A, the time evolution of the standing
clock beyond 324 AU where no non-negative static state exists. Only then could M2, M3 and M5 be graded. A contrast of
about 3e4 at the Sun would be needed for the free-fall branch to reach the ephemeris bound.

## Two readings, at equal strength

- **Ordinary clustering of a cold component.** Where it applies, the band is the textbook Jeans band of a pressureless
  medium with a cutoff at 1,300 AU. That is what P9 was adopted for (the CMB, growth and forest rows pass because of
  it), and its small-scale consequences, clumps of 1e-14 to 1e-8 Msun, sit far below anything any measurement here can see.
  Under rule 6 it is switched off exactly where the Solar-System bounds would bite.
- **An unmet consistency condition of the action.** The action alone, in the state that carries the law, puts 2e7 to
  5e7 times the allowed extra acceleration inside the planetary orbits, with enough supply nearby, and has no
  non-negative static state beyond 324 AU of any star. Only rule 6, a rule and not a solution of the action (G0),
  removes this. The band is the same operator as JCL1's "one length" result: the action cannot keep the cold component
  cold on the web and out of the Solar System with one stiffness.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
