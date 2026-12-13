# QW7_POLYTROPE_FLUID: FROZEN CRITERIA. Central mass growing as a power of the well depth

Written and committed alone, before any script or number of this lane. The request was to find a mechanism that
grows more slowly with mass than QW7_HYDROSTATIC_FLUID and to test it. Information only: this lane adopts nothing
and changes no gate word. kappa = 1/2, 5.41 and L* are FITTED. The footings are never pooled. No network is used.
qwen_4_push wave 2026-12-12.

## 0. Why this mechanism (record reading only)

- **The family.** QW7_HYDROSTATIC_FLUID (origin cb1deeb65d) used an isothermal minority fluid, rho proportional to
  exp(dPhi / c^2).
  - It overfilled the most massive clusters (G13a 8-9/15, G-OUT-all -3.9 to -4.9).
  - It needed eps = 1, so it failed Ly-alpha.
  - At the Ly-alpha cap it fell short on X-COP.
- **The two ends are already on record:**
  - n = 1, the record's held carrier, rho linear in dPhi, fell short (FXG13 A5, origin d61b5ecbeb);
  - n -> infinity is the isothermal lane above.
- **This lane.** A polytrope p = K rho^(1 + 1/n), in hydrostatic equilibrium with rho(r_ta) = rho_inf, gives:

      rho = rho_inf (1 + dPhi / (n c_inf^2))^n,   c_inf^2 = (1 + 1/n) K rho_inf^(1/n)

  It grows as a POWER of the depth, more slowly than the exponential, and it tends to the isothermal form as
  n -> infinity.
- **Not this lane:** gas-proportional dark baryons (DB1, passes 14/15 keys, fails the Bullet).
- **Status in (A).** NEW ASSUMPTION: a minority fluid with an index outside (A)'s n = 1.

## 1. Model (frozen)

- **Same as QW7_HYDROSTATIC_FLUID section 1**, except for the profile above:
  - the law on baryons plus a Newtonian, self-gravitating fluid (additive);
  - the same boundary, r_ta and rho_inf(z) = eps rho_crit,0 (1+z)^3;
  - the same NO EQUILIBRIUM rule, which then uses the TF profile capped by the SIS at c_inf;
  - the same loaders and graders.
- **Galaxy inputs** are the finite Hernquist profiles of that lane's D5 (a = G M / v_Phi^2 on CCC1's SLACS line):
  KiDS bins at M_* = M_b / 1.4 and the MW at M_* = 5e10 with M_b 6e10. They replace the point masses, which an
  increasing function of depth cannot use.
- **eps is FIXED at the Ly-alpha cap, eps = 0.01 x Om = 0.002976**, because the free fit in QW7_HYDROSTATIC_FLUID
  ran to the box edge.
- **Fitted on X-COP's 35 rows**, by minimum sum of d^2:
  - n on the grid {1, 1.5, 2, 3, 5, 10, 30};
  - log c_inf on [10, 4000] km/s, 81 log points, then refined with L-BFGS-B at fixed n.
  - One (n, c_inf) per footing.
- **Information only, FREE.** The same scan with log10 eps free on [-7, 0]. It moves no word.

## 2. Regimes and lines (per footing, no refit)

| id | regime | PASS line |
|---|---|---|
| H1 | X-COP (in-sample) | abs(mean) <= 0.05 and rms <= 0.10 |
| H2 | G13a, 15 keys x 4 cells, CCC1's chain | abs(Z) <= 2 on all 15 keys in all four cells |
| H3 | SLACS, Chabrier | SLX1 word MATCHES (Salpeter reported) |
| H4 | SPARC G10a | rms <= 0.0660 and <= rms(law) + 0.002 |
| H5 | KiDS RAR (finite profiles) | chi2 - chi2(law) <= 9 |
| H6 | Ly-alpha | f = eps / Om <= 1e-2 (holds by construction; printed) |
| H7 | BBN | w = c^2 / c_light^2 at BBN density < 1e-4. The polytrope's c^2 grows as rho^(1/n), so it is evaluated at rho_inf(z = 4e8) |
| H8 | MW K_z (finite profile) | added surface density within abs(z) <= 1.1 kpc at 8.2 kpc <= 2.2 Msun/pc^2 |
| H9 | supply (mass conservation) | for X-COP and for every G13a cluster at f* 0.034, M_f(<r_ta) <= (eps / Ob) M_b,tot. The fluid cannot hold more than its share of the Lagrangian volume that collapsed with the baryons. Line: the median ratio <= 1, and no system above 3 |

**Word, per footing:**
- **PASS** if H1-H9 all pass;
- **FAIL (list)** otherwise;
- **FRAGILE** if the neighbouring grid index n flips any of H1-H3.
- "NEW ASSUMPTION" is always attached.

## 3. Known answers, twins, controls (or NO VERDICT)

- **KP1.** As n -> 30 at fixed c, the profile matches the isothermal solver to <= 5 % in M_f, on one X-COP cluster
  at the HSF fit. The closed form (1 + x/n)^n -> e^x bounds the gap.
- **KP2.** n = 1 test fluid in a pure deep-MOND point potential: rho = rho_inf (1 + V^2 ln(r_ta/r) / c^2). The
  enclosed mass must match its integral to a maximum relative error <= 1e-4.
- **K0.** CCC1's K0 checks as in QW7_HYDROSTATIC_FLUID. K-zero: eps = 0 gives the law alone.
- **T1.** At the fit with eps -> 1e-12, H1 FAILS.
- **T2.** The fitted c_inf / 3 must break H4, H5 or H8. If it breaks none of them, report NO POWER.

## 4. Departures

Any change after the first number goes in DEPARTURES.md. The criteria are never edited after commit.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
