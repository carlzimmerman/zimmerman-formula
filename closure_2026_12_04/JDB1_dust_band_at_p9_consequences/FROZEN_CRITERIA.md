# JDB1 FROZEN CRITERIA: what form B's dust band at P9 predicts for the cold component's small-scale structure, and whether any existing measurement bounds it

2026-12-04. Committed ALONE, before any script, inventory or number of this lane. Information only: this lane changes
no gate word and adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt
(a0 = 1.1312e-10 m/s^2), never pooled. Rule 6 and P9 (mu_K = 1e9 per Mpc, owner decision 2026-12-03d) stay ADOPTED.
Cold dark energy is a gravitating field component, never a particle and never cold dark matter. Not blind: FBR1 D2,
STF1 P2 / P3 and H2N3 L3 / S4 / S5 were read before this file was written (their numbers are listed below as known
answers). Linear only: linear growth says where clumping starts, not what the clumps become.

## 1. The two cases

- **Case A, the action alone** (v3s with the Pi^6 blend, at P9, rules 1-5; rule 6 NOT applied). Printed per footing.
- **Case B, the action with rule 6** (form B as adopted): inside R_3 of a system slower than v*(z) the cold component
  is the law's own halo, unscaled; outside R_3 it keeps the reference (dust) layout.

## 2. The quantities (fixed before any number)

All from the record's verified closed form (FBR1 `DEPARTURES.md` D2; V3X W4c-b0), in the record's units (lengths r_M =
sqrt(G M_sun / a0), density rho~ = K rho r_M / a0 with K = 4 pi G, omega^2 in a0 / r_M):

    omega^2(k) = rho~ (k^2 / chi - 1),   chi = k^2 / (M_theta + gamma_L k^2) + (mu_K r_M)^2

- **Q1, growth rate against wavelength.** Gamma(lambda) = sqrt(-omega^2) where omega^2 < 0, lambda = 2 pi / k; e-fold
  time tau = 1 / Gamma, in Myr (1 Myr = 3.15576e13 s). Inputs: gamma_L = 1.934e5 (FBR1 D2, from V3X); M_theta at both
  ends of V3X's range (3.20 and 10.24 canonical; 2.82 and 7.95 alt); mu_K = 1e9 per Mpc. A table at lambda = 1.1, 1.5,
  2, 5, 10, 100, 1e4 times the smallest unstable wavelength, and the long-wavelength limit.
- **Q2, the smallest unstable wavelength** lambda_c = 2 pi / k_c, k_c the root of omega^2 = 0, in AU.
- **Q3, the local cold-component density used.** rho_0 = rho~_min a0 / (K r_M) with rho~_min = 3.98e-6 (canonical) /
  3.36e-6 (alt): V3X `README.md` line 105, "Sun's response plus X3's minimum Galactic phantom, dust 0", the value FBR1
  D2 used. In kg/m^3 and Msun/pc^3. Beside it (Case A only): the standing-clock charge of the action at P9,
  rho_d = -mu_K^2 (phi + C) / K (FBR1 D2's "-mu_K^2 (phi + C) / K term"; STF1 P2's rho = mu_K^2 M_sun / (4 pi r)).
- **Q4, the mass of a clump one unstable wavelength across.** M_lambda = rho_0 lambda_c^3 (primary); the sphere of
  diameter lambda_c, (pi / 6) rho_0 lambda_c^3, printed beside. In Msun and in Earth masses. Also at the cosmic mean
  cold density (Case B outside R_3): rho_c = omega_d x 3 (100 km/s/Mpc)^2 / (8 pi G), with the record's footing
  pair (omega_d, h) as in STF1 `stf1_posthoc.py` line 19 -- the record's own cold density, not a look-up; the baryon
  density used in section 4 is rho_c / 5.41.
- **Q5, e-folds available.** N = t / tau for t = 0.1 Gyr, 0.23 Gyr (one Galactic orbit, stated, not from the record),
  4.57 Gyr (the Solar System's age) and 13.8 Gyr. Uniform, static background (the Jeans swindle): stated as such.

## 3. Case A's prediction in the Solar System (frozen choice of branch)

- **Primary: the standing-clock branch.** The static background of the action at P9 carries rho_d = -mu_K^2 Xi / K
  with Xi = phi + C. Including the dust's own gravity, the background obeys (lap + mu_K^2) phi = K rho_b - mu_K^2 C
  (Helmholtz; the same operator that gives the Jeans band). With C = 0 (phi -> 0 far from an isolated Sun):
  phi = -G M cos(mu r) / r. Reported: the mean rho_d inside Saturn's orbit (9.537 AU, STF1's radius), and the extra
  radial acceleration at Mars (1.524 AU) and Saturn (9.537 AU). **C-robustness:** the minimum over C of
  max(|g_extra(Mars)| / bound_Mars, |g_extra(Saturn)| / bound_Saturn), C entering as a uniform density -mu_K^2 C / K.
  This branch is primary because rule 4's law needs the standing clock, and STF1 / the decision of 2026-12-03d quote it.
- **Beside (never the Case-A word): the free-falling-clock branch.** Xi ~ 0, the cold component is ordinary dust at
  the ambient rho_0, focused by the Sun: rho <= rho_0 (1 + 2 G M / (r v^2)) for v = 1 km/s and 20 km/s (stated
  speeds), and the density contrast the Jeans band would need at the Sun to reach the bound.
- **Supply check** of the primary branch: the radius of the sphere of ambient rho_0 holding the charge inside Saturn's
  orbit, and its free-fall time; compared with the Sun's Jacobi radius (r_J = (G M / (2 Omega^2))^(1/3), flat curve,
  V_c 229.8 km/s from MWD1, R_0 = 8.2 kpc stated).
- **Where the static branch exists:** rho_d >= 0 (V3X `FROZEN_CRITERIA.md` line 80) requires cos(mu r) >= 0, i.e.
  r <= pi / (2 mu) = 324 AU. Beyond it the action alone has no non-negative static state; there the prediction is the
  growing band, not an equilibrium.

## 4. Case B's prediction

- R_3 for the Milky Way from RGK1's committed layout grid (`rgk1_layout.npz`, R3_kpc, variant c, z = 0, log M_b 10.825;
  FBR1 KA-R3 reads 99.49 / 99.45 kpc), and for a star: a power-law fit of R_3 against M_b over the grid (log M_b 7-13),
  extrapolated to 1 Msun and labelled an EXTRAPOLATION far outside the grid; compared with the Sun's Jacobi radius.
- The fraction of local volume inside such radii: at the Sun (R_0 = 8.2 kpc against the Milky Way's R_3), and the
  cosmic upper bound f_V <= (4 pi / 3) R_3^3 / M_b x rho_b (every baryon in a slow system, R_3^3 proportional to M_b
  as fitted), with rho_b from the record's footing pair.
- Outside R_3 the band is the ordinary Jeans band of dust: Q1-Q4 at the cosmic mean cold density.

## 5. The candidate measurements (fixed list; source of each bound)

| id | measurement | what it bounds | bound's source |
|---|---|---|---|
| M0 | CMB-lensing Jeans line | mu_K >= 631 per Mpc | STF1 `RESULT.md` row S5 (GL1) |
| M1 | planetary ephemerides | extra mass inside planetary orbits: anomalous radial acceleration <= 1.4e-15 m/s^2 at Mars, <= 7.0e-15 at Saturn; mean extra density <= 1.1e-20 g/cm^3 inside Saturn's orbit | ARA2 `FROZEN_CRITERIA.md` line 51 (G3's S2, via ARA3 TABLE G3); STF1 `RESULT.md` line 121 (Pitjev & Pitjeva 2013) |
| M2 | Oort cloud, new-comet lanes | the comet-aphelion pattern V; OORT1's word NO POWER | OORT1 / OORT3D / OORT4 `RESULT.md` |
| M3 | wide binaries | (a) Case A's static field at 2-20 kAU against the record's DR4 velocity ratio (pooled 1.14-1.16, ARA3 TABLE line 77); (b) disruption by clumps, as heating relative to field stars | ARA3 TABLE G2 / line 77; (b) computed ratio, no look-up |
| M4 | microlensing | compact lenses; a clump lenses only if its surface density reaches Sigma_crit | computed Sigma / Sigma_crit for a source at 8 kpc, lens at 4 kpc (stated geometry); no look-up unless the ratio is within 1e3 of 1 |
| M5 | pulsar timing and other substructure probes | sub-solar-mass clumps | none in the record. No look-up: the published bounds assume a clump profile the linear band does not give. Word NOT EVALUABLE unless the record holds a bound |
| M6 | Lyman-alpha forest / small-scale power | power at k up to about 10 per Mpc | STF1 rows S3 / S6; STF2 C6 |

## 6. The words per measurement

- `NOT REACHED BY THE DATA`: the band's predicted signal lies outside the measurement's reach (scale, mass or
  surface density more than 1e3 below what the measurement can see, or at scales the measurement does not cover).
- `BOUNDED: INSIDE`: a stated bound exists and the prediction lies below it.
- `BOUNDED: OUTSIDE`: the prediction exceeds a stated bound.
- `NOT EVALUABLE`: with the reason (for example, needs the nonlinear outcome, or no bound in the record).

Per case and per footing. **The lane's word per case:** BOUNDED: OUTSIDE if any measurement reads OUTSIDE; else
BOUNDED: INSIDE if at least one reads INSIDE; else NOT REACHED BY THE DATA if at least one reads NOT REACHED; else NOT
EVALUABLE. If any measurement reads BOUNDED: OUTSIDE, RESULT.md says so at its top; what follows is the owner's.

## 7. Checks (fixed before any number)

- **KA1, known answer, first.** The growth code must reproduce from the record's inputs: k_c r_M = 38.59 (canonical) /
  35.10 (alt) to 0.1 %; lambda_c within 5 % of 1,300 AU; the long-wavelength e-fold 57 / 53 Myr to +-1 Myr; the UV
  limit omega^2 / (rho~ k^2) = 6.7e-4 / 8.1e-4 to two digits (FBR1 D2). If KA1 fails, no word: NO VERDICT.
- **KA2.** STF1 P2's mean inside Saturn, 1.747e-10 kg/m^3 = 1.59e7 x the bound (mu_K 1e9), reproduced to 3 digits
  from the 1/r form; and P3's 4.701e3 at 20 kAU (reproduced, then marked by section 3's domain).
- **Second route.** sympy: the root k_c and the long-wavelength limit of omega^2 from the closed form symbolically;
  the Helmholtz mass inside Saturn by scipy quadrature against the closed form; SI recomputation of the e-fold.
- **Twins (each must change a word or stop the run):**
  - T1: mu_K = 1e5 per Mpc. M1 (Case A, primary) must move from BOUNDED: OUTSIDE (if it reads so) to INSIDE.
  - T2: mu_K = 100 per Mpc. M0 must read BOUNDED: OUTSIDE.
  - T3: rho~_min planted x 100. KA1 must fail (e-fold about 5.7 Myr) and the run must print NO VERDICT.

## 8. Discipline

Light compute: one process, `caffeinate -i nice -n 17 python3 -I -B`, under 1.5 GB. No data fetch of any kind. No web
look-up is planned (section 5); if one is made it is HTML only, generic wording, every number PROVISIONAL with its URL
and a note that a summariser sits between the lane and the page. DEPARTURES.md append-only. Never "confirms",
"supports", "rules out", "closes" or "proves" a theory.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
