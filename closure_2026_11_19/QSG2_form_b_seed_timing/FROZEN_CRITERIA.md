# QSG2_form_b_seed_timing: FROZEN CRITERIA (written before any script prints a graded number)

kappa = 1/2 FITTED; not theory closed. Adopts nothing. TEST lane under form B (owner decision 2026-11-09). No
particle; the cold component is "cold dark energy" (a gravitating field, w about 0, never a particle). Nothing here says
the data favour the framework. Footings canonical / alt graded separately, never pooled. Untracked; no git action.

**Not blind.** Known before this file: EB1 / EB1b (bare law, form A: nothing collapses before z ~ 0.5; QSO1 timing fails);
the F1A cold-reference best fits (omega_d 0.12094 / 0.12089, ln10^10 A_s 3.075 / 3.081, i.e. close to Planck LCDM); MK1
row lines (198, 2.512e4, 8.9e6 per Mpc); COL1 / TPA1 suppression form; one CAMB timing test (34 s at k_max 4000/Mpc,
age at z 7.04 about 752 Myr on a test cosmology). No halo abundance, seed redshift or M_BH was computed before this file.

## Question
Under form B, where the cold component is cold dust before collapse with share R = omega_d/omega_b, can the halos that
host a black-hole seed form early enough, in the volume per QSO1-like object, for Eddington growth to reach A2744-QSO1's
mass by z = 7.0451? Same pipeline for Planck 2018 LCDM. How cold (how large mu_K) must the action's clock be to keep it?

## Inputs (none fitted here)
- **Cold reference (per footing):** `closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_<foot>_cold.json` "pars"
  (h, ob, oc, lnA, ns, tau). CAMB 1.6.6 as F1A: mnu 0, nnu 3.046, TCMB 2.7255, flat, Lambda, A_s = exp(lnA) 1e-10.
- **LCDM comparator:** Planck 2018 TT,TE,EE+lowE+lensing best fit (Paper VI, Table 2, best-fit column, from memory, no
  download): omega_b 0.022383, omega_c 0.12011, H0 67.32, tau 0.0543, ln10^10 A_s 3.0448, n_s 0.96605, one massive
  neutrino 0.06 eV, nnu 3.046. Same CAMB call, same pipeline. Halo spectrum: CDM + baryons (`delta_nonu`) for all.
- **a0:** a0kit.footings() (canonical 9.3542e-11, alt 1.1356e-10 m/s^2), part D only; flat in z (TIE).
- **QSO1:** z_obs = 7.0451; targets log10 M_BH in {6.9, 7.3, 7.7} (task range, lane L324). Headline target 7.3.
- **Volume per object:** V = 1/n_LRD, n_LRD in {1e-5, 1e-4} cMpc^-3 (PROVISIONAL bracket; sister lane QSG1 may amend
  it; any amendment is filed as AMENDMENT_A#.md before the numbers it affects; provisional numbers stay reported).
- **Growth:** Salpeter e-fold time t_E = (sigma_T c / 4 pi G m_p) eps/(1 - eps) = 450.7 Myr x 0.1/0.9 = 50.1 Myr (EB1),
  eps = 0.1; duty cycle D in {1, 0.5}. M(z_obs) = M_seed exp(D [t(z_obs) - t(z_seed)] / t_E). Super-Eddington
  lambda_Edd in {2, 5} at D = 1: reported, never graded. t(z) = CAMB physical_time on each cosmology's own background.

## Method
**A. Linear power.** CAMB linear P_cb(k, z) on z in {6..40 step 1, 42..80 step 2}, k_max 4000/Mpc, per cosmology.
Cut spectra: P_cut = R(k, z; mu_K)^2 P_ref, R = delta_m,cut / delta_m,ref from a two-fluid sub-horizon growth ODE in
x = ln a on the footing's own cold-reference background (radiation incl. massless nu, matter, Lambda; the stiff partner
of MK1 row 1 is NOT in the background: stated limit, valid in the record's sense for mu_K >= 198):
- delta_c'' = -(2 + dlnH/dlna) delta_c' + 1.5 [Omega_c(a) S delta_c + Omega_b(a) delta_b] (- pressure term, polytrope)
- delta_b'' = -(2 + dlnH/dlna) delta_b' + 1.5 [Omega_c(a) X delta_c + Omega_b(a) delta_b] - (k c_b / aH)^2 delta_b
- k_c(a) = mu_K a (comoving). Brackets: **POLY** (law off, n = 1 polytrope): self term 1.5 Omega_c delta_c minus
  pressure 1.5 Omega_c (k/k_c)^2 delta_c, the implied sound speed capped at c (pressure term <= (k c/aH)^2); **TPA1**
  (law on): S = 1/(1 + (k/k_c)^2), no pressure. Primary X = 1 (the cut acts on the cold self term only; baryons feel the
  full cold gravity). Reported variant **TPA1-all**: X = S as well. Reference: S = 1, X = 1, no pressure.
- Start: each k at a_H/0.594 (horizon entry k = a_H H(a_H)/c; Hu-Sugiyama Meszaros start) with delta_c = 0,
  delta_c' = 1. Baryons: delta_b = delta_b' = 0 until the drag epoch z_d = 1060 (Silk-erased, tightly coupled; valid for
  k >~ 1/Mpc, which is where the cut acts), then released. Gas temperature T_b = T0 (1+z) / [1 + ((1+z_t)/(1+z))^2]^(1/2),
  z_t = 150; c_b^2 = (5/3) k_B T_b / (1.22 m_p).
- POLY fast-oscillation regime (net frequency Omega > 25 per e-fold): WKB envelope, amplitude x sqrt(Omega_in/Omega_out)
  x exp(-1/2 int (2 + dlnH/dlna) dx); at exit the mode is integrated for both phases and R is the phase rms
  sqrt((D_0^2 + D_1^2)/2) (phase averages over a k bin). Baryons restart from 0 at WKB exit.
- k grid 80 points log 1e-3 to 4e3/Mpc; R^2 interpolated linearly in ln k; R = 1 below 1e-3.
- mu_K grid 10^(2.00, 2.25, ..., 8.00) per Mpc (25 values), both brackets, both footings.

**B. Halo abundance.** Sheth-Tormen (A 0.3222, q 0.707, p 0.3), delta_c = 1.68647, rho_m = rho_cb comoving.
- **Primary (cold reference and LCDM labels):** top-hat sigma(M).
- **Cut spectra (mu_K scan):** sharp-k sigma, M = (4 pi/3) rho_m (2.5 R)^3; caveat: the sharp-k normalisation c = 2.5 is
  a calibration; the mu_K scan compares sharp-k against sharp-k (its own mu_K -> infinity), never against top-hat.
- dn/dlnM = (rho_m / M) f(nu) |dln sigma / dln M| on 300 masses 1e3-1e14 Msun; ln sigma interpolated cubic in ln(1+z).
- Thresholds: T_vir (Barkana & Loeb 2001 eq. 26, mu = 1.22, Delta_c = 18 pi^2 + 82 d - 39 d^2, d = Omega_m(z) - 1):
  minihalo T_vir >= 2e3 K; atomic-cooling T_vir >= 1e4 K.
- **First halo in V:** z_first = largest z on a 0.01 grid (z 6 to 80) with n(>M_min(z), z) V >= 1. If none above z 6:
  "none".
- Host: N_host = n(> 1e10 Msun, z_obs) V, reported YES (>= 1) / NO per n_LRD end.

**C. Seed channels.** LIGHT: 100 Msun at z_first(minihalo). HEAVY-4: 1e4 Msun and HEAVY-5: 1e5 Msun at
z_first(atomic). log10 M_reached at z_obs for D = 1 and 0.5.

**D. Feeding (reported bracket, never a gate).** Per footing: r_M = sqrt(G M_BH/a0) vs Bondi r_B = G M_BH/c_s^2 (gas
T 2e3 and 1e4 K, mu 1.22) for M_BH in {1e2, 1e4, 1e5, 10^7.3}; g_N(r_B)/a0 = (r_M/r_B)^2. Eddington limit inside r_M:
Newtonian (stated). Inflow: Mdot = 0.975 sigma^3/G (Shu) for the law's isothermal arrangement sigma^2 = (1/2)
sqrt(G M_b a0), M_b = M_tot/(1 + R), R = oc/ob (F1A), vs an NFW halo of the same M_tot (Delta = 18 pi^2 + 82 d - 39 d^2,
c = 4, sigma = V_max/sqrt 2), M_tot in {1e8, 1e9, 1e10, 1e11}, z in {7, 10, 15}.

## Labels (per footing, per channel; graded only if KA1-KA4 all pass)
- **TIMING** (cold reference, top-hat ST, eps 0.1, D = 1, target 10^7.3): **MET** if log M_reached >= 7.3 at both
  n_LRD ends; **NOT MET** if at neither; **SPLIT** if only at n_LRD = 1e-5. The full grid (D 0.5, targets 6.9 / 7.7)
  is reported with MET flags, same rule.
- **TIED / SEPARATED vs LCDM:** TIED if, at both n_LRD ends, |ln(1+z_first,cold) - ln(1+z_first,LCDM)| <= 0.05 and
  |log M_reached,cold - log M_reached,LCDM| <= 0.30 dex (D = 1), and the TIMING label is the same; else SEPARATED.
- **Coldness requirement (per bracket POLY / TPA1, per channel, per footing, per n_LRD end):** mu_K,min = smallest grid
  mu_K such that the sharp-k headline cell (D 1, target 7.3) is MET there and at every larger grid value. Words:
  mu_K,min < 2.512e4 **BELOW CMB-LENSING LINE**; 2.512e4 <= mu_K,min <= 8.9e6 **BETWEEN CMB AND BBN LINES**;
  > 8.9e6 **ABOVE BBN LINE**; no grid value **NONE IN GRID (> 1e8)**; if the sharp-k cold reference itself is not MET:
  **N/A (not met at reference)**. If MET at 1e2: "<= 1e2, BELOW CMB-LENSING LINE" (the 198 background line is named
  beside). Reported beside: mu_K at which z_first ties the reference (|d ln(1+z)| <= 0.05), the TPA1-all variant, and
  the nonlinear line mu_K,vir = 1/r_vir,phys of the threshold halo at the reference z_first.

## Known answers (must pass for any label)
- **KA1** mu_K -> infinity (1e14): max |R^2 - 1| <= 1e-3 over all k, z, both brackets; and the sharp-k z_first of every
  channel equals the sharp-k cold reference to 0.01.
- **KA2** Sheth-Tormen vs colossus at z = 10 (colossus planck18, EH98 spectrum): this code's top-hat sigma on colossus's
  P(k) and its ST dn/dlnM on that sigma agree with colossus sigma and massFunction('sheth99', q_out 'dndlnM') to 1 %,
  M 1e6-1e11 Msun/h.
- **KA3** t_E(eps 0.1) = 50.08 Myr to 0.1 %.
- **KA4** T_vir-mass: T(M(T)) = T to 1e-8; BL01 eq. 26 equals mu m_p G M / (2 k_B r_vir) (r_vir from Delta_c rho_c(z))
  to 1 %.
- Reported, not gates: CAMB age at z_obs vs a direct integral (0.5 %); LCDM sigma_8 vs Planck's 0.812; ODE reference
  shape vs CAMB's transfer shape at z 20; top-hat vs sharp-k z_first at the reference (filter caveat).

## MUTATE
QSG2_MUTATE=1: the cold reference spectrum in the primary (top-hat) timing path is replaced by TPA1 at mu_K = 1e3. At
least one headline TIMING label must change on each footing; else MUTATE FAIL (reported; the gate is then called
insensitive). Outputs carry _MUTATE and go to separate files.

## Limits stated now
Linear theory and spherical-collapse thresholds only; no feedback, no LW background, no fragmentation, no streaming
velocities; the cut is applied in linear theory only (the nonlinear line is reported, not graded); one seed per first
halo; growth is uninterrupted Eddington at the stated duty cycle. TIMING is about whether the timing allows QSO1, not
about whether it happens.

## Compute
nice -n 15, OMP_NUM_THREADS = 1, RAM < 2 GB, no downloads; wall time logged in every .out and tallied in RESULT.md.
