# CTS1 TRACE: host bounds, sheet row H6, and the forest and earlier bounds

Written first, before `cts1_grade.py` was run and before any graded CTS1 number existed. Read-only trace of the
record; it re-derives nothing. Paths are repository-relative; `file:n` is a line number. Stiffness convention of this
lane (FROZEN_CRITERIA.md:51-52): k_J = mu, physical, per Mpc; lambda = 2 pi / mu.
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

## 1. Host bounds

### 1a. OSP2 T1 KiDS row: mu <= 1.00 / 0.765 per Mpc

- OSP2 cites it at `closure_2026_12_10/OSP2_local_density_key_overlap/RESULT.md:25` (MK1 RESULT.md:55, :69; SLR2a
  FROZEN:109; FN4c FROZEN:28).
- Source: `fable52_push/MK1_one_dust_constant/RESULT.md:55`, row 6 "KiDS host-free, capped", `<= 1.00 / 0.765`. The
  table header `RESULT.md:46` reads "(per Mpc, physical; canonical / alt)". So **1.00 is the canonical footing and
  0.765 the alt footing**. As lengths: lambda = 2 pi / mu = 6.28 Mpc (canonical), 8.21 Mpc (alt).
- Gate: ONE1's frozen KiDS statistic, unchanged (MK1 `FROZEN_CRITERIA.md:42`): KO1 host-free lenses at the 1.6 R_h veto,
  R_s = A(outer)/A(inner), k fitted on the inner window, neighbours carrying the same capped profile; G-K1 all / late /
  early |diff| <= 2 sigma, G-K2 chi^2 <= 9.49, G-K3 early - late within 2 sigma. Above the bound "the outer windows
  empty" and the early types fail first (`RESULT.md:70-71`).
- Model: the action's own static equation with a quadratic K(Q), M_K' = -sig mu_K^2 r^2 Phi / G
  (`fable52_push/MK1_one_dust_constant/mk1_lib.py:6`), i.e. rho = -(mu^2 / 4 pi G) Phi (held well). **Capped**: total
  charge (halo plus dust) ends at PD1's 59.5 M_b (`RESULT.md:68`, FROZEN:24). Without the cap KiDS allows no mu_K at all
  (`RESULT.md:64-67`).
- Sample: KiDS-1000 isolated lenses, 0.1 < z < 0.5, log M* + 0.056 < 11 (FN4c `FROZEN_CRITERIA.md:28`, row P7).
- Caveat on record: the capped model's z crosses zero near mu_K 0.4-0.7; "a degeneracy between share and mu_K, not a
  measurement of mu_K" (`RESULT.md:72-75`).
- Reuse: SLR2a takes it as the W1 ceiling `mu_lim 1.00 / 0.765` (`closure_2026_11_20/SLR2a_action_level_keys/FROZEN_CRITERIA.md:108-109`).

### 1b. SV5 T0.3: lambda_J >= 20 Mpc

- Source: `closure_2026_11_06/SV5_growth_mechanism/README.md:30` ("n = 1 end state passes G5/G6/G7 only for lambda_J
  >= 20 Mpc (both footings; 15.8 Mpc gives KiDS -0.057 / -0.062)"); numbers `sv5_t0.out:15-17`: first passing grid
  value 19.9526 Mpc on both footings (grid `sv5_t0_iter3.py:20`, 31 log points 1-1000 Mpc), 15.8 Mpc fails G6.
- Pass rule `sv5_t0_iter3.py:21-25`: QX10 `grade_cell`, G5 pass, |G6 shift| <= 0.05, |G7 shift| <= 0.15.
- Gate (QX10 iter_2, `closure_2026_11_06/QX10_window_hardening/iter_2_capture_dynamics/FROZEN_CRITERIA.md:19-24`):
  G5 dust inside R_opt <= 0.3 M_b (reference galaxy + 5 most massive SPARC as discs); G6 mean shift of the KiDS lens
  points <= 0.05 dex, the points being Brouwer et al. 2021 Fig. 9 isolated-lens RAR, four stellar-mass bins
  (`closure_2026_11_06/QX5_cluster_terms/qx5.py:105-112`), each a point mass; G7 ellipticals <= 0.15 dex. The binding
  gate at 15.8 Mpc is G6 (KiDS RAR).
- Model: n = 1 barotropic hydrostatics p = K rho^2, K = G lambda_J^2 / (2 pi), in the law-on potential
  (`qx10_i2.py:3`, `:39`, `:42-45`). Retained mass FCAP R M_b = 0.76 x 5.56 M_b, closed profile with rho = 0 at its
  edge inside r_ta (`qx10_i2.py:42-45`, `:137`, `:146`). **Uncapped** in MK1's sense (no total-charge cap).
- Length convention: c_s^2 = 2 K rho, so k_J^2 = 4 pi G rho / c_s^2 = 2 pi G / K = (2 pi / lambda_J)^2: lambda_J is the
  same 2 pi / mu as here, and n = 1 hydrostatics rho = Delta H / (2K) = pi Delta H / (G lambda^2) equals MK1's
  rho = mu^2 Delta H / (4 pi G). SV5's growth code uses the same mapping, k_J = 2 pi / lambda (`sv5_t0_iter3.py:37-38`).
- As mu: **mu <= 2 pi / 19.9526 = 0.3149 per Mpc** (0.3142 at 20 Mpc), the same on both footings.

### 1c. Why they differ, and which is stricter

- Same length definition (2 pi / mu) and the same static held-well equation; neither uses the single-fluid growth factor
  (both are static). They differ in **the end state and the gate**: SV5/QX10 keep an uncapped 0.76 R M_b of dust bound
  in each host and grade the KiDS RAR mean shift (Brouwer et al. 2021 isolated bins, point masses) plus SPARC G5 and
  ellipticals G7; MK1 caps the total charge at 59.5 M_b (so extra stiffness only moves the share inward) and grades
  ONE1's host-free outer/inner ratio on the raw KiDS-1000 isolated lenses with neighbours. The samples overlap in origin
  (KiDS-1000 isolated lenses, z 0.1-0.5) but are different products (published RAR bins vs a raw rebuild).
- **Stricter: SV5 T0.3, mu <= 0.3149 per Mpc**, on both footings (canonical 0.3149 < 1.00; alt 0.3149 < 0.765).
- A third record number exists and is not in the frozen list: census_A C56, KiDS hosts mu <= 0.063 per Mpc
  (`closure_2026_11_20/SLR1_second_law_requirements/census_A.md:117`, AeST lanes H1/H2, written "one length 1/mu").
  Not traced further; CTS1 reports one E-host row at it, beside, ungraded for the word.

## 2. Sheet row H6

- `closure_2026_11_20/SLR1_second_law_requirements/REQUIREMENTS.md:31` (H6, rows A.R34) <- `census_A.md:46` (R34) <-
  `rebuild_2026_10_22/COLD_SECTOR_SPEC_2026-10-24.md:33` (R7) <- `rebuild_2026_10_22/X29_late_power_shear/README.md:8-24`.
- Data: raw KiDS-1000 xi+- (and DES Y3, not diagnostic), scored by CFG654's native scorer against the stored S0
  framework control (NCS0, 1024^3), with assumption A: the linear T^2 multiplies the nonlinear P (`README.md:3-6`).
- "T^2(k = 1 h/Mpc, z 0) >= 0.835": the lowest T^2 among X29's survivors (KiDS dchi2 < 9, the frozen verdict rule,
  X29 `FROZEN_CRITERIA.md:51-53`); finitely excluded points have T^2 <= 0.766 / 0.811 (`README.md:17, :20, :22-24`).
  So it is a **data edge** read off a sampled family (the 0.81-0.835 gap is unresolved), not a design tolerance.
- "sigma8 loss <= 1 %": the survivors' sigma8 ratio range 0.991-0.999 (`README.md:18, :24`). T^2 and sigma8 were
  "reported" quantities in X29's criteria (`FROZEN_CRITERIA.md:58`), not gates; the 1 % is **a property of the
  surviving family's T^2 shapes**, not an independent data limit and not a design tolerance.
- "c_s today <~ 270-330 km/s": survivors' cosmic C0 96-329 (canonical) / 89-268 (alt) km/s (`README.md:19`).
- Method: T^2(k, z) = (delta_m / delta_m,ref)^2 from X22's linear two-fluid ODE, delta_m = f_c delta_c + f_b delta_b,
  reference c_s = 0 (`x29_late_power_shear.py:38-49, :98-108`). sigma8 ratio = sqrt(int P T^2 W^2 k^2 dk /
  int P W^2 k^2 dk), top hat R = 8, P = **the S0 box's z = 0 nonlinear P(k)** (`x29_late_power_shear.py:110-112`, file
  `../_external_data/cfg654_work/NCS0/cfg654*_S0_*.json`, `:63-64`).
- **That S0 file is not present on this machine** (the `_external_data/cfg654_work/NCS0/` folder does not exist). The
  sigma8 method cannot be reproduced as written. CTS1 therefore grades the T^2 part of G-H6 and reports a best
  sigma8-loss estimate with the harness's own CLASS linear P(k, z 0) in place of the S0 box P, labelled as such; the
  sigma8 part is NOT GRADED.
- Derived with the single-fluid term? **Yes**: X22's ODE subtracts (c_s k / aH)^2 delta_c from the cold row
  (`x29_late_power_shear.py:41-44`, verbatim from `X22_cosmic_dust_window/x22_cosmic_dust_window.py:488-496`). The edge
  0.835 is stated on T^2 at one k, so it transfers to another growth law only as far as T^2's shape near k = 1 h/Mpc
  is similar.

## 3. Forest and earlier bounds (from OSP2 T1 as given; not re-derived)

| bound | source chain | derived with the single-fluid term? |
|---|---|---|
| mu >= 17.02 at z 2-3 | OSP2 RESULT.md:21 <- FLH1 `closure_2026_11_28/FLH1_field_law_cold_part_not_gathering/FROZEN_CRITERIA.md:52`: mu_F = sqrt(4 pi G rho_c(z 2)) / c_s with c_s <= 13 km/s <- census_A.md:25 (R13) <- COLD_SECTOR_SPEC:29 (R2) <- X22 `README.md:16, :73-79` (p = 3: c_s 5.94 / 12.2 km/s at z 3 / 2, forest UNDECIDED) | **Yes, twice**: the c_s values come from X22's single-fluid ODE (`x22_cosmic_dust_window.py:488-496`), and the translation c_s -> mu is the single-fluid Jeans relation (FLH1 FROZEN:52). The underlying data line is a T^2 cut family, lambda_hm <= 0.42 Mpc/h (X22 `README.md:29-33`), which is not fluid-specific. |
| mu >= 198.25 at z 3400 | OSP2 RESULT.md:22 <- MK1 RESULT.md:50 (row 1) <- KD1 B1a `closure_2026_11_06/KD1_unpinned_kq_dust/FROZEN_CRITERIA.md:64`: w(z 3400) <= 0.01 on QX17's FRW w(a) | **No**: a homogeneous background equation of state, no perturbation term. |
| mu >= 8.89e6 at BBN | OSP2 RESULT.md:23 <- CP02 `research_closure_2026_11_12/closure_push_02/RESULT.md:7`, `growth_derivation/BBN_STATIC_AUDIT.md:15-28`: rho_stiff / rho_r <= 0.067 at T = 0.1 MeV | **No**: exact homogeneous background (stiff energy against radiation). |

Prior art on record: CP02 `growth_gate_audit/RESULT.md:9-20` already wrote the corrected linear equations (cold row
K nbar mu^2 / (mu^2 + (k/a)^2), baryon row sourced by all of nbar delta_d) for a constant mu from z 1090, without a PR4
likelihood. MK1 RESULT.md:3-13 carries the same correction as a forward notice. CTS1's arm S is that equation on SV5's
harness with a switched mu(a).
