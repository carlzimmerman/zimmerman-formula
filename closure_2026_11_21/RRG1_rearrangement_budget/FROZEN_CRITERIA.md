# RRG1 FROZEN CRITERIA: can gathered charge be rearranged to put the law exactly inside caustic k?

2026-11-21. Scratch TEST lane, untracked (commit freeze until Gaia DR4). Written before any graded number of this lane
was computed. Its sha256 is in FROZEN_SHA256.txt; it is never edited; changes go in AMENDMENTS.md (POST HOC if after
numbers). Cold dark energy is a gravitating field component, never a particle. Footings canonical / alt, never pooled.
A budget test only: it says nothing about dynamics (whether any process moves the charge). Adopts nothing.
kappa = 1/2 FITTED; not theory closed.

## 1. Inputs (read-only, executed from their own paths; nothing on disk changes)

- SRH1's `srh1_lens.py` prefix (up to its "# ---------------- runs, checkpointed" marker), exactly as XJ1's
  `xj1_lens.py` executes it: `halo(ft, lMb, z)` -> (X_s, x_s, x_ta, x_fold, r_M), FRZ1's `m_nfw`, `Mph`.
  Units: charge in M_b, radius in r_M = sqrt(G M_b / a0[ft]).
- The reference cold charge (FZS1's N-body-calibrated layout, the one XJ1 calls C_R):
  C_R(<x) = X_s m_nfw(min(x, x_ta)/x_s) / m_nfw(x_ta/x_s). It reaches X_s at r_ta (x_ta).
- The law's demand: C_B(<x) = min(Mph(x), X_s), Mph(x) = X(x) = (sqrt(1+4x^2) - 1)/2 (XJ1's C_B, capped at the share as
  in XJ1's profile_E).
- Caustic radii: XJ1's shell runs `closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/shells/
  xj1_shells_<ft>_M<lM>.json`, series columns 6 (R_2_kpc) and 7 (R_3_kpc); R_zv = column 3 (FLD1's R_ta_kpc, the
  zero-velocity surface in XJ1's naming); read at z by XJ1's reader (interp in z of the series sorted by z).
  r_ta = the halo model's turnaround radius x_ta (FRZ1). R_zv and r_ta are different surfaces; both are used.
- Grid: footings canonical, alt; log M_b in {8.0, 9.0, 9.4, 10.0, 10.45, 10.7, 10.9, 11.2, 11.5} (XJ1's s-table grid,
  all shell-run nodes, so no mass interpolation); k = 2, 3. Graded at z = 0; z = 0.3 reported only, never a word.
  No v* boundary is applied (as in XJ1's s table): every mass is treated as below v*.

## 2. Quantities (per footing, mass, k; x_k = R_k / r_M)

- D_k  = C_B(<x_k) - C_R(<x_k)            needed inflow into R_k (negative = surplus that must move out)
- A_ta = C_R(<x_ta) - C_R(<x_k)           gathered reference charge outside R_k, inside r_ta
- A_zv = C_R(<x_zv) - C_R(<x_k)           gathered reference charge outside R_k, inside R_zv
- phi_ta = D_k / A_ta,  phi_zv = D_k / A_zv
- reported beside: s_k = C_R(<x_k) / C_B(<x_k), x_k, x_zv, x_ta, X_s.

## 3. Words (z = 0)

Per footing and k (four words), over all nine masses:
- REARRANGEMENT ALLOWED: at every mass, D_k <= 0 or 0 <= phi_zv <= 1.
- NEEDS NEW CHARGE: phi_ta > 1 at any mass.
- MIXED: otherwise.
Per footing (two words): the worse of its k = 2 and k = 3 words (NEEDS NEW CHARGE > MIXED > REARRANGEMENT ALLOWED).

Second reported word, per footing and k, for phi_zv and for phi_ta: MONOTONIC INCREASING / MONOTONIC DECREASING / NOT
MONOTONIC in M_b over the nine masses (strict), with min and max.

## 4. Key screen (Q2, z = 0, primary phi = phi_zv; phi_ta reported with the same statistic)

Keys, per mass, footing, k:
- (a) r_M / R_k = 1 / x_k
- (b) g_N(R_k) / a0 = 1 / x_k^2 (point-mass baryons). Under the fit below (b) is exactly (a) with p halved, so (a) and
  (b) give the same statistic; stated here before the numbers.
- (c) rho_DE / rho_mean(<R_k), rho_mean = M_b (1 + C_B(<x_k)) / (4/3 pi R_k^3) (baryons plus the law's demand),
  rho_DE = (1 - Om) 3 H0^2 / (8 pi G) with FRZ1's h and Om (constant in time).
- (d) orbits at R_k since caustic k formed (a proxy; the shell runs carry no per-shell turnaround times):
  N_k = (t(z) - t_k,form) / (2 pi R_k / v_k), t_k,form = the first series time at which column R_k > 0,
  v_k^2 = G M_b (1 + C_B(<x_k)) / R_k (the law's speed at R_k). Times from the series' column 0 (Gyr).
- (e) the law's own ratio C_B(<x_k) / C_B(<x_ta) (= C_B(<x_k) / X_s, since the demand at r_ta is capped at the share).
- (n) NULL key: M_b / 1e10 M_sun. Every key above is a smooth function of M_b at z = 0, so the null is the control.

Statistic, per (footing, k, key):
- S1, used if phi > 0 at all nine masses: least squares of log10 phi = log10 A + p log10 key (A, p fitted);
  statistic = max |residual| in dex; passes if <= 0.05 dex.
- S2, used if any phi <= 0: least squares of phi = a + b log10 key; statistic = max |residual| / (max phi - min phi);
  passes if <= 0.05.
A row (footing, k) is NOT DISCRIMINATING if the null key (n) passes on it. A key is a CANDIDATE only if it passes on all
four rows (both footings, k = 2 and 3) for phi_zv and the null fails on at least one of those rows; it is reported as a
CANDIDATE, never a result. Otherwise: NO KEY PASSES / NOT DISCRIMINATING (with the row list).

## 5. Known answers (run before the graded numbers; any failure makes every word NOT EVALUABLE)

- KA1: s at f = 2 (C_R(2 x_fold) / C_B(2 x_fold)), z 0, log M_b 8.0, 10.45, 11.5, both footings, by this lane's own
  formula, rounded to 3 decimals equals the value printed in XJ1's `xj1_lens.out` (parsed from the file), and equals
  SRH1's `profile(...)["s"]` to 1e-12 relative.
- KA2: X(60.00) rounds to 59.50 and X(5.889) to 5.41 (AMT1); Mph(x) equals X(x) to 1e-12 on x in [0.01, 1e3].
- KA3: R_2 / R_fold and R_3 / R_fold at z 0 are within 0.01 of 0.68 and 0.535 at every graded mass and footing.
- KA4: each shell run's first five series columns equal SRH1's loaded FLD1 series (same footing and mass) to 1e-9
  relative.
- KA5: A_ta + C_R(<x_k) = X_s to 1e-12 relative at every row.

## 6. MUTATE twin (must bite)

- M1: demand C_B multiplied by 1.5 everywhere (the cap X_s also multiplied). Must change at least one of the four
  (footing, k) words; if it changes none, the lane reports MUTATE DID NOT BITE beside its words.
- M2 (reported only): demand multiplied by 0.5.
Each twin writes its own outputs (`rrg1_MUTATE_M1.*`, `rrg1_MUTATE_M2.*`).

## 7. What the lane cannot say

The reference layout C_R is FZS1's NFW (Duffy concentration, N-body calibrated), so A_ta, A_zv and D_k carry an
LCDM-like assumption about where gathered charge sits. The caustic radii come from FLD1's reflecting-centre shell
device. The lane tests a budget, not a mechanism: an allowed rearrangement is not shown to happen.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
