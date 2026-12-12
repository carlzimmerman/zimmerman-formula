# ELV1 addendum A6 — RESULT: what "healthy" means for the galaxy medium on R^3

Criteria: `FROZEN_CRITERIA_A6.md` (committed alone, 5d070aaa53 locally; origin hash in the push log). Carl's decision
(2026-12-11). Information only: this adopts nothing and changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.

## Verdict

| item | word |
|---|---|
| 1. (d) no growing mode | **NO GROWING MODE PROVED (scope: every C^1 time-independent symmetric medium with K >= k0 > 0 and G >= 0, from the wave equation on a window; for any continuous medium, the record's galaxy `galG` included, given energy conservation, which for `galG` is OPEN at the centre)** |
| 2. (b) exterior log-Hardy | **EXTERIOR LOG-HARDY PROVED (galaxy, support in r > rho)** |
| 2. (c) local energy decay | uniform host: **PROVED in the integrated bulk form** (item 3); the step that restates the bulk integral as a weighted local-energy integral (integral monotonicity with A3's pointwise bulk bound `morawetz_neon_bulk`) is not written as one Lean theorem. Galaxy: **OPEN (step: a variable-medium Morawetz multiplier whose bulk is >= 0 for the anisotropic `galG`, and energy conservation at the centre)** |
| 3. uniform host Morawetz | **MORAWETZ PROVED (uniform host, window class, WITNESSED)** |

The strongest health statement A6 can give for the galaxy medium on R^3 is (a) + (d) + (b):
- the energy is conserved (A5's window theorem, for C^1 media) and non-negative (A3);
- no solution grows exponentially: m(t) = int psi^2 obeys m(t) <= (m(0) + 2 E(0)/(k0 eps^2)) e^{eps t} for every
  eps > 0, so growth at any exponential rate can last only a time fixed by the data;
- the medium controls psi^2 with the critical two-dimensional weight on every exterior r > rho:
  int g1 psi^2/(4 r^3 log(r/rho)^2) <= int G_gal grad psi . grad psi.

A global weighted Hardy (A4: FAILS, Lean no-go) and therefore a global Morawetz estimate of A3's form are not
available for the galaxy. Local energy decay for the galaxy is not proved. Nothing here needs a spectral gap.

## What Lean proves (library ELV1, namespace ELV1.D3)

| criteria id | theorem | module | statement |
|---|---|---|---|
| D-a | `growth_bound` | Grow7 | K, G continuous, K >= k0 > 0, G >= 0, psi C^2 with a compact Ks holding its support on (-1, T+1), and E(t) = E(0) there: for every eps > 0 and t in [0, T], m(t) <= (m(0) + 2 E(0)/(k0 eps^2)) exp(eps t). No derivative of G is used (`kin_le_energy`, `l2s_hasDeriv`, `l2s_deriv_le`) |
| D-b | `growth_bound_wave` | Grow7 | the same for C^1 media from K psi_tt = div(G grad psi) on the window (through A5's `energy_conservedW`) |
| D-c | `growth_time_bound` | Grow7 | if c exp(lambda t) <= m(t) on [0, T] (lambda, c > 0), then T <= 2 (m(0) + 8 E(0)/(k0 lambda^2))/(c lambda) |
| D33 | `growth_bound_galaxy` | Grow7 | D-a for the record's `galG` lifted to spacetime (continuous, positive semidefinite through `galG_lower`), given energy conservation (departure D33) |
| D-w | `shift_mem`, `shift_ne_zero` | Grow7 | for A, B > 0 and every T >= 0, A5's wave shifted in time, psi_T(t, x) = psiW(t - T, x), is in D-b's class on (-1, T+1) for K = A, G = B I, and is not 0 (`psiW_suppS`, `pdi_translate`, `pdi2_translate`) |
| X-a | `wGal_ext` | Hext7 | on r > rho, w_gal >= g1/r, g1 = k/((1 + R0^2/rho^2)(a0 + k/(2 R0))) |
| X-b | `divV_FE`, `FE_sq`, `contDiffOn_FE` | Hext7 | F = x mE(s), mE(s) = -g1/(log(s/rho^2) s sqrt s), is C^1 on r > rho, div F = 2 g1/(log(s/rho^2)^2 s r), \|F\|^2 = Q (g1/r) |
| X-c | `galaxy_exterior` | Hext7 | for psi C^1 with compact support in r > rho: int g1 psi^2/(4 r^3 log(r/rho)^2) <= int G_gal grad psi . grad psi |
| X-w | `psiX_test`, `psiX_ne_zero` | Hext7 | a radial bump in 2 rho^2 < r^2 < 3 rho^2 is a non-zero member of X-c's class |
| U-a | `pdiM_zero`, `pdiM_succ`, `pdiM2_zero`, `pdiM2_succ` | Host7 | the chain rule through liftM M (t, y) = (t, M y), once and twice |
| U-b | `host_to_mink`, `mink_to_host` | Host7 | K psi_tt = div(M M^T grad psi) at (t, M y) gives K phi_tt = Laplacian phi at (t, y), phi = psi o liftM M; and the converse with N M = 1 |
| U-c | `host_supp` | Host7 | the window support carries over with the compact M^{-1} Ks |
| U-d | `eDen_transfer`, `energy_transfer`, `integral_comp_mulVec` | Host7 | E_Mink(phi)(t) = \|det M\|^{-1} E_host(psi)(t) (Mathlib's linear change of variables for Haar measure) |
| U-e | `host_morawetz` | Host7 | int_0^T int bulk(K, 1, aN R, bN R)(phi) <= 2 max(2, 5K) \|det M\|^{-1} E_host(psi)(0) for psi C^2 with the host equation and a compact support on (-1, T+1), det M != 0 |
| U-f | `host_factor` | Host7 | every positive definite G is M M^T with det M != 0 (Mathlib's star factorisation of a non-negative matrix) |
| U-w | `host_witness_mem`, `host_witness_ne_zero` | Host7 | for every K > 0 and invertible M, psiW o liftM M^{-1} (c = sqrt(1/K)) is a non-zero member of the host window class at T = 0 for G = M M^T |

In words:
- Item 1. The bound uses only that the energy is conserved and controls (k0/2) int psi_t^2: then
  d/dt int psi^2 = 2 int psi psi_t <= eps int psi^2 + (2/(k0 eps)) E(0), and Gronwall's comparison on
  (m + c) e^{-eps t} closes it. Since eps is arbitrary, no solution of the class grows at an exponential rate for
  longer than D-c's time. The galaxy medium enters through D-a: its G is continuous and positive semidefinite
  (A4's `galG_lower` with w_gal >= 0), so D-a applies to it whenever the energy is conserved. The record proves
  `galG` continuous only: it is built from form B's flux, which is C^1 (`Jv_contDiff`), so `galG` is not proved C^1;
  at the centre, where grad Phi_0 = 0, the linearised medium behaves like |x| and the classical equation needs the
  weak form there. The galaxy's K is not defined in the Lean record; D-a asks K >= k0 > 0.
- Item 2 (b). The medium falls like 1/r, which makes R^3 behave like the plane for Hardy: no inequality survives a
  support that reaches r <= rho (A4), and on the exterior the sharp weight is the logarithmic one. The proof is A4's
  field Hardy `hardy_field_medium` with F = -g1 x/(log(s/rho^2) s r), for which div F - \|F\|^2 r/g1 =
  g1/(4 r^3 log(r/rho)^2) exactly.
- Item 2 (c). For the host the Morawetz bound of item 3 is a time-integrated local energy decay, since A3's
  `morawetz_neon_bulk` bounds the bulk below by (R/(2(r+R)^2))(K phi_t^2 + \|grad phi\|^2) + R phi^2/(r(r+R)^3) at
  x != 0. For the galaxy no multiplier with a non-negative bulk is known here.
- Item 3. The linear change of variables x = M y with G = M M^T turns the host equation into Minkowski's with
  A = K, B = 1, the window class into itself (compact M^{-1} Ks), and the energy into |det M|^{-1} times the host's.
  A5's window theorem then gives the bound. The bulk is read in the adapted coordinates y = M^{-1} x, so the
  multiplier's weight is f(|M^{-1} x|).

## Checks

- Build: `lake build ELV1` exit 0, peak resident memory 3,083,223,040 bytes (3.08 GB; `elv1_a6_build.out`).
- Axioms: 51 theorems in Grow7, Hext7, Host7, each on [propext, Classical.choice, Quot.sound]
  (`elv1_a6_axioms.lean`, `elv1_a6_axioms.out`); source scan: no `sorry`, `admit` or `axiom` in the three modules;
  no `ContDiff ℝ ⊤` (finite levels only).
- Twins (`elv1_mutate.py`, `elv1_mutate.out`): 21 pairs, ALL AS PREDICTED. The six new pairs: every control exits
  0; every mutant exits 1 (M-G1 the conservation step no longer rewrites; M-G2 the closing inequality fails; M-X1
  and M-U1 the algebra leaves unsolved goals; M-X2 the field Hardy is not applicable on R^3; M-U2 type mismatch at
  the change of variables). The fifteen earlier pairs re-run unchanged.
- `lakefile.toml` re-read, not edited. The library root `ELV1.lean` gains three imports.

## What stays open

- Galaxy: energy conservation for classical solutions at the centre (weak form); local energy decay (a
  variable-medium multiplier); existence of solutions in Lean (no galaxy-medium wave is exhibited; the witnesses
  are in the Minkowski and host media).
- Host: the one-line restatement of U-e as a weighted local-energy integral.
- Finite propagation speed for general data (the window class assumes compact support on the window), as in A5.

## Limits

Classical statements only. The galaxy medium is the record's `galG`; it is not re-derived. The growth bound is a
statement about the class; it does not say solutions exist. A proof in Lean is not evidence about nature.
