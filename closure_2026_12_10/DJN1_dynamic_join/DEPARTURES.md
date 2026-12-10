# DJN1 DEPARTURES (from FROZEN_CRITERIA.md and the brief)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

- J1 (K as a parameter). The Lagrangian keeps K (cold term) and 8 pi G (field term) as written in JSS1 MEMBERS.md:27;
  K = 4 pi G is not imposed anywhere. Every statement holds for any K; where K must be non-zero it is a hypothesis.
- J2 (D4 hypotheses). `no_third_option` and `no_third_option_PN` do not use mu != 0: with rho = 0, EL_rho alone gives
  S = 0. The brief's mu != 0 is therefore dropped there (a stronger statement). `law_on_forces_gradient` and the lock
  need mu != 0 and K != 0, as stated.
- J3 (D6 (ii) hypotheses). Reading rho = 0 from S = 0 and EL_rho needs K != 0 as well as mu != 0
  (K rho/mu^2 = 0); `falling_zone_empty` carries both. The brief listed mu != 0 only.
- J4 (D3 "at every event"). Derivative statements (rho_x = ...) need EL_rho on a neighbourhood of the event along x
  (`∀ᶠ y in 𝓝 x`); the pointwise statement `lock` needs it only at the event. On an open set where the shell holds,
  this is "at every event".
- J5 (D5 form). The bound is written with |K| (equal to K for K > 0). `S_diff_bound` needs |rho| <= eps only at the two
  endpoints (stronger than the interval form); `law_integral_bound` takes the interval form. Time versions assume
  t1 <= t2 and the shells / bounds on [t1, t2].
- J6 (D6 (iv) "not falling"). Made precise as: the boundary event lies in no open set on which S = 0 (the falling clock
  of FPC1 B3, psi = 0). A zone with only S_x = 0 (free fall in D2's sense) can carry a spatially uniform charge
  N = rho = -(mu^2/K) c(t) (`freefall_zone_uniform`); "not falling" in that weaker sense is NOT proved.
- J7 (D7). `sw_momentum` and `lake_at_rest` use only EL_rho, so they hold for any P (the brief assumed P = 0);
  `sw_continuity` uses P = 0. Added `sw_with_EL_P`: if P = 0 must also solve EL_P with W'(0) = 0, then h_x = 0, so the
  shallow-water sector is the reading with P frozen at 0, not a sector of the full system with the law varied.
  `energy_min` assumes x1 <= x2, continuous h, Phi and h >= 0 on [x1, x2].
- J8 (second-order theta). The theta_xt slot holds d_x d_t theta and enters ELth with + d_t d_x, as in FPC1_CLOSED.
  `EL_theta` closes without any mixed-partial symmetry; `kin` uses `FPC1A6.mixed_symm`.
- J9 (charge balance orientation). `charge_balance` is stated with interval integrals in any orientation (uIcc);
  hypotheses are EL_theta on the closed rectangle.
- J10 (twin build). The first twin run failed on "Ambiguous term" (twins opened both DJN1 and FPC1A6, which also
  defines Fld, Pf, SmF, vel). Fixed by opening only DJN1 and writing FPC1A6.dx / FPC1A6.dt; the recorded run fails on
  the planted claims. In DJN1.lean, `#check` with full names shows only FPC1A6.dt / dx are taken from FPC1A6.
- J11 (cross-check). BHS1's Ecal is minus our N (r^2 factor aside) at its clock-rate normalisation; with a clock rate c,
  N + Ecal = c mu^2/K (planar). Reported in RESULT.md; no sign difference in the four EL equations.
