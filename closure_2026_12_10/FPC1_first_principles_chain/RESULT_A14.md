# FPC1 addendum A14 (FRW-I) — result

Lane FPC1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled. The cold component is cold dark energy.
Criteria: `FROZEN_CRITERIA_A14.md` (committed alone first). Lean: `FPC1_A14.lean` (namespace `FPC1A14`, imports
`FPC1_A10` and `Mathlib.Analysis.Calculus.MeanValue`).

## The word

**CLOCK ON FRW LOCALISED.** G1 to G5 hold (G6 too); 40 declarations, axioms propext / Classical.choice /
Quot.sound only, 0 sorryAx, no `sorry` / `axiom` / `native_decide`, 0 errors / warnings in the build log
(`fpc1_a14_axioms.out`); all three twins fail on their planted claims (`fpc1_a14_mutate.out`).
A10's limits stand unchanged: this is the homogeneous reduced action (minisuperspace), not a covariant derivation of
the clock's stress tensor; the reduction to L = N a^3 f(tau'/N) is CITED; Einstein's equation and baryon
conservation stay premises; the share is constant in time but its value is the initial condition N0/B0, so 5.41 is
not derived and stays FITTED.

## Setting

I : Set R with `IsOpen I`; `IsPreconnected I` only in G2 and the results built on it. Hypotheses: for t in I,
0 < a t, HasDerivAt a (a' t) t, HasDerivAt tau (v t) t, HasDerivAt v (v' t) t; f' = df/dq and f'' = df'/dq at every q
(f is a function of Q, not of time). Outside I, a and tau are arbitrary. A10's definitions are reused unchanged.

## What is proved

- G1 (at t in I): `nF_eq_I` n = f'(Q); `eps_eq_I` eps = Q f' - f; `p_eq_I` p = f; `EL_tau_eq_I` /
  `EL_tau_explicit_I` EL_tau = -d/dt[a^3 f'(Q)] = -(3 a^2 a' f'(Q) + a^3 f''(Q) Q'); with EL_tau = 0 at t:
  `charge_deriv_zero_I` d(a^3 n)/dt = 0 at t, `continuity_I` / `continuity_deriv_I`
  d eps/dt + 3 (a'/a)(eps + p) = 0. Openness enters exactly where A10 used `funext`: the identities hold on a
  neighbourhood of t (`=ᶠ[𝓝 t]`), which is what a `deriv` at t reads.
- G2 `charge_const_I` (I open, preconnected, EL_tau = 0 on I): a t^3 n t = a s^3 n s for t, s in I (Mathlib
  `IsOpen.is_const_of_deriv_eq_zero`). `charge_not_const_disconnected`: on Ioo 0 1 union Ioo 2 3 there is a solution
  (f = q^2/2, a = 1, tau = 0 left of 3/2 and t right of it) with a^3 n = 0 at 1/2 and 1 at 5/2, so connectedness is
  needed, not decorative.
- G3 (f = mu^2 (Q-1)^2/(2K), mu, K > 0, t in I): `quad_n_I`, `quad_eps_I` eps = n + K n^2/(2 mu^2), `quad_p_I`
  p = K n^2/(2 mu^2); with a^3 n = N0 at t: `quad_eps_scaling_I` eps = N0/a^3 + K N0^2/(2 mu^2 a^6),
  `quad_p_scaling_I` p = K N0^2/(2 mu^2 a^6); `quad_scaling_on_I` the same at every t in I along a tau solution on I,
  N0 = a^3 n at any t0 in I.
- G4: `share_const_I` (n_b a^3 = B0 > 0 on I, a^3 n = N0 on I): n/n_b = N0/B0 at t in I;
  `share_const_action_I` (tau solution on the open preconnected I, same baryon premise): n/n_b at t equals n/n_b
  at s; `total_density_I` n_b + eps = (1 + N0/B0) n_b + K N0^2/(2 mu^2 a^6) and p = K N0^2/(2 mu^2 a^6) at t in I;
  `exact_content_remainder_I` the exact content minus A10's built `EinsteinFRW` right-hand side is K N0^2/(2 mu^2)/a^6
  in density and pressure at t in I.
- G5: `divT_congr`: ELV1's `divT a rho p` at x depends on a, rho, p only on a neighbourhood of x 0 (it reads `deriv`
  along coordinate lines through x and values at x 0); the localisation is therefore honest. ELV1's connection
  lemmas are re-proved at a point (`deriv_gT_at`, `pd_g_at`, `christoffel_at`, `pd_T_time_at`, `div_time_at`,
  `div_space_at`) and `conservation_on`: divT = 0 at every x with x 0 in I iff rho' + 3 (a'/a)(rho + p) = 0 on I.
  `dust_conserved_I`: the dust content B0/a^3 + X B0/a^3, pressure 0, has divT = 0 at every x with x 0 in I;
  `stiff_conserved_I`: S/a^6 with p = rho likewise; `clock_conserved_full_I` (I open, tau solution on I,
  n_b a^3 = B0 on I): baryons + the clock's eps with its p (stiff part kept) have divT = 0 at every x with x 0 in I.
- G6: `charge_const_univ`, `continuity_univ`, `dust_conserved_univ`, `clock_conserved_full_univ` are the I = univ
  cases; four `example`s check by `rfl` that their types are exactly A10's `charge_const`, `continuity`,
  `dust_conserved`, `clock_conserved_full`.

## Twins (`fpc1_a14_mutate.out`)

- G-M1: charge constancy on Ioo 0 1 union Ioo 2 3 via `charge_const_I`, connectedness filled by that of Ioo 0 1:
  type mismatch on the connectedness premise, exit 1.
- G-M2: continuity on I with 2 (a'/a): unsolved goal -(a'/a) eps - (a'/a) p = 0, exit 1.
- G-M3: share constant on I for any n_b, baryon premise filled by `linarith`: linarith fails on n_b a^3 = 1, exit 1.

## Departures

- Connectedness is taken as `IsPreconnected I` (the brief allowed it or `OrdConnected`); G1, G3 pointwise, G4
  pointwise and G5 need only `IsOpen I`; `dust_conserved_I`, `stiff_conserved_I` and `conservation_on` need not
  even openness (the derivative hypotheses at points of I suffice).
- `share_const_action_I` states equality of the share at two times t, s in I rather than with time 0 (0 need not
  lie in I).
- The extra lemmas `divT_congr`, `charge_not_const_disconnected` and the point versions of ELV1's lemmas were not
  named in the brief; they define nothing new for the physics.
- `toEinsteinFRW` is not localised: A1's `EinsteinFRW` structure takes its fields at every time; a localised
  bridge waits on A13's interval background. F4 and F6 have no time quantifiers and are not repeated.

## Reproduction

`bash build_a14.sh <temp dir>`: builds FPC1, FPC1_A1, FPC1_A10, FPC1_A14 from source (LEAN_NUM_THREADS=2; lean
binary called directly, LEAN_PATH = temp dir + lake's path), writes `fpc1_a14_axioms.out`, runs the twins into
`fpc1_a14_mutate.out`. No ChainCert, no bare Mathlib import, `lakefile.toml` untouched.
