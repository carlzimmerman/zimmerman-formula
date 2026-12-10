# ELV1 — RESULT

Lane ELV1, 2026-12-10. Carl's decision (2026-12-10): keep closing the derivation spine. Criteria frozen first
(`FROZEN_CRITERIA.md`, commit b48f2dc9e3, alone). Information only; adopts nothing; changes no gate word.
kappa = 1/2 and 5.41 FITTED.

## Verdict, in plain words

**Both formal gaps are closed in their stated scope.**

- **S2b: PROVED (spherical).** The radial field equation d/dr[r^2 mu(g/a0) g] = 4 pi G r^2 rho is no longer a
  postulate. Lean now proves that a C^2 radial potential is a stationary point of form B's radial action, built from
  DRV1's F, on an interval exactly when DRV1's field equation holds at every point of that interval. The proof goes
  through differentiation under the integral sign, integration by parts and the fundamental lemma of the calculus of
  variations. Mathlib has no version of that lemma, so it is proved here with Mathlib's smooth bump functions. The
  result feeds DRV1's own `spherical_law` and gives g = nu(g_N/a0) g_N from stationarity alone, with P-matter and
  P-regularity. A `DRV1.StaticSphere` can now be built with its P-EL field proved instead of postulated.
  **Residual:** the non-spherical (3-D) variation is not formalized. This is DRV1's disc gap (ii), unchanged.
- **S9: PROVED (flat FRW).** The Christoffel symbols of ds^2 = -dt^2 + a^2 dx^2 are computed from the metric. From
  them, nabla_mu T^{mu nu} = 0 for a perfect fluid is shown to be the same statement as
  rho' + 3H(rho + p) = 0. Nothing assumes the continuity equation. With p = -rho the density is constant, so
  a0 = kappa c sqrt(G rho_Lambda) is constant (DRV1's `a0_const`). With w != -1, H != 0 and rho != 0, both rho and
  a0 vary.
  The stretch goal was also proved: the Ricci and Einstein tensors of flat FRW are computed from the connection, and
  the contracted Bianchi identity nabla_mu G^{mu nu} = 0 is proved for every C^2 scale factor. Einstein's equation
  G = k T (k != 0) therefore forces nabla T = 0. If the non-Lambda sector is conserved on its own, rho_Lambda is
  constant and so is a0.
  **Residual:** the Bianchi identity on a general spacetime is not claimed. One physics premise remains, by name:
  Lambda exchanges no energy with the other sectors, so the rest is separately conserved. This is the content of
  DRV1's P8 "couples to no field", now stated on a covariant footing.

## Per step

| step | statement | word | Lean (ELV1) |
|---|---|---|---|
| E1a | d/dt S[phi + t eta] at 0 = integral (k L'(phi') eta' + j eta) | PROVED | `first_variation` |
| E1b | = integral eta (j - J') after integration by parts | PROVED | `first_variation_EL` |
| E1c | fundamental lemma (continuous E on [a, b], C^1 test functions vanishing at a, b) | PROVED (Mathlib lacks it; proved with `ContDiffBump`) | `bump_test_pos`, `fundamental_lemma` |
| E1d | stationary iff J' = j on [a, b] | PROVED | `stationary_iff_EL` |
| E2a | L(p) = a0^2/(8 pi G) F(p^2/a0^2) is C^1 on R, L'(p) = p abs(p)/(4 pi G (a0 + abs(p))) = mu(p/a0) p/(4 pi G) for p > 0 | PROVED | `Lrad_hasDeriv`, `Lrad'_continuous`, `Lrad'_pos_eq`, `Lrad_continuous`, `Lrad_even` |
| E2b | form B's radial action stationary on [a, b] iff DRV1's P-EL at every r in [a, b] | PROVED | `radial_stationary_iff` (with `Jrad_hasDeriv`, `drv1_flux_eq`, `Qf_hasDeriv`) |
| E2c | stationary on every [a, b] in (0, inf) gives P-EL for all r > 0, the law via DRV1's `spherical_law`, and a `StaticSphere` | PROVED | `EL_of_stationary`, `law_of_stationary`, `staticSphereOfStationary` |
| S2b overall | | **PROVED (spherical)**; 3-D variation NOT PROVED (no 3-D work attempted; Mathlib has the tools, the lane's scope did not) | |
| E3a | inverse metric; Christoffel symbols of flat FRW from the Levi-Civita formula | PROVED | `inverse_metric`, `pd_timeOnly`, `deriv_gT`, `pd_g`, `christoffel` |
| E3b | nabla_mu T^{mu nu}: time component rho' + 3(a'/a)(rho + p), spatial 0; nabla T = 0 iff continuity | PROVED | `u_unit`, `div_time`, `div_space`, `conservation_iff` |
| E3c | p = -rho: rho constant, a0 constant | PROVED | `lambda_rho_const`, `lambda_a0_const` |
| E3d | w != -1, H != 0, rho != 0: rho varies, a0 varies | PROVED | `rho_varies`, `a0_varies` |
| stretch | Ricci, Einstein tensors of flat FRW; nabla_mu G^{mu nu} = 0; Einstein => nabla T = 0; Lambda constant from Einstein + rest conserved | PROVED (flat FRW) | `ricci`, `einstein`, `bianchi_frw`, `divF_const_mul`, `conservation_of_einstein`, `lambda_const_of_einstein`, `a0_const_of_einstein` |
| S9 overall | | **PROVED (FRW)**; general-spacetime Bianchi NOT CLAIMED | |

Theorem names are the Lean constants `ELV1.x` (Variation, Radial) and `ELV1.FRW.x` (FRW, Bianchi).

## Hygiene

| line | result |
|---|---|
| H1 build | `lake build ELV1` exit 0 (`elv1_build.out`): 24.6 s wall, peak RSS 2.81 GB, LEAN_NUM_THREADS=2 (lake 4.34 has no -j, D1). Warnings are style linters only (line length, flexible simp). |
| H2 axioms | `elv1_axioms.lean` -> `elv1_axioms.out`: 53 / 53 `#print axioms` lines (52 theorems + `staticSphereOfStationary`) are exactly [propext, Classical.choice, Quot.sound]. |
| H3 | 0 sorry, 0 admit, 0 native_decide, 0 #eval, 0 axiom in `ELV1.lean`, `ELV1/*.lean`. |
| H4 MUTATE | `elv1_mutate.py` -> `elv1_mutate.out`: ALL AS PREDICTED. M-a (r^2 dropped): control exit 0, mutant exit 1. M-b (p = -rho/2): control exit 0, mutant exit 1. The library also proves both mutant claims false: `dropped_r2_not_EL` (g = 1 on [1, 2] with rho = 2/(4 pi G (a0+1) r) is stationary, and the mutant equation fails at r = 1) and `half_w_not_const` (a = e^t, rho = e^{-3t/2}, p = -rho/2 is conserved, rho(1) != rho(0)). |
| H5 | No DRV1 file edited. The lakefile change is the appended ELV1 block only, committed alone. |

## What changes in DRV1's spine

See `ELV1_SPINE_PATCH.md`. In short, S2b moves from POSTULATE (P2) to PROVED (spherical). S9 keeps PROVED, and
its "Bianchi tensor step NOT FORMALIZED" becomes PROVED (flat FRW). P2 and P8 can be dropped in spherical symmetry
and on FRW respectively. P8 is replaced by the named energy-exchange premise. Gaps (i) and (iii) of SPINE.md close
in that scope. Gap (ii), the discs, is unchanged.

## Files

`FROZEN_CRITERIA.md`, `RESULT.md`, `DEPARTURES.md`, `ELV1_SPINE_PATCH.md`, `elv1_build.out`, `elv1_axioms.lean`,
`elv1_axioms.out`, `elv1_mutate.py`, `elv1_mutate.out`, `elv1_ma_{control,mutant}.lean`,
`elv1_mb_{control,mutant}.lean`. Lean: `fable_independent_2026/lean_2026/ELV1.lean`, `ELV1/Variation.lean`,
`ELV1/Radial.lean`, `ELV1/FRW.lean`, `ELV1/Bianchi.lean`.
