# ELV1 addendum A4 — RESULT: S14b's R^3 leftovers (Morawetz integration, galaxy weighted Hardy)

> **CORRECTION (A5, 2026-12-11).** NVA1 (origin ec31830188) proved that the class of A3's Prop `MorawetzIntegration`
> (one compact for all t) holds only psi = 0 for A, B > 0. Item 1's word MORAWETZ PROVED (Minkowski) is
> **WITHDRAWN** and replaced by **PROVED ON A DEGENERATE CLASS (NVA1)**. The integration step is restated on the window
> class and proved there, with a non-zero witness, in `RESULT_A5.md`: MORAWETZ PROVED (Minkowski, window class,
> WITNESSED). Items 2 and 3 are unchanged. The text below is kept as written.

Criteria: `FROZEN_CRITERIA_A4.md` (committed alone before any A4 Lean, script or build). Carl's decision
(2026-12-11). Information only: this adopts nothing and changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.

## Verdict

| item | word |
|---|---|
| 1. `MorawetzIntegration` | **MORAWETZ PROVED (Minkowski)** |
| 2. galaxy weighted Hardy | **GALAXY WEIGHTED HARDY PROVED (scope: open sets with a field, and the core ball r < rho)** and **GALAXY WEIGHTED HARDY FAILS ON R^3 (Lean NO-GO)**; exterior log-Hardy H-ext **OPEN (not attempted)** |
| 3. variable medium / uniform host | pointwise identity M1G **PROVED**; integrated Morawetz for the uniform host **OPEN (step: linear change of variables y = G^(-1/2) x carrying `MorawetzIntegration` to the host)** |

In words:
- Item 1. A3's Prop `MorawetzIntegration A B R` is now a theorem, `ELV1.D3.morawetzIntegration_proved`, for all
  A, B, R > 0, with C = 2 max(2, 5A/B). A3's integrated local energy decay for Minkowski (Neon's f = r/(r+R)) is
  therefore PROVED with no named premise. The Prop's text is unchanged from A3.
- Item 2. The prediction written in the criteria held. The degeneracy at the centre does not defeat Hardy: on the
  ball r < rho the galaxy medium (form B linearised about SOB1 A7's monopole) controls int psi^2 with an explicit
  constant. What fails is the far field. There the medium falls like G <= 2k/(a0 r), and R^3 with that weight has
  zero capacity: the unit ball can be cut off at arbitrarily small weighted Dirichlet cost. Lean proves that no
  inequality int_{r<=1} psi^2 <= C int G grad psi . grad psi holds on R^3 for any C. A global weighted Hardy for
  the galaxy medium is therefore FALSE, not merely open, and the obstruction is the deep-MOND tail.
- Item 3. The Morawetz multiplier identity holds pointwise for any C^1 symmetric medium G(x) (the variable-medium
  form, with the (1/2)(d_k G) term). Integrating it for the uniaxial host was not attempted; the galaxy cannot have a
  global Morawetz estimate of A3's form, since that estimate would control the Hardy term that the NO-GO rules out.

## What Lean proves (library ELV1, namespace ELV1.D3)

| criteria id | theorem | module | statement |
|---|---|---|---|
| M3-a | `bulkE_nonneg` | Smooth5 | the bulk of the smoothed multiplier a_eps = x/(s+R), b_eps = 1/(s+R), s = sqrt(r^2 + eps^2), is >= 0 at every x (closed form `bulk_closed`, `bulkF_nonneg`) |
| M3-b | `ftc_eps` | Integrate5 | the slice fundamental theorem of calculus: int_0^T int bulk_eps = -[int mden_eps]_0^T for C^2 solutions with spatial support in a fixed compact (`Slice5`: `hasDerivAt_sliceInt`, `sliceInt_pdi_succ`) |
| M3-c | `F_bound` | Integrate5 | \|int mden_eps(t)\| <= max(2, 5A/B) E(t), uniformly in eps |
| M3-d | `morawetzIntegration_proved` | Integrate5 | eps -> 0 by Fatou (`tendsto_bulk` at x != 0, a null set in R^3), E(T) = E(0) from A3; A3's unchanged Prop holds with C = 2 max(2, 5A/B) |
| H-f | `hardy_field`, `hardy_field_medium` | Galaxy5 | for psi C^1 with compact support in open U, F C^1 on an open V containing U, w, Q >= 0 continuous with \|F\|^2 <= Q w: int (div F - Q) psi^2 <= int w \|grad psi\|^2; and with sum G_ij d_i psi d_j psi on the right when G >= w I |
| H-B | `formB_DJ_lower`, `formB_DJ_upper`, `galG_lower`, `galG_upper` | Galaxy5 | (\|v\|/(a0+\|v\|)) \|xi\|^2 <= <DJ(v) xi, xi> <= (2\|v\|/a0) \|xi\|^2 for A2's form B flux `Jv`; the galaxy medium `galG` = DJ at grad Phi_0 = k x/(R0^2 + r^2) obeys w_gal I <= G <= W_gal I with g = k r/(R0^2 + r^2), w_gal = g/(a0 + g), W_gal = 2g/a0 |
| H-core | `galaxy_core` (with `wGal_core`) | Galaxy5 | for psi supported in r < rho: c_core int psi^2 <= int G grad psi . grad psi, c_core = 9 c'/(4 rho), c' = k/((R0^2 + rho^2)(a0 + k/(2 R0))) (field F = lambda x, w_gal >= c' r on the ball) |
| H-NG | `capacity_zero` | NoGo5 | for W continuous with W(x) <= C0/\|x\| when \|x\| >= 1, and any delta > 0: there is psi, C^1 with compact support, psi = 1 on the unit ball, int W \|grad psi\|^2 < delta (psi_N = (1/N) sum_{k<N} phi(x/2^k), disjoint dyadic shells) |
| H-NG corollary | `galaxy_hardy_fails` | NoGo5 | for a0 > 0, k >= 0, R0 > 0 there is no C with int_{r<=1} psi^2 <= C int G grad psi . grad psi for all C^1 compactly supported psi (uses W_gal <= (2k/a0)/r and vol(unit ball) > 0) |
| M1G | `morawetz_identity_G` | IdentityG5 | (A psi_tt - sum_j d_j(G grad psi)_j) (2 a . grad psi + b psi) = d_t(mden) + sum_j d_j(mcurG_j) + bulkG, pointwise, for psi C^2, a C^1, b C^2, G C^1 and symmetric at the point |

## Media covered

- Minkowski (A psi_tt = B Laplacian psi, A, B > 0): energy, Hardy, Morawetz identity, bulk, and now integrated local
  energy decay: all PROVED.
- Uniform host (constant symmetric positive definite G): energy and Hardy (A3); pointwise M1G; integrated Morawetz
  OPEN (step named above).
- Galaxy (form B about the monopole): energy (A3); weighted Hardy PROVED on open sets with a field and on the core
  ball; FAILS on R^3 (Lean NO-GO), because of the 1/r far field; exterior log-Hardy OPEN (not attempted).

## Hygiene

- Build: `lake build ELV1` from the lane's olean state, exit 0; peak RSS 2,948,481,024 bytes (2.95 GB, limit 6 GB)
  (`elv1_a4_build.out`). Lean 4.34.0-rc2, Mathlib 85e3a25e006c.
- Axioms: 105 theorems in the six A4 modules (Slice5 11, Smooth5 29, Integrate5 18, IdentityG5 1, Galaxy5 21,
  NoGo5 25), every one on [propext, Classical.choice, Quot.sound] (`elv1_a4_axioms.lean`, `elv1_a4_axioms.out`).
- `sorry`: 0 in all six modules.
- Twins (`elv1_mutate.py`, `elv1_mutate.out`): all 13 pairs AS PREDICTED (controls exit 0, mutants exit 1),
  the eight earlier twins and the five A4 twins:

  | tag | mutation | mutant |
  |---|---|---|
  | M-I1 | `bulkE_nonneg` with b_eps -> 2 b_eps | exit 1 |
  | M-I2 | `F_bound` with max(2, 5A/B) -> 0 | exit 1 |
  | M-Hf | `hardy_field` with -Q dropped | exit 1 |
  | M-Ng | `capacity_zero` with W <= C0/\|x\| weakened to W <= C0 | exit 1 |
  | M-Id | `morawetz_identity_G` with the 1/2 on the (d_k G) term -> 1 | exit 1 |

  File names are case-distinct (`elv1_mi1_*`, `elv1_mi2_*`, `elv1_mhf_*`, `elv1_mng_*`, `elv1_mid_*`) and none
  collides with an earlier twin on the case-insensitive disk.
- `lakefile.toml` re-read; not edited (the ELV1 library needs no change). Root `ELV1.lean` imports the new modules.
- DRV1 files untouched; the patch is `ELV1_SPINE_PATCH_5.md`, not applied.

## Limits

- M3 is for Minkowski and Neon's multiplier. The support hypothesis is the one in A3's Prop (spatial support in one
  compact for all t); finite propagation speed, which would supply it, is still not proved.
- H-core is for psi supported in the open ball; H-f needs a field F with \|F\|^2 <= Q w, supplied by the user of the
  theorem. H-NG says nothing about weights that fall faster or slower than 1/r; it is stated for W <= C0/\|x\|.
- A proof in Lean is not evidence about nature. The NO-GO is a statement about the linearised form-B medium about
  the monopole; it does not grade the law.

## Departures

D23-D28 in `DEPARTURES.md`.
