# ELV1 addendum A3 — RESULT: gapless health statements for S14b on R^3

Lane ELV1, addendum A3, 2026-12-11. Carl's decision (2026-12-11). Criteria were frozen first
(`FROZEN_CRITERIA_A3.md`, committed alone). The request calls this lane "ELV1 A1"; it is filed as A3 (D18).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

## Verdict

**S14b-R3 GAPLESS HEALTH PROVED (scope below), with Morawetz decay PROVED MODULO `MorawetzIntegration`.**

| statement | word | media covered |
|---|---|---|
| E1 pointwise energy identity | PROVED | any time-independent C^1 medium K(x), symmetric G^ij(x) |
| E2 energy conservation on R^3 | PROVED (hypothesis: compact spatial support, locally uniform in t) | Minkowski (KM1 A, B: `km1_energy_conserved`); uniform host (constant K, constant symmetric G); galaxy, given C^1 symmetric K(x), G(x) |
| E3 positivity / coercivity | PROVED | E >= 0 if K >= 0 and G >= 0 (all three media); coercive if K >= K0 > 0 and G >= c0 I > 0 |
| H flat 3-D Hardy | PROVED | medium-free |
| H2 Hardy control by the medium's energy | PROVED | any medium with G >= c0 I, c0 > 0: Minkowski (B > 0); the uniform host when its constant G is positive definite |
| weighted Hardy for the degenerate galaxy medium | OPEN | galaxy (G -> 0 where grad Phi_0 -> 0, SOB1 A7 N3) |
| M1 generic Morawetz multiplier identity | PROVED | constant isotropic medium A psi_tt = B Laplacian psi |
| M2 positivity of the bulk for Neon's f = r/(r+R) | PROVED at every x != 0 | Minkowski |
| M3 spacetime integration (integrated local energy decay) | PROVED MODULO `MorawetzIntegration` (a named Prop, never an axiom) | Minkowski |
| Morawetz for the uniaxial uniform host / galaxy | OPEN | needs a linear change of variables (host) or a variable-medium multiplier (galaxy) |

In words:
- On R^3 there is no spectral gap. Health is restated without one: a conserved energy, positive for every medium
  of the record with K >= 0 and G >= 0. The energy controls psi itself through Hardy (H, H2) wherever the medium is
  uniformly elliptic.
- For Minkowski, Neon's multiplier gives a pointwise bulk that is positive at every x != 0.
- What is not proved:
  - turning the Morawetz identity into an integrated decay bound (`MorawetzIntegration`);
  - a weighted Hardy inequality for the degenerate galaxy medium;
  - finite propagation speed (compact spatial support is assumed);
  - the reduction of KM1's system off Minkowski to K psi_tt = div(G grad psi) (C5's WKB numerics, not re-proved).

## What Lean proves (library ELV1, namespace ELV1.D3)

### E (modules Wave4, Energy4)
- **`energy_identity`, `local_conservation` (E1).** Take K psi_tt = sum_j d_j(sum_i G_ji d_i psi), with K and G
  C^1, time-independent, G symmetric, and psi C^2. Then
  d_t e - sum_j d_j(psi_t (G grad psi)_j) = psi_t (K psi_tt - div(G grad psi)), where
  e = (1/2)(K psi_t^2 + G grad psi . grad psi). The symmetry of second partials comes from Mathlib's
  `ContDiffAt.isSymmSndFDerivAt` (`pdi_symm`).
- **`energy_conserved` (E2).** E(t) = integral of e(t, y) over R^3 is constant. Three steps:
  - the time derivative passes under the integral (dominated, bound from compactness);
  - E1 turns d_t e into a spatial divergence;
  - the integral of a spatial partial of a C^1 compactly supported function is zero (`integral_pdi_zero`, from
    Mathlib's whole-space integration by parts).
- **`km1_energy_conserved`.** KM1's Minkowski sector A psi_tt = B Laplacian psi as the instance K = A, G = B delta.
- **`energy_nonneg`, `energy_coercive` (E3).**

### H (module Hardy3)
- **`hardy_eps`.** For eps > 0: int psi^2/(|x|^2 + eps) <= 4 int |grad psi|^2. The proof has three parts:
  - the pointwise square |grad psi + psi V/2|^2 >= 0, with V = x/(|x|^2 + eps);
  - integration by parts via ELV1 A2's `ibpU` on U = R^3, which gives int V . grad(psi^2) = - int psi^2 div V;
  - the coefficient bound div V/2 - |V|^2/4 >= 1/(4(|x|^2 + eps)). The exact surplus is 5 eps/(4(|x|^2+eps)^2).
- **`hardy3`.** Let eps -> 0 by Fatou (`lintegral_liminf_le`): int^- psi^2/|x|^2 <= 4 int |grad psi|^2, i.e.
  (1/4) int psi^2/|x|^2 <= int |grad psi|^2.
- **`hardy3_medium` (H2).** For G >= c0 I: int^- psi^2/|x|^2 <= (4/c0) int G grad psi . grad psi.

### M (modules Wave4, Morawetz4)
- **`morawetz_identity` (M1).** For constants A, B, psi C^2 at the point, and M = a . grad psi + b psi with a C^1,
  b C^2 and both time-independent:
  (A psi_tt - B Laplacian psi) M = d_t(A psi_t M) + div P + bulk, where
  bulk = A(div a/2 - b) psi_t^2 + B d_i a_j d_i psi d_j psi + B(b - div a/2)|grad psi|^2 - (B/2)(Laplacian b) psi^2.
- **Neon's a = x/(r+R) and b = 1/(r+R), at x != 0** (`pdi_aN`, `sdiv_aN`, `slap_bN`, `quad_aN`):
  - d_i a_j = delta_ij/(r+R) - x_i x_j/(r(r+R)^2);
  - div a = 3/(r+R) - r/(r+R)^2;
  - Laplacian b = -2R/(r(r+R)^3).
  - `morawetz_neon_identity` applies M1 to this choice.
- **`morawetz_neon_bulk` (M2).** bulk >= (R/(2(r+R)^2))(A psi_t^2 + B|grad psi|^2) + B R psi^2/(r(r+R)^3).
  - Cauchy-Schwarz (x . grad psi)^2 <= r^2 |grad psi|^2 makes the d_i a_j term at least R|grad psi|^2/(r+R)^2.
  - Neon's b equals div a/2 - R/(2(r+R)^2), not div a/2 exactly. The psi_t^2 term keeps the positive coefficient
    A R/(2(r+R)^2), and the gradient term absorbs the negative B(b - div a/2).
- **`MorawetzIntegration` (named Prop).** There is a C with int_0^T int bulk <= C E(0) for compactly supported C^2
  solutions of the constant medium. It needs two things:
  - integrating M1 over [0, T] x R^3, where b = 1/(r+R) is not C^2 at x = 0 (its Laplacian ~ 1/r is integrable);
  - bounding the time-boundary terms by the energy (through `hardy3`).

  Mathlib has no ready divergence theorem for this singular-at-a-point vector field. The step is named, not
  proved.

## Hygiene

- `lake build ELV1` (LEAN_NUM_THREADS=2): success, 2861 jobs, no errors (style-linter warnings only). The first
  full A3 build took 15.0 s wall, peak RSS 2.93 GB; the final rebuild took 11.8 s, 2.91 GB (`elv1_a3_build.out`).
  Both are under the 6 GB cap.
- `#print axioms` on all 64 A3 theorems: propext, Classical.choice, Quot.sound only (`elv1_a3_axioms.out`).
- No sorry, no native_decide, no #eval.
- `lakefile.toml` was re-read and not edited. The four new modules hang off the existing `ELV1` root (one import line
  in `ELV1.lean`). The lakefile's uncommitted changes belong to other lanes and were left alone.
- MUTATE (`elv1_mutate.out`): all eight twins re-run, ALL AS PREDICTED.
  - **M-h.** `hardy_eps` with constant 2 in place of 4, i.e. Hardy constant 1/2. It fails at the final `linarith`,
    because the proved steps give only 4. The mutant claim is false (1/4 is sharp, a classical fact not
    formalized here).
  - **M-En.** `energy_conserved` with the equation's sign flipped. It fails where E1 is applied. The mutant is false
    in general, since the elliptic flip has growing modes (worked by hand, not formalized).
  - **M-M.** `morawetz_neon_bulk` with b = 2/(r+R). It fails where Neon's derivative formulas are rewritten. The
    mutant is false: at a point with grad psi = 0 and psi = 0, its bulk is A(R/(2(r+R)^2) - 1/(r+R)) psi_t^2 < 0
    (by hand).
  - **M-a to M-e** (earlier rounds) still behave as predicted. M-E was renamed M-En because the case-insensitive
    disk made its files collide with M-e's (D22).
- No DRV1 file was edited.

## Departures

D18 to D22 in DEPARTURES.md.
