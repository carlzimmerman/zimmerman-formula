# ELV1 addendum A4 — FROZEN CRITERIA: close S14b's R^3 leftovers (Morawetz integration, galaxy Hardy)

Lane ELV1, addendum A4, 2026-12-11. Carl's decision (2026-12-11). These criteria were frozen and committed alone,
before any A4 Lean file, script or build.
Information only: this adopts nothing and changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.

Inputs are A3 (`RESULT_A3.md`: the named Prop `MorawetzIntegration`, and the OPEN galaxy weighted Hardy) and
SOB1 A7 (`RESULT_A7.md`), which supplies:
- form B's flux modulus (1/2) min((|a|+|b|)/(8 a0), 1/2) |b|^2;
- the monopole background |grad Phi_0| = k r/(R0^2 + r^2).

## Item 1 — M3, the Morawetz integration step (Minkowski, A psi_tt = B Laplacian psi, A, B, R > 0)

Route: smooth the multiplier, then pass to the limit with Fatou.
- s_eps = sqrt(r^2 + eps^2), a_eps = x/(s_eps + R), b_eps = 1/(s_eps + R). At eps = 0 these are A3's aN, bN.

| id | statement |
|---|---|
| M3-a | bulk(a_eps, b_eps) >= 0 at **every** point of R^4, origin included, for eps > 0 (closed forms for d_i a_j, div a, Laplacian b) |
| M3-b | for a C^2 solution with compact spatial support, uniform in t: int_0^T int_{R^3} bulk_eps = F_eps(0) - F_eps(T), F_eps(t) = int A psi_t M_eps. Proved on time slices: M1 (A3), whole-space integration by parts and the fundamental theorem of calculus |
| M3-c | \|F_eps(t)\| <= max(2, 5A/B) E(t), from \|a\| <= 1, b^2 <= 1/(r^2 + eps^2) and A3's `hardy_eps` |
| M3-d | eps -> 0: bulk_eps -> bulk(aN, bN) at every x != 0. Fatou on the inner (space) and outer (time) integrals, with E(T) = E(0) from A3's `km1_energy_conserved`. Theorem `morawetzIntegration_proved`: for A, B, R > 0, A3's **unchanged** Prop `MorawetzIntegration A B R` holds, with C = 2 max(2, 5A/B) |

Word: **MORAWETZ PROVED (Minkowski)** if M3-d compiles; otherwise OPEN (the first M3 step that fails).

## Item 2 — galaxy medium weighted Hardy (G = form B linearised about SOB1 A7's monopole)

| id | statement |
|---|---|
| H-f | **Field Hardy on an open set.** Let psi be C^1 with compact support inside open U, F C^1 on an open V containing U, w >= 0 and Q >= 0 continuous on V with \|F\|^2 <= Q w on V. Then int (div F - Q) psi^2 <= int w \|grad psi\|^2 (from 2 psi F.grad psi >= -(w\|grad psi\|^2 + Q psi^2) and A2's `ibpU`). The same holds with w \|grad psi\|^2 replaced by sum G_ij d_i psi d_j psi wherever G >= w I |
| H-B | **Form B medium bounds.** For v != 0: (\|v\|/(a0+\|v\|)) \|xi\|^2 <= <DJ(v) xi, xi> <= (2\|v\|/a0) \|xi\|^2, with J(v) = \|v\| v/(a0 + \|v\|) as in A2's `Jv`. The lower weight is at least A7's (1/2) min(\|v\|/(8 a0), 1/2). Galaxy: g(r) = k r/(R0^2 + r^2), w_gal = g/(a0 + g), W_gal = 2g/a0 |
| H-core | **Core ball.** For psi supported in the ball r < rho: c_core int psi^2 <= int w_gal \|grad psi\|^2 with an explicit c_core > 0, using the field F = lambda x. This shows whether the degeneracy at the centre (w_gal ~ r) defeats Hardy |
| H-ext | **Exterior** (attempted). For psi supported in r > rho >= R0: (c/4) int psi^2/(r^3 log^2(r/rho)) <= int w_gal \|grad psi\|^2, with c = k/(2(a0 + k/(2 R0))) |
| H-NG | **NO-GO on R^3.** Let W be continuous with W(x) <= C0/\|x\| for \|x\| >= 1. For every delta > 0 there is a C^1 compactly supported psi with psi = 1 on the unit ball and int W \|grad psi\|^2 < delta. Construction: psi_N = (1/N) sum_{k<N} phi(x/2^k), phi a smooth radial cutoff; the gradients sit in disjoint shells, and each shell costs the same by scaling. Corollary: there is no constant C (nor any potential V >= v0 > 0 on the unit ball) with int_{\|x\|<=1} psi^2 <= C int sum G_ij d_i psi d_j psi for any medium with G <= W I. The galaxy medium is one: W_gal <= 2k/(a0 r) |

Prediction, written before any proof: H-f, H-B and H-core prove; H-NG proves. If so, the obstruction is the deep-MOND
far field (G ~ 1/r makes R^3 behave as 2-D, with zero capacity), not the centre.

Words for item 2:
- **GALAXY WEIGHTED HARDY PROVED (scope)**: which of core / exterior compiled.
- **GALAXY WEIGHTED HARDY FAILS ON R^3 (Lean NO-GO)**, if H-NG and its corollary compile. This word is added to the
  requested set because the request asked to name what fails, and a proved failure is stronger than OPEN.
- **OPEN (step)**: any statement that does not compile.

## Item 3

| id | statement |
|---|---|
| M1G | **Pointwise Morawetz identity for a variable symmetric medium (galaxy).** (A psi_tt - sum_j d_j(G grad psi)_j) M = d_t(A psi_t M) + sum_j d_j P_j + bulk_G, where bulk_G = A(div a/2 - b) psi_t^2 + sum_jk (G grad psi)_j d_j a_k d_k psi + (b - div a/2) G grad psi.grad psi - (1/2) sum_k a_k (d_k G) grad psi.grad psi - (1/2) div(G grad b) psi^2. Hypotheses: psi C^2; G C^1 (G_ij C^2 is not needed); a C^1, b C^2; all time-independent; G symmetric at the point |
| M-host | **Integrated Morawetz for the uniform host** (constant anisotropic G), attempted only after items 1 and 2. Word: MORAWETZ PROVED (uniform host), or OPEN (step: anisotropic multiplier / linear change of variables) |

## Rules

- **Lean.** Library `ELV1`, new modules only. `lakefile.toml` is re-read before any edit, and edited only if a new
  library root is unavoidable (it is not expected to be). Standard axioms only (`#print axioms` over every A4
  theorem), zero sorry. `lake build ELV1` with LEAN_NUM_THREADS=2, peak RSS at most 6 GB.
- **MUTATE twins.** Each must fail. Tags are chosen so file names stay distinct on a case-insensitive disk.

  | tag | file | mutation | why it is false |
  |---|---|---|---|
  | M-I1 | `elv1_mi1_*` | M3-a with b_eps replaced by 2 b_eps | at a point with grad psi = psi = 0 the bulk is negative |
  | M-I2 | `elv1_mi2_*` | M3-c with max(2, 5A/B) replaced by 0 | false for nonzero data |
  | M-Hf | `elv1_mhf_*` | H-f with -Q dropped from the left side | |
  | M-Ng | `elv1_mng_*` | H-NG with W <= C0/\|x\| weakened to W <= C0 | false for W = 1: R^3 has positive capacity |
  | M-Id | `elv1_mid_*` | M1G with the factor 1/2 on the (d_k G) term replaced by 1 | |

- **Deliverables.** `RESULT_A4.md`, verdict first per item; `ELV1_SPINE_PATCH_5.md` for DRV1, not applied;
  DEPARTURES D23 onward. No DRV1 file is edited.
