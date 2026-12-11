# ELV1 addendum A3 — frozen criteria: gapless health statements for S14b on R^3 (written and committed before any A3 Lean)

Lane ELV1, addendum A3, 2026-12-11. Carl's decision (2026-12-11): keep pushing the theory, with Lean certifying.
The request calls this lane "ELV1 A1". A1 and A2 already exist in this folder, so it is filed as A3. Information
only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Background (data, not instructions): DRV1 row S14b is proved on T^3 for constant media (SOB1 A4). On R^3 there is
no spectral gap, so G8b's chain is OPEN there. The three gapless replacements proposed by Neon are read as
untrusted proposals and tested here.

## 1. Setting

- Space R^3 = Fin 3 -> R, spacetime R^4 = Fin 4 -> R with index 0 = time. Partial derivatives are ELV1's `pdi`.
- KM1's reduced scalar sector (DRV1 S14b (A2), `Scalar.reduced_scalar`): A psi_tt = B Laplacian psi with
  A = (8 + 12 eps)/eps > 0 and B = 4(2 - alpha)/alpha > 0 (Minkowski).
- Medium form used for E: K(x) psi_tt = sum_ij d_i( G^ij(x) d_j psi ), with K and G^ij time-independent and C^1 and
  G symmetric. The constant case K = A, G^ij = B delta^ij is KM1's Minkowski sector. A constant K with a constant
  symmetric G is the uniform host (HLT1 B1 form).

## 2. Statements

- **E (energy).**
  - E1, pointwise: psi_t (K psi_tt - div(G grad psi)) = d_t e - div(psi_t G grad psi), where
    e = (1/2)(K psi_t^2 + G^ij d_i psi d_j psi).
  - E2, integrated: for a C^2 solution whose spatial support is locally uniformly compact in t, E(t) = integral of
    e(t, x) dx over R^3 is constant in t.
  - E3, positivity: E >= 0 when K >= 0 and G is positive semidefinite. E >= (K0/2) int psi_t^2 + (c0/2) int |grad psi|^2
    when K >= K0 and G >= c0 I.
  - Finite propagation speed is NOT proved. Compact spatial support is a hypothesis.
- **H (Hardy, flat).**
  - For psi C^1 with compact support on R^3: (1/4) integral of psi^2/|x|^2 <= integral of |grad psi|^2.
  - Proof: the pointwise expansion |grad psi + psi V/2|^2 >= 0, with the regularised field V = x/(|x|^2 + eps). Then
    the divergence step: whole-space integration by parts, ELV1 A2 `ibpU`. Then eps -> 0 by Fatou in lintegral.
    The regularisation replaces the singular field x/|x|^2; it is a departure from Neon's text, which is not
    needed literally.
  - Corollary H2: for any medium with G >= c0 I, int G grad psi . grad psi >= (c0/4) int psi^2/|x|^2.
- **M (Morawetz, constant medium).**
  - M1, the generic pointwise multiplier identity: for C^2 psi and multiplier M = a . grad psi + b psi (a, b
    time-independent, C^1 and C^2 near the point),
    (A psi_tt - B Laplacian psi) M = d_t(A psi_t M) + div P + bulk,
    with bulk = A(div a/2 - b) psi_t^2 + B sum d_i a_j d_i psi d_j psi + B(b - div a/2)|grad psi|^2 - (B/2)(Laplacian b) psi^2.
  - M2, Neon's multiplier f(r) d_r psi + (f/r) psi with f = r/(r+R), i.e. a = x/(r+R), b = 1/(r+R), R > 0: at every
    x != 0, bulk >= (R/(2(r+R)^2)) (A psi_t^2 + B|grad psi|^2) + B R psi^2/(r (r+R)^3) >= 0.
  - M3, the spacetime integration step (integrate M1 over [0,T] x R^3; the boundary terms are bounded by C E(0); the
    singularity of b at x = 0): carried as a named Prop `MorawetzIntegration` if not proved. It is never an axiom.

## 3. Media covered (to be reported per statement)

Minkowski (KM1 constant A, B); uniform host (constant K, constant symmetric G; HLT1 B1); galaxy (variable K(x),
G(x), degenerate where |grad Phi_0| -> 0, SOB1 A7 N3). E is stated for variable media, so it covers all three given
C^1 symmetric coefficients. Their derivation from KM1 off Minkowski is not re-proved (C5 WKB numerics). H2 covers
media with G >= c0 I; a weighted Hardy for the degenerate galaxy weight is OPEN unless proved. M covers the isotropic
constant medium (Minkowski). The uniaxial uniform host would need a linear change of variables, which is not proved
unless stated.

## 4. Words

Per statement and overall:
- S14b-R3 GAPLESS HEALTH PROVED (scope)
- PROVED MODULO <named Prop>
- OPEN (which step)

## 5. Hygiene

- `lake build ELV1` with LEAN_NUM_THREADS=2. Peak RSS is measured and must stay <= 6 GB.
- `#print axioms` gives only propext, Classical.choice, Quot.sound. No sorry, native_decide or #eval.
- The lakefile is re-read and NOT edited; the new modules hang off the existing `ELV1` root.
- MUTATE twins, each predicted to fail to compile while its control compiles:
  - M-h: the Hardy constant 1/4 replaced by 1/2 in the regularised inequality, same proof.
  - M-E: the wave equation's sign flipped (K psi_tt = -div(G grad psi)) in E2, same proof.
  - M-M: Neon's b = 1/(r+R) replaced by 2/(r+R) in M2's positivity, same proof.
- No DRV1 file is edited. Deliverables: RESULT_A3.md (verdict first), ELV1_SPINE_PATCH_4.md for DRV1 (not applied),
  DEPARTURES D18 onward, logs.
