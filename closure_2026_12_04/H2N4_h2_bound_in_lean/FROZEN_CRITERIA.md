# H2N4 frozen criteria: the operator step of G8b (H2) in Lean 4 / Mathlib

Committed alone, before any Lean file, compile or result. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Rule 6 and P9 stay ADOPTED. This lane adopts nothing and changes no word in any gate table.

## Why

H2N2's bound V >= G (V = A_H^-1 - K L^-1 + G, A_H = -div H^-1 grad, L = -Laplacian, G = gamma_L Theta >= 0) rests on
the step H >= K => A_H <= L/K => A_H^-1 >= K L^-1 => V - G >= 0. H2N3 (REVIEW.md, S1) found that `H2N2.lean` takes this
step as a hypothesis (`hQ : 0 <= Q`). This lane asks how much of the step can be stated and proved in Lean.

## Targets (in order)

- **T-a (scalar, structural I4; H2N3 S2).** For real Y with |Y| < 1: M_T = 1/(1 - |Y|) >= 1 and
  M_L = 1/(1 - |Y|)^2 >= 1; hence, for K > 0, H = K diag(M_L, M_T, M_T) satisfies H - K 1 positive semidefinite,
  and so does its rotation R^T H R for any orthogonal R (the local frame).
- **T-b (congruence).** Real matrices: if K^-1 1 - H^-1 is positive semidefinite (more generally P <= Q in the Loewner
  order), then D^T H^-1 D <= K^-1 D^T D (D^T P D <= D^T Q D) for every rectangular D.
- **T-c (inverse is order-reversing).** For positive definite A, B with A <= B (Loewner), B^-1 <= A^-1. Mathlib is
  searched first; if Mathlib holds it only for C*-algebras (complex matrices), the lane states it there via Mathlib and
  proves the real-matrix statement itself, and says which is which.
- **T-d (assembly).** General dimension, real matrices: D (faces x cells) with injective action, face weights F
  positive definite, A = D^T Ai D with Ai positive definite and Ai <= K^-1 F (the discrete H >= K), L = D^T F D,
  G positive semidefinite. Then A^-1 - K L^-1 is positive semidefinite, V - G is positive semidefinite for
  V = A^-1 - K L^-1 + G, and u^T G u <= u^T V u for every u. Plus a diagonal instance chaining T-a to Ai <= K^-1 F.
- **T-e (Jeans floor; H2N3 S5), only if cheap.** With x^T V9 x >= -K x^T L^-1 x, A <= rho_max L (both positive
  definite) and x^T A^-1 x > 0: (x^T V9 x) / (x^T A^-1 x) >= -K rho_max.

## Mutants (each must fail to compile, or be a compiled counter-instance)

- T-c with the hypothesis A <= B dropped; T-c with it reversed (B <= A).
- T-d with H >= K replaced by H <= K (as Ai >= K^-1 F); plus a compiled 1x1 counter-instance (H = K/2).
- T-a with |Y| < 1 dropped; plus a compiled counter-instance (Y = 2).

A mutant file passes this lane's test if `lake env lean` exits non-zero with an error in every mutated theorem.

## What counts as certified

A target is certified when its theorem compiles in the project `fable_independent_2026/lean_2026` (unchanged, no lake
update or clean) with no `sorry` and no new `axiom`, `#print axioms` lists only propext, Classical.choice and
Quot.sound, and its mutant fails (or its counter-instance compiles). Every compile output starts with the sha256 of the
file compiled.

## Words (about the operator step only)

- `CERTIFIED (FINITE-DIMENSIONAL)`: T-a, T-b, T-c, T-d all certified with their mutants failing.
- `PARTLY CERTIFIED`: some of T-a to T-d certified (listed).
- `NOT CERTIFIED`: none of T-b to T-d certified (with what blocked).

The word is about the finite-dimensional (discretised) statement. The continuum step (unbounded operators, form domains,
Kato VI 2.6 conditions, the Dirichlet outer face) is not claimed unless a Lean statement states it. This lane changes no
word in any gate table and adopts nothing.

## Second deliverable

`RESPONSE_TO_H2N3.md`: for each of S1-S6, the corrected statement in one or two sentences, H2N3's numbers with file and
line, and which theorem here (if any) covers it. H2N2's and H2N3's files are not edited.
