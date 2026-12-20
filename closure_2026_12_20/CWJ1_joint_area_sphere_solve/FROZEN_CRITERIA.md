# CWJ1 frozen criteria: the joint area and sphere solve (Candelas–Weinberg step) in Astra 63's Pauli model

Committed alone, before the graded script. Information only; adopts nothing; frozen v3s κ = ½ stays FITTED; footings never pooled.

## Question

PAULIR1 (closure_2026_12_20/PAULIR1_astra_pauli_review) named the open step of Astra 63's channel-area program: solve the sphere equation together with the area equation, tune the cosmological constant so the sphere curvature h is physical (h ≪ 1), and see whether the channel area comes out at a = 𝒜/(8πG₄) = 1, which is κ_proxy = 1/(2√a) = ½. CWJ1 does that step.

## Disclosure

Before this file was written, an exploratory run (scratch, not committed) evaluated Astra's `pauli.model` at small b for c = 0, 0.8, 0.96 and found b·R(b) ≈ 3.68 in all cases, and the closed form (3π/2)·L(2,χ₋₃) = 3.681801 was checked against it. The criteria below were written after seeing that number. The graded run is a re-derivation plus the joint solve, not a blind test.

## Setup (from Astra's FLUX.md and PAULI.md, units 8πG₄ = ħ = 1)

- Euclidean S² (Ricci eigenvalue h, area 4π/h) × hexagonal T² (area a), magnetic flux Φ through the sphere, f = Φh/4π.
- One-loop action I(a,h) = a·B(h) + W(b), b = ah, where W is the winding (non-zero image) part of Astra's determinant (pauli.py) and B(h) holds the tree terms plus every part extensive in a (the zero-image part, renormalized):
  B(h) = −4π + 4πΛ/h + (Φ²/8π + ρ)·h + β·h·log(h/μ²).
  ρ is the curvature-squared local coefficient (Astra's δW = ρb), β the log coefficient.
- R(b) = b·W′(b) is Astra's area force (first output of `pauli.model(c, N, levels)(b)`).

## Steps and words

S1. Derive analytically from ∂I/∂a = ∂I/∂h = 0: (i) d(B/h)/dh = 0, which fixes Λ(h); (ii) R(b)/b = −B′(h) = 2π/h − Φ²/8π − ρ − β(½ + log(h/μ²)). PASS if a symbolic check (sympy) of both identities returns zero.

S2. Small-b law. PASS if b·R(b) at b = 1e-3 agrees with C = (3π/2)·L(2,χ₋₃) to 0.5 % for c ∈ {0, 0.8, 0.96} at two truncations (N, levels) = (24, 400) and (32, 800), and if C > 0.

S3. Joint solve at physical curvature. For h ∈ {1e-2, 1e-4, 1e-120} with ρ = β = 0, Φ ≥ 0, find the smallest a that solves S1(ii) (b from R(b)/b = RHS, smallest admissible over Φ). Compare with a_min = √(C/(2πh)).

WORDS (decided by S3 at h = 1e-120 with natural local coefficients |ρ|, |β| ≤ 10):
- CWJ1-SELECTS-HALF if a = 1 solves the joint equations within |ρ|, |β| ≤ 10.
- CWJ1-NO-SELECTION if no solution with a = 1 exists there, and a = 1 would need |ρ| (or |β·log|) ≥ 1e100.
- CWJ1-NOT-EVALUABLE if S1 or S2 fails.

S4. Mutation twin: the same script with the fermion tower weight changed from −12n to −13n per branch (net tower weight 0·n instead of 2n) must change C beyond the 0.5 % line (the twin is expected to fail S2 against the unmutated closed form; detection = S2 FAIL).

S5. Lean: for positive reals C, K, h, a with b = a·h and C/b² ≤ K/h, prove a² ≥ C/(K·h); and prove a = 1 then forces C ≤ K·h. Build with -DwarningAsError=true; axioms standard.

## Caveats fixed in advance

- W(b) is Astra's one-loop determinant on the on-shell flux family; using it off-shell in Φ is the usual background-field approximation. The small-b constant C comes from the large-n tower, where the Maxwell–graviton mixing L ± √(2L) → L, so it does not depend on Φ or c at leading order.
- Higher loops, the global measure and Lorentzian stability stay open, as in PAULI.
