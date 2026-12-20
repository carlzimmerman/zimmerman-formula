# CWJ1 result: CWJ1-NO-SELECTION

The joint area and sphere solve in Astra 63's Pauli model (the Candelas–Weinberg step PAULIR1 named as the open step) does **not** select a = 𝒜/(8πG₄) = 1, so it does not give κ_proxy = ½. With natural local coefficients the smallest channel area at physical curvature is a ≈ 7.7 × 10⁵⁹, and κ_proxy ≤ 5.7 × 10⁻³¹. Information only; adopts nothing; frozen v3s κ = ½ stays FITTED; footings never pooled. Criteria: [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md) (charter 8015eba5b3, committed before the script; an exploratory small-b number was seen first, as disclosed there).

## Why, in one paragraph

The one-loop determinant contains no G, so it depends on the channel area only through b = a·h (area times sphere curvature). The only G-carrying term is the tree Einstein action. On S² × T² it is a·B(h), linear in a. The two stationarity conditions combine into d(B/h)/dh = 0, which fixes Λ(h), and an area condition

    R(b)/b = 2π/h − Φ²/8π − ρ − β(½ + log(h/μ²)).

The right-hand side is at most about 2π/h for natural ρ and β, since Φ² ≥ 0. The left-hand side grows like C/b² at small b, with an exact constant

    C = lim b·R(b) = (3π/2)·L(2, χ₋₃) = 3.681801,

from the net tower weight 2n per sphere level (26n bosonic, 24n fermionic) integrated against the hexagonal lattice sum Σ′1/q². So b ≥ √(Ch/2π) and a ≥ √(C/(2πh)). At a = 1 the left side is C/h² ≈ 10²⁴⁰ while the right side is about 10¹²⁰: reaching a = 1 needs ρ ≈ −3.7 × 10²⁴⁰ or |β| ≈ 1.3 × 10²³⁸, a second fine-tuning on top of the cosmological-constant one.

## Steps

| Step | Result |
|---|---|
| S1 joint equations (sympy) | Λ(h) = h/2 + βh²/8π and the area condition above; residuals 0, PASS |
| S2 small-b law | b·R(1e-3) within 0.05 % of C for c = 0, 0.8, 0.96 at two truncations; C > 0; PASS |
| S3 joint solve | h = 1e-2: a_min 7.650 (asymptote 7.655); h = 1e-4: 76.65 (76.55); h = 1e-120: 7.65e59, κ ≤ 5.71e-31 |
| S4 mutation (fermion weight −13n) | b·R → 0.003-0.004, S2 FAIL, exit 1: DETECTED |
| S5 Lean `CWJ1.lean` | 3 theorems (area lower bound, a = 1 forces C ≤ K h, κ_proxy = ½ ⇔ a = 1); -DwarningAsError, standard axioms |

The rebuilt model equals Astra's `pauli.model` to 1e-12 at the unmutated weight.

## What it means

- The Pauli minimum (PAULI) sits at b* = O(1), which gives a = b*/h ≈ 10¹²². The joint solve can bring a down only to about h^(−1/2), when the flux is far from its classical value. No choice of flux reaches a = 1.
- At that smallest area, 𝒜 ≈ 0.77 · ℓ · R_H with ℓ² = 8πGħ/c³: the geometric mean of the Planck and Hubble lengths, √𝒜 of order tens of micrometres. That is the generic outcome of balancing a G-free Casimir term against the Einstein term, not a property of the half.
- The half would need the channel area at the Planck scale, 𝒜 = 8πG₄. In this model nothing ties 𝒜 to G alone; every one-loop scale ties it to h. Closing the program would need a G-carrying term that depends on 𝒜 itself (a tree potential for the channel, such as flux or curvature on the torus), which the model does not have.

Open as before: higher loops, the global measure, Lorentzian stability, and use of the on-shell determinant off-shell in Φ (the constant C comes from the large-n tower, where flux and Pauli coefficient drop out).

## Files

`cwj1.py` (graded; `CWJ1_MUTATE=1` for the twin), `cwj1.out`, `cwj1_MUTATE.out`, `CWJ1.lean`, `CWJ1_lean.out` (build from `fable_independent_2026/lean_2026` with `lake env lean -DwarningAsError=true`).
