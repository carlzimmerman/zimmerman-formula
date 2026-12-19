# CNG2 charter addendum A1 — closing the P-U gap: a drift-free theorem for N scalars

Written after the CNG2 run (lane commit `60ef8efd2b`, word CNG2-PARTIAL) and **before** any A1
script, Lean file or output; committed alone. The original charter, script, outputs and
word are unchanged and stay on record. Information only; adopts nothing; no gate word moves;
frozen v3s κ = 1/2 FITTED; footings never pooled.

## Why

CNG2's Lean theorem needed premise P-U (fixed field-space direction in the deep regime).
P-U held exactly in only 2 of 7 families. In the other 5 the direction drifts, and the
coupled modes were still superluminal numerically but not by theorem.

## Claim M4 (to be proved)

For class L_N (N scalars, L = −F(Y_ab), matter coupled to c·φ), on a static spherical
background with radial gradient vector G (field space) at Newtonian field strength y = g_N:

- **M4a (structure).** The radial fluctuation matrix B equals the Hessian of
  Ψ(G) = ½F(GGᵀ) with respect to G, and ∇Ψ(G) = A G, where A is the time-kinetic matrix.
  Sympy, for a fully general F (symbolic gradient and Hessian), N = 2.
- **M4b (differentiated field equation).** Outside the source, the static equation is
  ∇Ψ(G(y)) = c y. Along the solution, therefore, B G′ = c with G′ = dG/dy. Checked
  numerically by finite differences on the CNG2 families.
- **M4c (drift bound, Lean, any N, any F, no direction assumption).** If B is symmetric and
  positive semidefinite (no gradient instability) and every mode has speed² ≤ λ
  (B ≤ λA as quadratic forms), then a ≤ λ y a′, where a = c·G is the scalar-carried
  acceleration and a′ = c·G′. Proof: Cauchy–Schwarz in the B inner product,
  a² = (Gᵀ B G′)² ≤ (GᵀBG)(G′ᵀBG′) ≤ λ(GᵀAG) a′ = λ y a · a′.
  Hence **c²_max ≥ 1 / (d ln a / d ln y)**, which is ≥ 2 in the deep regime (a ∝ √y).
- **M4d (Lean).** Every a with a(y)/y → ∞ as y → 0⁺ and a(y)/y → L at infinity has some
  ξ > 0 with a(ξ) > ξ a′(ξ) (mean value theorem on ν = a/y). By M4c with λ = 1, some mode
  is superluminal there. This covers the scalar carrying the whole acceleration (L = 1) and
  the scalar beside the metric's Newtonian part (a_s = a − y, L = 0).
- **Conditional theorem (Lean).** P-AADNR is the **only** premise; P-U is no longer needed for
  Part M.

## Numbers (script `cng2_a1_drift.py`, separate outputs)

On the 7 CNG2 families and the CNG2 adversarial set (same seed, same solver): check
λ_max(y) ≥ 1/(d ln a/d ln y) at every radius (tolerance 10⁻⁶ relative). Report the minimum of
the bound over radius, whether λ_max > 1 at every radius, and max |B G′ − c| / |c|.

## Mutation (`CNG2A1_MUTATE=1`, separate outputs)

Newtonian law ν ≡ 1 (a = y). Then the bound is exactly 1 and never exceeds 1, so the M4 bite
line (bound > 1.01 somewhere) must fail; exit 1. Lean false twin `DriftNoGo_MUTATE.lean` must
fail to build: (i) speed² = 1 claimed superluminal; (ii) the Newtonian a = y claimed to
satisfy a > y a′; (iii) the no-go without P-AADNR.

## Effect on the word

Part M becomes theorem-covered without P-U. The charter's CNG2-LORENTZ-NOGO also requires
Part V to reduce to Part G, which fails for general G4/G5 Proca couplings and BIMOND. So
**the lane word stays CNG2-PARTIAL**, with its reason narrowed to the vector and bimetric
coverage. The Part-G Galileon result stays numerical, since M4 assumes first-derivative
Lagrangians.
