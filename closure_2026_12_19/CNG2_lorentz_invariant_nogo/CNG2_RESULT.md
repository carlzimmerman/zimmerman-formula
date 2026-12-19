# CNG2 result — every tested Lorentz-invariant scalar realisation of the law is superluminal (N fields, Galileon terms, the cubic vector sector); no escape found; N-scalar case Lean-certified for any F and any field-space direction (addendum A1); word CNG2-PARTIAL (vector and bimetric coverage)

Lane `closure_2026_12_19/CNG2_lorentz_invariant_nogo`. Charter `FROZEN_CRITERIA.md`
committed alone first (local `e95b8fedab`). Information only; adopts nothing; **no gate word
moves; frozen v3s κ = 1/2 FITTED; footings never pooled; no existing/tracked file edited.**
Extends CNG1 (doi 10.5281/zenodo.25423011).

## Verdict: `CNG2-PARTIAL`

The computed word follows the charter's rules. **No escape was found anywhere:** every healthy
Lorentz-invariant realisation of the law that the lane built propagates faster than light
somewhere, and in the deep regime the fastest mode has c² → 2. The word is PARTIAL, not
LORENTZ-NOGO, for two registered reasons, stated plainly:

1. **P-U holds exactly in 2 of 7 families, not all.** In the other 5, the field-space direction
   of the background drifts through the deep regime (0.05–0.10 rad over g_N ∈ [10⁻⁶, 10⁻²], and
   still 0.005–0.009 rad over the last two decades). The Lean theorem needs a fixed direction,
   so it covers those 2 exactly. The full coupled-mode speeds, computed directly, are
   superluminal in all 7 anyway (deepest c² 1.996–1.998).
2. **Part V is only partly evaluable.** The decoupling-limit cubic sector P(X) + G3(X)□π is
   done. General G4(X), G5(X) Proca couplings and BIMOND are not, as the charter registered.

Allowed statement: "Under the Adams et al. (2006) criterion, no local Lorentz-invariant
realisation of the law by N scalars with a fixed deep-regime field direction has a UV
completion with an analytic S-matrix, perturbative string theory included (Lean-certified,
with the criterion and the fixed direction as explicit premises). Every other Lorentz-invariant
realisation tested numerically is also superluminal: N-scalar families with drifting
direction, 144 random healthy two-field theories, P(X) with cubic, quartic and quintic
Galileons, and the cubic vector sector. None escapes." It never shortens to "string theory is
excluded".

## Addendum A1 — the P-U gap is closed (drift-free theorem)

Charter addendum `CHARTER_ADDENDUM_A1.md`, committed alone first (local `b2bfc9eba5`). Reason 1
above no longer applies to Part M. **The lane word stays CNG2-PARTIAL**, now only because of
Part V's coverage: general G4/G5 Proca couplings and BIMOND.

**The argument (any number of scalars, any F, no assumption on the field-space direction):**

- **M4a (sympy, general F, residual 0).** The radial fluctuation matrix B is exactly the Hessian
  of Ψ(G) = ½F(GGᵀ) with respect to the background gradient vector G, and ∇Ψ(G) = AG.
- **M4b.** The static field equation outside the source is ∇Ψ(G) = c·g_N. Differentiating it
  along the solution gives B G′ = c. This holds numerically on every healthy solution to
  5×10⁻⁶; the field equation itself holds to 8×10⁻⁹.
- **M4c (Lean `drift_bound`).** If every mode has speed² ≤ λ (B ≤ λA, B positive semidefinite),
  Cauchy–Schwarz in the B inner product gives a² = (GᵀBG′)² ≤ (GᵀBG)(G′ᵀBG′) ≤ λ·g_N·a·a′.
  So **c²_max ≥ 1 / (d ln a / d ln g_N)**, the inverse log-log slope of the acceleration
  relation. In the deep regime (slope ½) that is **c²_max ≥ 2** (`deep_bound_two`).
- **M4d (Lean `every_mond_nu_decreases`).** ν = a/g_N runs from ∞ in the deep regime to L at
  Newtonian strength, so it decreases somewhere, where a > g_N a′. There some mode is
  superluminal (`superluminal_somewhere`). This covers the scalar carrying the whole
  acceleration (L = 1) and the scalar beside the metric's Newtonian part (L = 0).
- **`conditional_drift_nogo`:** P-AADNR is the only premise. **P-U is gone.**

**Lean:** `DriftNoGo.lean` holds 6 theorems: `cs_psd`, `drift_bound`, `deep_bound_two`,
`every_mond_nu_decreases`, `superluminal_somewhere` and `conditional_drift_nogo`. It builds
clean (exit 0), with no `sorry`, no `axiom` declarations, and only `propext`,
`Classical.choice` and `Quot.sound`. The false twin `DriftNoGo_MUTATE.lean` fails with **3
errors, exit 1**:
- equal speeds claimed superluminal;
- the Newtonian a = y claimed to have a > y a′;
- the no-go without P-AADNR.

**Numbers** (`cng2_a1_drift.py`, 5/5, exit 0). These use the frozen CNG2 solver, copied, with
4th-order derivatives in ln g_N on interior points. That is because the bound is an equality
for one field, which is too tight for the frozen second-order differences at the registered
10⁻⁶ tolerance.
- λ_max ≥ 1/(d ln a/d ln g_N) at every interior radius in **all 151 healthy runs** (7 families
  plus 144 adversarial). The worst relative violation is −1.2×10⁻¹⁰, i.e. the bound holds and
  is tight for one field.
- The bound is ≥ 1.0856 at every radius for the simple ν, so **every healthy run is
  superluminal at every radius**, not just somewhere. The deepest bound is 1.99899.
- Mutation (ν ≡ 1): the bound is exactly 1 everywhere, the bite fails, 4/5, exit 1.

**Statement now allowed for Part M:** "Under the Adams et al. (2006) criterion, no local
Lorentz-invariant realisation of the law by any number of scalar fields (first-derivative
Lagrangian, any F, any field-space direction) has a UV completion with an analytic S-matrix,
perturbative string theory included. Its fastest mode obeys c² ≥ 1/(d ln a/d ln g_N), which
is ≥ 2 in the deep regime. Lean-certified with the criterion as the only premise."

## Prior art (checked at write-up, 2026-12-19)

- **Single-scalar superluminality is known:** Bekenstein & Milgrom 1984; Bruneton & Esposito-Farèse
  2007 (BEF, PRD 76 124012), who give c_s² = f'/(2sf'' + f') and the condition f'' ≤ 0. CNG1 v1.1
  (doi 10.5281/zenodo.25426271) credits them.
- **BEF on several scalars:** only that the phenomenology is "similar to the single scalar case".
  No general theorem, and no bound tied to the acceleration law.
- **Babichev, Deffayet & Esposito-Farèse 2011 (PRD 84 061502):** one scalar, k-essence plus a
  curvature-coupled Galileon. The MOND regime is carried by the k-essence term, which has f'' > 0,
  so it is superluminal there. Speeds are not discussed and stability is deferred. Matter couples
  through a timelike vector, so the model has a preferred frame.
- **Hertzberg, Litterer & Shah 2021 (JCAP 11 015):** Lorentz-invariant completions of superfluid
  MOND models (one complex U(1) scalar, time-dependent background) violate hyperbolicity in the
  MOND regime. This weakens the "medium" escape for Lorentz-invariant superfluids.
- **The bound c²_max ≥ (d ln a/d ln g_N)⁻¹ for N scalars was not found in these papers.** The
  literature was not searched exhaustively, and the note says so.

## Part M — N scalars

| check | result |
|---|---|
| M1, N = 2, fully general F (symbolic gradient and Hessian) | trial c² = 1 + 2Y f''/f' exactly (sympy residual 0) |
| M1, 5 explicit non-polynomial F; N = 3 random polynomial | agree to 4×10⁻¹⁶; 0.885481528556 both ways |
| M3, deep law + field equation along a fixed ray | f'(Y) = (c·n)³√Y/a0, so trial c² = 2 exactly |
| M2, trial ≤ largest mode speed (all healthy runs) | holds |

Seven two-field families (F = h(Y11) + Y22 + mixing, h fixed pointwise by the law; matter
couples to c·φ):

| family | max c² | deepest c² | deep-regime rotation (rad) |
|---|---|---|---|
| O(2) h(Y11+Y22) | 1.999 | 1.9961 | 0 (P-U exact) |
| decoupled h(Y11)+Y22, c=(1,1) | 12.81 | 1.9981 | 0.104 |
| linear mixing +0.3 Y12, c=(1,0) | 1.999 | 1.9961 | 0 (P-U exact) |
| quadratic mixing +0.2 Y12² | 223.6 | 1.9981 | 0.103 |
| cross +0.2 Y11Y22 | 2.000 | 1.9966 | 0.048 |
| det +0.2 det Y | 5.125 | 1.9981 | 0.104 |
| mixed +0.05 Y11Y12 | 4.410 | 1.9966 | 0.048 |

**Adversarial search** (seed 20261219): 200 random two-field theories. 144 were realisable and
healthy; 46 had no background branch and 10 had a multivalued h. **Escapes: 0.** The smallest
peak c² among the healthy theories is 1.9990, and their deepest c² spans 1.9961–1.9981.
Linear Y12 mixing (71 realisable) produced no ghosts, because the mixing shifts h' by a constant.

## Part G — P(X) + Galileons

- **G1:** the static e_n(π'', y, y) are total derivatives, so the equation integrates to
  r³[P'y + a2y² + a3y³/3] = GM. The quintic drops out because the time eigenvalue of ∂∂π is 0.
  On the deep law, the cubic term relative to the source is 1/r and the quartic is √M/(3r³).
  Neither is a function of M/r² alone, so no P'(X) can absorb them. Both vanish at large r, so
  the deep regime is carried by P(X), as in class S.
- **G2:** 125-point grid a2, a3, a4 ∈ {−1, −0.1, 0, 0.1, 1}. 33 points are healthy at every
  radius (a2 ≤ 0.1, a3 ≤ 0); at the rest, Galileon dominance at small r forces P' < 0 or a ghost.
  **Escapes 0.** Smallest peak c² among the healthy points is 1.9999, and large-r c_r² is
  1.9987–1.9988.

## Part V — vector decoupling limit (cubic sector)

P(X) + G3(X)□π via the principal symbol of the linearised field equation (sympy), with
G3 = bX and b(−X)^m for m ∈ {1/2, 3/2, 2}, b = ±0.1 (and b = ±1 for m = 1). 5 of 10 are healthy;
peak c² for those is 2.04, 2.57, 2.46, 2.00 and 2.00. **Escapes 0.** The m = 1/2 case is not
subdominant at large r (c_r² → 2.30), and it is still superluminal. **Cross-check:** the cubic
Galileon by the e_n method and by the principal symbol agree to 2×10⁻¹¹ (with a2 = 2b).

## Mutation

`CNG2_MUTATE=1` replaces the deep law by the Newtonian law (ν ≡ 1). This is the registered
mutation's intent, f' → const, implemented as ν = 1 rather than literally φ' ∝ r⁰. It also
flips the cubic sign in G2's speed formula. Result: M3 bite **fails** (min deep trial c² =
1.0000000000000122), 92 Part-M "escapes" and 13 G2 escapes appear, the word flips to
**CNG2-ESCAPE**, 10/12 checks pass, **exit 1**. The tests can therefore detect subluminal
theories when they exist.

## Lean

`LorentzNoGo.lean` contains **6 theorems**, with no `axiom` declarations and no `sorry`. It
built clean, exit 0, and `#print axioms` shows only `propext`, `Classical.choice` and
`Quot.sound` for all six.

| theorem | content |
|---|---|
| `trial_bound` | one trial polarisation with speed² > 1 means not all modes are subluminal (any N) |
| `ray_growth` | an arbitrary f' > 0 with f' → 0 at 0⁺ increases somewhere (mean value theorem) |
| `trial_speed_identity` | the trial speed² identity |
| `deep_trial_two` | f' = k√Y gives exactly 2 |
| `superluminal_somewhere` | every ray realisation has a background with a superluminal mode |
| `conditional_lorentz_nogo` | P-U and P-AADNR are explicit hypotheses |

`LorentzNoGo_MUTATE.lean` gives **3 errors, exit 1**: a constant f' never increases; the no-go
without P-AADNR fails with a type mismatch; and f' = kY gives 3, not 2.

## What stays open (stated with equal weight)

- **P-AADNR is contested:** Drummond–Hathrell / Hollowood–Shore; Babichev–Mukhanov–Vikman;
  non-analyticity at Y = 0. Galileon superluminality has its own literature arguing that it is
  harmless.
- **P-U:** a fixed field direction is exact only in symmetric families. The drifting-direction
  cases are covered numerically, not by the theorem.
- **Not covered:**
  - Lorentz-violating realisations (khronon, as in v3s; aether; TeVeS)
  - media and condensates (VMX1's reading of the data)
  - non-local kernels
  - general G4/G5 Proca couplings
  - BIMOND
- This does not exclude string theory as a whole. It narrows where a realisation of the law
  can live if the criterion holds: a medium or a preferred frame.

## Files

| file(s) | contents |
|---|---|
| `FROZEN_CRITERIA.md` | the charter, committed alone first |
| `cng2_lorentz_nogo.py`, `.out`, `cng2_results.json` | the script, its run log and results (12/12, exit 0) |
| `cng2_lorentz_nogo_MUTATE.out`, `cng2_results_MUTATE.json` | the mutation run (exit 1) |
| `LorentzNoGo.lean`, `LorentzNoGo_build.out`, `LorentzNoGo_axioms.out` | the Lean certificate and its build logs |
| `LorentzNoGo_MUTATE.lean`, `LorentzNoGo_MUTATE_build.out` | the failing twin and its build log |
| `CNG2_RESULT.md` | this note |
| `CHARTER_ADDENDUM_A1.md` | addendum A1, committed alone first |
| `cng2_a1_drift.py`, `.out`, `cng2_a1_results.json` | A1 numerics (5/5, exit 0) |
| `cng2_a1_drift_MUTATE.out`, `cng2_a1_results_MUTATE.json` | A1 mutation (exit 1) |
| `DriftNoGo.lean`, `DriftNoGo_build.out`, `DriftNoGo_axioms.out` | drift-free Lean certificate and its build logs |
| `DriftNoGo_MUTATE.lean`, `DriftNoGo_MUTATE_build.out` | A1 false twin and its build log |
