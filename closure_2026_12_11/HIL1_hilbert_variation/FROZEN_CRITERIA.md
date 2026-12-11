# HIL1 — Hilbert's variation (Carroll (4.65)-(4.66)) proved in Lean on a chart: FROZEN CRITERIA

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Committed alone, before any HIL1 Lean file, build script or result.

## Question

The gravity certificate (lane GRAVCERT, checked by GCW1) and the black-hole lane (BHS1 A6-A9) take one statement
from the literature: the first variation of the Einstein-Hilbert action is the Einstein expression (Carroll,
arXiv:gr-qc/9712019v1, eqs. (4.65)-(4.66); Hilbert 1915). Lean defines no gravitational action there: BHS1 A7's
`HilbertIntegrated` speaks of an arbitrary functional `dSgrav`, and GRAVCERT's `HilbertVariationAll` names a free
field `ELgrav`. Can the statement be proved in Lean, with the action's density defined in Lean, so that it stops
being cited?

## Disclosed before the freeze (scoping checks already run)

1. In the pinned Mathlib the bare top of the smoothness scale is the analytic level: `ContDiff ℝ ⊤ f` gives
   `AnalyticOnNhd ℝ f univ` (compiled). BHS1 A7's `VarOK` asks `ContDiff ℝ ⊤` of every variation field together with
   support in a compact set inside the chart domain.
2. A scratch file proving `varOK_trivial` (every field of a `VarOK` variation is identically zero) and
   `hilbertIntegrated_zero` (`HilbertIntegrated s M Lam K (fun _ => 0)` holds) compiled on the standard axioms. So A7's
   integrated statements are true but hold for the zero variation only, and the published black-hole note describes
   that class as smooth with compact support. The pointwise results (A6's Euler-Lagrange identities, the GRAVCERT
   master theorem) do not use `VarOK` and are not touched by this.
3. The definitions below and the statements H1, H2 and the algebra interface type-check with their proofs left out
   (scratch only). No proof of any target has been attempted.

Nothing else is known. This lane therefore states every class at the smooth level (`∞`, with `open scoped ContDiff`)
and must exhibit a non-zero admissible variation.

## Definitions (file `HIL1_Defs.lean`, fixed as written here)

Namespace `HIL1`; `X`, `pd` from `BHS1.A5`; `M4`, `det4`, `gl`, `Sg` from `BHS1.A6`. The varied variable is the
inverse-metric field, as in (4.66).

```lean
abbrev Field := Fin 4 → Fin 4 → X → ℝ
def mat (Gf : Field) (x : X) : M4 := fun a b => Gf a b x
def low (Gf : Field) (a b : Fin 4) (x : X) : ℝ := gl (mat Gf x) a b
def sq (Gf : Field) (x : X) : ℝ := Sg (mat Gf x)
def GamG (Gf : Field) (a b c : Fin 4) (x : X) : ℝ :=
  ∑ d, Gf a d x * (pd b (low Gf d c) x + pd c (low Gf d b) x - pd d (low Gf b c) x) / 2
def RicG (Gf : Field) (b c : Fin 4) (x : X) : ℝ :=
  (∑ a, (pd a (GamG Gf a b c) x - pd c (GamG Gf a b a) x)) +
    ∑ a, ∑ e, (GamG Gf a a e x * GamG Gf e b c x - GamG Gf a c e x * GamG Gf e b a x)
def RsG (Gf : Field) (x : X) : ℝ := ∑ b, ∑ c, Gf b c x * RicG Gf b c x
def EinG (Gf : Field) (Lam : ℝ) (b c : Fin 4) (x : X) : ℝ :=
  RicG Gf b c x - RsG Gf x * low Gf b c x / 2 + Lam * low Gf b c x
def LEH (Lam K : ℝ) (Gf : Field) (x : X) : ℝ := sq Gf x * (RsG Gf x - 2 * Lam) / (4 * K)
def vary (Gf dG : Field) (ε : ℝ) : Field := fun a b x => Gf a b x + ε * dG a b x
def dS (Lam K : ℝ) (Gf dG : Field) (ε : ℝ) : ℝ := ∫ x, (LEH Lam K (vary Gf dG ε) x - LEH Lam K Gf x)
def dGam (Gf dG : Field) (a b c : Fin 4) (x : X) : ℝ := deriv (fun ε => GamG (vary Gf dG ε) a b c x) 0
def flux (K : ℝ) (Gf dG : Field) (a : Fin 4) (x : X) : ℝ :=
  sq Gf x * ((∑ b, ∑ c, Gf b c x * dGam Gf dG a b c x) - ∑ b, ∑ c, Gf a b x * dGam Gf dG c c b x) / (4 * K)
structure Background (U : Set X) (Gf : Field) : Prop where
  hU : IsOpen U
  smooth : ∀ a b, ContDiffOn ℝ ∞ (Gf a b) U
  symm : ∀ a b, ∀ x ∈ U, Gf a b x = Gf b a x
  det : ∀ x ∈ U, det4 (mat Gf x) < 0
structure Variation (U : Set X) (dG : Field) (Kc : Set X) : Prop where
  smooth : ∀ a b, ContDiff ℝ ∞ (dG a b)
  symm : ∀ a b x, dG a b x = dG b a x
  hK : IsCompact Kc
  hKU : Kc ⊆ U
  supp : ∀ a b, tsupport (dG a b) ⊆ Kc
```

`GamG`, `RicG`, `RsG`, `EinG` are `BHS1.A5`'s `Gam`, `Ric`, `Rs`, `Ein` with the metric tables replaced by a general
field. `dS` is the action difference S[G + eps dG] - S[G]; the action itself is not defined (it need not converge on
a chart).

## Targets

**H (the general chart theorem).**

- H1 `HIL1.first_variation_density`: for `hB : Background U Gf`, `hV : Variation U dG Kc`, `x ∈ U`,
  `HasDerivAt (fun ε => LEH Lam K (vary Gf dG ε) x)
  ((∑ m, ∑ n, sq Gf x * EinG Gf Lam m n x / (4 * K) * dG m n x) + ∑ a, pd a (flux K Gf dG a) x) 0`.
- H2 `HIL1.hilbert_variation`: for the same `hB`, `hV`,
  `HasDerivAt (dS Lam K Gf dG) (∫ x, ∑ m, ∑ n, sq Gf x * EinG Gf Lam m n x / (4 * K) * dG m n x) 0`.
  This is (4.66) with the Lambda term of (4.65) and the factor 1/(4K), in dimension 4, on a chart.
- H3 `HIL1.variation_nontrivial`: for every open `U` and `x0 ∈ U` there are `dG`, `Kc` with `Variation U dG Kc` and
  `dG 0 0 x0 ≠ 0`.
- H4 (known answer) the constant field diag(-1, 1, 1, 1) is a `Background` on the whole space with
  `EinG = Lam * (lowered metric)` at every point.

Algebra interface (file `HIL1_Alg.lean`, pointwise arrays, `T3 := Fin 4 → Fin 4 → Fin 4 → ℝ`,
`chr G dg a b c := ∑ d, G a d * (dg b d c + dg c d b - dg d b c) / 2`): `chr_symm`, `chr_trace`, `dG_of_inv`,
`compat`, `jacobi_trace`, `palatini_alg` (the identity G^bc dR_bc = (1/sqrt(-g)) d_a(sqrt(-g) (G^bc A^a_bc -
G^ab A^c_cb)) for every A symmetric in its lower pair). Their statements are those type-checked in item 3.

**V (what the record's class is).** V1 `varOK_trivial`, V2 `hilbertIntegrated_zero`, as in item 2.

**S (the black-hole chart, smooth class).** `giS s M Lam a b x := gi (vS s M Lam) a b x`; `VarOKs` is `VarOK` with
`∞` in place of `⊤` and nothing else changed.

- S1 `Background (D6 (US M Lam)) (giS s M Lam)`.
- S2 on `D6 (US M Lam)`: `EinG (giS s M Lam) Lam m n x = Ein (vS s M Lam) Lam m n x`.
- S3 for `VarOKs M Lam δ Kc` with `δ.G` symmetric: `HasDerivAt (dS Lam K (giS s M Lam) δ.G)
  (∫ x, ∑ m, ∑ n, Sg (j0 (vS s M Lam) x).G * Ein (vS s M Lam) Lam m n x / (4 * K) * δ.G m n x) 0`
  (A7's `HilbertIntegrated` for the Lean-defined variation, on a class that is not empty).
- S4 with `s ^ 2 = 1`: that derivative is 0.
- S5 with `s ^ 2 = 1` and A7's hypotheses on W, F: `HasDerivAt (fun ε => dS Lam K (giS s M Lam) δ.G ε +
  ∫ x, Phi mu gam K W F (vS s M Lam) δ (ε, x)) 0 0` for every `VarOKs` variation with `δ.G` symmetric. The matter
  part is A7's proof re-run on `VarOKs` in a lane copy of `BHS1/Stationary.lean` (the copy's differences listed).

**C (the certificate).**

- C1 `RicG` is symmetric on a `Background`.
- C2 `IsELDensity U Lam K Gf E`: E continuous on U, symmetric, and for every `Variation U dG Kc`,
  `HasDerivAt (dS Lam K Gf dG) (∫ x, ∑ m, ∑ n, E m n x * dG m n x) 0`. Existence: the Einstein expression
  `sq * EinG / (4K)` is one. C3 uniqueness: two such E agree at every point of U.
- C4 on `D6 Uall` (GRAVCERT's chart, `0 < M`, `0 ≤ Lam`): `IsELDensity (D6 Uall) Lam K (giS s M Lam) E →
  HilbertVariationAll s M Lam K E`.
- C5 a premise structure equal to `GravPremises` with the field `hilbert` replaced by that `IsELDensity` statement, the
  master theorem's seven blocks for it, and a model of it on each footing.

## Words

Main word, the first that holds:

1. **HILBERT'S VARIATION PROVED ON THE CHART** — H1, H2, H3 compile as frozen (hypotheses may be weaker, never
   stronger), standard axioms only, no `sorry`.
2. **PROVED MODULO <names>** — H2 compiles from extra hypotheses that are themselves Lean statements; each is named
   and stated in the verdict.
3. **PROVED AT THE BLACK-HOLE BACKGROUND ONLY** — S3 holds, H2 does not for a general `Background`.
4. **NOT PROVED**.

Suffixes, each only if every target of its block compiles: **; STATIONARITY WITHOUT A CITED PREMISE** (S1-S5);
**; CERTIFICATE PREMISE DERIVED** (C1-C5). The fact line of block V is recorded whatever the word. H4 failing is a
departure that is reported; it does not change the word.

## Checks

- One script builds everything from zero compiled files into a folder outside the repository and writes its outputs
  into the lane folder only. Lean and Mathlib as pinned by the record (Lean 4.34.0-rc2, Mathlib 85e3a25e006c).
- `HIL1_Axioms.lean` prints the axioms of every target: `[propext, Classical.choice, Quot.sound]` only, no `sorryAx`.
  Sources free of `sorry`, `axiom`, `native_decide`, `unsafe`, `implemented_by`.
- Twins that must fail to compile with the proofs unchanged: T1 `EinG` without the trace term; T2 the Lambda term
  with the opposite sign; T3 the factor 1/(2K); T4 H3 stated at the analytic level `⊤`.
- Anchors: SHA-256 of every imported record source before and after, unchanged. No edit to `lakefile.toml`, to BHS1,
  FPC1, GRAVCERT, GCW1 or any other lane's files.
- Lead: every target statement read in full against this file; own rebuild from zero compared with the agents' run;
  hygiene search of the lane folder.

## Limits (frozen)

- A chart statement: fixed coordinates on an open set of R^4, dimension 4, variations smooth with compact support
  inside the chart. No atlas, no boundary term, no statement about the action's value.
- Consistency and derivation inside Lean are not evidence about nature. The certificate stays conditional on its
  other premises (the action's reductions and the FPC1 premise list). The gate card (10 PASS, 4 FAIL, 2 NOT DECIDED,
  1 NO-GO) and the DRV1 counts are untouched.
- The published black-hole note is not edited here. If its text and the Lean class differ, that is reported for a
  decision on an erratum.
- Departures are listed in the verdict. Criteria are not re-frozen after any target has been seen to compile or fail.
