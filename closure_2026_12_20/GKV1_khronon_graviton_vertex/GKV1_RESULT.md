# GKV1 — result: the graviton vertex of the khronon + P action, and the decays it rates

**WORD: GKV1-ROUTES-DISAGREE (K1 FAIL).** The two routes agree with each other: K2's twelve candidate ratios lie
between 0.99999 and 1.0005. What fails is the charter's soft-limit target.

Both routes give the soft-graviton coupling ε_ij k^i v^j ω, the momentum density times the group velocity, to 10
digits at all 18 points. The target frozen in the charter was ε_ij v^i v^j ω². At the candidate these differ by
(η/γ_L)² = 0.9801, against a 1 % band.

Every graded rate is negligible:
- largest Γ/ω on the 337 one-graviton cells: 1.2e-16;
- largest on the 180 two-graviton cells: 1.5e-85;
- threshold: 1e-3.

So the graviton channels do not threaten SPC1's superluminal branch on EFT y = 0, and the two cells GDK1 left open
are now rated:

1. the route disagreement;
2. the two-graviton channels.

Information only. GDK1's word stays as frozen. Frozen v3s κ = 1/2 is FITTED. Footings are never pooled.

## Record

- Charter `FROZEN_CRITERIA.md` (7679bb9bcd).
- Addendum A1 (004cff96a3), committed alone before any script.
- `gkv1_vertex.py` (f7db54b0e1, committed before its run).
- `gkv1_rates.py` and the Lean files (d986b41233), committed before the graded runs.
- Outputs:
  - `gkv1_vertex.out`, `gkv1_vertex.pkl`;
  - `gkv1_rates.out`, `gkv1_results.json`;
  - `gkv1_rates_MUTATE_M{1,2,3}.out`, `gkv1_results_MUTATE_M{1,2,3}.json`.
- Runtime: vertex 36 CPU-s. Rates: 236 s wall, 1 803 CPU-s including workers, against a budget of 12 CPU-hours.

## The vertex

- **Field content.** C5's covariant docstring action was expanded (GDK1 A2's rules) with a general six-component
  graviton field H_ij. The run gave 399 cubic monomials with one graviton (the stress-tensor vertex, every frame term
  included) and 378 with two.
- **K0v PASS.** With H restricted to TT along z, the quadratic part equals C5's Mloc at the flat values, all 100
  entries.
- **K0b PASS.** The new vertex, with the graviton along three off-axis directions, reproduces GDK1's route C vertex
  (graviton along z) to 2.4e-128 relative, on Σ|M|² at 6 kinematic points.
  - This confirms, as A1 stated in advance, that for a z-graviton the two are the same object computed by different
    code.
  - GDK1's G3 failure therefore came from Moore–Nelson's minimal vertex V = ½[F′(k²) + F′(k′²)] away from the soft
    limit. It was not a defect of route C.

## Controls

| id | value | pass |
|---|---|---|
| K0a | U′ engine with the minimal vertex: 0.99840 of Moore–Nelson eq. (6) at n−1 = 1e-3 | yes |
| K0v | quadratic part = C5 Mloc, 100 / 100 entries | yes |
| K0b | Σ|M|² off-axis U′ vs z-axis GDK1 route C: max relative difference 2.4e-128 | yes |
| K0c | max k̂_iε_ij 3.3e-105, max ε_ii 2.3e-131, max Krein deviation 3.5e-131 | yes |

## Checks

### K1 FAIL: Weinberg's soft limit, as frozen

R = Σ|M|² / (4 ω⁴ v_g⁴ sin⁴θ), at the candidate, kL★ = 1e3, 1e4 and 1e5, and q/k = 1e-6, 1e-8 and 1e-10:

| channel | R_U′ | R_C |
|---|---|---|
| S → S+T, kL★ = 1e3 | 0.980132 | 0.980132 |
| S → S+T, kL★ = 1e4 and 1e5 | 0.9801 | 0.9801 |
| V → V+T, all k | 0.9801 | 0.9801 |

The value does not depend on q, so the soft limit is reached. Against the other textbook form,
4 ω² k² v_g² sin⁴θ (that is ε_ij k^i v^j ω, momentum density times group velocity), **R_kv = 1.0000000000 at all 18
points, for both routes.** This comparison is information only; the grade uses the frozen target.

The same form is Moore–Nelson's minimal vertex: ω v_g = F′ k, so their 4k⁴F′² sin⁴θ is identical to it. The khronon +
P action therefore obeys a universal soft theorem, but it is the k^i v^j one.

The charter's ω v^i v^j form differs from it by (k / (ω v_g))², which is (η/γ_L)² = 0.9801 at high k on the candidate.
The charter's wording took the two forms as interchangeable, which is true only for a Lorentz-invariant dispersion.
The target was not changed after the smoke run showed this.

### K2 PASS: route agreement, Γ_U′ / Γ_C at the candidate

| channel | kL★ = 1e3 | 1e4 | 1e5 |
|---|---|---|---|
| S → S+T | 1.0 | 1.0 | 1.0 |
| V → V+T | 1.00047 | 1.00012 | 1.00001 |
| S → V+T | 0.999992 | 1.0 | 1.0 |
| V → S+T | 1.0 | 1.0 | 1.0 |

The V → V+T residue comes from quadrature (maxdegree 4) and shrinks with k. At η = 0.5 (information) the ratios are
0.9966–1.00001.

### K3 PASS: two-graviton channels (route C′, τ² vertex)

- 180 cells, none with Γ/ω ≥ 1e-3, no errors.
- Largest Γ/ω per channel:

| channel | largest Γ/ω | where |
|---|---|---|
| S → T+T | 1.7e-104 | η = 0.1 γ_L, kL★ = 1.35e29 |
| V → T+T | 0 at every graded cell | open kinematically |
| T → S+T (the graviton's own decay into a slow scalar) | 1.5e-85 | candidate, kL★ = 7.6e19, the top of its open range |

- At the candidate, T → S+T grows as Γ/ω ≈ 2e-105 kL★. At the pulsar scale (kL★ ≈ 3.5e6) it is ~7e-99.

### K4 PASS: U′ re-grade on EFT y = 0

- 337 cells, none with Γ/ω ≥ 1e-3, no errors.
- Largest Γ/ω per channel:

| channel | largest Γ/ω |
|---|---|
| V → V+T | 1.2e-16 (η = 0.1 γ_L, k_L(1e20 eV)) |
| S → S+T | 3.8e-17 |
| S → V+T | 3.3e-18 |
| V → S+T | 2.5e-18 |
| T → S+S | ≤ 2.5e-104 |
| T → S+V | ≤ 9.1e-104 |

- The dps 160 repeat at the top point of each channel changed the rate by ≤ 4e-130 (relative).
- **Not covered:** the surrogate (y ≠ 0) and z = 3 cells are NOT EVALUABLE for U′ (A1 §6). The surrogate has no
  action, and LVUV1's cubic UV operators are not written anywhere in the record. GDK1's route U grades of those cells
  were at most 3.5e-17 and 1.2e-27, and stand as information.

## Mutations

| id | change | registered bite | outcome |
|---|---|---|---|
| M1 | mode-leg lapse and shift monomials dropped from U′ (399 → 186) | R_U′ outside [0.5, 2] at q/k = 1e-8 | **did not bite**: R_U′ = 0.9801–0.98014. K0b did fail (0.0091), so the mutation changed the vertex. |
| M2 | M_pl → 1 TeV | K4 fails | **bit**: 20 of 30 top cells ≥ 1e-3, worst 1.8e16; exit 1 |
| M3 | longitudinal ε for one graviton leg | K0c fails | **bit**: max k̂_iε_ij 0.94, ε_ii 1.0; exit 1 |

M1 did not bite because the soft coupling is set by the mode's energy and momentum flow, and the lapse and shift
monomials do not contribute to it at leading order in q. The charter expected them to carry the frame correction to
the soft factor, and they do not. The bite was not redefined.

## Lean

`KhrononVertex.lean`, namespace GKV1, builds with exit 0 and uses only the standard axioms. It proves four theorems:
- band_symm
- band_chain
- rotated_transverse
- rate_bound

The false twin `KhrononVertex_MUTATE.lean` fails with exactly 3 errors and exit 1.

## Disclosures

1. **The K1 failure was known before the graded run.** A scratch smoke run on thin grids (two η, two points per
   channel, not graded) showed R = 0.9801 for both routes before the graded run.
   - The frozen target was kept.
   - A1 §5's information quantity, written as "(v_g/v_ph)²", was misstated: the right conversion factor is
     (k / (ω v_g))². The script reports the A1 quantity as written and adds R_kv. Both are information only.
2. **Same object, different code.** For a z-graviton the U′ vertex and GDK1's route C vertex are the same
   mathematical object computed by different code, as A1 stated before any number. K2 is therefore an implementation
   test. K1 is the physics test.
3. **Open ranges.** The low end of an open range can differ from GDK1's G1 table, because the scan variable differs.
   For example, V → S+T at the candidate starts at kL★ = 2.4 here and 0.0427 in GDK1. Rates there are ~1e-100.
4. **Crossing channels.** T → S+S and T → S+V use GDK1's crossing assembly with Σ|M′|²/4 in place of the minimal
   vertex (A1 §3), with no identical-particle factor. This assembly and the golden-rule one have not been reconciled.
   The rates are ≤ 1e-103 either way.

## Reading

**What holds.** The graviton vertex of the khronon + P action is now computed two ways in agreement, and graviton
emission by the superluminal modes is negligible on every graded EFT cell:
- at most 1.2e-16 per oscillation up to 1e20 eV;
- the graviton's own decay into a slow scalar at most 1.5e-85.

**Why GDK1 failed G3.** Moore–Nelson's minimal vertex is exact in the soft limit, but it misses the hard part of the
khronon vertex by factors of up to 3.6.

**What remains.**
- **The word.** It is ROUTES-DISAGREE only because the charter's soft target used the Lorentz form ω v v instead of
  the k v form that both routes, and Moore–Nelson, obey.
- **The grids.** The surrogate and z = 3 grids are not covered by the derived vertex.

Nothing here touches the subluminal CONE1 window or SPC1's Cherenkov closure.
