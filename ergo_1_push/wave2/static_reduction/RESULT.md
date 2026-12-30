# W2A result — the full-record spherical static reduction: the familiar outer law is exact only above the threshold; below it the relation is linear; no calm solution below `g_N = -a0 D0`; the pointwise field is not the static field off spheres; the canonical footing carries `sqrt(Omega_Lambda)`

2026-12-30, lane W2A of ERGO1 wave 2. **Verdict: PASS for the frozen targets T1-T9, in
the exact scope below.** Information only; adopts nothing; moves no gate word. `kappa =
1/2`, `5.41`, `L*` are FITTED; canonical (`a0 = 9.3603e-11 m/s^2`) and alternative
(`a0 = 1.1312e-10 m/s^2`) footings are computed and reported separately, never pooled.
Cold dark energy is a field component, never a particle. No data are read. The record is
`closure_2026_12_24/FTC2_the_whole_theory/THE_WHOLE_THEORY.md` (sections 3-4). No
covariant, dynamical, stability or gate claim is made and the three failures on record
(satellites, Milky Way, cluster galaxies) stand untouched.

## 1. Verdict and exact scope

**PASS.** The full `max(D0, .)` relation with `D0` and `eps` reduces, in spherical
symmetry and for a regular radial flux, to the algebraic relation
`mu(g/a0) g = g_N`; and that relation is the familiar outer-branch Law
`g_N = g^2/(a0+g) - eps g` **iff** the threshold branch is not active:
`E >= Ec` (equivalently `g >= a0 Ec = 0.080030 a0`, or `g_N >= gNthr`). Below that the
record's relation is **linear** in `g`, the outer law is false with an exact positive
defect, and the record's `mu(x) = x/(1+x) - eps` is not the constitutive slope. A calm
static algebraic solution exists iff `g_N >= -a0 D0`; it is unique for `g_N > 0`, two-fold
for `-a0 D0 < g_N <= 0`, and absent below. The pointwise algebraic field is **not** the
static equation for a non-spherical source: an exact vortex field meets `mu(|g|/a0) g =
g_N` and is divergence-free but has nonzero curl, so it is not `g = -grad Phi`. No
pointwise variational principle for discs is claimed. The footing identity
`a0_canonical = sqrt(Omega_Lambda) c H0 / Z` is proved under the flat-Friedmann premise;
the alternative footing is `a0 = c H0 / Z`.

Everything below is either proved in Lean (`W2A_Algebra`, `W2A_Spherical`,
`W2A_Footing`; axioms in `W2A_All`) or recomputed in `static_reduction_numbers.py`
(exact rationals and floats). `FROZEN.md` holds the statements that were frozen.

## 2. The full-record branch structure (T1-T5)

Record: `D = g_c/a0`, `g = a0 E`, `g = g_N + g_c`, and

    E = 0                              for D < D0
    D = max(D0, E/(1+E)) + eps E       above threshold,  D0 = 0.0741, eps = 0.003.

Define `Ec = D0/(1-D0)`, `Dthr = D0 + eps Ec`, `gNthr = a0 D0 (D0-eps)/(1-D0)`. All
identities below are exact for `a0 > 0`, `0 < eps < D0 < 1` (the record's numbers
satisfy this), with no `D0 = 0` or `eps = 0` limit taken.

* **Outer-branch identity (T1).** `a0 (E - (E/(1+E) + eps E)) = (a0 E)^2/(a0 + a0 E) -
  eps (a0 E)` for every `E >= 0`. With `g = a0 E` this is
  `g_N = g^2/(a0+g) - eps g` (`outer_identity`).
* **Outer law iff (T2).** For a `Static` solution with `D >= D0`:
  `g_N = g^2/(a0+g) - eps g  <=>  E >= Ec  <=>  D >= Dthr  <=>  g_N >= gNthr`
  (`outerLaw_iff`, `outerLaw_iff_gNthr`). At equality the outer law holds; it is wrong
  everywhere strictly below, and nowhere above.
* **Threshold branch is linear (T3).** For `D0 <= D <= Dthr`: `E = (D - D0)/eps`,
  `D = D0 + eps E`, and `g_N = a0 ((1-eps) E - D0)`. The outer formula is false below
  `Dthr`, and its exact defect is
  `(a0 E)^2/(a0 + a0 E) - eps (a0 E) - g_N = a0 (D0 - E/(1+E)) > 0`
  (`transition_E`, `transition_form`, `outerLaw_false_below`, `outer_defect`,
  `outer_defect_pos`).
* **Strict monotonicity and unique inverse (T4).** `E |-> Gfun E = a0 (E - rhs E)` is
  strictly increasing on `[0, oo)`, with `Gfun 0 = -a0 D0` and `Gfun Ec = gNthr`; for
  every `g_N >= -a0 D0` there is exactly one `E >= 0` with `Gfun E = g_N`; `Eactive` gives
  it in closed form (`Gfun_strictMonoOn`, `active_unique`, `active_exists_unique`,
  `Eactive_spec`, `active_is_static`).
* **Branch classification (T5).** For `0 < g_N` the `Static` solution is unique;
  `E < Ec <=> g_N < gNthr`, `E = Ec <=> g_N = gNthr`, `Ec < E <=> gNthr < g_N`
  (`branch_summary`). For `0 < E`: `D >= D0`, `D = rhs E`, `g_N = Gfun E`
  (`static_pos_E`). For `E = 0`: `0 <= D <= D0`, `g_N = -a0 D` (`static_E_zero`). A
  `Static` solution exists iff `g_N >= -a0 D0` (`static_exists_iff`); none exists for
  `g_N < -a0 D0` (`static_no_below`); for `-a0 D0 < g_N <= 0` there are two distinct
  solutions, the active one with `E > 0` and the dead one `(D, E) = (-g_N/a0, 0)`
  (`dead_branch`, `static_two_of_neg`). For `g_N > 0` the solution is unique
  (`static_unique_pos`).

### Branch table (the record's numbers; `a0` units)

| `g_N/a0` | branch | `g/a0` actual | `g/a0` outer-branch root | outer-law error in `g_N` |
|---:|---|---:|---:|---:|
| 0.001 | threshold | 0.075326 | 0.033740 | +405% |
| 0.003 | threshold | 0.077332 | 0.057946 | +77% |
| 0.005 | threshold | 0.079338 | 0.074943 | +11.9% |
| 0.00569015 (= `gNthr`) | boundary | 0.080030 | 0.080030 | 0 |
| 0.006 | outer | 0.082221 | 0.082221 | 0 |
| 0.02 | outer | 0.153637 | 0.153637 | 0 |
| 0.1 | outer | 0.372543 | 0.372543 | 0 |
| 1.0 | outer | 1.623735 | 1.623735 | 0 |
| 10.0 | outer | 10.949160 | 10.949160 | 0 |

(The "outer-law error" column evaluates `g^2/(a0+g) - eps g` at the **true** `g` from the
full relation and compares it with `g_N`; residual of the full relation is `<= 2.8e-17`.)
At `g_N = 0` on the active (threshold) branch, `E = D0/(1-eps) = 0.074323` and
`g = 0.074323 a0`; the dead branch `(D, E) = (0, 0)` is the second solution. So "`E = 0`
below `D0`" does **not** mean `g_N = 0`, and the record's static law has a floor
`g >= 0` (dead branch) / `g ~ 0.0743 a0` (active branch), not a deep-MOND approach to
`g = 0`.

## 3. Where the calm static algebraic prescription is valid — and where it is not

**Valid.** Spherical symmetry with a regular radial flux: if
`r |-> r^2 (mu(g(r)/a0) g(r) - g_N(r))` is continuous on `[0, R]` for each `R > 0`,
vanishes at the origin (no point flux), is differentiable on `(0, oo)` with zero
derivative there, then `mu(g(r)/a0) g(r) = g_N(r)` for every `r > 0`
(`spherical_reduction`), and the outer-branch law follows wherever `g >= 0`
(`outerLaw_of_spherical`). This is the exact content of "the nonlocal equation reduces to
the algebraic relation in spherical symmetry": the radial field equation is the
statement that the enclosed-flux difference is constant, and regularity at the centre
sets that constant to zero.

Within that spherical reduction:

* **Outer branch (exact Law):** `g_N >= gNthr = 0.00569015 a0` (today's numbers), i.e.
  `g >= a0 Ec = 0.0800302 a0`. Here `g` is the unique root of
  `g_N = g^2/(a0+g) - eps g`, and the algebraic rotation-curve prescription is the static
  equation. With `eps = 0` it is the familiar `g^2/(a0+g)` law.
* **Threshold branch (linear, no MOND law):** `0 < g_N < gNthr`, where
  `E = (g_N + a0 D0)/(a0 (1-eps))`, `g = (g_N + a0 D0)/(1-eps)`, `D = D0 + eps E`. The
  outer-branch law is invalid here (the defect is positive and grows to `a0 D0` at
  `g_N -> 0+`). A rotation-curve analysis that applies `g^2/(a0+g) - eps g` below
  `gNthr` is wrong: at `g_N = 0.003 a0` it would infer `g = 0.0579 a0` instead of
  `0.0773 a0` and `g_N` off by +77%.
* **`g_N = 0`:** two solutions `(D,E) = (D0/(1-eps), D0/(1-eps))` (active) and `(0,0)`
  (dead); neither has `g = 0` on the active branch.
* **`-a0 D0 < g_N < 0`:** two solutions, active (threshold, `E > 0`) and dead
  `(D,E) = (-g_N/a0, 0)`; **`g_N = -a0 D0`:** one (`E = 0`, `D = D0`);
  **`g_N < -a0 D0`:** no calm static algebraic solution.
* **`mu`-form.** `mu(g/a0) g = g^2/(a0+g) - eps g` for `g >= 0` (`mu_flux_eq`). On the
  threshold branch the constitutive slope in the `mu` language is
  `mu_eff(x) = 1 - eps - D0/x` (`x = g/a0`), which equals the record's
  `mu(x) = x/(1+x) - eps` only at `x = Ec` (numerically, at `x = 0.04`:
  `mu_eff = -0.856` vs `mu = 0.0355`). Hence the record's general-body equation
  `div[mu(g/a0) g] = -4 pi G rho_ordinary` with `mu(x) = x/(1+x) - eps` is the
  **outer-branch** equation only; it does not represent the threshold branch.
* **Non-spherical sources:** invalid pointwise; see section 4. No pointwise free energy or
  pointwise variational principle for discs is proved or claimed; `W(|P|)` is a local
  piece and the AQUAL static equation is nonlocal. The only variational statement in this
  lane is the spherical flux reduction above.

**Consistency with LCC23.** The threshold found here, `g = a0 Ec = a0 D0/(1-D0) = 0.080030 a0`, is the same lower end at which `closure_2026_12_28/LCC23_an_exact_halo_around_a_mass` proves its exact halo law `g^2/(a0+g) - eps g = G M/A^2` (their `a0 D0/(1-D0) = 0.08 a0`). The two lanes agree on the branch boundary; this lane is self-contained and does not edit or import LCC23's files (its build compiles only the five `W2A_*` files against Mathlib).

## 4. The non-spherical boundary (T8)

On `R^2 \ {0}` let `s = sqrt(x^2 + y^2)`, `g_N = (-y, x)/s`, `g = 2 g_N`. Then
`|g_N| = 1`, `|g| = 2`, `div g_N = 0`, and with `a0 = 994/503`, `eps = 3/1000`
(the record's `eps`) one has `mu(|g|/a0) = 1/2`, so `mu(|g|/a0) g = g_N` **exactly**
(`vortex_norm`, `vortex_mu`). The field is divergence-free at `(3,4)`
(`vortex_div`) and has curl `d_x g_2 - d_y g_1 = 2/5 != 0` at `(3,4)`
(`vortex_curl`, `vortex_not_curl_free`).

So the pointwise algebraic field satisfies the record's divergence equation identically
(`mu g = g_N` implies `div[mu g] = div g_N = -4 pi G rho`), yet is not a gradient field,
hence not the static AQUAL field `g = -grad Phi`. The divergence equation alone does not
select the algebraic field; the curl-free condition does, and it fails off spheres. This
is the precise sense in which "the pointwise algebraic minimiser is not the static
equation for a disc": it is neither the curl-free field nor the solution of the
nonlocal AQUAL equation. (We also do not claim that it solves the AQUAL equation in
vacuum: it is not even a gradient.)

## 5. The footing identity (T9)

With `Z = 2 sqrt(8 pi/3) = 4 sqrt(2 pi/3) = sqrt(32 pi/3) = 5.788810036466141`:

* **Canonical footing** (`rho = rho_Lambda = Omega_Lambda rho_crit`, flat Friedmann
  `rho_crit = 3 H^2/(8 pi G)`, `a0 = (1/2) c sqrt(G rho)`):
  `a0_canonical = sqrt(Omega_Lambda) c H / Z` (`a0_canonical`).
* **Alternative footing** (`rho = rho_crit`): `a0_alt = c H / Z` (`a0_alternative`).
* **Ratio:** `a0_can = sqrt(Omega_Lambda) a0_alt` (`footing_ratio`); with the quoted
  footings `(a0_can/a0_alt)^2 = 0.6847006553`, `sqrt = 0.8274664074`.
* **In `Lambda` form:** with `rho_Lambda = Lambda/(8 pi G)`,
  `a0^2 = c^2 Lambda/(32 pi)` (`a0_canonical_Lambda`).
* **Numbers:** `c H0/Z = 1.1312035414e-10 m/s^2`; `sqrt(Omega_Lambda) c H0/Z =
  9.3603293e-11 m/s^2`; the quoted alt and canonical footings are reproduced to
  `3.1e-6` relative (4-5 significant digits, rounding only). The canonical factor is
  `sqrt(Omega_Lambda)`, not 1.

This is an algebraic identity conditional on the flat-Friedmann premise and on the
definitions of `rho_crit`, `rho_Lambda`, `Z`; it does not derive `kappa = 1/2`,
`Omega_Lambda` or `H0`. The two footings stay separate in every number above.

## 6. Numbers (record values; both footings, never pooled)

`D0 = 0.0741`, `eps = 0.003`, `H0 = 67.4 km/s/Mpc`.

| quantity | canonical | alternative |
|---|---:|---:|
| `a0` (input, m/s^2) | 9.3603e-11 | 1.1312e-10 |
| `Ec = D0/(1-D0)` | 0.0800302408467437 | same |
| `Dthr = D0 + eps Ec` | 0.07434009072254023 | same |
| `gNthr/a0 = D0(D0-eps)/(1-D0)` | 0.005690150124203478 | same |
| `gNthr` (m/s^2) | 5.326151220758182e-13 | 6.436697820498975e-13 |
| `a0 Ec` (m/s^2) | 7.491070633977751e-12 | 9.053020844583648e-12 |
| `a0 D0/(1-eps)` at `g_N=0` (m/s^2) | 6.956852858575727e-12 | 8.407414242728184e-12 |
| `v^4/(G M a0)` at `g_N = a0`, `eps=0` | 2.618033988750 | same |
| `v^4/(G M a0)` at `g_N = a0`, `eps=0.003` | 2.636515932698 | same |

The `eps` term shifts `v^4/(G M a0)` at `g_N = a0` by `+0.705947441%` (this reproduces
the wave-1 number `0.705947%`). `1/(D0 - eps) = 14.064697609` is arithmetic only and is
not a result.

## 7. Negative results preserved

1. **Outer law is not the full relation.** It holds iff `E >= Ec` (`D >= Dthr`,
   `g_N >= gNthr`). Below threshold it is false with exact defect
   `a0(D0 - E/(1+E)) > 0` (`outerLaw_false_below`, `outer_defect`, `outer_defect_pos`).
2. **No calm static solution below `g_N = -a0 D0`** (`static_no_below`,
   `static_exists_iff`). Two solutions exist for `-a0 D0 < g_N <= 0`
   (`static_two_of_neg`, `dead_branch`).
3. **`E = 0` does not mean `g_N = 0`.** Active branch at `g_N = 0` has
   `E = D0/(1-eps) = 0.074323`, `g = 0.074323 a0` (`Gfun_zero` +
   `static_two_of_neg`; numeric check).
4. **The record's `mu`-form PDE is the outer branch only.** On the threshold branch the
   constitutive slope is `1 - eps - D0/x`, equal to `x/(1+x) - eps` only at `x = Ec`.
5. **The pointwise algebraic field is not the static field for a disc / non-spherical
   source**: exact vortex counterexample, `mu(|g|/a0) g = g_N`, `div = 0`, `curl = 2/5 !=
   0` (T8).
6. **No pointwise variational principle for discs** is claimed. The record's `W(|P|)` is a
   local piece; the static equation for a general body is the nonlocal AQUAL equation.
7. **The `eps = 0` plateau at `D = D0`** ("any `E` from 0 to the value just above") is
   not the `eps > 0` relation: for `eps > 0` the relation at `D = D0` forces `E = 0`.
8. **The footing identity does not derive `kappa = 1/2`** or `Omega_Lambda`; the canonical
   footing needs `sqrt(Omega_Lambda)`, the alternative does not.
9. The record's own failures (satellites, Milky Way, cluster galaxies) are untouched;
   `Lambda = 0` and the calm static arithmetic are not a galaxy model.

## 8. Checks run

* **Lean build from source** (`build.py`): Lean `v4.34.0-rc2`, pinned Mathlib; all five
  files compile in a fresh temporary directory with exit 0 and no `sorry`/forbidden token;
  `W2A_MUTATE` is required to fail. Captured output: `build.out`.
* **Axioms:** `W2A_All` prints axioms for **34/34** frozen targets, every one a subset of
  `{propext, Classical.choice, Quot.sound}`; `lean_build.json` records the names.
* **False twins:** 12 `theorem bad_*` blocks in `W2A_MUTATE.lean`; all 12 are refused with
  a type-mismatch error inside their own block (coverage map in `lean_build.json`).
* **Numerics without Lean** (`static_reduction_numbers.py`, `static_reduction_numbers.out`,
  `static_reduction_numbers.json`): exact rational identities (outer identity, defect
  identity, threshold algebra, vortex), branch table residual `<= 2.8e-17`, `Gfun` minimum
  over a grid `= -0.0741`, footing consistency to `3.1e-6` relative, `mu` comparison
  (equal at threshold only). All 11 checks pass.
* **Source hashes** are in `lean_build.json` (per Lean file) and `results.json`.

## 9. What would change the verdict

* A proof that the pointwise algebraic field solves the static AQUAL equation for a
  non-spherical source would contradict the exact curl computation in T8; we would
  retract T8 and re-derive.
* A derivation of `D0`, `eps`, `kappa = 1/2` or `Omega_Lambda` from the action would not
  change the branch algebra but would remove the "input" status of those parameters.
* A negative `eps` or `eps >= D0(2-D0)` would leave the monotonicity condition
  (`Gfun_strictMonoOn`) and the branch table; it would be a different theory.
* Any disc/source whose static exact solution is shown to be the pointwise algebraic field
  (e.g. explicit disc field with zero curl) would move the non-spherical boundary; none
  is known or claimed here.
* A change in the record's constitutive relation (not `max(D0, E/(1+E)) + eps E`) is a
  new theory, not a correction inside this lane.

## 10. Files and reproduction

Lane folder `ergo_1_push/wave2/static_reduction/`:

* `FROZEN.md` — frozen question, premises, targets T1-T9, kill conditions.
* `W2A_Algebra.lean` — definitions, branch algebra, existence/uniqueness.
* `W2A_Spherical.lean` — spherical reduction, `mu` flux, vortex counterexample.
* `W2A_Footing.lean` — `Z`, canonical/alternative footing identity.
* `W2A_All.lean` — imports and `#print axioms` for the 34 targets.
* `W2A_MUTATE.lean` — 12 false twins (must fail).
* `build.py`, `build.out`, `lean_build.json` — from-source build, axioms, mutation audit.
* `static_reduction_numbers.py`, `.out`, `.json` — numbers and exact checks.
* `results.json` — machine-readable verdicts and numbers; this file.

Reproduce: `python3 static_reduction_numbers.py`; `python3 build.py`.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
