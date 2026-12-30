# W2-B `covariant_gate` — frozen before any graded result

2026-12-30. Lane: `ergo_1_push/wave2/covariant_gate/`. Writes only here; everything
else read-only. `kappa = 1/2`, `5.41`, and `L*` FITTED. Canonical (`a0 = 9.3603e-11
m/s^2`) and alternative (`a0 = 1.1312e-10 m/s^2`) footings are always reported
separately, never pooled. Cold dark energy is a field component, never a particle.

## Question

For the **recorded HFA1 class** — one local vector field with one invariant `F^2`, a
local constitutive law `Q(s)` at rest with `Q = L_E`, the HFA1 helper potential
`a0^2 (sinh eta - eta)`, and NCC1/HFA1's stress structure (energy `sQ - L`, `L`
pressed across the field) — what can be proved, exactly, about:

1. the extraordinary-cone speed squared `c_extra^2 = Q/(s Q')`;
2. the weak-field consequence of NCC1's `Equal` (`Q(s) = s - s^2/a0 + o(s^2)`);
3. HFA1's `Qlaw(s) = a0 s/(a0 + s)` giving `c_extra^2 = 1 + s/a0`;
4. the sign of the field-energy curvature on the law branch at fixed own pull;
5. whether the match `charge/mass = 1` follows from the class or is inserted;
6. the exact escape hypotheses (second invariant, derivative terms, constraint
   field, different stress structure) outside which no claim is made.

## Premises (verified, not scripture)

- `closure_2026_12_28/HFA1_a_smooth_action_with_a_helper_field/`: action, `Qlaw`,
  `Equal` (H4), `H8`, `H10`; prices NOT HELD BY ENERGY, OUTRUNS LIGHT, MATCH STILL
  GOES IN, NO ORDINARY DERIVATIVE TERM.
- `hy_41_flash_push/waves/w1_d04/RESULT.md`: N1 and the principal-symbol
  derivation; class scope limit in §11.
- `closure_2026_12_25/NCC1_what_the_law_of_galaxies_takes/RESULT.md`: `Equal`,
  `law_iff_equal`, `odd_push`, `Qlaw`.
- `closure_2026_12_26/WPW1_why_the_push_matches_the_weight/RESULT.md`: NO REASON
  FOUND for the match.
- `ergo_1_push/redteam_physics/RESULT.md`: R1/R7 scope and the prohibition on a
  universal no-go outside the recorded class.
- `ergo_1_push/wave2/BRIEF.md`: lane definition, deliverables, kill conditions.

## Exact class hypotheses to be used in Lean

For `cone_identity` and `weak_field_*`:

- `L : ℝ → ℝ` (or `Q : ℝ → ℝ`) is the single-invariant constitutive Lagrangian;
  `s > 0` is the field strength (electric frame; `F = -2 s^2`).
- `Q = L_E = deriv L s` and `Q' = L_EE = deriv (deriv L) s`; for the weak-field
  theorem `Q` is `C^3` near `0+` (formalised as `ContDiff ℝ 3 Q`), and `Equal Q
  a0` holds with `a0 > 0`.
- The vector-sector principal-symbol coefficients use the chain rule
  `L_F = -Q/(4s)`, `L_FF = (s Q' - Q)/(16 s^3)` and the stress structure of HFA1 T2.
- For the energy curvature: HFA1's `enh a0 D eta = e^eta D^2/2 - a0^2(sinh eta -
  eta)` at fixed own pull `D`, evaluated at the law answer of the helper
  `eta = log(a0/(a0 - D))` (equivalently `eta = log(1 + s/a0)` with `D = Qlaw
  a0 s`), `0 < D < a0`.
- For the match: the fluid's weight is `k * Qlaw a0`, with `k` the charge/mass
  ratio relative to the HFA1 normalization; `Equal` with target `a0` is required.

Escapes are explicitly outside the class and will NOT be claimed as no-go:
second invariant (e.g. `F ∧ F` or magnetic-dependent terms), derivative terms
(including `(grad eta)^2`), a constraint/preferred-frame field (`A_i = 0, A_0 =
phi`), and a different stress structure or field content. A preferred-frame
constraint push is not a Lorentz-covariant completion.

## Method

1. Write Lean targets (`W2B_Statement.lean`) and proofs (`W2B_Main.lean`) under
   `Mathlib`, using only `propext`, `Classical.choice`, `Quot.sound`.
2. Compile from source into an empty folder with `build.py`; capture every
   theorem's axioms; reject forbidden tokens.
3. Compile `W2B_Twins.lean` (deliberately false twins) and require every twin to
   fail inside its own marked block and no other block.
4. Run `w2b_checks.py` (SymPy/numeric) for the generic `L(E)` chain-rule identity,
   Qlaw values on both footings, the divergent `k != 1` match limit, and numeric
   curvature/cone tables. Capture stdout to `w2b_checks.out`.
5. Write `results.json` with verdicts, hypotheses, escapes, numbers, hashes.
6. Write `RESULT.md` verdict-first, with scope, negative results, and what would
   change the verdict.

## Kill conditions

- Any Lean target not compiled from source with `sorry`/extra axioms -> lane fails.
- Any false twin not refused in its own block -> the checker has no teeth -> lane fails.
- Claiming a covariant completion without an action, stable energy minimum,
  subluminal cone, and match not inserted -> lane fails.
- Claiming a universal no-go outside the recorded class, or claiming full nonlinear
  stability, or pooling footings -> lane fails.
- If the match is presented as derived when every route shows it is an input -> lane fails.
- If the exact scope hypotheses (second invariant, derivative terms, constraint
  field, different stress structure) are not listed -> lane fails.

## Expected failure modes / prior expectations

- The Lean analysis targets (cone identity, Qlaw value, curvature value, match
  limit, weak-field expansion) are expected to be provable; the risk is only
  formalisation friction at `𝓝[>] 0` and derivative order.
- The energy curvature on the law branch is expected to be `-a0 D < 0` exactly;
  if it came out nonnegative the HFA1/D04 record would be contradicted and the lane
  would report that contradiction rather than repair it.
- `Equal` at weak field is expected to force `c_extra^2 = 1 + s/a0 + o(s) > 1`
  (and with `C^3`, `O(s^2)`), so no member of this class can have both a
  subluminal extraordinary cone and the exact `Qlaw`/`Equal` law.
- The match is expected to be an input: the charge ratio `k` fixes the linear
  coefficient `Q'(0) = k`; `Equal` forces `k = 1`, but no mechanism in the class
  forces `Equal`'s coefficient, consistent with WPW1 NO REASON FOUND and HFA1 H10.
- No claim of a universal no-go, no claim of full nonlinear stability, no
  covariant completion. The only surviving route in the tree is the record's
  preferred-frame constraint push, which escapes the cone/no-go scheme by removing
  the propagating degrees of freedom, not by curing them.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
