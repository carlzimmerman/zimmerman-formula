# W2-B `covariant_gate` result — a scoped machine-checked obstruction in the recorded HFA1 class; the match remains inserted

2026-12-30. **Verdict: SCOPED OBSTRUCTION PROVED; MATCH INSERTED; NO COVARIANT COMPLETION.**
All nine Lean targets compile from source with only `propext`, `Classical.choice`,
`Quot.sound`, no holes, forbidden tokens absent, and all five deliberately false
twins refused in their own blocks. **No universal no-go outside the recorded class
and no full nonlinear stability are claimed.** Information only; adopts nothing;
moves no gate word. `kappa = 1/2`, `5.41`, and `L*` are FITTED; canonical
(`a0 = 9.3603e-11 m/s^2`) and alternative (`a0 = 1.1312e-10 m/s^2`) footings are
reported separately and never pooled. Cold dark energy is a field component, never
a particle. [Frozen page](FROZEN.md) written before the graded runs.

## Verdict first

Inside the **recorded HFA1 class** — one local vector field with one invariant
`F^2`, a local constitutive law `Q(s) = L_E(s)`, HFA1's algebraic helper
`eta`/potential `a0^2(sinh eta - eta)`, and the HFA1 T2 stress structure — Lean
certifies:

| | what is proved | Lean | verdict |
|---|---|---|---|
| **T1** | For any one-invariant constitutive law with `Q = L_E`, `Q' = L_EE`, the extraordinary cone speed squared is `c_extra^2 = L_F/(L_F - 4 L_FF s^2) = Q/(s Q')`. | `W2B.t1_cone` | **PROVED** |
| **T2** | `Equal Q a0` with `a0 > 0` and `Q` `C^3` forces `Q(0)=0`, `Q'(0)=1`, `Q''(0)=-2/a0`. | `W2B.t2_equal_coeffs` | **PROVED** |
| **T3** | Under the same hypotheses, `c^2 = Q/(s Q') = 1 + s/a0 + O(s^2)`; explicitly `(c^2-(1+s/a0))/s^2 -> 2/a0^2 - Q'''(0)/3`. | `W2B.t3_weak_expansion` | **PROVED** |
| **T4** | Hence `c^2 > 1` for all sufficiently small `s > 0`: the extraordinary cone is superluminal at weak field. | `W2B.t4_superluminal` | **PROVED** |
| **T5** | HFA1's `Qlaw(s) = a0 s/(a0+s)` gives `c^2 = 1 + s/a0` exactly. | `W2B.t5_Qlaw_cone` | **PROVED** |
| **T6** | At the law branch `eta = log(a0/(a0-D))` (equivalently `eta = log(1+s/a0)`, `D = Qlaw(s)`), `enh` is stationary and `d^2 enh/d eta^2 = -a0 D < 0`: a local maximum at fixed own pull. | `W2B.t6_curvature` | **PROVED** |
| **T7** | On the mirror `eta = log(a0/(a0+D))`, `d^2 enh/d eta^2 = +a0 D > 0` (detector has teeth). | `W2B.t7_mirror_curvature` | **PROVED** |
| **T8** | `Equal (fun s => k * Qlaw a0 s) a0` forces `k = 1`. | `W2B.t8_match` | **PROVED** |
| **T9** | `Qlaw` satisfies `Equal (Qlaw a0) a0`. | `W2B.t9_Qlaw_equal` | **PROVED** |

**Scoped dichotomy.** No member of this recorded class can have simultaneously
(i) the exact `Qlaw`/`Equal` law, (ii) a stable field-energy minimum at fixed own
pull, and (iii) a subluminal extraordinary cone. HFA1's actual `Qlaw` + helper
potential has (i) and fails both (ii) and (iii) with exact numbers: the cone is
superluminal (`1+s/a0`) and the law branch is a local energy maximum (`-a0 D`).

## What is NOT claimed (explicit boundaries)

- **No universal no-go.** The theorem is scoped to the hypotheses below. A field
  with a second invariant, derivative terms, a different stress structure, or a
  constraint/preferred-frame content is outside it; such a route is new physics,
  not an embedding of this class.
- **No covariant completion, and no fake one.** The only surviving route in the
  tree is the record's constraint push (`A_i = 0, A_0 = phi`, D04 §9), which
  removes the propagating vector degrees of freedom (`c_max = 1` vacuously) and is
  foliation-preserving, not Lorentz covariant. Calling it covariant is forbidden.
- **No full nonlinear stability**, global existence, black-hole, PPN, or
  gravitational-wave claim. `INCONCLUSIVE` stands for those questions.
- **No claim that the truncated law is the full record law**: `Qlaw` has no
  threshold `D0` and no `eps`; `Q_record(0) = a0 D0 != 0` (HFA1/D04). This lane
  inherits that gap and does not repair it.

## Match analysis: charge/mass = 1 is inserted, not derived

`k` is the fluid's charge/mass ratio relative to the HFA1 normalization. For the
weight `k * Qlaw a0`,

```
(s - k Qlaw a0 s)/s^2 = (a0(1-k) + s)/(s(a0+s)).
```

- At `k = 1` the ratio tends to `1/a0` (this is `Equal`; Lean T9 and SymPy).
- At `k != 1` the numerator tends to `a0(1-k) != 0` and the ratio diverges like
  `(1-k)/s`; no finite `Equal` target exists. Lean proves the exact conditional
  `Equal (k Qlaw a0) a0 -> k = 1` (T8); SymPy verifies
  `lim_{s->0+} s*(s-k Qlaw)/s^2 = 1-k` and the `k=2` divergence to `-oo`.
  HFA1's H10 is the same statement with an arbitrary target `a1`.

**Conclusion.** In this class the match is a normalization of the fluid charge at
`eta = 0`: push equals weight only at `k = 1`. Nothing in the action selects
`k = 1`; the potential's `a0^2` coefficient is chosen to match `Equal`'s quadratic
term, while the linear coefficient `Q'(0) = k` is put in by hand. This agrees with
WPW1's word NO REASON FOUND and HFA1's price THE MATCH STILL GOES IN. A derivation
would require a mechanism fixing the fluid's charge from the same action (e.g. a
geometric/topological unit charge or a consistency condition absent from the
record); none is in the tree.

## Exact class hypotheses

- One real local vector field, one invariant `F^2`; in the rest frame the field
  strength is `s > 0` (push), `F = -2 s^2`.
- Constitutive law `Q(s) = L_E(s)` with `Q' = L_EE`; vector-sector
  principal-symbol coefficients follow the chain rule
  `L_F = -Q/(4s)`, `L_FF = (sQ' - Q)/(16s^3)`.
- HFA1 T2 stress structure: energy `sQ - L`, with `L` pressed across the field;
  no second invariant, no derivative terms in the vector sector, no extra
  anisotropic stress.
- HFA1's helper `eta` is algebraic (no derivative term) with potential
  `a0^2(sinh eta - eta)`; energy at fixed own pull
  `enh a0 D eta = e^eta D^2/2 - a0^2(sinh eta - eta)`.
- Weak-field lemma: `Q` is `C^3` at `0+` (formalised as `ContDiff ℝ 3 Q`; a
  local `C^3` hypothesis near `0+` would suffice and the Lean statement is a
  global strong form), `a0 > 0`, and `Equal` holds in NCC1's exact form.

## Escapes (outside the proved class; no no-go here)

1. **Second invariant.** `F_{mu nu} tilde F^{mu nu}` or any magnetic-dependent
   second invariant changes the principal symbol; T1/T4 no longer determine the
   cone from one `L(E)`.
2. **Derivative terms.** `(grad eta)^2`, higher-derivative vector terms, or
   derivative couplings add principal-symbol/mode structure. HFA1 T7/D04 show an
   ordinary `(grad eta)^2` would have to be `< 4e-14` of an ordinary term to
   preserve the law, and D04's tachyonic band is super-horizon only.
3. **Constraint / preferred-frame field.** `A_i = 0, A_0 = phi` eliminates the
   time derivative and the extraordinary sector; `c_max = 1` vacuously. It is the
   record's push, not a Lorentz-covariant field, and it pays threshold/`eps`
   costs recorded in D04 §9.
4. **Different stress structure or field content.** The derivation uses energy
   `sQ - L` and `L` pressed across; extra stresses, non-minimal curvature/matter
   couplings, multi-field or non-Abelian content are outside.
5. **Non-smooth action.** NCC1 `odd_push`: a smooth action in `F^2` has odd `Q`
   and cannot satisfy `Equal`; the law needs `|field|^3` or a helper like HFA1's
   `eta`, which returns the prices above.

**R7 / foliation.** "Calm at rest" and the ceiling are slice statements of a
preferred foliation. A foliation-free covariant definition is not supplied by the
record; the constraint push is the only surviving home and it breaks covariance.
No claim is made that a future preferred-frame theory is excluded.

## Numbers with units (footings separate, never pooled)

`x = s/a0`, `D = a0 x/(1+x)`, `c_extra^2 = 1+x`, and
`d^2 enh/d eta^2 = -a0 D = -a0^2 x/(1+x)` on the law branch. The energy
curvature in Pa is `d^2 enh/d eta^2 /(4 pi G)` with `G = 6.67430e-11`.

| footing | x | c_extra^2 | c_extra/c | curvature (Pa) |
|---|---:|---:|---:|---:|
| canonical | 0.01 | 1.0100 | 1.0050 | −1.034291e−13 |
| canonical | 0.1 | 1.1000 | 1.0488 | −9.496668e−13 |
| canonical | 1 | 2.0000 | 1.4142 | −5.223167e−12 |
| canonical | 10 | 11.0000 | 3.3166 | −9.496668e−12 |
| canonical | 100 | 101.0000 | 10.0499 | −1.034291e−11 |
| alt | 0.01 | 1.0100 | 1.0050 | −1.510573e−13 |
| alt | 0.1 | 1.1000 | 1.0488 | −1.386981e−12 |
| alt | 1 | 2.0000 | 1.4142 | −7.628396e−12 |
| alt | 10 | 11.0000 | 3.3166 | −1.386981e−11 |
| alt | 100 | 101.0000 | 10.0499 | −1.510573e−11 |

The canonical/alt curvature values reproduce D04's table exactly; `x` carries no
`a0`, so `c_extra` is identical on both footings. The sign is negative on the
law branch and positive on the mirror (`+a0 D`), so the sign is not a convention.

## Negative results stated plainly

- The energy curvature on the law branch is **not** marginal or positive: it is
  `-a0 D`, `2.6x` the field's own energy density at `s = a0` and `200x` at
  `s = a0/100` (D04 numbers reproduced here at both footings).
- `Equal` does **not** permit `Q` to be odd/smooth-in-`F^2`: T2 forces
  `Q''(0) = -2/a0 != 0`, whereas NCC1's `odd_push` excludes smooth `F^2`
  actions. A `|field|^3` or helper insertion is required.
- The match is **not** a consequence of `Equal` alone: it is the *input* that
  makes `Equal`'s coefficient `1/a0` correspond to unit charge/mass.
- No escape route is supplied: the preferred-frame constraint push escapes the
  cone by decoupling, not by curing, and is not covariant.

## What would change the verdict

- A different invariant count or derivative term producing a subluminal
  extraordinary cone while keeping `Qlaw`/`Equal` and avoiding the HFA1 energy
  curvature sign would be **new physics outside this class**; the Lean theorems
  would not forbid it, and it would have to be certified separately with an
  action, stable minimum, subluminal cone, and match not inserted.
- A mechanism in the action that fixes the charge ratio `k = 1` (rather than
  imposing it at `eta = 0`) would dissolve the match obstruction; none is in the
  tree (WPW1 NO REASON FOUND).
- If a future covariant formulation removes the second invariant or derivative
  restrictions, the scoped statements here do not apply; that would be a new class,
  not a repair of HFA1.

## Reproduction and checks

- `python3 -I build.py > build.out 2>&1`: compiles `W2B_Statement.lean` and
  `W2B_Main.lean` from source into an empty folder; no holes; all ten
  theorem/axiom entries (nine targets plus `all`) depend only on `propext`,
  `Classical.choice`, `Quot.sound`; forbidden tokens absent; all five false twins
  fail in their own marked blocks with zero errors outside.
- `python3 -I w2b_checks.py > w2b_checks.out 2>&1`: 16 boolean checks true;
  generic `L(E)` identity, `Qlaw`, weak-field series, match limit, curvature
  signs, and both footings' numbers.
- Source files: `W2B_Statement.lean`, `W2B_Main.lean`, `W2B_Twins.lean`,
  `build.py`, `w2b_checks.py`; outputs `build.out`, `w2b_checks.out`,
  `results.json`; hashes in `results.json`.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
