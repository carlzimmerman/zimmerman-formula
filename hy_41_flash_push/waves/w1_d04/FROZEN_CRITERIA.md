# D04 frozen criteria — HFA1's smooth helper field `eta` on the even clock (OWH13/LCC11)

2026-12-30, written **before** any graded number of this lane. Committed to the folder alone.
**Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings
canonical / alt computed separately and never pooled; cold dark energy is a gravitating field
component, never a particle. No data were read.**

**Not blind.** The algebra below was done by hand before this page was written, and
`hy_41_flash_push/scripts/door03_hfa1_even_clock.py` (`SMOKE PASS`) already reproduces HFA1's
three prices. This lane's question is not "does HFA1 hold" but "does the even clock change
anything HFA1 priced". That question has an obvious-looking answer; the whole point of the page
is to make the answer exact, and to give the detector teeth (a negative control that fires if a
clock-shaped cure were possible). Expected values are recorded in §7 so that a surprise is
visible as a surprise.

---

## 1. The two actions, and the object actually tested

**HFA1's action** (`closure_2026_12_28/HFA1_a_smooth_action_with_a_helper_field`, c = 1,
signs − + + +):

    S_HFA1 = ∫ sqrt(-g) [ R/(16 pi G) - e^(-eta) F_mn F^mn/(16 pi G)
                          + a0^2 (sinh eta - eta)/(4 pi G) ] + fluid + ordinary matter

`F` starts on the cold fluid only (one unit of charge per unit of mass); `eta` has **no
derivative** in `S_HFA1`.

**The even clock** (`closure_2026_12_25/OWH13`, `closure_2026_12_26/LCC11`): the clock's own
term `lam theta^2` is dropped and, wherever gravity's own part reads the bending,

    K_ij  ->  k_ij = K_ij - h_ij (D_m Lam^m)/N ,      k = h^ij k_ij .

Varying `Lam^m` gives `D_m(k/N) = 0`: the trace of `k_ij` is even on each slice, and in a box
with no even part it is zero. `Lam^m` appears in no other term.

**The combined action — the object of this lane** (ADM form, flat-slice algebra in the script):

    S_comb = ∫ dt d^3x N sqrt(h) { (1/16 pi G)[ R3 + k_ij k^ij - k^2 ]
                                   - e^(-eta) F_mn F^mn/(16 pi G)
                                   + a0^2 (sinh eta - eta)/(4 pi G) } + fluid + matter

with `k_ij = K_ij - h_ij X`, `X = D_m Lam^m / N`. Nothing else is added, nothing is tuned.
This is exactly the door's recipe: HFA1's potential and `e^(-eta)` weight, on OWH13's clock.

**Notation used throughout.** At rest and in units of `1/(4 pi G)` the field's Lagrangian is

    L(eta, s) = e^(-eta) s^2/2 + a0^2 (sinh eta - eta) ,      s = |F| = the push,

the own pull (displacement, fixed by Gauss's law) is `D = e^(-eta) s`, and the field's energy
density at fixed `D` is

    f(eta, D) = e^eta D^2/2 - a0^2 (sinh eta - eta) .

`d f / d eta = 0` gives `D = a0 |1 - e^(-eta)|`, i.e. the two answers
`e^(±eta)`: **law branch** `e^eta = 1 + s/a0` (equivalently `e^(-eta) = 1 - D/a0`, defined only
for `D < a0`), **mirror branch** `e^eta = 1 - s/a0`. On the law branch

    Q(s) = a0 s/(a0 + s) = D ,   s - Q(s) - s^2/(a0+s) = 0 ,   g - Q(g) = g^2/(a0+g) .

`x = s/a0` throughout; `e^eta = 1 + x` on the law branch.

---

## 2. C1–C5, with the rule that decides each

Each condition is a statement about `S_comb`, decided by an exact symbolic identity or a
computed number, never by a hand verdict.

**C1 — `eta` is algebraic on every even-clock slice, with no `eta` Cauchy data.**
*Pass iff* (a) the combined action contains **zero** terms with a derivative of `eta`, (b) it
contains **zero** terms in which `eta` multiplies any clock variable (`K_ij`, `Lam^m`, `N`,
`N^i`, `h_ij`), and (c) `d S_comb/d eta = 0` is algebraic of degree 2 in `u = e^eta`, with the
two roots `u = 1 ± s/a0`. *Kill:* any of (a)–(c) fails.

**C2 — the local energy maximum at the law branch is removed.**
*Pass iff* the second variation of the on-slice energy density with respect to `eta` at fixed
own pull `D` is **positive** on the law branch for every `s > 0`, on each footing separately:
`d^2 f / d eta^2 > 0`. *Kill:* `d^2 f / d eta^2 <= 0` for any `s > 0` on either footing.
(The number reported is `d^2 f/d eta^2` in Pa, and its exact closed form.)

**C3 — no superluminal characteristic cone.**
*Pass iff* the fastest characteristic speed of `S_comb` on an even-clock slice satisfies
`c_max^2 <= 1` for every background push `s > 0`, on each footing separately — i.e. the maximum
over the sectors of the principal symbol. The metric sector and the vector sector are computed
separately; the coupled principal symbol must be shown to be block diagonal at leading order
(the mixing is one derivative order down), so that the characteristic cone is the union.
*Kill:* `c_max^2 > 1` for any `s > 0`.

**C4 — the clock's constraint survives the `e^(-eta)` coupling, and its counting argument is
not invalidated.**
*Pass iff* (a) varying `Lam^m` in `S_comb` still gives `D_m(k/N) = 0` (`k = 0` in a box) with
the field term contributing **exactly zero**, and (b) the positivity assumption behind OWH13's
"the operator `L` has no zero" (`rho + stresses > 0`) is not violated in a way that changes the
count at the theory's own accuracy. *Kill:* the constraint changes form, or the field's stress
zeroes the operator at leading order (i.e. `rho + p_parallel = 0` with nothing else present).

**C5 — `Q(s) = a0 s/(a0+s)` and the galaxy law survive; WPW1 untouched.**
*Pass iff* `s - Q - s^2/(a0+s) = 0` and `g - Q(g) = g^2/(a0+g)` identically in `S_comb`, and
the match of push and weight at `eta = 0` remains a hand-set charge: with the fluid's charge
scaled by `kappa_c`, `Equal` fails for every acceleration unless `kappa_c = 1`.
*Kill:* any nonzero residual, or any derived (not put-in) match.

**Overall word.** `PASS` iff C1–C5 all pass. `FAIL` iff any condition with a kill line fails and
the failure is exact (an identity, not a numerical accident). `INCONCLUSIVE` iff a condition
cannot be decided at the level of this page. A `FAIL` on C2 or C3 does **not** need full
covariant stability to be earned: both are statements about the on-slice energy density and the
principal symbol, which are exact.

---

## 3. The pre-registered no-go (tested here, not assumed)

**N1.** Within HFA1's class — a local field theory whose field enters only through the single
invariant `F^2`, so that the energy and stress are `sQ - L` and `L` pressed across (`HFA1 T2`),
and whose ripples across the field have `c^2 = Q/(s Q')` (`NCC1`, `HFA1 T5`) — if
`Q(0) = 0`, `Q'(0) = 1`, `Q''(0) = -2/a0` (`Equal`, i.e. the law at weak field), then

    c^2 = Q/(s Q') = 1 + s/a0 + O(s^2)  > 1   for every small s > 0.

*Consequence to be tested:* **C3 and C5 cannot both pass** in that class, for any clock. The
door's demand "removes the superluminal ripple while preserving `Q(s)`" is then a contradiction,
not a technical difficulty. *Kill of N1:* any counterexample with `c^2 <= 1` at small `s` that
keeps `Equal` in that class.

**N2.** Any cure of C2 inside the clock's own sector must put `eta` into the clock's term
(an `e^(-eta)` weight on `(R3 + k_ij k^ij - k^2)`); the even clock as specified does not.
The script reports how large such a coupling would have to be, in units of the gravitational
action density at a fiducial galaxy. *Kill of N2:* a clock-sector term with no `eta` that
changes `d^2 f/d eta^2`.

---

## 4. What is *not* claimed

- **Not full covariant nonlinear stability, in either direction.** The page decides C2 and C3
  exactly at the level of the on-slice energy density and the principal symbol. Global existence,
  the G8-style 192-patch battery and the `LCC11` box count for the combined system are **not**
  run here, and no claim of health is made.
- **Not that HFA1's theory is wrong.** It is the record's own price list that is being tested.
- **Not a change to the action on record.** HFA1's `F` is a propagating vector; the action on
  record's push has no ripple of its own. Nothing here alters either.
- **No claim about `D0`, `eps`, `K`, `q`, `900 km/s`, or kappa.** `D0` is absent from HFA1's
  action by construction; that absence is reported as a fact, not repaired.

---

## 5. Footings and constants (separate, never pooled)

| | canonical | alt |
|---|---:|---:|
| `a0` (m/s²) | 9.3603e-11 | 1.1312e-10 |
| `G` (m³ kg⁻¹ s⁻²) | 6.67430e-11 | 6.67430e-11 |
| `c` (m/s) | 299792458 | 299792458 |
| `D0` (record threshold, z = 0) | 0.0741 | 0.0741 |

Fiducial galaxy for the size comparisons: `M_b = 1e10 M_sun` inside `r = 10 kpc`
(`rho = 1.6e-22 kg/m^3`), stated in the run.

## 6. Detector teeth (negative controls, all must fire)

1. **Mirror branch.** The signs must come out opposite to the law branch
   (`d^2 f/d eta^2 > 0`, `c^2 = 1 - s/a0 < 1`). If they do not, the curvature and cone
   machinery is blind and no verdict may be given.
2. **HFA1's three prices reproduced exactly** (T4 curvature, T5 `1 + x`, T7 ratio ≈ 4.09e13
   canonical / 2.32e13 alt) before anything new is said.
3. **Clock term with an `e^(-eta)` weight.** If the clock's own kinetic term is multiplied by
   `e^(-eta)`, `d^2 f/d eta^2` must pick up a positive contribution; the script reports the
   smallest weight at which the sign flips. This proves the test *can* see a clock-shaped cure
   and that the specified clock does not supply one.
4. **Constraint on the vector (no propagating mode).** If `F` is made non-propagating (drop the
   magnetic term, as the action on record's push has no ripple of its own), the extraordinary
   cone must disappear. This is the only surviving route and is named as the next calculation.

## 7. Expected before the run

| item | expected | word if missed |
|---|---|---|
| C1 | pass (0.96); `eta` already algebraic in HFA1, clock adds zero | surprise — the clock touches `eta` |
| C2 | **fail** (0.85); `d^2 f/d eta^2 = -a0 D` exactly | a clock-shaped cure exists |
| C3 | **fail** (0.80); `c^2 = 1 + s/a0` exactly | a subluminal cone exists |
| C4 | pass with a named gap (0.85); `rho + p_par = 0` identically, rescued by the dust | the count is broken |
| C5 | pass (0.96) | algebra is wrong |
| N1 | holds (0.90) | C3 and C5 can coexist |
| N2 | clock sector is ≥ 1e5 × too small without an `e^(-eta)` weight (0.75) | a small weight suffices |
| overall | **FAIL** (0.85) | — |

Word if the run and the expectations disagree: the unexpected number wins, and this page is
listed as a departure in `RESULT.md`.

## 8. Termination line

D04; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings
canonical / alt never pooled.
