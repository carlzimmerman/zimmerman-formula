# D04 result: the even clock does not reach HFA1's two prices, and one of them cannot be cured while keeping Q(s)

2026-12-30. [Page](FROZEN_CRITERIA.md) written before any graded number.
**Word: FAIL** — for the door's claim ("imposing the even clock's algebraic constraint on
HFA1's action removes the local energy maximum and the superluminal ripple while preserving
`Q(s) = a0 s/(a0+s)` and the galaxy law"). C1, C4, C5 pass; **C2 and C3 fail exactly**, and
C3's failure is *forced* by C5's success (N1 below). Full covariant nonlinear stability is
**not** claimed either way (§8).
**Information only: adopts nothing; moves no gate word.** kappa = 1/2 and 5.41 are FITTED;
footings canonical / alt computed separately, never pooled; cold dark energy is a gravitating
field component, never a particle. No data were read.

**The answer in one sentence.** The even clock's multiplier touches only the *trace sector of
the metric's bending*; both of HFA1's prices live in the `eta`/`F` sector, where the clock adds
**exactly zero** — `d^2 f/d eta^2 = -a0 D` is unchanged and the ripple speed `c^2 = 1 + s/a0`
is unchanged — and the second of the two demands is not a technical gap but an impossibility:
in HFA1's class, `Equal` at weak field *forces* `c^2 = 1 + s/a0 + O(s^2) > 1`, so "no
superluminal ripple" and "preserve `Q(s)`" cannot both hold for any clock.

Script: `d04_synthesis.py`; output: [`d04_synthesis.out`](d04_synthesis.out),
[`runs/d04_synthesis.json`](runs/d04_synthesis.json). Run: `python3 -B -W ignore d04_synthesis.py`
(2.3 s, exit 0, all ten check groups true). Every number below is printed by it.

---

## 1. The object actually tested

HFA1's action (`closure_2026_12_28/HFA1`) on OWH13's clock (`closure_2026_12_25/OWH13`,
`closure_2026_12_26/LCC11`), nothing tuned:

    S_comb = ∫ dt d^3x N sqrt(h) { (1/16 pi G)[ R3 + k_ij k^ij - k^2 ]
                                   - e^(-eta) F_mn F^mn/(16 pi G)
                                   + a0^2 (sinh eta - eta)/(4 pi G) }   + fluid + matter
    k_ij = K_ij - h_ij X ,   X = D_m Lam^m / N ,   k = h^ij k_ij

ADM algebra, exact (`d04_synthesis.out` §1):

| identity | result |
|---|---|
| `k_ij k^ij - k^2 = K_ij K^ij - K^2 + 4 K X - 6 X^2` | True |
| `= (K_ij K^ij - K^2/3) - (2/3) k^2`  (trace-free kinetic term) | True |
| `d/dX = 4(K - 3X) = 4k` -> Lam equation is `k/N` spatially constant | True |
| LCC11 S1's stated extra term `4 theta s - 6 s^2` reproduced | True |

The second line is the whole of the clock's effect: the kinetic term becomes the **trace-free**
one, `K_ij K^ij - K^2/3`. The metric kinetic matrix (`16 pi G` units, symmetric 3x3 basis):

    GR      (K_ij K^ij - K^2)   eigenvalues  {-2, 1, 1, 1, 1, 1}
    clock   (K_ij K^ij - K^2/3) eigenvalues  { 0, 1, 1, 1, 1, 1}
    symbol on a normalised TT mode: 1

So the clock removes the GR conformal mode (kinetic eigenvalue `-2` -> `0`; the direction is
then a constraint, `k = 0`) and leaves the five traceless directions with speed 1 — exactly
LCC11's S1/S5/S6 (two shapes per direction and length, waves at light's pace). **That is a real
change in the sign structure, and it is entirely in the metric sector.**

## 2. C1 — `eta` is algebraic, and the clock adds nothing

Exact (`out` §1, §2):

- `2u dL/deta = a0^2 (u-1)^2 - s^2`, `u = e^eta`: **degree 2 in `u`**, roots `u = 1 ± s/a0`
  (law / mirror). No time derivative of `eta` anywhere: HFA1 already had none, and the clock's
  term contains no `eta`.
- `d(S_comb)/d eta - d(S_HFA1)/d eta = 0` identically: **the clock adds zero `eta`-terms**, and
  zero terms in which `eta` multiplies `K_ij`, `Lam^m`, `N` or `N^i`.
- `L_law(s) = a0 s - a0^2 ln(1+s/a0)`, `Q = a0 s/(a0+s)`, `Q' = a0^2/(a0+s)^2`,
  `s - Q - s^2/(a0+s) = 0` (`NCC1 Equal`), `g - Q(g) = g^2/(a0+g)` — all True.
- on-shell energy density `sQ - L = a0^2[ln(1+x) - x/(1+x)] = s^2/2 - 2s^3/(3a0) + ...` > 0.

**C1: PASS — and vacuous.** HFA1's `eta` was *already* algebraic with 0 Cauchy data before the
clock existed. The door's hypothesis ("if `eta` is algebraic on even-clock slices then prices 1
and 3 are not dynamical pathologies") has a true antecedent and a false consequent: the
antecedent was true all along, so it cannot be the clock's contribution; and neither price is
about `eta` Cauchy data (§4, §5).

## 3. C2 — the local energy maximum is untouched

With `f(eta,D) = e^eta D^2/2 - a0^2(sinh eta - eta)` (energy density in `1/4 pi G`), exact:

    d^2 f / d eta^2 |_law  =  -a0 D  =  -a0^2 x/(1+x)        (True, both symbolic routes)
    Hessian(eta,D) |_law   det = -(e^eta D)(a0 + e^eta D) < 0  -> saddle
    dimensionless Hessian at s = a0:  det = -2, trace = 3/2   -> one +, one -

The clock contributes **zero** to this second derivative, so the number is HFA1's own:

| x = s/a0 | `d^2f/deta^2` canonical (Pa) | alt (Pa) | \|d^2f\|/eps (both) |
|---:|---:|---:|---:|
| 0.01 | −1.03429e−13 | −1.51057e−13 | 200.666 |
| 0.1 | −9.49667e−13 | −1.38698e−12 | 20.656 |
| 1 | −5.22317e−12 | −7.62840e−12 | 2.589 |
| 10 | −9.49667e−12 | −1.38698e−11 | 0.611 |
| 100 | −1.03429e−11 | −1.51057e−11 | 0.273 |

**C2: FAIL.** The law branch is a local maximum of the field energy at fixed own pull, with
curvature `-a0 D`, in the combined action exactly as in HFA1. The curvature is not marginal —
it is 2.6x the field's own energy density at `s = a0`, 200x at `s = a0/100`.
The detector has teeth: on the mirror branch it returns `d^2f/deta^2 = a0^2 s/(a0-s) > 0` and
`c^2 = (a0-s)/a0 < 1`, i.e. the opposite signs (`out` §11.1).

## 4. C3 — the cone is the union, and the extra branch is HFA1's vector

Principal symbol, from the vector's own equation `L_F[k^2 a^n - (k·a)k^n] + 4 L_FF(V·a)V^n = 0`
with `V^n = F^{na}k_a` (`out` §4):

- 4x4 determinant is **identically zero** — correct: the pure-gauge mode `a^m ∝ k^m` solves it
  for every `(omega,k)`. It is a gauge field.
- In temporal gauge `a^0 = 0`, the 3x3 physical symbol factors exactly:

      det = -L_F^2 omega^2 (k - omega)(k + omega) (4 E^2 L_FF omega^2 + L_F k^2 - L_F omega^2)

  giving `omega = 0`; the transverse branch `c^2 = 1`; and the **extraordinary** branch
  `c^2 = L_F/(L_F - 4 L_FF E^2)`.
- For HFA1's `L(E) = a0 E - a0^2 ln(1+E/a0)` three independent routes agree exactly:
  `c^2 = L_F/(L_F-4L_FFE^2) = Q/(sQ') = L_E/(E L_EE) = 1 + s/a0 = e^eta`, and the identity
  `L_F/(L_F-4L_FFE^2) = L_E/(E L_EE)` holds for **any** `L(E)` (all True).

| x = s/a0 | 0.01 | 0.1 | 1 | 10 | 100 |
|---|---:|---:|---:|---:|---:|
| `c_extra^2 = 1+x` | 1.0100 | 1.1000 | 2.0000 | 11.0000 | 101.0000 |
| `c_extra/c` | 1.0050 | 1.0488 | 1.4142 | 3.3166 | 10.0499 |

(identical on both footings: `x` carries no `a0`).

The coupled metric-vector mixing does not change this. Expanding `F^2` to second order in a TT
`h_xy = H` and an extraordinary amplitude `a`, the cross term is `-4 i E omega a H`: exactly
**one** derivative, none on `h` (`out` §6). Numerically, halving `(omega,k)` scales the cross
term by 0.500 and the diagonal by 0.250. The symbol matrix is therefore `[[O(k^2), O(k)],
[O(k), O(k^2)]]`, `det = D_grav·D_vec + O(k^2)` against `O(k^4)`: **the characteristic cone is
the union of the sectors**, and the mixing only shifts dispersions at `O(1/k^2)`.

**C3: FAIL.** `c_max^2 = 1 + s/a0 = e^eta > 1` for every `s > 0`. The metric sector is exactly
light-speed; the superluminal branch is the vector's, and the clock never reaches it.

**Degrees of freedom** (`out` §8): metric 2 + vector 2 + `eta` 0 + `Lam^m` 0 = **4** propagating,
against **2** for the action on record. `eta`'s pair is second class — `p_eta = 0`, secondary
`dL/deta = 0`, bracket `d^2f/deta^2 = -a0 D ≠ 0` — so it is removed from phase space; the pair
degenerates only at `D -> 0`, where the two branches meet at `eta = 0` (the same "even part
stays free" that OWH13 reports for `Lam` in a vacuum-energy-only world). The ledger of the two
prices is now explicit: `eta` carries **0** dof and no cone; the vector carries **2** dof with
one cone at `e^{eta/2}`; the clock removes the metric's **trace** mode, which is neither.

## 5. N1 — C3 and C5 cannot both pass (the sharpest result)

For a generic local constitutive law with `Equal`, `Q = s + q2 s^2 + q3 s^3`, `q2 = -1/a0`:

    c^2 = Q/(sQ') = 1 - q2 s + O(s^2) = 1 + s/a0 + O(s^2) > 1     (True, exact series)

so **`c^2 - (1 + s/a0) = O(s^2)` identically**, and `c^2 = 1 + s/a0` for HFA1's `Q` exactly
(`out` §5). Consequence: inside HFA1's class — one local field, one invariant `F^2`, energy and
stress `sQ - L` and `L` pressed across (`HFA1 T2`) — *every* law-giving `Q` has a superluminal
extraordinary cone at weak field (this is also NCC1's by-hand remark, line 65). So the door's
demand is not a hard synthesis but a **contradiction**:

> preserving `Q(s) = a0 s/(a0+s)` (C5) forbids C3, for any clock, any potential, any `a0`.

The escape is not a better `Q`. It is to remove the field's two propagating degrees of freedom
altogether — make the push a constraint, as the action on record already does. That is §9.

## 6. C4 — the clock's constraint survives; one named gap

- The field term `-e^(-eta)F^2/(16 pi G)` contains no `Lam^m`. Varying `Lam^m` gives
  `D_m(k/N) = 0` (`k = 0` in a box with no even part) with the field contributing exactly zero:
  the even clock is undamaged by the coupling. **PASS.**
- **The gap.** For a pure electric field the stress is `rho = e^(-eta)E^2/2`,
  `p_parallel = -e^(-eta)E^2/2`, `p_perp = +e^(-eta)E^2/2`, so

      rho + p_parallel = 0   identically along the field

  exactly the combination that OWH13's "the operator `L` has no zero" assumes positive. It is
  rescued in a galaxy by the dust, but only numerically:

  | | field energy at s = a0 | dust, 1e10 Msun / 10 kpc | ratio |
  |---|---:|---:|---:|
  | canonical | 2.0177e−12 Pa | 1.4525e−05 Pa | 1.389e−07 |
  | alt | 2.9468e−12 Pa | 1.4525e−05 Pa | 2.029e−07 |

  So the count survives by ~6–7 orders in a galaxy and is **not covered in vacuum**. Named,
  not repaired. This is a *new* observation about the synthesis: OWH13's positivity premise is
  dust-and-vacuum-specific, and HFA1's vector violates it identically in the field direction.

## 7. C5 — what is preserved, exactly

`Q = a0 s/(a0+s)`, `Equal`, `g - Q(g) = g^2/(a0+g)`, `L_law = a0 s - a0^2 ln(1+s/a0)`: all
True. The match of push and weight is still put in by hand: with the fluid charge scaled by
`kappa_c` the `Equal` residual is `a0 s(1 - kappa_c)/(a0+s)`, zero only for `kappa_c = 1`.
**WPW1 stands, unchanged.** **C5: PASS.**

But the *record's* law also carries the threshold `D0` and `eps`, and HFA1's action has
neither — `Q_HFA1(0) = 0` against `Q_record(0) = a0 D0 = 6.9360e-12` (canonical) /
`8.3822e-12` (alt) m/s². So the combined action reproduces the threshold-**less** law; NCC1 G11,
the `D0` free boundary and hence R2's exact shell `12.4878 M_b` and the D11 ring are not in it
at all. Reported, not repaired — and this is the price of the smooth action, not of the clock.

## 8. What the "energy maximum" really is (a correction to the door's framing)

The door reads price 1 as "energy maximum -> instability". Two exact numbers say the arrow is
weaker than that (`out` §10). If `eta` carried a derivative term of ordinary strength, its
dispersion would be `c^4 k^2 + f_etaeta`:

| x | `\|d^2f/deta^2\|` (canonical) | crossover `2 pi c^2/sqrt(\|f''\|)` | growth rate | e-fold |
|---:|---:|---:|---:|---:|
| 0.1 | 7.9650e−22 (m/s²)² | 648.4 Gpc | 3.14e−28 /s | 1.0e+20 yr |
| 1 | 4.3808e−21 | 276.5 Gpc | 7.36e−28 /s | 4.3e+19 yr |
| 10 | 7.9650e−21 | 205.1 Gpc | 9.93e−28 /s | 3.2e+19 yr |

(alt: 536.6 / 228.8 / 169.7 Gpc; 3.79e−28 / 8.90e−28 / 1.20e−27 /s.)

The tachyonic band is **super-horizon only** (lambda > ~200–650 Gpc). On every sub-horizon
scale a derivative term makes `eta` *propagate at c* instead of tracking `D` — so the law is
lost, but by decoupling, not by a fast runaway. **The operative price is HFA1's price 5
(`NO ORDINARY DERIVATIVE TERM`), not a violent instability.** HFA1 T7 is reproduced exactly
here: 4.091e13 (canonical, `x=1`, 10 kpc) and 2.318e13 (alt, `x=0.1`, 30 kpc).

And the clock cannot supply the missing curvature: a clock term with an `e^(-eta)` weight would
flip C2 at a weight of only 7.19e−07 / 1.05e−06 (canonical / alt, `x=1`; 7.19e−08 … 7.19e−06
across `x = 0.1`–`10`) of the gravitational action density, because the latter is ~1e6 *larger*
than `|f_etaeta|`. But then `eta` is slaved to the curvature rather than to `s`, and the law is
destroyed. **Any clock-shaped cure of C2 costs C5.** No free lunch.

## 9. The only surviving route (and why it is not the clock)

`out` §11.4: restrict the field to `A_i = 0`, `A_0 = phi`, `E = -grad phi`. Then
`dL/d phi_dot = 0` — `phi` has no momentum, the field is a constraint (elliptic, `div(e^(-eta) grad phi) = rho`),
there is no transverse sector and no extraordinary branch, and `c_max = 1` **vacuously**. That is
the record's own push structure ("no ripple of its own"). It kills the superluminal mode by
removing the two vector dof, not by moving a cone — and `Q`, `Equal` and the law are untouched
by that restriction, because HFA1's T2 (energy `sQ - L`, `L` pressed across) is a statement
about a *given field configuration*, not about propagation.

## 10. Departures and corrections

- **D1 (frozen-word defect).** C1(b) as frozen listed `h_ij` among the variables `eta` must not
  multiply. It does: `e^(-eta)F^2` multiplies `h^ij` through the index raising. That coupling is
  HFA1's own, is algebraic in `h` (no derivative of `h`), is present with or without the clock,
  and changes neither the algebraicity of the `eta` equation nor the principal symbol of the
  `h`-equation. The substantive count — zero `eta` terms added by the clock, zero `eta` on
  `K_ij`, `Lam^m`, `N`, `N^i` — is exact. C1 is decided on the substantive criterion.
- **D2 (expectation missed).** The page expected N2's "how big a weight would cure C2" to come
  out *≥ 1e5 too small*; it comes out ~1e−6, i.e. the clock sector is ~1e6 too **big**. The
  frozen rule says the unexpected number wins; §8 is rewritten accordingly, and the conclusion
  is stronger, not weaker (any weight cures C2 and destroys C5).
- **D3 (C1 is vacuous).** The page gave C1 a 0.96 pass, without noticing that its content is
  already true in HFA1 alone. It passes and carries no weight for the door.
- **D4 (C4's gap).** The page expected "pass with a named gap"; the gap turned out to be an
  exact identity (`rho + p_parallel = 0`) rather than a small correction.

## 11. Limits — what is NOT claimed

- **No claim of full covariant nonlinear stability, for or against.** C2 and C3 are decided
  exactly at the level of the on-slice energy density and the principal symbol. Global
  existence, the G8-style 192-patch battery (`CRD1 A3`), and the `LCC11` box count for the
  *combined* system are **not run here**. `INCONCLUSIVE` stands for that question.
- **Not that HFA1's theory is wrong.** The record's own price list is what was tested.
- **N1's scope** is HFA1's class: a local field with one invariant `F^2` and the T2 stress
  structure. A field with a second invariant, derivative terms, or a constraint is outside it.
- **Nothing moves.** `D0`, `eps`, `K`, `q`, `900 km/s`, kappa and 5.41 are untouched; the
  threshold-less law reproduced here is *not* the law on record.

## 12. The next concrete calculation

**D04b — HFA1's potential on the record's non-propagating push.** Take `S_comb` with
`A_i = 0`, `A_0 = phi` (the constraint field of §9), i.e. HFA1's `e^(-eta)s^2/2 + a0^2(sinh eta - eta)`
in the preferred-frame electric sector that the action on record already uses, and grade
C1–C5 again plus the G8 count.

Pre-registered kill: if the `eta` equation stays algebraic and `Q` survives but the G8 count
(or the `Lam` constraint with a constrained field) loses a condition, D04b fails; and it can
**not** be booked as a cure by the even clock — the cure is the constraint (`out` §11.4), and
the honest ledger entry is "the record's push structure, not the clock". Its known costs before
it is run: `D0` and `eps` are gone (so R2's shell `12.4878 M_b` and the D11 ring go with them),
and price 5's `4e-14` fine-tuning remains. Expected: C1/C2/C5 pass, C3 passes **vacuously**,
C4 passes with the same `rho + p_parallel = 0` gap — and the door should then be re-worded:
*not* "the clock cures HFA1", but "the constraint cures it, and the threshold is what the
constraint costs".

## 13. Termination

D04; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings
canonical / alt never pooled.
