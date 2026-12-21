# NO-SELECTION

No principle tried fixes the vector strength c at a value that works, and fixing c would not be enough: the level A at which both pulls stop
is a second free number. For every kappa > 0, every c below a bound has a level A that gives that kappa (Lean). kappa = 1/2 stays FITTED.

Two things are settled:

- **What makes the two levels equal is P1 itself.** A finite vacuum integral forces it (Lean). It is a consequence of P1, not an extra
  input. No symmetry tried gives it. The common height A stays free.
- **Rational c and A never give exactly 1/2** (Lean).

There was one hit in 40 trials, c = 1/(16 pi) with kappa = 0.505. It was seen by hand before it was written down, and it fails the DERIVED
test (section 4).

Information only. Adopts nothing.

## 1. The formula with the level kept visible

SHO10 set the common level to 1 a0. With a level of A times a0 (y = gN in a0, p = extra pull, x = y + p):

    p_s = A [z^(3/2)/(1 + z^(3/2))]^(1/3),  z = y/A^2        p_v = c y / sqrt(1 + (c y/A)^2)
    Delta = 2 (A^2/c - A^3)        kappa^2 A^2 (1 - c A) = 4 pi c

1. Premise: the static equations of the model give these two pulls. Definitions `psL`, `pvL`.
2. The low-field law sqrt(gN a0) holds for every A: `psL_deep_field`.
3. The sector Lagrangian obeys dL = 2 p dx: `LamL_is_running_delta`.
4. It runs from 0 to Delta: `LamL_limit`.
5. Premises P1 and P2: Delta = 8 pi/kappa^2. Definition `P1P2`.
6. Hence the relation above: `kappa_of_c_and_level`. A = 1 is SHO10's kappa^2 = 4 pi c/(1 - c).

## 2. All candidates

"-" in the kappa column means Delta <= 0, infinite or undefined, so no kappa exists. Unless stated, kappa is for A = 1.

| id | principle | c | Delta | kappa | equal level | sqrt(gN a0) | killed by |
|---|---|---|---|---|---|---|---|
| C1 | no force between equal bodies | 1 + alpha^2 >= 1 | <= 0 | - | assumed | put in | push at least as strong as gravity |
| C2 | one Born-Infeld brane | free | 0 or infinite | - | only if the pulls cancel | **lost** (linear) | one function for both fields |
| C3 | massive vector, longitudinal part as scalar | free | - | - | no scalar pull | lost | a conserved current does not feel that part |
| C4 | broken gauged symmetry | free (charge/mass) | free | free | assumed | put in | the breaking scale does not enter c |
| C5 | same turn-over strength | 1 | 0 | - | assumed | put in | no vacuum energy left |
| C6 | one unit of charge per Planck mass | 1/(4 pi) | 23.1 | 1.042 | assumed | put in | outside the window; charge not quantised for ordinary bodies |
| C7 | 5-d gravity on a circle | 4 s^2: 0 or 4 | - | - | fields are linear, no level | lost | s = 0 no vector, s = 1 push too strong |
| C8 | extended supergravity, N = 1 to 4 | 4, 2, 4/3, 1 | <= 0 | - | assumed | put in | as C1 |
| C9 | one critical field for two fields | free | 0 | - | **only if c_s = c_v** | lost | equal levels then mean zero pull |
| M1 | C7 with a common tilt, 1 to 7 circles | 4 - 2 sqrt 3 = 0.536, up to 1 | 1.73 down to 0 | 3.81 to 22.7; - for 7 | assumed | put in | far outside the window for any A |
| M2 | C8, charge carried by quark masses only, N = 1 to 4 | 3.7e-4 to 9.2e-5 | 5.4e3 to 2.2e4 | 0.068 to 0.034 | assumed | put in | outside the window; Ti-Pt fall differs by 1.7e-13 |
| M3 | C3 with a unit time-like vector | negative | - | - | - | - | it attracts; it is a clock theory (SHO9, SHO10) |
| **M4** | C6 with half a unit of charge | 1/(16 pi) | 98.5 | **0.505** | assumed | put in | **not DERIVED**, section 4 |
| M4b | C6 with a rescaled field | 1/(8 pi) | 48.3 | 0.722 | assumed | put in | outside the window |
| M5 | one function, scalar argument sqrt(y) | free | minus infinity | - | **follows** | holds | the scalar levels off too slowly |
| M6 | level A free | any c <= 0.143 for kappa = 1/2 | free | free | from P1 | holds | second free number |
| M7 | A makes the vacuum energy stationary | 11 fixed values | 8/(27 c^3) | sqrt(27 pi c^3): 8e-6 to 74 | from P1 | holds | all miss; also a maximum, not a minimum |

"Put in" means the scalar's low-field law is not supplied by the principle. C7 is derived in full in the script and in Lean
(`circle_split`): for a body with momentum s along the circle, gravity 1, scalar (1 + 2 s^2)^2/3, vector 4 s^2. The total is (4/3)(1 - s^2)^2.

## 3. The no-selection result

1. **Floor.** Whatever the level, kappa^2 >= 27 pi c^3 (`level_floor`). So kappa = 1/2 needs c <= 0.1434 and the window needs c <= 0.181.
2. **Values from no-force, supergravity and circles are excluded for every level.** They all have c >= 0.536
   (`strong_vector_misses`, `circle_common_tilt_misses`). This is a statement about the size of c, not about one choice of A.
3. **Below the floor nothing is selected.** For every kappa > 0 and every c with 27 pi c^3 <= kappa^2 there is a level A with c A < 1 that
   satisfies P1 and P2 (`level_no_selection`). Examples for kappa = 1/2:

| A (a0) | 0.3 | 0.7 | 1.0 | 1.5 | 3.0 |
|---|---|---|---|---|---|
| c | 0.0018 | 0.0097 | 0.0195 | 0.0420 | 0.1165 |

**Can one symmetry relate the two fields?** Not one that maps one law into the other by rescaling. If p_s(y) = a p_v(b y) and the vector is linear at
low field, then p_s/sqrt(y) goes to 0 and the low-field law is lost (`same_law_no_deep_field`). C2 and C9 are the two natural cases
(`one_brane`, `common_critical_field`). M5 is the one relation found that keeps both laws and gives equal levels. Its vacuum energy is
infinite with the wrong sign.

**Equal level.** If p_s tends to a, p_v tends to b and the integral of p_s - p_v over x is finite, then a = b
(`finite_vacuum_forces_equal_level`). So SHO10's "put in by hand" can be reworded: given P1, equality is forced. This does not explain P1.

## 4. The hit M4 against the word DERIVED

| clause | met? |
|---|---|
| premises stated in advance | no: the value was seen by hand before the entry was written |
| no free number | no: half a unit of charge has no reason, and the level A = 1 is assumed |
| no choice made after seeing the target | no: field convention and unit of charge move kappa: 1.042, 0.722, 0.505 |
| no premise equivalent to kappa = 1/2 | met |
| kappa in the window | met: 0.505 (never exactly 1/2, `charge_c_kappa_ne_half`) |
| one further prediction that could fail | present: gravity about 2 % weaker between about 1 and 50 a0 than in the laboratory (SHO12's subject); not tested here |

It also contradicts itself. Equal fall needs charge in proportion to mass, so a proton would carry 3.8e-20 units. Then charge
is not quantised, and quantisation was the premise.

**Chance level:** 128 earlier trials plus 40 here make 168. The chance of at least one hit among 168 random closed forms is
1 - (6/7)^168 = 1 - 6e-12. For the 40 alone it is 99.8 %. The hit is no evidence.

## 5. Is exactly 1/2 reachable?

| form of c | can kappa be 1/2? | theorem |
|---|---|---|
| c rational, A = 1 | never | `rational_c_kappa_ne_half` |
| c and A rational | never; kappa is never rational | `rational_c_no_rational_kappa` |
| c = r/(4 pi), r rational, A = 1 | never | `charge_c_kappa_ne_half` |
| c and A algebraic (such as 4 - 2 sqrt 3) | never; kappa is never algebraic | `algebraic_c_no_algebraic_kappa`, with the transcendence of pi as a visible premise |
| 1/c = r + q pi, both rational, A = 1 | only r = 1, q = 16 | `affine_pi_half_iff` |

The first three use only that pi is irrational, which Mathlib proves. Lindemann's theorem was not found in the pinned Mathlib.

So a derivation of exactly 1/2 at A = 1 needs 1/c = 1 + 16 pi. The 1 is the scalar's own vacuum number and the 16 pi would have to come from
the vector's coupling. No candidate gives that sum. Values near 1/2 are not excluded by these theorems.

## Limits

- The numbers belong to this scalar and this Born-Infeld vector. Another shape changes the constants: SHO10's M5g has Delta = -0.4525 + 0.8388/c.
  The shape is then a third choice. The floor 27 pi c^3 is for this shape.
- C1 to C9 are natural cases, not all symmetries. The theorem on rescaling does not cover non-linear maps; M5 is one.
- The values of C7, C8, M1 and M2 come from linear fields and are put into the model. None of those theories supplies the low-field law or
  the levelling.
- Couplings from K610, K634, K690, K708, K782, K783 and K089 were not recomputed. They agree in kind: normalisations leave the ratio free.
- Quark masses, the Carroll-Lim form of G_N used in M3 and the 2.7e-15 error are quoted from memory.
- No health test beyond SHO10's was made. At c = 4 the M7 point also has a total pull that does not rise with gN.
- Lean certifies that conclusions follow from premises, not the premises. Not in Lean: C3, C4, M2, M3, M5, the stationarity in M7, and the
  torus with more than one circle.

## Files

- `SHO11.lean`, `compile.txt`: exit 0, 37 theorems and lemmas, axioms propext, Classical.choice, Quot.sound only.
- `SHO11_MUTATE.lean`, `compile_MUTATE.txt`: exit 1. True file kept, 20 wrong twins added, one per main theorem; all 20 fail on their own.
- `sho11.py`, `sho11.out`: 29 of 29, exit 0. `sho11_MUTATE.out`: 5 checks fail, exit 1.
- `CANDIDATES.md`, `CANDIDATES_R2.md`, `DEPARTURES.md`.
