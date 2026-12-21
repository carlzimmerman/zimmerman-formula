# NO-SELECTION

No symmetry of the action fixes kappa. Within the classes below, every symmetry of the static action that keeps sqrt(gN a0) at weak field and
Newton at strong field leaves the vacuum constant V alone. Exchanges like those of SHO19 and SHO20 exist only as relations between solutions, and they carry a
free weight function: every kappa occurs, with the same measured law at weak field. kappa = 1/2 stays FITTED. Information only. Adopts nothing. Not blind.

Units a0 = 1. x total pull, y Newtonian pull, p = x - y, W(x) = V + x^2 - 2 Int_0^x p dx, y = W'/2, kappa^2 = 8 pi/V.
"Deep law": W = V + (2/3) x^3 + ... "Newton": W/x^2 -> 1. alt = canonical x sqrt(0.6847); the two are never pooled.

## 1. Check of SHO20: CONFIRMED, with one small correction

1. Differentiate L(y) = (y^2/b) L(b/y) at s = sqrt b: s L'(s) = L(s) (`corner`, with weight slope 2).
2. L' = y W'(x) x'/y = 2 y (1 + p'), so L(s) = b + s^2 + 2 Int_0^s y p' dy. With b = s^2 this is **s^2 p'(s) = Int_0^s y p' dy**. Same as SHO20.
3. With X the total pull at s, the adopted law gives closed forms: s = X^2/(1+X), p'(s) = 1/(X(X+2)),
   Int = ln(1+X) + 2/(1+X) - 1/(2(1+X)^2) - 3/2 (`I_deriv`, `I_zero`).
4. X = 2.502335, s = 1.787859, V = 3.19644, **kappa 2.8041 (canonical), 2.3203 (alt)**. RAR kernel: **6.0956 / 5.0439**. Both agree with SHO20.
5. The pull rises above s: its slope is (2I - z^2 p'(z))/b with z = b/y, and this is positive for every z (`sho20_pull_rises`).
6. The level is 2[p(s) - s p'(s)] = 2X/(X+2) = **1.1116**, not 1.1097. SHO20 cut the integral at y = 1e5, and the pull nears its level only like 1/sqrt y.
7. It is a miss with room to spare: kappa > 2.2 at any self-dual point (`sho20_miss`).

## 2. The classes

| class | maps | acts on V? | verdict |
|---|---|---|---|
| A1 | all contact maps of (r, Phi, grad Phi), Legendre-type and point maps included, one field, static | no | **EMPTY** |
| A2 | the same for a separate carrier of the extra pull with a finite level | no | **EMPTY** |
| A3 | canonical pair (A, P), P auxiliary, P -> P'(P, A) | no | **EMPTY** (reduces to A1) |
| A4 | metric and lapse: U = ln N -> F(U), space metric rebuilt from gamma, U, dU | no | only a change of the unit of time |
| A5 | electric-magnetic rotation, vector carrier | no | exists for many laws, **V stays free** |
| A6 | g -> -g, or an energy-flipped mirror sector | yes | V = 0, no dark energy, no kappa |
| S | relations between solutions: (x, W) or (y, W) -> exchange with any weight | yes | **not empty, not a symmetry of the action, kappa free** |

### A1, the proof

1. A contact symmetry has a characteristic Q(r, Phi, g), g = grad Phi. The action Int W(|g|) changes by a total derivative only if
   Q Hess W is the symmetrised g-gradient of a vector B(g), at each fixed (r, Phi).
2. A symmetric tensor is such a gradient only if its double curl vanishes. Because Hess W is itself a second derivative, the double curl of Q Hess W keeps one
   kind of term: the mixed cofactor of Hess Q and Hess W (`sho21.py`, three of the six entries at one point; the cancellation is by symmetry).
3. In three dimensions, with W'' and W'/x not zero, this forces Hess Q = 0 (`contact_is_point`). So Q is linear in g: a point map. In two dimensions
   there is one condition for three unknowns, and exchange maps do survive. **The Legendre exchange is a planar accident.**
4. A point map has generator dPhi = eta, dr = xi. Sort the change of W(|g|) by angle of g. The traceless part of grad xi must vanish, and with a = grad eta,
   e = d eta/dPhi, m = (div xi)/3, c = d xi/dPhi, for all x > 0

       (e - m) x W' + 3 m W = beta0 ,     c (W - x W') + a W'/x = beta .

5. The deep law gives a = c = 0 and e = 0 (`deep_no_boost`, `deep_only_scaling`). Newton then gives m = 0. Left: shifts of Phi, translations, rotations
   (`no_symmetry_moves_V`).
6. Finite maps (mirror-like, not reached from small ones): such a map carries this seven-parameter group into itself. After removing its members and reflections, the map
   rescales r, Phi and g, plus a shift of r by a function of g. That shift does not preserve the field equation unless trivial. So W(kx) = c W(x) + C, and the two
   laws give k = 1 (`no_discrete_symmetry`).

In particular x -> b/x is not a map any field can carry. That answers the question SHO19 left open, inside this class.

### A2
Steps 1 to 5 use only the deep law, so they hold for the carrier's own function F(f). One case is left: F - V exactly cubic, a pure rescaling. It has no
level, and V enters only through a total derivative, so it is free on a fixed background and forbidden (V = 0) when the volume is dynamical.

### A3
P has no derivatives, so it can be eliminated. A' must again be a gradient. Eliminating P turns the symmetry into one of W(|A|), which is A1. By hand.

### A4, the lapse
Static action with N = e^U, h = e^(-2U) gamma: L = sqrt(gamma)[R(gamma) - 2 e^(-2U) W(e^U |grad U|)], V included. The volume term is N sqrt(h) V = e^(-2U) sqrt(gamma) V.

1. Split gamma along surfaces of constant U, gamma = n^2 dU^2 + q. Keeping sqrt(gamma) R up to a factor forces gamma -> c^2 gamma: also maps that add dU dU drop out
   (checked for round metrics in `sho21.py`; the general case is the same split, by hand).
2. The potential term at zero field then gives c^2 e^(-2F) V = e^(-2U) V, so F = U + ln c (`lapse_only_clock_unit`). That is a new unit of time, harmless to matter.
3. The one real candidate is N -> 1/N, a true symmetry of static vacuum general relativity. V breaks it. So does the deep law alone, with V = 0
   (`lapse_inversion_broken`). For matter, a mass at rest contributes -m N; under N -> 1/N its attraction becomes repulsion.
4. Adding a constant to N, or trading V against the matter Lagrangian, is the sequestering or fixed-volume route: K206, K279, K303, K594. Repeats, V tied to other free data.

### A5, A6
A5 is by hand and from known results: the rotation keeps the energy H(D, B), so a constant in H is untouched (same end as K610). A6 lists published ideas from memory, not
opened here; their point is to forbid V.

## 3. Candidates, one premise changed at a time

| id | premise changed | law | V | kappa canonical / alt | free | verdict |
|---|---|---|---|---|---|---|
| B1 | deep law dropped, Born-Infeld maps | F = -T sqrt(1 - f^2/l^2) | -T | none | T, l | **WRONG-SIGN**. With V > 0 there is no level (`boost_positive_vacuum_no_level`) |
| B2 | one extra gradient component q | W = What(sqrt(x^2+q^2)) | What(q) | >= 201 / 167 for q <= 0.1 | q | MISS; the window needs q > 7.8 a0, which removes the law below that pull |
| B3 | free weight, source side | adopted below s, image above | t s^2 | **every value** | t | NO-SELECTION, pull rises in all 10 cases |
| B4 | free weight, total-pull side | same | a s^2 | every sampled value from 291 to 0.48 | a | NO-SELECTION; the pull falls wherever V is large enough |
| C1 | B3 + level exactly a0 | t = 0.7618 | 0.594 | 6.502 / 5.380 | none | MISS |
| C2 | B4 + level exactly a0 | - | - | none | - | no solution (level at most 0.87) |
| C3 | B3 + one more order of smoothness | t = 0.9521 | 2.402 | 3.235 / 2.677 | none | MISS |
| C4 | B4 + the same | - | - | none | - | no solution |
| C5 | N1 + SHO14's rule at all x | - | - | none | - | contradiction |
| C6 | N1 + SHO14's rule below s only | adopted below s | t s^2 | 2.804 / 2.320 at t = 1 | t | repeat of N1 |

**Why B3 matters.** An exchange L(y) = g(y) L(b/y) needs only g(y) g(b/y) = 1. The pure power y^2/b is one choice. With
g = (y^2/b)(u^2+t)/(1+t u^2), u = y/s, the law below s stays the adopted one, V = t s^2 (`weight_sets_vacuum`), and for every kappa > 0 there is a solution
(`every_kappa_occurs`). Values t between 1.5 and 2 cover the window, with a rising pull and a level near 1.2 a0. This is a free number, not a hit.

**B4 corrects a remark in SHO19.** An exchange on x does allow a level pull, (1/a - a)s/2, once the weight is not a pure power. For a up to 0.6 the pull rises everywhere;
there kappa is 3.99 or more in the sampled cases. Two sampled values with a falling pull lie in the window (0.479 canonical, 0.685 alt). They are scan points.

**SHO14's rule.** It removes the freedom in the law below s and nothing else. It does not touch the weight. Imposed at all x it excludes the exchange: x/(1+x) makes L - y^2 grow like
ln y, the exchange needs sqrt y.

## 4. Trials

16 candidates (A1 to A6, B1 to B4, C1 to C6), five of them with new kappa values, no hit. The recomputation of SHO20 is not counted. 238 + 16 = 254, other lanes of the round not included.

## 5. Certificates

`SHO21.lean`: 15 theorems, exit 0, axioms propext, Classical.choice, Quot.sound only. `SHO21_MUTATE.lean`: 15 false copies, each fails on its own, exit 1.
`sho21.py`: all checks pass, exit 0 (17 s). MUTATE drops the factor 2 in the no-corner condition: 6 checks fail, exit 1.

**Main theorem** `no_symmetry_moves_V`. Premises: W and W' follow the deep law at zero field with constant V; W and W' follow Newton at strong field; the two conditions of step 4 hold for all
x > 0. Conclusion: a = c = 0, e = m = 0.

Not in Lean: steps 1, 2, 4 and the group argument in 6 of A1; A3; step 1 of A4; A5; A6; all roots and tables; the level formula; the step from the premises of B3 to the
equation inside `every_kappa_occurs`. Lean certifies that conclusions follow from premises, not the premises.

## 6. Open

- Actions with two or more fields that mix, apart from the cases above. The two-field quasi-linear form was not classified.
- Symmetries that use second or higher derivatives of the fields, or that are nonlocal.
- Symmetries of the full time-dependent action that carry a static state into a moving one.
- Quantum breaking of the scaling in A2: not studied.
- Health of B3 was tested only through a rising pull. Solar System and lensing were not tested.
