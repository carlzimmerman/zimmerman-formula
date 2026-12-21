# NO-SELECTION

No candidate fixes kappa. Four regions that the register does not contain were tried with 19 trials in three rounds. One
is empty by proof, one gives values of 7 and above, one depends on galaxy mass, and one gives a new link between the vacuum constant and the law
but takes the law's shape as an input and has an unhealthy falling pull. kappa = 1/2 stays FITTED. Information only. Adopts nothing.

## 1. What a working mechanism must have

A mechanism that fixes kappa must do all of these. The reasons are in `MAP.md`. The first two are the central ones (Lean).

1. **Link.** Some condition must contain the vacuum constant and a0 together. A constant added to the action changes no static equation, so
   the static law alone can never do it (`zero_mode`).
2. **No free ratio.** Some premise must fail when the couplings are rescaled (`orbit_no_selection`, `selection_breaks_orbit`).
3. **Size.** It must produce V = 8 pi/kappa^2 between 50 and 114. Pure shapes give 0.6 to 44.
4. **pi.** For exactly 1/2 the powers of pi must cancel (`one_pi_never_half`). For the window this is not needed. A route through c H alone needs a
   factor 0.16 to 0.25.
5. **No hbar** left over.
6. **Health.** The pull of a clock or a single carrier never falls, so the zero of energy cannot be P1 for those.
7. **Universal.** No galaxy mass, epoch or surroundings in the condition.
8. **An equation with a solution**, not a bound.
9. **One reading**, not a menu.
10. **A second prediction**, and planets that fall as the Sun does.

## 2. Regions not in the register

Search over the register, this swing, the outside idea log and the five-lane wave. Words with no register row: "both sides",
"timelike side", "same function", "involution", "b/x", "1/x", "minimally modified", "constraint algebra", "finsler". "inversion" (K407, K466),
"exchange" (K030, K060, K076, K249, K818), "self-dual" (K683, K733, K734), "landscape" (K634), "aether function" (K728) and "lapse" (K265, K485 and
others) hit rows with other content. SHO3 C8 and SHO14 C6 use a self-dual map on the law, not on the energy with its constant.

| region | idea | outcome |
|---|---|---|
| A | the law's own function drives the expansion, no added constant | closed at relative strength w <= 1, by proof; for larger w, kappa is far too large |
| B | a symmetry x -> b/x exchanges the vacuum constant with the Newtonian term | links V to the law, which is new; unhealthy for one carrier, by proof |
| C | Lambda varies, observers select | depends on galaxy mass, 250 times too small |
| D | gravity with a lapse that enters linearly and without gradient | no sqrt(gN a0) law. Outside bodies the space curvature is one constant (`lapse_linear_no_law`) |

Published prior art for A (opened): arXiv 1002.0849, appendix A. It uses the low-field form of the law in the expansion and finds an accelerating solution only outside the
range where that form holds. With the full law and w = 1 the solution is gone. K728 leaves the expansion side free; here it is fixed.

## 3. Candidates

| id | what | kappa canonical | alt | killed by |
|---|---|---|---|---|
| C1 | A: f(T), same function | none | none | empty space does not expand |
| C2 even, C2 odd | A: clock scalar (grad u)^2, two continuations | none | none | same (`even_`, `odd_no_self_acceleration`) |
| C3 | B: simplest closed form | 5.013 | 4.149 | MISS |
| C4 | B: adopted law below the self-dual point | none | none | no smooth self-dual point (`adopted_no_self_dual_point`) |
| C5 | B: on the source side | none | none | the boost itself (`source_side_no_solution`) |
| C6 | C: largest Lambda that keeps a galaxy bound, 200 km/s | 0.0019 | 0.0016 | mass-dependent |
| M1 | A: strength of general relativity, w = 2 | 10.68 | 8.84 | MISS |
| M2 | A: plain divergence, w = 3 | 7.12 | 5.89 | MISS |
| **M3a** | B: RAR kernel below the self-dual point | **0.756** | **0.626** | falling pull; kernel is an input |
| M3b | B: x/sqrt(1+x^2) | 3.22 | 2.67 | MISS |
| M4 | B: free b, no push | >= 1.99 | >= 1.65 | only a bound, outside the window |
| M5 | C: largest body the horizon allows | 2.894 | 2.396 | MISS (a0 = c H) |
| D1 | D | none | none | no law |
| M6 | A: w free | free | free | window needs w above 1e20 |
| M7 | M3a with two carriers | 0.756 | 0.626 | needs level pulls of 0.65 a0; that type fails equal fall (SHO12) |
| M8 | B: one more degree of smoothness, fixes the kernel in a family | 2.24 | 1.85 | MISS |
| M9 | B: corner allowed | free | free | b free |
| M10 | C: a0 varies too | free | free | no scale |

**Trials:** 19 here (C2 counts twice), 187 in all. Chance of at least one value in the window: 1 - (6/7)^187 = 1 - 3e-13; for these 19 alone, 95 %.

## 4. The derivations

**Region A.** Action R - 2J, J(0) = 0, J' = -(1-mu), so J = -2 a^2 Int_0^x p dx on the static side. Let the expansion scalar be 3 w H^2 and
u^2 = 3 w (cH/a0)^2.

1. Reduced Lagrangian N a^3 [-6 h^2 - 2J], h = H/N. Varying N for an empty universe: 6h^2 - 2J + 2h J_h = 0 (`sho19.py`, finite differences; not in Lean).
2. Even continuation: u^2/w + 2 Int p - 2 u p(u) = 0. Odd: u^2/w - 2 Int p + 2 u p(u) = 0.
3. Odd: if p never falls, Int p <= u p(u), so the left side is positive for every w.
4. Even: if the Newtonian pull x - p rises, then u^2 + 2 Int p - 2 u p > 0, so there is no solution for w <= 1.
5. For w > 1 a solution exists. For the adopted law at large u, ln u = 1 + 4 pi/kappa^2, so the window needs w above 1e20.

**Region B.** W(x) is the energy function, W(0) = V.

1. Premise: W(x) = (x^2/b) W(b/x). Premise: W -> x^2 at strong field.
2. Then V = b (`inversion_fixes_vacuum`). The constant is no longer a zero mode.
3. W - x^2 has no linear term at strong field (`inversion_no_level_pull`), and P1 and P2 follow instead of being assumed. Check: Delta = 44.00, V = 43.99.
4. No corner at s = sqrt b: s W'(s) = W(s). With a given law below s this fixes s, hence kappa^2 = 8 pi/s^2.
5. Step 3 is also what kills it: a pull that is never negative and never falls must then be zero (`inversion_excludes_rising_pull`).

## 5. M3a against the word DERIVED

s = 6.633, V = 43.99. On the canonical footing it misses the window. On alt it is inside. V is the dark energy in this theory, so canonical is the
footing it speaks about, and the alt value is the same a0 divided by another density.

| clause | met? |
|---|---|
| premises stated in advance | yes, but the kernel was the second choice, after the adopted law gave no solution |
| no free number | **no**: the kernel is an input. Over the family nu = 1 + a/(e^(a sqrt y) - 1), kappa runs from 0.14 (a = 0.4) to 2.57 (a = 2) |
| no choice made after seeing the target | **no**: the target was known |
| no premise equivalent to kappa = 1/2 | yes |
| kappa in the window | canonical **no**, 0.756; alt yes, 0.626 |
| a further prediction that could fail | yes: above 6.6 a0 the pull is the mirror image of the weak-field law: 0.276 a0 at x = 20 (kernel 0.235), 0.118 at 44 (0.058). SHO4 finds no data that reach this |
| healthy | **no** for a clock or one carrier; with two carriers it needs level pulls that fail equal fall |

Family values 0.504 (a = 0.8) and 0.624 (a = 0.9) also lie in the window. They come from a scan over a free number. Counted one by one they raise
the total to 205 trials. They are no evidence.

Solar System, estimate: left-over pull at Saturn 4e-19 m/s^2, safe. The quadrupole was not computed; local laws of this kind fail Cassini without a screen (SHO12).

## 6. What is left

Conditions 1 and 2 can be met together, which region B shows. They have not been met together with condition 6. The open spot is narrow:
**a symmetry that acts on the vacuum constant and allows a level pull at strong field.** The inversion used here cannot, because it maps a level pull at strong field to
a pull at zero field. No other such symmetry is known to me; I did not prove that none exists.

## Limits

- "Not in the register" means not found by the search words above.
- The regions are not a complete list of theory space.
- One primary reason per row; the counts are approximate.
- Not in Lean: step 1 of region A, all roots, M8, the argument from constant space curvature to "no law" in D1, the health of M7.
- Region A was not tested for stability of the expanding state; the values already miss.
- Lean certifies that conclusions follow from premises, not the premises.

## Files

- `MAP.md`, `regmap.py`, `map_rows.txt`: the map and its row lists. `CANDIDATES.md`, `CANDIDATES_R2.md` (rounds 2 and 3), `DEPARTURES.md`.
- `SHO19.lean`, `compile.txt`: exit 0, 13 statements, axioms propext, Classical.choice, Quot.sound only.
- `SHO19_MUTATE.lean`, `compile_MUTATE.txt`: exit 1, 12 wrong twins, each fails on its own.
- `sho19.py`, `sho19.out`: 16 of 16, exit 0. `sho19_MUTATE.out` (one term of the time-time equation cut to a quarter): 2 checks fail, exit 1.
