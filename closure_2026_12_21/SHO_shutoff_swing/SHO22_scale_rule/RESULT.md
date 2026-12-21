# A: NO-SELECTION. B: CONDITIONAL.

**A.** The scale rule does not fix the vacuum constant V. Without a dropped piece V is zero or free (proved). With one, V is set by the piece dropped
at zero field, and that piece is V again. Sums that do give a number give V = 0.3 to 3; the window needs 50 to 114.

**B.** There is a medium that gives the law's shape without putting it in: many thin layers, each taking away a little of the pull, the loss
growing as the square of the pull. The law of one layer does not matter (proved). Missing premise: *why the extra pull should be what is left of the
total pull after such layers, with a loss proportional to the square.* Nothing in the action supplies it, so the shape is not derived.

Information only. Adopts nothing. kappa = 1/2 stays FITTED. Not blind (DEPARTURES.md). Not reviewed.
Units a0 = 1: x total pull, p = x/(1+x) extra pull, y = x - p Newtonian pull. W(x) = V + x^2 - 2 Int p. kappa^2 = 8 pi/V.

## 1. What was on record

SHO14: the rule p(p(x)) = (1/2) p(2x) plus the weak-field law gives x/(1+x). The rule and its solution are published (Hu and Rudnick, Phys. Rev.
Lett. 48, 1645 (1982); quoted in arXiv:cond-mat/0202095; seen in search summaries, not read in full).
K754 and K277: running couplings keep a free initial value, or rescale together. K768: a constant vacuum shift survives a renormalisation flow on a fixed metric.
K769: a flow selects a ratio only if every free direction drops out. K298: scale breaking needs a non-unitary field. Part A agrees with K768 in a simpler setting.
The behaviour behind part B (repeated maps near x - x^2, and the limit of critical branching) is standard mathematics. It is credited, not claimed as new.
I found no earlier use for a galaxy law in the register rows searched, which proves nothing.

## 2. Part A

Premise: W(2x) = a W(x) + b W(p(x)) + g(x) for x >= 0, with p(0) = 0. g is the dropped piece.

1. Put x = 0: V (1 - a - b) = g(0). [`constant_from_drop`]
2. No dropped piece: V = 0 or a + b = 1. [`homogeneous_zero_or_weight_one`] If a + b = 1, any constant may be added. [`weight_one_free`]
3. With a dropped piece, every V is reached by shifting g by a constant. [`every_constant_has_a_drop`]
4. The sum over all steps at zero field is g(0)(1 + s + s^2 + ...), because zero field stays at zero field. [`sum_of_drops`, weight |s| < 1]
5. For the adopted law the rule is exact, with a = b = 1: ln(1+2x) = ln(1+x) + ln(1+p(x)), and
   g = 3x^2 - 2x - p^2 + 2p - V. So g(0) = -V: the dropped piece contains the constant. [`adopted_energy_rule`]

In ordinary renormalisation problems g(0) is computed from the states removed at each step. Here no states are given, so nothing computes it.

## 3. All trials

| id | what | V | kappa canonical | alt | verdict |
|---|---|---|---|---|---|
| A1 | no dropped piece | 0 or free | - | - | free |
| A2 | pull's energy at each repeat, from infinite field | 2 gamma = 1.154 | 4.67 | 3.86 | MISS |
| A3 | field energy at each repeat | pi^2/6 = 1.645 | 3.91 | 3.23 | MISS |
| A4 | medium's energy at each repeat | 2(1 - gamma) = 0.846 | 5.45 | 4.51 | MISS |
| A5 | energy lost between repeats | 1 | 5.01 | 4.15 | MISS |
| A6 | scale step, weight 4 | 8(1 - ln 2) - 1 = 1.455 | 4.16 | 3.44 | MISS |
| A7 | no constant term at strong field | depends on the unit inside ln x | - | - | free |
| A2c | A2 as a continuous flow | 4 ln 2 - 2 = 0.773 | 5.70 | 4.72 | MISS |
| A3c | A3 started at the horizon field cH | 0.507 | 7.04 | 5.83 | MISS |
| A5c | A5 started there | only 0 | - | - | none |
| A5d | the same, three directions | V = V | - | - | free |
| B6 | expansion medium, time 1/H | 3 | 2.89 | 2.40 | MISS, repeats SHO19 M5 |
| B6e | time 1/(3H) | 1/3 | 8.68 | 7.19 | MISS |
| B6d | depth d free | 3 d^2 | - | - | free; 1/2 is d = 5.789 [`depth_trade`] |
| B9b | lost energy gathered over 1/(3H) | 1.10 | 4.78 | 3.95 | MISS |
| B2N | N layers, each holding 1 in its own units | N^2 | - | - | free; canonical window N = 8, 9, 10 |
| B6i, B6j, B6k | dark energy inside the loss equation | only 0 | - | - | killed by the weak-field law (section 5) |

**19 trials, no fixed value in the window.** A6 depends on where the weights start; only the listed choice was computed.
The reason for the misses is size: a medium that levels off at a0 holds about one unit of energy, and the window needs 50 or more.

## 4. Part B: thin layers

Premises: (L1) the pull passes through n equal layers. (L2) one layer sends x to q(x) with |q(x) - x + x^2| <= K x^3 for small x. Nothing else
about q is assumed. (L3) what comes out is the extra pull. The unit is chosen so that n layers together lose x^2 at leading order.

1. One layer: 1/q = 1/x + 1 + (error of order x). [`layer_step`]
2. After k layers, starting at x/n: 1/pull = n/x + k, with error at most k C x/n. [`layers_bound`]
3. So n q(q(...q(x/n))) -> x/(1+x) for every x > 0. [`thin_layers`]

Four different layer laws at n = 3000, x up to 10, agree with x/(1+x) to 0.3 per cent or better.
Level and scale rule both come out; neither is put in. This explains the scale rule: it is what many weak quadratic losses look like from far away.

**Two weak points.**
- *The square.* For a smooth law of a vector the loss must be odd in the pull, so the quadratic term is zero. [`odd_layer_no_quadratic_loss`] The next term
  is cubic and gives x/sqrt(1+x^2), a mass-velocity slope of 6. SHO14's fit, n = 1.05 +- 0.09 +- 0.13, puts that 6.0 sigma off. The medium must
  respond to the size of the pull in a way that is not smooth at zero.
- *Depth.* a0 is set by the number of layers. If layers lie in space or time, a0 changes with path or age. The number must also be larger than the largest pull
  in use, above 1e8 for the inner planets.

## 5. The media one by one

| medium | independent of the answer? | covariant healthy action | prediction that could fail | outcome |
|---|---|---|---|---|
| B1 equal layers obeying p | no | - | - | RESTATEMENT; n layers only rescale a0 |
| **B2 thin layers, any law** | yes, except L3 and the square | the final law's own; none for the layers | a0 falls as 1/(number of layers) | **CONDITIONAL**, best |
| B3 hierarchy of cells | becomes B2 | - | - | as B2 |
| B4 dead-time counters | one counter gives x/(1+x) | - | a second counter loses more | **fails**: it loses nothing (0.6697 and 0.6697, rule 0.4) |
| B5 one server; slab | no | - | - | RESTATEMENT of SHO14 C2 and C7d |
| B6 freely moving matter | the square is geometry: dH/dt = -H^2 | yes, for the matter flow | a0 = c/T; if T is the age, a0 was larger in the past | an expansion rate has no direction and is not a pull; T is free |
| B7 merging pairs | the square is "two must meet" | none written | a0 falls as 1/time | nothing says the pull is a density |
| B8 running coupling | the square is the leading logarithm | many known | a0 depends on the range of scales, a free number (as K754) | nothing says the pull is a coupling |

"None written" means I did not find one, not that none exists.

**What is lost, and to what?** In dx/dt = -x^2 the pull lost in unit time is x^2/(1+x), exactly the Newtonian pull. So in this picture the visible mass accounts for
the lost part and the extra pull for the part that is left. This is x = y + p rewritten, not new content.

**Can the lost energy be the dark energy?** No. It is zero where the field is zero [`no_loss_at_zero_field`], which is where V is needed, and it grows
without limit with the field [`loss_unbounded`].

**The inhomogeneous medium.** In B6 general relativity adds the dark energy: dx/dt = h^2 - x^2 with h^2 = V/3. Here V does enter the rule,
the one case found. It then gives a pull h tanh h at zero field [`source_gives_pull_at_zero`]; at kappa = 1/2 that is 5.79 a0. Subtracting it by hand
leaves the slope 1 - tanh^2 h, which must be 1, so h = 0. The opposite sign fails the same way.

## 6. What is left

- For V: a count of real states removed at each step, giving g(0). That needs a microscopic medium, and it must produce 50 or more, not about 1.
- For the shape: a reason for L3 and for a loss that goes as the square of the size of the pull.

## 7. Certificate and limits

`SHO22.lean`: 13 theorems, exit 0, axioms propext, Classical.choice, Quot.sound only. `SHO22_MUTATE.lean`: 13 wrong twins, each fails, exit 1.
Lean certifies that conclusions follow from premises, not the premises.
Not in Lean: the numbers in section 3, the cubic case, the solution with h (sympy), the dead-time chain (simulation), B7 and B8 (argued).
Part A covers rules linear in W with p(0) = 0. A non-linear rule for the energy was not studied.

Files: CANDIDATES.md, CANDIDATES_R2.md, DEPARTURES.md, sho22.py, sho22.out (exit 0), sho22_MUTATE.out (5 checks fail, exit 1), SHO22.lean, SHO22_MUTATE.lean, compile.txt,
compile_MUTATE.txt.
