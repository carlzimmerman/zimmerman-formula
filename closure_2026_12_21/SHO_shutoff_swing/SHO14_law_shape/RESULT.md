**CONDITIONAL.** The shape mu = x/(1+x) follows, uniquely, from the deep-field law plus one extra premise: *the law applied to
its own output is the same law with another scale*. Nothing on record supports that premise independently, so the shape is
not derived. Without it the answer is NO-SELECTION: health, the deep law and a level of exactly a0 hold for a continuous
segment of laws.

Information only. Shape only, no value of kappa computed. kappa = 1/2 stays FITTED. Not blind (CANDIDATES.md).
Units a0 = 1: x total pull, y Newtonian pull, p = x - y extra pull, mu = y/x, w(p) = x.

## 1. What was already on record

| where | what it says |
|---|---|
| FPC1, `T2_mu_forced` | the cap postulate 1/p = 1/x + 1 forces mu = x/(1+x). Here C7d: the postulate is the law rewritten |
| CFG695 | "polarization saturates at a0" gives the law with W = -p - ln(1-p); labelled post hoc there |
| AG6B | a saturating medium does not pick the shape: filled cells give this law, the de Sitter-Unruh form gives level 1/2, maximum entropy at given mean gives (1 - e^(-2x))/2 |
| CFG690 | the cubic action alone gives p + p^2 = x; no level; stellar masses too low on SPARC |
| K615 | maximum entropy with a given mean of ln(1+u) moves the freedom into that mean |
| DRV1 P1 | the form of the action's function is listed as a choice |
| K150, K317 | constant shifts of the free function: nothing about shape |
| K753 | stable media linear in g^2 cannot give any law of this kind; no selection among them |
| K715 | an exact law from a superfluid order parameter with a0 put in; no microscopic selector |

These were cited, not repeated. A text search of the repo's notes found no earlier use of premise C7a (word search, not a proof of absence).

## 2. The principles

12 principles in 17 versions. D = deep law (mu/x -> 1). Constants left open are fixed by D.

| id | principle | law | verdict |
|---|---|---|---|
| C1 | response rate ~ (free capacity)^k | A[1 - (1 + (k-1)x/A)^(-1/(k-1))], A = k/2 | FAMILY. As stated (k = 1): (1 - e^(-2x))/2, not the adopted law. k = 2 is needed and nothing gives it |
| C2 | filling ~ pull x free sites, emptying ~ occupied sites | x/(1+x) | RESTATEMENT: x(1-p) = p is w = p/(1-p). Sites = units of extra-pull capacity. New content only in time dependence |
| C3 | mixing entropy, energy linear in the pull | tanh x | EXCLUDED: p = x - x^3/3, wrong deep law (as AG6B T-A) |
| C4 | hard rods on a line, pull as pressure | x/(1+x) | RESTATEMENT: the equation of state is w. Discs and spheres give levels 2 and 4 |
| C5 | maximum entropy of cell capacities | mean: (1 - e^(-2x))/2; mean square: level 1/pi; mean ln(1+c): the C1 family | different laws; the adopted one only if the mean of ln(1+c) is set to 1/2 |
| C6a | p(x) + p(1/x) = 1 | p/(1-p) = x e^(s(x)), s odd under x -> 1/x | FAMILY, level 1 throughout |
| C6b | reversing the field inverts the law | time-one flow of dx/dt = -x^2(1 + c x^2 + ...) | FAMILY |
| C6c | g p = a0 g_N | x/(1+x) | RESTATEMENT |
| **C7a** | **self-application** | without D: x/(1+x^n)^(1/n), any n > 0, among others; with D: **x/(1+x)** | **UNIQUE with D; not a restatement** |
| C7b | self-application of the Newtonian map | none | EXCLUDED: y ~ x^2 becomes x^4 |
| C7c | adding two fields by a bilinear rule | dp/dx = 1 - 2p - b p^2 | FAMILY, b >= -1; the adopted law is the edge b = -1 |
| C7d | two limits in series | x/(1+x) | RESTATEMENT (FPC1's cap) |
| C8 | no new number | all coefficients 1: x/(1+x); series stopped: p + p^2 = x | first RESTATEMENT; the rule is ambiguous |
| C9 | lowest polynomial action | p + p^2 = x | EXCLUDED: no level |
| C10 | saturate the health bounds | x - x^2, then 0 or 1/4 | EXCLUDED: p' < 0 or p' = 0 |
| C11 | x and y tied by one quadratic | p(p + N y) = y, level 1/N | FAMILY; the adopted law is N = 1 |
| C12 | quadrature | N = 2 | different law |

**Count.** Six versions return the adopted law with nothing left open; five of them restate it. The versions as stated
give eight different laws, more with the families. The law can be reached by many roads mostly because it is the simplest
function with these limits.

**One pattern.** In three unrelated families (C1, C7c, C11) the adopted law is the member whose level equals the deep-field
scale. "One scale" selects within a chosen family. It does not select in general (section 4).

## 3. The derivation (C7a)

Premises: (B) 0 < p <= x. (D) mu/x -> 1 as x -> 0. (S) there is some s > 0 with p(p(x)) = s p(x/s) for all x > 0; s is not given.

1. Put phi(x) = 1/p(x) - 1/x. Since phi = (mu/x)(x/p), D gives phi -> 1 as x -> 0. [`phi_tendsto`]
2. S becomes phi(p(x)) + phi(x) = phi(x/s)/s. [`phi_step`]
3. Let x -> 0: 1 + 1 = 1/s, so s = 1/2. [`scale_is_half`]
4. So phi(2x) is the mean of phi at x and at p(x), both at most x. If phi is within e of 1 on (0, d), it is on (0, 2d), and by
   doubling everywhere. e is arbitrary, so phi = 1. [`shape_unique`]
5. 1/p = 1/x + 1, that is p = x/(1+x), w(q) = q/(1-q) for 0 < q < 1 (w(0) = 0 is the limit). [`w_unique`]
6. The level 1 comes out; it is not put in. So does health. [`level_is_output`, `simple_meets_all`]

No smoothness, monotony or level is assumed.

**Which premise does the work.** S alone allows every n > 0 (`selfComposed_family`, `family_distinct`), so it is not the answer in
other words. D alone allows a segment of laws. Together they leave one.

**What S lacks.** In the action the medium answers to the total pull, never to its own extra pull alone. No equation on record
makes the output of the law the input of the same law. S reads like a rule for changing scale, but no reason for that rule is known. S was also
found by looking for premises that work, with the target known. That is why the word is CONDITIONAL.

## 4. No selection without it

`no_selection`: for every t in [0, 1],

    p_t(x) = (1-t) x/(1+x) + t [1 - (64/7)/(4+x)^2 - (108/7)/(6+5x)^2]

is healthy (0 < mu < 1, 0 < p' < 1), has the deep law, and has level exactly 1. Different t are different laws (`seg_injective`).
The far end differs from the adopted law by at most 0.040 a0. S picks t = 0 (`segment_selected`).

## 5. A further consequence that could fail

S without D allows p = x/(1+x^n)^(1/n). There n sets both the mass-velocity slope 2(n+1) and the bend near a0. S with D says n = 1.
The test, with its pass line, was fixed in CANDIDATES.md before the fit. Data and likelihood are SHO7's: 149 SPARC galaxies, 2700 points.

| quantity | value | stat | sys | reading |
|---|---|---|---|---|
| n | 1.05 | 0.09 | 0.13 | n = 1 off by 0.3 sigma, n = 2 by 6.0: **PASS** |
| mass-velocity slope 2(n+1) | 4.10 | | 0.31 (total) | |
| 1/A in the quadratic family, D kept | 1.15 | 0.31 | 0.49 | A = 1 fits; 1/A = 2 off by only 1.5 sigma, no level by 2.0 |

Checks: SHO7's own family is recovered with its error (1.10 +- 0.12); a mock with n = 2 returns 2.06 +- 0.06 and is refused.

**What the pass is worth.**
- Mostly it confirms D, which was known: the slope fixes n. It was expected, since SHO7 found 1.10 +- 0.28 in a related family.
- It does not test S against laws that are not self-composed. The level is poorly measured, in line with AG4b and AG4c.

**Other shapes against SHO7.** SHO7 could not tell its four families apart (largest difference 1.4 times its error). Its F3,
mu = x/(1+x^n)^(1/n), contains the adopted law at n = 1. The C1 and C5 laws with level 1/2 passed AG6B's SPARC line; level 1/pi failed it on one footing.

**A direct test of S.** For a measured curve, 2 p(p(x))/p(2x) must be 1. The largest departure is 26 per cent for (1 - e^(-2x))/2,
17 per cent for quadrature, 6 per cent for the self-dual examples, 2 per cent for the far end of the segment. It has not been run on data.
The filling-and-emptying picture (C2) also predicts a settling rate growing as 1 + x; no data on record test it.

## 6. Certificate

`SHO14.lean`: 12 theorems, exit 0, standard axioms only (compile.txt). `SHO14_MUTATE.lean`: a wrong copy of each, all 12 fail
(compile_MUTATE.txt, exit 1). Lean certifies that conclusions follow from premises, not the premises. `quadratic_level`,
`quadratic_one_scale`: in C11, N A = 1, and A = 1 gives the adopted law.

Not certified: the other rows of section 2 (sympy and numerical checks in sho14.py, or the one-line arguments given) and all numbers from data.

## 7. Files

CANDIDATES.md, DEPARTURES.md, sho14.py, sho14.out, sho14_MUTATE.out, SHO14.lean, SHO14_MUTATE.lean, compile.txt, compile_MUTATE.txt.
The script reads SHO7_shape_test/sho7_core.py and changes nothing there.
