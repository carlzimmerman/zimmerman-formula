# SHO14: principles that might select the law's shape (written before the script, the certificate and the fit)

Shape only; no value of kappa is computed. Not blind: the wanted law was known, the hand algebra behind the "expected"
column was done while this list was drawn up, and SHO7 (F3: n = 1.10), AG6B and AG4b/f had been read. The script and the
certificate check that algebra; the fit in section 3 had not been run.

Units: a0 = 1. x = total pull, y = Newtonian pull, p = x - y = extra pull, mu = y/x. w is the inverse, w(p) = x.
Common constraints for all: H health (p > 0, 0 < p' < 1, 0 < mu < 1); D deep law, mu/x -> 1, i.e. p = x - x^2 + o(x^2);
L a finite level A = p(infinity). Constants left open by a principle are fixed by D, never by the wanted law.

RESTATEMENT test: write the premise as a condition on w. If, before D is used, it already reads w = c p/(A - p) with nothing
else inside, it restates the answer.

| id | principle | premises, separately | expected law |
|---|---|---|---|
| C1 | response rate falls with the free capacity | (a) finite capacity A; (b) dp/dx = (1 - p/A)^k; as stated in words k = 1 | k = 1: A(1 - e^(-x/A)), A = 1/2 |
| C2 | filling against emptying (Langmuir) | (a) sites hold one unit; (b) filling rate ~ pull x free share; (c) emptying rate ~ occupied share, constant | x/(1+x) |
| C3 | mixing entropy of occupied and free sites with an energy linear in the pull | (a) ideal mixing entropy; (b) energy -p x; (c) no pull, no net response | tanh type |
| C4 | free-volume entropy: hard rods on a line | (a) pull plays the pressure; (b) p is the filled length; (c) rods only exclude each other | x/(1+x); a different law for other overlap rules |
| C5 | maximum entropy of a spread of cell capacities | (a) cells clip at capacity c; (b) maximum entropy at given mean / mean square / mean ln(1+c) | three laws |
| C6a | self-duality x <-> 1/x | p(x) + p(1/x) = 1 | family |
| C6b | reversing the field inverts the law | w(p) = -f(-p) for the law f continued through zero | family |
| C6c | exchange of g and g_N through a0 | x p = y | x/(1+x) |
| C7a | the law applied to its own output is the same law with another scale | there is s > 0 with f(f(x)) = s f(x/s) for all x | family without D; x/(1+x) with D |
| C7b | the same for the Newtonian map x -> y | N(N(x)) = s N(x/s) | none |
| C7c | adding two fields | p(x1+x2) = (p1 + p2 - a p1 p2)/(1 + b p1 p2) | family |
| C7d | two limits in series | 1/p = 1/x + 1 | x/(1+x) |
| C8 | no new number in the expansion | every coefficient of w is 1 / the series stops at the first needed term | two laws |
| C9 | lowest polynomial action | W of degree 3 in p | w = p + p^2, no level |
| C10 | saturate the health bounds | (a) mu = min(x, 1); (b) p = x - x^2 until p' = 0, then constant | two laws |
| C11 | exact solvability | x and y related by one quadratic, D, L | family in the level A |
| C12 | quadrature (de Sitter-Unruh form) | y = sqrt(x^2 + m^2) - m | A = 1/2 |

Counted: 12 principles in 17 versions.

## 2. Question put to the family results

Do H, D and L with A = 1 ("one scale": the level equals the deep-field scale) leave one law? Expected no: an explicit
segment of laws should satisfy all of them.

## 3. The further test, fixed now

C7a without D allows p = x/(1 + x^n)^(1/n) for every n > 0, level 1 for every n, and deep flux y -> x^(n+1)/n. So n sets both
the mass-velocity slope 2(n+1) and the bend near a0. C7a with D says n = 1. The rotation curves can refuse it.

- Data and likelihood: SHO7's (SPARC, 149 galaxies, mass-to-light, distance, inclination integrated out), imported read-only.
- Fit n, a0, error floor. Error: sandwich over whole galaxies. Systematic: half the spread of mass-to-light centres 0.4 and
  0.6, and the 5 km/s floor in place of the fitted one, in quadrature.
- PASS: |n - 1| < 2 sigma and n = 2 off by more than 3 sigma. FAIL: |n - 1| > 3 sigma. Otherwise UNDECIDED.
- Reported beside it, no word: the level A in the quadratic family C11 (D kept), where C7a says A = 1.
- A pass does not confirm C7a, since SHO7 found that laws of other kinds fit as well.

## 4. Word

SHAPE-DERIVED needs independent support for the selecting premise. A principle that is only unique with D is CONDITIONAL.
Many principles giving many laws count against any one of them.
